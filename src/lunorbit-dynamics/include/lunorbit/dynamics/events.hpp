// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Events for DOP853 (spec 0003 "Events"; spec 0004 (10), (11), (13)). Tier K (ADR-0025).
//
// - A stop condition g( t, x ) = 0 with a direction filter ends the arc.
// - Internal events are the switching functions s_j( t, x ) of a switched model: at a root, the model's mode
//   changes (a jump of f), and the integration goes on.
// Both are located after an accepted step, on its dense output and on value parts (rule 1), with Brent's
// method (spec 0003 (9)). The step that contains the earliest root is discarded, and the integration is
// re-taken from t_n to the event epoch t_e = t_n + nearest( theta* h_n ), an exact epoch. No accepted step
// straddles an event, so the order of the method holds on both sides of a jump of f.
//
// Functional core (ADR-0028): dop853_event_step( model, ..., state, ws, dense ) is a pure step function over the
// plain value EventState. A discarded step leaves a pending event in the state, so a restart from any saved
// state reproduces the run bitwise. dop853_integrate_events is the driver loop.
//
// Epoch offsets (ADR-0014): a state is the state at the epoch t + offset, with t exact and offset a T-typed time
// offset whose value is exactly 0 and whose derivative part carries the derivatives of the epoch. During the
// integration the offset is delta0 (spec 0003 (8)); an event-terminated arc adds the event-time derivative of
// spec 0004 (10) (dop853_arc_end).

#include <array>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <type_traits>
#include <utility>

#include "lunorbit/config.hpp"
#include "lunorbit/dynamics/dop853.hpp"
#include "lunorbit/dynamics/integration.hpp"
#include "lunorbit/expected.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/jacobian.hpp"
#include "lunorbit/math/real.hpp"
#include "lunorbit/math/roots.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/epoch.hpp"

namespace lunorbit::dynamics
{

// Direction of a crossing along increasing time (spec 0003 rule 4), also when integrating backwards.
enum class Crossing : std::uint8_t
{
    Rising,
    Falling,
    Either
};

struct EventSettings
{
    double tol_t{ 1e-9 };       // event epoch tolerance [s], spec 0003 (9)
    double cooldown{ 1e-8 };    // [s] (10 tol_t): no switch of a function within this time after its last switch,
                                // no stop within this time after the arc start (residuals are not crossings)
    double graze{ 1e-6 };       // epsilon_graze of spec 0004 (10); also used for the saltation (13)
    int max_evaluations{ 100 }; // Brent iterations per root
    bool saltation{ true };     // spec 0004 (13); false only to show that a test is sensitive to it
};

[[nodiscard]] LUNORBIT_HD constexpr bool is_valid( const EventSettings& s ) noexcept
{
    return s.tol_t > 0.0 && s.cooldown >= 0.0 && s.graze >= 0.0 && s.max_evaluations > 0;
}

// An event function g( t_ref, dt, x ) -> Expected< T, E >: the model's time convention (spec 0003 (8)) and error
// type, generic over the state and offset scalar types like the dynamics (value parts locate roots; dual types
// give the derivatives of spec 0004 (10), (13)).
template< class G, class E, class T, class Dt, int N, time_frames::TimeScale S >
concept EventFunction =
    requires( const G& g, const time_frames::Epoch< S >& t_ref, const Dt& dt, const Vec< T, N >& x ) {
        { g( t_ref, dt, x ) } -> std::same_as< Expected< T, E > >;
    };

// A stop condition: the arc ends at the first root of g crossed in the given direction. A root at the initial
// epoch does not count.
template< class G >
struct StopCondition
{
    G g{};
    Crossing crossing{ Crossing::Either };
};

// No stop condition: the arc ends at t_max.
struct NoStop
{
};

inline constexpr std::size_t max_stop_conditions = 8;

// Several stop conditions: the arc ends at the first root of any of them (the event records which). A list of
// head and tail, so that it needs no <tuple> (tier K).
template< class... G >
struct StopConditions
{
};

template< class G0, class... G >
struct StopConditions< G0, G... >
{
    StopCondition< G0 > head;
    StopConditions< G... > tail;
};

template< class... G >
LUNORBIT_HD constexpr StopConditions< G... > stop_conditions( const StopCondition< G >&... c ) noexcept
{
    static_assert( sizeof...( G ) <= max_stop_conditions );
    if constexpr ( sizeof...( G ) == 0 )
    {
        return {};
    }
    else
    {
        return [&]< class H0, class... H >( const StopCondition< H0 >& c0, const StopCondition< H >&... rest )
        { return StopConditions< H0, H... >{ .head = c0, .tail = stop_conditions( rest... ) }; }( c... );
    }
}

// Number of stop conditions of C: NoStop 0, StopCondition 1, StopConditions sizeof...( G ).
template< class C >
inline constexpr std::size_t stop_count = 0;

template< class G >
inline constexpr std::size_t stop_count< StopCondition< G > > = 1;

template< class... G >
inline constexpr std::size_t stop_count< StopConditions< G... > > = sizeof...( G );

template< class C >
inline constexpr bool has_stop_condition = stop_count< C > > 0;

// Stop condition I of C.
template< std::size_t I, class G >
LUNORBIT_HD constexpr const StopCondition< G >& stop_condition( const StopCondition< G >& c ) noexcept
{
    static_assert( I == 0 );
    return c; // NOLINT(bugprone-return-const-ref-from-parameter): c is the caller's stop set, which outlives the use
}

template< std::size_t I, class G0, class... G >
LUNORBIT_HD constexpr const auto& stop_condition( const StopConditions< G0, G... >& c ) noexcept
{
    if constexpr ( I == 0 )
    {
        return c.head;
    }
    else
    {
        return stop_condition< I - 1 >( c.tail );
    }
}

// A switched model (spec 0003 "Internal events"): dynamics f( t_ref, dt, x, mode ), switching functions
// s( t_ref, dt, x ) -> std::array< T, switch_count >, and the mode after switching function j crosses zero
// (rising: along increasing time). Between events the mode is fixed, and f has no branches on state values
// (ADR-0005); the mode is part of the integration state.
template< class F, class T, class Dt, int N, time_frames::TimeScale S >
concept SwitchedDynamics = requires(
    const F& f, const time_frames::Epoch< S >& t_ref, const Dt& dt, const Vec< T, N >& x, const F::Mode& m,
    std::size_t j, bool rising ) {
    typename F::Error;
    typename F::Mode;
    { F::switch_count } -> std::convertible_to< std::size_t >;
    { f( t_ref, dt, x, m ) } -> std::same_as< Expected< Vec< T, N >, typename F::Error > >;
    { f.switching( t_ref, dt, x ) } -> std::same_as< Expected< std::array< T, F::switch_count >, typename F::Error > >;
    { f.next_mode( m, j, rising ) } -> std::same_as< typename F::Mode >;
};

// A switched model whose dynamics are continuous across its switching surfaces (the shadow contacts of SRP,
// spec 0014): a switch only ends the step at the surface, so that no step straddles the kink of f there. No
// saltation (f+ = f-), and grazing crossings are no error. Declared by `static constexpr bool
// continuous_switches = true`.
template< class F >
inline constexpr bool continuous_switches = requires { requires F::continuous_switches; };

// Dynamics that may have such contacts, known at run time (a model with SRP and occulters): `has_contacts()`.
// Their integrations end steps at the contacts (dop853_integrate_contacts).
template< class F >
concept ContactDynamics = continuous_switches< F > && requires( const F& f ) {
    { f.has_contacts() } -> std::convertible_to< bool >;
};

// The switched model in a fixed mode: ordinary Dynamics for the integrator between events.
template< class F >
struct InMode
{
    using Error = F::Error;
    const F* model{ nullptr };
    F::Mode mode{};

    template< time_frames::TimeScale S, class Dt, class X >
    [[nodiscard]] LUNORBIT_HD auto operator()(
        const time_frames::Epoch< S >& t_ref, const Dt& dt, const X& x ) const noexcept
    {
        return ( *model )( t_ref, dt, x, mode );
    }

    // The model's own node Jacobian in the mode, where it gives one (lobatto.hpp, OwnNodeJacobian).
    template< std::size_t C, time_frames::TimeScale S >
        requires requires( const F& g, const time_frames::Epoch< S >& t, double dt, const Vec6d& x, const F::Mode& m ) {
            g.template node_jacobian< C >( t, dt, x, m );
        }
    [[nodiscard]] LUNORBIT_HD auto node_jacobian(
        const time_frames::Epoch< S >& t_ref, double dt, const Vec6d& x ) const noexcept
    {
        return model->template node_jacobian< C >( t_ref, dt, x, mode );
    }
};

struct NoMode
{
};

// Ordinary dynamics as a switched model without switching functions.
template< class F >
struct Unswitched
{
    using Error = F::Error;
    using Mode = NoMode;
    static constexpr std::size_t switch_count = 0;
    const F* model{ nullptr };

    template< time_frames::TimeScale S, class Dt, class X >
    [[nodiscard]] LUNORBIT_HD auto operator()(
        const time_frames::Epoch< S >& t_ref, const Dt& dt, const X& x, const Mode& /*mode*/ ) const noexcept
    {
        return ( *model )( t_ref, dt, x );
    }

    template< time_frames::TimeScale S, class Dt, class T, int N >
    [[nodiscard]] LUNORBIT_HD Expected< std::array< T, 0 >, Error > switching(
        const time_frames::Epoch< S >& /*t_ref*/, const Dt& /*dt*/, const Vec< T, N >& /*x*/ ) const noexcept
    {
        return std::array< T, 0 >{};
    }

    [[nodiscard]] LUNORBIT_HD Mode next_mode( const Mode& m, std::size_t /*j*/, bool /*rising*/ ) const noexcept
    {
        return m;
    }
};

enum class EventKind : std::uint8_t
{
    None,
    Switched, // switching function `index` crossed zero; the mode changed
    Stopped   // the stop condition ended the arc
};

template< time_frames::TimeScale S >
struct EventRecord
{
    time_frames::Epoch< S > t{};
    EventKind kind{ EventKind::None };
    std::uint32_t index{ 0 }; // switching function (kind == switched)
    bool rising{ false };     // along increasing time
};

// One switching function at the current epoch.
template< time_frames::TimeScale S >
struct SwitchingState
{
    time_frames::Epoch< S > last_switch{}; // valid if has_switched
    double value{ 0.0 };                   // s_j( t ), value part
    std::int8_t side{ 0 };                 // side of the surface: +1, -1 (0: on it, at the initial epoch)
    bool has_switched{ false };
};

// One stop condition at the current epoch.
struct StopState
{
    double value{ 0.0 };   // g( t ), value part
    std::int8_t side{ 0 }; // side of g (0: on the surface at the initial epoch, no crossing yet)
};

// The integration state with events: a plain value (ADR-0028).
template< class T, int N, time_frames::TimeScale S, class Dt, class Mode, std::size_t M >
struct EventState
{
    Dop853State< T, N, S, Dt > core{};
    time_frames::Epoch< S > start{}; // initial epoch of the arc
    // A located event whose step was discarded (pending): the next steps end exactly at pending_event.t.
    EventRecord< S > pending_event{};
    double h_resume{ 0.0 }; // step to try after a switch: that of the discarded step
    std::int64_t switches{ 0 };
    std::int64_t discarded{ 0 }; // accepted steps discarded because they contained an event
    std::array< SwitchingState< S >, M > functions{};
    std::array< StopState, max_stop_conditions > stops{}; // per stop condition
    Mode mode{};
    std::int8_t pending_side{ 0 }; // side of the crossed function after the pending event
    std::uint8_t stopped_by{ 0 };  // the stop condition that ended the arc
    bool pending{ false };
    bool stopped{ false }; // a stop condition ended the arc at core.t
};

template< class T, int N, time_frames::TimeScale S, class Dt, class Mode, std::size_t M >
struct EventStep
{
    EventState< T, N, S, Dt, Mode, M > state{};
    bool accepted{ false };   // a step ended at state.core.t, and its dense output is valid
    EventRecord< S > event{}; // the event applied at state.core.t (kind none: no event)
};

// End of an arc (spec 0004 (10), (11)): the state x at the epoch t + offset (offset value 0). Without a stop
// condition (or t_max reached), offset = delta0 and x is the integrated state. At a stop condition, the offset
// carries t_e.d of (10) and x = x_e of (11).
template< class T, int N, time_frames::TimeScale S >
struct ArcEnd
{
    time_frames::Epoch< S > t{};
    T offset{};
    Vec< T, N > x{ Vec< T, N >::Zero() };
    bool stopped{ false };
};

namespace detail::events_impl
{

template< class T, int N >
[[nodiscard]] LUNORBIT_HD Vec< double, N > primal_state( const Vec< T, N >& x ) noexcept
{
    Vec< double, N > y;
    for ( Eigen::Index c = 0; c < N; ++c )
    {
        y[c] = primal( x[c] );
    }
    return y;
}

[[nodiscard]] LUNORBIT_HD constexpr std::int8_t side_of( double v ) noexcept
{
    if ( v > 0.0 )
    {
        return 1;
    }
    if ( v < 0.0 )
    {
        return -1;
    }
    return 0;
}

// Component j of the switching functions, as an event function.
template< class F >
struct SwitchingComponent
{
    const F* model{ nullptr };
    std::size_t j{ 0 };

    template< time_frames::TimeScale S, class Dt, class T, int N >
    [[nodiscard]] LUNORBIT_HD Expected< T, typename F::Error > operator()(
        const time_frames::Epoch< S >& t_ref, const Dt& dt, const Vec< T, N >& x ) const noexcept
    {
        auto s = model->switching( t_ref, dt, x );
        if ( !s )
        {
            return Unexpected{ s.error() };
        }
        return ( *s )[j];
    }
};

// d/dt g( t, x(t) ) = g_t + g_x . f (spec 0004 (10)) and |g_x|, from one evaluation with N + 1 dual columns.
struct EventRate
{
    double rate{ 0.0 };
    double gradient_norm{ 0.0 };
};

template< class E, class G, int N, time_frames::TimeScale S >
[[nodiscard]] LUNORBIT_HD Expected< EventRate, E > event_rate(
    const G& g, const time_frames::Epoch< S >& t, const Vec< double, N >& x, const Vec< double, N >& xdot ) noexcept
{
    constexpr auto columns = static_cast< std::size_t >( N ) + 1;
    using D = math::Dual< double, math::Static< columns > >;
    const auto v = g( t, D::variable( 0.0, columns - 1 ), math::seed< D >( x ) );
    if ( !v )
    {
        return Unexpected{ v.error() };
    }
    EventRate r{ .rate = v->d[columns - 1] };
    double norm2 = 0.0;
    for ( Eigen::Index c = 0; c < N; ++c )
    {
        const double gx = v->d[static_cast< std::size_t >( c )];
        r.rate = r.rate + gx * xdot[c];
        norm2 = norm2 + gx * gx;
    }
    r.gradient_norm = sqrt( norm2 );
    return r;
}

// |rate| < graze |g_x| |f|: the crossing is (nearly) tangential, and (10), (13) are ill-conditioned.
template< int N >
[[nodiscard]] LUNORBIT_HD bool grazing( const EventRate& r, const Vec< double, N >& xdot, double graze ) noexcept
{
    double f2 = 0.0;
    for ( Eigen::Index c = 0; c < N; ++c )
    {
        f2 = f2 + xdot[c] * xdot[c];
    }
    return r.rate == 0.0 || abs( r.rate ) < graze * r.gradient_norm * sqrt( f2 );
}

template< class E >
struct Failure
{
    IntegrationStatus status{ IntegrationStatus::Ok };
    E error{};
};

// A crossing candidate inside the step [t_n, t_n + Delta_n].
template< time_frames::TimeScale S >
struct Candidate
{
    bool found{ false };
    double theta{ 2.0 };
    // NOLINTNEXTLINE(readability-redundant-member-init): designated initialisers omit it (-Wmissing-field-initializers)
    time_frames::Duration offset{}; // event epoch - t_n
    EventRecord< S > event{};
    std::int8_t side{ 0 };
};

// The root of an event function on the step's dense output (spec 0003 (9)) between theta = 0 (value v0) and
// theta = 1 (value v1), and its exact epoch offset from t_n. Values only; v0, v1 of opposite signs or v1 == 0.
template< class E, class G, class T, int N, time_frames::TimeScale S >
[[nodiscard]] LUNORBIT_HD bool locate_root(
    const G& g, const Dop853Segment< T, N, S >& seg, double v0, double v1, const EventSettings& settings, double& theta,
    time_frames::Duration& offset, Failure< E >& failure ) noexcept
{
    theta = 1.0;
    if ( v1 != 0.0 )
    {
        bool failed = false;
        const auto value = [&]( double th ) noexcept
        {
            const auto v = g( seg.t, th * seg.h, dense_primal( seg, th ) );
            if ( !v )
            {
                failure.error = v.error();
                failed = true;
                return std::numeric_limits< double >::quiet_NaN(); // stops the search
            }
            return *v;
        };
        const math::BrentResult r =
            math::brent_root( value, 0.0, 1.0, v0, v1, settings.tol_t / abs( seg.h ), settings.max_evaluations );
        if ( !r.converged )
        {
            failure.status = failed ? IntegrationStatus::DynamicsFailed : IntegrationStatus::EventNotLocated;
            return false;
        }
        theta = r.x;
    }
    // The exact epoch, within [t_n, t_n + Delta_n].
    if ( theta >= 1.0 )
    {
        offset = seg.step;
        return true;
    }
    const auto d = time_frames::Duration::nearest( theta * seg.h );
    if ( !d )
    {
        failure.status = IntegrationStatus::EventNotLocated;
        return false;
    }
    const bool forward = seg.h > 0.0;
    offset = *d;
    if ( forward ? !( offset < seg.step ) : !( seg.step < offset ) )
    {
        offset = seg.step;
    }
    else if ( forward ? offset < time_frames::Duration{} : time_frames::Duration{} < offset )
    {
        offset = time_frames::Duration{};
    }
    return true;
}

// After a switch or at the start: the values and sides of all event functions at state.core.t. A function
// exactly on its surface keeps its previous side.
template< class F, class C, class T, int N, time_frames::TimeScale S, class Dt, class Mode, std::size_t M >
[[nodiscard]] LUNORBIT_HD bool refresh_values(
    const F& f, const C& stop, EventState< T, N, S, Dt, Mode, M >& state,
    Failure< typename F::Error >& failure ) noexcept
{
    const Vec< double, N > x = primal_state( state.core.x );
    if constexpr ( M > 0 )
    {
        const auto s = f.switching( state.core.t, 0.0, x );
        if ( !s )
        {
            failure = { IntegrationStatus::DynamicsFailed, s.error() };
            return false;
        }
        for ( std::size_t j = 0; j < M; ++j )
        {
            auto& fn = state.functions[j];
            fn.value = ( *s )[j];
            const std::int8_t side = side_of( fn.value );
            if ( side != 0 )
            {
                fn.side = side;
            }
        }
    }
    const auto one = [&]< std::size_t I >( std::integral_constant< std::size_t, I > /*index*/ )
    {
        const auto g = stop_condition< I >( stop ).g( state.core.t, 0.0, x );
        if ( !g )
        {
            failure = { IntegrationStatus::DynamicsFailed, g.error() };
            return false;
        }
        state.stops[I] = StopState{ .value = *g, .side = side_of( *g ) };
        return true;
    };
    return [&]< std::size_t... I >( std::index_sequence< I... > /*indices*/ )
    {
        return ( one( std::integral_constant< std::size_t, I >{} ) && ... );
    }( std::make_index_sequence< stop_count< C > >{} );
}

// Switching function j crossed zero at state.core.t: the new mode, the saltation of the derivative parts
// (spec 0004 (13)), and the new FSAL stage f+( t_s, x+ ).
template< class F, class C, class T, int N, time_frames::TimeScale S, class Dt, class Mode, std::size_t M >
[[nodiscard]] LUNORBIT_HD bool apply_switch(
    const F& f, const C& stop, const EventSettings& settings, const EventRecord< S >& event, std::int8_t side,
    EventState< T, N, S, Dt, Mode, M >& state, Failure< typename F::Error >& failure ) noexcept
{
    using E = F::Error;
    const Mode mode_after = f.next_mode( state.mode, event.index, event.rising );
    auto& core = state.core;
    if constexpr ( !std::same_as< T, math::PrimalOf< T > > && !continuous_switches< F > )
    {
        if ( settings.saltation )
        {
            // (13): x+.d = x-.d + ( f+ - f- ) s.d / sdot-, with s.d = s_x x-.d (+ s_t delta0.d) from the switching
            // function in T at the switch, and sdot- = s_t + s_x f- on value parts.
            const Vec< double, N > x = primal_state( core.x );
            const Vec< double, N > f_minus = primal_state( core.f );
            const auto f_plus = f( core.t, 0.0, x, mode_after );
            if ( !f_plus )
            {
                failure = { IntegrationStatus::DynamicsFailed, f_plus.error() };
                return false;
            }
            const SwitchingComponent< F > s_j{ .model = &f, .j = event.index };
            const auto s = s_j( core.t, core.delta0, core.x );
            if ( !s )
            {
                failure = { IntegrationStatus::DynamicsFailed, s.error() };
                return false;
            }
            const auto rate = event_rate< E >( s_j, core.t, x, f_minus );
            if ( !rate )
            {
                failure = { IntegrationStatus::DynamicsFailed, rate.error() };
                return false;
            }
            if ( grazing( *rate, f_minus, settings.graze ) )
            {
                failure = { IntegrationStatus::GrazingEvent, E{} };
                return false;
            }
            const T ds = ( *s - primal( *s ) ) / rate->rate;
            core.x += ( *f_plus - f_minus ) * ds;
        }
    }
    auto f_new = f( core.t, core.delta0, core.x, mode_after );
    ++core.evaluations;
    if ( !f_new )
    {
        failure = { IntegrationStatus::DynamicsFailed, f_new.error() };
        return false;
    }
    core.f = std::move( *f_new );
    state.mode = mode_after;
    if ( !refresh_values( f, stop, state, failure ) )
    {
        return false;
    }
    auto& fn = state.functions[event.index];
    fn.side = side;
    fn.last_switch = core.t;
    fn.has_switched = true;
    ++state.switches;
    return true;
}

template< class F, class C, class T, int N, time_frames::TimeScale S, class Dt, class Mode, std::size_t M >
[[nodiscard]] LUNORBIT_HD bool apply_event(
    const F& f, const C& stop, const EventSettings& settings, const EventRecord< S >& event, std::int8_t side,
    EventState< T, N, S, Dt, Mode, M >& state, Failure< typename F::Error >& failure ) noexcept
{
    state.pending = false;
    if ( event.kind == EventKind::Stopped )
    {
        state.stopped = true;
        state.stopped_by = static_cast< std::uint8_t >( event.index );
        return true;
    }
    if ( !apply_switch( f, stop, settings, event, side, state, failure ) )
    {
        return false;
    }
    if ( state.h_resume != 0.0 )
    {
        state.core.h = state.h_resume;
        state.h_resume = 0.0;
    }
    return true;
}

[[nodiscard]] LUNORBIT_HD constexpr bool passes( Crossing filter, bool rising ) noexcept
{
    return filter == Crossing::Either || ( filter == Crossing::Rising ) == rising;
}

// Keeps the earliest crossing (smallest theta); ties_win: this one wins a tie (the stop condition).
template< time_frames::TimeScale S >
LUNORBIT_HD void consider( Candidate< S >& best, const Candidate< S >& c, bool ties_win ) noexcept
{
    if ( !best.found || c.theta < best.theta || ( ties_win && c.theta == best.theta ) )
    {
        best = c;
    }
}

// The side after a crossing from s0 to the end value with side s1 (s1 == 0: the root is the step end).
[[nodiscard]] LUNORBIT_HD constexpr std::int8_t side_after( std::int8_t s0, std::int8_t s1 ) noexcept
{
    return s1 != 0 ? s1 : static_cast< std::int8_t >( -s0 );
}

// Crossings of the switching functions in the accepted step from `before` (t_n) to `after` (t_{n+1}, on the
// dense output `seg`); updates the values and sides in `after`.
template< class F, class T, int N, time_frames::TimeScale S, class Dt, class Mode, std::size_t M >
[[nodiscard]] LUNORBIT_HD bool find_switch(
    const F& f, const EventSettings& settings, const EventState< T, N, S, Dt, Mode, M >& before,
    const Dop853Segment< T, N, S >& seg, const Vec< double, N >& x_end, EventState< T, N, S, Dt, Mode, M >& after,
    Candidate< S >& best, Failure< typename F::Error >& failure ) noexcept
{
    using E = F::Error;
    const auto s_end = f.switching( after.core.t, 0.0, x_end );
    if ( !s_end )
    {
        failure = { IntegrationStatus::DynamicsFailed, s_end.error() };
        return false;
    }
    for ( std::size_t j = 0; j < M; ++j )
    {
        const SwitchingState< S >& fn0 = before.functions[j];
        const double v1 = ( *s_end )[j];
        const std::int8_t s1 = side_of( v1 );
        after.functions[j].value = v1;
        after.functions[j].side = s1 != 0 ? s1 : fn0.side;
        // No crossing: on the surface at the start, same side, or (just after a switch) a residual of the old
        // side at t_n, which gives no bracket.
        if ( fn0.side == 0 || s1 == fn0.side || side_of( fn0.value ) != fn0.side )
        {
            continue;
        }
        Candidate< S > c{ .found = true };
        const SwitchingComponent< F > s_j{ .model = &f, .j = j };
        if ( !locate_root< E >( s_j, seg, fn0.value, v1, settings, c.theta, c.offset, failure ) )
        {
            return false;
        }
        const time_frames::Epoch< S > t_root = seg.t + c.offset;
        if ( fn0.has_switched && abs( ( t_root - fn0.last_switch ).to_seconds() ) < settings.cooldown )
        {
            continue; // cooldown (chattering at a grazing configuration)
        }
        c.side = side_after( fn0.side, s1 );
        c.event = EventRecord< S >{ .t = t_root,
                                    .kind = EventKind::Switched,
                                    .index = static_cast< std::uint32_t >( j ),
                                    .rising = seg.h > 0.0 ? c.side > 0 : c.side < 0 };
        consider( best, c, false );
    }
    return true;
}

// A crossing of stop condition I in the same step; updates its value and side in `after`.
template<
    std::size_t I, class F, class C, class T, int N, time_frames::TimeScale S, class Dt, class Mode, std::size_t M >
[[nodiscard]] LUNORBIT_HD bool find_stop(
    const C& stop, const EventSettings& settings, const EventState< T, N, S, Dt, Mode, M >& before,
    const Dop853Segment< T, N, S >& seg, const Vec< double, N >& x_end, EventState< T, N, S, Dt, Mode, M >& after,
    Candidate< S >& best, Failure< typename F::Error >& failure ) noexcept
{
    using E = F::Error;
    const auto& condition = stop_condition< I >( stop );
    const auto g_end = condition.g( after.core.t, 0.0, x_end );
    if ( !g_end )
    {
        failure = { IntegrationStatus::DynamicsFailed, g_end.error() };
        return false;
    }
    const std::int8_t s0 = before.stops[I].side;
    const std::int8_t s1 = side_of( *g_end );
    after.stops[I] = StopState{ .value = *g_end, .side = s1 };
    if ( s0 == 0 || s1 == s0 )
    {
        return true;
    }
    Candidate< S > c{ .found = true, .side = side_after( s0, s1 ) };
    const bool rising = seg.h > 0.0 ? c.side > 0 : c.side < 0;
    if ( !passes( condition.crossing, rising ) )
    {
        return true;
    }
    if ( !locate_root< E >( condition.g, seg, before.stops[I].value, *g_end, settings, c.theta, c.offset, failure ) )
    {
        return false;
    }
    c.event = EventRecord< S >{
        .t = seg.t + c.offset, .kind = EventKind::Stopped, .index = static_cast< std::uint32_t >( I ), .rising = rising
    };
    if ( abs( ( c.event.t - before.start ).to_seconds() ) >= settings.cooldown )
    {
        consider( best, c, true ); // not a residual at the arc start
    }
    return true;
}

// Event search in the accepted step from `before` (t_n) to `after` (t_{n+1}), on the dense output `seg`.
template< class F, class C, class T, int N, time_frames::TimeScale S, class Dt, class Mode, std::size_t M >
[[nodiscard]] LUNORBIT_HD bool find_event(
    const F& f, const C& stop, const EventSettings& settings, const EventState< T, N, S, Dt, Mode, M >& before,
    const Dop853Segment< T, N, S >& seg, EventState< T, N, S, Dt, Mode, M >& after, Candidate< S >& best,
    Failure< typename F::Error >& failure ) noexcept
{
    const Vec< double, N > x_end = primal_state( after.core.x );
    if constexpr ( M > 0 )
    {
        if ( !find_switch( f, settings, before, seg, x_end, after, best, failure ) )
        {
            return false;
        }
    }
    return [&]< std::size_t... I >( std::index_sequence< I... > /*indices*/ )
    {
        return ( find_stop< I, F >( stop, settings, before, seg, x_end, after, best, failure ) && ... );
    }( std::make_index_sequence< stop_count< C > >{} );
}

// Spec 0004 (10), (11) for the stop condition that ended the arc, added to `end`.
template< class G, class E, class T, int N, time_frames::TimeScale S, class Dt, class Mode, std::size_t M >
[[nodiscard]] LUNORBIT_HD bool stop_offset(
    const StopCondition< G >& condition, const EventSettings& events, const EventState< T, N, S, Dt, Mode, M >& state,
    ArcEnd< T, N, S >& end, Failure< E >& failure ) noexcept
{
    const auto& core = state.core;
    const auto g = condition.g( core.t, core.delta0, core.x );
    if ( !g )
    {
        failure = { IntegrationStatus::DynamicsFailed, g.error() };
        return false;
    }
    const Vec< double, N > x = primal_state( core.x );
    const Vec< double, N > xdot = primal_state( core.f );
    const auto rate = event_rate< E >( condition.g, core.t, x, xdot );
    if ( !rate )
    {
        failure = { IntegrationStatus::DynamicsFailed, rate.error() };
        return false;
    }
    if ( grazing( *rate, xdot, events.graze ) )
    {
        failure = { IntegrationStatus::GrazingEvent, E{} };
        return false;
    }
    const T tau = -( *g - primal( *g ) ) / rate->rate; // (10), value 0
    end.offset = end.offset + tau;
    end.x = core.x + core.f * tau; // (11)
    return true;
}

template< class E >
[[nodiscard]] LUNORBIT_HD IntegrationError< E > to_integration_error( const Failure< E >& f ) noexcept
{
    return IntegrationError< E >{ .status = f.status, .dynamics = f.error };
}

} // namespace detail::events_impl

// Initial event state: dop853_start in mode0, and the values of the event functions at t0.
template< class F, class C, class T, int N, time_frames::TimeScale S, class Dt >
    requires SwitchedDynamics< F, T, Dt, N, S > && std::same_as< math::PrimalOf< T >, double >
[[nodiscard]] LUNORBIT_HD auto dop853_event_start(
    const F& f, const Dop853Settings& settings, const EventSettings& events, const C& stop,
    const time_frames::Epoch< S >& t0, const Vec< T, N >& x0, const time_frames::Epoch< S >& t_max, const Dt& delta0,
    const typename F::Mode& mode0 ) noexcept
    -> Expected< EventState< T, N, S, Dt, typename F::Mode, F::switch_count >, IntegrationError< typename F::Error > >
{
    using E = F::Error;
    using namespace detail::events_impl;
    if ( !is_valid( events ) )
    {
        return Unexpected{ IntegrationError< E >{ .status = IntegrationStatus::InvalidSettings } };
    }
    const auto core = dop853_start( InMode< F >{ .model = &f, .mode = mode0 }, settings, t0, x0, t_max, delta0 );
    if ( !core )
    {
        return Unexpected{ core.error() };
    }
    EventState< T, N, S, Dt, typename F::Mode, F::switch_count > state{ .core = *core, .start = t0, .mode = mode0 };
    Failure< E > failure{};
    if ( !refresh_values( f, stop, state, failure ) )
    {
        return Unexpected{ to_integration_error( failure ) };
    }
    return state;
}

// One step with event handling (ADR-0028 step function). Returns the new state; `accepted` tells whether a step
// ended at state.core.t (its dense output is in `dense`), and `event` the event applied there. A step that
// contains an event is discarded (accepted == false): the state goes back to t_n with the event pending, and
// the following steps end exactly at the event epoch.
template< class F, class C, class T, int N, time_frames::TimeScale S, class Dt, class Mode, std::size_t M >
    requires SwitchedDynamics< F, T, Dt, N, S > && std::same_as< Mode, typename F::Mode > && ( M == F::switch_count )
[[nodiscard]] LUNORBIT_HD Expected< EventStep< T, N, S, Dt, Mode, M >, IntegrationError< typename F::Error > >
dop853_event_step(
    const F& f, const Dop853Settings& settings, const EventSettings& events, const C& stop,
    const time_frames::Epoch< S >& t_max, const EventState< T, N, S, Dt, Mode, M >& state, Dop853Workspace< T, N >& ws,
    Dop853Segment< T, N, S >& dense ) noexcept
{
    using E = F::Error;
    using namespace detail::events_impl;
    EventStep< T, N, S, Dt, Mode, M > out{ .state = state };
    if ( state.stopped )
    {
        return out;
    }
    Failure< E > failure{};
    const InMode< F > in_mode{ .model = &f, .mode = state.mode };

    if ( state.pending )
    {
        // Re-take the integration from t_n to the event epoch (usually one clipped step), then apply the event.
        const time_frames::Epoch< S > t_event = state.pending_event.t;
        if ( state.core.t != t_event )
        {
            const auto r = dop853_step( in_mode, settings, t_event, state.core, ws, &dense );
            if ( !r )
            {
                return Unexpected{ r.error() };
            }
            out.state.core = r->state;
            out.accepted = r->accepted;
            if ( !r->accepted || r->state.t != t_event )
            {
                return out;
            }
        }
        if ( !apply_event( f, stop, events, state.pending_event, state.pending_side, out.state, failure ) )
        {
            return Unexpected{ to_integration_error( failure ) };
        }
        out.event = state.pending_event;
        return out;
    }

    const auto r = dop853_step( in_mode, settings, t_max, state.core, ws, &dense );
    if ( !r )
    {
        return Unexpected{ r.error() };
    }
    out.state.core = r->state;
    if ( !r->accepted )
    {
        return out;
    }
    out.accepted = true;

    Candidate< S > best{};
    if ( !find_event( f, stop, events, state, dense, out.state, best, failure ) )
    {
        return Unexpected{ to_integration_error( failure ) };
    }
    if ( !best.found )
    {
        return out;
    }
    if ( best.offset == dense.step )
    {
        // The root is the step's end epoch: apply the event to the new state directly.
        if ( !apply_event( f, stop, events, best.event, best.side, out.state, failure ) )
        {
            return Unexpected{ to_integration_error( failure ) };
        }
        out.event = best.event;
        return out;
    }
    // Discard the step; integrate to the event epoch next (spec 0003, "Events").
    out.state = state;
    out.state.core.evaluations = r->state.evaluations;
    out.state.pending = true;
    out.state.pending_event = best.event;
    out.state.pending_side = best.side;
    out.state.h_resume = r->state.h;
    ++out.state.discarded;
    out.accepted = false;
    return out;
}

// Integrates until the stop condition or t_max. sink( const Dop853Segment& ) receives every accepted step,
// on_event( const EventRecord& ) every applied event.
template<
    class F, class C, class T, int N, time_frames::TimeScale S, class Dt, class Mode, std::size_t M, class Sink,
    class OnEvent >
    requires SwitchedDynamics< F, T, Dt, N, S > && std::invocable< Sink&, const Dop853Segment< T, N, S >& > &&
             std::invocable< OnEvent&, const EventRecord< S >& >
[[nodiscard]] LUNORBIT_HD Expected< EventState< T, N, S, Dt, Mode, M >, IntegrationError< typename F::Error > >
dop853_integrate_events(
    const F& f, const Dop853Settings& settings, const EventSettings& events, const C& stop,
    const time_frames::Epoch< S >& t_max, EventState< T, N, S, Dt, Mode, M > state, Dop853Workspace< T, N >& ws,
    Sink sink, OnEvent on_event ) noexcept
{
    using E = F::Error;
    Dop853Segment< T, N, S > segment{};
    while ( !state.stopped && ( state.pending || state.core.t != t_max ) )
    {
        if ( state.core.accepted + state.core.rejected + state.discarded >= settings.max_steps )
        {
            return Unexpected{ IntegrationError< E >{ .status = IntegrationStatus::TooManySteps } };
        }
        auto r = dop853_event_step( f, settings, events, stop, t_max, state, ws, segment );
        if ( !r )
        {
            return Unexpected{ r.error() };
        }
        if ( r->accepted )
        {
            sink( std::as_const( segment ) );
        }
        if ( r->event.kind != EventKind::None )
        {
            on_event( std::as_const( r->event ) );
        }
        state = std::move( r->state );
    }
    return state;
}

// The end of the arc (spec 0004 (10), (11)). At a stop condition, with derivative parts:
//   t_e.d = -( g.d ) / gdot,  gdot = g_t + g_x . f,  x_e.d = x( t_e ).d + f t_e.d,
// with g evaluated in T at the integrated end state (its derivative part includes g_t delta0.d), and gdot on
// value parts. Grazing crossings (|gdot| < graze |g_x| |f|) are an error. Value parts are unchanged.
template< class F, class C, class T, int N, time_frames::TimeScale S, class Dt, class Mode, std::size_t M >
    requires SwitchedDynamics< F, T, Dt, N, S >
[[nodiscard]] LUNORBIT_HD Expected< ArcEnd< T, N, S >, IntegrationError< typename F::Error > > dop853_arc_end(
    const F& /*f*/, const EventSettings& events, const C& stop,
    const EventState< T, N, S, Dt, Mode, M >& state ) noexcept
{
    using E = F::Error;
    using namespace detail::events_impl;
    const auto& core = state.core;
    ArcEnd< T, N, S > end{ .t = core.t, .offset = core.delta0, .x = core.x, .stopped = state.stopped };
    if constexpr ( has_stop_condition< C > && !std::same_as< T, math::PrimalOf< T > > )
    {
        if ( state.stopped )
        {
            Failure< E > failure{};
            const auto one = [&]< std::size_t I >( std::integral_constant< std::size_t, I > /*index*/ )
            {
                return I != state.stopped_by || stop_offset( stop_condition< I >( stop ), events, state, end, failure );
            };
            const bool ok = [&]< std::size_t... I >( std::index_sequence< I... > /*indices*/ )
            {
                return ( one( std::integral_constant< std::size_t, I >{} ) && ... );
            }( std::make_index_sequence< stop_count< C > >{} );
            if ( !ok )
            {
                return Unexpected{ to_integration_error( failure ) };
            }
        }
    }
    return end;
}

// dop853_integrate for dynamics with contacts (spec 0014): with contacts, the event loop (no stop condition)
// ends steps exactly at them and goes on; otherwise plain dop853_integrate. The result is the state at t_max.
template< class F, class T, int N, time_frames::TimeScale S, class Dt, class Sink >
    requires Dynamics< F, T, Dt, N, S > && std::invocable< Sink&, const Dop853Segment< T, N, S >& >
[[nodiscard]] LUNORBIT_HD Expected< Dop853State< T, N, S, Dt >, IntegrationError< typename F::Error > >
dop853_integrate_contacts(
    const F& f, const Dop853Settings& settings, const time_frames::Epoch< S >& t_max, Dop853State< T, N, S, Dt > state,
    Dop853Workspace< T, N >& ws, Sink sink ) noexcept
{
    if constexpr ( ContactDynamics< F > && SwitchedDynamics< F, T, Dt, N, S > )
    {
        if ( f.has_contacts() )
        {
            using namespace detail::events_impl;
            using Mode = F::Mode;
            const time_frames::Epoch< S > t0 = state.t;
            EventState< T, N, S, Dt, Mode, F::switch_count > events{ .core = std::move( state ),
                                                                     .start = t0,
                                                                     .mode = Mode{} };
            Failure< typename F::Error > failure{};
            if ( !refresh_values( f, NoStop{}, events, failure ) )
            {
                return Unexpected{ to_integration_error( failure ) };
            }
            auto end = dop853_integrate_events(
                f, settings, EventSettings{}, NoStop{}, t_max, std::move( events ), ws, sink,
                []( const EventRecord< S >& /*event*/ ) {} );
            if ( !end )
            {
                return Unexpected{ end.error() };
            }
            return std::move( end->core );
        }
    }
    return dop853_integrate( f, settings, t_max, std::move( state ), ws, sink );
}

// The state at the exact epoch t from the state x at t + offset (offset value 0): x - f( t, x ) offset, to first
// order (spec 0004 (8b): chi = dx/dt0|_tau - xdot). f on value parts.
template< class F, class T, int N, time_frames::TimeScale S, class Off >
    requires Dynamics< F, double, double, N, S >
[[nodiscard]] LUNORBIT_HD Expected< Vec< T, N >, typename F::Error > at_exact_epoch(
    const F& f, const time_frames::Epoch< S >& t, const Off& offset, const Vec< T, N >& x ) noexcept
{
    const auto xdot = f( t, 0.0, detail::events_impl::primal_state( x ) );
    if ( !xdot )
    {
        return Unexpected{ xdot.error() };
    }
    const Vec< T, N > y = x - *xdot * offset;
    return y;
}

} // namespace lunorbit::dynamics
