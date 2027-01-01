// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Integration in one call (tier H; the analysis of the user interface for derivatives and integration):
//
//   const auto sol = lunorbit::integrate( f, t0, x0, t1 );                                   // defaults
//   const auto sol = lunorbit::integrate( f, t0, x0, t1, { .rtol = 1e-10, .atol = 1e-10 } );
//   const auto sol = lunorbit::integrate( f, t0, x0, t1, options, lunorbit::stop_at( g, Crossing::Rising ), ... );
//   sol->state( t );  sol->end;  sol->events;  lunorbit::find_events( *sol, h, Crossing::Either );
//
// - f is any callable f( x ), f( t, x ) or f( t_ref, dt, x ) (spec 0003 (8)), generic over the scalar types,
//   returning the derivative vector or Expected< vector, E > when it can fail. Event functions g take the same
//   forms and return a scalar.
// - Times are doubles (seconds; f( t, x ) receives t) or epochs (Epoch< S >; f( t, x ) receives the seconds
//   since t0, the native form the exact epoch and offset).
// - Derivatives come from the type of x0: seed it with dual numbers (lunorbit::ad, lunorbit::math::seed).
// - Stop conditions end the integration at their first crossing; events that do not change the integration
//   are found afterwards on the stored solution with find_events.
#include <cmath>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <limits>
#include <optional>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "lunorbit/dynamics/dop853.hpp"
#include "lunorbit/dynamics/events.hpp"
#include "lunorbit/dynamics/host/trajectory.hpp"
#include "lunorbit/dynamics/integration.hpp"
#include "lunorbit/expected.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/real.hpp"
#include "lunorbit/math/roots.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/epoch.hpp"

namespace lunorbit::dynamics
{

struct Options
{
    double rtol{ 1e-12 };
    double atol{ 1e-12 };
    double h_max{ 0.0 };                 // largest step [s]; 0: no limit (2^30 s)
    double h_initial{ 0.0 };             // first step [s]; 0: automatic
    std::int64_t max_steps{ 1'000'000 }; // accepted plus rejected steps
    double event_tolerance{ 1e-9 };      // accuracy of event epochs [s]
    std::size_t reserve{ 1024 };         // expected number of steps (stored trajectory)
};

// DOP853's settings of an integration with `options` (the rest DOP853's defaults).
[[nodiscard]] inline Dop853Settings dop853_settings( const Options& options ) noexcept
{
    return Dop853Settings{ .rtol = options.rtol,
                           .atol = options.atol,
                           .h_max = options.h_max,
                           .h_initial = options.h_initial,
                           .max_steps = options.max_steps };
}

// A stop condition: the integration ends at the first crossing of g in the given direction (along increasing
// time); a root at the initial epoch does not count.
template< class G >
struct StopAt
{
    G g;
    Crossing crossing{ Crossing::Either };
};

template< class G >
[[nodiscard]] StopAt< G > stop_at( G g, Crossing crossing = Crossing::Either )
{
    return StopAt< G >{ .g = std::move( g ), .crossing = crossing };
}

// The result of integrate().
template< class T, int N, time_frames::TimeScale S >
struct Solution
{
    Trajectory< T, N, S > trajectory;       // every step, with its dense output
    ArcEnd< T, N, S > end;                  // final epoch and state; with derivatives, spec 0004 (10), (11)
    std::vector< EventRecord< S > > events; // the stop condition that ended the integration, if any
    time_frames::Epoch< S > origin;         // time zero of the double times
    std::int64_t steps{ 0 };                // accepted steps
    std::int64_t rejected{ 0 };
    std::int64_t evaluations{ 0 }; // right-hand side evaluations

    // The state at an epoch, or at a time in seconds since the origin, of the integrated interval.
    [[nodiscard]] std::expected< Vec< T, N >, Error > state( const time_frames::Epoch< S >& t ) const
    {
        return trajectory.state( t );
    }

    [[nodiscard]] std::expected< Vec< T, N >, Error > state( double t ) const
    {
        const auto d = time_frames::Duration::nearest( t );
        if ( !d )
        {
            return std::unexpected{ Error{ .component = "dynamics.integrate", .message = "time out of range" } };
        }
        return trajectory.state( origin + *d );
    }

    // Seconds since the origin.
    [[nodiscard]] double time( const time_frames::Epoch< S >& t ) const { return ( t - origin ).to_seconds(); }

    [[nodiscard]] bool stopped() const noexcept { return end.stopped; }
};

namespace detail::integrate_impl
{

template< class R >
struct ExpectedTraits
{
    static constexpr bool is_expected = false;
};

template< class V, class E >
struct ExpectedTraits< Expected< V, E > >
{
    static constexpr bool is_expected = true;
    using Error = E;
};

// Calls a user function in whichever form it has: f( t_ref, dt, x ), f( t, x ) or f( x ); t is the seconds since
// `origin` plus dt.
template< class F, time_frames::TimeScale S, class Dt, class X >
decltype( auto ) call(
    const F& f, const time_frames::Epoch< S >& origin, const time_frames::Epoch< S >& t_ref, const Dt& dt, const X& x )
{
    if constexpr ( requires { f( t_ref, dt, x ); } )
    {
        return f( t_ref, dt, x );
    }
    else if constexpr ( requires { f( ( t_ref - origin ).to_seconds() + dt, x ); } )
    {
        return f( ( t_ref - origin ).to_seconds() + dt, x );
    }
    else
    {
        static_assert(
            requires { f( x ); }, "lunorbit::integrate: f must be callable as f( x ), f( t, x ) or f( t_ref, dt, x )" );
        return f( x );
    }
}

// The error type of a user function: E if it returns Expected< ..., E >, else NoError.
template< class F, time_frames::TimeScale S, int N >
using ErrorOf = decltype( []
{
    using R = std::remove_cvref_t< decltype( call(
        std::declval< const F& >(), time_frames::Epoch< S >{}, time_frames::Epoch< S >{}, 0.0,
        std::declval< const Vec< double, N >& >() ) ) >;
    if constexpr ( ExpectedTraits< R >::is_expected )
    {
        return typename ExpectedTraits< R >::Error{};
    }
    else
    {
        return NoError{};
    }
}() );

// The right-hand side in the integrator's form, f( t_ref, dt, x ) -> Expected< Vec< T, N >, Error >.
template< class F, time_frames::TimeScale S, int N >
struct Rhs
{
    using Error = ErrorOf< F, S, N >;
    const F* f{ nullptr };
    time_frames::Epoch< S > origin;

    template< math::Real Dt, math::Real T >
    Expected< Vec< T, N >, Error > operator()(
        const time_frames::Epoch< S >& t_ref, const Dt& dt, const Vec< T, N >& x ) const
    {
        return to_result( call( *f, origin, t_ref, dt, x ) ); // within one full-expression: x is alive
    }

    template< class R >
    static auto to_result( const R& r )
    {
        if constexpr ( ExpectedTraits< R >::is_expected )
        {
            using T = std::remove_cvref_t< decltype( ( *r )[0] ) >;
            if ( !r )
            {
                return Expected< Vec< T, N >, Error >{ Unexpected{ r.error() } };
            }
            return Expected< Vec< T, N >, Error >{ Vec< T, N >{ *r } };
        }
        else
        {
            using T = std::remove_cvref_t< decltype( r[0] ) >;
            return Expected< Vec< T, N >, Error >{ Vec< T, N >{ r } };
        }
    }
};

// A function with shadow contacts (a model with SRP and occulters, spec 0014) as a switched model: its contacts end
// the steps, as in every model-level propagation.
template< class F, time_frames::TimeScale S, int N >
struct ContactRhs
{
    using Error = ErrorOf< F, S, N >;
    using Mode = F::Mode;
    static constexpr std::size_t switch_count = F::switch_count;
    static constexpr bool continuous_switches = true;
    const Rhs< F, S, N >* rhs{ nullptr };

    template< math::Real Dt, math::Real T >
    Expected< Vec< T, N >, Error > operator()(
        const time_frames::Epoch< S >& t_ref, const Dt& dt, const Vec< T, N >& x, const Mode& /*mode*/ ) const
    {
        return ( *rhs )( t_ref, dt, x );
    }

    template< math::Real Dt, math::Real T >
    auto switching( const time_frames::Epoch< S >& t_ref, const Dt& dt, const Vec< T, N >& x ) const
    {
        return rhs->f->switching( t_ref, dt, x );
    }

    [[nodiscard]] static Mode next_mode( const Mode& m, std::size_t /*j*/, bool /*rising*/ ) noexcept { return m; }
};

// An event function in the stop-condition form, g( t_ref, dt, x ) -> Expected< T, E >.
template< class G, time_frames::TimeScale S, class E >
struct EventFn
{
    const G* g{ nullptr };
    time_frames::Epoch< S > origin;

    template< math::Real Dt, math::Real T, int N >
    Expected< T, E > operator()( const time_frames::Epoch< S >& t_ref, const Dt& dt, const Vec< T, N >& x ) const
    {
        const auto r = call( *g, origin, t_ref, dt, x );
        using R = std::remove_cvref_t< decltype( r ) >;
        if constexpr ( ExpectedTraits< R >::is_expected )
        {
            static_assert(
                std::same_as< typename ExpectedTraits< R >::Error, E >,
                "lunorbit::integrate: an event function that can fail must share the error type of f" );
            if ( !r )
            {
                return Unexpected{ r.error() };
            }
            return T{ *r };
        }
        else
        {
            return T{ r };
        }
    }
};

template< class Stops, class F, int N, time_frames::TimeScale S, class T >
std::expected< Solution< T, N, S >, Error > run(
    const F& f, const time_frames::Epoch< S >& origin, const time_frames::Epoch< S >& t0, const Vec< T, N >& x0,
    const time_frames::Epoch< S >& t1, const Options& options, const Stops& stops )
{
    const Rhs< F, S, N > rhs{ .f = &f, .origin = origin };
    const Dop853Settings settings = dop853_settings( options );
    const EventSettings events{ .tol_t = options.event_tolerance, .cooldown = 10.0 * options.event_tolerance };
    const auto solution = [&]( auto arc ) -> std::expected< Solution< T, N, S >, Error >
    {
        if ( !arc )
        {
            return std::unexpected{ arc.error() };
        }
        const auto& core = arc->state.core;
        std::erase_if( arc->events, []( const EventRecord< S >& e ) { return e.kind != EventKind::Stopped; } );
        return Solution< T, N, S >{ .trajectory = std::move( arc->trajectory ),
                                    .end = arc->end,
                                    .events = std::move( arc->events ),
                                    .origin = origin,
                                    .steps = core.accepted,
                                    .rejected = core.rejected,
                                    .evaluations = core.evaluations };
    };
    if constexpr ( ContactDynamics< F > )
    {
        if ( f.has_contacts() )
        {
            const ContactRhs< F, S, N > switched{ .rhs = &rhs };
            return solution( propagate_events(
                switched, settings, events, stops, t0, x0, t1, 0.0, typename F::Mode{}, options.reserve ) );
        }
    }
    return solution( propagate_events(
        Unswitched< Rhs< F, S, N > >{ .model = &rhs }, settings, events, stops, t0, x0, t1, 0.0, NoMode{},
        options.reserve ) );
}

template< class F, int N, time_frames::TimeScale S, class T, class... G >
std::expected< Solution< T, N, S >, Error > integrate_epochs(
    const F& f, const time_frames::Epoch< S >& origin, const time_frames::Epoch< S >& t0, const Vec< T, N >& x0,
    const time_frames::Epoch< S >& t1, const Options& options, const StopAt< G >&... stops )
{
    using E = ErrorOf< F, S, N >;
    if constexpr ( sizeof...( G ) == 0 )
    {
        return run( f, origin, t0, x0, t1, options, NoStop{} );
    }
    else
    {
        static_assert( sizeof...( G ) <= max_stop_conditions, "lunorbit::integrate: at most 8 stop conditions" );
        return run(
            f, origin, t0, x0, t1, options,
            stop_conditions(
                StopCondition< EventFn< G, S, E > >{ .g = EventFn< G, S, E >{ .g = &stops.g, .origin = origin },
                                                     .crossing = stops.crossing }... ) );
    }
}

} // namespace detail::integrate_impl

// Integrates x0 from t0 to t1 (epochs). f( t, x ) receives the seconds since t0.
template< class F, int N, time_frames::TimeScale S, class T, class... G >
    requires math::Real< T >
[[nodiscard]] std::expected< Solution< T, N, S >, Error > integrate(
    const F& f, const time_frames::Epoch< S >& t0, const Vec< T, N >& x0, const time_frames::Epoch< S >& t1,
    const Options& options = {}, const StopAt< G >&... stops )
{
    return detail::integrate_impl::integrate_epochs( f, t0, t0, x0, t1, options, stops... );
}

// Integrates x0 from t0 to t1 (seconds). f( t, x ) receives t.
template< class F, int N, class T, class... G >
    requires math::Real< T >
[[nodiscard]] std::expected< Solution< T, N, time_frames::TimeScale::TT >, Error > integrate(
    const F& f, double t0, const Vec< T, N >& x0, double t1, const Options& options = {}, const StopAt< G >&... stops )
{
    using Epoch = time_frames::Epoch< time_frames::TimeScale::TT >;
    const auto d0 = time_frames::Duration::nearest( t0 );
    const auto d1 = time_frames::Duration::nearest( t1 );
    if ( !d0 || !d1 )
    {
        return std::unexpected{ Error{ .component = "dynamics.integrate", .message = "time out of range" } };
    }
    const Epoch origin{};
    return detail::integrate_impl::integrate_epochs( f, origin, origin + *d0, x0, origin + *d1, options, stops... );
}

// A crossing found on a solution.
template< time_frames::TimeScale S >
struct Found
{
    time_frames::Epoch< S > t;
    double time{ 0.0 }; // seconds since the solution's origin
    bool rising{ false };
};

// The crossings of g on a stored solution, in the given direction (along increasing time), located on the
// dense output to `tolerance` seconds. Each step is searched in `subdivisions` parts, so that two crossings
// within one step are found when they fall into different parts.
namespace detail::integrate_impl
{

// g on the dense output of a segment at theta (value parts), NaN when g fails.
template< class G, class T, int N, time_frames::TimeScale S >
double event_value(
    const G& g, const time_frames::Epoch< S >& origin, const Dop853Segment< T, N, S >& seg, double theta )
{
    const auto r = call( g, origin, seg.t, theta * seg.h, dense_primal( seg, theta ) );
    using R = std::remove_cvref_t< decltype( r ) >;
    if constexpr ( ExpectedTraits< R >::is_expected )
    {
        return r ? static_cast< double >( *r ) : std::numeric_limits< double >::quiet_NaN();
    }
    else
    {
        return static_cast< double >( r );
    }
}

// The crossing of g in the part [a, b] of a segment, if there is one in the requested direction.
template< class G, class T, int N, time_frames::TimeScale S >
std::expected< std::optional< Found< S > >, Error > find_in_part(
    const G& g, const Solution< T, N, S >& sol, const Dop853Segment< T, N, S >& seg, double a, double b,
    Crossing crossing, double tolerance )
{
    const auto value = [&]( double theta ) { return event_value( g, sol.origin, seg, theta ); };
    const double va = value( a );
    const double vb = value( b );
    if ( std::isnan( va ) || std::isnan( vb ) )
    {
        return std::unexpected{ Error{ .component = "dynamics.find_events", .message = "the event function failed" } };
    }
    // A crossing starts strictly on one side; a root exactly at a part's end belongs to that part.
    if ( va == 0.0 || ( ( va > 0.0 ) == ( vb > 0.0 ) && vb != 0.0 ) )
    {
        return std::optional< Found< S > >{};
    }
    const bool rising = seg.h > 0.0 ? vb > va : vb < va;
    if ( crossing != Crossing::Either && ( crossing == Crossing::Rising ) != rising )
    {
        return std::optional< Found< S > >{};
    }
    const auto root = math::brent_root( value, a, b, va, vb, tolerance / abs( seg.h ), 100 );
    const auto offset = time_frames::Duration::nearest( root.x * seg.h );
    if ( !root.converged || !offset )
    {
        return std::unexpected{ Error{ .component = "dynamics.find_events", .message = "root not located" } };
    }
    const time_frames::Epoch< S > t = seg.t + *offset;
    return std::optional< Found< S > >{ Found< S >{ .t = t, .time = sol.time( t ), .rising = rising } };
}

} // namespace detail::integrate_impl

// The crossings of g on a stored solution, in the given direction (along increasing time), located on the
// dense output to `tolerance` seconds. Each step is searched in `subdivisions` parts, so that two crossings
// within one step are found when they fall into different parts.
template< class T, int N, time_frames::TimeScale S, class G >
[[nodiscard]] std::expected< std::vector< Found< S > >, Error > find_events(
    const Solution< T, N, S >& sol, const G& g, Crossing crossing = Crossing::Either, double tolerance = 1e-9,
    int subdivisions = 1 )
{
    std::vector< Found< S > > out;
    const int parts = subdivisions < 1 ? 1 : subdivisions;
    for ( const auto& seg : sol.trajectory.segments )
    {
        for ( int k = 0; k < parts; ++k )
        {
            const auto found = detail::integrate_impl::find_in_part(
                g, sol, seg, static_cast< double >( k ) / parts, static_cast< double >( k + 1 ) / parts, crossing,
                tolerance );
            if ( !found )
            {
                return std::unexpected{ found.error() };
            }
            if ( *found )
            {
                out.push_back( **found );
            }
        }
    }
    return out;
}

} // namespace lunorbit::dynamics

namespace lunorbit
{

using dynamics::Crossing;
using dynamics::find_events;
using dynamics::integrate;
using dynamics::stop_at;

} // namespace lunorbit
