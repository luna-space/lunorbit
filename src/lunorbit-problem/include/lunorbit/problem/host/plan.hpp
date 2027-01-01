// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// A manoeuvre plan's evaluation (spec 0021 (7) to (10), "Evaluating a plan", increment 3), tier H: impulsive burns
// placed by rules on the orbit, their free RTN components the unknowns z, and targets taken from the mean elements
// after the last burn, with dg / dz by dual numbers through the propagation. The orbit before the first burn does
// not depend on z and is propagated once in doubles; a burn changes the velocity in the RTN axes of the state
// before it (spec 0019 (1)); a place that depends on z (half a revolution after a burn) comes with its epoch
// partial as a dual offset (spec 0004); the targets are averaged over the first nodal period that starts at least
// a quarter revolution after the last burn (a burn at a node must not leave the first node to the sign of z).
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <format>
#include <numbers>
#include <optional>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include <Eigen/Core>

#include "lunorbit/dynamics/eckstein_ustinov.hpp"
#include "lunorbit/dynamics/elements.hpp"
#include "lunorbit/dynamics/empirical.hpp"
#include "lunorbit/dynamics/events.hpp"
#include "lunorbit/dynamics/host/integrate.hpp"
#include "lunorbit/dynamics/host/mean_elements.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/thrust.hpp"
#include "lunorbit/expected.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/vector_ops.hpp"
#include "lunorbit/problem/host/dense.hpp"
#include "lunorbit/problem/host/stereographic.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/earth_orientation.hpp"
#include "lunorbit/time_frames/epoch.hpp"

namespace lunorbit::problem
{

using Tdb = time_frames::Epoch< time_frames::TimeScale::TDB >;

// Spec 0021 (7): where a burn is, as a rule on the orbit before it.
enum class PlaceRule : std::uint8_t
{
    AscendingNode,       // the first ascending node after the window's start (or the burn before)
    ArgumentOfLatitude,  // the first crossing of an argument of latitude
    HalfRevolutionLater, // the argument of latitude of the burn before, plus half a turn
};

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
struct Place
{
    PlaceRule rule{ PlaceRule::AscendingNode };
    double argument_of_latitude{ 0.0 };           // rad, for ArgumentOfLatitude
    std::optional< std::size_t > free_latitude{}; // ArgumentOfLatitude: the latitude is z[ this ] instead
};

// Spec 0021 revision 6, (15): an optimised burn, dv = ( s+ - s- ) R d( u, w ) in RTN, its parts' indices in z; without
// u and w the burn lies along R's third axis.
struct BurnMagnitude
{
    std::size_t plus{ 0 };
    std::size_t minus{ 0 };
    std::optional< std::size_t > u{};
    std::optional< std::size_t > w{};
    Mat3d axes{ Mat3d::Identity() };
};

// Spec 0027 increment 4, (11) to (13): a finite burn centred on its place, its duration z[ duration ] [s] and its
// thrust `thrust` [kN] along R d( u, w ) in RTN (along R's third axis without u and w); the mass flow is
// thrust / ( g0 Isp ).
struct FiniteThrust
{
    std::size_t duration{ 0 };
    std::optional< std::size_t > u{};
    std::optional< std::size_t > w{};
    Mat3d axes{ Mat3d::Identity() };
    double thrust{ 0.0 };           // kN
    double specific_impulse{ 0.0 }; // s
};

// A burn: its place, and each RTN component free (its index in z) or fixed (km/s); or, optimised, its magnitude and
// direction (revision 6); or a finite burn (spec 0027 increment 4).
struct Burn
{
    Place place{};
    std::array< std::optional< std::size_t >, 3 > free{};
    Vec3d fixed{ Vec3d::Zero() };
    std::optional< BurnMagnitude > magnitude{};
    std::optional< FiniteThrust > finite{};
};
// NOLINTEND(readability-redundant-member-init)

// Spec 0021 (9): the targets' functions. The eccentricity vector is two of them.
enum class TargetKind : std::uint8_t
{
    SemiMajorAxis, // km
    EccentricityX, // e cos( omega )
    EccentricityY, // e sin( omega )
    Inclination,   // rad, the mean i (revision 5)
    Node,          // rad, the mean right ascension of the node at `target_epoch` (ICRF)
    Phase,         // rad, the mean argument of latitude omega + M at `target_epoch` (ICRF)
    GroundTrack,   // rad, the ITRF longitude of the `ground_track_revolution`-th ascending node
};

// Whether a target is an angle (its function is wrapped near its wanted value).
[[nodiscard]] constexpr bool is_angle( TargetKind kind ) noexcept
{
    return kind == TargetKind::Node || kind == TargetKind::Phase || kind == TargetKind::GroundTrack;
}

enum class MeanDefinition : std::uint8_t
{
    Numerical,  // spec 0021 (3), (4): the average over a nodal period
    Analytical, // spec 0021 (5): Eckstein-Ustinov, on the equator of date
};

// NOLINTBEGIN(readability-redundant-member-init)
struct PlanSetup
{
    const dynamics::Model* model{ nullptr };
    double mu{ 0.0 };
    Tdb t0{};                  // the start's epoch
    Vec6d x0{ Vec6d::Zero() }; // the start (ICRF, km, km/s)
    Tdb window_start{};        // the first burn is after it
    std::vector< Burn > burns{};
    std::vector< TargetKind > targets{};
    MeanDefinition elements{ MeanDefinition::Numerical };
    dynamics::ZonalJ2Field field{}; // for the analytical definition, and the epoch targets' short-period terms
    std::size_t unknowns{ 0 };
    Tdb target_epoch{};                        // Node and Phase: the epoch
    std::int32_t ground_track_revolution{ 1 }; // GroundTrack: which ascending node after the last burn
    double mass{ 0.0 };                        // kg at t0: finite burns' (spec 0027 increment 4)
};

// What one evaluation found, for the plan's document; a finite burn's Δv is the rocket equation's along its direction
// at its centre (its epoch).
struct PlanTrace
{
    std::vector< Tdb > burn_epochs{};
    std::vector< Vec3d > delta_v{};    // RTN, km/s
    std::vector< double > latitudes{}; // each burn's argument of latitude [rad]
    Tdb mean_from{};                   // where the targets' average starts
    // Spec 0027 increment 4: each finite burn's start, end, the masses before and after it [kg] and its thrust [kN]
    // in RTN at its centre; impulses leave them empty.
    std::vector< Tdb > starts{};
    std::vector< Tdb > ends{};
    std::vector< double > masses_before{};
    std::vector< double > masses_after{};
    std::vector< Vec3d > thrusts{};
};
// NOLINTEND(readability-redundant-member-init)

namespace detail::plan_impl
{

[[nodiscard]] inline Error error( std::string message )
{
    return Error{ .component = "problem.plan", .message = std::move( message ) };
}

[[nodiscard]] inline double revolution( const Vec6d& x, double mu )
{
    const double a = dynamics::elements( x, mu ).a;
    return 2.0 * std::numbers::pi * std::sqrt( a * a * a / mu );
}

[[nodiscard]] inline std::expected< time_frames::Duration, Error > seconds( double s )
{
    const auto d = time_frames::Duration::nearest( s );
    if ( !d )
    {
        return std::unexpected{ error( std::format( "a duration of {} s", s ) ) };
    }
    return *d;
}

// The first epoch after `after` on `sol` where the place's rule holds; `u_target` for the argument-of-latitude
// rules (the rising crossing of sin( u - u_target ), with cos( u - u_target ) > 0 there).
template< class T >
[[nodiscard]] std::expected< Tdb, Error > find_place(
    const dynamics::Solution< T, 6, time_frames::TimeScale::TDB >& sol, double mu, const Tdb& after, PlaceRule rule,
    double u_target )
{
    std::expected< std::vector< dynamics::Found< time_frames::TimeScale::TDB > >, Error > found;
    if ( rule == PlaceRule::AscendingNode )
    {
        found = dynamics::find_events( sol, []( const auto& x ) { return x[2]; }, dynamics::Crossing::Rising );
    }
    else
    {
        found = dynamics::find_events(
            sol,
            [mu, u_target]( const auto& x )
            {
                Vec6d v;
                for ( int k = 0; k < 6; ++k )
                {
                    v[k] = static_cast< double >( x[k] );
                }
                return std::sin( dynamics::elements( v, mu ).u - u_target );
            },
            dynamics::Crossing::Rising );
    }
    if ( !found )
    {
        return std::unexpected{ found.error() };
    }
    for ( const auto& f : *found )
    {
        if ( f.t > after )
        {
            return f.t;
        }
    }
    return std::unexpected{ error( "no place for a burn in the orbit propagated after the window's start" ) };
}

// The burn: v += R dv_R + T dv_T + N dv_N in the RTN axes of the state before it.
template< class T >
void apply_burn( Vec< T, 6 >& x, const std::array< T, 3 >& dv )
{
    const Vec3< T > r{ x[0], x[1], x[2] };
    const Vec3< T > v{ x[3], x[4], x[5] };
    const auto [axes] = dynamics::rtn_axes( r, v );
    for ( int k = 0; k < 3; ++k )
    {
        x[3 + k] = x[3 + k] + axes[0][k] * dv[0] + axes[1][k] * dv[1] + axes[2][k] * dv[2];
    }
}

// Where a plan's propagation is: the state just after the last burn, its epoch, the argument of latitude of that
// burn's place with its columns, and the mass (spec 0027 increment 4: what the finite burns left).
template< class T >
struct Leg
{
    Vec< T, 6 > x;
    Tdb t;
    T u;
    T mass{ 0.0 };
};

// The argument of latitude a place is defined by: its own, z's for a free one, the burn before's plus half a turn,
// or 0 at the ascending node.
template< class T >
[[nodiscard]] T place_latitude( const Place& place, const T& u_before, const std::vector< T >& z )
{
    switch ( place.rule )
    {
    case PlaceRule::AscendingNode:
        return T{ 0.0 };
    case PlaceRule::HalfRevolutionLater:
        return u_before + std::numbers::pi;
    case PlaceRule::ArgumentOfLatitude:
        break;
    }
    return place.free_latitude ? z[*place.free_latitude] : T{ place.argument_of_latitude };
}

// The place's epoch partial (spec 0004, epoch offsets): h( x ) = z, or sin( u - u_target ); delta = -h.d / h', of
// value 0, h' along the dynamics (a dual of one column in the direction of x'), not the Keplerian rate.
template< class T, class F >
[[nodiscard]] std::expected< T, Error > place_offset(
    const F& f, const Tdb& t, const Vec< T, 6 >& x, PlaceRule rule, const T& u_target, double mu )
{
    Vec6d values;
    for ( int k = 0; k < 6; ++k )
    {
        values[k] = math::primal( x[k] );
    }
    const auto xdot = f( t, 0.0, values );
    if ( !xdot )
    {
        return std::unexpected{ error( "the dynamics at a burn" ) };
    }
    if ( rule == PlaceRule::AscendingNode )
    {
        return ( x[2] - values[2] ) * ( -1.0 / ( *xdot )[2] );
    }
    using D1 = math::Dual< double, math::Static< 1 > >;
    Vec< D1, 6 > along;
    for ( int k = 0; k < 6; ++k )
    {
        along[k] = D1{ values[k] };
        along[k].d[0] = ( *xdot )[k];
    }
    const T h = sin( dynamics::elements( x, mu ).u - u_target );
    const double h_rate = sin( dynamics::elements( along, mu ).u - math::primal( u_target ) ).d[0];
    return ( h - math::primal( h ) ) * ( -1.0 / h_rate );
}

template< class T >
[[nodiscard]] std::array< T, 3 > burn_components( const Burn& burn, const std::vector< T >& z )
{
    if ( burn.magnitude )
    {
        const BurnMagnitude& m = *burn.magnitude;
        const T u = m.u ? z[*m.u] : T{ 0.0 };
        const T w = m.w ? z[*m.w] : T{ 0.0 };
        return burn_vector( z[m.plus], z[m.minus], u, w, m.axes );
    }
    std::array< T, 3 > dv{};
    for ( std::size_t k = 0; k < 3; ++k )
    {
        const std::optional< std::size_t >& column = burn.free[k];
        dv[k] = column.has_value() ? z[column.value()] : T{ burn.fixed[static_cast< Eigen::Index >( k )] };
    }
    return dv;
}

// Spec 0021, "Evaluating a plan", 2. and 3.: the burn at its place on `sol`, the orbit before it: moved to the
// place's epoch with its partial, the Δv, and back to the exact epoch.
template< class T, class Sol, class F >
[[nodiscard]] std::expected< void, Error > place_and_burn(
    const F& f, const Sol& sol, const Burn& burn, const std::vector< T >& z, double mu, Leg< T >& leg, PlanTrace* trace,
    const std::array< T, 3 >* offset )
{
    const T u_target = place_latitude( burn.place, leg.u, z );
    const auto t = find_place( sol, mu, leg.t, burn.place.rule, math::primal( u_target ) );
    if ( !t )
    {
        return std::unexpected{ t.error() };
    }
    const auto at = sol.state( *t );
    if ( !at )
    {
        return std::unexpected{ at.error() };
    }
    Vec< T, 6 > x;
    for ( int k = 0; k < 6; ++k )
    {
        x[k] = T{ ( *at )[k] };
    }
    const auto delta = place_offset( f, *t, x, burn.place.rule, u_target, mu );
    if ( !delta )
    {
        return std::unexpected{ delta.error() };
    }
    const auto moved = dynamics::at_exact_epoch( f, *t, T{ -*delta }, x ); // the state at t + delta
    if ( !moved )
    {
        return std::unexpected{ error( "the dynamics at a burn" ) };
    }
    x = *moved;
    auto dv = burn_components( burn, z );
    if ( offset != nullptr )
    {
        for ( std::size_t k = 0; k < 3; ++k )
        {
            dv[k] = dv[k] + ( *offset )[k];
        }
    }
    apply_burn( x, dv );
    const auto back = dynamics::at_exact_epoch( f, *t, *delta, x ); // the orbit after the burn, at t
    if ( !back )
    {
        return std::unexpected{ error( "the dynamics at a burn" ) };
    }
    leg = Leg< T >{ .x = *back, .t = *t, .u = u_target, .mass = leg.mass };
    if ( trace != nullptr )
    {
        trace->burn_epochs.push_back( *t );
        trace->latitudes.push_back( math::primal( u_target ) );
        trace->delta_v.push_back( Vec3d{ math::primal( dv[0] ), math::primal( dv[1] ), math::primal( dv[2] ) } );
    }
    return {};
}

// The value of a dual number of z as the scalar S: itself, or its value where the integrator asks in doubles.
template< class S, class T >
[[nodiscard]] S as_scalar( const T& v )
{
    if constexpr ( std::is_same_v< S, T > )
    {
        return v;
    }
    else
    {
        return S{ math::primal( v ) };
    }
}

// Spec 0027 (12): the model's dynamics f with a finite burn's thrust, a_F = R_RTN( r, v ) F / m( t ),
// m( t ) = m_on - flow ( t - t_s - delta_s ): the burn starting at t_s + delta_s; the thrust, the mass and the offset
// dual numbers of z (T). A switched model as f is, so that the shadow's contacts still end the steps.
template< class F, class T >
struct Thrusting
{
    using Error = F::Error;
    using Mode = F::Mode;
    static constexpr std::size_t switch_count = F::switch_count;
    static constexpr bool continuous_switches = true;

    const F* f{ nullptr };
    std::array< T, 3 > force{}; // kN in RTN
    T mass_on{};                // kg at the burn's start
    double flow{ 0.0 };         // kg/s
    Tdb start;                  // t_s
    T start_offset{};           // delta_s, of value zero

    template< math::Real S, math::Real Dt >
    [[nodiscard]] Expected< Vec< S, 6 >, Error > operator()(
        const Tdb& t_ref, const Dt& dt, const Vec< S, 6 >& x ) const
    {
        auto xdot = ( *f )( t_ref, dt, x );
        if ( !xdot )
        {
            return xdot;
        }
        const Vec3< S > r{ x[0], x[1], x[2] };
        const Vec3< S > v{ x[3], x[4], x[5] };
        const auto [axes] = dynamics::rtn_axes( r, v );
        const S elapsed = S{ ( t_ref - start ).to_seconds() } + S{ dt } - as_scalar< S >( start_offset );
        const S mass = as_scalar< S >( mass_on ) - flow * elapsed;
        for ( int k = 0; k < 3; ++k )
        {
            const S a = axes[0][k] * as_scalar< S >( force[0] ) + axes[1][k] * as_scalar< S >( force[1] ) +
                        axes[2][k] * as_scalar< S >( force[2] );
            ( *xdot )[3 + k] = ( *xdot )[3 + k] + a / mass;
        }
        return xdot;
    }

    template< math::Real S, math::Real Dt >
    [[nodiscard]] Expected< Vec< S, 6 >, Error > operator()(
        const Tdb& t_ref, const Dt& dt, const Vec< S, 6 >& x, const Mode& /*mode*/ ) const
    {
        return ( *this )( t_ref, dt, x );
    }

    [[nodiscard]] bool has_contacts() const noexcept { return f->has_contacts(); }

    template< math::Real S, math::Real Dt >
    [[nodiscard]] auto switching( const Tdb& t_ref, const Dt& dt, const Vec< S, 6 >& x ) const
    {
        return f->switching( t_ref, dt, x );
    }

    [[nodiscard]] Mode next_mode( const Mode& m, std::size_t j, bool rising ) const noexcept
    {
        return f->next_mode( m, j, rising );
    }
};

// A finite burn's centre, start and end.
struct FiniteSpan
{
    Tdb centre;
    Tdb start;
    Tdb end;
};

// A finite burn into the trace: its Δv the rocket equation's along its direction at the centre.
template< class T >
void trace_thrust(
    PlanTrace& trace, const FiniteThrust& ft, const FiniteSpan& span, double latitude, double before, double after,
    const std::array< T, 3 >& direction )
{
    const double size = dynamics::standard_gravity_km_s2 * ft.specific_impulse * std::log( before / after );
    const Vec3d d{ math::primal( direction[0] ), math::primal( direction[1] ), math::primal( direction[2] ) };
    trace.burn_epochs.push_back( span.centre );
    trace.latitudes.push_back( latitude );
    trace.delta_v.emplace_back( size * d );
    trace.starts.push_back( span.start );
    trace.ends.push_back( span.end );
    trace.masses_before.push_back( before );
    trace.masses_after.push_back( after );
    trace.thrusts.emplace_back( ft.thrust * d );
}

// The burn's arc: the coast of `sol` at t_s + delta_s, as the thrust's arc at the exact t_s, integrated to t_e, at
// t_e + delta_e, and back on the coast at the exact t_e (`f` the coast's dynamics, `thrusting` the arc's).
template< class T, class Sol, class F >
[[nodiscard]] std::expected< Vec< T, 6 >, Error > thrust_arc(
    const F& f, const Thrusting< F, T >& thrusting, const Sol& sol, const Tdb& start, const Tdb& end,
    const T& end_offset )
{
    const auto at_start = sol.state( start );
    if ( !at_start )
    {
        return std::unexpected{ at_start.error() };
    }
    Vec< T, 6 > y;
    for ( int k = 0; k < 6; ++k )
    {
        y[k] = T{ ( *at_start )[k] };
    }
    const T& start_offset = thrusting.start_offset;
    const auto on_coast = dynamics::at_exact_epoch( f, start, T{ -start_offset }, y );
    const auto thrusting_start = on_coast ? dynamics::at_exact_epoch( thrusting, start, start_offset, *on_coast )
                                          : decltype( on_coast ){ on_coast };
    if ( !thrusting_start )
    {
        return std::unexpected{ error( "the dynamics at a burn's start" ) };
    }
    y = *thrusting_start;
    if ( start < end )
    {
        const auto arc = dynamics::integrate( thrusting, start, y, end );
        if ( !arc )
        {
            return std::unexpected{ arc.error() };
        }
        const auto at_end = arc->state( end );
        if ( !at_end )
        {
            return std::unexpected{ at_end.error() };
        }
        y = *at_end;
    }
    const auto off = dynamics::at_exact_epoch( thrusting, end, T{ -end_offset }, y );
    const auto back = off ? dynamics::at_exact_epoch( f, end, end_offset, *off ) : decltype( off ){ off };
    if ( !back )
    {
        return std::unexpected{ error( "the dynamics at a burn's end" ) };
    }
    return *back;
}

// Spec 0027 increment 4: the finite burn at its place on `sol`, the orbit coasting before it: its centre t_c at the
// place with its partial delta_c, its start and end t_c -/+ dt / 2 as offsets (spec 0004), the arc between them with
// the thrust, and the state at the end put back on the coast at the exact epoch, so that d / d dt is the thrust's
// acceleration at the ends (one-sided at a duration of zero, where the arc is empty). `earliest`: where the burn may
// start (the start state's epoch, or the end of the burn before).
template< class T, class Sol, class F >
[[nodiscard]] std::expected< void, Error > place_and_thrust(
    const F& f, const Sol& sol, const Burn& burn, const std::vector< T >& z, double mu, Leg< T >& leg, PlanTrace* trace,
    const std::array< T, 3 >* offset, const Tdb& earliest, std::size_t index )
{
    const FiniteThrust ft = burn.finite.value_or( FiniteThrust{} );
    const T u_target = place_latitude( burn.place, leg.u, z );
    const auto t = find_place( sol, mu, leg.t, burn.place.rule, math::primal( u_target ) );
    if ( !t )
    {
        return std::unexpected{ t.error() };
    }
    const auto centre = sol.state( *t );
    if ( !centre )
    {
        return std::unexpected{ centre.error() };
    }
    Vec< T, 6 > x;
    for ( int k = 0; k < 6; ++k )
    {
        x[k] = T{ ( *centre )[k] };
    }
    const auto delta = place_offset( f, *t, x, burn.place.rule, u_target, mu );
    if ( !delta )
    {
        return std::unexpected{ delta.error() };
    }
    const T& length = z[ft.duration];
    const auto half = seconds( 0.5 * math::primal( length ) );
    if ( !half || math::primal( length ) < 0.0 )
    {
        return std::unexpected{ error( std::format( "a burn of {} s", math::primal( length ) ) ) };
    }
    const Tdb start = *t - *half;
    const Tdb end = *t + *half;
    if ( start < earliest )
    {
        return std::unexpected{ error(
            index == 0 ? std::format(
                             "burn 0 of {} s centred on {} starts before the start's epoch {}", math::primal( length ),
                             *t, earliest )
                       : std::format(
                             "burn {} of {} s centred on {} starts before burn {} ends at {}: they overlap", index,
                             math::primal( length ), *t, index - 1, earliest ) ) };
    }
    const T spread = 0.5 * ( length - math::primal( length ) ); // the duration's columns, of value zero
    const T start_offset = *delta - spread;
    const T end_offset = *delta + spread;
    // The thrust in RTN along the burn's direction.
    const T u = ft.u ? z[*ft.u] : T{ 0.0 };
    const T w = ft.w ? z[*ft.w] : T{ 0.0 };
    const std::array< T, 3 > direction = burn_vector( T{ 1.0 }, T{ 0.0 }, u, w, ft.axes );
    std::array< T, 3 > force{};
    for ( std::size_t k = 0; k < 3; ++k )
    {
        force[k] = ft.thrust * direction[k];
        if ( offset != nullptr )
        {
            force[k] = force[k] + ( *offset )[k];
        }
    }
    const double flow = ft.thrust / ( dynamics::standard_gravity_km_s2 * ft.specific_impulse );
    const Thrusting< F, T > thrusting{
        .f = &f, .force = force, .mass_on = leg.mass, .flow = flow, .start = start, .start_offset = start_offset
    };
    const auto back = thrust_arc( f, thrusting, sol, start, end, end_offset );
    if ( !back )
    {
        return std::unexpected{ back.error() };
    }
    const T mass_before = leg.mass;
    leg = Leg< T >{ .x = *back, .t = end, .u = u_target, .mass = leg.mass - flow * length };
    if ( trace != nullptr )
    {
        trace_thrust(
            *trace, ft, FiniteSpan{ .centre = *t, .start = start, .end = end }, math::primal( u_target ),
            math::primal( mass_before ), math::primal( leg.mass ), direction );
    }
    return {};
}

// Spec 0021, "Evaluating a plan", 4.: the mean elements of the solution after the last burn, from `from` on.
template< class T >
[[nodiscard]] std::expected< dynamics::Elements< T >, Error > mean_after(
    const PlanSetup& s, const dynamics::Solution< T, 6, time_frames::TimeScale::TDB >& after, const Tdb& from )
{
    if ( s.elements == MeanDefinition::Numerical )
    {
        const auto m = dynamics::mean_elements( after, s.mu, from );
        if ( !m )
        {
            return std::unexpected{ m.error() };
        }
        return m->elements;
    }
    const auto x_from = after.state( from );
    if ( !x_from )
    {
        return std::unexpected{ x_from.error() };
    }
    // The equator of date: the inertial state in the axes of ITRF at the instant.
    const auto r = time_frames::icrf_from_itrf( s.model->earth_orientation(), from, 0.0 );
    if ( !r )
    {
        return std::unexpected{ error( "the Earth's orientation at the targets' epoch" ) };
    }
    Vec< T, 6 > y;
    for ( int i = 0; i < 3; ++i )
    {
        y[i] = T{ 0.0 };
        y[i + 3] = T{ 0.0 };
        for ( int k = 0; k < 3; ++k )
        {
            y[i] = y[i] + ( *r )( k, i ) * ( *x_from )[k];
            y[i + 3] = y[i + 3] + ( *r )( k, i ) * ( *x_from )[k + 3];
        }
    }
    const auto am = dynamics::analytical_mean_elements( y, s.mu, s.field );
    return dynamics::Elements< T >{ .a = am.a, .ex = am.ex, .ey = am.ey, .i = am.i, .raan = am.raan, .u = am.lambda };
}

template< class T >
[[nodiscard]] T target_value( TargetKind kind, const dynamics::Elements< T >& mean )
{
    switch ( kind )
    {
    case TargetKind::SemiMajorAxis:
        return mean.a;
    case TargetKind::EccentricityX:
        return mean.ex;
    case TargetKind::Inclination:
        return mean.i;
    default:
        break;
    }
    return mean.ey;
}

// The state of `sol` at t in the axes of ITRF at t (inertial velocity), and the ITRF state proper (velocity in the
// rotating axes) when `rotating`.
template< class T >
[[nodiscard]] std::expected< Vec< T, 6 >, Error > itrf_axes_state(
    const dynamics::Model& model, const dynamics::Solution< T, 6, time_frames::TimeScale::TDB >& sol, const Tdb& t,
    bool rotating )
{
    const auto x = sol.state( t );
    if ( !x )
    {
        return std::unexpected{ x.error() };
    }
    const auto axes = time_frames::itrf_to_icrf( model.earth_orientation(), t, 0.0 );
    if ( !axes )
    {
        return std::unexpected{ error( "the Earth's orientation at a target's epoch" ) };
    }
    Vec< T, 6 > y;
    for ( int i = 0; i < 3; ++i )
    {
        y[i] = T{ 0.0 };
        y[i + 3] = T{ 0.0 };
        for ( int k = 0; k < 3; ++k )
        {
            y[i] = y[i] + axes->r( k, i ) * ( *x )[k];
            y[i + 3] = y[i + 3] + axes->r( k, i ) * ( *x )[k + 3];
        }
    }
    if ( rotating )
    {
        // v_ITRF = R^T ( v_ICRF - R_dot r_ITRF )
        for ( int i = 0; i < 3; ++i )
        {
            T correction{ 0.0 };
            for ( int k = 0; k < 3; ++k )
            {
                for ( int j = 0; j < 3; ++j )
                {
                    correction = correction + axes->r( k, i ) * axes->r_dot( k, j ) * y[j];
                }
            }
            y[i + 3] = y[i + 3] - correction;
        }
    }
    return y;
}

// Spec 0021 revision 5: the mean right ascension of the node, or the mean argument of latitude, at `t`: the
// osculating angle in ICRF less the Eckstein-Ustinov short-period term computed on the equator of date.
template< class T >
[[nodiscard]] std::expected< T, Error > mean_angle_at(
    const PlanSetup& s, const dynamics::Solution< T, 6, time_frames::TimeScale::TDB >& sol, const Tdb& t,
    TargetKind kind )
{
    const auto x = sol.state( t );
    const auto of_date = itrf_axes_state( *s.model, sol, t, false );
    if ( !x || !of_date )
    {
        return std::unexpected{ x ? of_date.error() : x.error() };
    }
    const auto osculating = dynamics::nonsingular( dynamics::elements( *x, s.mu ) );
    const auto osc_of_date = dynamics::nonsingular( dynamics::elements( *of_date, s.mu ) );
    const auto mean_of_date = dynamics::eckstein_ustinov_mean( osc_of_date, s.field );
    if ( kind == TargetKind::Node )
    {
        return osculating.raan - ( osc_of_date.raan - mean_of_date.raan );
    }
    return osculating.lambda - ( osc_of_date.lambda - mean_of_date.lambda );
}

// Spec 0021 revision 5: the ITRF longitude of the k-th ascending node of the true equator after `after`, with the
// node's epoch partial as for a place.
template< class T >
[[nodiscard]] std::expected< T, Error > node_longitude(
    const PlanSetup& s, const dynamics::Solution< T, 6, time_frames::TimeScale::TDB >& sol, const Tdb& after )
{
    const auto& table = s.model->earth_orientation();
    const auto found = dynamics::find_events(
        sol,
        [&table]( const Tdb& t_ref, double dt, const auto& x )
        {
            const auto r = time_frames::icrf_from_itrf( table, t_ref, dt );
            if ( !r )
            {
                return 0.0;
            }
            return ( *r )( 0, 2 ) * static_cast< double >( x[0] ) + ( *r )( 1, 2 ) * static_cast< double >( x[1] ) +
                   ( *r )( 2, 2 ) * static_cast< double >( x[2] );
        },
        dynamics::Crossing::Rising );
    if ( !found )
    {
        return std::unexpected{ found.error() };
    }
    std::int32_t k = 0;
    for ( const auto& f : *found )
    {
        if ( !( after < f.t ) || ++k < s.ground_track_revolution )
        {
            continue;
        }
        const auto y = itrf_axes_state( *s.model, sol, f.t, true );
        if ( !y )
        {
            return std::unexpected{ y.error() };
        }
        Vec6d v;
        for ( int i = 0; i < 6; ++i )
        {
            v[i] = math::primal( ( *y )[i] );
        }
        const T delta = ( ( *y )[2] - v[2] ) * ( -1.0 / v[5] );
        const double rate = ( v[0] * v[4] - v[1] * v[3] ) / ( v[0] * v[0] + v[1] * v[1] );
        return atan2( ( *y )[1], ( *y )[0] ) + delta * rate;
    }
    return std::unexpected{ error( "the orbit after the burns does not reach the ground track's node" ) };
}

[[nodiscard]] inline const char* target_name( TargetKind kind ) noexcept
{
    switch ( kind )
    {
    case TargetKind::SemiMajorAxis:
        return "a";
    case TargetKind::EccentricityX:
        return "ex";
    case TargetKind::EccentricityY:
        return "ey";
    case TargetKind::Inclination:
        return "i";
    case TargetKind::Node:
        return "node";
    case TargetKind::Phase:
        return "phase";
    case TargetKind::GroundTrack:
        break;
    }
    return "ground_track";
}

} // namespace detail::plan_impl

// What an evaluation may take besides z (spec 0021, "The uncertainty"): the start state as dual numbers, the model's
// parameters' values (all of them, in the description's order: `integrate` takes dynamics of double parameters, so
// their partials come by differences), and an offset of value zero on each burn's RTN components. Empty: the start
// and the parameters as the setup and the model have them, no offsets.
// NOLINTBEGIN(readability-redundant-member-init)
template< class T >
struct PlanSeeds
{
    std::optional< Vec< T, 6 > > x0{};
    std::vector< double > parameters{};
    std::vector< std::array< T, 3 > > burn_offsets{};
};
// NOLINTEND(readability-redundant-member-init)

// Spec 0021, "Evaluating a plan": the targets' values for the unknowns z (T = double, or dual numbers for dg / dz).
namespace detail::plan_impl
{

// The durations an evaluation propagates for, from the start's revolution.
struct Spans
{
    time_frames::Duration quarter;
    time_frames::Duration one_and_half;
    time_frames::Duration two_and_half;
};

template< class T >
[[nodiscard]] const std::array< T, 3 >* burn_offset( const PlanSeeds< T >& seeds, std::size_t b ) noexcept
{
    return seeds.burn_offsets.empty() ? nullptr : &seeds.burn_offsets[b];
}

// How far the orbit after the last burn (at `last`) is propagated: two revolutions and a half for the mean
// elements, past the epoch targets' epoch, and a revolution more for each node the ground track counts.
[[nodiscard]] inline Tdb reach_of( const PlanSetup& s, const Tdb& last, const Spans& spans )
{
    Tdb reach = last + spans.two_and_half;
    for ( const TargetKind k : s.targets )
    {
        if ( k == TargetKind::Node || k == TargetKind::Phase )
        {
            reach = std::max( reach, s.target_epoch + spans.quarter );
        }
        if ( k == TargetKind::GroundTrack )
        {
            for ( std::int32_t r = 0; r < s.ground_track_revolution; ++r )
            {
                reach = reach + spans.quarter * 4;
            }
        }
    }
    return reach;
}

// The targets' values on the orbit after the last burn (at `last`), the mean elements from `from` on.
template< class T >
[[nodiscard]] std::expected< std::vector< T >, Error > targets_of(
    const PlanSetup& s, const dynamics::Solution< T, 6, time_frames::TimeScale::TDB >& after, const Tdb& last,
    const Tdb& from )
{
    const auto mean = mean_after( s, after, from );
    if ( !mean )
    {
        return std::unexpected{ mean.error() };
    }
    std::vector< T > out;
    out.reserve( s.targets.size() );
    for ( const TargetKind k : s.targets )
    {
        std::expected< T, Error > value = target_value( k, *mean );
        if ( k == TargetKind::Node || k == TargetKind::Phase )
        {
            value = s.target_epoch < last
                        ? std::unexpected{ error( "a node or phase target's epoch must be after the burns" ) }
                        : mean_angle_at( s, after, s.target_epoch, k );
        }
        else if ( k == TargetKind::GroundTrack )
        {
            value = node_longitude( s, after, from );
        }
        if ( !value )
        {
            return std::unexpected{ value.error() };
        }
        out.push_back( *value );
    }
    return out;
}

// Spec 0021, "Evaluating a plan", 1. to 4., with the dynamics f (the parameters' values) and the start x0.
template< class T, class F >
[[nodiscard]] std::expected< std::vector< T >, Error > evaluate_plan(
    const PlanSetup& s, const std::vector< T >& z, const F& f, const Vec< T, 6 >& x0, const Spans& spans,
    const PlanSeeds< T >& seeds, PlanTrace* trace )
{
    // 1. Before the first burn, from the start to a revolution and a half past the window's start.
    const auto before = dynamics::integrate( f, s.t0, x0, std::max( s.window_start, s.t0 ) + spans.one_and_half );
    if ( !before )
    {
        return std::unexpected{ before.error() };
    }
    if ( trace != nullptr )
    {
        *trace = PlanTrace{};
    }
    // 2., 3. Each burn at its place on the orbit before it (a finite burn, spec 0027 increment 4, around it).
    Leg< T > leg{ .x = {}, .t = s.window_start, .u = T{ 0.0 }, .mass = T{ s.mass } };
    const auto burn_at = [&]( const auto& sol, std::size_t b, const Tdb& earliest )
    {
        return s.burns[b].finite
                   ? place_and_thrust( f, sol, s.burns[b], z, s.mu, leg, trace, burn_offset( seeds, b ), earliest, b )
                   : place_and_burn( f, sol, s.burns[b], z, s.mu, leg, trace, burn_offset( seeds, b ) );
    };
    if ( const auto done = burn_at( *before, 0, s.t0 ); !done )
    {
        return std::unexpected{ done.error() };
    }
    for ( std::size_t b = 1; b < s.burns.size(); ++b )
    {
        const auto between = dynamics::integrate( f, leg.t, leg.x, leg.t + spans.one_and_half );
        if ( !between )
        {
            return std::unexpected{ between.error() };
        }
        if ( const auto done = burn_at( *between, b, leg.t ); !done )
        {
            return std::unexpected{ done.error() };
        }
    }
    // 4. After the last burn: as far as the mean elements and the targets need.
    const auto after = dynamics::integrate( f, leg.t, leg.x, reach_of( s, leg.t, spans ) );
    if ( !after )
    {
        return std::unexpected{ after.error() };
    }
    const Tdb from = leg.t + spans.quarter;
    if ( trace != nullptr )
    {
        trace->mean_from = from;
    }
    return targets_of( s, *after, leg.t, from );
}

} // namespace detail::plan_impl

template< class T >
[[nodiscard]] std::expected< std::vector< T >, Error > plan_targets(
    const PlanSetup& s, const std::vector< T >& z, PlanTrace* trace = nullptr, const PlanSeeds< T >& seeds = {} )
{
    namespace impl = detail::plan_impl;
    if ( s.model == nullptr || s.burns.empty() || s.targets.empty() || z.size() != s.unknowns )
    {
        return std::unexpected{ impl::error( "a plan needs a model, burns, targets and its unknowns" ) };
    }
    for ( const Burn& b : s.burns )
    {
        if ( b.finite && ( !( s.mass > 0.0 ) || !( b.finite->thrust > 0.0 ) || !( b.finite->specific_impulse > 0.0 ) ) )
        {
            return std::unexpected{ impl::error( "a finite burn needs the mass, a thrust and a specific impulse" ) };
        }
    }
    if ( !seeds.burn_offsets.empty() && seeds.burn_offsets.size() != s.burns.size() )
    {
        return std::unexpected{ impl::error( "one offset per burn, or none" ) };
    }
    if ( !seeds.parameters.empty() && seeds.parameters.size() != s.model->parameters().size() )
    {
        return std::unexpected{ impl::error( "the parameters' values must be all of the model's" ) };
    }
    const std::vector< double > values =
        seeds.parameters.empty() ? std::vector< double >( s.model->parameters().begin(), s.model->parameters().end() )
                                 : seeds.parameters;
    const auto f = s.model->dynamics( std::span< const double >{ values } );
    if ( !f )
    {
        return std::unexpected{ f.error() };
    }
    const double rev = impl::revolution( s.x0, s.mu );
    const auto quarter = impl::seconds( rev / 4.0 );
    const auto one_and_half = impl::seconds( 1.5 * rev );
    const auto two_and_half = impl::seconds( 2.5 * rev );
    if ( !quarter || !one_and_half || !two_and_half )
    {
        return std::unexpected{ impl::error( "the start is not on a bound orbit" ) };
    }
    Vec< T, 6 > x0;
    for ( int k = 0; k < 6; ++k )
    {
        x0[k] = seeds.x0 ? ( *seeds.x0 )[k] : T{ s.x0[k] };
    }
    return impl::evaluate_plan(
        s, z, *f, x0, impl::Spans{ .quarter = *quarter, .one_and_half = *one_and_half, .two_and_half = *two_and_half },
        seeds, trace );
}

// What the plan's uncertainty comes from (spec 0021, "The uncertainty"): the start's covariance (ICRF), consider
// parameters (index in the model's parameters, standard deviation), and each burn's execution sigma in RTN.
// NOLINTBEGIN(readability-redundant-member-init)
struct UncertaintySources
{
    Mat6d start_covariance{ Mat6d::Zero() };
    std::vector< std::pair< std::size_t, double > > consider{};
    Vec3d burn_sigma{ Vec3d::Zero() };   // km/s
    Vec3d thrust_sigma{ Vec3d::Zero() }; // kN, a finite burn's in RTN (spec 0027 increment 4)
};
// NOLINTEND(readability-redundant-member-init)

// A target's standard deviation after the plan, and that of each source alone (their squares add up).
struct TargetUncertainty
{
    double sigma{ 0.0 };
    double start{ 0.0 };
    double consider{ 0.0 };
    double burns{ 0.0 };
};

namespace detail::plan_impl
{

// The consider parameters' share of each target's variance, by central differences.
[[nodiscard]] inline std::expected< std::vector< double >, Error > consider_variances(
    const PlanSetup& s, const std::vector< double >& z, const std::vector< std::pair< std::size_t, double > >& consider,
    std::size_t m )
{
    const auto nominal = s.model->parameters();
    std::vector< double > out( m, 0.0 );
    for ( const auto& [index, sigma] : consider )
    {
        if ( index >= nominal.size() )
        {
            return std::unexpected{ error( "a consider parameter the model does not have" ) };
        }
        const double h = nominal[index] != 0.0 ? 1e-3 * std::fabs( nominal[index] ) : 1e-3;
        std::vector< double > values( nominal.begin(), nominal.end() );
        values[index] = nominal[index] + h;
        const auto plus = plan_targets( s, z, nullptr, PlanSeeds< double >{ .parameters = values } );
        values[index] = nominal[index] - h;
        const auto minus = plan_targets( s, z, nullptr, PlanSeeds< double >{ .parameters = values } );
        if ( !plus || !minus )
        {
            return std::unexpected{ plus ? minus.error() : plus.error() };
        }
        for ( std::size_t i = 0; i < m; ++i )
        {
            const double share = ( ( *plus )[i] - ( *minus )[i] ) / ( 2.0 * h ) * sigma;
            out[i] += share * share;
        }
    }
    return out;
}

} // namespace detail::plan_impl

// The targets' uncertainty for the plan z: the partials to the start state and to the burns' components by one
// evaluation in dual numbers (the burns as offsets of value zero), those to the consider parameters by central
// differences of a thousandth of the value (or of 1e-3 where it is zero).
[[nodiscard]] inline std::expected< std::vector< TargetUncertainty >, Error > plan_uncertainty(
    const PlanSetup& s, const std::vector< double >& z, const UncertaintySources& u )
{
    const std::size_t nb = s.burns.size();
    const std::size_t columns = 6 + 3 * nb;
    PlanSeeds< AdScalar > seeds;
    Vec< AdScalar, 6 > x0;
    for ( std::size_t i = 0; i < 6; ++i )
    {
        x0[static_cast< Eigen::Index >( i )] = AdScalar::variable( s.x0[static_cast< Eigen::Index >( i )], i, columns );
    }
    seeds.x0 = x0;
    for ( std::size_t b = 0; b < nb; ++b )
    {
        seeds.burn_offsets.push_back(
            { AdScalar::variable( 0.0, 6 + 3 * b, columns ), AdScalar::variable( 0.0, 6 + 3 * b + 1, columns ),
              AdScalar::variable( 0.0, 6 + 3 * b + 2, columns ) } );
    }
    const std::vector< AdScalar > zd( z.begin(), z.end() );
    const auto g = plan_targets( s, zd, nullptr, seeds );
    if ( !g )
    {
        return std::unexpected{ g.error() };
    }
    const std::size_t m = g->size();
    const auto consider = detail::plan_impl::consider_variances( s, z, u.consider, m );
    if ( !consider )
    {
        return std::unexpected{ consider.error() };
    }
    std::vector< TargetUncertainty > out( m );
    for ( std::size_t i = 0; i < m; ++i )
    {
        const AdScalar& gi = ( *g )[i];
        const Vec6d jx{ gi.d.get( 0 ), gi.d.get( 1 ), gi.d.get( 2 ), gi.d.get( 3 ), gi.d.get( 4 ), gi.d.get( 5 ) };
        double burns = 0.0;
        for ( std::size_t c = 6; c < columns; ++c )
        {
            const Vec3d& sigma = s.burns[( c - 6 ) / 3].finite ? u.thrust_sigma : u.burn_sigma;
            const double share = gi.d.get( c ) * sigma[static_cast< Eigen::Index >( ( c - 6 ) % 3 )];
            burns += share * share;
        }
        out[i].start = std::sqrt( std::max( 0.0, jx.dot( u.start_covariance * jx ) ) );
        out[i].burns = std::sqrt( burns );
        out[i].consider = std::sqrt( ( *consider )[i] );
        out[i].sigma = std::sqrt( out[i].start * out[i].start + ( *consider )[i] + burns );
    }
    return out;
}

// The strategies of spec 0021: their burns and unknowns. `along_track`: one along-track burn at `place` (z = Δv_T).
// `along_track_pair`: two, half a revolution apart (z = Δv_T1, Δv_T2), the first at `place`; with
// `free_latitude`, the first burn's argument of latitude is a third unknown, z[2].
[[nodiscard]] inline std::vector< Burn > along_track( const Place& place )
{
    return { Burn{ .place = place, .free = { std::nullopt, std::size_t{ 0 }, std::nullopt } } };
}

[[nodiscard]] inline std::vector< Burn > along_track_pair( Place place, bool free_latitude = false )
{
    if ( free_latitude )
    {
        place.rule = PlaceRule::ArgumentOfLatitude;
        place.free_latitude = 2;
    }
    return { Burn{ .place = place, .free = { std::nullopt, std::size_t{ 0 }, std::nullopt } },
             Burn{ .place = Place{ .rule = PlaceRule::HalfRevolutionLater },
                   .free = { std::nullopt, std::size_t{ 1 }, std::nullopt } } };
}

// Spec 0021 revision 5: one cross-track burn at `place` (z = Δv_N): at a node for the inclination, a quarter
// revolution from it for the node.
[[nodiscard]] inline std::vector< Burn > cross_track( const Place& place )
{
    return { Burn{ .place = place, .free = { std::nullopt, std::nullopt, std::size_t{ 0 } } } };
}

// A target's wanted value with its tolerance (spec 0021's defaults: 1 m in a, 1e-7 in e).
struct TargetValue
{
    TargetKind kind{ TargetKind::SemiMajorAxis };
    double value{ 0.0 };
    double tolerance{ 1e-3 };
};

// The targets' functions for the solver: plan_targets with each angle wrapped to within half a turn of its wanted
// value (spec 0021 revision 5).
[[nodiscard]] inline auto wrapped(
    const PlanSetup& s, const std::vector< TargetValue >& targets, PlanSeeds< AdScalar > seeds )
{
    return [s, targets, seeds = std::move( seeds )](
               const std::vector< AdScalar >& z ) -> std::expected< std::vector< AdScalar >, Error >
    {
        auto g = plan_targets( s, z, nullptr, seeds );
        if ( !g )
        {
            return g;
        }
        for ( std::size_t i = 0; i < targets.size(); ++i )
        {
            if ( is_angle( targets[i].kind ) )
            {
                const double turns =
                    std::round( ( math::primal( ( *g )[i] ) - targets[i].value ) / ( 2.0 * std::numbers::pi ) );
                ( *g )[i] = ( *g )[i] - turns * 2.0 * std::numbers::pi;
            }
        }
        return g;
    };
}

// The plan as a dense problem (spec 0021 (10)): the unknowns are Δv components in km/s (scale 1 cm/s) and
// arguments of latitude in radians (scale 1e-3), the constraints the targets; dg / dz by dual numbers.
[[nodiscard]] inline DenseProblem plan_problem( PlanSetup s, const std::vector< TargetValue >& targets )
{
    s.targets.clear();
    DenseProblem p;
    for ( const TargetValue& t : targets )
    {
        s.targets.push_back( t.kind );
        p.constraints.push_back(
            Constraint{
                .name = detail::plan_impl::target_name( t.kind ), .target = t.value, .tolerance = t.tolerance } );
    }
    p.variables.assign( s.unknowns, Variable{ .name = "dv", .scale = 1e-5 } );
    for ( const Burn& b : s.burns )
    {
        if ( b.place.free_latitude && *b.place.free_latitude < s.unknowns )
        {
            p.variables[*b.place.free_latitude] = Variable{ .name = "u", .scale = 1e-3 };
        }
    }
    p.evaluate = by_ad( wrapped( s, targets, PlanSeeds< AdScalar >{} ), targets.size() );
    return p;
}

// Spec 0021's first guess by Gauss's equations for a circular orbit: for the along-track strategies, the Δv_T that
// change the mean a by `delta_a` (Δa = 2 Δv_T / n) and, for a pair, the eccentricity vector by `delta_e` (each burn
// moves it by 2 Δv_T / v along its direction, the second burn half a turn later); the pair's argument of latitude,
// where free, along the wanted change of e. `u_first`: the first burn's argument of latitude where it is fixed.
[[nodiscard]] inline Eigen::VectorXd first_guess(
    const PlanSetup& s, double delta_a, const Eigen::Vector2d& delta_e, double u_first )
{
    const double a = dynamics::elements( s.x0, s.mu ).a;
    const double n = std::sqrt( s.mu / ( a * a * a ) );
    const double v = n * a;
    Eigen::VectorXd z = Eigen::VectorXd::Zero( static_cast< Eigen::Index >( s.unknowns ) );
    if ( s.burns.size() == 1 )
    {
        z[0] = n * delta_a / 2.0;
        return z;
    }
    const bool free = s.burns.front().place.free_latitude.has_value();
    const double u = free ? std::atan2( delta_e[1], delta_e[0] ) : u_first;
    const double along = delta_e[0] * std::cos( u ) + delta_e[1] * std::sin( u ); // the part a pair at u can make
    const double sum = n * delta_a / 2.0;                                         // Δv_T1 + Δv_T2
    const double difference = v * along / 2.0;                                    // Δv_T1 - Δv_T2
    z[0] = ( sum + difference ) / 2.0;
    z[1] = ( sum - difference ) / 2.0;
    if ( free && s.unknowns > 2 )
    {
        z[2] = u;
    }
    return z;
}

} // namespace lunorbit::problem
