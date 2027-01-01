// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The attitude over a revolution of an averaged orbit (spec 0029), tier K: the body's axes from a quaternion, the
// kinematics of the quaternion and the body rates in the eccentric longitude (5), Hermite–Simpson's defects on an
// interval (8), the power lost (7); and option 2's blocks (13): a node's pointing across the law's direction at a
// design point's state and costates and its share of the objective, an interval's defects with dt / dF from the point's
// state. For the host's collocations (problem/host/attitude.hpp, attitude_transfer.hpp) and a device's (lunorbit-gpu).
#include <array>
#include <cstddef>

#include "lunorbit/config.hpp"
#include "lunorbit/dynamics/averaged.hpp"
#include "lunorbit/dynamics/equinoctial.hpp"
#include "lunorbit/math/real.hpp"
#include "lunorbit/math/vector_ops.hpp"

namespace lunorbit::dynamics
{

// Spec 0029 (5): the body's agility envelope on each body axis [rad/s, rad/s^2].
struct AttitudeLimits
{
    double rate{ 0.5 * 3.141592653589793 / 180.0 }; // NOLINT(modernize-use-std-numbers): <numbers> is not tier K
    double acceleration{ 0.01 * 3.141592653589793 / 180.0 }; // NOLINT(modernize-use-std-numbers)
};

// (7): delta under the square root.
inline constexpr double power_floor = 1e-12;

// (20), (28), (37): `thrusting`, the thrust's weight from which +Z is held on the law: one half, where the engine
// switches (revision 15; 1e-3 before, which held +Z through the whole of the switch's smooth edge); `pointing_hold`,
// the logistic's argument there (logistic( 0 ) = 1 / 2); `pointing_margin`, the depth into a coast, in its switch's
// widths, from which +Z is free (revision 15: 2, a weight of 0.12; 10 before. Of the widths measured from 1 to 20 it
// and 10 left the fewest solves unconverged on GTO to GEO with coasts, spec 0029's results of revision 15).
inline constexpr double thrusting = 0.5;
inline constexpr double pointing_hold = 0.0;
inline constexpr double pointing_margin = 2.0;

// (28), (37): how far the pointing is released at a switch's (the light's, the zone's) argument z: 0 wherever the
// logistic is at least one half (z >= -hold), 1 from z = -margin, the quintic smoothstep x^3 ( 10 - 15 x + 6 x^2 )
// between (C2).
template< class T >
[[nodiscard]] LUNORBIT_HD T pointing_release( const T& z, double margin ) noexcept
{
    constexpr double hold = pointing_hold; // a local copy for device code (low_precision_bodies.hpp)
    const T x = ( -z - hold ) / ( margin - hold );
    const T c = select( x < 0.0, T{ 0.0 }, select( x > 1.0, T{ 1.0 }, x ) );
    return c * c * c * ( 10.0 - 15.0 * c + 6.0 * c * c );
}

// (19), (28): b from the releases of the switch, the light and the zone (0 where the model has none): 1e-9 where all
// hold (+Z within 1.4e-9 rad of the law: a slack's column never empty, its KKT rows regular), 1 where any is free.
inline constexpr double pointing_floor = 1e-9;
// Revision 10: (30) +Z's cone at the midpoints [rad, an axis], the least and the most of the mesh's own
// (`mesh_cone`); (7)'s slewing weight; (31) the weight of the accelerations' variation from mesh point to mesh point.
inline constexpr double pointing_cone = 1e-3;
inline constexpr double pointing_cone_most = 0.2;
inline constexpr double attitude_slewing = 1e-6;
inline constexpr double attitude_jerk = 1e-5;
// Revision 14, (36): the multiple of the mean motion squared against which the slewing's and the jerk's accelerations
// are measured where the body's limit is beyond it (500: a half turn within a fortieth of the revolution; the value
// that left the fewest solves unconverged on GTO to GEO with coasts, spec 0029's results of revision 14).
inline constexpr double attitude_smoothing = 500.0;

// (38): a revolution whose pointing asks more than this many times what the body reaches across +Z is answered
// infeasible at once, unsolved. 1: the bound itself, without leeway (spec 0029 revision 16; nothing has converged
// above it).
inline constexpr double attitude_refusal = 1.0;

// (36): the factor on (7)'s and (31)'s weights, ( alpha_max / alpha_ref )^2 with alpha_ref the lesser of the body's
// acceleration limit and `multiple` times the revolution's mean motion squared: 1 where the limit is the lesser (an
// infinite multiple: the limit alone, the weights as given).
[[nodiscard]] LUNORBIT_HD inline double smoothing_factor( double limit, double mean_motion, double multiple ) noexcept
{
    const double ratio = limit / ( multiple * mean_motion * mean_motion );
    return ratio > 1.0 ? ratio * ratio : 1.0;
}

template< class T >
[[nodiscard]] LUNORBIT_HD T
pointing_bound( const T& released_switch, const T& released_light, const T& released_zone ) noexcept
{
    constexpr double floor = pointing_floor; // a local copy for device code (low_precision_bodies.hpp)
    const T held = ( 1.0 - released_switch ) * ( 1.0 - released_light ) * ( 1.0 - released_zone );
    return 1.0 - ( 1.0 - floor ) * held;
}

// (30): the cone of a revolution in M intervals where none is given: 2 ( 2 pi / M )^4, a Hermite interpolant's
// error over an interval of the revolution with a margin, no less than 1e-3 rad and no more than 0.2: 1e-3 from 43
// intervals on, 3e-3 at 32, 0.048 at 16 (measured on GTO to GEO with coasts: at 16 intervals a cone of 0.01 is
// infeasible and 0.05 converges; at 32, 1e-3 converges).
[[nodiscard]] LUNORBIT_HD inline double mesh_cone( std::size_t intervals ) noexcept
{
    const double h = 2.0 * 3.141592653589793 / static_cast< double >( intervals ); // NOLINT(modernize-use-std-numbers)
    const double c = 2.0 * h * h * h * h;
    if ( c < pointing_cone )
    {
        return pointing_cone;
    }
    return c > pointing_cone_most ? pointing_cone_most : c;
}

// (30), revision 10: the pointing's bound at point j of a revolution: a mesh point's (even j) as it is (+Z on the law
// while thrusting, to the floor), a midpoint's no less than the cone, b + ( 1 - b ) cone (the cone while thrusting,
// 1 on a coast): between the mesh points +Z is the Hermite interpolant's, held within the cone.
template< class T >
[[nodiscard]] LUNORBIT_HD T midpoint_bound( const T& bound, double cone, std::size_t j ) noexcept
{
    return j % 2 == 1 ? T{ bound + ( 1.0 - bound ) * cone } : bound;
}

// The body's Y and Z in the frame from a quaternion of any norm (R( q ) / | q |^2's columns).
template< class T >
struct BodyAxes
{
    std::array< T, 3 > y;
    std::array< T, 3 > z;
};

template< class T >
[[nodiscard]] LUNORBIT_HD BodyAxes< T > body_axes( const T& w, const T& x, const T& y, const T& z ) noexcept
{
    const T n = w * w + x * x + y * y + z * z;
    return BodyAxes< T >{
        .y = { 2.0 * ( x * y - w * z ) / n, ( w * w - x * x + y * y - z * z ) / n, 2.0 * ( y * z + w * x ) / n },
        .z = { 2.0 * ( x * z + w * y ) / n, 2.0 * ( y * z - w * x ) / n, ( w * w - x * x - y * y + z * z ) / n }
    };
}

// (5): d x / d F at a point: x = ( q, the rates over their limit ), the accelerations over theirs; tau = dt / dF (a
// double, or of the scalar type where it depends on unknowns: option 2's).
template< class T, class S >
[[nodiscard]] LUNORBIT_HD std::array< T, 7 > attitude_rates(
    const std::array< T, 10 >& u, const S& tau, const AttitudeLimits& limits ) noexcept
{
    const T& w = u[0];
    const T& x = u[1];
    const T& y = u[2];
    const T& z = u[3];
    const T a = u[4] * limits.rate;
    const T b = u[5] * limits.rate;
    const T c = u[6] * limits.rate;
    const S half = 0.5 * tau;
    const S scale = tau * limits.acceleration / limits.rate;
    // dq/dt = 1/2 q (x) ( 0, omega ), Hamilton's product, the scalar first.
    return { half * ( -x * a - y * b - z * c ),
             half * ( w * a + y * c - z * b ),
             half * ( w * b + z * a - x * c ),
             half * ( w * c + x * b - y * a ),
             scale * u[7],
             scale * u[8],
             scale * u[9] };
}

// (8): an interval's 14 defects (Simpson's on q and the rates, then Hermite's) from its three points' unknowns (a, the
// midpoint m, b) and their dt / dF, the interval h. Revision 10, (29): the acceleration is linear over the interval,
// the midpoint's the ends' mean (m's own acceleration is not read: with it free and +Z held at the midpoint the
// accelerations carried a sawtooth, mesh points against midpoints, that the rates never saw).
template< class T, class S >
[[nodiscard]] LUNORBIT_HD std::array< T, 14 > attitude_defects(
    double h, const AttitudeLimits& limits, const std::array< T, 10 >& a, const std::array< T, 10 >& m,
    const std::array< T, 10 >& b, const S& ta, const S& tm, const S& tb ) noexcept
{
    std::array< T, 10 > mid = m;
    for ( std::size_t c = 7; c < 10; ++c )
    {
        mid[c] = 0.5 * ( a[c] + b[c] );
    }
    const auto fa = attitude_rates( a, ta, limits );
    const auto fm = attitude_rates( mid, tm, limits );
    const auto fb = attitude_rates( b, tb, limits );
    std::array< T, 14 > out{};
    for ( std::size_t c = 0; c < 7; ++c )
    {
        out[c] = b[c] - a[c] - ( h / 6.0 ) * ( fa[c] + 4.0 * fm[c] + fb[c] );
        out[7 + c] = m[c] - 0.5 * ( a[c] + b[c] ) - ( h / 8.0 ) * ( fa[c] - fb[c] );
    }
    return out;
}

// (7): the power lost, 1 - sqrt( 1 - c^2 + delta ) without the cancellation, c = s . Y.
template< class T >
[[nodiscard]] LUNORBIT_HD T power_lost( const T& c ) noexcept
{
    constexpr double floor = power_floor; // a local copy for device code (low_precision_bodies.hpp)
    return ( c * c - floor ) / ( 1.0 + sqrt( 1.0 - c * c + floor ) );
}

// Option 2's revolution (13): its intervals M (2 M points, F_k = pi k / M), the wrap's sign s, the body's limits, the
// slewing's weight; the transfer's mu and the scale p0 of its state's p.
struct AttitudeRevolution
{
    std::size_t intervals{ 16 };
    double sign{ 1.0 };
    AttitudeLimits limits{};
    double slewing{ attitude_slewing };
    double mu{ 0.0 };
    double p0{ 1.0 };
    double margin{ pointing_margin }; // (20), with coasts
    double cone{ pointing_cone };     // (30): +Z's cone at the midpoints (the caller's, or mesh_cone's)

    [[nodiscard]] LUNORBIT_HD std::size_t count() const noexcept { return 2 * intervals; }
    [[nodiscard]] LUNORBIT_HD double h() const noexcept
    {
        return 2.0 * 3.141592653589793 / static_cast< double >( intervals ); // NOLINT(modernize-use-std-numbers)
    }
    [[nodiscard]] LUNORBIT_HD double longitude( std::size_t k ) const noexcept
    {
        return 0.5 * h() * static_cast< double >( k );
    }
    // Simpson's weight in F of point k: h / 3 at an interval's end (two intervals'), 2 h / 3 at a midpoint.
    [[nodiscard]] LUNORBIT_HD double weight( std::size_t k ) const noexcept
    {
        return ( k % 2 == 0 ? 2.0 : 4.0 ) * h() / 6.0;
    }
};

// A node's inputs: its q (4), alpha / alpha_max (3), the point's y ( p / p0, f, g, h, k ) (5), its costates (5); an
// interval's: its three points' unknowns (30), rho (the wrap's), the point's p / p0, f, g.
inline constexpr std::size_t attitude_node_inputs = 17;
inline constexpr std::size_t attitude_node_costates = 12;
inline constexpr std::size_t attitude_interval_inputs = 34;

template< class T >
struct AttitudeNode
{
    std::array< T, 2 > pointing;
    T objective;
};

// (6), (7), (13) at node j of a design point's revolution from its inputs u: +Z across the law's direction at the
// point's state and costates (u_1 along t x the orbit's normal, u_2 = t x u_1), and the node's share of the power lost
// (the Sun's direction `sun`) and of the slewing, its time weight from the point's f, g (dt / dF over the period is
// ( 1 - f cos F - g sin F ) / 2 pi).
template< class T >
[[nodiscard]] LUNORBIT_HD AttitudeNode< T > attitude_node(
    const AttitudeRevolution& r, std::size_t j, const double* sun,
    const std::array< T, attitude_node_inputs >& u ) noexcept
{
    constexpr double pi = 3.141592653589793; // NOLINT(modernize-use-std-numbers): <numbers> is not tier K
    const double fj = r.longitude( j );
    const T p = u[7] * r.p0;
    const T& f = u[8];
    const T& g = u[9];
    const T& h = u[10];
    const T& k = u[11];
    Costates< T > lambda;
    for ( int c = 0; c < 5; ++c )
    {
        lambda[c] = u[attitude_node_costates + static_cast< std::size_t >( c )];
    }
    const T longitude = true_longitude( f, g, T{ fj } );
    const Equinoctial< T > el{ .p = p, .f = f, .g = g, .h = h, .k = k, .L = longitude };
    const Steering< T > law = steering( gauss_equations( el, r.mu ), lambda, p );
    const T s2 = 1.0 + h * h + k * k;
    const Vec3< T > radial = detail::averaged_impl::radial( h, k, s2, cos( longitude ), sin( longitude ) );
    const Vec3< T > normal{ 2.0 * k / s2, -2.0 * h / s2, ( 1.0 - h * h - k * k ) / s2 };
    const Vec3< T > along = cross( normal, radial );
    Vec3< T > t;
    for ( int c = 0; c < 3; ++c )
    {
        t[c] = radial[c] * law.direction[0] + along[c] * law.direction[1] + normal[c] * law.direction[2];
    }
    Vec3< T > u1 = cross( t, normal );
    const T size = norm( u1 );
    for ( int c = 0; c < 3; ++c )
    {
        u1[c] = u1[c] / size;
    }
    const Vec3< T > u2 = cross( t, u1 );
    const BodyAxes< T > e = body_axes( u[0], u[1], u[2], u[3] );
    AttitudeNode< T > out{};
    out.pointing[0] = e.z[0] * u1[0] + e.z[1] * u1[1] + e.z[2] * u1[2];
    out.pointing[1] = e.z[0] * u2[0] + e.z[1] * u2[1] + e.z[2] * u2[2];
    const T c = e.y[0] * sun[0] + e.y[1] * sun[1] + e.y[2] * sun[2];
    const T slew = u[4] * u[4] + u[5] * u[5] + u[6] * u[6];
    const T time = ( r.weight( j ) / ( 2.0 * pi ) ) * ( 1.0 - f * cos( fj ) - g * sin( fj ) );
    out.objective = time * ( power_lost( c ) + r.slewing * slew );
    return out;
}

// Increment 4's node (19) to (24): its inputs the continuous node's 17, then the switch's threshold and radius (22)
// (the point's, unread where the thrust has no switch), then its two slacks.
inline constexpr std::size_t attitude_coast_inputs = 21;
inline constexpr std::size_t attitude_coast_threshold = 17;
inline constexpr std::size_t attitude_coast_slacks = 19;

// (19), (20), (24), (27), (28) at node j of a design point's revolution from its inputs u: Z . u_j less b s_j, b from
// the switch (`switched`: the thrust on for a fraction, its threshold and radius among the inputs), the light (the
// model's eclipses) and the zone about the Sun's line (the model's exclusion), the Sun at `model_sun` (the model's at
// the point's time); the node's share of the power lost, in the light, and of the slewing.
template< class T >
[[nodiscard]] LUNORBIT_HD AttitudeNode< T > attitude_coast_node(
    const AttitudeRevolution& r, const AveragedModel& m, bool switched, std::size_t j, const double* sun,
    const double* model_sun, const std::array< T, attitude_coast_inputs >& u ) noexcept
{
    constexpr double pi = 3.141592653589793; // NOLINT(modernize-use-std-numbers): <numbers> is not tier K
    const double fj = r.longitude( j );
    const T p = u[7] * r.p0;
    const T& f = u[8];
    const T& g = u[9];
    const T& h = u[10];
    const T& k = u[11];
    Costates< T > lambda;
    for ( int c = 0; c < 5; ++c )
    {
        lambda[c] = u[attitude_node_costates + static_cast< std::size_t >( c )];
    }
    const T longitude = true_longitude( f, g, T{ fj } );
    const Equinoctial< T > el{ .p = p, .f = f, .g = g, .h = h, .k = k, .L = longitude };
    const Steering< T > law = steering( gauss_equations( el, r.mu ), lambda, p );
    const T s2 = 1.0 + h * h + k * k;
    const Vec3< T > radial = detail::averaged_impl::radial( h, k, s2, cos( longitude ), sin( longitude ) );
    const Vec3< T > normal{ 2.0 * k / s2, -2.0 * h / s2, ( 1.0 - h * h - k * k ) / s2 };
    const Vec3< T > along = cross( normal, radial );
    Vec3< T > t;
    for ( int c = 0; c < 3; ++c )
    {
        t[c] = radial[c] * law.direction[0] + along[c] * law.direction[1] + normal[c] * law.direction[2];
    }
    Vec3< T > u1 = cross( t, normal );
    const T size = norm( u1 );
    for ( int c = 0; c < 3; ++c )
    {
        u1[c] = u1[c] / size;
    }
    const Vec3< T > u2 = cross( t, u1 );
    // (20): the switch's and the light's releases; the light itself for the power (24).
    AveragedState< T > x;
    x[0] = p;
    x[1] = f;
    x[2] = g;
    x[3] = h;
    x[4] = k;
    x[5] = T{ 1.0 }; // the mass: unread
    T released_switch{ 0.0 };
    T released_light{ 0.0 };
    T released_zone{ 0.0 };
    T light{ 1.0 };
    const Vec3< T > place{ T{ model_sun[0] }, T{ model_sun[1] }, T{ model_sun[2] } };
    if ( switched )
    {
        const T score = detail::averaged_impl::score( x, longitude, law.effectivity, m );
        released_switch = pointing_release(
            T{ ( score - u[attitude_coast_threshold] ) / u[attitude_coast_threshold + 1] }, r.margin );
    }
    if ( m.eclipses )
    {
        const T argument = detail::averaged_impl::shadow_argument( x, longitude, m, place );
        released_light = pointing_release( argument, r.margin );
        light = detail::averaged_impl::logistic( argument ).value;
    }
    if ( detail::averaged_impl::excluding( m ) ) // (27)
    {
        released_zone = pointing_release(
            detail::averaged_impl::exclusion_argument( x, longitude, law.direction, m, place ), r.margin );
    }
    // (19), (28); (30): at a midpoint no less than the cone.
    const T bound = midpoint_bound( pointing_bound( released_switch, released_light, released_zone ), r.cone, j );
    const BodyAxes< T > e = body_axes( u[0], u[1], u[2], u[3] );
    AttitudeNode< T > out{};
    out.pointing[0] = e.z[0] * u1[0] + e.z[1] * u1[1] + e.z[2] * u1[2] - bound * u[attitude_coast_slacks];
    out.pointing[1] = e.z[0] * u2[0] + e.z[1] * u2[1] + e.z[2] * u2[2] - bound * u[attitude_coast_slacks + 1];
    const T c = e.y[0] * sun[0] + e.y[1] * sun[1] + e.y[2] * sun[2];
    const T slew = u[4] * u[4] + u[5] * u[5] + u[6] * u[6];
    const T time = ( r.weight( j ) / ( 2.0 * pi ) ) * ( 1.0 - f * cos( fj ) - g * sin( fj ) );
    out.objective = time * ( light * power_lost( c ) + r.slewing * slew );
    return out;
}

// (5), (8), (13) for interval i of a design point's revolution from its inputs u: the 14 defects, dt / dF at its three
// points from the point's p, f, g (( 1 - f cos F - g sin F ) / n), the last interval's end the start's q times s rho.
template< class T >
[[nodiscard]] LUNORBIT_HD std::array< T, 14 > attitude_interval(
    const AttitudeRevolution& r, std::size_t i, const std::array< T, attitude_interval_inputs >& u ) noexcept
{
    const T p = u[31] * r.p0;
    const T& f = u[32];
    const T& g = u[33];
    const T semi = p / ( 1.0 - f * f - g * g );
    const T n = sqrt( r.mu / ( semi * semi * semi ) );
    std::array< T, 10 > pa{};
    std::array< T, 10 > pm{};
    std::array< T, 10 > pb{};
    for ( std::size_t c = 0; c < 10; ++c )
    {
        pa[c] = u[c];
        pm[c] = u[10 + c];
        pb[c] = u[20 + c];
    }
    if ( 2 * i + 2 == r.count() )
    {
        for ( std::size_t c = 0; c < 4; ++c )
        {
            pb[c] = ( r.sign * u[30] ) * pb[c];
        }
    }
    const std::size_t ka = 2 * i;
    const double fa = r.longitude( ka );
    const double fm = r.longitude( ka + 1 );
    const double fb = r.longitude( ( ka + 2 ) % r.count() );
    const T ta = ( 1.0 - f * cos( fa ) - g * sin( fa ) ) / n;
    const T tm = ( 1.0 - f * cos( fm ) - g * sin( fm ) ) / n;
    const T tb = ( 1.0 - f * cos( fb ) - g * sin( fb ) ) / n;
    return attitude_defects( r.h(), r.limits, pa, pm, pb, ta, tm, tb );
}

} // namespace lunorbit::dynamics
