// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Orbit-averaged dynamics under low thrust (spec 0028 increment 1, (8) to (11)), tier K: the rates of the mean
// equinoctial elements ( p, f, g, h, k ) and of the mass, with the thrust's direction at each point of the
// revolution the primer vector of five costates, averaged by the trapezoid rule over points uniform in the
// eccentric longitude, and J2's first-order secular rates. The thrust on throughout, or for a fraction of each
// revolution's time with the coasts where it is least effective (spec 0028 (30) to (34)); off in the body's shadow
// where the model says so (74), (75). Generic over
// the scalar type and branch-free on data values (ADR-0005): dual numbers give the partials with respect to the
// elements, the mass and the costates.
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>

#include "lunorbit/config.hpp"
#include "lunorbit/dynamics/empirical.hpp"
#include "lunorbit/dynamics/equinoctial.hpp"
#include "lunorbit/dynamics/low_precision_bodies.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/real.hpp"
#include "lunorbit/math/roots.hpp"
#include "lunorbit/math/vector_ops.hpp"

namespace lunorbit::dynamics
{

// Spec 0028 (30): where the coasts of a thrust fraction go. Nodes: thrust arcs centred on the nodes (the points scored
// by cos^2 of the argument of latitude, the coasts at the antinodes); Effectivity: where the thrust is least effective
// (the points scored by the effectivity | B~5^T lambda |).
enum class Placement : std::uint8_t
{
    Nodes,
    Effectivity
};

// The averaged model's constants: the central body, its J2 (unnormalised) and radius, the engine (thrust [kN, so that
// T / m is in km/s^2] and exhaust velocity g0 Isp [km/s]), the number of points over a revolution, and the thrust's
// fraction of each revolution with the coasts' placement and the switch's width.
// Spec 0028 (69): drag in the average, an exponential atmosphere (spec 0014 (4)) rotating with the body about the
// frame's z; the height above the body's ellipsoid to first order in its flattening (the equatorial radius the
// model's `radius`).
struct AveragedDrag
{
    double cd_area{ 0.0 };           // c_D A [km^2]; 0: no drag
    double reference_height{ 0.0 };  // h0 [km]
    double reference_density{ 0.0 }; // rho0 [kg/km^3]
    double scale_height{ 1.0 };      // H [km]
    double rotation{ 0.0 };          // the atmosphere's rate about z [rad/s]
    double flattening{ 0.0 };        // the body's
};

// Spec 0041 (5): the body the averaged dynamics are about.
enum class AveragedCenter : std::uint8_t
{
    Earth,
    Moon
};

// Spec 0028 (70) to (72): the Sun and the Moon in the average, by the low-precision series, at the rates' time t
// (seconds since the epoch); the frame turns EME2000 into the transfer's. Spec 0041 (5), (6): about the Moon, the Sun
// and the Earth, their places the series' less the Moon's; the Moon's pull is read about the Earth alone, the Earth's
// about the Moon alone.
struct AveragedBodies
{
    double sun{ 0.0 };   // the Sun's mu [km^3/s^2]; 0: none
    double moon{ 0.0 };  // the Moon's mu [km^3/s^2] about the Earth; 0: none
    double epoch{ 0.0 }; // the rates' time origin: seconds of TDB (taken for TT) past J2000.0
    Mat3d frame{ Mat3d::Identity() };
    AveragedCenter center{ AveragedCenter::Earth };
    double earth{ 0.0 }; // the Earth's mu [km^3/s^2] about the Moon; 0: none
};

// The rates' time [s since the model's bodies' epoch] (spec 0028 (72)); a model without bodies does not read it.
template< math::Real T >
struct At
{
    T t;
};

struct AveragedModel
{
    double mu{ 0.0 };            // km^3/s^2
    double j2{ 0.0 };            // 0: none
    double radius{ 0.0 };        // km, J2's reference radius
    double thrust{ 0.0 };        // kN
    double exhaust{ 0.0 };       // km/s
    int samples{ 256 };          // spec 0028 test 3: smooth laws exact by 64, a steep one within 3e-5 at 256
    double fraction{ 1.0 };      // spec 0028 (31): the thrust's share of each revolution's time; 1: on throughout
    double switch_width{ 0.05 }; // spec 0028 (32): kappa, the switch's radius over the score's spread (test 28)
    // Spec 0028 (30): where the coasts go (test 30 found the effectivity's placement ill-conditioned on circles).
    Placement placement{ Placement::Nodes };
    // Spec 0028 (41): the thrust's pointing error, a rotation vector in the orbit's RTN axes [rad] (about R: out of the
    // plane, about N: within it); zero: the law's direction.
    double pointing_r{ 0.0 };
    double pointing_t{ 0.0 };
    double pointing_n{ 0.0 };
    // Spec 0028 (60): constant rates added to the mean elements' (p [km/s], f, g, h, k [1/s]): the hybrid transfer's
    // correction of its commanded horizon to the full dynamics' flight; zero: none (the same bits).
    double bias_p{ 0.0 };
    double bias_f{ 0.0 };
    double bias_g{ 0.0 };
    double bias_h{ 0.0 };
    double bias_k{ 0.0 };
    // Spec 0028 (67) to (69): J3 (the reference radius `radius`; 0: none) and drag, averaged numerically.
    double j3{ 0.0 };
    AveragedDrag drag{};
    AveragedBodies bodies{}; // (70) to (72): none by default, the rates free of time
    // Spec 0028 (74), (75): the engine off in the body's shadow, the Sun's place at the bodies' epoch and frame (its mu
    // may be 0); the shadow's edge smoothed over shadow_width points (kappa_e). Off: the rates' bits as before.
    bool eclipses{ false };
    double shadow_width{ 1.0 };
    // Spec 0028 (85), (86): the engine off within sun_exclusion [rad] of the Sun's line (towards the Sun or away from
    // it), the zone's edge smoothed over exclusion_width points; the Sun's place at the bodies' epoch and frame, as the
    // eclipses'. 0: none (the rates' bits as before).
    double sun_exclusion{ 0.0 };
    double exclusion_width{ 1.0 };
};

// The averaged state: the mean elements and the mass [kg].
template< math::Real T >
using AveragedState = Vec< T, 6 >; // p, f, g, h, k, m

// The five costates of ( ln p, f, g, h, k ) (spec 0028 (8)).
template< math::Real T >
using Costates = Vec< T, 5 >;

namespace detail::averaged_impl
{

// Spec 0028 (11): J2's first-order secular rates of ( f, g, h, k ) for the mean elements: the node and the
// perigee turn, a, e and i stay.
template< math::Real T >
LUNORBIT_HD void add_j2( const AveragedState< T >& x, const AveragedModel& m, AveragedState< T >& rates ) noexcept
{
    const T& p = x[0];
    const T& f = x[1];
    const T& g = x[2];
    const T& h = x[3];
    const T& k = x[4];
    const T a = p / ( 1.0 - f * f - g * g );
    const T n = sqrt( m.mu / ( a * a * a ) );
    const T t2 = h * h + k * k;
    const T ci = ( 1.0 - t2 ) / ( 1.0 + t2 );
    const T factor = n * m.j2 * ( m.radius / p ) * ( m.radius / p );
    const T node = -1.5 * factor * ci;
    const T perigee = 0.75 * factor * ( 5.0 * ci * ci - 1.0 );
    const T longitude = perigee + node; // of the perigee, omega + Omega
    rates[1] = rates[1] - g * longitude;
    rates[2] = rates[2] + f * longitude;
    rates[3] = rates[3] - k * node;
    rates[4] = rates[4] + h * node;
    // (60): the hybrid transfer's correction, where there is one.
    if ( m.bias_p != 0.0 || m.bias_f != 0.0 || m.bias_g != 0.0 || m.bias_h != 0.0 || m.bias_k != 0.0 )
    {
        rates[0] = rates[0] + m.bias_p;
        rates[1] = rates[1] + m.bias_f;
        rates[2] = rates[2] + m.bias_g;
        rates[3] = rates[3] + m.bias_h;
        rates[4] = rates[4] + m.bias_k;
    }
}

// Spec 0041 (5): whether the model is about the Moon.
[[nodiscard]] LUNORBIT_HD inline bool about_moon( const AveragedBodies& b ) noexcept
{
    return b.center == AveragedCenter::Moon;
}

// Spec 0028 (71), spec 0041 (6): whether the model has the Moon's pull (about the Earth) or the Earth's (about the
// Moon).
[[nodiscard]] LUNORBIT_HD inline bool lunar_pull( const AveragedBodies& b ) noexcept
{
    return about_moon( b ) ? b.earth != 0.0 : b.moon != 0.0;
}

// Spec 0028 (71): whether the model has the Sun's pull or the other body's of the Earth and the Moon.
[[nodiscard]] LUNORBIT_HD inline bool gravitating( const AveragedModel& m ) noexcept
{
    return m.bodies.sun != 0.0 || lunar_pull( m.bodies );
}

// Spec 0028 (85): whether the model keeps the thrust off the Sun's line.
[[nodiscard]] LUNORBIT_HD inline bool excluding( const AveragedModel& m ) noexcept
{
    return m.sun_exclusion > 0.0;
}

// Spec 0028 (86): whether the thrust is weighted by the time available (the light, the zone's).
[[nodiscard]] LUNORBIT_HD inline bool limited( const AveragedModel& m ) noexcept
{
    return m.eclipses || excluding( m );
}

// Spec 0028 (72), (74), (85): whether the model's rates depend on time (the Sun or the Moon, the Sun's shadow, the
// zone about the Sun's line).
[[nodiscard]] LUNORBIT_HD inline bool timed( const AveragedModel& m ) noexcept
{
    return gravitating( m ) || limited( m );
}

// Spec 0028 (67): whether the model has perturbations averaged numerically (none: the rates' bits as before).
[[nodiscard]] LUNORBIT_HD inline bool perturbed( const AveragedModel& m ) noexcept
{
    return m.j3 != 0.0 || m.drag.cd_area > 0.0 || gravitating( m );
}

// Spec 0028 (70), spec 0041 (6): the bodies' places about the centre in the transfer's frame at the rates' time t (one
// for the whole revolution: the average is first order): the Sun's, the Moon's about the Earth, the Earth's about the
// Moon.
template< math::Real T >
struct Places
{
    Vec3< T > sun;
    Vec3< T > moon;
    Vec3< T > earth;
};

template< math::Real T >
[[nodiscard]] LUNORBIT_HD Vec3< T > turned( const Mat3d& q, const Vec3< T >& v ) noexcept
{
    Vec3< T > out;
    for ( int r = 0; r < 3; ++r )
    {
        out[r] = q( r, 0 ) * v[0] + q( r, 1 ) * v[1] + q( r, 2 ) * v[2];
    }
    return out;
}

// Julian centuries of TT from J2000.0 at the rates' time t (TDB taken for TT).
template< math::Real T >
[[nodiscard]] LUNORBIT_HD T centuries_at( const AveragedBodies& b, const T& t ) noexcept
{
    return ( b.epoch + t ) / ( 86400.0 * 36525.0 );
}

} // namespace detail::averaged_impl

// Spec 0028 (70), spec 0041 (6): the Sun's place about the model's centre in the transfer's frame at the rates' time t
// [km]: the series' geocentric place, less the Moon's about the Moon. The shadow's, the Sun's pull's, the Sun's line's
// and the attitude's.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD Vec3< T > sun_place( const AveragedBodies& b, const T& t ) noexcept
{
    using detail::averaged_impl::turned;
    const T centuries = detail::averaged_impl::centuries_at( b, t );
    Vec3< T > s = low_precision_sun( centuries );
    if ( detail::averaged_impl::about_moon( b ) )
    {
        const Vec3< T > moon = low_precision_moon( centuries );
        for ( int c = 0; c < 3; ++c )
        {
            s[c] = s[c] - moon[c];
        }
    }
    return turned( b.frame, s );
}

namespace detail::averaged_impl
{

template< math::Real T >
[[nodiscard]] LUNORBIT_HD Places< T > places( const AveragedModel& m, const T& t ) noexcept
{
    const T zero{ 0.0 };
    const Vec3< T > none{ zero, zero, zero };
    Places< T > out{ .sun = none, .moon = none, .earth = none };
    if ( m.bodies.sun != 0.0 || limited( m ) )
    {
        out.sun = sun_place( m.bodies, t );
    }
    if ( lunar_pull( m.bodies ) )
    {
        const Vec3< T > moon = low_precision_moon( centuries_at( m.bodies, t ) );
        if ( about_moon( m.bodies ) )
        {
            out.earth = turned( m.bodies.frame, Vec3< T >{ -moon[0], -moon[1], -moon[2] } );
        }
        else
        {
            out.moon = turned( m.bodies.frame, moon );
        }
    }
    return out;
}

// Spec 0028 (71): a third body's pull on r less its pull on the centre, mu ( d / |d|^3 - s / |s|^3 ), d = s - r.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD Vec3< T > third_body( const Vec3< T >& r, const Vec3< T >& s, double mu ) noexcept
{
    Vec3< T > d;
    for ( int c = 0; c < 3; ++c )
    {
        d[c] = s[c] - r[c];
    }
    const T d2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
    const T s2 = s[0] * s[0] + s[1] * s[1] + s[2] * s[2];
    const T kd = mu / ( d2 * sqrt( d2 ) );
    const T ks = mu / ( s2 * sqrt( s2 ) );
    Vec3< T > out;
    for ( int c = 0; c < 3; ++c )
    {
        out[c] = kd * d[c] - ks * s[c];
    }
    return out;
}

// The radial unit vector of the averaged state x's orbit at the true longitude L ( cos L, sin L ), in the transfer's
// frame, from h, k (s2 = 1 + h^2 + k^2).
template< math::Real T >
[[nodiscard]] LUNORBIT_HD Vec3< T > radial( const T& h, const T& k, const T& s2, const T& cl, const T& sl ) noexcept
{
    return Vec3< T >{ ( ( 1.0 + h * h - k * k ) * cl + 2.0 * h * k * sl ) / s2,
                      ( ( 1.0 - h * h + k * k ) * sl + 2.0 * h * k * cl ) / s2, 2.0 * ( h * sl - k * cl ) / s2 };
}

// Spec 0028 (68), (69): the perturbing acceleration in RTN [km/s^2] at the true longitude L of the averaged state x's
// orbit: J3 and drag.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD Vec3< T > perturbation(
    const AveragedState< T >& x, const T& L, const AveragedModel& m, const Places< T >& bodies ) noexcept
{
    const T& p = x[0];
    const T& f = x[1];
    const T& g = x[2];
    const T& h = x[3];
    const T& k = x[4];
    const T cl = cos( L );
    const T sl = sin( L );
    const T w = 1.0 + f * cl + g * sl;
    const T r = p / w;
    // The frame's z in RTN: its radial part is the sine of the latitude.
    const T s2 = 1.0 + h * h + k * k;
    const T zr = 2.0 * ( h * sl - k * cl ) / s2;
    const T zt = 2.0 * ( h * cl + k * sl ) / s2;
    const T zn = ( 1.0 - h * h - k * k ) / s2;
    // (68): J3, P3( s ) = ( 5 s^3 - 3 s ) / 2.
    const T q = m.radius / r;
    const T j3 = m.j3 * m.mu / ( r * r ) * q * q * q;
    const T legendre = 0.5 * ( 5.0 * zr * zr * zr - 3.0 * zr );
    const T slope = 0.5 * ( 15.0 * zr * zr - 3.0 );
    Vec3< T > a{ 4.0 * j3 * legendre, -j3 * slope * zt, -j3 * slope * zn };
    // (69): drag in the rotating atmosphere, on the state's mass.
    const AveragedDrag& d = m.drag;
    const T v = sqrt( m.mu / p );
    const T vr = v * ( f * sl - g * cl );
    const T vt = v * w - d.rotation * r * zn;
    const T vn = d.rotation * r * zt;
    const T height = r - m.radius * ( 1.0 - d.flattening * zr * zr );
    const T rho = d.reference_density * exp( -( height - d.reference_height ) / d.scale_height );
    const T c = -0.5 * rho * d.cd_area / x[5] * sqrt( vr * vr + vt * vt + vn * vn );
    a[0] = a[0] + c * vr;
    a[1] = a[1] + c * vt;
    a[2] = a[2] + c * vn;
    // (71): the Sun and the Moon on the point's position in the transfer's frame, projected on RTN (the frame's axes
    // from the equinoctial elements: R along r, N the orbit's pole, T = N x R).
    if ( gravitating( m ) )
    {
        const Vec3< T > rhat = radial( h, k, s2, cl, sl );
        const Vec3< T > nhat{ 2.0 * k / s2, -2.0 * h / s2, zn };
        const Vec3< T > that{ nhat[1] * rhat[2] - nhat[2] * rhat[1], nhat[2] * rhat[0] - nhat[0] * rhat[2],
                              nhat[0] * rhat[1] - nhat[1] * rhat[0] };
        const Vec3< T > position{ r * rhat[0], r * rhat[1], r * rhat[2] };
        Vec3< T > pull{ T{ 0.0 }, T{ 0.0 }, T{ 0.0 } };
        if ( m.bodies.sun != 0.0 )
        {
            pull = third_body( position, bodies.sun, m.bodies.sun );
        }
        if ( lunar_pull( m.bodies ) )
        {
            // Spec 0041 (6): about the Moon the Earth's pull, its indirect term the Earth's on the Moon.
            const bool moon_centred = about_moon( m.bodies );
            const Vec3< T > other = moon_centred ? third_body( position, bodies.earth, m.bodies.earth )
                                                 : third_body( position, bodies.moon, m.bodies.moon );
            for ( int j = 0; j < 3; ++j )
            {
                pull[j] = pull[j] + other[j];
            }
        }
        a[0] = a[0] + dot( pull, rhat );
        a[1] = a[1] + dot( pull, that );
        a[2] = a[2] + dot( pull, nhat );
    }
    return a;
}

} // namespace detail::averaged_impl

// Spec 0028 (8): the law's direction at one point of the orbit, the unit vector along B~5^T lambda in RTN, and the
// effectivity | B~5^T lambda |. B~5 are Gauss's rows of the dimensionless ( ln p, f, g, h, k ): p's row over p, so
// that the five costates have one unit and comparable sizes.
template< math::Real T >
struct Steering
{
    Vec3< T > direction;
    T effectivity;
};

template< math::Real T >
[[nodiscard]] LUNORBIT_HD Steering< T > steering(
    const GaussEquations< T >& gauss, const Costates< T >& lambda, const T& p ) noexcept
{
    Vec3< T > v{ T{ 0.0 }, T{ 0.0 }, T{ 0.0 } };
    for ( int c = 0; c < 3; ++c )
    {
        v[c] = gauss.b[0][c] * lambda[0] / p;
    }
    for ( int j = 1; j < 5; ++j )
    {
        for ( int c = 0; c < 3; ++c )
        {
            v[c] = v[c] + gauss.b[static_cast< std::size_t >( j )][c] * lambda[j];
        }
    }
    const T size = norm( v );
    return Steering< T >{ .direction = Vec3< T >{ v[0] / size, v[1] / size, v[2] / size }, .effectivity = size };
}

namespace detail::averaged_impl
{

// Spec 0028 (10): the point i of the revolution: its time weight ( 1 - f cos F - g sin F ) / N (dt / dF over the
// period, so that the sum over the N points is the average over time) and Gauss's equations there.
template< math::Real T >
struct Point
{
    T weight;
    T longitude;
    GaussEquations< T > gauss;
};

template< math::Real T >
[[nodiscard]] LUNORBIT_HD Point< T > point( const AveragedState< T >& x, const AveragedModel& m, int i ) noexcept
{
    constexpr double pi = 3.141592653589793; // NOLINT(modernize-use-std-numbers): <numbers> is not tier K
    const double step = 2.0 * pi / m.samples;
    const T& f = x[1];
    const T& g = x[2];
    const T eccentric_longitude{ step * i };
    const T weight =
        ( 1.0 - f * cos( eccentric_longitude ) - g * sin( eccentric_longitude ) ) / static_cast< double >( m.samples );
    const Equinoctial< T > el{
        .p = x[0], .f = f, .g = g, .h = x[3], .k = x[4], .L = true_longitude( f, g, eccentric_longitude )
    };
    return Point< T >{ .weight = weight, .longitude = el.L, .gauss = gauss_equations( el, m.mu ) };
}

// Spec 0028 (32): delta, the radius's floor over the mean effectivity; and the logistic's argument beyond which it is
// 0 or 1 to 4e-18 (its derivatives zero), so that exp never overflows into a dual's parts.
constexpr double switch_floor = 1e-5;
constexpr double logistic_limit = 40.0;

// Spec 0028 (30): the logistic sigma( z ) and its first two derivatives.
template< math::Real T >
struct Logistic
{
    T value;
    T first;
    T second;
};

template< math::Real T >
[[nodiscard]] LUNORBIT_HD Logistic< T > logistic( const T& z ) noexcept
{
    constexpr double limit = logistic_limit; // a local copy for device code (low_precision_bodies.hpp)
    const T limited = select( z < -limit, T{ -limit }, select( z > limit, T{ limit }, z ) );
    const T e = exp( -limited );
    const T value = 1.0 / ( 1.0 + e );
    const T first = value * ( 1.0 - value );
    return Logistic< T >{ .value = value, .first = first, .second = first * ( 1.0 - 2.0 * value ) };
}

// Spec 0028 (41): the direction u turned by the model's pointing error (Rodrigues' rotation by the vector ( r, t, n )
// in RTN); u itself where there is none.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD Vec3< T > pointed( const Vec3< T >& u, const AveragedModel& m ) noexcept
{
    const double angle =
        std::sqrt( m.pointing_r * m.pointing_r + m.pointing_t * m.pointing_t + m.pointing_n * m.pointing_n );
    if ( angle == 0.0 )
    {
        return u;
    }
    const Vec3d k{ m.pointing_r / angle, m.pointing_t / angle, m.pointing_n / angle };
    const double c = std::cos( angle );
    const double s = std::sin( angle );
    const T along = k[0] * u[0] + k[1] * u[1] + k[2] * u[2];
    const Vec3< T > cross{ k[1] * u[2] - k[2] * u[1], k[2] * u[0] - k[0] * u[2], k[0] * u[1] - k[1] * u[0] };
    Vec3< T > out;
    for ( int j = 0; j < 3; ++j )
    {
        out[j] = c * u[j] + s * cross[j] + ( 1.0 - c ) * k[j] * along;
    }
    return out;
}

// Spec 0028 (74): the light at the true longitude L of the averaged state x's orbit, the Sun at `sun` in the transfer's
// frame: a logistic in c - b, c the angle between the body's centre and the Sun seen from the point, b the body's
// apparent radius there (c < b: the Sun's centre behind the body), over the edge's own width: shadow_width points of
// the orbit there (their spacing in true longitude) times the edge's slope dc / dL, floored near grazing.
constexpr double shadow_floor = 0.05;

// The logistic's argument: light = logistic( shadow_argument ); spec 0029 (20) moves it by a margin.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD T
shadow_argument( const AveragedState< T >& x, const T& L, const AveragedModel& m, const Vec3< T >& sun ) noexcept
{
    constexpr double pi = 3.141592653589793; // NOLINT(modernize-use-std-numbers): <numbers> is not tier K
    const T& f = x[1];
    const T& g = x[2];
    const T& h = x[3];
    const T& k = x[4];
    const T cl = cos( L );
    const T sl = sin( L );
    const T w = 1.0 + f * cl + g * sl;
    const T r = x[0] / w;
    const T s2 = 1.0 + h * h + k * k;
    const Vec3< T > rhat = radial( h, k, s2, cl, sl );
    const T distance = norm( sun );
    const Vec3< T > shat{ sun[0] / distance, sun[1] / distance, sun[2] / distance };
    // c by atan2 (its partials finite at c = 0, deep in the shadow); b with the point kept above the surface.
    const Vec3< T > across = cross( rhat, shat );
    const T c = atan2( sqrt( dot( across, across ) + 1e-30 ), -dot( rhat, shat ) );
    const T q = m.radius / r;
    const T sin_b = select( q < 0.999, q, T{ 0.999 } );
    const T b = asin( sin_b );
    // The edge's slope on a circle with the Sun at beta from the plane: sqrt( 1 - sin^2 beta / sin^2 b ), 0 at grazing;
    // floored there smoothly, so that a revolution grazing the shadow stays a few points wide.
    const Vec3< T > nhat{ 2.0 * k / s2, -2.0 * h / s2, ( 1.0 - h * h - k * k ) / s2 };
    const T sin_beta = dot( nhat, shat );
    const T steep = 1.0 - sin_beta * sin_beta / ( sin_b * sin_b );
    constexpr double floor2 = shadow_floor * shadow_floor;
    const T slope = sqrt( floor2 + 0.5 * ( steep + sqrt( steep * steep + floor2 * floor2 ) ) );
    const T spacing = ( 2.0 * pi / m.samples ) * w / sqrt( 1.0 - f * f - g * g );
    return ( c - b ) / ( m.shadow_width * spacing * slope );
}

template< math::Real T >
[[nodiscard]] LUNORBIT_HD T
light( const AveragedState< T >& x, const T& L, const AveragedModel& m, const Vec3< T >& sun ) noexcept
{
    return logistic( shadow_argument( x, L, m, sun ) ).value;
}

// Spec 0028 (85): the zone's logistic's argument at the true longitude L of the averaged state x's orbit, the law's
// direction d in the point's RTN axes, the Sun at `sun` in the transfer's frame: ( sin theta - sin alpha ) over the
// edge's width, theta the angle between the thrust's line and the Sun's, the width exclusion_width points of a
// tangential law's fastest turn, ( 2 pi / N ) / sqrt( 1 - f^2 - g^2 ).
template< math::Real T >
[[nodiscard]] LUNORBIT_HD T exclusion_argument(
    const AveragedState< T >& x, const T& L, const Vec3< T >& d, const AveragedModel& m, const Vec3< T >& sun ) noexcept
{
    constexpr double pi = 3.141592653589793; // NOLINT(modernize-use-std-numbers): <numbers> is not tier K
    const T& h = x[3];
    const T& k = x[4];
    const T s2 = 1.0 + h * h + k * k;
    const Vec3< T > rhat = radial( h, k, s2, cos( L ), sin( L ) );
    const Vec3< T > nhat{ 2.0 * k / s2, -2.0 * h / s2, ( 1.0 - h * h - k * k ) / s2 };
    const Vec3< T > that = cross( nhat, rhat );
    Vec3< T > t;
    for ( int c = 0; c < 3; ++c )
    {
        t[c] = rhat[c] * d[0] + that[c] * d[1] + nhat[c] * d[2];
    }
    const T distance = norm( sun );
    const Vec3< T > shat{ sun[0] / distance, sun[1] / distance, sun[2] / distance };
    const Vec3< T > across = cross( t, shat );
    const T sine = sqrt( dot( across, across ) + 1e-12 ); // smooth on the Sun's line
    const T spacing = ( 2.0 * pi / m.samples ) / sqrt( 1.0 - x[1] * x[1] - x[2] * x[2] );
    return ( sine - std::sin( m.sun_exclusion ) ) / ( std::cos( m.sun_exclusion ) * m.exclusion_width * spacing );
}

// Spec 0028 (86): the share of a point's time the engine may thrust: the light (74) times the zone's (85), each 1 where
// the model has none; the light's bits where there is no zone.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD T available(
    const AveragedState< T >& x, const T& L, const Vec3< T >& d, const AveragedModel& m, const Vec3< T >& sun ) noexcept
{
    if ( !excluding( m ) )
    {
        return light( x, L, m, sun );
    }
    const T zone = logistic( exclusion_argument( x, L, d, m, sun ) ).value;
    return m.eclipses ? T{ light( x, L, m, sun ) * zone } : zone;
}

// Spec 0028 (30): a point's score for the switch at the true longitude L: cos^2( L - Omega ) =
// ( h cos L + k sin L )^2 / ( h^2 + k^2 ) (the placement Nodes: an inclined orbit), or the effectivity.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD T
score( const AveragedState< T >& x, const T& longitude, const T& effectivity, const AveragedModel& m ) noexcept
{
    if ( m.placement == Placement::Effectivity )
    {
        return effectivity;
    }
    const T c = x[3] * cos( longitude ) + x[4] * sin( longitude );
    return c * c / ( x[3] * x[3] + x[4] * x[4] );
}

} // namespace detail::averaged_impl

// Spec 0028 (31), (32): the switch of a revolution: the threshold eta (its primal value, by Brent's method) and the
// radius epsilon (with its partials).
template< math::Real T >
struct ThrustSwitch
{
    double threshold;
    T radius;
};

// Spec 0028 (31), (32), (37): the switch of the revolution of x under lambda for the fraction (below one); with
// eclipses (78) the fraction of the time in the light, the points weighted by their light at the rates' time.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD ThrustSwitch< T > thrust_switch(
    const AveragedState< T >& x, const Costates< T >& lambda, const AveragedModel& m, const T& fraction,
    const At< T >& time = At< T >{ T{ 0.0 } } ) noexcept
{
    using detail::averaged_impl::point;
    // (32): the time-weighted mean and spread of the effectivity, about the first point's value (a shift that keeps
    // the variance free of cancellation); the primal extremes bracket the threshold.
    T weights{ 0.0 };
    T sum{ 0.0 };
    T squares{ 0.0 };
    double shift = 0.0;
    double low = std::numeric_limits< double >::infinity();
    double high = -std::numeric_limits< double >::infinity();
    for ( int i = 0; i < m.samples; ++i )
    {
        const auto pt = point( x, m, i );
        const T e = detail::averaged_impl::score( x, pt.longitude, steering( pt.gauss, lambda, x[0] ).effectivity, m );
        const double value = math::primal( e );
        if ( i == 0 )
        {
            shift = value;
        }
        low = std::fmin( low, value );
        high = std::fmax( high, value );
        const T d = e - shift;
        weights = weights + pt.weight;
        sum = sum + pt.weight * d;
        squares = squares + pt.weight * d * d;
    }
    const T deviation = sum / weights;
    const T mean = shift + deviation;
    const T variance = squares / weights - deviation * deviation;
    const T floor = detail::averaged_impl::switch_floor * mean;
    const T radius = m.switch_width * sqrt( variance + floor * floor );
    // (31) on the primal values: the effectivities recomputed in double (nothing stored per point).
    AveragedState< double > xd;
    for ( int j = 0; j < 6; ++j )
    {
        xd[j] = math::primal( x[j] );
    }
    Costates< double > ld;
    for ( int j = 0; j < 5; ++j )
    {
        ld[j] = math::primal( lambda[j] );
    }
    const double r = math::primal( radius );
    const double phi = math::primal( fraction );
    // (78), (86): the Sun's place (primal) for the points' light and the zone; none without them.
    Vec3< double > sun{ 0.0, 0.0, 0.0 };
    if ( detail::averaged_impl::limited( m ) )
    {
        const auto place = detail::averaged_impl::places( m, math::primal( time.t ) ).sun;
        sun = Vec3< double >{ math::primal( place[0] ), math::primal( place[1] ), math::primal( place[2] ) };
    }
    const auto share = [&]( double eta )
    {
        double w = 0.0;
        double on = 0.0;
        for ( int i = 0; i < m.samples; ++i )
        {
            const auto pt = point( xd, m, i );
            const Steering< double > law = steering( pt.gauss, ld, xd[0] );
            const double e = detail::averaged_impl::score( xd, pt.longitude, law.effectivity, m );
            const double lit =
                detail::averaged_impl::limited( m )
                    ? pt.weight * detail::averaged_impl::available( xd, pt.longitude, law.direction, m, sun )
                    : pt.weight;
            w += lit;
            on += lit * detail::averaged_impl::logistic( ( e - eta ) / r ).value;
        }
        return on / w - phi;
    };
    const double a = low - detail::averaged_impl::logistic_limit * r;
    const double b = high + detail::averaged_impl::logistic_limit * r;
    const auto root = math::brent_root( share, a, b, share( a ), share( b ), 1e-13 * r, 200 );
    return ThrustSwitch< T >{ .threshold = root.x, .radius = radius };
}

// Spec 0028 (31), (32): the switch for the model's fraction (below one), at the rates' time (78).
template< math::Real T >
[[nodiscard]] LUNORBIT_HD ThrustSwitch< T > thrust_switch(
    const AveragedState< T >& x, const Costates< T >& lambda, const AveragedModel& m,
    const At< T >& time = At< T >{ T{ 0.0 } } ) noexcept
{
    return thrust_switch( x, lambda, m, T{ m.fraction }, time );
}

// Spec 0028 (30): the switch's value at a score (an effectivity, or cos^2 of the argument of latitude).
template< math::Real T >
[[nodiscard]] LUNORBIT_HD T throttle( const T& score, const ThrustSwitch< T >& s ) noexcept
{
    return detail::averaged_impl::logistic( ( score - s.threshold ) / s.radius ).value;
}

// Spec 0028 (30) to (34), (37): the rates of the averaged state x under the law of `lambda` with the thrust on for the
// fraction (below one) of each revolution's time.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD AveragedState< T > switched_rates(
    const AveragedState< T >& x, const Costates< T >& lambda, const AveragedModel& m, const T& fraction,
    const At< T >& time = At< T >{ T{ 0.0 } } ) noexcept
{
    using detail::averaged_impl::point;
    const T& p = x[0];
    const T acceleration = m.thrust / x[5];
    AveragedState< T > rates;
    for ( int j = 0; j < 6; ++j )
    {
        rates[j] = T{ 0.0 };
    }
    // (34): the sums at the primal threshold with the logistic's first two derivatives, then the threshold's partials
    // by one expansion of (31) about it.
    const ThrustSwitch< T > sw = thrust_switch( x, lambda, m, fraction, time );
    T weights{ 0.0 };
    T g0{ 0.0 };
    T g1{ 0.0 };
    T g2{ 0.0 };
    T l0{ 0.0 }; // (75): the switch's sums in the light, for the mass, and (78) its threshold
    T l1{ 0.0 };
    T l2{ 0.0 };
    T lights{ 0.0 };
    AveragedState< T > r0 = rates;
    AveragedState< T > r1 = rates;
    AveragedState< T > r2 = rates;
    AveragedState< T > forced = rates; // (67): the perturbations' share, whatever the switch
    const bool perturbed = detail::averaged_impl::perturbed( m );
    const auto bodies = detail::averaged_impl::places( m, time.t );
    for ( int i = 0; i < m.samples; ++i )
    {
        const auto pt = point( x, m, i );
        if ( perturbed )
        {
            const Vec3< T > ap = detail::averaged_impl::perturbation( x, pt.longitude, m, bodies );
            for ( int j = 0; j < 5; ++j )
            {
                forced[j] = forced[j] + pt.weight * dot( pt.gauss.b[static_cast< std::size_t >( j )], ap );
            }
        }
        const Steering< T > law = steering( pt.gauss, lambda, p );
        const T score = detail::averaged_impl::score( x, pt.longitude, law.effectivity, m );
        const auto s = detail::averaged_impl::logistic( ( score - sw.threshold ) / sw.radius );
        weights = weights + pt.weight;
        g0 = g0 + pt.weight * s.value;
        g1 = g1 + pt.weight * s.first;
        g2 = g2 + pt.weight * s.second;
        T shine = pt.weight; // (75), (86): the point's weight in the time available
        if ( detail::averaged_impl::limited( m ) )
        {
            shine = shine * detail::averaged_impl::available( x, pt.longitude, law.direction, m, bodies.sun );
            lights = lights + shine;
            l0 = l0 + shine * s.value;
            l1 = l1 + shine * s.first;
            l2 = l2 + shine * s.second;
        }
        const Vec3< T > u = detail::averaged_impl::pointed( law.direction, m ); // (41)
        for ( int j = 0; j < 5; ++j )
        {
            const Vec3< T >& row = pt.gauss.b[static_cast< std::size_t >( j )];
            const T c = shine * acceleration * dot( row, u );
            r0[j] = r0[j] + c * s.value;
            r1[j] = r1[j] + c * s.first;
            r2[j] = r2[j] + c * s.second;
        }
    }
    // d/d eta of sigma( ( s - eta ) / epsilon ) is -sigma' / epsilon, the second sigma'' / epsilon^2. With eclipses
    // or the zone (78), (86) the share of the time available: the sums in it over its own.
    const T inverse = 1.0 / sw.radius;
    const bool limited = detail::averaged_impl::limited( m );
    const T& on = limited ? l0 : g0;
    const T& first_sum = limited ? l1 : g1;
    const T& second_sum = limited ? l2 : g2;
    const T& base = limited ? lights : weights;
    const T share = on / base - fraction;
    const T slope = -first_sum * inverse / base;
    const T curvature = second_sum * inverse * inverse / base;
    const T first = -share / slope;
    const T shift = first - curvature / ( 2.0 * slope ) * first * first;
    for ( int j = 0; j < 5; ++j )
    {
        rates[j] = r0[j] - r1[j] * inverse * shift + 0.5 * r2[j] * inverse * inverse * shift * shift;
        if ( perturbed )
        {
            rates[j] = rates[j] + forced[j];
        }
    }
    detail::averaged_impl::add_j2( x, m, rates );
    rates[5] = -fraction * m.thrust / m.exhaust;
    if ( limited )
    {
        // (75), (86): the share thrust in the time available, at the threshold's shift as the rates.
        const T lit = ( l0 - l1 * inverse * shift + 0.5 * l2 * inverse * inverse * shift * shift ) / weights;
        rates[5] = -lit * m.thrust / m.exhaust;
    }
    return rates;
}

// Spec 0028 (31) to (34), for spec 0029 (22): the switch's threshold and radius as values of the scalar type, the
// threshold's partials by the expansion (34) about its primal root (the sums of the logistic's first two derivatives,
// in the light with eclipses (78)), as the switched rates take them.
template< math::Real T >
struct SwitchValues
{
    T threshold;
    T radius;
};

template< math::Real T >
[[nodiscard]] LUNORBIT_HD SwitchValues< T > switch_values(
    const AveragedState< T >& x, const Costates< T >& lambda, const AveragedModel& m, const T& fraction,
    const At< T >& time = At< T >{ T{ 0.0 } } ) noexcept
{
    using detail::averaged_impl::point;
    const ThrustSwitch< T > sw = thrust_switch( x, lambda, m, fraction, time );
    T base{ 0.0 };
    T s0{ 0.0 };
    T s1{ 0.0 };
    T s2{ 0.0 };
    const auto bodies = detail::averaged_impl::places( m, time.t );
    for ( int i = 0; i < m.samples; ++i )
    {
        const auto pt = point( x, m, i );
        const Steering< T > law = steering( pt.gauss, lambda, x[0] );
        const T score = detail::averaged_impl::score( x, pt.longitude, law.effectivity, m );
        const auto s = detail::averaged_impl::logistic( ( score - sw.threshold ) / sw.radius );
        T shine = pt.weight;
        if ( detail::averaged_impl::limited( m ) )
        {
            shine = shine * detail::averaged_impl::available( x, pt.longitude, law.direction, m, bodies.sun );
        }
        base = base + shine;
        s0 = s0 + shine * s.value;
        s1 = s1 + shine * s.first;
        s2 = s2 + shine * s.second;
    }
    const T inverse = 1.0 / sw.radius;
    const T share = s0 / base - fraction;
    const T slope = -s1 * inverse / base;
    const T curvature = s2 * inverse * inverse / base;
    const T first = -share / slope;
    return SwitchValues< T >{ .threshold = sw.threshold + first - curvature / ( 2.0 * slope ) * first * first,
                              .radius = sw.radius };
}

// Spec 0028 (88), (89): the Sun's line as a path constraint, the smooth maximum over the N samples of a point's
// revolution of the thrust's alignment with the Sun's line, c_j = w_j ( u_j . s )^2 = w_j cos^2 theta_j: u_j the
// executed direction (41) turned out of the sample's RTN axes into the transfer's frame, s the Sun's direction at the
// time (70) from the bodies' epoch and frame (whether or not it pulls), w_j the thrust's weight at the sample, the
// switch (34) where `switched` (the model's fraction below one, or a free `fraction`) times the light (75) with
// eclipses, 1 on throughout. Kreisselmeier and Steinhauser's aggregate, summed as it goes from the largest term so far
// (no exponential overflows): never below the largest c_j, at most ( ln N ) / rho above it.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD T sun_alignment(
    const AveragedState< T >& x, const Costates< T >& lambda, const AveragedModel& m, const T& fraction, bool switched,
    const At< T >& time, double rho ) noexcept
{
    using detail::averaged_impl::point;
    const Vec3< T > sun = sun_place( m.bodies, time.t );
    const T distance = norm( sun );
    const Vec3< T > shat{ sun[0] / distance, sun[1] / distance, sun[2] / distance };
    SwitchValues< T > sw{ .threshold = T{ 0.0 }, .radius = T{ 1.0 } };
    if ( switched )
    {
        sw = switch_values( x, lambda, m, fraction, time );
    }
    const T& h = x[3];
    const T& k = x[4];
    const T s2 = 1.0 + h * h + k * k;
    const Vec3< T > nhat{ 2.0 * k / s2, -2.0 * h / s2, ( 1.0 - h * h - k * k ) / s2 };
    T largest{ 0.0 };
    T sum{ 0.0 };
    for ( int i = 0; i < m.samples; ++i )
    {
        const auto pt = point( x, m, i );
        const Steering< T > law = steering( pt.gauss, lambda, x[0] );
        const Vec3< T > u = detail::averaged_impl::pointed( law.direction, m ); // (41)
        const Vec3< T > rhat = detail::averaged_impl::radial( h, k, s2, cos( pt.longitude ), sin( pt.longitude ) );
        const Vec3< T > that = cross( nhat, rhat );
        T along{ 0.0 };
        for ( int n = 0; n < 3; ++n )
        {
            along = along + ( rhat[n] * u[0] + that[n] * u[1] + nhat[n] * u[2] ) * shat[n];
        }
        T c = along * along;
        if ( switched )
        {
            const T score = detail::averaged_impl::score( x, pt.longitude, law.effectivity, m );
            c = c * detail::averaged_impl::logistic( ( score - sw.threshold ) / sw.radius ).value;
        }
        if ( m.eclipses )
        {
            c = c * detail::averaged_impl::light( x, pt.longitude, m, sun );
        }
        if ( i == 0 )
        {
            largest = c;
            sum = T{ 1.0 };
        }
        else if ( math::primal( c ) > math::primal( largest ) )
        {
            sum = sum * exp( rho * ( largest - c ) ) + 1.0;
            largest = c;
        }
        else
        {
            sum = sum + exp( rho * ( c - largest ) );
        }
    }
    return largest + log( sum ) / rho;
}

// Spec 0028 (89): rho for N samples, the zone's half-angle alpha [rad] and its margin mu [rad]: ( ln N ) / delta, delta
// = cos^2 alpha - cos^2( alpha + mu ), so that the aggregate holds the line within mu of alpha at the samples.
[[nodiscard]] LUNORBIT_HD inline double sun_alignment_rho( int samples, double alpha, double mu ) noexcept
{
    const double a = cos( alpha );
    const double b = cos( alpha + mu );
    return log( static_cast< double >( samples ) ) / ( a * a - b * b );
}

// Spec 0028 (9), (10), (11), and with the model's fraction below one (30) to (34): the rates of the averaged state x
// under the law of `lambda`.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD AveragedState< T > averaged_rates(
    const AveragedState< T >& x, const Costates< T >& lambda, const AveragedModel& m, const At< T >& time ) noexcept
{
    using detail::averaged_impl::point;
    if ( m.fraction < 1.0 )
    {
        return switched_rates( x, lambda, m, T{ m.fraction }, time );
    }
    const T& p = x[0];
    const T acceleration = m.thrust / x[5];
    AveragedState< T > rates;
    for ( int j = 0; j < 6; ++j )
    {
        rates[j] = T{ 0.0 };
    }
    // The trapezoid rule over N points of the eccentric longitude F, each weighted by its share of the period; (67) the
    // perturbations' share at the same points.
    const bool perturbed = detail::averaged_impl::perturbed( m );
    const auto bodies = detail::averaged_impl::places( m, time.t );
    T lit{ 0.0 }; // (75): the share in the light
    for ( int i = 0; i < m.samples; ++i )
    {
        const auto pt = point( x, m, i );
        const Steering< T > law = steering( pt.gauss, lambda, p );
        const Vec3< T > u = detail::averaged_impl::pointed( law.direction, m ); // (41)
        T shine = pt.weight;
        if ( detail::averaged_impl::limited( m ) ) // (75), (86)
        {
            shine = shine * detail::averaged_impl::available( x, pt.longitude, law.direction, m, bodies.sun );
            lit = lit + shine;
        }
        for ( int j = 0; j < 5; ++j )
        {
            const Vec3< T >& row = pt.gauss.b[static_cast< std::size_t >( j )];
            rates[j] = rates[j] + shine * acceleration * dot( row, u );
        }
        if ( perturbed )
        {
            const Vec3< T > ap = detail::averaged_impl::perturbation( x, pt.longitude, m, bodies );
            for ( int j = 0; j < 5; ++j )
            {
                rates[j] = rates[j] + pt.weight * dot( pt.gauss.b[static_cast< std::size_t >( j )], ap );
            }
        }
    }
    detail::averaged_impl::add_j2( x, m, rates );
    rates[5] = detail::averaged_impl::limited( m ) ? -lit * m.thrust / m.exhaust : T{ -m.thrust / m.exhaust };
    return rates;
}

// The rates at the model's epoch (a model without bodies: at any time).
template< math::Real T >
[[nodiscard]] LUNORBIT_HD AveragedState< T > averaged_rates(
    const AveragedState< T >& x, const Costates< T >& lambda, const AveragedModel& m ) noexcept
{
    return averaged_rates( x, lambda, m, At< T >{ T{ 0.0 } } );
}

// Spec 0028 (37): the rates under a fraction of each revolution (below one) given as a value of the scalar type, so
// that its partials come with the others; at the time `time` (72).
template< math::Real T >
[[nodiscard]] LUNORBIT_HD AveragedState< T > averaged_rates(
    const AveragedState< T >& x, const Costates< T >& lambda, const AveragedModel& m, const T& fraction,
    const At< T >& time = At< T >{ T{ 0.0 } } ) noexcept
{
    return switched_rates( x, lambda, m, fraction, time );
}

// Spec 0028 (8): the law's direction and effectivity at the true longitude L of the averaged state x's orbit (the
// profile of a revolution).
template< math::Real T >
[[nodiscard]] LUNORBIT_HD Steering< T > steering_at(
    const AveragedState< T >& x, const Costates< T >& lambda, const T& longitude, const AveragedModel& m ) noexcept
{
    const Equinoctial< T > el{ .p = x[0], .f = x[1], .g = x[2], .h = x[3], .k = x[4], .L = longitude };
    return steering( gauss_equations( el, m.mu ), lambda, x[0] );
}

// Spec 0028 (74): the light at the true longitude L of the averaged state x's orbit at the rates' time t (1 where the
// model has no eclipses).
template< math::Real T >
[[nodiscard]] LUNORBIT_HD T light_at(
    const AveragedState< T >& x, const T& L, const AveragedModel& m,
    const At< T >& time = At< T >{ T{ 0.0 } } ) noexcept
{
    if ( !m.eclipses )
    {
        return T{ 1.0 };
    }
    return detail::averaged_impl::light( x, L, m, detail::averaged_impl::places( m, time.t ).sun );
}

// Spec 0028 (74): the light's logistic's argument there (light_at = logistic of it; a model with eclipses), for spec
// 0029 (20).
template< math::Real T >
[[nodiscard]] LUNORBIT_HD T shadow_argument_at(
    const AveragedState< T >& x, const T& L, const AveragedModel& m,
    const At< T >& time = At< T >{ T{ 0.0 } } ) noexcept
{
    return detail::averaged_impl::shadow_argument( x, L, m, detail::averaged_impl::places( m, time.t ).sun );
}

// Spec 0028 (85): the zone's argument at the true longitude L of the averaged state x's orbit under lambda, at the
// rates' time (a model with the zone), for spec 0029's pointing.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD T exclusion_argument_at(
    const AveragedState< T >& x, const Costates< T >& lambda, const T& L, const AveragedModel& m,
    const At< T >& time = At< T >{ T{ 0.0 } } ) noexcept
{
    return detail::averaged_impl::exclusion_argument(
        x, L, steering_at( x, lambda, L, m ).direction, m, detail::averaged_impl::places( m, time.t ).sun );
}

// Spec 0028 (85): the zone's factor there (1 where the model has none).
template< math::Real T >
[[nodiscard]] LUNORBIT_HD T exclusion_at(
    const AveragedState< T >& x, const Costates< T >& lambda, const T& L, const AveragedModel& m,
    const At< T >& time = At< T >{ T{ 0.0 } } ) noexcept
{
    if ( !detail::averaged_impl::excluding( m ) )
    {
        return T{ 1.0 };
    }
    return detail::averaged_impl::logistic( exclusion_argument_at( x, lambda, L, m, time ) ).value;
}

// Spec 0028 (30), (35): the switch's score at the true longitude L of the averaged state x's orbit under lambda.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD T switch_score(
    const AveragedState< T >& x, const Costates< T >& lambda, const T& longitude, const AveragedModel& m ) noexcept
{
    return detail::averaged_impl::score( x, longitude, steering_at( x, lambda, longitude, m ).effectivity, m );
}

// Spec 0028 (16): the law flown, its direction in the frame of the state x ( r, v ): (8)'s direction from the
// osculating elements (5), turned out of the state's RTN axes.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD Vec3< T > steered_direction(
    const Vec6< T >& x, const Costates< T >& lambda, double mu, const AveragedModel* pointing = nullptr ) noexcept
{
    const Equinoctial< T > el = equinoctial( x, mu );
    const Steering< T > law = steering( gauss_equations( el, mu ), lambda, el.p );
    const RtnAxes< T > rtn = rtn_axes( Vec3< T >{ x[0], x[1], x[2] }, Vec3< T >{ x[3], x[4], x[5] } );
    // Spec 0028 revision 20: the executed direction turned by the model's pointing error in RTN (41), as the averaged
    // rates turn it (zero: the law's direction, the same bits).
    const Vec3< T > d =
        pointing == nullptr ? law.direction : detail::averaged_impl::pointed( law.direction, *pointing );
    Vec3< T > out;
    for ( int k = 0; k < 3; ++k )
    {
        out[k] = rtn.axes[0][k] * d[0] + rtn.axes[1][k] * d[1] + rtn.axes[2][k] * d[2];
    }
    return out;
}

} // namespace lunorbit::dynamics
