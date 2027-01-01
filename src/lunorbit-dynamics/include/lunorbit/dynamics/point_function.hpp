// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The point functions (spec 0032 sections 7.4, 9.2, 9.3, 10.2 and 11.4; section 10.5, increment 6.10), tier K: the
// catalogue's functions and their values at a state about the function's body in ICRF, its mass and its epoch, generic
// over the scalar. The problem's rows evaluate them at a trajectory's points and the arcs' events (section 10.6) on the
// flight; their traits, names and line are `host/point_function.hpp`'s. Spec 0037 adds the shadow's.
#include <cstdint>
#include <limits>
#include <span>

#include "lunorbit/config.hpp"
#include "lunorbit/dynamics/conics.hpp"
#include "lunorbit/dynamics/drag.hpp"
#include "lunorbit/dynamics/elements.hpp"
#include "lunorbit/dynamics/srp.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/real.hpp"
#include "lunorbit/time_frames/station.hpp"

namespace lunorbit::dynamics
{

// The point functions (section 7.4): a state's osculating elements about a body (or their mean, increment 4.4), its
// radius and speed, the mass and the epoch; the place over a body (section 9.2); a station's look (section 9.3); the
// components and the radial velocity (section 10.2); the Jacobi constant (section 11.4); the hyperbola's and Δv (spec
// 0036); the shadow's (spec 0037 section 2).
enum class PointFunction : std::uint8_t
{
    SemiMajorAxis,
    Eccentricity,
    PerigeeRadius,
    ApogeeRadius,
    Inclination,
    Node,
    ArgumentOfPerigee,
    ArgumentOfLatitude,
    TrueAnomaly,
    Radius,
    Speed,
    X,
    Y,
    Z,
    Vx,
    Vy,
    Vz,
    RadialVelocity,
    Mass,
    Epoch,
    Longitude,
    Latitude,
    Height,
    Elevation,
    Azimuth,
    Range,
    RangeRate,
    AboveMask,
    Clearance,
    Jacobi,
    C3,
    VInfinity,
    BDotR,
    BDotT,
    IncomingRightAscension,
    IncomingDeclination,
    OutgoingRightAscension,
    OutgoingDeclination,
    FlightPathAngle,
    DeltaV,
    Light,
    Penumbra,
    Umbra,
    Beta,
    RightAscension,
    Declination,
};

// Section 10.2: a component's index, x 0, y 1, z 2.
[[nodiscard]] LUNORBIT_HD constexpr int component_of( PointFunction f ) noexcept
{
    switch ( f )
    {
    case PointFunction::Y:
    case PointFunction::Vy:
        return 1;
    case PointFunction::Z:
    case PointFunction::Vz:
        return 2;
    default:
        return 0;
    }
}

// Section 10.2: the functions that read the axes' rate, a velocity relative to turning axes (the Jacobi constant's
// too, section 11.4).
[[nodiscard]] LUNORBIT_HD constexpr bool relative_rate( PointFunction f ) noexcept
{
    return f == PointFunction::Vx || f == PointFunction::Vy || f == PointFunction::Vz || f == PointFunction::Jacobi ||
           f == PointFunction::FlightPathAngle;
}

// Spec 0037 section 2: the shadow's functions, which read the Sun's and the occulter's radii.
[[nodiscard]] LUNORBIT_HD constexpr bool casts_shadow( PointFunction f ) noexcept
{
    return f == PointFunction::Light || f == PointFunction::Penumbra || f == PointFunction::Umbra;
}

// Spec 0037 sections 2 and 4: the functions that read the Sun's state about their body, the shadow's (the body the
// occulter) and the beta angle.
[[nodiscard]] LUNORBIT_HD constexpr bool needs_sun( PointFunction f ) noexcept
{
    return casts_shadow( f ) || f == PointFunction::Beta;
}

// Section 10.4: the functions of a body's osculating elements, which need its gm (the others take it where the body
// has one, for the revolutions of section 7.6).
[[nodiscard]] LUNORBIT_HD constexpr bool needs_gm( PointFunction f ) noexcept
{
    switch ( f )
    {
    case PointFunction::SemiMajorAxis:
    case PointFunction::Eccentricity:
    case PointFunction::PerigeeRadius:
    case PointFunction::ApogeeRadius:
    case PointFunction::Inclination:
    case PointFunction::Node:
    case PointFunction::ArgumentOfPerigee:
    case PointFunction::ArgumentOfLatitude:
    case PointFunction::TrueAnomaly:
    case PointFunction::C3:
    case PointFunction::VInfinity:
    case PointFunction::BDotR:
    case PointFunction::BDotT:
    case PointFunction::IncomingRightAscension:
    case PointFunction::IncomingDeclination:
    case PointFunction::OutgoingRightAscension:
    case PointFunction::OutgoingDeclination:
        return true;
    default:
        return false;
    }
}

// Spec 0036 section 3: the functions of a hyperbola's asymptotes, not defined where the orbit is bound (C3 <= 0;
// `point_value` gives a value that is not finite there, the rows an error).
[[nodiscard]] LUNORBIT_HD constexpr bool needs_hyperbola( PointFunction f ) noexcept
{
    switch ( f )
    {
    case PointFunction::VInfinity:
    case PointFunction::BDotR:
    case PointFunction::BDotT:
    case PointFunction::IncomingRightAscension:
    case PointFunction::IncomingDeclination:
    case PointFunction::OutgoingRightAscension:
    case PointFunction::OutgoingDeclination:
        return true;
    default:
        return false;
    }
}

// A function's data: the function, the body's gm (the Jacobi constant's: its axes' first body's, and the second's,
// section 11.4), for the place (section 9.2) the body's ellipsoid, for a station's look (section 9.3) the station's
// place in its body's body-fixed axes, its horizontal axes and its mask (a view of its horizon's points), and whether
// it reads a body beside the point (spec 0037 (8), (9): its look at the body's centre in place of the point, or the
// body its line to the point clears); for the shadow's (spec 0037) the Sun's and the occulter's radii, the occulter's
// the cleared body's too.
struct PointData
{
    PointFunction function{ PointFunction::Mass };
    double gm{ 0.0 };
    double mu_secondary{ 0.0 };
    Ellipsoid ellipsoid{};
    Vec3d site{ Vec3d::Zero() };
    time_frames::Topocentric< double > horizontal{};
    double mask{ 0.0 };
    std::span< const time_frames::HorizonPoint > horizon;
    double sun_radius{ 0.0 };
    double occulter_radius{ 0.0 };
    bool of_body{ false };
};

// Spec 0032 section 9.3: a station's look at the point, spec 0022 (2) to (4) on r and v in the station's body-fixed
// axes (v relative to the turning body), geometric; `above_mask` the elevation less the mask at the azimuth, the mask's
// slope carrying the azimuth's derivatives.
template< class T >
[[nodiscard]] LUNORBIT_HD T station_value( const PointData& s, const Vec3< T >& r, const Vec3< T >& v ) noexcept
{
    Vec3< T > rho;
    for ( int k = 0; k < 3; ++k )
    {
        rho[k] = r[k] - s.site[k];
    }
    const T range = sqrt( rho[0] * rho[0] + rho[1] * rho[1] + rho[2] * rho[2] );
    const auto along = [&]( const Vec3d& u ) { return rho[0] * u[0] + rho[1] * u[1] + rho[2] * u[2]; };
    switch ( s.function )
    {
    case PointFunction::Range:
        return range;
    case PointFunction::RangeRate:
        return ( rho[0] * v[0] + rho[1] * v[1] + rho[2] * v[2] ) / range;
    case PointFunction::Azimuth:
        return atan2( along( s.horizontal.east ), along( s.horizontal.north ) );
    default:
        break;
    }
    const T elevation = asin( along( s.horizontal.up ) / range );
    if ( s.function == PointFunction::Elevation )
    {
        return elevation;
    }
    const T azimuth = atan2( along( s.horizontal.east ), along( s.horizontal.north ) );
    constexpr double pi = 3.141592653589793; // NOLINT(modernize-use-std-numbers): <numbers> is not tier K
    double at = math::primal( azimuth );
    at = at < 0.0 ? at + 2.0 * pi : at;
    const time_frames::MaskValue m = time_frames::mask_at( at, s.mask, s.horizon );
    return elevation - ( m.elevation + m.slope * ( azimuth - math::primal( azimuth ) ) );
}

// Spec 0037 (9): how far the straight line from the station to the point passes outside a body [km], r and b the point
// and the body's centre in the station's body-fixed axes: the line's least distance from the centre less the body's
// radius, negative where the body hides the point (or either end lies inside it). The nearest place is clamped to the
// line's ends, where the distance's derivative by the place vanishes or the end itself moves: C1 throughout.
template< class T >
[[nodiscard]] LUNORBIT_HD T station_clearance( const PointData& s, const Vec3< T >& r, const Vec3< T >& b ) noexcept
{
    Vec3< T > u;
    Vec3< T > w;
    for ( int k = 0; k < 3; ++k )
    {
        u[k] = r[k] - s.site[k];
        w[k] = b[k] - s.site[k];
    }
    T at = ( w[0] * u[0] + w[1] * u[1] + w[2] * u[2] ) / ( u[0] * u[0] + u[1] * u[1] + u[2] * u[2] );
    const double place = math::primal( at );
    if ( !( place > 0.0 ) )
    {
        at = T{ 0.0 };
    }
    else if ( place > 1.0 )
    {
        at = T{ 1.0 };
    }
    for ( int k = 0; k < 3; ++k )
    {
        w[k] = w[k] - at * u[k];
    }
    return sqrt( w[0] * w[0] + w[1] * w[1] + w[2] * w[2] ) - s.occulter_radius;
}

// Spec 0032 sections 7.4, 9.2, 9.3, 10.2 and 11.4: the function at a state x in ICRF about the body [km, km/s] (the
// Jacobi constant's: about its axes' first body), its mass [kg] and its epoch's seconds from 2000-01-01T00:00:00 TDB;
// `rows` the axes' rows in ICRF, where the function has axes, and `rate` their rate (a station's look, a velocity's
// components and the Jacobi constant read it); `pair` the axes' second body about the first, for the Jacobi constant,
// the Sun about the function's body, for the shadow's and the beta angle, and the body a station looks at, or past,
// about the station's body (spec 0037).
// The place is geodetic on the data's ellipsoid, spec 0014 (3)'s Bowring height and latitude.
template< class T >
[[nodiscard]] LUNORBIT_HD T point_value(
    const PointData& s, const Vec6< T >& x, const T& mass, const T& seconds, const Mat3< T >& rows,
    const Mat3< T >& rate, const Vec6< T >& pair ) noexcept
{
    const PointFunction f = s.function;
    const double mu = s.gm;
    switch ( f )
    {
    case PointFunction::Mass:
        return mass;
    case PointFunction::DeltaV:
        // Spec 0036 section 4: an impulse's, of its two states; the rows take it there, never from one state.
        return T{ std::numeric_limits< double >::quiet_NaN() };
    case PointFunction::Epoch:
        return seconds;
    case PointFunction::Light:
    case PointFunction::Penumbra:
    case PointFunction::Umbra:
    {
        // Spec 0037 (1) to (4): the Sun and the occulter (the function's body) seen from the point, spec 0014 (8) to
        // (11): the light the body leaves, or its outer or inner contact.
        Vec3< T > u;
        Vec3< T > w;
        for ( int i = 0; i < 3; ++i )
        {
            u[i] = pair[i] - x[i];
            w[i] = -x[i];
        }
        if ( f == PointFunction::Light )
        {
            return shadow_factor( u, w, s.sun_radius, s.occulter_radius );
        }
        const Contacts< T > k = contacts( u, w, s.sun_radius, s.occulter_radius );
        return f == PointFunction::Penumbra ? k.outer : k.inner;
    }
    case PointFunction::Beta:
    {
        // Spec 0037 (6): the Sun's elevation above the orbit's plane, asin( h . s / ( |h| |s| ) ), h = r x v.
        const T h0 = x[1] * x[5] - x[2] * x[4];
        const T h1 = x[2] * x[3] - x[0] * x[5];
        const T h2 = x[0] * x[4] - x[1] * x[3];
        const T hs = h0 * pair[0] + h1 * pair[1] + h2 * pair[2];
        return asin(
            hs / ( sqrt( h0 * h0 + h1 * h1 + h2 * h2 ) *
                   sqrt( pair[0] * pair[0] + pair[1] * pair[1] + pair[2] * pair[2] ) ) );
    }
    case PointFunction::RightAscension:
    case PointFunction::Declination:
    {
        // Spec 0037 (7): the point's direction about the body in the axes.
        const Vec3< T > r = rows * Vec3< T >{ x.template head< 3 >() };
        if ( f == PointFunction::RightAscension )
        {
            return atan2( r[1], r[0] );
        }
        return asin( r[2] / sqrt( r[0] * r[0] + r[1] * r[1] + r[2] * r[2] ) );
    }
    case PointFunction::Radius:
        return sqrt( x[0] * x[0] + x[1] * x[1] + x[2] * x[2] );
    case PointFunction::Speed:
        return sqrt( x[3] * x[3] + x[4] * x[4] + x[5] * x[5] );
    case PointFunction::X:
    case PointFunction::Y:
    case PointFunction::Z:
    {
        const Vec3< T > r = rows * Vec3< T >{ x.template head< 3 >() };
        return r[component_of( f )];
    }
    case PointFunction::Vx:
    case PointFunction::Vy:
    case PointFunction::Vz:
    {
        // Section 10.2: (1)'s inverse, v_A = Q v + Q̇ r.
        const Vec3< T > r0{ x.template head< 3 >() };
        const Vec3< T > v = rows * Vec3< T >{ x.template tail< 3 >() } + rate * r0;
        return v[component_of( f )];
    }
    case PointFunction::RadialVelocity:
        // Section 10.2: r . v / |r|, the same in any axes (Qᵀ Q̇ is skew).
        return ( x[0] * x[3] + x[1] * x[4] + x[2] * x[5] ) / sqrt( x[0] * x[0] + x[1] * x[1] + x[2] * x[2] );
    case PointFunction::Longitude:
    case PointFunction::Latitude:
    case PointFunction::Height:
    {
        const Vec3< T > r = rows * Vec3< T >{ x.template head< 3 >() };
        if ( f == PointFunction::Longitude )
        {
            return atan2( r[1], r[0] );
        }
        const GeodeticPoint< T > g = geodetic_point( r, s.ellipsoid );
        return f == PointFunction::Height ? g.height : atan2( g.sin_latitude, g.cos_latitude );
    }
    case PointFunction::Elevation:
    case PointFunction::Azimuth:
    case PointFunction::Range:
    case PointFunction::RangeRate:
    case PointFunction::AboveMask:
    {
        // Spec 0037 (8): a station's look at a body's centre, `pair`, in place of the point.
        const Vec6< T >& y = s.of_body ? pair : x;
        const Vec3< T > r0{ y.template head< 3 >() };
        const Vec3< T > r = rows * r0;
        const Vec3< T > v = rows * Vec3< T >{ y.template tail< 3 >() } + rate * r0;
        return station_value( s, r, v );
    }
    case PointFunction::Clearance:
        return station_clearance< T >(
            s, rows * Vec3< T >{ x.template head< 3 >() }, rows * Vec3< T >{ pair.template head< 3 >() } );
    case PointFunction::Jacobi:
    {
        // Section 11.4 (5): the state about the two bodies' barycentre (by their gm) in the axes, the velocity
        // relative to them, its distances from the two, over ( ω d )², ω the axes' turn about their z (the rate's
        // first row on the rows' second, Q̇ Qᵀ's ( 0, 1 )) and d the bodies' distance.
        const double k = s.mu_secondary / ( mu + s.mu_secondary );
        Vec3< T > r_b;
        Vec3< T > v_b;
        Vec3< T > from_second;
        for ( int i = 0; i < 3; ++i )
        {
            r_b[i] = x[i] - k * pair[i];
            v_b[i] = x[i + 3] - k * pair[i + 3];
            from_second[i] = x[i] - pair[i];
        }
        const Vec3< T > r = rows * r_b;
        const Vec3< T > v = rows * v_b + rate * r_b;
        const T omega = rate( 0, 0 ) * rows( 1, 0 ) + rate( 0, 1 ) * rows( 1, 1 ) + rate( 0, 2 ) * rows( 1, 2 );
        const T w2 = omega * omega;
        const T d2 = pair[0] * pair[0] + pair[1] * pair[1] + pair[2] * pair[2];
        const T r1 = sqrt( x[0] * x[0] + x[1] * x[1] + x[2] * x[2] );
        const T r2 =
            sqrt( from_second[0] * from_second[0] + from_second[1] * from_second[1] + from_second[2] * from_second[2] );
        return ( w2 * ( r[0] * r[0] + r[1] * r[1] ) + 2.0 * ( mu / r1 + s.mu_secondary / r2 ) -
                 ( v[0] * v[0] + v[1] * v[1] + v[2] * v[2] ) ) /
               ( w2 * d2 );
    }
    case PointFunction::FlightPathAngle:
    {
        // Spec 0036 section 3: the angle of the velocity relative to the axes (as the components', section 10.2)
        // above the local horizontal, asin( r . v / ( |r| |v| ) ).
        const Vec3< T > r0{ x.template head< 3 >() };
        const Vec3< T > r = rows * r0;
        const Vec3< T > v = rows * Vec3< T >{ x.template tail< 3 >() } + rate * r0;
        const T rv = r[0] * v[0] + r[1] * v[1] + r[2] * v[2];
        return asin(
            rv /
            ( sqrt( r[0] * r[0] + r[1] * r[1] + r[2] * r[2] ) * sqrt( v[0] * v[0] + v[1] * v[1] + v[2] * v[2] ) ) );
    }
    case PointFunction::C3:
    case PointFunction::VInfinity:
    {
        // Spec 0036 section 3: v^2 - 2 mu / r, the same in any axes; v_infinity its root (NaN where bound).
        const T c3 =
            x[3] * x[3] + x[4] * x[4] + x[5] * x[5] - 2.0 * mu / sqrt( x[0] * x[0] + x[1] * x[1] + x[2] * x[2] );
        return f == PointFunction::C3 ? c3 : sqrt( c3 );
    }
    case PointFunction::BDotR:
    case PointFunction::BDotT:
    case PointFunction::IncomingRightAscension:
    case PointFunction::IncomingDeclination:
    case PointFunction::OutgoingRightAscension:
    case PointFunction::OutgoingDeclination:
    {
        // Spec 0036 section 3: the hyperbola's asymptotes in the axes (their z the B-plane's pole), the velocity
        // inertial as the elements' is.
        const Asymptotes< T > a = asymptotes(
            Vec3< T >{ rows * Vec3< T >{ x.template head< 3 >() } },
            Vec3< T >{ rows * Vec3< T >{ x.template tail< 3 >() } }, mu );
        switch ( f )
        {
        case PointFunction::BDotR:
            return a.b_dot_r;
        case PointFunction::BDotT:
            return a.b_dot_t;
        case PointFunction::IncomingRightAscension:
            return atan2( a.incoming[1], a.incoming[0] );
        case PointFunction::IncomingDeclination:
            return asin( a.incoming[2] );
        case PointFunction::OutgoingRightAscension:
            return atan2( a.outgoing[1], a.outgoing[0] );
        default:
            return asin( a.outgoing[2] );
        }
    }
    default:
        break;
    }
    Vec6< T > local;
    local.template head< 3 >() = rows * Vec3< T >{ x.template head< 3 >() };
    local.template tail< 3 >() = rows * Vec3< T >{ x.template tail< 3 >() };
    const Elements< T > el = elements( local, mu );
    const T e = sqrt( el.ex * el.ex + el.ey * el.ey );
    switch ( f )
    {
    case PointFunction::SemiMajorAxis:
        return el.a;
    case PointFunction::Eccentricity:
        return e;
    case PointFunction::PerigeeRadius:
    {
        // Spec 0036 section 3: p / ( 1 + e ), p = |h|^2 / mu, smooth across e = 1 (a ( 1 - e ) is not at the parabola).
        const Vec3< T > r{ local.template head< 3 >() };
        const Vec3< T > v{ local.template tail< 3 >() };
        const T h0 = r[1] * v[2] - r[2] * v[1];
        const T h1 = r[2] * v[0] - r[0] * v[2];
        const T h2 = r[0] * v[1] - r[1] * v[0];
        return ( h0 * h0 + h1 * h1 + h2 * h2 ) / mu / ( 1.0 + e );
    }
    case PointFunction::ApogeeRadius:
        return el.a * ( 1.0 + e );
    case PointFunction::Inclination:
        return el.i;
    case PointFunction::Node:
        return el.raan;
    case PointFunction::ArgumentOfPerigee:
        return atan2( el.ey, el.ex );
    case PointFunction::ArgumentOfLatitude:
        return el.u;
    case PointFunction::TrueAnomaly:
        return el.u - atan2( el.ey, el.ex );
    default:
        return el.a; // the others above
    }
}

} // namespace lunorbit::dynamics
