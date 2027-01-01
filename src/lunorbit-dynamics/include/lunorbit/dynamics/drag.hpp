// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Atmospheric drag (spec 0014, increment 1), tier K: the geodetic height above an ellipsoid, the exponential
// density and the cannonball drag of an atmosphere that co-rotates with the body's axes. Generic over the scalar
// type and branch-free (ADR-0005); dual numbers run through, without a derivative boundary. NRLMSISE-00's density
// at a body-fixed position (spec 0016 (11)); its derivative boundary is the model's (model.hpp).
#include <cstdint>

#include "lunorbit/config.hpp"
#include "lunorbit/dynamics/nrlmsise00.hpp"
#include "lunorbit/dynamics/space_weather.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/real.hpp"
#include "lunorbit/math/vector_ops.hpp"
#include "lunorbit/time_frames/axes.hpp"

namespace lunorbit::dynamics
{

// A body's shape: an oblate spheroid about the z-axis of its axes (spec 0014, "Body shape").
struct Ellipsoid
{
    double equatorial_radius{ 0.0 }; // a_e [km]
    double flattening{ 0.0 };        // f
};

// Spec 0014 eq. (4): rho = rho0 exp( -( h - h0 ) / H ), in km and kg/km^3.
struct ExponentialDensity
{
    double reference_height{ 0.0 };  // h0 [km]
    double reference_density{ 0.0 }; // rho0 [kg/km^3]
    double scale_height{ 0.0 };      // H [km]
};

// The density model of a drag term.
enum class AtmosphereKind : std::uint8_t
{
    Exponential, // spec 0014 (4), DragData::density
    Nrlmsise00,  // spec 0016, the model's coefficients and space weather (ModelView)
};

// The data of a drag term (spec 0014 eqs. (2)-(6)).
struct DragData
{
    double ballistic{ 0.0 }; // c_D A / m [km^2/kg]
    ExponentialDensity density{};
    Ellipsoid shape{};
    AtmosphereKind atmosphere{ AtmosphereKind::Exponential };
    bool daily_ap{ false }; // NRLMSISE-00 with the daily Ap in place of the Ap array (spec 0016 revision 4)
};

namespace detail::drag_impl
{

// y = m x, each element summed from index 0 upwards (as time_frames' product, for a double matrix and a T vector).
template< math::Real T >
[[nodiscard]] LUNORBIT_HD Vec3< T > rotated( const Mat3d& m, const Vec3< T >& x ) noexcept
{
    Vec3< T > y;
    for ( int i = 0; i < 3; ++i )
    {
        y[i] = m( i, 0 ) * x[0] + m( i, 1 ) * x[1] + m( i, 2 ) * x[2];
    }
    return y;
}

// y = m^T x, summed in the same order.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD Vec3< T > rotated_back( const Mat3d& m, const Vec3< T >& x ) noexcept
{
    Vec3< T > y;
    for ( int i = 0; i < 3; ++i )
    {
        y[i] = m( 0, i ) * x[0] + m( 1, i ) * x[1] + m( 2, i ) * x[2];
    }
    return y;
}

// ( c, s ) / sqrt( c^2 + s^2 ).
template< math::Real T >
LUNORBIT_HD void normalise( T& c, T& s ) noexcept
{
    const T k = 1.0 / sqrt( square( c ) + square( s ) );
    c = c * k;
    s = s * k;
}

} // namespace detail::drag_impl

// Bowring iterations of the geodetic height (spec 0014 (3)): two give round-off accuracy from the surface to GEO.
inline constexpr int geodetic_iterations = 2;

// The geodetic height and the sine and cosine of the geodetic latitude.
template< math::Real T >
struct GeodeticPoint
{
    T height;
    T sin_latitude;
    T cos_latitude;
};

// Spec 0014 (3): the geodetic height of r_b (in the body's axes) above the ellipsoid, by Bowring's method with a
// fixed number of iterations, square roots only, and the geodetic latitude's sine and cosine. Not defined on the
// z-axis itself (p = 0 has no derivative).
template< math::Real T >
[[nodiscard]] LUNORBIT_HD GeodeticPoint< T > geodetic_point( const Vec3< T >& r_b, const Ellipsoid& e ) noexcept
{
    using detail::drag_impl::normalise;
    const double a = e.equatorial_radius;
    const double f = e.flattening;
    const double e2 = f * ( 2.0 - f );
    const double b = a * ( 1.0 - f );
    const double ep2 = e2 / ( 1.0 - e2 );
    const T p = sqrt( square( r_b[0] ) + square( r_b[1] ) );
    const T& z = r_b[2];
    T cb = ( 1.0 - f ) * p; // parametric latitude beta
    T sb = z;
    normalise( cb, sb );
    T cp = cb; // geodetic latitude phi
    T sp = sb;
    for ( int k = 0; k < geodetic_iterations; ++k )
    {
        cp = p - ( e2 * a ) * cube( cb );
        sp = z + ( ep2 * b ) * cube( sb );
        normalise( cp, sp );
        cb = cp;
        sb = ( 1.0 - f ) * sp;
        normalise( cb, sb );
    }
    return { .height = p * cp + z * sp - a * sqrt( 1.0 - e2 * square( sp ) ), .sin_latitude = sp, .cos_latitude = cp };
}

// Spec 0014 (3).
template< math::Real T >
[[nodiscard]] LUNORBIT_HD T geodetic_height( const Vec3< T >& r_b, const Ellipsoid& e ) noexcept
{
    return geodetic_point( r_b, e ).height;
}

// Spec 0014 (4).
template< math::Real T >
[[nodiscard]] LUNORBIT_HD T exponential_density( const T& h, const ExponentialDensity& d ) noexcept
{
    return d.reference_density * exp( -( h - d.reference_height ) / d.scale_height );
}

// Spec 0016 (11): NRLMSISE-00's effective mass density for drag [kg/km^3] at r_b (body-fixed, ITRF) on the
// ellipsoid e, `seconds` UT1 seconds into the day of the epoch inputs w (the seconds a T for their time derivative).
template< math::Real T >
[[nodiscard]] LUNORBIT_HD T nrlmsise00_density(
    const nrlmsise00::Coefficients& c, const SpaceWeatherInputs& w, const Vec3< T >& r_b, const T& seconds,
    const Ellipsoid& e, bool daily_ap = false ) noexcept
{
    constexpr double degrees = 180.0 / time_frames::pi; // a local copy: device code cannot bind the namespace's
    const GeodeticPoint< T > g = geodetic_point( r_b, e );
    const T longitude = degrees * atan2( r_b[1], r_b[0] );
    const nrlmsise00::Input< T > in{ .day = w.day_of_year,
                                     .sec = seconds,
                                     .alt = g.height,
                                     .glat = degrees * atan2( g.sin_latitude, g.cos_latitude ),
                                     .glong = longitude,
                                     .stl = seconds / 3600.0 + longitude / 15.0,
                                     .f107a = w.f107_mean,
                                     .f107 = w.f107,
                                     .ap = w.ap,
                                     .daily_ap = daily_ap };
    constexpr double kg_per_km3 = 1e9; // from kg/m^3
    return kg_per_km3 * nrlmsise00::density( c, in );
}

// Spec 0014 (2), (5), (6): the drag acceleration in ICRF at ( r, v ) for the density rho, with w = R_dot R^T the
// body's angular velocity as a skew matrix at the evaluation epoch.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD Vec3< T > drag_with_density(
    const T& rho, const Vec3< T >& r, const Vec3< T >& v, const Mat3d& w, const DragData& d ) noexcept
{
    const Vec3< T > v_r = v - detail::drag_impl::rotated( w, r );
    const T k = ( -0.5 * d.ballistic ) * rho * norm( v_r );
    return k * v_r;
}

// Spec 0014 (2)-(6) with the exponential density: the drag acceleration in ICRF at ( r, v ), with rot the body's
// axes -> ICRF rotation and w = R_dot R^T (both at the evaluation epoch).
template< math::Real T >
[[nodiscard]] LUNORBIT_HD Vec3< T > drag_acceleration(
    const Vec3< T >& r, const Vec3< T >& v, const Mat3d& rot, const Mat3d& w, const DragData& d ) noexcept
{
    const Vec3< T > r_b = detail::drag_impl::rotated_back( rot, r );
    const T rho = exponential_density( geodetic_height( r_b, d.shape ), d.density );
    return drag_with_density( rho, r, v, w, d );
}

} // namespace lunorbit::dynamics
