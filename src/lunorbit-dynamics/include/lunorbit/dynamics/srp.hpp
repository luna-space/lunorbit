// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Solar radiation pressure (spec 0014, increment 2), tier K: a cannonball in the Sun's inverse-square flux with a
// conical shadow (spherical occulters, flat apparent discs, a Sun of uniform brightness). Generic over the scalar
// type and branch-free (ADR-0005); the overlap area of the discs has a derivative boundary (spec 0014 (11)).
#include <array>
#include <concepts>
#include <cstddef>
#include <cstdint>

#include "lunorbit/config.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/real.hpp"
#include "lunorbit/math/vector_ops.hpp"

namespace lunorbit::dynamics
{

// An occulter of a SRP term: the point pair of its position relative to the centre (-1: the centre itself) and its
// radius (the equatorial radius of its shape).
struct Occulter
{
    std::int32_t pair{ -1 };
    double radius{ 0.0 }; // km
};

// Largest number of occulters of one SRP term.
inline constexpr std::size_t max_occulters = 4;

// The data of a SRP term (spec 0014 (7)-(10)).
struct SrpData
{
    double ballistic{ 0.0 };     // c_R A / m [km^2/kg]
    double source_radius{ 0.0 }; // the Sun's radius [km]
    std::int32_t source{ -1 };   // the point pair of the Sun relative to the centre; -1: the Sun is the centre
    std::int32_t occulter_count{ 0 };
    std::array< Occulter, max_occulters > occulters{};
};

// Spec 0014 (10)-(11): the area of the overlap of two discs of radii a and b at centre distance c, and its partial
// derivatives. c is clamped to [ |a - b|, a + b ] (the partial case), so that the result is finite for any input.
struct LensArea
{
    double area{ 0.0 };
    double d_a{ 0.0 }; // dA/da = 2 a theta_sun
    double d_b{ 0.0 }; // dA/db = 2 b theta_o
    double d_c{ 0.0 }; // dA/dc = -2 y
};

[[nodiscard]] LUNORBIT_HD inline LensArea lens_area( double a, double b, double c ) noexcept
{
    constexpr double tiny = 1e-300;
    const double lo = abs( a - b );
    const double hi = a + b;
    double cc = select( c > lo, c, lo );
    cc = select( cc < hi, cc, hi );
    cc = select( cc > tiny, cc, tiny );
    const double x = ( ( cc - b ) * ( cc + b ) + a * a ) / ( 2.0 * cc );
    const double y2 = ( a - x ) * ( a + x );
    const double y = sqrt( select( y2 > 0.0, y2, 0.0 ) );
    const double t_sun = atan2( y, x );
    const double t_o = atan2( y, cc - x );
    return LensArea{
        .area = a * a * t_sun + b * b * t_o - cc * y, .d_a = 2.0 * a * t_sun, .d_b = 2.0 * b * t_o, .d_c = -2.0 * y
    };
}

// Spec 0014 (8): the apparent radii of the Sun (a) and the occulter (b) and their separation (c), with u the
// direction from the spacecraft to the Sun and w the direction from the spacecraft to the occulter (both
// unnormalised), r_sun and r_o the radii. Inside the occulter b is clamped to pi / 2.
template< math::Real T >
struct ApparentDiscs
{
    T a;
    T b;
    T c;
};

template< math::Real T >
[[nodiscard]] LUNORBIT_HD ApparentDiscs< T > apparent_discs(
    const Vec3< T >& u, const Vec3< T >& w, double r_sun, double r_o ) noexcept
{
    const T q = r_o / norm( w );
    return ApparentDiscs< T >{ .a = asin( r_sun / norm( u ) ),
                               .b = asin( select( q < 1.0, q, T{ 1.0 } ) ),
                               .c = atan2( norm( cross( u, w ) ), dot( u, w ) ) };
}

// The contacts of one occulter (spec 0014, "Contacts"): outer = c - ( a + b ), zero where the occulter's disc
// touches the Sun's from outside (positive in sunlight); inner = c - |b - a|, zero where one disc touches the other
// from inside (negative in the umbra or the annular phase). nu has a kink at each; the integrators end steps there.
template< math::Real T >
struct Contacts
{
    T outer;
    T inner;
};

template< math::Real T >
[[nodiscard]] LUNORBIT_HD Contacts< T > contacts(
    const Vec3< T >& u, const Vec3< T >& w, double r_sun, double r_o ) noexcept
{
    const ApparentDiscs< T > d = apparent_discs( u, w, r_sun, r_o );
    return Contacts< T >{ .outer = d.c - ( d.a + d.b ), .inner = d.c - abs( d.b - d.a ) };
}

// Spec 0014 (9)-(11): the fraction of the Sun's disc that one occulter leaves visible (arguments as for
// apparent_discs).
template< math::Real T >
[[nodiscard]] LUNORBIT_HD T shadow_factor( const Vec3< T >& u, const Vec3< T >& w, double r_sun, double r_o ) noexcept
{
    constexpr double pi = 3.141592653589793; // NOLINT(modernize-use-std-numbers): <numbers> is not tier K
    const auto [a, b, c] = apparent_discs( u, w, r_sun, r_o );
    const LensArea lens = lens_area( primal( a ), primal( b ), primal( c ) );
    T area;
    if constexpr ( std::same_as< T, double > )
    {
        area = lens.area;
    }
    else
    {
        // The derivative boundary of spec 0014 (11): the value in double, the dual parts from the partials.
        area = T{ lens.area } + lens.d_a * ( a - T{ primal( a ) } ) + lens.d_b * ( b - T{ primal( b ) } ) +
               lens.d_c * ( c - T{ primal( c ) } );
    }
    const T a2 = square( a );
    const T partial = 1.0 - area / ( pi * a2 );
    const T annular = 1.0 - square( b ) / a2;
    T nu = select( c <= a - b, annular, partial );
    nu = select( c <= b - a, T{ 0.0 }, nu );
    return select( c >= a + b, T{ 1.0 }, nu );
}

// Spec 0014 (7): the SRP acceleration at r with the Sun at s_sun (both relative to the centre) and the shadow
// factor nu.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD Vec3< T > srp_acceleration(
    const Vec3< T >& r, const Vec3< T >& s_sun, const T& nu, const SrpData& d ) noexcept
{
    constexpr double pressure = 4.56e-3; // P_sun at 1 AU [kg / (km s^2)]: 4.56e-6 N/m^2
    constexpr double au = 149597870.7;   // km
    constexpr double flux = pressure * au * au;
    const Vec3< T > x = r - s_sun;
    const T x2 = squared_norm( x );
    const T k = ( d.ballistic * flux ) * nu / ( x2 * sqrt( x2 ) );
    return k * x;
}

} // namespace lunorbit::dynamics
