// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Spec 0028 (70): the geocentric places of the Sun and the Moon by the low-precision analytical series (Montenbruck and
// Gill, Satellite Orbits, 2000, section 3.3.2: the Sun's mean anomaly and ecliptic longitude; the Moon's five
// fundamental arguments and the largest terms of its longitude, latitude and distance), referred to the ecliptic and
// equinox of J2000 and turned by the obliquity into EME2000. Tier K, generic over the scalar (the time's partials come
// with a dual time), smooth to every order. The averaged dynamics' bodies; the flights keep the ephemerides'.
#include "lunorbit/config.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/real.hpp"

namespace lunorbit::dynamics
{

namespace detail::bodies_impl
{

constexpr double pi = 3.141592653589793; // NOLINT(modernize-use-std-numbers): <numbers> is not tier K
constexpr double degree = pi / 180.0;
constexpr double arcsecond = degree / 3600.0;
// The obliquity of the ecliptic at J2000.
constexpr double obliquity = 23.43929111 * degree;

// The ecliptic of J2000 to EME2000: a turn by -epsilon about x.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD Vec3< T > equatorial( const T& x, const T& y, const T& z ) noexcept
{
    const double c = 0.9174820620768958; // cos( obliquity )
    const double s = 0.3977771559141214; // sin( obliquity )
    return Vec3< T >{ x, c * y - s * z, s * y + c * z };
}

} // namespace detail::bodies_impl

// The Sun's geocentric position in EME2000 [km] at `centuries` (Julian centuries of TT from J2000.0).
template< math::Real T >
[[nodiscard]] LUNORBIT_HD Vec3< T > low_precision_sun( const T& centuries ) noexcept
{
    using namespace detail::bodies_impl;
    // Local copies: device code may read a namespace's constexpr values but not bind references to them (a dual's
    // operators take their constants by reference).
    constexpr double deg = degree;
    constexpr double arcsec = arcsecond;
    const T m = ( 357.5256 + 35999.049 * centuries ) * deg; // the mean anomaly
    // The perihelion's longitude advances 0.3226 deg a century against the fixed equinox of J2000 (the book's short
    // form leaves it out: 0.087 deg by 2027, measured against DE432s in spec 0028 test 55).
    const T perihelion = ( 282.9400 + 0.3226 * centuries ) * deg;
    const T longitude = perihelion + m + ( 6892.0 * sin( m ) + 72.0 * sin( 2.0 * m ) ) * arcsec;
    const T r = ( 149.619 - 2.499 * cos( m ) - 0.021 * cos( 2.0 * m ) ) * 1.0e6;
    return equatorial( r * cos( longitude ), r * sin( longitude ), T{ 0.0 } );
}

// The Moon's geocentric position in EME2000 [km] at `centuries` (Julian centuries of TT from J2000.0).
template< math::Real T >
[[nodiscard]] LUNORBIT_HD Vec3< T > low_precision_moon( const T& centuries ) noexcept
{
    using namespace detail::bodies_impl;
    // Local copies: device code may read a namespace's constexpr values but not bind references to them (a dual's
    // operators take their constants by reference).
    constexpr double deg = degree;
    constexpr double arcsec = arcsecond;
    const T& c = centuries;
    // The mean longitude (referred to the equinox of J2000), the Moon's and the Sun's mean anomalies, the mean argument
    // of latitude and the mean elongation.
    const T l0 = ( 218.31617 + 481267.88088 * c - 1.3972 * c ) * deg;
    const T l = ( 134.96292 + 477198.86753 * c ) * deg;
    const T ls = ( 357.52543 + 35999.04944 * c ) * deg;
    const T f = ( 93.27283 + 483202.01873 * c ) * deg;
    const T d = ( 297.85027 + 445267.11135 * c ) * deg;
    const T longitude =
        l0 + ( 22640.0 * sin( l ) + 769.0 * sin( 2.0 * l ) - 4586.0 * sin( l - 2.0 * d ) + 2370.0 * sin( 2.0 * d ) -
               668.0 * sin( ls ) - 412.0 * sin( 2.0 * f ) - 212.0 * sin( 2.0 * l - 2.0 * d ) -
               206.0 * sin( l + ls - 2.0 * d ) + 192.0 * sin( l + 2.0 * d ) - 165.0 * sin( ls - 2.0 * d ) +
               148.0 * sin( l - ls ) - 125.0 * sin( d ) - 110.0 * sin( l + ls ) - 55.0 * sin( 2.0 * f - 2.0 * d ) ) *
                 arcsec;
    const T latitude = ( 18520.0 * sin( f + longitude - l0 + ( 412.0 * sin( 2.0 * f ) + 541.0 * sin( ls ) ) * arcsec ) -
                         526.0 * sin( f - 2.0 * d ) + 44.0 * sin( l + f - 2.0 * d ) - 31.0 * sin( -l + f - 2.0 * d ) -
                         25.0 * sin( -2.0 * l + f ) - 23.0 * sin( ls + f - 2.0 * d ) + 21.0 * sin( -l + f ) +
                         11.0 * sin( -ls + f - 2.0 * d ) ) *
                       arcsec;
    const T r = 385000.0 - 20905.0 * cos( l ) - 3699.0 * cos( 2.0 * d - l ) - 2956.0 * cos( 2.0 * d ) -
                570.0 * cos( 2.0 * l ) + 246.0 * cos( 2.0 * l - 2.0 * d ) - 205.0 * cos( ls - 2.0 * d ) -
                171.0 * cos( l + 2.0 * d ) - 152.0 * cos( l + ls - 2.0 * d );
    const T cb = cos( latitude );
    return equatorial( r * cos( longitude ) * cb, r * sin( longitude ) * cb, r * sin( latitude ) );
}

} // namespace lunorbit::dynamics
