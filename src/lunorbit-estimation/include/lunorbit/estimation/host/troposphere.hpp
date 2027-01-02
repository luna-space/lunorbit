// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// The neutral atmosphere on a radio signal's way between a station and a spacecraft (spec 0043, "The troposphere"),
// from the climate of the station's latitude, height and day of the year alone: the delay, by the zenith's hydrostatic
// and wet delays (Collins 1999) and Niell's mapping functions (1996); the bending of the way.
//
//   const auto air = climate( place.latitude, place.height, 60.0 );
//   const double d = path_delay( air, std::sin( elevation ) );            // km
//   const double seen = elevation + refraction( air, elevation );         // rad
#pragma once

#include <cmath>
#include <numbers>

#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/real.hpp"

namespace lunorbit::estimation
{

// Below this elevation [rad] the delay and the refraction are those at it: the mapping functions are good above 3 deg.
inline constexpr double lowest_mapped_elevation = 2.0 * std::numbers::pi / 180.0;

// (9): the elevation's mapping, one at the zenith, in the sine of the elevation.
struct Mapping
{
    double a{ 0.0 };
    double b{ 0.0 };
    double c{ 0.0 };

    template< math::Real T >
    [[nodiscard]] T operator()( const T& sine ) const
    {
        return ( 1.0 + a / ( 1.0 + b / ( 1.0 + c ) ) ) / ( sine + a / ( sine + b / ( sine + c ) ) );
    }
};

// The air above a station: what its signals' delay and bending follow from.
struct Air
{
    double hydrostatic{ 0.0 }; // the zenith delays [km]
    double wet{ 0.0 };
    Mapping hydrostatic_mapping;
    Mapping wet_mapping;
    double height{ 0.0 };       // the station's [km], of the hydrostatic mapping's correction (10)
    double refractivity{ 0.0 }; // n - 1 at the station
};

// The climate's air at a geodetic latitude [rad] and a height [km] on a day of the year (1: 1 January, its fraction
// counted).
[[nodiscard]] Air climate( double latitude, double height, double day ) noexcept;

// (10): what the height adds to the hydrostatic mapping, a kilometre.
inline constexpr Mapping height_correction{ .a = 2.53e-5, .b = 5.49e-3, .c = 1.14e-3 };

// (8): a way's delay [km] at the sine of its elevation, the geometric direction's.
template< math::Real T >
[[nodiscard]] T path_delay( const Air& air, const T& sine )
{
    const double lowest = std::sin( lowest_mapped_elevation );
    const T s = sine < lowest ? T{ lowest } : sine;
    return air.hydrostatic * ( air.hydrostatic_mapping( s ) + ( 1.0 / s - height_correction( s ) ) * air.height ) +
           air.wet * air.wet_mapping( s );
}

// (11): how much higher than its geometric direction a spacecraft far above the air is seen [rad]: ( n - 1 ) cot E,
// lowered near the horizon, where the air is a shell and no plane. The two numbers [deg] fit the way traced through the
// reference atmosphere of ITU-R P.453 (a scale height of 7.35 km), to 2 % of the bending from 3 deg up.
template< math::Real T >
[[nodiscard]] T refraction( const Air& air, const T& elevation )
{
    constexpr double degree = std::numbers::pi / 180.0;
    const T e = elevation < lowest_mapped_elevation ? T{ lowest_mapped_elevation } : elevation;
    return air.refractivity / math::tan( e + 4.78 * degree * degree / ( e + 1.82 * degree ) );
}

} // namespace lunorbit::estimation
