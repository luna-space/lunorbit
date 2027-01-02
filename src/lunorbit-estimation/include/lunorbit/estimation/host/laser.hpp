// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// What a laser range needs beside a radio one (spec 0043, "Laser ranges"): the air of light, by the weather at the
// station (Mendes and Pavlis 2004, Mendes et al. 2002; IERS Conventions 2010, 9.1); and what a centimetre asks of any
// range: the light's delay by the Earth's field (11.2) and the station's solid tide (7.1.1).
//
//   const auto air = optical_air( { .wavelength = 0.532, .pressure = 798.4, .temperature = 300.15, .humidity = 40 },
//                                 place.latitude, place.height );
//   const double d = path_delay( air, std::sin( elevation ) );            // km
#pragma once

#include <cmath>

#include "lunorbit/estimation/host/troposphere.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/real.hpp"
#include "lunorbit/time_frames/station.hpp"

namespace lunorbit::estimation
{

// A laser's light and the air it goes into, as the station measures it.
struct LaserLight
{
    double wavelength{ 0.0 };  // um
    double pressure{ 0.0 };    // hPa
    double temperature{ 0.0 }; // K
    double humidity{ 0.0 };    // relative, %
};

// Whether the weather is one on the ground; false for a NaN.
[[nodiscard]] bool on_the_ground( const LaserLight& light ) noexcept;

// The air above a station for light: the zenith's delay, hydrostatic and not [km], and one mapping of both.
struct OpticalAir
{
    double zenith{ 0.0 };
    Mapping mapping;
};

// (18), (19) at a geodetic latitude [rad] and a height [km].
[[nodiscard]] OpticalAir optical_air( const LaserLight& light, double latitude, double height ) noexcept;

// A way's delay [km] at the sine of its elevation, the geometric direction's.
template< math::Real T >
[[nodiscard]] T path_delay( const OpticalAir& air, const T& sine )
{
    const double lowest = std::sin( lowest_mapped_elevation );
    return air.zenith * air.mapping( sine < lowest ? T{ lowest } : sine );
}

// (20): how much longer [km] light takes between two places at the distances r1 and r2 from a body of the gravitational
// parameter gm [km^3/s^2], d apart [km], by the body's field.
template< math::Real T >
[[nodiscard]] T field_delay( double gm, const T& r1, const T& r2, const T& d )
{
    constexpr double c2 = time_frames::speed_of_light * time_frames::speed_of_light;
    return 2.0 * gm / c2 * math::log( ( r1 + r2 + d ) / ( r1 + r2 - d ) );
}

// A body that raises the Earth's tide: its place from the Earth's centre in ITRF [km], its mass over the Earth's.
struct TideRaiser
{
    Vec3d position{ Vec3d::Zero() };
    double mass_ratio{ 0.0 };
};

// (21): a station's displacement [km] in ITRF by the solid tide of degree 2, and of degree 3 where the body is near
// enough for it, in phase with the body, with the Love and Shida numbers of the Conventions (the permanent part in it,
// as the coordinates of a tide-free frame want).
[[nodiscard]] Vec3d solid_tide_displacement( const Vec3d& station, const TideRaiser& body ) noexcept;

} // namespace lunorbit::estimation
