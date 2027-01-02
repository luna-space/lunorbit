// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Laser ranges (spec 0043, "Laser ranges"): the air of light and the station's solid tide.
#include "lunorbit/estimation/host/laser.hpp"

#include <cmath>

namespace lunorbit::estimation
{

namespace
{

// The water vapour's pressure [hPa]: over water by Magnus' formula, in moist air (WMO-No. 8, annex 4.B).
[[nodiscard]] double vapour_pressure( const LaserLight& light ) noexcept
{
    const double t = light.temperature - 273.15;
    const double p = light.pressure;
    return 1e-2 * light.humidity * ( 1.0016 + 3.15e-6 * p - 0.074 / p ) * 6.112 *
           std::exp( 17.62 * t / ( 243.12 + t ) );
}

} // namespace

bool on_the_ground( const LaserLight& light ) noexcept
{
    const auto within = []( double x, double low, double high ) { return x >= low && x <= high; };
    return within( light.pressure, 300.0, 1100.0 ) && within( light.temperature, 180.0, 340.0 ) &&
           within( light.humidity, 0.0, 105.0 );
}

OpticalAir optical_air( const LaserLight& light, double latitude, double height ) noexcept
{
    // The refractivity's dispersion, of the dry air (Ciddor 1996, for 375 ppm of carbon dioxide) and of the vapour.
    const double s2 = 1.0 / ( light.wavelength * light.wavelength ); // um^-2
    const auto over_square = []( double a, double b ) { return a / ( b * b ); };
    const double dry = 1e-2 * 0.99995995 *
                       ( 19990.975 * over_square( 238.0185 + s2, 238.0185 - s2 ) +
                         579.55174 * over_square( 57.362 + s2, 57.362 - s2 ) );
    const double moist =
        0.003101 * ( 295.235 + s2 * ( 3.0 * 2.6422 + s2 * ( -5.0 * 0.032380 + s2 * 7.0 * 0.004028 ) ) );
    const double metres = 1e3 * height;
    const double site = 1.0 - 0.00266 * std::cos( 2.0 * latitude ) - 0.00000028 * metres;
    const double hydrostatic = 0.002416579 * dry / site * light.pressure;                        // m
    const double wet = 1e-4 * ( 5.316 * moist - 3.759 * dry ) / site * vapour_pressure( light ); // m
    const double t = light.temperature - 273.15;
    const double c = std::cos( latitude );
    return { .zenith = 1e-3 * ( hydrostatic + wet ),
             .mapping = { .a = 12100.8e-7 + 1729.5e-9 * t + 319.1e-7 * c - 1847.8e-11 * metres,
                          .b = 30496.5e-7 + 234.4e-8 * t - 103.5e-6 * c - 185.6e-10 * metres,
                          .c = 6877.7e-5 + 197.2e-7 * t - 345.8e-5 * c + 106.0e-9 * metres } };
}

Vec3d solid_tide_displacement( const Vec3d& station, const TideRaiser& body ) noexcept
{
    constexpr double radius = 6378.1366; // km, the Conventions' equatorial radius
    const Vec3d up = station.normalized();
    const double distance = body.position.norm();
    const Vec3d towards = body.position / distance;
    const double c = towards.dot( up );
    const Vec3d across = towards - c * up;
    const double p2 = 1.5 * up[2] * up[2] - 0.5; // of the latitude, which the numbers of degree 2 follow a little
    const double h2 = 0.6078 - 0.0006 * p2;
    const double l2 = 0.0847 + 0.0002 * p2;
    constexpr double h3 = 0.292;
    constexpr double l3 = 0.015;
    const double nearer = radius / distance;
    const double second = body.mass_ratio * radius * nearer * nearer * nearer;
    const Vec3d degree2 = second * ( h2 * ( 1.5 * c * c - 0.5 ) * up + 3.0 * l2 * c * across );
    const Vec3d degree3 =
        second * nearer * ( h3 * c * ( 2.5 * c * c - 1.5 ) * up + l3 * ( 7.5 * c * c - 1.5 ) * across );
    return degree2 + degree3;
}

} // namespace lunorbit::estimation
