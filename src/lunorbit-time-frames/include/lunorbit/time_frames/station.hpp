// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Ground stations (spec 0022, increment 1), tier K: a station's position from its geodetic coordinates on an
// ellipsoid, eq. (1); its topocentric east, north and up axes, eq. (3); a satellite's azimuth, elevation, range
// and range rate seen from it, eqs. (2), (4); the one-way Doppler of a downlink, eq. (5); an elevation mask by
// azimuth, eq. (6). Vectors in ITRF components, lengths in km, angles in radians. Generic over the scalar type, so
// that duals give the partials, and branch-free on data values (ADR-0005), except the mask's choice of segment.
#include <cstddef>
#include <span>

#include "lunorbit/config.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/real.hpp"
#include "lunorbit/math/vector_ops.hpp"
#include "lunorbit/time_frames/axes.hpp"

namespace lunorbit::time_frames
{

// The reference ellipsoid of a station's geodetic coordinates.
struct StationEllipsoid
{
    double equatorial_radius{ 0.0 }; // km
    double flattening{ 0.0 };
};

// WGS84 (NIMA TR8350.2): the ellipsoid of GNSS-surveyed station coordinates.
inline constexpr StationEllipsoid wgs84{ .equatorial_radius = 6378.137, .flattening = 1.0 / 298.257223563 };

// The speed of light [km/s] (IAU 2012, defining).
inline constexpr double speed_of_light = 299792.458;

// Geodetic coordinates: latitude and longitude [rad], height above the ellipsoid [km].
template< math::Real T >
struct Geodetic
{
    T latitude{};
    T longitude{};
    T height{};
};

// The unit vectors of a station's horizon system in ITRF components.
template< math::Real T >
struct Topocentric
{
    Vec3< T > east;
    Vec3< T > north;
    Vec3< T > up;
};

// What a station sees of a satellite, eq. (4).
template< math::Real T >
struct LookAngles
{
    T azimuth{};    // from north towards east, in [0, 2 pi)
    T elevation{};  // above the horizontal plane
    T range{};      // km
    T range_rate{}; // km/s, positive while the satellite recedes
};

// Spec 0022 (1): the station's position in ITRF [km].
template< math::Real T >
[[nodiscard]] LUNORBIT_HD Vec3< T > station_position(
    const Geodetic< T >& g, const StationEllipsoid& e = wgs84 ) noexcept
{
    const double e2 = e.flattening * ( 2.0 - e.flattening );
    const T sp = sin( g.latitude );
    const T cp = cos( g.latitude );
    const T n = e.equatorial_radius / sqrt( 1.0 - e2 * sp * sp );
    return Vec3< T >{ ( n + g.height ) * cp * cos( g.longitude ), ( n + g.height ) * cp * sin( g.longitude ),
                      ( n * ( 1.0 - e2 ) + g.height ) * sp };
}

// Spec 0022 (3): east, north and up at the station; up is the ellipsoid's normal.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD Topocentric< T > topocentric_axes( const Geodetic< T >& g ) noexcept
{
    const T sp = sin( g.latitude );
    const T cp = cos( g.latitude );
    const T sl = sin( g.longitude );
    const T cl = cos( g.longitude );
    return Topocentric< T >{ .east = Vec3< T >{ -sl, cl, T{ 0.0 } },
                             .north = Vec3< T >{ -sp * cl, -sp * sl, cp },
                             .up = Vec3< T >{ cp * cl, cp * sl, sp } };
}

// Spec 0022 (2), (4): the satellite at r with velocity v (ITRF, v in the rotating axes) seen from the station at s
// with horizon axes `axes`.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD LookAngles< T > look_angles(
    const Vec3< T >& r, const Vec3< T >& v, const Vec3< T >& s, const Topocentric< T >& axes ) noexcept
{
    Vec3< T > rho;
    for ( int k = 0; k < 3; ++k )
    {
        rho[k] = r[k] - s[k];
    }
    const T range = norm( rho );
    const T azimuth = atan2( dot( rho, axes.east ), dot( rho, axes.north ) );
    constexpr double turn = 2.0 * pi; // a local copy: dual operators take references, which device code cannot bind
    return LookAngles< T >{ .azimuth = select( azimuth < 0.0, azimuth + turn, azimuth ),
                            .elevation = asin( dot( rho, axes.up ) / range ),
                            .range = range,
                            .range_rate = dot( rho, v ) / range };
}

// Spec 0022 (5): the one-way Doppler shift [Hz] of a downlink at `frequency` [Hz], to first order in v / c.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD T doppler_shift( const T& range_rate, double frequency ) noexcept
{
    return -frequency * range_rate / speed_of_light;
}

// A point of a station's horizon: the lowest elevation it tracks at towards one azimuth [rad].
struct HorizonPoint
{
    double azimuth{ 0.0 };
    double elevation{ 0.0 };
};

// The mask at an azimuth and its derivative by the azimuth (spec 0032 section 9.3's `above_mask`).
struct MaskValue
{
    double elevation{ 0.0 };
    double slope{ 0.0 };
};

// Spec 0022 (6): the mask at azimuth `azimuth` [rad, in [0, 2 pi)]: `constant` without a horizon, else the
// straight line between the two neighbouring points of the horizon (sorted by azimuth), round through north; with the
// line's slope (0 for a constant mask).
[[nodiscard]] LUNORBIT_HD inline MaskValue mask_at(
    double azimuth, double constant, std::span< const HorizonPoint > horizon ) noexcept
{
    const std::size_t count = horizon.size();
    if ( count == 0 )
    {
        return { .elevation = constant };
    }
    if ( count == 1 )
    {
        return { .elevation = horizon[0].elevation };
    }
    constexpr double turn = 2.0 * pi;
    // The segment that holds the azimuth: from the last point below it, or round from the last point of all.
    std::size_t next = 0;
    while ( next < count && horizon[next].azimuth <= azimuth )
    {
        ++next;
    }
    const HorizonPoint& b = next < count ? horizon[next] : horizon[0];
    const HorizonPoint& a = next > 0 ? horizon[next - 1] : horizon[count - 1];
    const double from = a.azimuth;
    double to = b.azimuth;
    double at = azimuth;
    if ( to <= from )
    {
        to += turn; // the segment round through north
        if ( at < from )
        {
            at += turn;
        }
    }
    const double share = ( at - from ) / ( to - from );
    return { .elevation = a.elevation + share * ( b.elevation - a.elevation ),
             .slope = ( b.elevation - a.elevation ) / ( to - from ) };
}

// Spec 0022 (6): the mask at azimuth `azimuth` [rad, in [0, 2 pi)] (mask_at's elevation).
[[nodiscard]] LUNORBIT_HD inline double mask_elevation(
    double azimuth, double constant, std::span< const HorizonPoint > horizon ) noexcept
{
    return mask_at( azimuth, constant, horizon ).elevation;
}

} // namespace lunorbit::time_frames
