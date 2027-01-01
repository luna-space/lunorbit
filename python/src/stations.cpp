// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Python bindings of the ground station geometry (spec 0022, increment 1): the station's position from geodetic
// coordinates, its east, north and up axes, a satellite's look angles, the Doppler shift and the elevation mask.
// Units as in C++: km, km/s, radians, Hz.
#include <algorithm>
#include <cstddef>
#include <format>
#include <string>
#include <utility>
#include <vector>

#include <nanobind/eigen/dense.h>
#include <nanobind/nanobind.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/station.hpp"

#include "common.hpp"

namespace lunorbit_python
{
// The file's own names in a namespace of their own: in a unity build (LUNORBIT_UNITY_BUILD) lunorbit_unity_id is a name
// of this file's, so that the bindings' helpers do not meet; the module's entry points forward to them below.
namespace lunorbit_unity_id
{
namespace
{

namespace
{

namespace tf = lunorbit::time_frames;
using namespace nb::literals;

[[noreturn]] void fail( std::string message )
{
    raise( lunorbit::Error{ .component = "time_frames.python", .message = std::move( message ) } );
}

tf::StationEllipsoid ellipsoid( double equatorial_radius, double flattening )
{
    // Written so that NaN is refused too.
    const bool valid = equatorial_radius > 0.0 && flattening >= 0.0 && flattening < 1.0;
    if ( !valid )
    {
        fail( std::format( "ellipsoid: equatorial_radius {} km, flattening {}", equatorial_radius, flattening ) );
    }
    return tf::StationEllipsoid{ .equatorial_radius = equatorial_radius, .flattening = flattening };
}

} // namespace

void bind_stations( nb::module_& m )
{
    m.attr( "speed_of_light" ) = tf::speed_of_light;
    m.attr( "wgs84_equatorial_radius" ) = tf::wgs84.equatorial_radius;
    m.attr( "wgs84_flattening" ) = tf::wgs84.flattening;

    nb::class_< tf::LookAngles< double > >( m, "LookAngles", "What a station sees of a satellite (spec 0022 (4))." )
        .def_ro( "azimuth", &tf::LookAngles< double >::azimuth, "From north towards east, in [0, 2 pi) [rad]." )
        .def_ro( "elevation", &tf::LookAngles< double >::elevation, "Above the horizontal plane [rad]." )
        .def_ro( "range", &tf::LookAngles< double >::range, "[km]" )
        .def_ro( "range_rate", &tf::LookAngles< double >::range_rate, "[km/s], positive while the satellite recedes." )
        .def(
            "__repr__",
            []( const tf::LookAngles< double >& a )
            {
                return std::format(
                    "LookAngles(azimuth={}, elevation={}, range={}, range_rate={})", a.azimuth, a.elevation, a.range,
                    a.range_rate );
            } );

    m.def(
        "station_position",
        []( double latitude, double longitude, double height, double equatorial_radius, double flattening )
        {
            const tf::Geodetic< double > g{ .latitude = latitude, .longitude = longitude, .height = height };
            return tf::station_position( g, ellipsoid( equatorial_radius, flattening ) );
        },
        "latitude"_a, "longitude"_a, "height"_a, nb::kw_only(), "equatorial_radius"_a = tf::wgs84.equatorial_radius,
        "flattening"_a = tf::wgs84.flattening,
        "The station's position in ITRF [km] from its geodetic latitude, longitude [rad] and height [km] on the "
        "ellipsoid (default WGS84; spec 0022 (1))." );
    m.def(
        "topocentric_axes",
        []( double latitude, double longitude )
        {
            const tf::Topocentric< double > a =
                tf::topocentric_axes( tf::Geodetic< double >{ .latitude = latitude, .longitude = longitude } );
            lunorbit::Mat3d rows;
            rows.row( 0 ) = a.east.transpose();
            rows.row( 1 ) = a.north.transpose();
            rows.row( 2 ) = a.up.transpose();
            return rows;
        },
        "latitude"_a, "longitude"_a,
        "The station's east, north and up unit vectors in ITRF components, as the rows of a matrix: it takes an ITRF "
        "vector to east, north, up (spec 0022 (3))." );
    m.def(
        "look_angles",
        []( const lunorbit::Vec3d& r, const lunorbit::Vec3d& v, double latitude, double longitude, double height,
            double equatorial_radius, double flattening )
        {
            const tf::Geodetic< double > g{ .latitude = latitude, .longitude = longitude, .height = height };
            return tf::look_angles(
                r, v, tf::station_position( g, ellipsoid( equatorial_radius, flattening ) ),
                tf::topocentric_axes( g ) );
        },
        "r"_a, "v"_a, "latitude"_a, "longitude"_a, "height"_a, nb::kw_only(),
        "equatorial_radius"_a = tf::wgs84.equatorial_radius, "flattening"_a = tf::wgs84.flattening,
        "The satellite at r [km] with velocity v [km/s] (ITRF, v in the rotating axes) seen from the station: "
        "azimuth, elevation, range and range rate (spec 0022 (2), (4)). Geometric and instantaneous: no light time, "
        "no refraction." );
    m.def(
        "doppler_shift", &tf::doppler_shift< double >, "range_rate"_a, "frequency"_a,
        "The one-way Doppler shift [Hz] of a downlink at `frequency` [Hz] for a range rate [km/s], to first order "
        "in v / c (spec 0022 (5))." );
    m.def(
        "mask_elevation",
        []( double azimuth, double constant, std::vector< std::pair< double, double > > horizon )
        {
            std::ranges::sort( horizon );
            for ( std::size_t k = 1; k < horizon.size(); ++k )
            {
                if ( horizon[k].first == horizon[k - 1].first )
                {
                    fail( std::format( "horizon: the azimuth {} twice", horizon[k].first ) );
                }
            }
            if ( !horizon.empty() && ( horizon.front().first < 0.0 || horizon.back().first >= 2.0 * tf::pi ) )
            {
                fail( "horizon: azimuths in [0, 2 pi)" );
            }
            std::vector< tf::HorizonPoint > points;
            points.reserve( horizon.size() );
            for ( const auto& [az, el] : horizon )
            {
                points.push_back( tf::HorizonPoint{ .azimuth = az, .elevation = el } );
            }
            return tf::mask_elevation( azimuth, constant, points );
        },
        "azimuth"_a, "constant"_a = 0.0, "horizon"_a = std::vector< std::pair< double, double > >{},
        "The station's mask at `azimuth` [rad, in [0, 2 pi)]: `constant` without a horizon, else straight lines "
        "between the horizon's (azimuth, elevation) points [rad], round through north (spec 0022 (6))." );
}

} // namespace
} // namespace lunorbit_unity_id

void bind_stations( nb::module_& m )
{
    lunorbit_unity_id::bind_stations( m );
}

} // namespace lunorbit_python
