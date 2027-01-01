// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Ground stations (spec 0022, increment 1): the station's position against PyERFA's gd2gc, the look angles against
// an independent formulation (rotation matrices in NumPy), the range rate against central differences of the range,
// the Doppler's sign, the horizon mask across north, and the partials of the dual evaluation.
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <map>
#include <numbers>
#include <sstream>
#include <string>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/station.hpp"

namespace lunorbit_unity_id
{

using lunorbit::Vec3d;
namespace tf = lunorbit::time_frames;

namespace
{

constexpr double degree = std::numbers::pi / 180.0;

// The angle between two azimuths, through north where shorter.
double azimuth_difference( double a, double b )
{
    const double d = std::fabs( a - b );
    return std::fmin( d, 2.0 * std::numbers::pi - d );
}

struct Reference
{
    std::map< std::string, tf::Geodetic< double > > stations;
    std::map< std::string, Vec3d > positions;
    struct Look
    {
        std::string station;
        Vec3d r;
        Vec3d v;
        tf::LookAngles< double > expected;
    };
    std::vector< Look > looks;
};

Reference read_reference()
{
    Reference out;
    std::ifstream in{ LUNORBIT_STATION_REFERENCE_PATH };
    REQUIRE( in );
    std::string line;
    while ( std::getline( in, line ) )
    {
        if ( line.starts_with( '#' ) )
        {
            continue;
        }
        std::istringstream s{ line };
        std::string kind;
        std::string name;
        s >> kind >> name;
        if ( kind == "station" )
        {
            tf::Geodetic< double > g;
            Vec3d p;
            s >> g.latitude >> g.longitude >> g.height >> p[0] >> p[1] >> p[2];
            REQUIRE( s );
            out.stations[name] = g;
            out.positions[name] = p;
        }
        else
        {
            REQUIRE( kind == "look" );
            Reference::Look look{ .station = name, .r = {}, .v = {}, .expected = {} };
            s >> look.r[0] >> look.r[1] >> look.r[2] >> look.v[0] >> look.v[1] >> look.v[2];
            s >> look.expected.azimuth >> look.expected.elevation >> look.expected.range >> look.expected.range_rate;
            REQUIRE( s );
            out.looks.push_back( look );
        }
    }
    return out;
}

} // namespace

TEST_CASE( "Stations: the position against ERFA's gd2gc (spec 0022 test 1)", "[station]" )
{
    const Reference reference = read_reference();
    REQUIRE( reference.stations.size() == 6 );
    for ( const auto& [name, g] : reference.stations )
    {
        const Vec3d s = tf::station_position( g );
        INFO( name );
        CHECK( ( s - reference.positions.at( name ) ).cwiseAbs().maxCoeff() < 1e-9 );
    }
}

TEST_CASE( "Stations: look angles against an independent computation (spec 0022 test 2)", "[station]" )
{
    const Reference reference = read_reference();
    REQUIRE( reference.looks.size() == 48 );
    std::size_t below = 0;
    for ( const Reference::Look& look : reference.looks )
    {
        const tf::Geodetic< double >& g = reference.stations.at( look.station );
        const tf::LookAngles< double > a =
            tf::look_angles( look.r, look.v, tf::station_position( g ), tf::topocentric_axes( g ) );
        INFO( look.station << " r = " << look.r.transpose() );
        CHECK( a.azimuth >= 0.0 );
        CHECK( a.azimuth < 2.0 * std::numbers::pi );
        CHECK( azimuth_difference( a.azimuth, look.expected.azimuth ) < 1e-6 * degree );
        CHECK( std::fabs( a.elevation - look.expected.elevation ) < 1e-6 * degree );
        CHECK( std::fabs( a.range - look.expected.range ) < 1e-6 );
        CHECK( std::fabs( a.range_rate - look.expected.range_rate ) < 1e-6 );
        below += a.elevation < 0.0 ? 1 : 0;
    }
    // The set has satellites both above and below the horizon.
    CHECK( below > 5 );
    CHECK( below < reference.looks.size() - 5 );
}

TEST_CASE( "Stations: the axes are orthonormal and up is the ellipsoid's normal (spec 0022 (3))", "[station]" )
{
    for ( const double latitude : { -89.0, -35.8, 0.0, 5.25, 67.9, 89.999 } )
    {
        for ( const double longitude : { -179.99, -69.4, 0.0, 20.96, 180.0 } )
        {
            const tf::Geodetic< double > g{ .latitude = latitude * degree, .longitude = longitude * degree };
            const tf::Topocentric< double > axes = tf::topocentric_axes( g );
            CHECK( std::fabs( axes.east.norm() - 1.0 ) < 1e-15 );
            CHECK( std::fabs( axes.north.norm() - 1.0 ) < 1e-15 );
            CHECK( std::fabs( axes.up.norm() - 1.0 ) < 1e-15 );
            CHECK( std::fabs( axes.east.dot( axes.north ) ) < 1e-15 );
            CHECK( std::fabs( axes.east.dot( axes.up ) ) < 1e-15 );
            const Vec3d& e = axes.east;
            const Vec3d& n = axes.north;
            const Vec3d cross{ e[1] * n[2] - e[2] * n[1], e[2] * n[0] - e[0] * n[2], e[0] * n[1] - e[1] * n[0] };
            CHECK( ( cross - axes.up ).cwiseAbs().maxCoeff() < 1e-15 );
            // The normal: the gradient of x^2 / a^2 + y^2 / a^2 + z^2 / b^2 at the surface point.
            const Vec3d p = tf::station_position( g );
            const double b = tf::wgs84.equatorial_radius * ( 1.0 - tf::wgs84.flattening );
            const double a2 = tf::wgs84.equatorial_radius * tf::wgs84.equatorial_radius;
            const Vec3d gradient = Vec3d{ p[0] / a2, p[1] / a2, p[2] / ( b * b ) }.normalized();
            CHECK( ( gradient - axes.up ).cwiseAbs().maxCoeff() < 1e-14 );
        }
    }
}

TEST_CASE( "Stations: range rate against central differences, the Doppler's sign (spec 0022 test 4)", "[station]" )
{
    // A satellite on a straight line past a station at the equator: range rate from (4) against the range's central
    // differences, and the Doppler positive while it approaches, zero at closest approach, negative after.
    const tf::Geodetic< double > g{ .latitude = 0.0, .longitude = 0.3, .height = 0.1 };
    const Vec3d s = tf::station_position( g );
    const tf::Topocentric< double > axes = tf::topocentric_axes( g );
    const Vec3d closest = s + 700.0 * axes.up;
    const Vec3d v = 7.5 * axes.north + 0.2 * axes.east;
    const double t_closest = 0.0;
    const double frequency = 2.2e9;
    const double h = 1e-3;
    for ( const double t : { -300.0, -60.0, -1.0, 1.0, 60.0, 300.0 } )
    {
        const auto at = [&]( double u ) { return tf::look_angles( Vec3d{ closest + v * u }, v, s, axes ); };
        const tf::LookAngles< double > a = at( t );
        const double fd = ( at( t + h ).range - at( t - h ).range ) / ( 2.0 * h );
        INFO( "t = " << t );
        CHECK( std::fabs( a.range_rate - fd ) < 1e-6 );
        const double shift = tf::doppler_shift( a.range_rate, frequency );
        CHECK( ( shift > 0.0 ) == ( t < t_closest ) );
    }
    const tf::LookAngles< double > closest_look = tf::look_angles( closest, v, s, axes );
    CHECK( std::fabs( closest_look.range_rate ) < 1e-12 );
    // asin near 1 turns a rounding of U / |rho| into sqrt( 2 eps ): the zenith is the formula's singular point.
    CHECK( std::fabs( closest_look.elevation - std::numbers::pi / 2.0 ) < 1e-7 );
    // 7.5 km/s at 2.2 GHz: 55 kHz, the order of a LEO downlink's Doppler.
    CHECK( std::fabs( tf::doppler_shift( 7.5, frequency ) + 7.5 * frequency / tf::speed_of_light ) < 1e-9 );
}

TEST_CASE( "Stations: the mask, constant and a horizon across north (spec 0022 test 5)", "[station]" )
{
    const double five = 5.0 * degree;
    CHECK( tf::mask_elevation( 1.0, five, {} ) == five );
    const std::array< tf::HorizonPoint, 1 > one{ { { .azimuth = 1.0, .elevation = 0.1 } } };
    CHECK( tf::mask_elevation( 4.0, five, one ) == 0.1 );

    // Points at 30, 120, 200 and 340 degrees: straight lines between them, and from 340 round through north to 30.
    const std::array< tf::HorizonPoint, 4 > horizon{ {
        { .azimuth = 30.0 * degree, .elevation = 4.0 * degree },
        { .azimuth = 120.0 * degree, .elevation = 10.0 * degree },
        { .azimuth = 200.0 * degree, .elevation = 6.0 * degree },
        { .azimuth = 340.0 * degree, .elevation = 2.0 * degree },
    } };
    // A sampled reference: the line through the two neighbours, written out per segment.
    const auto reference = []( double az )
    {
        const auto line = []( double a0, double e0, double a1, double e1, double a )
        { return e0 + ( a - a0 ) / ( a1 - a0 ) * ( e1 - e0 ); };
        if ( az < 30.0 )
        {
            return line( -20.0, 2.0, 30.0, 4.0, az );
        }
        if ( az < 120.0 )
        {
            return line( 30.0, 4.0, 120.0, 10.0, az );
        }
        if ( az < 200.0 )
        {
            return line( 120.0, 10.0, 200.0, 6.0, az );
        }
        if ( az < 340.0 )
        {
            return line( 200.0, 6.0, 340.0, 2.0, az );
        }
        return line( 340.0, 2.0, 390.0, 4.0, az );
    };
    for ( int k = 0; k < 3600; ++k )
    {
        const double az = 0.1 * k;
        INFO( "azimuth " << az );
        CHECK( std::fabs( tf::mask_elevation( az * degree, five, horizon ) - reference( az ) * degree ) < 1e-14 );
    }
    // At the points themselves, and either side of north.
    CHECK( std::fabs( tf::mask_elevation( 120.0 * degree, five, horizon ) - 10.0 * degree ) < 1e-15 );
    CHECK( std::fabs( tf::mask_elevation( 0.0, five, horizon ) - 2.8 * degree ) < 1e-15 );
    CHECK( std::fabs( tf::mask_elevation( 359.999 * degree, five, horizon ) - 2.79996 * degree ) < 1e-14 );
}

TEST_CASE( "Stations: partials of the dual evaluation against central differences", "[station]" )
{
    // Columns: the satellite's position (x, y, z) and the station's latitude: the derivatives an OD with station
    // measurements and a pointing law need. Value parts bitwise those of the double evaluation.
    using D = lunorbit::math::Dual< double, lunorbit::math::Static< 4 > >;
    const tf::Geodetic< double > g{ .latitude = 67.857 * degree, .longitude = 20.964 * degree, .height = 0.402 };
    const Vec3d s = tf::station_position( g );
    const tf::Topocentric< double > axes = tf::topocentric_axes( g );
    const Vec3d r = s + 900.0 * axes.up + 600.0 * axes.north - 300.0 * axes.east;
    const Vec3d v{ 1.2, -6.8, 3.1 };

    const tf::Geodetic< D > gd{ .latitude = D::variable( g.latitude, 3 ),
                                .longitude = D{ g.longitude },
                                .height = D{ g.height } };
    const lunorbit::Vec3< D > rd{ D::variable( r[0], 0 ), D::variable( r[1], 1 ), D::variable( r[2], 2 ) };
    const lunorbit::Vec3< D > vd{ D{ v[0] }, D{ v[1] }, D{ v[2] } };
    const tf::LookAngles< D > ad = tf::look_angles( rd, vd, tf::station_position( gd ), tf::topocentric_axes( gd ) );
    const tf::LookAngles< double > a = tf::look_angles( r, v, s, axes );
    CHECK( std::bit_cast< std::uint64_t >( ad.azimuth.v ) == std::bit_cast< std::uint64_t >( a.azimuth ) );
    CHECK( std::bit_cast< std::uint64_t >( ad.elevation.v ) == std::bit_cast< std::uint64_t >( a.elevation ) );
    CHECK( std::bit_cast< std::uint64_t >( ad.range.v ) == std::bit_cast< std::uint64_t >( a.range ) );
    CHECK( std::bit_cast< std::uint64_t >( ad.range_rate.v ) == std::bit_cast< std::uint64_t >( a.range_rate ) );

    const auto look = [&]( std::size_t column, double h )
    {
        Vec3d rp = r;
        tf::Geodetic< double > gp = g;
        if ( column < 3 )
        {
            rp[static_cast< Eigen::Index >( column )] += h;
        }
        else
        {
            gp.latitude += h;
        }
        return tf::look_angles( rp, v, tf::station_position( gp ), tf::topocentric_axes( gp ) );
    };
    for ( std::size_t column = 0; column < 4; ++column )
    {
        const double h = column < 3 ? 1e-3 : 1e-7; // km, rad
        const tf::LookAngles< double > plus = look( column, h );
        const tf::LookAngles< double > minus = look( column, -h );
        const std::array< std::array< double, 2 >, 4 > pairs{ {
            { ad.azimuth.d[column], ( plus.azimuth - minus.azimuth ) / ( 2.0 * h ) },
            { ad.elevation.d[column], ( plus.elevation - minus.elevation ) / ( 2.0 * h ) },
            { ad.range.d[column], ( plus.range - minus.range ) / ( 2.0 * h ) },
            { ad.range_rate.d[column], ( plus.range_rate - minus.range_rate ) / ( 2.0 * h ) },
        } };
        for ( const auto& [exact, difference] : pairs )
        {
            INFO( "column " << column << ": " << exact << " against " << difference );
            CHECK( std::fabs( exact - difference ) <= 1e-7 * std::fmax( 1.0, std::fabs( exact ) ) );
        }
    }
}

} // namespace lunorbit_unity_id
