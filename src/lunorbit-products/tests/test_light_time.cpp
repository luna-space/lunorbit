// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Light time (spec 0022 test 10): eqs. (8), (9) against an independent iteration with NumPy on the same interpolated
// orbits and ERFA's Earth orientation (oracle/independent/gen_light_time_reference.py): a LEO and an orbit at the
// Moon's distance, a station at Kiruna, a downlink (receive) and an uplink (transmit); the line of sight's shift from
// the geometric one of the size the definitions give.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <string_view>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/math/vector_ops.hpp"
#include "lunorbit/products/host/passes.hpp"
#include "lunorbit/time_frames/host/earth_orientation.hpp"
#include "lunorbit/time_frames/host/oem.hpp"

namespace lunorbit_unity_id
{

using namespace lunorbit;
using namespace lunorbit::products;
namespace tf = lunorbit::time_frames;

namespace
{

constexpr std::string_view data_dir = LUNORBIT_ORACLE_DATA_DIR;

struct Reference
{
    std::string orbit;
    LightTime mode{ LightTime::None };
    double t{ 0.0 };
    double tau{ 0.0 };
    Vec3d rho{ Vec3d::Zero() };
};

// Spec 0022 test 2's frame part: a station's geometric look at the LEO.
struct LookReference
{
    std::string station;
    tf::Geodetic< double > place{};
    double t{ 0.0 };
    double azimuth{ 0.0 };
    double elevation{ 0.0 };
    double range{ 0.0 };
    double range_rate{ 0.0 };
};

struct References
{
    tf::Geodetic< double > station{};
    std::vector< Reference > rows;
    std::vector< LookReference > looks;
};

References read_references()
{
    References out;
    std::ifstream in{ std::string{ data_dir } + "/light_time_reference.txt" };
    std::string line;
    while ( std::getline( in, line ) )
    {
        std::istringstream s{ line };
        std::string kind;
        s >> kind;
        if ( kind == "station" )
        {
            s >> out.station.latitude >> out.station.longitude >> out.station.height;
            continue;
        }
        if ( kind == "look" )
        {
            LookReference l;
            s >> l.station >> l.place.latitude >> l.place.longitude >> l.place.height >> l.t >> l.azimuth >>
                l.elevation >> l.range >> l.range_rate;
            out.looks.push_back( l );
            continue;
        }
        Reference r{ .orbit = kind };
        std::string mode;
        s >> mode >> r.t >> r.tau >> r.rho[0] >> r.rho[1] >> r.rho[2];
        r.mode = light_time_of( mode ).value_or( LightTime::None );
        out.rows.push_back( r );
    }
    return out;
}

// The Earth orientation over 2026-01-09 to 2026-01-12 (TDB), from the 2026 excerpt of finals2000A.
const tf::EarthOrientation& table()
{
    static const tf::EarthOrientation t = []
    {
        const std::string d{ LUNORBIT_IERS_TABLES_DIR };
        const auto series = tf::read_cip_series( d + "/tab5.2a.txt", d + "/tab5.2b.txt", d + "/tab5.2d.txt" ).value();
        const auto eop = tf::read_finals2000a( LUNORBIT_EOP_2026_PATH ).value();
        const auto day = []( double mjd )
        {
            return Tdb::from_offset(
                Duration::from_seconds( static_cast< long long >( ( mjd - 51544.0 ) * 86400.0 ) ) );
        };
        return tf::build_earth_orientation( series, eop, tf::LeapSecondTable::iers(), day( 61049.0 ), day( 61052.0 ) )
            .value();
    }();
    return t;
}

double angle( const Vec3d& x, const Vec3d& y )
{
    return std::atan2( lunorbit::cross( x, y ).norm(), x.dot( y ) );
}

} // namespace

TEST_CASE(
    "Light time: receive and transmit against an independent iteration (spec 0022 test 10)", "[products][light]" )
{
    const References refs = read_references();
    REQUIRE( refs.rows.size() == 60 );
    std::map< std::string, tf::Oem > oems;
    for ( const std::string name : { "leo", "moon" } )
    {
        oems[name] = tf::read_oem( std::string{ data_dir } + "/light_time_" + name + ".oem" ).value();
    }
    const Vec3d s = tf::station_position( refs.station );
    double worst_tau = 0.0;
    double worst_angle = 0.0;
    for ( const Reference& r : refs.rows )
    {
        const auto orbit = Orbit::of( oems.at( r.orbit ), table().view() ).value();
        const Tdb t = Tdb::from_offset( Duration::nearest( r.t ).value() );
        const auto sight = products::sight( orbit, 0, s, t, r.mode );
        INFO( r.orbit << " " << to_string( r.mode ) << " " << r.t );
        REQUIRE( sight );
        CHECK( std::fabs( sight->tau - r.tau ) < 1e-12 );
        CHECK( angle( sight->rho, r.rho ) < 1e-9 );
        CHECK( std::fabs( sight->rho.norm() - r.rho.norm() ) < 1e-6 );
        if ( r.mode != LightTime::None )
        {
            // The range is the light time's: c tau.
            CHECK( std::fabs( sight->rho.norm() - tf::speed_of_light * sight->tau ) < 1e-9 * sight->rho.norm() );
        }
        worst_tau = std::max( worst_tau, std::fabs( sight->tau - r.tau ) );
        worst_angle = std::max( worst_angle, angle( sight->rho, r.rho ) );
    }
    INFO( "worst tau " << worst_tau << " s, worst line of sight " << worst_angle << " rad" );
    CHECK( worst_tau < 1e-12 );
}

TEST_CASE(
    "Light time: the line of sight moves by the satellite's motion over tau (spec 0022 test 10)", "[products][light]" )
{
    const References refs = read_references();
    const auto oem = tf::read_oem( std::string{ data_dir } + "/light_time_leo.oem" ).value();
    const auto orbit = Orbit::of( oem, table().view() ).value();
    const Vec3d s = tf::station_position( refs.station );
    for ( const Reference& r : refs.rows )
    {
        if ( r.orbit != "leo" || r.mode != LightTime::Receive )
        {
            continue;
        }
        const Tdb t = Tdb::from_offset( Duration::nearest( r.t ).value() );
        const auto with = sight( orbit, 0, s, t, LightTime::Receive ).value();
        const auto without = sight( orbit, 0, s, t, LightTime::None ).value();
        // Eq. (8): the satellite tau earlier, so the shift is its inertial velocity across the line of sight times tau.
        const Vec3d v = orbit.icrf( 0, t ).value().tail< 3 >();
        const auto rot = orbit.rotation( t ).value();
        const Vec3d u = rot.r * without.rho.normalized();
        const double expected = ( v - u * u.dot( v ) ).norm() * with.tau / without.rho.norm();
        const double shift = angle( with.rho, without.rho );
        INFO( "shift " << shift * 180.0 / 3.141592653589793 * 1e3 << " millidegrees" );
        CHECK( std::fabs( shift - expected ) < 1e-3 * expected );
        CHECK( shift > 1e-6 ); // about 2 millidegrees (3.5e-5 rad) in LEO, less where the motion is along the line
        CHECK( shift < 5e-5 );
    }
}

TEST_CASE( "Light time: the range rate is the range's derivative (spec 0022 (9))", "[products][light]" )
{
    const References refs = read_references();
    const Vec3d s = tf::station_position( refs.station );
    for ( const std::string name : { "leo", "moon" } )
    {
        const auto oem = tf::read_oem( std::string{ data_dir } + "/light_time_" + name + ".oem" ).value();
        const auto orbit = Orbit::of( oem, table().view() ).value();
        for ( const LightTime mode : { LightTime::None, LightTime::Receive, LightTime::Transmit } )
        {
            const Tdb t = orbit.segments().front().start + Duration::from_seconds( name == "leo" ? 3001 : 40001 );
            const double h =
                0.01; // s: the central difference's truncation, h^2 / 6 |d^3 rho / dt^3|, is then 2e-10 km/s
            const auto at = [&]( double dt ) { return sight( orbit, 0, s, t + seconds_of( dt ), mode ).value(); };
            const Sight here = at( 0.0 );
            const Vec3d central = ( at( h ).rho - at( -h ).rho ) / ( 2.0 * h );
            INFO( name << " " << to_string( mode ) );
            CHECK( ( here.rho_dot - central ).norm() < 1e-8 );
        }
    }
}

TEST_CASE(
    "Look angles from an ephemeris in GCRF through the Earth orientation (spec 0022 test 2)", "[products][light]" )
{
    const References refs = read_references();
    REQUIRE( refs.looks.size() == 57 );
    const auto oem = tf::read_oem( std::string{ data_dir } + "/light_time_leo.oem" ).value();
    const auto orbit = Orbit::of( oem, table().view() ).value();
    for ( const LookReference& l : refs.looks )
    {
        const Tdb t = Tdb::from_offset( Duration::nearest( l.t ).value() );
        const Vec3d s = tf::station_position( l.place );
        const auto axes = tf::topocentric_axes( l.place );
        const Sight here = sight( orbit, 0, s, t, LightTime::None ).value();
        const auto a = tf::look_angles< double >( Vec3d{ s + here.rho }, here.rho_dot, s, axes );
        INFO( l.station << " " << l.t );
        CHECK( std::fabs( std::remainder( a.azimuth - l.azimuth, 2.0 * 3.141592653589793 ) ) < 1.7e-8 ); // 1e-6 deg
        CHECK( std::fabs( a.elevation - l.elevation ) < 1.7e-8 );
        CHECK( std::fabs( a.range - l.range ) < 1e-6 );           // 1 mm
        CHECK( std::fabs( a.range_rate - l.range_rate ) < 1e-6 ); // 1 mm/s
    }
}

} // namespace lunorbit_unity_id
