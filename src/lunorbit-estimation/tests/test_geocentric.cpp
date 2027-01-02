// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// A spacecraft about another body as the Earth's stations see it (spec 0043, "About another body"): (21) against light
// times solved in the barycentric frame (test 19, oracle/independent/gen_geocentric_reference.py), its velocity and the
// measurements' partials against central differences (test 20).
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/estimation/host/geocentric.hpp"
#include "lunorbit/estimation/host/tracking.hpp"
#include "lunorbit/time_frames/host/earth_orientation.hpp"

namespace lunorbit_unity_id
{

using namespace lunorbit;
using namespace lunorbit::estimation;
namespace tf = lunorbit::time_frames;

namespace
{

constexpr double lunar_start = ( 61050.0 - 51544.0 ) * 86400.0; // 2026-01-10T00:00:00 TDB

Tdb lunar_epoch( double seconds )
{
    return Tdb::from_offset( tf::Duration::nearest( seconds ).value() );
}

// A made-up motion: a circle at a steady rate.
struct Circle
{
    double radius{ 0.0 };
    double inclination{ 0.0 };
    double node{ 0.0 };
    double phase{ 0.0 };
    double rate{ 0.0 };

    [[nodiscard]] Vec6d state( double dt ) const
    {
        const Vec3d along{ std::cos( node ), std::sin( node ), 0.0 };
        const Vec3d across{ -std::sin( node ) * std::cos( inclination ), std::cos( node ) * std::cos( inclination ),
                            std::sin( inclination ) };
        const double c = std::cos( phase + rate * dt );
        const double s = std::sin( phase + rate * dt );
        Vec6d x;
        x.head< 3 >() = radius * ( c * along + s * across );
        x.tail< 3 >() = radius * rate * ( c * across - s * along );
        return x;
    }
};

struct LunarReferences
{
    double gm_sun{ 0.0 };
    std::vector< TrackingStation > stations;
    std::map< std::string, Circle > circles;
    std::vector< std::pair< std::string, TrackingMeasurement > > rows; // each of an orbit
};

const LunarReferences& lunar_references()
{
    static const LunarReferences out = []
    {
        LunarReferences r;
        std::map< std::string, std::size_t > index{ { "-", 0 } };
        std::ifstream in{ std::string{ LUNORBIT_ORACLE_DATA_DIR } + "/geocentric_reference.txt" };
        std::string line;
        while ( std::getline( in, line ) )
        {
            std::istringstream s{ line };
            std::string kind;
            std::string name;
            s >> kind;
            if ( kind == "gm_sun" )
            {
                s >> r.gm_sun;
                continue;
            }
            s >> name;
            if ( kind == "station" )
            {
                tf::Geodetic< double > place;
                s >> place.latitude >> place.longitude >> place.height;
                index[name] = r.stations.size();
                r.stations.push_back( tracking_station( name, place ) );
                continue;
            }
            if ( kind == "circle" )
            {
                Circle& c = r.circles[name];
                s >> c.radius >> c.inclination >> c.node >> c.phase >> c.rate;
                continue;
            }
            std::string receiver;
            std::string sender;
            double t = 0.0;
            TrackingMeasurement m{ .sigma = 1.0 };
            s >> receiver >> sender >> t >> m.count >> m.value;
            m.epoch = lunar_epoch( t );
            m.station = index.at( receiver );
            m.kind = *std::ranges::find_if(
                tracking_kinds, [&]( TrackingKind k ) { return tracking_kind_name( k ) == kind; } );
            if ( sender != "-" )
            {
                m.uplink = index.at( sender );
            }
            r.rows.emplace_back( name, m );
        }
        return r;
    }();
    return out;
}

double since_start( const Tdb& t )
{
    return ( t - lunar_epoch( lunar_start ) ).to_seconds();
}

// The orbits about the Earth in barycentric coordinates: one about the Moon, one far off.
StateAt orbit_about_earth( const std::string& name )
{
    const auto& c = lunar_references().circles;
    return [about = name == "orbiter" ? std::vector{ c.at( "moon" ), c.at( "orbiter" ) }
                                      : std::vector{ c.at( name ) }]( const Tdb& t ) -> std::expected< Vec6d, Error >
    {
        Vec6d x = Vec6d::Zero();
        for ( const Circle& circle : about )
        {
            x += circle.state( since_start( t ) );
        }
        return x;
    };
}

// The Earth on its circle about a Sun at rest.
std::expected< EarthMotion, Error > circling( const Tdb& t )
{
    const Circle& c = lunar_references().circles.at( "earth" );
    const Vec6d x = c.state( since_start( t ) );
    return EarthMotion{ .velocity = x.tail< 3 >(),
                        .acceleration = -c.rate * c.rate * x.head< 3 >(),
                        .potential = lunar_references().gm_sun / c.radius };
}

const tf::EarthOrientation& lunar_earth()
{
    static const tf::EarthOrientation t = []
    {
        const std::string d{ LUNORBIT_IERS_TABLES_DIR };
        const auto series = tf::read_cip_series( d + "/tab5.2a.txt", d + "/tab5.2b.txt", d + "/tab5.2d.txt" ).value();
        const auto eop = tf::read_finals2000a( LUNORBIT_EOP_2026_PATH ).value();
        return tf::build_earth_orientation(
                   series, eop, tf::LeapSecondTable::iers(), lunar_epoch( lunar_start - 86400.0 ),
                   lunar_epoch( lunar_start + 2.0 * 86400.0 ) )
            .value();
    }();
    return t;
}

Tracking alone( const TrackingMeasurement& m )
{
    return { .stations = lunar_references().stations, .measurements = { m } };
}

} // namespace

TEST_CASE( "geocentric: ranges to the Moon against light times in the barycentric frame", "[estimation][tracking]" )
{
    REQUIRE( lunar_references().rows.size() == 48 );
    std::map< std::string, double > worst;
    double without = 0.0;
    for ( const auto& [orbit, m] : lunar_references().rows )
    {
        const StateAt about = orbit_about_earth( orbit );
        const auto h = tracking_value( alone( m ), 0, lunar_earth().view(), geocentric_states( about, circling ) );
        REQUIRE( h );
        double& w = worst[orbit + "." + std::string{ tracking_kind_name( m.kind ) }];
        w = std::max( w, std::fabs( m.value - h->value ) );
        if ( m.kind == TrackingKind::Range && orbit == "orbiter" )
        {
            const auto plain = tracking_value( alone( m ), 0, lunar_earth().view(), about );
            without = std::max( without, std::fabs( m.value - plain.value().value ) );
        }
    }
    for ( const auto& [name, w] : worst )
    {
        UNSCOPED_INFO( name << " " << w );
    }
    // The Sun's tide on the light is 0.02 mm at the Moon and grows with the cube of the distance.
    CHECK( worst.at( "orbiter.range" ) < 5e-8 ); // km
    CHECK( worst.at( "orbiter.range_one_way" ) < 1.5e-7 );
    CHECK( worst.at( "orbiter.range_rate" ) < 1e-11 ); // km/s
    CHECK( worst.at( "far.range" ) < 1e-6 );
    CHECK( worst.at( "far.range_one_way" ) < 5e-6 );
    CHECK( worst.at( "far.range_rate" ) < 3e-10 );
    CHECK( without > 8e-3 ); // what the coordinates are worth: 8 to 12 m at the Moon
    CHECK( without < 1.2e-2 );
}

TEST_CASE( "geocentric: the velocity against central differences", "[estimation][tracking]" )
{
    for ( const std::string orbit : { "orbiter", "far" } )
    {
        const StateAt seen = geocentric_states( orbit_about_earth( orbit ), circling );
        for ( int k = 0; k < 24; ++k )
        {
            // The turning of the states, which is relativistic and so small: their difference from the plain ones.
            const StateAt about = orbit_about_earth( orbit );
            const auto turned = [&]( double s ) -> Vec3d
            {
                const Tdb t = lunar_epoch( lunar_start + 3600.0 * k + s );
                return seen( t ).value().head< 3 >() - about( t ).value().head< 3 >();
            };
            const Tdb t = lunar_epoch( lunar_start + 3600.0 * k );
            const Vec3d by = seen( t ).value().tail< 3 >() - about( t ).value().tail< 3 >();
            const Vec3d central = ( turned( 32.0 ) - turned( -32.0 ) ) / 64.0;
            INFO( orbit << " " << k << ": " << by.transpose() << " against " << central.transpose() );
            CHECK( by.norm() > 1e-9 );                // km/s
            CHECK( ( by - central ).norm() < 3e-11 ); // a place's rounding over the minute
        }
    }
}

TEST_CASE( "geocentric: the partials against central differences of the measurement", "[estimation][tracking]" )
{
    for ( const auto& [orbit, m] : lunar_references().rows )
    {
        const StateAt about = orbit_about_earth( orbit );
        const auto value = [&]( const StateAt& at )
        { return tracking_value( alone( m ), 0, lunar_earth().view(), geocentric_states( at, circling ) ).value(); };
        const auto h = value( about );
        for ( std::size_t p = 0; p < h.count; ++p )
        {
            // The epoch the orbit's state was read at: that much later than the Earth's.
            const Tdb& met = h.places[p].epoch;
            const double later = geocentric_delay( about( met ).value().head< 3 >(), circling( met ).value() );
            for ( int i = 0; i < 6; ++i )
            {
                const double step = i < 3 ? 0.1 : 1e-4;
                const auto moved = [&]( double size ) -> StateAt
                {
                    return [&, size]( const Tdb& e ) -> std::expected< Vec6d, Error >
                    {
                        Vec6d x = about( e ).value();
                        const double dt = ( e - met ).to_seconds() - later;
                        if ( std::fabs( dt ) < 1.0 ) // a count's two places one at a time
                        {
                            x[i] += size;
                            if ( i >= 3 )
                            {
                                x[i - 3] += size * dt;
                            }
                        }
                        return x;
                    };
                };
                const double central =
                    ( value( moved( step ) ).value - value( moved( -step ) ).value ) / ( 2.0 * step );
                INFO( tracking_kind_name( m.kind ) << " " << orbit << " place " << p << " component " << i );
                CHECK( std::fabs( h.places[p].gradient[i] - central ) < 1e-5 * h.places[p].gradient.norm() );
            }
        }
    }
}

TEST_CASE( "geocentric: what is too far or has no ephemeris is said", "[estimation][tracking]" )
{
    const Tdb t = lunar_epoch( lunar_start );
    const StateAt far = []( const Tdb& ) -> std::expected< Vec6d, Error >
    {
        Vec6d x = Vec6d::Zero();
        x[0] = 1.1e7;
        return x;
    };
    CHECK( geocentric_states( far, circling )( t ).error().message.contains( "km from the Earth" ) );
    dynamics::UniverseDescription u;
    CHECK( Geocentre::from( u, "Moon" ).error().message == "no body named 'Moon' in the universe" );
    u.bodies.push_back( { .name = "Moon" } );
    CHECK( Geocentre::from( u, "Moon" ).error().message.contains( "no naif_id" ) );
    CHECK( occulter( u, "Moon" ).error().message.contains( "no naif_id" ) );
    u.bodies[0].naif_id = 301;
    CHECK( occulter( u, "Moon" ).error().message.contains( "no radius" ) );
}

} // namespace lunorbit_unity_id
