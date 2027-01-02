// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Passes over a station at the north pole (spec 0022 tests 3, 5, 6, 7): a circular orbit through the pole given in
// ITRF, where AOS, TCA and LOS are known in closed form; a horizon across north; a burn inside a pass; passes cut by
// the orbit's ends.
#include <cmath>
#include <cstddef>
#include <expected>
#include <numbers>
#include <optional>
#include <string>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/host/universe.hpp"
#include "lunorbit/products/host/passes.hpp"
#include "lunorbit/products/host/universe.hpp"
#include "lunorbit/time_frames/host/earth_orientation.hpp"
#include "lunorbit/time_frames/host/oem.hpp"
#include "lunorbit/time_frames/station.hpp"
#include "lunorbit/time_frames/utc.hpp"

namespace lunorbit_unity_id
{

using namespace lunorbit;
using namespace lunorbit::products;

namespace
{

constexpr double pi = std::numbers::pi;
constexpr double deg = pi / 180.0;
constexpr double a = 7000.0;                               // km
const double b = 6378.137 * ( 1.0 - 1.0 / 298.257223563 ); // the pole's distance from the centre [km]

const Tdb t0 = Tdb::from_offset( Duration::from_days( 9820 ) ); // 2026-11-20T00:00:00 TDB

// The orbit's angle from the equator, theta( t ) = theta0 + n ( t - t0 ), in the ITRF x-z plane.
struct Circle
{
    double theta0{ 0.0 };
    double n{ 0.0 };
    Tdb epoch{ t0 };

    [[nodiscard]] double theta( const Tdb& t ) const { return theta0 + n * ( t - epoch ).to_seconds(); }
    [[nodiscard]] Tdb at( double angle ) const { return epoch + seconds_of( ( angle - theta0 ) / n ); }
    [[nodiscard]] Vec6d state( const Tdb& t ) const
    {
        const double th = theta( t );
        Vec6d x;
        x << a * std::cos( th ), 0.0, a * std::sin( th ), -a * n * std::sin( th ), 0.0, a * n * std::cos( th );
        return x;
    }
};

const double n0 = std::sqrt( 398600.4418 / ( a * a * a ) );

// sin( theta ) where the elevation seen from the pole is m: ( b cos^2 m + sin m sqrt( a^2 - b^2 cos^2 m ) ) / a.
double rising_theta( double m )
{
    const double c2 = std::cos( m ) * std::cos( m );
    return std::asin( ( b * c2 + std::sin( m ) * std::sqrt( a * a - b * b * c2 ) ) / a );
}

time_frames::OemSegment segment_of( const Circle& c, const Tdb& start, const Tdb& stop, double step = 60.0 )
{
    time_frames::OemSegment s;
    s.metadata.object_name = "POLAR";
    s.metadata.object_id = "POLAR";
    s.metadata.center_name = "EARTH";
    s.metadata.ref_frame = "ITRF2000";
    s.metadata.time_system = "TDB";
    s.metadata.interpolation = "LAGRANGE";
    s.metadata.interpolation_degree = 8;
    s.metadata.start_time = time_frames::to_calendar( start );
    s.metadata.stop_time = time_frames::to_calendar( stop );
    for ( Tdb t = start; t < stop; t = t + seconds_of( step ) )
    {
        s.states.push_back( time_frames::OemState{ .epoch = time_frames::to_calendar( t ), .x = c.state( t ) } );
    }
    s.states.push_back( time_frames::OemState{ .epoch = time_frames::to_calendar( stop ), .x = c.state( stop ) } );
    return s;
}

Station pole( double mask = 5.0 * deg )
{
    return Station{ .name = "POLE", .place = { .latitude = pi / 2.0, .longitude = 0.0, .height = 0.0 }, .mask = mask };
}

double seconds_between( const Tdb& x, const Tdb& y )
{
    return std::fabs( ( x - y ).to_seconds() );
}

} // namespace

TEST_CASE( "Passes: AOS, TCA and LOS over the pole in closed form (spec 0022 test 3)", "[products][passes]" )
{
    const Circle c{ .theta0 = -1.0, .n = n0 };
    time_frames::Oem oem;
    oem.segments.push_back( segment_of( c, t0, t0 + Duration::from_hours( 3 ) ) );
    const auto orbit = Orbit::of( oem ).value();
    const auto passes = find_passes( orbit, pole() );
    REQUIRE( passes );
    REQUIRE( passes->size() == 2 ); // a revolution is 97 minutes
    const double m = 5.0 * deg;
    for ( std::size_t k = 0; k < passes->size(); ++k )
    {
        const Pass& p = ( *passes )[k];
        const double turn = 2.0 * pi * static_cast< double >( k );
        REQUIRE( p.aos );
        REQUIRE( p.los );
        CHECK( seconds_between( p.aos.value_or( PassPoint{} ).epoch, c.at( turn + rising_theta( m ) ) ) < 1e-3 );
        CHECK( seconds_between( p.los.value_or( PassPoint{} ).epoch, c.at( turn + pi - rising_theta( m ) ) ) < 1e-3 );
        CHECK( seconds_between( p.highest.epoch, c.at( turn + pi / 2.0 ) ) < 1e-3 );
        CHECK( std::fabs( p.highest.elevation - pi / 2.0 ) < 1e-6 );
        CHECK( std::fabs( p.closest.range - ( a - b ) ) < 1e-6 );
        CHECK( std::fabs( p.aos.value_or( PassPoint{} ).elevation - m ) < 1e-6 );
        // Rising from the south (azimuth 180 degrees at the pole), setting to the north.
        CHECK( std::fabs( p.aos.value_or( PassPoint{} ).azimuth - pi ) < 1e-6 );
        CHECK( std::fabs( std::remainder( p.los.value_or( PassPoint{} ).azimuth, 2.0 * pi ) ) < 1e-6 );
        CHECK( p.start.epoch == p.aos.value_or( PassPoint{} ).epoch );
        CHECK( p.end.epoch == p.los.value_or( PassPoint{} ).epoch );
    }
    // A window narrower than the orbit: only the second pass.
    const auto second = find_passes(
        orbit, pole(), PassSettings{ .start = c.at( 2.0 * pi - 1.0 ), .end = t0 + Duration::from_hours( 3 ) } );
    REQUIRE( second );
    REQUIRE( second->size() == 1 );
    CHECK( seconds_between( second->front().highest.epoch, c.at( 2.0 * pi + pi / 2.0 ) ) < 1e-3 );
}

TEST_CASE( "Passes: a horizon across north sets AOS and LOS (spec 0022 test 5)", "[products][passes]" )
{
    const Circle c{ .theta0 = -1.0, .n = n0 };
    time_frames::Oem oem;
    oem.segments.push_back( segment_of( c, t0, t0 + Duration::from_hours( 1 ) ) );
    const auto orbit = Orbit::of( oem ).value();
    Station s = pole();
    // 8 degrees towards north (between 350 and 10 degrees), 12 towards south.
    s.horizon = { { .azimuth = 10.0 * deg, .elevation = 6.0 * deg },
                  { .azimuth = 180.0 * deg, .elevation = 12.0 * deg },
                  { .azimuth = 350.0 * deg, .elevation = 10.0 * deg } };
    const auto passes = find_passes( orbit, s );
    REQUIRE( passes );
    REQUIRE( passes->size() == 1 );
    const Pass& p = passes->front();
    REQUIRE( p.aos );
    REQUIRE( p.los );
    CHECK( seconds_between( p.aos.value_or( PassPoint{} ).epoch, c.at( rising_theta( 12.0 * deg ) ) ) < 1e-3 );
    CHECK( seconds_between( p.los.value_or( PassPoint{} ).epoch, c.at( pi - rising_theta( 8.0 * deg ) ) ) < 1e-3 );
}

TEST_CASE( "Passes: a burn inside a pass, no interpolation across it (spec 0022 test 6)", "[products][passes]" )
{
    const Circle before{ .theta0 = -1.0, .n = n0 };
    const Tdb burn = before.at( 1.35 ); // after the AOS (1.218 rad), before the TCA
    const Circle after{ .theta0 = 1.35, .n = 1.01 * n0, .epoch = burn };
    time_frames::Oem oem;
    oem.segments.push_back( segment_of( before, t0, burn ) );
    oem.segments.push_back( segment_of( after, burn, burn + Duration::from_hours( 1 ) ) );
    const auto orbit = Orbit::of( oem ).value();
    const double m = 5.0 * deg;
    const auto passes = find_passes( orbit, pole( m ) );
    REQUIRE( passes );
    REQUIRE( passes->size() == 1 );
    const Pass& p = passes->front();
    REQUIRE( p.aos );
    REQUIRE( p.los );
    CHECK( seconds_between( p.aos.value_or( PassPoint{} ).epoch, before.at( rising_theta( m ) ) ) < 1e-3 );
    CHECK( seconds_between( p.highest.epoch, after.at( pi / 2.0 ) ) < 1e-3 );
    CHECK( seconds_between( p.los.value_or( PassPoint{} ).epoch, after.at( pi - rising_theta( m ) ) ) < 1e-3 );
    // Interpolated across the burn, the sampled positions would be off by metres near it; the ends are not.
    const Tdb near = burn - Duration::from_seconds( 20 );
    const auto x = orbit.itrf( 0, near ).value();
    CHECK( ( x - before.state( near ) ).head< 3 >().norm() < 1e-9 );
}

TEST_CASE(
    "Passes: an orbit's own states, its stretches meeting at an impulse (spec 0042 section 4.14)",
    "[products][passes]" )
{
    // The Earth orientation from the 2026 excerpt of finals2000A, 2026-01-09 to 2026-01-12.
    const Tdb from = Tdb::from_offset( Duration::from_days( 9506 ) );
    const std::string d{ LUNORBIT_IERS_TABLES_DIR };
    const auto series =
        time_frames::read_cip_series( d + "/tab5.2a.txt", d + "/tab5.2b.txt", d + "/tab5.2d.txt" ).value();
    const auto eop = time_frames::read_finals2000a( LUNORBIT_EOP_2026_PATH ).value();
    const auto built = time_frames::build_earth_orientation(
        series, eop, time_frames::LeapSecondTable::iers(), from - Duration::from_days( 1 ),
        from + Duration::from_days( 2 ) );
    REQUIRE( built );
    const auto table = built->view();
    const Circle before{ .theta0 = -1.0, .n = n0, .epoch = from };
    const Tdb burn = before.at( 1.35 ); // inside the pass, at no whole second
    const Circle after{ .theta0 = 1.35, .n = 1.01 * n0, .epoch = burn };
    const Tdb end = burn + seconds_of( 3600.4 );
    // ICRF's states of the ITRF circles; at the impulse the one after it, as a flight gives it.
    int outside = 0;
    const OrbitStateAt state = [&]( const Tdb& t ) -> std::expected< Vec6d, Error >
    {
        outside += t < from || end < t ? 1 : 0;
        const Vec6d x = t < burn ? before.state( t ) : after.state( t );
        const auto rot = time_frames::itrf_to_icrf( table, t ).value();
        const Vec3d r = x.head< 3 >();
        const Vec3d v = x.tail< 3 >();
        Vec6d out;
        out << rot.r * r, rot.r_dot * r + rot.r * v;
        return out;
    };
    const auto orbit = Orbit::of( state, { { .start = from, .stop = burn }, { .start = burn, .stop = end } }, table );
    REQUIRE( orbit );
    // The impulse's epoch on either side of it.
    CHECK( ( orbit->itrf( 0, burn ).value() - before.state( burn ) ).head< 3 >().norm() < 1e-9 );
    CHECK( ( orbit->itrf( 0, burn ).value() - before.state( burn ) ).tail< 3 >().norm() < 2e-8 );
    CHECK( ( orbit->itrf( 1, burn ).value() - after.state( burn ) ).tail< 3 >().norm() < 2e-8 );
    CHECK( orbit->covering( burn, 0 ) == 0 ); // a neighbour's, for a sight that crosses it
    CHECK( orbit->covering( burn ) == 1 );    // and by itself the one it starts
    CHECK_FALSE( orbit->covering( end + seconds_of( 1.0 ) ) );
    const double m = 5.0 * deg;
    for ( const LightTime light : { LightTime::None, LightTime::Receive, LightTime::Transmit } )
    {
        INFO( to_string( light ) );
        const auto passes = find_passes( *orbit, pole( m ), PassSettings{ .light_time = light } );
        REQUIRE( passes );
        REQUIRE( passes->size() == 1 ); // one pass through the burn, with its rise and its set
        const Pass& p = passes->front();
        REQUIRE( p.aos );
        REQUIRE( p.los );
        const double off = light == LightTime::None ? 1e-3 : 0.01; // the light's way, 9 ms at 2700 km
        CHECK( seconds_between( p.aos.value_or( PassPoint{} ).epoch, before.at( rising_theta( m ) ) ) < off );
        CHECK( seconds_between( p.highest.epoch, after.at( pi / 2.0 ) ) < off );
        CHECK( seconds_between( p.los.value_or( PassPoint{} ).epoch, after.at( pi - rising_theta( m ) ) ) < off );
    }
    CHECK( outside == 0 ); // the states are asked for inside the orbit alone
    // A gap between two stretches cuts a pass on both sides of it.
    const auto gapped = Orbit::of(
        state, { { .start = from, .stop = burn }, { .start = burn + Duration::from_seconds( 20 ), .stop = end } },
        table );
    REQUIRE( gapped );
    CHECK( find_passes( *gapped, pole( m ) ).value().size() == 2 );
    // A stretch at the orbit's end that is shorter than the light's way, and one too short to be seen.
    for ( const double near : { 1e-6, 0.005 } )
    {
        INFO( near );
        const Duration by = seconds_of( near );
        const std::vector< OrbitStretch > ends{ { .start = from, .stop = from + by },
                                                { .start = from + by, .stop = end - by },
                                                { .start = end - by, .stop = end } };
        const std::vector< OrbitStretch > middle{ { .start = from, .stop = burn },
                                                  { .start = burn, .stop = burn + by },
                                                  { .start = burn + by, .stop = end } };
        for ( const auto& stretches : { ends, middle } )
        {
            const auto cut = Orbit::of( state, stretches, table );
            REQUIRE( cut );
            for ( const LightTime light : { LightTime::None, LightTime::Receive, LightTime::Transmit } )
            {
                INFO( to_string( light ) );
                const auto passes = find_passes( *cut, pole( m ), PassSettings{ .light_time = light } );
                REQUIRE( passes );
                REQUIRE( passes->size() == 1 );
                CHECK( passes->front().aos.has_value() );
                CHECK( passes->front().los.has_value() );
            }
        }
    }
    CHECK( outside == 0 );
    // What is no orbit.
    CHECK_FALSE( Orbit::of( state, {}, table ) );
    CHECK_FALSE( Orbit::of( OrbitStateAt{}, { { .start = from, .stop = burn } }, table ) );
    CHECK_FALSE( Orbit::of( state, { { .start = burn, .stop = burn } }, table ) );
    CHECK_FALSE( Orbit::of( state, { { .start = burn, .stop = end }, { .start = from, .stop = burn } }, table ) );
}

TEST_CASE( "Passes: cut by the orbit's start and end, no AOS or LOS invented (spec 0022 test 7)", "[products][passes]" )
{
    const Circle c{ .theta0 = 1.3, .n = n0 }; // the orbit starts inside a pass (AOS at 1.218 rad)
    const Tdb end = c.at( 2.0 * pi + 1.8 );   // and ends inside the next one, after its TCA (LOS at 1.924 rad)
    time_frames::Oem oem;
    oem.segments.push_back( segment_of( c, t0, end ) );
    const auto orbit = Orbit::of( oem ).value();
    const auto passes = find_passes( orbit, pole() );
    REQUIRE( passes );
    REQUIRE( passes->size() == 2 );
    const Pass& first = passes->front();
    const Pass& last = passes->back();
    CHECK_FALSE( first.aos );
    REQUIRE( first.los );
    CHECK( first.start.epoch == t0 );
    CHECK( seconds_between( first.highest.epoch, c.at( pi / 2.0 ) ) < 1e-3 );
    REQUIRE( last.aos );
    CHECK_FALSE( last.los );
    CHECK( last.end.epoch == end );
    CHECK( seconds_between( last.highest.epoch, c.at( 2.0 * pi + pi / 2.0 ) ) < 1e-3 );
    // A gap between two segments cuts a pass on both sides of it.
    time_frames::Oem gapped;
    gapped.segments.push_back( segment_of( c, t0, c.at( 1.45 ), 10.0 ) ); // short: states every 10 s
    gapped.segments.push_back( segment_of( c, c.at( 1.7 ), c.at( 3.0 ) ) );
    const auto split = find_passes( Orbit::of( gapped ).value(), pole() );
    INFO( ( split ? std::string{} : split.error().message ) );
    REQUIRE( split );
    REQUIRE( split->size() == 2 );
    CHECK_FALSE( split->front().los );
    CHECK_FALSE( split->back().aos );
    REQUIRE( split->back().los );
}

TEST_CASE(
    "Passes: a universe's station, on its body's ellipsoid (spec 0042 section 4.5 part 4, test 3)",
    "[products][passes]" )
{
    dynamics::UniverseDescription u;
    u.bodies.push_back(
        { .name = "Earth",
          .naif_id = 399,
          .shape = dynamics::ShapeDescription{ .equatorial_radius = time_frames::wgs84.equatorial_radius,
                                               .flattening = time_frames::wgs84.flattening } } );
    u.bodies.push_back(
        { .name = "Moon",
          .naif_id = 301,
          .shape = dynamics::ShapeDescription{ .equatorial_radius = 1737.4, .flattening = 0.0 } } );
    u.bodies.push_back( { .name = "Mars" } );
    u.stations.push_back(
        { .name = "kiruna",
          .body = { .name = "Earth" },
          .axes = { .name = "itrf" },
          .latitude = 67.857 * deg,
          .longitude = 20.964 * deg,
          .height = 0.402,
          .mask = 5.0 * deg,
          .horizon = { { .azimuth = 0.0, .elevation = 0.1 }, { .azimuth = pi, .elevation = 0.2 } } } );
    u.stations.push_back(
        { .name = "tranquillity", .body = { .name = "Moon" }, .axes = { .name = "me" }, .latitude = 0.01 } );
    u.stations.push_back( { .name = "olympus", .body = { .name = "Mars" }, .axes = { .name = "mars_fixed" } } );

    const auto s = universe_station( u, "kiruna" );
    INFO( ( s ? std::string{} : s.error().message ) );
    REQUIRE( s );
    CHECK( s->name == "kiruna" );
    CHECK( s->place.latitude == 67.857 * deg );
    CHECK( s->place.longitude == 20.964 * deg );
    CHECK( s->place.height == 0.402 );
    CHECK( s->mask == 5.0 * deg );
    REQUIRE( s->horizon.size() == 2 );
    CHECK( s->horizon[1].azimuth == pi );
    CHECK( s->horizon[1].elevation == 0.2 );
    // On the Earth's own shape the station is where a passes file's station of the same place is, to the bit.
    const Station written{ .name = "kiruna", .place = s->place, .mask = s->mask };
    CHECK( detail::passes_impl::site_of( *s ).position == detail::passes_impl::site_of( written ).position );
    // The ellipsoid is the body's shape: on a sphere of the equatorial radius the same latitude is 19 km farther out.
    u.bodies[0].shape = dynamics::ShapeDescription{ .equatorial_radius = 6378.137, .flattening = 0.0 };
    const auto round = universe_station( u, "kiruna" );
    REQUIRE( round );
    const Vec3d on_sphere = detail::passes_impl::site_of( *round ).position;
    CHECK( std::fabs( on_sphere.norm() - 6378.539 ) < 1e-9 );
    CHECK( ( on_sphere - detail::passes_impl::site_of( *s ).position ).norm() > 15.0 );

    // The passes are a station's on the Earth; the names' errors say what there is.
    const auto lunar = universe_station( u, "tranquillity" );
    REQUIRE( !lunar );
    CHECK( lunar.error().message.contains( "Moon" ) );
    CHECK( lunar.error().path == "stations.tranquillity" );
    const auto unresolved = universe_station( u, "olympus" );
    REQUIRE( !unresolved );
    CHECK( unresolved.error().message.contains( "resolved" ) );
    const auto nowhere = universe_station( u, "kirunna" );
    REQUIRE( !nowhere );
    CHECK( nowhere.error().message.contains( "did you mean 'kiruna'" ) );
}

} // namespace lunorbit_unity_id
