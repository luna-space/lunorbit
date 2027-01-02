// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Tracking from ground stations (spec 0043): the measurements against an independent computation in mpmath with ERFA's
// Earth orientation (test 1, oracle/independent/gen_tracking_reference.py), their partials against central differences
// of the whole measurement (test 2), the simulator.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <map>
#include <numbers>
#include <sstream>
#include <string>
#include <string_view>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/elements.hpp"
#include "lunorbit/dynamics/host/orbit_forms.hpp"
#include "lunorbit/estimation/host/tracking.hpp"
#include "lunorbit/estimation/host/troposphere.hpp"
#include "lunorbit/time_frames/host/earth_orientation.hpp"

namespace lunorbit_unity_id
{

using namespace lunorbit;
using namespace lunorbit::estimation;
namespace tf = lunorbit::time_frames;

namespace
{

constexpr double tracked_gm = 398600.4418; // [km^3/s^2], the reference's

// An orbit of Kepler's: its elements at the reference's epoch.
struct KeplerOrbit
{
    Vec6d elements{ Vec6d::Zero() }; // a, e, i, node, argument of perigee, mean anomaly

    [[nodiscard]] Vec6d state( double dt ) const
    {
        const double a = elements[0];
        const double e = elements[1];
        const double m = elements[5] + std::sqrt( tracked_gm / ( a * a * a ) ) * dt;
        const double nu = dynamics::anomaly( m, e, dynamics::Anomaly::Mean, dynamics::Anomaly::True ).value();
        return dynamics::keplerian_state< double >( a, e, elements[2], elements[3], elements[4], nu, tracked_gm );
    }
};

Tdb tracked_epoch( double seconds ) // from 2000-01-01T00:00:00 TDB
{
    return Tdb::from_offset( tf::Duration::nearest( seconds ).value() );
}

constexpr double tracked_start = ( 61050.0 - 51544.0 ) * 86400.0; // 2026-01-10T00:00:00 TDB

StateAt states_of( const KeplerOrbit& orbit )
{
    return [orbit]( const Tdb& t ) -> std::expected< Vec6d, Error >
    { return orbit.state( ( t - tracked_epoch( tracked_start ) ).to_seconds() ); };
}

struct TrackingReference
{
    TrackingMeasurement m;
    std::string orbit;
};

struct TrackingReferences
{
    std::vector< TrackingStation > stations;
    std::map< std::string, KeplerOrbit > orbits;
    std::vector< TrackingReference > rows;
};

const TrackingReferences& references()
{
    static const TrackingReferences out = []
    {
        TrackingReferences r;
        std::map< std::string, std::size_t > index;
        std::ifstream in{ std::string{ LUNORBIT_ORACLE_DATA_DIR } + "/tracking_reference.txt" };
        std::string line;
        while ( std::getline( in, line ) )
        {
            std::istringstream s{ line };
            std::string kind;
            std::string name;
            s >> kind >> name;
            if ( kind == "station" )
            {
                tf::Geodetic< double > place;
                s >> place.latitude >> place.longitude >> place.height;
                index[name] = r.stations.size();
                r.stations.push_back( tracking_station( name, place ) );
                continue;
            }
            if ( kind == "orbit" )
            {
                Vec6d& el = r.orbits[name].elements;
                s >> el[0] >> el[1] >> el[2] >> el[3] >> el[4] >> el[5];
                continue;
            }
            std::string receiver;
            std::string sender;
            double t = 0.0;
            TrackingReference row{ .m = {}, .orbit = name };
            s >> receiver >> sender >> t >> row.m.count >> row.m.value;
            row.m.epoch = tracked_epoch( t );
            row.m.station = index.at( receiver );
            row.m.sigma = 1.0;
            row.m.kind = *std::ranges::find_if(
                tracking_kinds, [&]( TrackingKind k ) { return tracking_kind_name( k ) == kind; } );
            if ( sender != "-" )
            {
                row.m.uplink = index.at( sender );
            }
            r.rows.push_back( row );
        }
        return r;
    }();
    return out;
}

// The Earth orientation over 2026-01-09 to 2026-01-12 (TDB), from the 2026 excerpt of finals2000A.
const tf::EarthOrientation& tracked_earth()
{
    static const tf::EarthOrientation t = []
    {
        const std::string d{ LUNORBIT_IERS_TABLES_DIR };
        const auto series = tf::read_cip_series( d + "/tab5.2a.txt", d + "/tab5.2b.txt", d + "/tab5.2d.txt" ).value();
        const auto eop = tf::read_finals2000a( LUNORBIT_EOP_2026_PATH ).value();
        return tf::build_earth_orientation(
                   series, eop, tf::LeapSecondTable::iers(), tracked_epoch( tracked_start - 86400.0 ),
                   tracked_epoch( tracked_start + 2.0 * 86400.0 ) )
            .value();
    }();
    return t;
}

Tracking one_measurement( const TrackingMeasurement& m )
{
    return { .stations = references().stations, .measurements = { m } };
}

} // namespace

TEST_CASE( "tracking: range, range rate and angles against an independent light time", "[estimation][tracking]" )
{
    REQUIRE( references().rows.size() == 84 );
    std::map< std::string, double > worst;
    for ( const TrackingReference& r : references().rows )
    {
        const auto h = tracking_value(
            one_measurement( r.m ), 0, tracked_earth().view(), states_of( references().orbits.at( r.orbit ) ) );
        REQUIRE( h );
        double& w = worst[std::string{ tracking_kind_name( r.m.kind ) } + ( r.m.count > 0.0 ? ".count" : "" )];
        w = std::max( w, std::fabs( tracking_residual( r.m.kind, r.m.value, h->value ) ) );
    }
    for ( const auto& [name, w] : worst )
    {
        UNSCOPED_INFO( name << " " << w );
    }
    // The Earth orientation's table is the limit: 2e-11 rad of its matrix (spec 0011 test 5), 0.1 mm of a station.
    CHECK( worst.at( "range" ) < 1e-7 ); // km
    CHECK( worst.at( "range_one_way" ) < 1e-7 );
    CHECK( worst.at( "range_rate.count" ) < 1e-10 ); // km/s
    CHECK( worst.at( "range_rate" ) < 1e-10 );
    CHECK( worst.at( "azimuth" ) < 4e-11 ); // rad
    CHECK( worst.at( "elevation" ) < 4e-11 );
}

namespace
{

// The state's change `size` of component i where the signal met the spacecraft at `met`, as an orbit beside the first
// for the milliseconds about it: a position's change held, a velocity's with the way it makes. Elsewhere the orbit
// itself, so that a count's two places move one at a time.
StateAt moved_orbit( const StateAt& at, const Tdb& met, int i, double size )
{
    return [=]( const Tdb& e ) -> std::expected< Vec6d, Error >
    {
        Vec6d x = at( e ).value();
        const double dt = ( e - met ).to_seconds();
        if ( std::fabs( dt ) < 1.0 )
        {
            x[i] += size;
            if ( i >= 3 )
            {
                x[i - 3] += size * dt;
            }
        }
        return x;
    };
}

} // namespace

TEST_CASE( "tracking: the partials against central differences of the whole measurement", "[estimation][tracking]" )
{
    for ( std::size_t row = 0; row < 2 * references().rows.size(); ++row )
    {
        // Each without the air, then through it.
        const TrackingReference& r = references().rows[row / 2];
        Tracking t = one_measurement( r.m );
        t.troposphere = row % 2 == 1;
        const StateAt at = states_of( references().orbits.at( r.orbit ) );
        const auto view = tracked_earth().view();
        const auto h = tracking_value( t, 0, view, at ).value();
        REQUIRE( h.count == ( r.m.count > 0.0 ? 2U : 1U ) );
        for ( std::size_t p = 0; p < h.count; ++p )
        {
            const auto& place = h.places[p];
            for ( int i = 0; i < 6; ++i )
            {
                const double step = i < 3 ? 0.01 : 1e-5; // 10 m, 1 cm/s
                const double more = tracking_value( t, 0, view, moved_orbit( at, place.epoch, i, step ) ).value().value;
                const double less =
                    tracking_value( t, 0, view, moved_orbit( at, place.epoch, i, -step ) ).value().value;
                const double central = tracking_residual( r.m.kind, more, less ) / ( 2.0 * step );
                // A velocity's partial against the position's: what a second's worth of it is.
                const double scale = place.gradient.norm();
                INFO(
                    tracking_kind_name( r.m.kind )
                    << " " << r.orbit << " count " << r.m.count << " place " << p << " component " << i << ": "
                    << place.gradient[i] << " against " << central );
                CHECK( std::fabs( place.gradient[i] - central ) < 1e-5 * scale );
            }
        }
    }
}

TEST_CASE(
    "tracking: through the air, the delays of the ways and the bending of the direction", "[estimation][tracking]" )
{
    const auto view = tracked_earth().view();
    std::array< int, tracking_kinds.size() > seen{};
    for ( const auto& [name, orbit] : references().orbits )
    {
        const StateAt at = states_of( orbit );
        // A day, each minute a kind, the stations in turn.
        for ( int k = 0; k < 1440; ++k )
        {
            const double t = tracked_start + 60.0 * k;
            TrackingMeasurement m{ .epoch = tracked_epoch( t ),
                                   .station = static_cast< std::size_t >( k / 5 ) % references().stations.size(),
                                   .kind = tracking_kinds[static_cast< std::size_t >( k ) % tracking_kinds.size()],
                                   .sigma = 1.0 };
            const auto value = [&]( const TrackingMeasurement& of, bool troposphere )
            {
                Tracking one = one_measurement( of );
                one.troposphere = troposphere;
                return tracking_value( one, 0, view, at ).value();
            };
            const auto bare = value( m, false );
            if ( bare.elevation < 3.0 * std::numbers::pi / 180.0 )
            {
                continue;
            }
            ++seen[static_cast< std::size_t >( m.kind )];
            const auto through = value( m, true );
            CHECK( through.elevation == bare.elevation );
            const double added = tracking_residual( m.kind, through.value, bare.value );
            // The day of the year, within a day: the climate changes by 1e-4 in one.
            const tf::Geodetic< double > place = references().stations[m.station].place;
            const Air air = climate( place.latitude, place.height, 10.0 + 60.0 * k / 86400.0 );
            INFO( tracking_kind_name( m.kind ) << " " << name << " at " << bare.elevation << ": " << added );
            if ( m.kind == TrackingKind::Range || m.kind == TrackingKind::RangeOneWay )
            {
                // The ways down and up leave the station within milliseconds of each other: one elevation.
                const double delay = path_delay( air, std::sin( bare.elevation ) );
                CHECK( delay > 2e-3 );
                CHECK( std::fabs( added - delay ) < 3e-4 * delay );
            }
            else if ( m.kind == TrackingKind::RangeRate )
            {
                // The instant's rate is that of a short count about it.
                m.count = 0.2;
                m.epoch = tracked_epoch( t + 0.1 );
                const double about = value( m, true ).value - value( m, false ).value;
                CHECK( std::fabs( added - about ) < 1e-10 + 1e-3 * std::fabs( added ) );
            }
            else if ( m.kind == TrackingKind::Azimuth )
            {
                CHECK( added == 0.0 );
            }
            else
            {
                const double bend = refraction( air, bare.elevation );
                CHECK( std::fabs( added - bend ) < 3e-4 * std::fabs( bend ) );
            }
        }
    }
    CHECK( std::ranges::all_of( seen, []( int n ) { return n > 5; } ) );
}

TEST_CASE( "tracking: a campaign simulated is what the stations see, with the noise asked", "[estimation][tracking]" )
{
    const StateAt at = states_of( references().orbits.at( "leo" ) );
    auto stations = references().stations;
    stations[0].mask = 5.0 * std::numbers::pi / 180.0;
    // Malargue sees nothing below 30 degrees to its south (azimuths 90 to 270), 10 to its north.
    const double deg = std::numbers::pi / 180.0;
    stations[1].horizon = { { .azimuth = 89.0 * deg, .elevation = 10.0 * deg },
                            { .azimuth = 91.0 * deg, .elevation = 30.0 * deg },
                            { .azimuth = 269.0 * deg, .elevation = 30.0 * deg },
                            { .azimuth = 271.0 * deg, .elevation = 10.0 * deg } };
    std::vector< Tdb > epochs;
    for ( int k = 0; k <= 8640; ++k ) // a day every 10 s
    {
        epochs.push_back( tracked_epoch( tracked_start + 10.0 * k ) );
    }
    TrackingNoise noise{ .count = 5.0 };
    noise.sigma = { 0.005, 0.0, 1e-6, 1e-4, 1e-4 }; // no one-way range
    const auto campaign =
        simulate_tracking( stations, epochs, tracked_earth().view(), epochs[0], at, noise, 7 ).value();
    REQUIRE( campaign.measurements.size() > 1000 );
    REQUIRE_FALSE( tracking_problem( campaign ) );
    std::array< double, tracking_kinds.size() > squares{};
    std::array< std::size_t, tracking_kinds.size() > counts{};
    for ( std::size_t i = 0; i < campaign.measurements.size(); ++i )
    {
        const TrackingMeasurement& m = campaign.measurements[i];
        const auto h = tracking_value( campaign, i, tracked_earth().view(), at ).value();
        const auto kind = static_cast< std::size_t >( m.kind );
        const double e = tracking_residual( m.kind, m.value, h.value ) / m.sigma;
        squares[kind] += e * e;
        ++counts[kind];
        if ( m.station == 0 )
        {
            CHECK( h.elevation > 4.99 * deg );
        }
        if ( m.station == 1 )
        {
            CHECK( h.elevation > 9.99 * deg );
        }
        if ( m.kind == TrackingKind::Azimuth )
        {
            CHECK( ( m.value >= 0.0 && m.value < 2.0 * std::numbers::pi ) );
            if ( m.station == 1 && m.value > 95.0 * deg && m.value < 265.0 * deg )
            {
                CHECK( h.elevation > 29.9 * deg );
            }
        }
        CHECK( ( m.count == 5.0 ) == ( m.kind == TrackingKind::RangeRate ) );
    }
    CHECK( counts[static_cast< std::size_t >( TrackingKind::RangeOneWay )] == 0 );
    for ( const std::size_t k : { 0U, 2U, 3U, 4U } )
    {
        REQUIRE( counts[k] > 200 );
        CHECK( std::fabs( squares[k] / static_cast< double >( counts[k] ) - 1.0 ) < 0.2 );
    }
    // A count does not join two passes, and leaves the other kinds their epochs.
    const std::size_t ranges = counts[static_cast< std::size_t >( TrackingKind::Range )];
    for ( const double count : { 60.0, 5700.0 } )
    {
        noise.count = count;
        const auto counted = simulate_tracking( stations, epochs, tracked_earth().view(), epochs[0], at, noise, 7 );
        const auto of = [&]( TrackingKind kind )
        {
            return static_cast< std::size_t >(
                std::ranges::count( counted.value().measurements, kind, &TrackingMeasurement::kind ) );
        };
        CHECK( of( TrackingKind::Range ) == ranges );
        CHECK( of( TrackingKind::RangeRate ) < ( count > 1000.0 ? 1U : ranges ) );
        CHECK( ( of( TrackingKind::RangeRate ) > 0 ) == ( count < 1000.0 ) );
    }
    for ( const double count : { -1.0, std::nan( "" ), 1e9 } )
    {
        noise.count = count;
        const auto refused = simulate_tracking( stations, epochs, tracked_earth().view(), epochs[0], at, noise, 7 );
        CHECK( ( !refused && refused.error().message.contains( "a count of" ) ) );
    }
    noise.count = 5.0;
    // The same seed the same campaign, another seed another noise.
    const auto again = simulate_tracking( stations, epochs, tracked_earth().view(), epochs[0], at, noise, 7 ).value();
    const auto other = simulate_tracking( stations, epochs, tracked_earth().view(), epochs[0], at, noise, 8 ).value();
    REQUIRE( again.measurements.size() == campaign.measurements.size() );
    CHECK( again.measurements.back().value == campaign.measurements.back().value );
    CHECK( other.measurements.back().value != campaign.measurements.back().value );
}

TEST_CASE( "tracking: a campaign's faults are named", "[estimation][tracking]" )
{
    const TrackingMeasurement good{ .epoch = tracked_epoch( tracked_start + 900.0 ), .value = 1000.0, .sigma = 0.01 };
    CHECK_FALSE( tracking_problem( one_measurement( good ) ) );
    const auto message = []( TrackingMeasurement m )
    {
        const auto e = tracking_problem( one_measurement( m ) );
        return e ? e->message : std::string{};
    };
    TrackingMeasurement m = good;
    m.station = 9;
    CHECK( message( m ).contains( "station" ) );
    m = good;
    m.uplink = 3;
    CHECK( message( m ).contains( "station" ) );
    m = good;
    m.sigma = 0.0;
    CHECK( message( m ).contains( "sigma" ) );
    m = good;
    m.count = 10.0; // a range has none
    CHECK( message( m ).contains( "count" ) );
}

} // namespace lunorbit_unity_id
