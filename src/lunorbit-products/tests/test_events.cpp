// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Orbit events against an independent computation (spec 0024 tests 1 to 4): the eclipses' contacts, the node
// crossings with their longitude, local solar time and beta angle, the orbits, and the ground points, on a two-body
// orbit the oracle knows in closed form (oracle/independent/gen_orbit_events_reference.py: the Sun from CSPICE, the
// frames from ERFA, the zeros from SciPy).
#include <cmath>
#include <cstddef>
#include <fstream>
#include <optional>
#include <sstream>
#include <string>
#include <string_view>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/products/host/events.hpp"
#include "lunorbit/time_frames/host/earth_orientation.hpp"
#include "lunorbit/time_frames/host/oem.hpp"
#include "lunorbit/time_frames/host/spk_kernels.hpp"

namespace lunorbit_unity_id
{

using namespace lunorbit;
using namespace lunorbit::products;
namespace tf = lunorbit::time_frames;

namespace
{

constexpr std::string_view data_dir = LUNORBIT_ORACLE_DATA_DIR;

struct EclipseReference
{
    double penumbra_start{ 0.0 }; // seconds from the orbit's start; NaN: none
    double umbra_start{ 0.0 };
    double umbra_end{ 0.0 };
    double penumbra_end{ 0.0 };
};

struct NodeReference
{
    double t{ 0.0 };
    int ascending{ 0 };
    double longitude{ 0.0 };
    double local_solar_time{ 0.0 };
    double beta{ 0.0 };
};

struct OrbitReference
{
    double start{ 0.0 };
    double end{ 0.0 };
    double period{ 0.0 };
    double eclipse{ 0.0 };
    double umbra{ 0.0 };
    double beta{ 0.0 };
};

struct PointReference
{
    double t{ 0.0 };
    double latitude{ 0.0 };
    double longitude{ 0.0 };
    double height{ 0.0 };
    double sun_fraction{ 0.0 };
};

struct References
{
    std::vector< EclipseReference > eclipses;
    std::vector< NodeReference > nodes;
    std::vector< OrbitReference > orbits;
    std::vector< PointReference > points;
};

References read_references()
{
    References out;
    std::ifstream in{ std::string{ data_dir } + "/orbit_events_reference.txt" };
    std::string line;
    const auto number = []( std::istringstream& s )
    {
        std::string word;
        s >> word;
        return word == "nan" ? std::nan( "" ) : std::stod( word );
    };
    while ( std::getline( in, line ) )
    {
        std::istringstream s{ line };
        std::string kind;
        s >> kind;
        if ( kind == "eclipse" )
        {
            EclipseReference e;
            e.penumbra_start = number( s );
            e.umbra_start = number( s );
            e.umbra_end = number( s );
            e.penumbra_end = number( s );
            out.eclipses.push_back( e );
        }
        else if ( kind == "node" )
        {
            NodeReference n;
            s >> n.t >> n.ascending >> n.longitude >> n.local_solar_time >> n.beta;
            out.nodes.push_back( n );
        }
        else if ( kind == "orbit" )
        {
            OrbitReference o;
            s >> o.start >> o.end >> o.period >> o.eclipse >> o.umbra >> o.beta;
            out.orbits.push_back( o );
        }
        else if ( kind == "point" )
        {
            PointReference p;
            s >> p.t >> p.latitude >> p.longitude >> p.height >> p.sun_fraction;
            out.points.push_back( p );
        }
    }
    return out;
}

Tdb day( double mjd )
{
    return Tdb::from_offset( Duration::from_seconds( static_cast< long long >( ( mjd - 51544.0 ) * 86400.0 ) ) );
}

// The orbit's start: 2026-01-10T00:00:00 TDB.
Tdb t0()
{
    return day( 61050.0 );
}

// The Earth orientation over 2026-01-09 to 2026-01-12 (TDB), from the 2026 excerpt of finals2000A.
const tf::EarthOrientation& table()
{
    static const tf::EarthOrientation t = []
    {
        const std::string d{ LUNORBIT_IERS_TABLES_DIR };
        const auto series = tf::read_cip_series( d + "/tab5.2a.txt", d + "/tab5.2b.txt", d + "/tab5.2d.txt" ).value();
        const auto eop = tf::read_finals2000a( LUNORBIT_EOP_2026_PATH ).value();
        return tf::build_earth_orientation( series, eop, tf::LeapSecondTable::iers(), day( 61049.0 ), day( 61052.0 ) )
            .value();
    }();
    return t;
}

const tf::SpkKernels& kernels()
{
    static const tf::SpkKernels k = []
    {
        tf::SpkKernels loaded;
        REQUIRE( loaded.load_file( LUNORBIT_DE432S_PATH ) );
        return loaded;
    }();
    return k;
}

const tf::Oem& oem()
{
    static const tf::Oem o = tf::read_oem( std::string{ data_dir } + "/orbit_events.oem" ).value();
    return o;
}

double seconds( const Tdb& t )
{
    return ( t - t0() ).to_seconds();
}

// A contact against its reference: both absent, or within `tolerance` seconds.
bool agrees( const std::optional< Tdb >& found, double reference, double tolerance )
{
    if ( std::isnan( reference ) )
    {
        return !found.has_value();
    }
    return found.has_value() && std::fabs( seconds( *found ) - reference ) < tolerance;
}

constexpr double contact_tolerance = 2e-3; // [s]: Brent's 1 ms and the oracle's

} // namespace

TEST_CASE(
    "Events: the eclipses' contacts against an independent computation (spec 0024 test 1)", "[products][events]" )
{
    const References refs = read_references();
    REQUIRE( refs.eclipses.size() == 5 );
    const auto orbit = Orbit::of( oem(), table().view() ).value();
    const auto events = find_orbit_events( orbit, kernels() );
    INFO( ( events ? std::string{} : events.error().message ) );
    REQUIRE( events );
    REQUIRE( events->eclipses.size() == refs.eclipses.size() );
    for ( std::size_t i = 0; i < refs.eclipses.size(); ++i )
    {
        const Eclipse& e = events->eclipses[i];
        const EclipseReference& r = refs.eclipses[i];
        INFO( "eclipse " << i );
        CHECK( agrees( e.penumbra_start, r.penumbra_start, contact_tolerance ) );
        CHECK( agrees( e.umbra_start, r.umbra_start, contact_tolerance ) );
        CHECK( agrees( e.umbra_end, r.umbra_end, contact_tolerance ) );
        CHECK( agrees( e.penumbra_end, r.penumbra_end, contact_tolerance ) );
        // An eclipse under way at an end is cut there and says so.
        CHECK( e.cut_start == std::isnan( r.penumbra_start ) );
        CHECK( e.cut_end == std::isnan( r.penumbra_end ) );
        CHECK( std::fabs( e.duration - ( seconds( e.end ) - seconds( e.start ) ) ) < 1e-9 );
        CHECK( e.umbra_duration > 0.0 );
        CHECK( e.umbra_duration < e.duration );
    }
    // The first is under way at the orbit's start, in the umbra; the last at its end.
    CHECK( seconds( events->eclipses.front().start ) == 0.0 );
    CHECK( std::fabs( events->eclipses.front().umbra_duration - refs.eclipses.front().umbra_end ) < contact_tolerance );
    CHECK( std::fabs( seconds( events->eclipses.back().end ) - 21600.0 ) < 1e-6 );
    // A whole one: about 35 minutes, all but 18 seconds of it in the umbra.
    const Eclipse& whole = events->eclipses[1];
    CHECK( std::fabs( whole.duration - ( refs.eclipses[1].penumbra_end - refs.eclipses[1].penumbra_start ) ) < 4e-3 );
    CHECK( std::fabs( whole.umbra_duration - ( refs.eclipses[1].umbra_end - refs.eclipses[1].umbra_start ) ) < 4e-3 );

    // A window inside an eclipse: one eclipse, cut at both ends, all of it in the umbra.
    const auto inside = find_orbit_events(
        orbit, kernels(),
        EventSettings{ .start = t0() + Duration::from_seconds( 5000 ), .end = t0() + Duration::from_seconds( 6000 ) } );
    REQUIRE( inside );
    REQUIRE( inside->eclipses.size() == 1 );
    CHECK( inside->eclipses[0].cut_start );
    CHECK( inside->eclipses[0].cut_end );
    CHECK( !inside->eclipses[0].penumbra_start );
    CHECK( std::fabs( inside->eclipses[0].duration - 1000.0 ) < 1e-9 );
    CHECK( std::fabs( inside->eclipses[0].umbra_duration - 1000.0 ) < 1e-9 );
}

TEST_CASE(
    "Events: node crossings, their longitude, local solar time and beta angle (spec 0024 test 2)",
    "[products][events]" )
{
    const References refs = read_references();
    REQUIRE( refs.nodes.size() == 7 );
    const auto orbit = Orbit::of( oem(), table().view() ).value();
    const auto events = find_orbit_events( orbit, kernels() ).value();
    REQUIRE( events.nodes.size() == refs.nodes.size() );
    for ( std::size_t i = 0; i < refs.nodes.size(); ++i )
    {
        const Node& n = events.nodes[i];
        const NodeReference& r = refs.nodes[i];
        INFO( "node " << i << ": " << seconds( n.epoch ) << " s against " << r.t );
        CHECK( std::fabs( seconds( n.epoch ) - r.t ) < contact_tolerance );
        CHECK( n.ascending == ( r.ascending == 1 ) );
        // The longitude moves by 7e-5 rad/s at a node: the epoch's millisecond is 1e-7 rad of it.
        CHECK( std::fabs( n.longitude - r.longitude ) < 2e-7 );
        CHECK( std::fabs( n.local_solar_time - r.local_solar_time ) < 1e-6 );
        CHECK( std::fabs( n.beta - r.beta ) < 1e-9 );
    }
}

TEST_CASE( "Events: the ground point and the Sun's fraction in view (spec 0024 test 3)", "[products][events]" )
{
    const References refs = read_references();
    REQUIRE( refs.points.size() > 30 );
    const auto orbit = Orbit::of( oem(), table().view() ).value();
    std::size_t partial = 0;
    for ( const PointReference& r : refs.points )
    {
        const auto p = ground_point( orbit, kernels(), 0, t0() + seconds_of( r.t ) );
        REQUIRE( p );
        INFO( "t = " << r.t );
        CHECK( std::fabs( p->latitude - r.latitude ) < 1e-9 );
        CHECK( std::fabs( p->longitude - r.longitude ) < 1e-9 );
        CHECK( std::fabs( p->height - r.height ) < 1e-6 );
        CHECK( std::fabs( p->sun_fraction - r.sun_fraction ) < 1e-7 );
        partial += r.sun_fraction > 0.01 && r.sun_fraction < 0.99 ? 1 : 0;
    }
    CHECK( partial >= 3 ); // points inside a penumbra are among them
    // The table: from the start every step, and at the end.
    const auto track = ground_track( orbit, kernels(), Duration::from_seconds( 600 ) ).value();
    REQUIRE( track.size() == 37 );
    CHECK( seconds( track.front().epoch ) == 0.0 );
    CHECK( seconds( track[1].epoch ) == 600.0 );
    CHECK( std::fabs( seconds( track.back().epoch ) - 21600.0 ) < 1e-6 );
}

TEST_CASE( "Events: orbits from ascending node to ascending node (spec 0024 test 4)", "[products][events]" )
{
    const References refs = read_references();
    REQUIRE( refs.orbits.size() == 2 );
    const auto orbit = Orbit::of( oem(), table().view() ).value();
    const auto events = find_orbit_events( orbit, kernels() ).value();
    REQUIRE( events.orbits.size() == refs.orbits.size() );
    for ( std::size_t i = 0; i < refs.orbits.size(); ++i )
    {
        const Revolution& o = events.orbits[i];
        const OrbitReference& r = refs.orbits[i];
        INFO( "orbit " << o.number );
        CHECK( o.number == static_cast< std::int32_t >( i ) + 1 );
        CHECK( std::fabs( seconds( o.start ) - r.start ) < contact_tolerance );
        CHECK( std::fabs( o.period - r.period ) < 2.0 * contact_tolerance );
        CHECK( std::fabs( o.eclipse - r.eclipse ) < 2.0 * contact_tolerance );
        CHECK( std::fabs( o.umbra - r.umbra ) < 2.0 * contact_tolerance );
        CHECK( std::fabs( o.sunlit_share - ( 1.0 - r.eclipse / r.period ) ) < 1e-6 );
        CHECK( std::fabs( o.beta - r.beta ) < 1e-9 );
    }
    // The nodes before the first ascending one lie in the orbit before the first; each ascending node begins one.
    CHECK( events.nodes[0].orbit == 0 );
    CHECK_FALSE( events.nodes[0].ascending );
    CHECK( events.nodes[1].orbit == 1 );
    CHECK( events.nodes[2].orbit == 1 );
    CHECK( events.nodes[3].orbit == 2 );
    // The count starts where the customer says.
    const auto numbered = find_orbit_events( orbit, kernels(), EventSettings{ .first_orbit = 4200 } ).value();
    CHECK( numbered.orbits[0].number == 4200 );
    CHECK( numbered.orbits[1].number == 4201 );
    CHECK( numbered.nodes[0].orbit == 4199 );
}

} // namespace lunorbit_unity_id
