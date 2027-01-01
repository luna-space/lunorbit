// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// The events' files (spec 0024 test 5): the description round trip and the committed schemas; the events of the
// guide's OD run's prediction from its OEM and continued, the ground track's table; failures by stage.
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <format>
#include <fstream>
#include <iterator>
#include <random>
#include <sstream>
#include <string>
#include <string_view>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/estimation/host/run.hpp"
#include "lunorbit/products/host/events_config.hpp"
#include "lunorbit/products/host/events_run.hpp"

namespace lunorbit_unity_id
{

using namespace lunorbit;
using namespace lunorbit::products;

namespace
{

std::string text_of( const std::filesystem::path& path )
{
    std::ifstream in{ path, std::ios::binary };
    return { std::istreambuf_iterator< char >{ in }, std::istreambuf_iterator< char >{} };
}

std::filesystem::path fresh_directory( std::string_view name )
{
    const auto dir =
        std::filesystem::temp_directory_path() / std::format( "lunorbit_events_{}_{}", name, std::random_device{}() );
    std::filesystem::remove_all( dir );
    std::filesystem::create_directories( dir );
    return dir;
}

std::filesystem::path examples()
{
    return std::filesystem::path{ LUNORBIT_EXAMPLES_DIR };
}

// The guide's OD run into `directory`: its result document (six hours of prediction from 12:00 GPS).
std::filesystem::path od_result( const std::filesystem::path& directory )
{
    auto d = estimation::read_run( text_of( examples() / "leo_od.yaml" ), "leo_od.yaml" ).value();
    d.model = examples() / d.model;
    for ( auto& f : d.fixes.files )
    {
        f = examples() / f;
    }
    d.products.directory = directory / "od";
    const auto r = estimation::run( d );
    REQUIRE( r );
    return r->document.products.result;
}

// The guide's model without its span, as a file in `directory` (a continued prediction sets the span).
std::filesystem::path spanless_model( const std::filesystem::path& directory )
{
    std::string text = text_of( examples() / "leo_empirical.yaml" );
    const auto span = text.find( "  span:\n" );
    REQUIRE( span != std::string::npos );
    text.erase( span, text.find( "  forces:" ) - span );
    const std::string root = ( examples() / ".." ).lexically_normal().string();
    for ( std::size_t at = text.find( "../oracle/" ); at != std::string::npos; at = text.find( "../oracle/", at ) )
    {
        text.replace( at, 3, root );
    }
    const auto file = directory / "model.yaml";
    std::ofstream{ file } << text;
    return file;
}

dynamics::EarthOrientationDescription earth_orientation()
{
    const std::filesystem::path tables{ LUNORBIT_IERS_TABLES_DIR };
    return { .precession_nutation = { tables / "tab5.2a.txt", tables / "tab5.2b.txt", tables / "tab5.2d.txt" },
             .eop = LUNORBIT_EOP_2026_PATH };
}

EventsDescription from_ephemeris( const std::filesystem::path& oem, const std::filesystem::path& directory )
{
    return EventsDescription{ .name = "from-ephemeris",
                              .orbit = { .ephemeris = oem },
                              .ephemerides = { LUNORBIT_DE432S_PATH },
                              .earth_orientation = earth_orientation(),
                              .ground_track = GroundTrackDescription{ .step = 300.0 },
                              .products = { .directory = directory } };
}

void write( const std::filesystem::path& file, const EventsDescription& d )
{
    std::ofstream out{ file };
    out << write_events( d );
}

} // namespace

TEST_CASE( "Events files: the description round trips; the committed schemas (spec 0024 test 5)", "[products][events]" )
{
    const EventsDescription d = from_ephemeris( "run.oem", "out" );
    const std::string text = write_events( d );
    INFO( text );
    const auto back = read_events( text );
    REQUIRE( back );
    CHECK( write_events( *back ) == text );
    CHECK( text.find( '{' ) == std::string::npos ); // block style only
    const auto typed = read_events( R"(schema_version: 1
orbit:
  previous: inputs/previous/result.json
  model: model.yaml
  duration: 3 d
step: 20 s
first_orbit: 4200
ground_track:
  step: 2 min
)" );
    REQUIRE( typed );
    CHECK( typed->orbit.duration == 3.0 * 86400.0 );
    CHECK( typed->step == 20.0 );
    CHECK( typed->first_orbit == 4200 );
    CHECK( typed->ground_track.value_or( GroundTrackDescription{} ).step == 120.0 );
    INFO(
        "regenerate: build/gcc/src/lunorbit-products/tests/lunorbit_print_products_schema events > "
        "schema/events.schema.json" );
    CHECK( events_schema() == text_of( LUNORBIT_EVENTS_SCHEMA_PATH ) );
    CHECK( events_result_schema() == text_of( LUNORBIT_EVENTS_RESULT_SCHEMA_PATH ) );
}

TEST_CASE( "Events: from a run's OEM, and its prediction continued (spec 0024 test 5)", "[products][events]" )
{
    const auto dir = fresh_directory( "run" );
    const auto result = od_result( dir );
    const auto run = estimation::read_result( text_of( result ) ).value();

    // From the run's OEM: six hours of prediction.
    write( dir / "ephemeris.yaml", from_ephemeris( run.products.oem, dir / "ephemeris" ) );
    const auto ephemeris = events_file_reporting( dir / "ephemeris.yaml" );
    INFO( ( ephemeris ? std::string{} : ephemeris.error().error.message ) );
    REQUIRE( ephemeris );
    const EventsDocument& a = ephemeris->document;
    CHECK( a.orbit.source == "ephemeris" );
    // Six hours of a low orbit: about four revolutions, an eclipse in each (inclined 51.6 degrees).
    CHECK( a.nodes.size() >= 7 );
    CHECK( a.eclipses.size() >= 3 );
    CHECK( a.orbits.size() >= 2 );
    for ( const RevolutionRecord& o : a.orbits )
    {
        CHECK( o.period > 5000.0 );
        CHECK( o.period < 6500.0 );
        CHECK( o.eclipse > 0.0 );
        CHECK( o.umbra <= o.eclipse );
        CHECK( std::fabs( o.sunlit_share - ( 1.0 - o.eclipse / o.period ) ) < 1e-12 );
    }
    for ( std::size_t i = 0; i + 1 < a.nodes.size(); ++i )
    {
        CHECK( a.nodes[i].ascending != a.nodes[i + 1].ascending ); // they alternate
        CHECK( a.nodes[i].epoch < a.nodes[i + 1].epoch );
    }
    // The ground track's table: its header, a row every five minutes and at the end, within the orbit's latitudes.
    std::istringstream table{ text_of( a.products.ground_track ) };
    std::string line;
    std::getline( table, line );
    CHECK( line == "epoch,latitude_deg,longitude_deg,height_km,sun_fraction" );
    int rows = 0;
    while ( std::getline( table, line ) )
    {
        std::istringstream row{ line };
        std::string epoch;
        std::string latitude;
        std::getline( row, epoch, ',' );
        std::getline( row, latitude, ',' );
        CHECK( std::fabs( std::stod( latitude ) ) < 52.0 );
        ++rows;
    }
    CHECK( rows == a.ground_points );
    CHECK( rows >= 72 );
    const auto back = read_events_result( text_of( a.products.events ) );
    REQUIRE( back );
    CHECK( back->eclipses.size() == a.eclipses.size() );

    // The prediction continued for a day: the Sun's file named, since the guide's model has none.
    EventsDescription p = from_ephemeris( {}, dir / "prediction" );
    p.orbit = PassesOrbitDescription{ .previous = result, .model = spanless_model( dir ), .duration = 86400.0 };
    write( dir / "prediction.yaml", p );
    const auto predicted = events_file_reporting( dir / "prediction.yaml" );
    INFO( ( predicted ? std::string{} : predicted.error().error.message ) );
    REQUIRE( predicted );
    const EventsDocument& b = predicted->document;
    CHECK( b.orbit.source == "prediction" );
    CHECK( b.orbit.position_sigma_end.value_or( 0.0 ) > 0.0 );
    REQUIRE( std::filesystem::exists( b.products.oem ) );
    CHECK( b.nodes.size() > 3 * a.nodes.size() );
    // The same events over the hours they share (the continued orbit starts at the run's first whole minute).
    std::size_t same = 0;
    for ( const NodeRecord& n : a.nodes )
    {
        for ( const NodeRecord& m : b.nodes )
        {
            if ( m.epoch.substr( 0, 21 ) == n.epoch.substr( 0, 21 ) ) // to the tenth of a second
            {
                CHECK( m.ascending == n.ascending );
                CHECK( std::fabs( m.longitude - n.longitude ) < 1e-6 );
                ++same;
            }
        }
    }
    CHECK( same + 1 >= a.nodes.size() );
    // Without the Sun's file the model must have one.
    p.ephemerides.clear();
    write( dir / "prediction.yaml", p );
    const auto sunless = events_file_reporting( dir / "prediction.yaml" );
    REQUIRE_FALSE( sunless );
    CHECK( sunless.error().error.path == "ephemerides" );
}

TEST_CASE( "Events: a failure names its stage and leaves the error document (spec 0024 test 5)", "[products][events]" )
{
    const auto dir = fresh_directory( "failures" );
    EventsDescription d = from_ephemeris( dir / "missing.oem", dir );
    const auto refused = [&]( const EventsDescription& description )
    {
        write( dir / "events.yaml", description );
        const auto r = events_file_reporting( dir / "events.yaml" );
        REQUIRE_FALSE( r );
        CHECK( estimation::read_error( text_of( dir / "error.json" ) ).value().stage == to_string( r.error().stage ) );
        return std::pair{ r.error().stage, r.error().error.path };
    };
    CHECK( refused( d ) == std::pair{ EventsStage::Orbit, std::string{ "orbit.ephemeris" } } );
    d.step = 0.0;
    CHECK( refused( d ) == std::pair{ EventsStage::Description, std::string{ "step" } } );
    d.step = 10.0;
    d.ephemerides.clear();
    CHECK( refused( d ) == std::pair{ EventsStage::Description, std::string{ "ephemerides" } } );
    d.ephemerides = { LUNORBIT_DE432S_PATH };
    d.earth_orientation.reset();
    CHECK( refused( d ) == std::pair{ EventsStage::Description, std::string{ "earth_orientation" } } );
    d.earth_orientation = earth_orientation();
    d.orbit = PassesOrbitDescription{ .ephemeris = dir / "a.oem", .previous = dir / "result.json" };
    CHECK( refused( d ) == std::pair{ EventsStage::Description, std::string{ "orbit" } } );
    d.orbit = PassesOrbitDescription{ .previous = dir / "result.json", .model = dir / "model.yaml", .duration = 8e5 };
    CHECK( refused( d ) == std::pair{ EventsStage::Description, std::string{ "orbit.duration" } } );
    d.orbit.duration = 86400.0;
    CHECK( refused( d ) == std::pair{ EventsStage::Orbit, std::string{ "orbit.previous" } } );
}

} // namespace lunorbit_unity_id
