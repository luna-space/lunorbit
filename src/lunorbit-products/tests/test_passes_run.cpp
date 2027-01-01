// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// The passes' files (spec 0022 tests 8 and 11; increment 3's pointing table): the description round trip and the
// committed schemas; passes from the guide's OD run's OEM and from its prediction continued for a day, which must
// equal the run's own prediction where they overlap; the pointing table; failures by stage with the error document.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <format>
#include <fstream>
#include <iterator>
#include <numbers>
#include <random>
#include <sstream>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include "lunorbit/estimation/host/run.hpp"
#include "lunorbit/products/host/passes_run.hpp"
#include "lunorbit/time_frames/host/epoch_text.hpp"
#include "lunorbit/time_frames/host/oem.hpp"

namespace lunorbit_unity_id
{

using namespace lunorbit;
using namespace lunorbit::products;
namespace tf = lunorbit::time_frames;
using Catch::Matchers::ContainsSubstring;

namespace
{

constexpr double deg = std::numbers::pi / 180.0;

std::string text_of( const std::filesystem::path& path )
{
    std::ifstream in{ path, std::ios::binary };
    return { std::istreambuf_iterator< char >{ in }, std::istreambuf_iterator< char >{} };
}

std::filesystem::path fresh_directory( std::string_view name )
{
    const auto dir =
        std::filesystem::temp_directory_path() / std::format( "lunorbit_passes_{}_{}", name, std::random_device{}() );
    std::filesystem::remove_all( dir );
    std::filesystem::create_directories( dir );
    return dir;
}

std::filesystem::path examples()
{
    return std::filesystem::path{ LUNORBIT_EXAMPLES_DIR };
}

// The guide's OD run into `directory`: 12 hours of fixes, 6 hours of prediction; its result document.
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
    INFO( ( r ? std::string{} : std::format( "{}", r.error() ) ) );
    REQUIRE( r );
    return r->document.products.result;
}

dynamics::EarthOrientationDescription earth_orientation()
{
    const std::filesystem::path tables{ LUNORBIT_IERS_TABLES_DIR };
    return { .precession_nutation = { tables / "tab5.2a.txt", tables / "tab5.2b.txt", tables / "tab5.2d.txt" },
             .eop = LUNORBIT_EOP_2026_PATH };
}

// Two stations the guide's orbit (inclined 51.6 degrees) passes over in its six hours of prediction: one with a
// downlink frequency, one with a horizon.
std::vector< StationDescription > stations()
{
    return { StationDescription{ .name = "MALARGUE",
                                 .latitude = -35.776 * deg,
                                 .longitude = -69.398 * deg,
                                 .height = 1.55,
                                 .mask = 5.0 * deg,
                                 .downlink_frequency = 2.2e9 },
             StationDescription{ .name = "HARTEBEESTHOEK",
                                 .latitude = -25.89 * deg,
                                 .longitude = 27.69 * deg,
                                 .height = 1.4,
                                 .horizon = { { .azimuth = 0.0, .elevation = 5.0 * deg },
                                              { .azimuth = 180.0 * deg, .elevation = 8.0 * deg } } } };
}

PassesDescription from_ephemeris( const std::filesystem::path& oem, const std::filesystem::path& directory )
{
    return PassesDescription{ .name = "from-ephemeris",
                              .orbit = { .ephemeris = oem },
                              .earth_orientation = earth_orientation(),
                              .stations = stations(),
                              .pointing = PointingDescription{ .step = 30.0 },
                              .products = { .directory = directory } };
}

// The guide's model without its span (a day), as operational models are: a run sets the span from its own times.
// Its data paths, relative to examples/, made absolute.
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

void write( const std::filesystem::path& file, const PassesDescription& d )
{
    std::ofstream out{ file };
    out << write_passes( d );
}

double seconds_between( std::string_view a, std::string_view b )
{
    const auto parse = []( std::string_view text )
    { return tf::parse_time_tag( text.substr( 0, text.size() - 4 ) ).value(); }; // without " UTC"
    return std::fabs(
        ( tf::oem_epoch( parse( a ), "UTC" ).value() - tf::oem_epoch( parse( b ), "UTC" ).value() ).to_seconds() );
}

// The largest position difference [km] of `ours` from `theirs` at their time tags, and how many were compared.
std::pair< double, std::size_t > largest_difference( const tf::Oem& theirs, const tf::Oem& ours )
{
    double worst = 0.0;
    std::size_t compared = 0;
    for ( const tf::OemSegment& s : theirs.segments )
    {
        for ( const tf::OemState& x : s.states )
        {
            const auto t = tf::oem_epoch( x.epoch, s.metadata.time_system ).value();
            for ( const tf::OemSegment& o : ours.segments )
            {
                const auto y = tf::interpolate( o, tf::oem_time_tag( t, o.metadata.time_system ).value() );
                if ( y )
                {
                    worst = std::max( worst, ( y->head< 3 >() - x.x.head< 3 >() ).norm() );
                    ++compared;
                    break;
                }
            }
        }
    }
    return { worst, compared };
}

// Every whole pass of `a` is in `b` with the same AOS, TCA and LOS to 1 ms.
void check_same_passes( const PassesDocument& a, const PassesDocument& b )
{
    for ( std::size_t i = 0; i < a.stations.size(); ++i )
    {
        for ( const PassRecord& x : a.stations[i].passes )
        {
            if ( x.cut_start || x.cut_end )
            {
                continue;
            }
            const auto& theirs = b.stations[i].passes;
            const auto y = std::ranges::find_if(
                theirs,
                [&]( const PassRecord& p ) { return !p.aos.empty() && seconds_between( x.aos, p.aos ) < 1.0; } );
            REQUIRE( y != theirs.end() );
            CHECK( seconds_between( x.aos, y->aos ) < 1e-3 );
            CHECK( seconds_between( x.los, y->los ) < 1e-3 );
            CHECK( seconds_between( x.tca, y->tca ) < 1e-3 );
        }
    }
}

} // namespace

TEST_CASE( "Passes files: the description round trips; the committed schemas (spec 0022 test 8)", "[products][files]" )
{
    PassesDescription d = from_ephemeris( "run/orbit.oem", "out" );
    d.light_time = "receive";
    d.window =
        PassesWindowDescription{ .start = tf::parse_epoch< tf::TimeScale::GPS >( "2026-01-01T12:00:00 GPS" ).value(),
                                 .end = tf::parse_epoch< tf::TimeScale::GPS >( "2026-01-01T18:00:00 GPS" ).value() };
    const std::string text = write_passes( d );
    const auto back = read_passes( text, "passes.yaml" );
    INFO( text );
    REQUIRE( back );
    CHECK( write_passes( *back ) == text );
    REQUIRE( back->stations.size() == 2 );
    CHECK( back->stations[0].downlink_frequency == 2.2e9 );
    CHECK( back->stations[1].horizon.size() == 2 );
    // Units as people write them.
    const auto typed = read_passes( R"(schema_version: 1
orbit:
  ephemeris: orbit.oem
stations:
- name: KIRUNA
  latitude: 67.857 deg
  longitude: 20.964 deg
  height: 402 m
  mask: 5 deg
  downlink_frequency: 2.2 GHz
step: 10 s
)" );
    REQUIRE( typed );
    CHECK( std::fabs( typed->stations[0].height - 0.402 ) < 1e-15 );
    CHECK( typed->stations[0].downlink_frequency == 2.2e9 );
    INFO(
        "regenerate: build/gcc/src/lunorbit-products/tests/lunorbit_print_products_schema passes > "
        "schema/passes.schema.json" );
    CHECK( passes_schema() == text_of( LUNORBIT_PASSES_SCHEMA_PATH ) );
    CHECK( passes_result_schema() == text_of( LUNORBIT_PASSES_RESULT_SCHEMA_PATH ) );
}

TEST_CASE(
    "Passes: from a run's OEM, and its prediction continued for a week (spec 0022 tests 8, 11)", "[products][files]" )
{
    const auto dir = fresh_directory( "run" );
    const auto result = od_result( dir );
    const auto run = estimation::read_result( text_of( result ) ).value();
    const std::filesystem::path run_oem = run.products.oem;

    // From the run's OEM: six hours of prediction.
    write( dir / "ephemeris.yaml", from_ephemeris( run_oem, dir / "ephemeris" ) );
    const auto ephemeris = passes_file_reporting( dir / "ephemeris.yaml" );
    INFO( ( ephemeris ? std::string{} : ephemeris.error().error.message ) );
    REQUIRE( ephemeris );
    const PassesDocument& a = ephemeris->document;
    CHECK( a.orbit.source == "ephemeris" );
    REQUIRE( a.stations.size() == 2 );
    REQUIRE_FALSE( a.stations[0].passes.empty() );
    for ( const StationPassesRecord& s : a.stations )
    {
        for ( const PassRecord& p : s.passes )
        {
            CHECK( p.max_elevation > 5.0 * deg );
            CHECK( p.duration > 0.0 );
            CHECK( p.cut_start == p.aos.empty() );
            CHECK( p.cut_end == p.los.empty() );
        }
    }
    CHECK( a.inputs.size() >= 5 ); // the passes file, the OEM, the three tables, the EOP
    const auto back = read_passes_result( text_of( a.products.passes ) );
    REQUIRE( back );
    CHECK( back->stations[0].passes.size() == a.stations[0].passes.size() );

    // The prediction continued: the longest, seven days, with the model's Earth orientation.
    PassesDescription p = from_ephemeris( {}, dir / "prediction" );
    p.orbit = PassesOrbitDescription{ .previous = result, .model = spanless_model( dir ), .duration = 7 * 86400.0 };
    p.earth_orientation.reset();
    write( dir / "prediction.yaml", p );
    const auto predicted = passes_file_reporting( dir / "prediction.yaml" );
    INFO( ( predicted ? std::string{} : predicted.error().error.message ) );
    REQUIRE( predicted );
    const PassesDocument& b = predicted->document;
    CHECK( b.orbit.source == "prediction" );
    REQUIRE( b.orbit.position_sigma_end );
    CHECK( b.orbit.position_sigma_end.value_or( 0.0 ) > 0.0 );
    REQUIRE( std::filesystem::exists( b.products.oem ) );

    // Test 11: the week's orbit equals the run's prediction where both reach, at the run's time tags.
    const auto [worst, compared] =
        largest_difference( tf::read_oem( run_oem ).value(), tf::read_oem( b.products.oem ).value() );
    INFO( "worst position difference " << worst << " km over " << compared << " states" );
    CHECK( compared > 300 );
    CHECK( worst < 1e-6 );
    // The passes of the shared hours are the same.
    check_same_passes( a, b );
    CHECK( b.stations[0].passes.size() > a.stations[0].passes.size() );
}

TEST_CASE( "Pointing: the table through each pass, the Doppler's sign (spec 0022 increment 3)", "[products][files]" )
{
    const auto dir = fresh_directory( "pointing" );
    const auto result = od_result( dir );
    const auto run = estimation::read_result( text_of( result ) ).value();
    write( dir / "passes.yaml", from_ephemeris( run.products.oem, dir / "out" ) );
    const auto ran = passes_file_reporting( dir / "passes.yaml" );
    REQUIRE( ran );
    const PassesDocument& doc = ran->document;
    std::istringstream table{ text_of( doc.products.pointing ) };
    std::string line;
    std::getline( table, line );
    CHECK( line == "station,epoch,azimuth_deg,elevation_deg,range_km,range_rate_km_s,light_time_s,doppler_hz" );
    std::size_t malargue = 0;
    std::size_t hartebeesthoek = 0;
    while ( std::getline( table, line ) )
    {
        std::vector< std::string > cells;
        std::istringstream row{ line };
        for ( std::string cell; std::getline( row, cell, ',' ); )
        {
            cells.push_back( cell );
        }
        if ( line.ends_with( ',' ) )
        {
            cells.emplace_back();
        }
        REQUIRE( cells.size() == 8 );
        const double rate = std::stod( cells[5] );
        if ( cells[0] == "MALARGUE" )
        {
            ++malargue;
            const double doppler = std::stod( cells[7] );
            CHECK( ( doppler > 0.0 ) == ( rate < 0.0 ) ); // approaching: higher received frequency
        }
        else
        {
            ++hartebeesthoek;
            CHECK( cells[7].empty() ); // no downlink frequency given
        }
        CHECK( std::stod( cells[3] ) >= 4.999 ); // at or above the mask
    }
    CHECK( malargue > 10 );
    CHECK( hartebeesthoek > 10 );
    // The first row of Malargue's first pass is its start.
    REQUIRE_FALSE( doc.stations[0].passes.empty() );
    const PassRecord& first = doc.stations[0].passes.front();
    CHECK_THAT( text_of( doc.products.pointing ), ContainsSubstring( "MALARGUE," + first.start + "," ) );
}

TEST_CASE( "Passes: a failure names its stage and leaves the error document (spec 0022 test 8)", "[products][files]" )
{
    const auto dir = fresh_directory( "failures" );
    PassesDescription d = from_ephemeris( dir / "missing.oem", dir );
    d.light_time = "sideways";
    write( dir / "passes.yaml", d );
    auto ran = passes_file_reporting( dir / "passes.yaml" );
    REQUIRE_FALSE( ran );
    CHECK( ran.error().stage == PassesStage::Description );
    CHECK( ran.error().error.path == "light_time" );
    const auto error = estimation::read_error( text_of( dir / "error.json" ) );
    REQUIRE( error );
    CHECK( error->stage == "description" );
    // More than a week of prediction.
    d.light_time = "none";
    d.orbit =
        PassesOrbitDescription{ .previous = dir / "result.json", .model = dir / "model.yaml", .duration = 8 * 86400.0 };
    write( dir / "passes.yaml", d );
    ran = passes_file_reporting( dir / "passes.yaml" );
    REQUIRE_FALSE( ran );
    CHECK( ran.error().stage == PassesStage::Description );
    CHECK( ran.error().error.path == "orbit.duration" );
    // An ephemeris that does not exist.
    d.orbit = PassesOrbitDescription{ .ephemeris = dir / "missing.oem" };
    write( dir / "passes.yaml", d );
    ran = passes_file_reporting( dir / "passes.yaml" );
    REQUIRE_FALSE( ran );
    CHECK( ran.error().stage == PassesStage::Orbit );
    CHECK_THAT( ran.error().error.path, ContainsSubstring( "orbit.ephemeris" ) );
    // Two stations of one name.
    d.stations[1].name = d.stations[0].name;
    write( dir / "passes.yaml", d );
    ran = passes_file_reporting( dir / "passes.yaml" );
    REQUIRE_FALSE( ran );
    CHECK( ran.error().error.path == "stations[1].name" );
}

TEST_CASE( "A continued prediction starts with the document's mass (spec 0019 test 18)", "[products][files]" )
{
    using detail::passes_run_impl::mass_at;
    using detail::passes_run_impl::settings_of;
    const Tdb burn = tf::parse_epoch< tf::TimeScale::TDB >( "2026-01-01T06:00:00 TDB" ).value();
    const Tdb planned = burn + tf::Duration::from_hours( 8 );
    // A run's document with a burn of its arc that spent 20 of 100 kg and one planned in its prediction.
    estimation::RunDocument run;
    run.manoeuvres = { { .epoch = burn,
                         .delta_v = { 0.0, 2e-4, 0.0 },
                         .sigma = { 1e-7, 1e-7, 1e-7 },
                         .significance = { 0.0, 2000.0, 0.0 },
                         .estimated = true,
                         .delta_mass = -20.0,
                         .mass = 80.0 },
                       { .epoch = planned,
                         .delta_v = { 0.0, 1e-5, 0.0 },
                         .sigma = { 0.0, 1e-6, 0.0 },
                         .significance = { 0.0, 0.0, 0.0 },
                         .estimated = false,
                         .planned = true,
                         .delta_mass = -8.0,
                         .mass = 72.0 } };
    run.prediction = estimation::PredictionRecord{ .from = burn + tf::Duration::from_hours( 6 ),
                                                   .to = burn + tf::Duration::from_hours( 30 ) };
    // The mass after the last burn up to the start; before any burn, the model's (0).
    CHECK( mass_at( run, burn - tf::Duration::from_hours( 1 ) ) == 0.0 );
    CHECK( mass_at( run, burn + tf::Duration::from_hours( 7 ) ) == 80.0 );
    CHECK( mass_at( run, planned ) == 72.0 );
    CHECK( mass_at( run, planned + tf::Duration::from_hours( 1 ) ) == 72.0 );
    // The planned burn after the start is applied with the mass change recorded; one before it is not applied again.
    const auto from_arc =
        settings_of( run, burn + tf::Duration::from_hours( 7 ), burn + tf::Duration::from_hours( 30 ) );
    REQUIRE( from_arc.manoeuvres.size() == 1 );
    CHECK( from_arc.manoeuvres[0].epoch == planned );
    CHECK( from_arc.manoeuvres[0].delta_mass == -8.0 );
    CHECK( from_arc.manoeuvres[0].specific_impulse == 0.0 );
    const auto later =
        settings_of( run, planned + tf::Duration::from_hours( 1 ), burn + tf::Duration::from_hours( 30 ) );
    CHECK( later.manoeuvres.empty() );
    // A document without masses (a run that models no mass change, or of an earlier version): the model's mass.
    for ( auto& m : run.manoeuvres )
    {
        m.mass = 0.0;
        m.delta_mass = 0.0;
    }
    CHECK( mass_at( run, planned ) == 0.0 );
    CHECK( !settings_of( run, burn, planned + tf::Duration::from_hours( 1 ) ).manoeuvres[0].changes_mass() );
}

} // namespace lunorbit_unity_id
