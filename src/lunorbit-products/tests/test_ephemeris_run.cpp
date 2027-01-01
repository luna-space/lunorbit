// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// The files of an ephemeris converted and of its OPM (spec 0025 test 6): the description round trip and the
// committed schemas; the guide's OD run's ephemeris converted and its state written; failures by stage.
#include <cstddef>
#include <filesystem>
#include <format>
#include <fstream>
#include <iterator>
#include <random>
#include <string>
#include <string_view>
#include <utility>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/estimation/host/run.hpp"
#include "lunorbit/host/product_name.hpp"
#include "lunorbit/products/host/ephemeris_config.hpp"
#include "lunorbit/products/host/ephemeris_run.hpp"

namespace lunorbit_unity_id
{

using namespace lunorbit;
using namespace lunorbit::products;
namespace tf = lunorbit::time_frames;

namespace
{

std::string text_of( const std::filesystem::path& path )
{
    std::ifstream in{ path, std::ios::binary };
    return { std::istreambuf_iterator< char >{ in }, std::istreambuf_iterator< char >{} };
}

std::filesystem::path fresh_directory( std::string_view name )
{
    const auto dir = std::filesystem::temp_directory_path() /
                     std::format( "lunorbit_ephemeris_{}_{}", name, std::random_device{}() );
    std::filesystem::remove_all( dir );
    std::filesystem::create_directories( dir );
    return dir;
}

std::filesystem::path examples()
{
    return std::filesystem::path{ LUNORBIT_EXAMPLES_DIR };
}

// The guide's OD run into `directory`: its ephemeris (six hours of prediction from 12:00:00 UTC, a state a minute
// and a covariance every five, GCRF).
std::filesystem::path od_ephemeris( const std::filesystem::path& directory )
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
    return r->document.products.oem;
}

dynamics::EarthOrientationDescription earth_orientation()
{
    const std::filesystem::path tables{ LUNORBIT_IERS_TABLES_DIR };
    return { .precession_nutation = { tables / "tab5.2a.txt", tables / "tab5.2b.txt", tables / "tab5.2d.txt" },
             .eop = LUNORBIT_EOP_2026_PATH };
}

tf::Epoch< tf::TimeScale::GPS > gps( std::string_view text )
{
    return tf::parse_epoch< tf::TimeScale::GPS >( text ).value();
}

EphemerisDescription description( const std::filesystem::path& oem, const std::filesystem::path& directory )
{
    return EphemerisDescription{
        .name = "converted",
        .orbit = { .ephemeris = oem },
        .earth_orientation = earth_orientation(),
        .originator = "LUNA SPACE",
        .oem = ConvertedOemDescription{ .frame = "ITRF",
                                        .step = 30.0,
                                        .covariance = false,
                                        .window = PassesWindowDescription{ .start = gps( "2026-01-01T12:30:00 GPS" ),
                                                                           .end = gps( "2026-01-01T15:30:00 GPS" ) } },
        .opm =
            OpmDescription{ .epoch = gps( "2026-01-01T12:30:18 GPS" ), // 12:30:00 UTC
                            .gm = 398600.4415,
                            .spacecraft =
                                OpmSpacecraftDescription{ .mass = 100.0, .drag_area = 1e-6, .drag_coefficient = 2.2 } },
        .products = { .directory = directory }
    };
}

void write( const std::filesystem::path& file, const EphemerisDescription& d )
{
    std::ofstream out{ file };
    out << write_ephemeris( d );
}

} // namespace

TEST_CASE(
    "Ephemeris files: the description round trips; the committed schemas (spec 0025 test 6)", "[products][ephemeris]" )
{
    const EphemerisDescription d = description( "run.oem", "out" );
    const std::string text = write_ephemeris( d );
    INFO( text );
    const auto back = read_ephemeris( text );
    REQUIRE( back );
    CHECK( write_ephemeris( *back ) == text );
    CHECK( text.find( '{' ) == std::string::npos ); // block style only
    const auto typed = read_ephemeris( R"(schema_version: 1
orbit:
  ephemeris: inputs/ephemeris.oem
oem:
  frame: ITRF
  step: 5 min
opm:
  epoch: 2026-11-20T00:00:00 GPS
  gm: 398600.4415 km^3/s^2
  spacecraft:
    mass: 468 kg
    drag_area: 0.8 m^2
    drag_coefficient: 2.3
)" );
    INFO( ( typed ? std::string{} : typed.error().message ) );
    REQUIRE( typed );
    REQUIRE( typed->oem );
    const ConvertedOemDescription oem = typed->oem.value_or( ConvertedOemDescription{} );
    CHECK( oem.step == 300.0 );
    CHECK( oem.covariance );
    CHECK( oem.itrf_name == "ITRF2000" );
    REQUIRE( typed->opm );
    const OpmDescription opm = typed->opm.value_or( OpmDescription{} );
    CHECK( opm.frame.empty() );
    CHECK( opm.gm == 398600.4415 );
    REQUIRE( opm.spacecraft );
    const OpmSpacecraftDescription spacecraft = opm.spacecraft.value_or( OpmSpacecraftDescription{} );
    CHECK( spacecraft.mass == 468.0 );
    CHECK( std::fabs( spacecraft.drag_area - 0.8e-6 ) < 1e-20 );
    CHECK_FALSE( spacecraft.srp_coefficient );
    INFO(
        "regenerate: build/gcc/src/lunorbit-products/tests/lunorbit_print_products_schema ephemeris > "
        "schema/ephemeris.schema.json" );
    CHECK( ephemeris_schema() == text_of( LUNORBIT_EPHEMERIS_SCHEMA_PATH ) );
    CHECK( ephemeris_result_schema() == text_of( LUNORBIT_EPHEMERIS_RESULT_SCHEMA_PATH ) );
}

TEST_CASE( "Ephemeris: a run's OEM converted, its state as an OPM (spec 0025 test 6)", "[products][ephemeris]" )
{
    const auto dir = fresh_directory( "run" );
    const auto oem = od_ephemeris( dir );
    write( dir / "ephemeris.yaml", description( oem, dir / "products" ) );
    const auto ran = ephemeris_file_reporting( dir / "ephemeris.yaml" );
    INFO( ( ran ? std::string{} : ran.error().error.message ) );
    REQUIRE( ran );
    const EphemerisDocument& doc = ran->document;
    CHECK( doc.orbit.source == "ephemeris" );
    CHECK( doc.inputs.size() == 6 ); // the description, the ephemeris, the Earth orientation's four files
    REQUIRE( doc.oem );
    const ConvertedOemRecord converted = doc.oem.value_or( ConvertedOemRecord{} );
    CHECK( converted.frame == "ITRF2000" );
    CHECK( converted.step == 30.0 );
    CHECK( converted.segments == 1 );
    CHECK( converted.states == 360 ); // three hours from 12:29:42 UTC, on the half minutes of UTC
    CHECK( converted.covariances == 0 );
    CHECK( converted.start == "2026-01-01T12:30:00.000 UTC" );
    CHECK( converted.end == "2026-01-01T15:29:30.000 UTC" );
    REQUIRE( doc.opm );
    const OpmRecord state = doc.opm.value_or( OpmRecord{} );
    CHECK( state.epoch == "2026-01-01T12:30:00.000 UTC" );
    CHECK( state.frame == "GCRF" );
    CHECK( state.elements );
    CHECK( state.covariance ); // the ephemeris has one at that tag

    // The ephemeris written: read back, in the Earth-fixed frame, the originator given; against the run's own at
    // a tag they share, a low orbit's speed over the ground.
    const auto written = tf::read_oem( doc.products.oem );
    INFO( ( written ? std::string{} : written.error().message ) );
    REQUIRE( written );
    CHECK( written->header.originator == "LUNA SPACE" );
    REQUIRE( written->segments.size() == 1 );
    const tf::OemSegment& s = written->segments[0];
    CHECK( s.metadata.ref_frame == "ITRF2000" );
    CHECK( s.metadata.object_name == "EXAMPLE" );
    CHECK( s.states.size() == 360 );
    CHECK( s.covariances.empty() );
    const double speed = s.states[100].x.tail< 3 >().norm();
    CHECK( speed > 7.0 ); // slower than the inertial 7.67 km/s by the Earth's rotation under a prograde orbit
    CHECK( speed < 7.5 );
    CHECK( std::fabs( s.states[100].x.head< 3 >().norm() - 6778.0 ) < 30.0 );

    // The OPM: read back, with its elements and the spacecraft's parameters given.
    CHECK( text_of( doc.products.opm ).contains( std::format( "A state of an ephemeris, by {} ", product_name ) ) );
    const auto opm = parse_opm( text_of( doc.products.opm ) );
    INFO( ( opm ? std::string{} : opm.error().message ) );
    REQUIRE( opm );
    CHECK( opm->originator == "LUNA SPACE" );
    CHECK( opm->object_name == "EXAMPLE" );
    CHECK( opm->ref_frame == "GCRF" );
    REQUIRE( opm->keplerian );
    CHECK( std::fabs( opm->keplerian.value_or( OpmKeplerian{} ).inclination - 51.6 ) < 0.2 );
    CHECK( opm->spacecraft.mass == 100.0 );
    CHECK( std::fabs( opm->spacecraft.drag_area - 1.0 ) < 1e-12 );
    CHECK( opm->spacecraft.drag_coeff.value_or( 0.0 ) == 2.2 );
    CHECK( opm->covariance.has_value() == state.covariance );
    const auto back = read_ephemeris_result( text_of( doc.products.document ) );
    REQUIRE( back );
    CHECK( back->oem.value_or( ConvertedOemRecord{} ).states == 360 );

    // Two pieces of it joined (spec 0025 test 7): an hour each, the second from where the first ends.
    EphemerisDescription joined = description( {}, dir / "joined" );
    joined.orbit = ConversionOrbitDescription{ .ephemerides = { { .file = oem,
                                                                  .start = gps( "2026-01-01T12:30:00 GPS" ),
                                                                  .end = gps( "2026-01-01T13:30:00 GPS" ) },
                                                                { .file = oem,
                                                                  .start = gps( "2026-01-01T13:30:00 GPS" ),
                                                                  .end = gps( "2026-01-01T14:30:00 GPS" ) } } };
    joined.opm.reset();
    ConvertedOemDescription all = joined.oem.value_or( ConvertedOemDescription{} );
    all.window.reset();
    joined.oem = all;
    write( dir / "joined.yaml", joined );
    const auto pieces = ephemeris_file_reporting( dir / "joined.yaml" );
    INFO( ( pieces ? std::string{} : pieces.error().error.message ) );
    REQUIRE( pieces );
    CHECK( pieces->document.orbit.source == "ephemerides" );
    const ConvertedOemRecord two = pieces->document.oem.value_or( ConvertedOemRecord{} );
    CHECK( two.segments == 2 );
    CHECK( two.states == 240 ); // 12:30:00 to 13:29:30 UTC, then 13:30:00 to 14:29:30
    CHECK( two.start == "2026-01-01T12:30:00.000 UTC" );
    CHECK( two.end == "2026-01-01T14:29:30.000 UTC" );
    CHECK( tf::read_oem( pieces->document.products.oem ).value().segments.size() == 2 );

    // The OPM alone, in the ephemeris's frame: no Earth orientation needed, no OEM written.
    EphemerisDescription only = description( oem, dir / "only" );
    only.oem.reset();
    only.earth_orientation.reset();
    write( dir / "only.yaml", only );
    const auto alone = ephemeris_file_reporting( dir / "only.yaml" );
    INFO( ( alone ? std::string{} : alone.error().error.message ) );
    REQUIRE( alone );
    CHECK_FALSE( alone->document.oem );
    CHECK( alone->document.products.oem.empty() );
    CHECK( std::filesystem::exists( alone->document.products.opm ) );
}

TEST_CASE( "Ephemeris: an OPM with manoeuvres from the description (spec 0025 test 8)", "[products][ephemeris]" )
{
    const auto dir = fresh_directory( "manoeuvres" );
    const auto oem = od_ephemeris( dir );
    EphemerisDescription d = description( oem, dir / "products" );
    d.oem.reset();
    OpmDescription state = d.opm.value_or( OpmDescription{} );
    state.manoeuvres = { { .epoch = gps( "2026-01-01T13:00:18 GPS" ), .along_track = 1e-5, .delta_mass = -0.004 },
                         { .epoch = gps( "2026-01-01T14:30:18 GPS" ), .radial = -2e-6, .delta_mass = -0.001 } };
    state.comments = { "The manoeuvres are those planned after the state" };
    d.opm = state;
    // The description as a file: the manoeuvres with their units, read back the same.
    const std::string yaml = write_ephemeris( d );
    INFO( yaml );
    CHECK( yaml.contains( "  manoeuvres:\n    - epoch: 2026-01-01T13:00:18 GPS\n      along_track: 1e-05 km/s\n" ) );
    CHECK( config::same( read_ephemeris( yaml ).value(), d ) );
    write( dir / "ephemeris.yaml", d );
    const auto ran = ephemeris_file_reporting( dir / "ephemeris.yaml" );
    INFO( ( ran ? std::string{} : ran.error().error.message ) );
    REQUIRE( ran );
    REQUIRE( ran->document.opm );
    CHECK( ran->document.opm.value_or( OpmRecord{} ).manoeuvres == 2 );
    const std::string text = text_of( ran->document.products.opm );
    CHECK( text.contains( "COMMENT The manoeuvres are those planned after the state\n" ) );
    CHECK( text.contains( "MAN_EPOCH_IGNITION = 2026-01-01T13:00:00.000000\n" ) ); // UTC, as the ephemeris
    const auto opm = parse_opm( text );
    INFO( ( opm ? std::string{} : opm.error().message ) );
    REQUIRE( opm );
    REQUIRE( opm->manoeuvres.size() == 2 );
    CHECK( opm->manoeuvres[0].delta_mass == -0.004 );
    CHECK( opm->manoeuvres[0].delta_v[1] == 1e-5 );
    CHECK( opm->manoeuvres[1].delta_v[0] == -2e-6 );
    CHECK( opm->spacecraft.mass == 100.0 );

    // Refused at the description: a manoeuvre without its mass change, epochs out of order, no mass.
    const auto refused = [&]( const OpmDescription& changed )
    {
        d.opm = changed;
        write( dir / "ephemeris.yaml", d );
        const auto r = ephemeris_file_reporting( dir / "ephemeris.yaml" );
        REQUIRE_FALSE( r );
        return std::pair{ r.error().stage, r.error().error.path };
    };
    OpmDescription unknown = state;
    unknown.manoeuvres[1].delta_mass = 0.0;
    CHECK(
        refused( unknown ) == std::pair{ EphemerisStage::Description, std::string{ "opm.manoeuvres[1].delta_mass" } } );
    OpmDescription disordered = state;
    disordered.manoeuvres[1].epoch = state.manoeuvres[0].epoch;
    CHECK(
        refused( disordered ) == std::pair{ EphemerisStage::Description, std::string{ "opm.manoeuvres[1].epoch" } } );
    OpmDescription massless = state;
    massless.spacecraft.reset();
    CHECK( refused( massless ) == std::pair{ EphemerisStage::Description, std::string{ "opm.spacecraft.mass" } } );
}

TEST_CASE(
    "Ephemeris: a failure names its stage and leaves the error document (spec 0025 test 6)", "[products][ephemeris]" )
{
    const auto dir = fresh_directory( "failures" );
    const auto oem = od_ephemeris( dir );
    const auto refused = [&]( const EphemerisDescription& d )
    {
        write( dir / "ephemeris.yaml", d );
        const auto r = ephemeris_file_reporting( dir / "ephemeris.yaml" );
        REQUIRE_FALSE( r );
        CHECK( estimation::read_error( text_of( dir / "error.json" ) ).value().stage == to_string( r.error().stage ) );
        return std::pair{ r.error().stage, r.error().error.path };
    };
    EphemerisDescription d = description( dir / "missing.oem", dir );
    CHECK( refused( d ) == std::pair{ EphemerisStage::Orbit, std::string{ "orbit.ephemeris" } } );
    d.orbit.ephemeris = oem;
    d.oem.reset();
    d.opm.reset();
    CHECK( refused( d ) == std::pair{ EphemerisStage::Description, std::string{} } );
    // One ephemeris or several, not both and not neither; an OPM is of one; the pieces in time order.
    d = description( oem, dir );
    d.orbit.ephemerides = { { .file = oem } };
    CHECK( refused( d ) == std::pair{ EphemerisStage::Description, std::string{ "orbit" } } );
    d.orbit.ephemeris.clear();
    CHECK( refused( d ) == std::pair{ EphemerisStage::Description, std::string{ "opm" } } );
    d.opm.reset();
    d.orbit.ephemerides = { { .file = oem }, { .file = dir / "missing.oem" } };
    CHECK( refused( d ) == std::pair{ EphemerisStage::Orbit, std::string{ "orbit.ephemerides[1].file" } } );
    d.orbit.ephemerides = { { .file = oem }, { .file = oem } };
    CHECK( refused( d ) == std::pair{ EphemerisStage::Conversion, std::string{ "oem" } } );
    d.orbit.ephemerides = {
        { .file = oem, .start = gps( "2026-01-01T14:00:00 GPS" ), .end = gps( "2026-01-01T13:00:00 GPS" ) }
    };
    CHECK( refused( d ) == std::pair{ EphemerisStage::Description, std::string{ "orbit.ephemerides[0]" } } );
    d = description( oem, dir );
    ConvertedOemDescription written = d.oem.value_or( ConvertedOemDescription{} );
    OpmDescription state = d.opm.value_or( OpmDescription{} );
    written.frame = "TEME";
    d.oem = written;
    CHECK( refused( d ) == std::pair{ EphemerisStage::Description, std::string{ "oem.frame" } } );
    written.frame = "ITRF";
    written.step = 0.5;
    d.oem = written;
    CHECK( refused( d ) == std::pair{ EphemerisStage::Description, std::string{ "oem.step" } } );
    written.step = 30.0;
    d.oem = written;
    d.earth_orientation.reset();
    CHECK( refused( d ) == std::pair{ EphemerisStage::Description, std::string{ "earth_orientation" } } );
    d.earth_orientation = earth_orientation();
    state.epoch = gps( "2026-01-03T00:00:00 GPS" );
    d.opm = state;
    CHECK( refused( d ) == std::pair{ EphemerisStage::Conversion, std::string{ "opm" } } );
    state.epoch = gps( "2026-01-01T12:30:18 GPS" );
    d.opm = state;
    written.window =
        PassesWindowDescription{ .start = gps( "2026-01-02T00:00:00 GPS" ), .end = gps( "2026-01-02T01:00:00 GPS" ) };
    d.oem = written;
    CHECK( refused( d ) == std::pair{ EphemerisStage::Conversion, std::string{ "oem" } } );
}

} // namespace lunorbit_unity_id
