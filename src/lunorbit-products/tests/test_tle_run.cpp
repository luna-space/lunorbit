// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// The TLE's files (spec 0023 tests 7, 8 and 10): the description round trip and the committed schemas; a TLE and an
// OMM fitted to the guide's OD run's prediction, their errors stated, the files read back; the same run's prediction
// continued for two days and fitted; failures by stage.
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <format>
#include <fstream>
#include <iterator>
#include <random>
#include <string>
#include <string_view>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include "lunorbit/estimation/host/run.hpp"
#include "lunorbit/host/product_name.hpp"
#include "lunorbit/products/host/omm.hpp"
#include "lunorbit/products/host/tle.hpp"
#include "lunorbit/products/host/tle_run.hpp"

namespace lunorbit_unity_id
{

using namespace lunorbit;
using namespace lunorbit::products;
using Catch::Matchers::ContainsSubstring;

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
        std::filesystem::temp_directory_path() / std::format( "lunorbit_tle_{}_{}", name, std::random_device{}() );
    std::filesystem::remove_all( dir );
    std::filesystem::create_directories( dir );
    return dir;
}

// The guide's OD run into `directory`: its result document.
std::filesystem::path od_result( const std::filesystem::path& directory )
{
    const std::filesystem::path examples{ LUNORBIT_EXAMPLES_DIR };
    auto d = estimation::read_run( text_of( examples / "leo_od.yaml" ), "leo_od.yaml" ).value();
    d.model = examples / d.model;
    for ( auto& f : d.fixes.files )
    {
        f = examples / f;
    }
    d.products.directory = directory / "od";
    const auto r = estimation::run( d );
    REQUIRE( r );
    return r->document.products.result;
}

// Its OEM: six hours of prediction from 12:00 GPS.
std::filesystem::path od_oem( const std::filesystem::path& directory )
{
    return estimation::read_result( text_of( od_result( directory ) ) ).value().products.oem;
}

// The guide's model without its span, as a file in `directory` (a continued prediction sets the span).
std::filesystem::path spanless_model( const std::filesystem::path& directory )
{
    const std::filesystem::path examples{ LUNORBIT_EXAMPLES_DIR };
    std::string text = text_of( examples / "leo_empirical.yaml" );
    const auto span = text.find( "  span:\n" );
    REQUIRE( span != std::string::npos );
    text.erase( span, text.find( "  forces:" ) - span );
    const std::string root = ( examples / ".." ).lexically_normal().string();
    for ( std::size_t at = text.find( "../oracle/" ); at != std::string::npos; at = text.find( "../oracle/", at ) )
    {
        text.replace( at, 3, root );
    }
    const auto file = directory / "model.yaml";
    std::ofstream{ file } << text;
    return file;
}

TleDescription description_of( const std::filesystem::path& oem, const std::filesystem::path& directory )
{
    const std::filesystem::path tables{ LUNORBIT_IERS_TABLES_DIR };
    return TleDescription{
        .name = "example",
        .orbit = { .ephemeris = oem },
        .earth_orientation = { .precession_nutation = { tables / "tab5.2a.txt", tables / "tab5.2b.txt",
                                                        tables / "tab5.2d.txt" },
                               .eop = LUNORBIT_EOP_2026_PATH },
        .object = { .name = "EXAMPLE", .norad_id = 99999, .international_designator = "2026-001A" },
        .products = { .directory = directory },
    };
}

void write( const std::filesystem::path& file, const TleDescription& d )
{
    std::ofstream out{ file };
    out << write_tle_description( d );
}

} // namespace

TEST_CASE( "TLE files: the description round trips; the committed schemas (spec 0023 test 8)", "[products][tle]" )
{
    TleDescription d = description_of( "run.oem", "out" );
    d.fit.bstar = "fixed";
    d.fit.bstar_value = 1e-4;
    d.fit.epoch = time_frames::parse_epoch< time_frames::TimeScale::GPS >( "2026-01-01T13:00:00 GPS" ).value();
    const std::string text = write_tle_description( d );
    const auto back = read_tle_description( text, "tle.yaml" );
    INFO( text );
    REQUIRE( back );
    CHECK( write_tle_description( *back ) == text );
    CHECK( back->object.international_designator == "2026-001A" );
    INFO(
        "regenerate: build/gcc/src/lunorbit-products/tests/lunorbit_print_products_schema tle > "
        "schema/tle.schema.json" );
    CHECK( tle_schema() == text_of( LUNORBIT_TLE_SCHEMA_PATH ) );
    CHECK( tle_result_schema() == text_of( LUNORBIT_TLE_RESULT_SCHEMA_PATH ) );
}

TEST_CASE(
    "TLE: fitted to the guide's OD run's prediction, the files written and read back (spec 0023 test 7)",
    "[products][tle]" )
{
    const auto dir = fresh_directory( "run" );
    const auto oem = od_oem( dir );
    write( dir / "tle.yaml", description_of( oem, dir / "out" ) );
    const auto ran = tle_file_reporting( dir / "tle.yaml" );
    INFO( ( ran ? std::string{} : ran.error().error.message ) );
    REQUIRE( ran );
    const TleDocument& doc = ran->document;
    INFO(
        std::format(
            "fitted rms {:.1f} m largest {:.1f} m; rounded rms {:.1f} m largest {:.1f} m; {} iterations",
            doc.fit.fitted.rms * 1e3, doc.fit.fitted.largest * 1e3, doc.fit.rounded.rms * 1e3,
            doc.fit.rounded.largest * 1e3, doc.fit.iterations ) );
    CHECK( doc.fit.converged );
    CHECK( doc.fit.samples > 300 );
    CHECK( doc.fit.fitted.rms < 1.0 ); // SGP4 against a precise six hours: well under a kilometre
    CHECK( doc.fit.rounded.rms < 1.0 );
    CHECK( doc.fit.rounded.rms >= doc.fit.fitted.rms - 1e-6 );
    REQUIRE( doc.tle.size() == 3 );
    CHECK( doc.tle[0] == "EXAMPLE" );
    CHECK( doc.tle[1].substr( 9, 8 ) == "26001A  " );
    // The TLE reads back to the document's elements as its columns round them; the OMM to them unrounded.
    const auto tle = parse_tle( doc.tle[1], doc.tle[2], doc.tle[0] ).value();
    CHECK( std::fabs( tle.inclination - doc.elements.inclination ) < 0.5e-4 + 1e-12 );
    CHECK( std::fabs( tle.mean_motion - doc.elements.mean_motion ) < 0.5e-8 + 1e-15 );
    CHECK( text_of( doc.products.omm ).contains( std::format( "SGP4 elements fitted by {} ", product_name ) ) );
    const auto omm = parse_omm( text_of( doc.products.omm ) ).value();
    CHECK( omm.tle.mean_motion == doc.elements.mean_motion );
    CHECK( omm.tle.inclination == doc.elements.inclination );
    CHECK( omm.object_id == "2026-001A" );
    CHECK( omm.tle.epoch_year == tle.epoch_year );
    CHECK( std::fabs( omm.tle.epoch_day - tle.epoch_day ) < 1e-11 );
    CHECK( text_of( doc.products.tle ) == doc.tle[0] + "\n" + doc.tle[1] + "\n" + doc.tle[2] + "\n" );
    const auto back = read_tle_result( text_of( doc.products.document ) );
    REQUIRE( back );
    CHECK( back->tle == doc.tle );
}

TEST_CASE( "TLE: fitted to a run's prediction continued for two days (spec 0023 test 10)", "[products][tle]" )
{
    const auto dir = fresh_directory( "continued" );
    const auto result = od_result( dir );
    const auto run = estimation::read_result( text_of( result ) ).value();
    TleDescription d = description_of( {}, dir / "out" );
    d.orbit = TleOrbitDescription{ .previous = result, .model = spanless_model( dir ) }; // two days when not given
    write( dir / "tle.yaml", d );
    const auto ran = tle_file_reporting( dir / "tle.yaml" );
    INFO( ( ran ? std::string{} : ran.error().error.message ) );
    REQUIRE( ran );
    const TleDocument& doc = ran->document;
    INFO(
        std::format(
            "{} to {}: {} samples, rms {:.1f} m, largest {:.1f} m, B* {:.3e}", doc.fit.start, doc.fit.end,
            doc.fit.samples, doc.fit.fitted.rms * 1e3, doc.fit.fitted.largest * 1e3, doc.elements.bstar ) );
    // The orbit is the run's prediction for two days from its start, written beside the elements, and all of it
    // is fitted, every minute.
    CHECK( doc.orbit.source == "prediction" );
    CHECK( doc.orbit.position_sigma_end.value_or( 0.0 ) > 0.0 );
    CHECK( doc.orbit.start == doc.fit.start );
    CHECK( doc.orbit.end == doc.fit.end );
    CHECK( doc.fit.start.substr( 0, 16 ) == "2026-01-01T12:00" ); // the first state after 12:00 GPS
    CHECK( doc.fit.end.substr( 0, 13 ) == "2026-01-03T11" );      // the last whole minute of the two days
    CHECK( doc.fit.samples >= 2880 );
    CHECK( doc.fit.samples <= 2882 );
    CHECK( doc.fit.converged );
    CHECK( doc.fit.fitted.rms < 2.0 );
    CHECK( doc.elements.bstar > 0.0 ); // a model SGP4 can follow (J2 and drag): the drag term is the drag's
    REQUIRE( std::filesystem::exists( doc.products.oem ) );
    CHECK( doc.products.oem.filename() == "orbit.oem" );
    // The continued orbit begins as the run's own prediction: the same states at the run's time tags.
    const auto own = time_frames::read_oem( run.products.oem ).value();
    const auto continued = time_frames::read_oem( doc.products.oem ).value();
    const auto& first = continued.segments.front().states.front();
    std::size_t compared = 0;
    double worst = 0.0;
    for ( const auto& theirs : own.segments.back().states )
    {
        for ( const auto& ours : continued.segments.front().states )
        {
            if ( ours.epoch == theirs.epoch )
            {
                worst = std::max( worst, ( ours.x.head< 3 >() - theirs.x.head< 3 >() ).norm() );
                ++compared;
                break;
            }
        }
    }
    INFO( "worst position difference " << worst << " km over " << compared << " states from " << first.x[0] );
    CHECK( compared > 300 );
    CHECK( worst < 1e-6 );
    // Fitted to the OEM it wrote, given as an ephemeris: the same elements.
    write( dir / "again.yaml", description_of( doc.products.oem, dir / "again" ) );
    const auto again = tle_file_reporting( dir / "again.yaml" );
    REQUIRE( again );
    CHECK( again->document.orbit.source == "ephemeris" );
    CHECK( again->document.products.oem.empty() );
    CHECK( again->document.tle == doc.tle );
    // The duration is a setting.
    d.orbit.duration = 86400.0;
    d.products.directory = dir / "day";
    write( dir / "day.yaml", d );
    const auto day = tle_file_reporting( dir / "day.yaml" );
    REQUIRE( day );
    CHECK( day->document.fit.end.substr( 0, 13 ) == "2026-01-02T11" );
}

TEST_CASE( "TLE: a failure names its stage and leaves the error document (spec 0023 test 8)", "[products][tle]" )
{
    const auto dir = fresh_directory( "failures" );
    TleDescription d = description_of( dir / "missing.oem", dir );
    d.fit.bstar = "sometimes";
    write( dir / "tle.yaml", d );
    auto ran = tle_file_reporting( dir / "tle.yaml" );
    REQUIRE_FALSE( ran );
    CHECK( ran.error().stage == TleStage::Description );
    CHECK( ran.error().error.path == "fit.bstar" );
    CHECK( estimation::read_error( text_of( dir / "error.json" ) ).value().stage == "description" );
    d.fit.bstar = "estimated";
    d.object.international_designator = "26-1A";
    write( dir / "tle.yaml", d );
    ran = tle_file_reporting( dir / "tle.yaml" );
    REQUIRE_FALSE( ran );
    CHECK( ran.error().error.path == "object.international_designator" );
    d.object.international_designator = "26001A"; // the TLE's own form is taken too
    write( dir / "tle.yaml", d );
    ran = tle_file_reporting( dir / "tle.yaml" );
    REQUIRE_FALSE( ran );
    CHECK( ran.error().stage == TleStage::Orbit );
    CHECK_THAT( ran.error().error.path, ContainsSubstring( "orbit.ephemeris" ) );
    // The orbit is an ephemeris or a run's prediction continued, with its model, for a week at most.
    const auto refused = [&]( const TleOrbitDescription& orbit )
    {
        d.orbit = orbit;
        write( dir / "tle.yaml", d );
        const auto r = tle_file_reporting( dir / "tle.yaml" );
        REQUIRE_FALSE( r );
        CHECK(
            r.error().stage == ( r.error().error.path == "orbit.previous" ? TleStage::Orbit : TleStage::Description ) );
        return r.error().error.path;
    };
    CHECK( refused( {} ) == "orbit" );
    CHECK( refused( { .ephemeris = dir / "a.oem", .previous = dir / "result.json" } ) == "orbit" );
    CHECK( refused( { .previous = dir / "result.json" } ) == "orbit.model" );
    CHECK(
        refused( { .previous = dir / "result.json", .model = dir / "model.yaml", .duration = 8 * 86400.0 } ) ==
        "orbit.duration" );
    CHECK( refused( { .previous = dir / "result.json", .model = dir / "model.yaml" } ) == "orbit.previous" );
}

} // namespace lunorbit_unity_id
