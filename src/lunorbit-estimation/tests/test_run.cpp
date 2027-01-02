// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// OD runs (spec 0018 tests 5 to 7, 9 and 17 to 19): the run description's round trips and the committed schemas,
// located errors, a run against the API it wraps, reproducibility, and failures with their stage and error document.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <format>
#include <fstream>
#include <functional>
#include <iterator>
#include <random>
#include <span>
#include <string>
#include <string_view>
#include <variant>
#include <vector>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include "lunorbit/dynamics/dop853.hpp"
#include "lunorbit/dynamics/empirical.hpp"
#include "lunorbit/dynamics/host/trajectory.hpp"
#include "lunorbit/estimation/host/fixes_file.hpp"
#include "lunorbit/estimation/host/od.hpp"
#include "lunorbit/estimation/host/prediction.hpp"
#include "lunorbit/estimation/host/products.hpp"
#include "lunorbit/estimation/host/run.hpp"
#include "lunorbit/estimation/host/run_config.hpp"
#include "lunorbit/host/config/codec.hpp"
#include "lunorbit/host/sha256.hpp"
#include "lunorbit/time_frames/host/epoch_text.hpp"
#include "lunorbit/time_frames/host/oem.hpp"

namespace lunorbit_unity_id
{

namespace
{

using namespace lunorbit::estimation;
using Catch::Matchers::ContainsSubstring;
using lunorbit::Vec6d;

Gps gps( std::string_view text )
{
    return lunorbit::time_frames::parse_epoch< lunorbit::time_frames::TimeScale::GPS >( text ).value();
}

std::string text_of( const std::filesystem::path& path )
{
    std::ifstream in{ path, std::ios::binary };
    return { std::istreambuf_iterator< char >{ in }, std::istreambuf_iterator< char >{} };
}

// A description with every field.
RunDescription full()
{
    RunDescription d;
    d.name = "full";
    d.model = "model.yaml";
    d.arc = { .start = gps( "2026-10-01T00:00:00 GPS" ), .end = gps( "2026-10-02T00:00:00 GPS" ) };
    d.segments = SegmentsDescription{ .length = 1800.0 };
    d.fixes = { .files = { "a.sp3", "b.sp3" },
                .satellite = "L47",
                .step = 10.0,
                .sigma_r = 1e-3,
                .sigma_v = 1e-6,
                .use_velocities = true };
    d.x0 = StateDescription{ .x = 6778.0, .y = 1.5, .z = -2.0, .vx = 0.1, .vy = 7.5, .vz = 0.0 };
    d.x0_sigma = StateDescription{ .x = 1.0, .y = 1.0, .z = 1.0, .vx = 1e-3, .vy = 1e-3, .vz = 1e-3 };
    d.estimated = { { .name = "Cd" }, { .name = "aT", .per_segment = true, .value = 1e-9, .sigma = 1e-10 } };
    d.antenna =
        AntennaDescription{ .radial = 0.0,
                            .along_track = 0.31e-3,
                            .cross_track = 0.0,
                            .estimated = "RN",
                            .sigma = RtnDescription{ .radial = 1e-3, .along_track = 0.0, .cross_track = 1e-3 } };
    d.settings = { .integrator = StormerCowellDescription{ .step = 30.0, .order = 12 },
                   .max_iterations = 8,
                   .epsilon = 0.05,
                   .edit = 3.0 };
    d.prediction = PredictionDescription{ .duration = 86400.0,
                                          .from = gps( "2026-10-01T23:00:00 GPS" ),
                                          .values = { { .name = "aT", .value = 0.0 } },
                                          .consider = { { .name = "Cd", .sigma = 0.3 } },
                                          .mean_over = 3600.0,
                                          .covariance_scale = 4.0 };
    d.products = { .directory = "products",
                   .result = "r.json",
                   .residuals = "",
                   .oem = OemDescription{ .file = "x.oem",
                                          .object_name = "X",
                                          .object_id = "2026-001A",
                                          .originator = "LUNORBIT",
                                          .time_system = "GPS",
                                          .step = 30.0,
                                          .covariance_every = 2,
                                          .frame = "ITRF",
                                          .covariance_frame = "REF_FRAME",
                                          .interpolation_degree = 5,
                                          .start = gps( "2026-10-01T23:00:00 GPS" ),
                                          .stop = gps( "2026-10-02T12:00:00 GPS" ),
                                          .comments = { "one", "two" } } };
    return d;
}

constexpr std::string_view minimal = R"(schema_version: 1
model: model.yaml
arc:
  start: 2026-10-01T00:00:00 GPS
  end: 2026-10-02T00:00:00 GPS
fixes:
  files:
    - fixes.csv
  sigma_r: 1 m
)";

std::string description_error( std::string_view yaml )
{
    const auto d = read_run( yaml, "run.yaml" );
    REQUIRE( !d.has_value() );
    return std::format( "{}", d.error() );
}

} // namespace

TEST_CASE( "Run description: round trips and the committed schemas (spec 0018 test 5)", "[estimation][run]" )
{
    const RunDescription d = full();
    const std::string yaml = write_run( d );
    CHECK( yaml.starts_with( "schema_version: 1\nname: full\nmodel: model.yaml\n" ) );
    CHECK( yaml.find( "  length: 1800 s\n" ) != std::string::npos ); // internal units
    CHECK( yaml.find( "    type: stormer_cowell\n" ) != std::string::npos );
    CHECK( yaml.find( "  along_track: 0.00031 km\n" ) != std::string::npos );
    CHECK( !yaml.contains( '{' ) ); // block style only
    const auto back = read_run( yaml, "run.yaml" );
    REQUIRE( back );
    CHECK( lunorbit::config::same( *back, d ) );
    CHECK( write_run( *back ) == yaml );
    const auto m = read_run( minimal, "run.yaml" );
    REQUIRE( m );
    CHECK( m->name.empty() );
    CHECK( !m->segments );
    CHECK( m->settings.max_iterations == 10 );
    CHECK( std::holds_alternative< Dop853Description >( m->settings.integrator ) );
    CHECK( m->products.result == "result.json" );
    // DOP853's largest step (spec 0042 section 4.13 (1)).
    const auto stepped = read_run(
        std::string{ minimal } + "settings:\n  integrator:\n    type: dop853\n    max_step: 1 min\n", "run.yaml" );
    REQUIRE( stepped );
    const auto options = lunorbit::estimation::detail::run_impl::integrator_of( stepped->settings.integrator );
    REQUIRE( std::holds_alternative< lunorbit::dynamics::Options >( options ) );
    CHECK( std::get< lunorbit::dynamics::Options >( options ).h_max == 60.0 );
    // Written in the internal units.
    std::string internal{ minimal };
    internal.replace( internal.find( "1 m" ), 3, "0.001 km" );
    CHECK( write_run( *m ) == internal );
    INFO(
        "regenerate: build/gcc/src/lunorbit-estimation/tests/lunorbit_print_run_schema run > schema/run.schema.json" );
    CHECK( text_of( LUNORBIT_RUN_SCHEMA_PATH ) == run_schema() );
    INFO(
        "regenerate: build/gcc/src/lunorbit-estimation/tests/lunorbit_print_run_schema result > "
        "schema/result.schema.json" );
    CHECK( text_of( LUNORBIT_RESULT_SCHEMA_PATH ) == result_schema() );
    INFO(
        "regenerate: build/gcc/src/lunorbit-estimation/tests/lunorbit_print_run_schema error > "
        "schema/error.schema.json" );
    CHECK( text_of( LUNORBIT_ERROR_SCHEMA_PATH ) == error_schema() );
    for ( const std::string_view key : { "model", "arc", "fixes", "estimated", "antenna", "prediction", "products" } )
    {
        CHECK( run_schema().find( std::format( "\"{}\": {{", key ) ) != std::string::npos );
    }
}

TEST_CASE( "Run description: errors with their positions (spec 0018 test 6)", "[estimation][run]" )
{
    CHECK_THAT(
        description_error( "schema_version: 2\nmodel: m.yaml\n" ),
        ContainsSubstring( "version '2' is not supported" ) );
    CHECK_THAT(
        description_error( std::string{ minimal } + "mdoel: x\n" ),
        ContainsSubstring( "run.yaml:10" ) && ContainsSubstring( "mdoel" ) );
    CHECK_THAT(
        description_error(
            "schema_version: 1\narc:\n  start: 2026-10-01T00:00:00 GPS\n  end: 2026-10-02T00:00:00 GPS\n" ),
        ContainsSubstring( "model" ) );
    CHECK_THAT(
        description_error( std::string{ minimal }.replace( std::string{ minimal }.find( "1 m" ), 3, "1" ) ),
        ContainsSubstring( "run.yaml:9" ) && ContainsSubstring( "unit" ) );
    CHECK_THAT(
        description_error( std::string{ minimal } + "settings:\n  integrator:\n    type: rk4\n" ),
        ContainsSubstring( "run.yaml:12" ) && ContainsSubstring( "rk4" ) );
    CHECK_THAT(
        description_error( std::string{ minimal } + "arc:\n  start: 2026-10-01T00:00:00 UTC\n" ),
        ContainsSubstring( "arc" ) );
    // Errors of run() itself carry the field's path; through run_file they are located in the file.
    const auto d = read_run( minimal ).value();
    const auto r = run( d, { .base_directory = "/nonexistent" } );
    REQUIRE( !r.has_value() );
    CHECK( r.error().path == "model" );
    CHECK_THAT( r.error().message, ContainsSubstring( "model.yaml" ) );
}

namespace
{

// A fresh directory under the system's temporary directory.
std::filesystem::path fresh_directory( std::string_view name )
{
    const auto dir =
        std::filesystem::temp_directory_path() / std::format( "lunorbit_{}_{}", name, std::random_device{}() );
    std::filesystem::remove_all( dir );
    return dir;
}

// The text without the lines that start with any of the prefixes.
std::string without_lines( std::string_view text, std::initializer_list< std::string_view > prefixes )
{
    std::string out;
    std::size_t first = 0;
    while ( first < text.size() )
    {
        const std::size_t end = std::min( text.find( '\n', first ), text.size() );
        const std::string_view line = text.substr( first, end - first );
        bool skip = false;
        for ( const auto p : prefixes )
        {
            skip = skip || line.contains( p );
        }
        if ( !skip )
        {
            out += line;
            out += '\n';
        }
        first = end + 1;
    }
    return out;
}

} // namespace

TEST_CASE( "Run: equals the API it wraps, and is reproducible (spec 0018 tests 7 and 9)", "[estimation][run]" )
{
    const std::filesystem::path file = std::filesystem::path{ LUNORBIT_EXAMPLES_DIR } / "leo_od.yaml";
    const auto dir = fresh_directory( "run" );
    const auto r = run_file( file, dir );
    INFO( ( r ? "" : std::format( "{}", r.error() ) ) );
    REQUIRE( r );
    const RunDocument& doc = r->document;
    CHECK( doc.engine_version == LUNORBIT_VERSION );
    CHECK( doc.name == "leo_od" );
    CHECK( doc.arc.segments == 8 );
    CHECK( doc.fixes.count == 1439 );
    CHECK( doc.statistics.iterations == r->od->iterations );
    REQUIRE( doc.prediction.has_value() );
    CHECK( std::filesystem::exists( doc.products.result ) );
    CHECK( std::filesystem::exists( doc.products.residuals ) );
    CHECK( std::filesystem::exists( doc.products.oem ) );
    // The inputs: the run file, the model and its data, the fixes, with their checksums.
    REQUIRE( doc.inputs.size() == 7 );
    CHECK( doc.inputs[0].role == "run" );
    CHECK( doc.inputs[1].role == "model" );
    CHECK( doc.inputs[6].role == "fixes" );
    for ( const auto& i : doc.inputs )
    {
        CHECK( i.sha256 == lunorbit::sha256_file( i.path ).value() );
    }
    // The same OD through the API: the fixes file, the arc, the segments, the initial state, the estimated parameters.
    const auto d = read_run( text_of( file ), file.string() ).value();
    const auto model = lunorbit::dynamics::load_model( file.parent_path() / d.model ).value();
    const Tdb t0 = tdb_of( d.arc.start );
    const Tdb t1 = tdb_of( d.arc.end );
    const auto fixes =
        fixes_within( read_fixes_csv( file.parent_path() / d.fixes.files[0], d.fixes.sigma_r, 0.0 ).value(), t0, t1 );
    const auto boundaries = segment_boundaries( t0, t1, lunorbit::time_frames::Duration::from_minutes( 90 ) );
    const OdProblem problem{ .model = &model,
                             .t0 = t0,
                             .t1 = t1,
                             .boundaries = boundaries,
                             .x0 = initial_state( model, fixes, t0 ).value(),
                             .estimated = d.estimated,
                             .fixes = fixes };
    const auto od = estimate( problem ).value();
    CHECK( od.q == r->od->q );
    CHECK( od.covariance == r->od->covariance );
    CHECK( od.edited == r->od->edited );
    CHECK( doc.estimate.q == std::vector< double >( od.q.begin(), od.q.end() ) );
    const auto prediction = predict(
                                model, od,
                                // The duration is counted in GPS time, the description's scale (spec 0018).
                                { .to = tdb_of( d.arc.end + lunorbit::time_frames::Duration::from_hours( 6 ) ),
                                  .values = { { "aR", 0.0 }, { "aT", 0.0 }, { "aN", 0.0 } },
                                  .consider = { { "Cd", 0.3 } } } )
                                .value();
    if ( !r->prediction.has_value() )
    {
        FAIL( "no prediction" );
        return;
    }
    const Prediction& run_prediction = *r->prediction;
    CHECK( prediction.state( prediction.to ).value() == run_prediction.state( run_prediction.to ).value() );
    const auto expected =
        oem_product(
            prediction,
            { .start = prediction.from, .stop = prediction.to, .object_name = "EXAMPLE", .originator = "LUNORBIT" } )
            .value();
    CHECK(
        without_lines( text_of( doc.products.oem ), { "CREATION_DATE" } ) ==
        without_lines( lunorbit::time_frames::format_oem( expected ).value(), { "CREATION_DATE" } ) );
    // The document read back is the one written.
    const std::string json = text_of( doc.products.result );
    const auto back = read_result( json, doc.products.result.string() );
    INFO( ( back ? "" : std::format( "{}", back.error() ) ) );
    REQUIRE( back );
    CHECK( write_result( *back ) == json );
    CHECK( back->estimate.covariance.size() == doc.estimate.covariance.size() );
    // So is one written before the engine's present name (ADR-0034).
    std::string former = json;
    const std::string_view key = "\"engine_version\"";
    former.replace( former.find( key ), key.size(), "\"ngfd_version\"" );
    const auto of_former = read_result( former );
    REQUIRE( of_former );
    CHECK( write_result( *of_former ) == json );
    // Reproducible: a second run gives the same products, apart from the timestamps and the wall time.
    const auto again = fresh_directory( "run_again" );
    const auto r2 = run_file( file, again );
    REQUIRE( r2 );
    CHECK(
        without_lines( json, { "\"created\"", "\"seconds\"", "\"result\"", "\"residuals\"", "\"oem\"" } ) ==
        without_lines(
            text_of( r2->document.products.result ),
            { "\"created\"", "\"seconds\"", "\"result\"", "\"residuals\"", "\"oem\"" } ) );
    CHECK( text_of( doc.products.residuals ) == text_of( r2->document.products.residuals ) );
    CHECK(
        without_lines( text_of( doc.products.oem ), { "CREATION_DATE" } ) ==
        without_lines( text_of( r2->document.products.oem ), { "CREATION_DATE" } ) );
    std::filesystem::remove_all( dir );
    std::filesystem::remove_all( again );
}

namespace
{

// The fixes file without the fixes in [ from, to ] seconds after its first fix, written into `directory`.
std::filesystem::path fixes_with_gap( const std::filesystem::path& directory, double from, double to )
{
    const auto all = read_fixes_csv( std::filesystem::path{ LUNORBIT_EXAMPLES_DIR } / "leo_fixes.csv", 2e-3 ).value();
    FixSet gap{ .sigma_r = all.sigma_r };
    for ( std::size_t i = 0; i < all.epochs.size(); ++i )
    {
        const double s = ( all.epochs[i] - all.epochs.front() ).to_seconds();
        if ( s < from || s > to )
        {
            gap.epochs.push_back( all.epochs[i] );
            gap.positions.push_back( all.positions[i] );
        }
    }
    const auto path = directory / "leo_gap.csv";
    REQUIRE( write_fixes_csv( path, gap ) );
    return path;
}

} // namespace

TEST_CASE( "Run: a chained pair, and gaps (spec 0018 tests 13 and 14)", "[estimation][run]" )
{
    const std::filesystem::path examples{ LUNORBIT_EXAMPLES_DIR };
    const auto base = read_run( text_of( examples / "leo_od.yaml" ), "leo_od.yaml" ).value();
    const auto dir = fresh_directory( "chain" );
    std::filesystem::create_directories( dir );
    // The first arc: 0 to 6 hours, Cd for the arc only, the OEM from an hour before its end, two hours of prediction.
    RunDescription first = base;
    first.name = "first";
    first.model = examples / "leo_empirical.yaml";
    first.fixes.files = { examples / "leo_fixes.csv" };
    first.arc.end = gps( "2026-01-01T06:00:00 GPS" );
    first.estimated = { { .name = "Cd" } };
    PredictionDescription prediction = first.prediction.value_or( PredictionDescription{} );
    prediction.duration = 7200.0;
    first.prediction = prediction;
    first.products.directory = dir / "first";
    OemDescription oem_description = first.products.oem.value_or( OemDescription{} );
    oem_description.start_before_end = 3600.0;
    first.products.oem = oem_description;
    const auto a = run( first );
    INFO( ( a ? "" : std::format( "{}", a.error() ) ) );
    REQUIRE( a );
    const auto oem = lunorbit::time_frames::read_oem( a->document.products.oem ).value();
    CHECK(
        oem.segments[0].metadata.start_time ==
        lunorbit::time_frames::parse_time_tag( "2026-01-01T04:59:00" ).value() ); // 05:00:00 GPS is 04:59:42 UTC
    // The second arc from an hour before the first's end, with the first's products.
    RunDescription second = first;
    second.name = "second";
    second.arc = { .start = gps( "2026-01-01T05:00:00 GPS" ), .end = gps( "2026-01-01T11:00:00 GPS" ) };
    second.estimated = { { .name = "Cd", .sigma = 1e-6 } };
    second.previous = PreviousDescription{
        .result = a->document.products.result, .x0 = true, .covariance = true, .parameters = { "Cd" }, .antenna = false
    };
    second.products.directory = dir / "second";
    const auto b = run( second );
    INFO( ( b ? "" : std::format( "{}", b.error() ) ) );
    REQUIRE( b );
    const RunDocument& doc = b->document;
    REQUIRE( doc.previous.has_value() );
    const PreviousRecord taken = doc.previous.value_or( PreviousRecord{} );
    CHECK( taken.x0 );
    CHECK( taken.covariance );
    CHECK( taken.parameters == std::vector< std::string >{ "Cd" } );
    CHECK( !taken.antenna );
    CHECK( doc.inputs[6].role == "previous" );
    CHECK( doc.inputs[7].role == "previous_oem" );
    // x0 from the OEM at t0; Cd from the first's estimate (held by its tight sigma).
    const Tdb t0 = tdb_of( second.arc.start );
    const auto& s = oem.segments[0];
    const Vec6d from_oem = lunorbit::time_frames::interpolate(
                               s, lunorbit::time_frames::oem_time_tag( t0, s.metadata.time_system ).value() )
                               .value();
    REQUIRE( doc.estimate.x0_initial.size() == 6 );
    for ( int i = 0; i < 6; ++i )
    {
        CHECK( doc.estimate.x0_initial[static_cast< std::size_t >( i )] == from_oem[i] );
    }
    const double cd_first = a->document.estimate.parameters[0].values[0];
    CHECK( std::abs( doc.estimate.parameters[0].values[0] - cd_first ) < 1e-5 );
    // The a priori covariance: the second's formal sigma of x0 is below that of the same run without it.
    RunDescription loose = second;
    PreviousDescription loose_previous = loose.previous.value_or( PreviousDescription{} );
    loose_previous.covariance = false;
    loose.previous = loose_previous;
    loose.products.directory = dir / "loose";
    const auto c = run( loose );
    REQUIRE( c );
    CHECK( doc.estimate.sigma[0] < c->document.estimate.sigma[0] );
    CHECK( !c->document.previous.value_or( PreviousRecord{} ).covariance );
    // Without the OEM covering t0: an error naming previous.
    RunDescription uncovered = first;
    uncovered.products.directory = dir / "uncovered";
    oem_description.start_before_end = 0.0;
    uncovered.products.oem = oem_description;
    const auto u = run( uncovered ).value();
    PreviousDescription uncovered_previous = second.previous.value_or( PreviousDescription{} );
    uncovered_previous.result = u.document.products.result;
    second.previous = uncovered_previous;
    const auto bad = run( second );
    REQUIRE( !bad.has_value() );
    CHECK( bad.error().path == "previous" );
    CHECK_THAT( bad.error().message, ContainsSubstring( "does not cover t0" ) );
    // Gaps: the fixes of the segment from 1.5 h to 3 h missing; min_fixes merges it into the one before it.
    RunDescription gap = first;
    gap.name = "gap";
    gap.fixes.files = { fixes_with_gap( dir, 5400.0, 10800.0 ) };
    gap.estimated = base.estimated;
    SegmentsDescription segments = gap.segments.value_or( SegmentsDescription{} );
    segments.min_fixes = 10;
    gap.segments = segments;
    gap.products.directory = dir / "gap";
    const auto g = run( gap );
    INFO( ( g ? "" : std::format( "{}", g.error() ) ) );
    REQUIRE( g );
    CHECK( g->document.arc.segments == 3 ); // 4 segments of 90 minutes, the one of 1.5 to 3 h merged
    CHECK( g->document.fixes.largest_gap >= 5400.0 );
    CHECK( g->document.fixes.largest_gap <= 5500.0 );
    CHECK( g->document.fixes.first == gps( "2026-01-01T00:00:00 GPS" ) );
    // A gap at the start: initial_state has no fixes near t0; a previous run whose OEM starts at its arc's start has
    // the state (the grid's whole minutes: t0 five minutes in).
    RunDescription cover = first;
    cover.products.directory = dir / "cover";
    oem_description.start_before_end = 6.0 * 3600.0;
    cover.products.oem = oem_description;
    const auto covered = run( cover ).value();
    RunDescription late = first;
    late.name = "late";
    late.arc.start = gps( "2026-01-01T00:05:00 GPS" );
    std::filesystem::create_directories( dir / "late_fixes" );
    late.fixes.files = { fixes_with_gap( dir / "late_fixes", 0.0, 3600.0 ) };
    late.products.directory = dir / "late";
    const auto no_start = run( late );
    REQUIRE( !no_start.has_value() );
    CHECK( no_start.error().path == "x0" );
    late.previous = PreviousDescription{ .result = covered.document.products.result, .x0 = true };
    const auto with_previous = run( late );
    INFO( ( with_previous ? "" : std::format( "{}", with_previous.error() ) ) );
    CHECK( with_previous );
    std::filesystem::remove_all( dir );
}

// --- Impulsive manoeuvres in a run (spec 0019, increment 3) ---------------------------------------------------------

namespace
{

// Fixes of the model of leo_empirical.yaml (its nominal parameters) with an impulse dv (RTN) at `jump`: two plain
// DOP853 propagations in double, the velocity changed between them, 2 m of noise, written as a fixes file. With
// `lighter`, the propagation after the burn is that model's: the spacecraft after a mass change.
std::filesystem::path fixes_with_impulse(
    const lunorbit::dynamics::Model& model, const std::filesystem::path& path, const Tdb& t0, const Vec6d& x0,
    const Tdb& jump, const lunorbit::Vec3d& dv, int count, double step,
    const lunorbit::dynamics::Model* lighter = nullptr )
{
    const auto f = model.dynamics( std::span< const double >{ model.parameters() } ).value();
    const auto f_after =
        ( lighter != nullptr ? *lighter : model ).dynamics( std::span< const double >{ model.parameters() } ).value();
    const lunorbit::dynamics::Dop853Settings settings{ .rtol = 1e-13, .atol = 1e-13 };
    const Tdb t1 =
        t0 + lunorbit::time_frames::Duration::from_seconds( static_cast< std::int64_t >( ( count - 1 ) * step ) );
    const auto before = lunorbit::dynamics::propagate( f, settings, t0, x0, jump ).value();
    Vec6d x = before.end.x;
    const auto axes =
        lunorbit::dynamics::rtn_axes( lunorbit::Vec3d{ x.head< 3 >() }, lunorbit::Vec3d{ x.tail< 3 >() } ).axes;
    x.tail< 3 >() += axes[0] * dv[0] + axes[1] * dv[1] + axes[2] * dv[2];
    const auto after = lunorbit::dynamics::propagate( f_after, settings, jump, x, t1 ).value();
    std::mt19937_64 rng{ 11 };
    std::normal_distribution< double > normal;
    FixSet fixes{ .sigma_r = 2e-3 };
    const Gps start = gps( "2026-01-01T00:00:00 GPS" );
    for ( int k = 0; k < count; ++k )
    {
        const Gps e = start + lunorbit::time_frames::Duration::from_seconds( static_cast< std::int64_t >( k * step ) );
        const Tdb tau = tdb_of( e );
        if ( tau < t0 || t1 < tau )
        {
            continue;
        }
        const Vec6d state = tau < jump || tau == jump ? before.state( tau ).value() : after.state( tau ).value();
        Vec6d fix = to_itrf( itrf_map( model.earth_orientation(), tau ).value(), state );
        for ( int i = 0; i < 3; ++i )
        {
            fix[i] += 2e-3 * normal( rng );
        }
        fixes.epochs.push_back( e );
        fixes.positions.emplace_back( fix.head< 3 >() );
    }
    REQUIRE( write_fixes_csv( path, fixes ) );
    return path;
}

} // namespace

TEST_CASE(
    "Run: manoeuvres in the description, the document and the OEM (spec 0019 tests 8 and 9)", "[estimation][run]" )
{
    const std::filesystem::path examples{ LUNORBIT_EXAMPLES_DIR };
    // Round trip with manoeuvres, and the errors.
    RunDescription d = full();
    d.manoeuvres = { { .epoch = gps( "2026-10-01T06:00:00 GPS" ), .along_track = 2e-5 },
                     { .epoch = gps( "2026-10-01T12:00:00 GPS" ),
                       .radial = 1e-6,
                       .sigma = RtnVelocityDescription{ .radial = 1e-5, .along_track = 1e-5, .cross_track = 1e-5 },
                       .estimated = false } };
    const std::string yaml = write_run( d );
    CHECK( yaml.contains( "manoeuvres:\n  - epoch: 2026-10-01T06:00:00 GPS\n    along_track: 2e-05 km/s\n" ) );
    CHECK( lunorbit::config::same( read_run( yaml ).value(), d ) );
    const auto dir = fresh_directory( "manoeuvre" );
    std::filesystem::create_directories( dir );
    const auto base = read_run( text_of( examples / "leo_od.yaml" ), "leo_od.yaml" ).value();
    const auto model = lunorbit::dynamics::load_model( examples / "leo_empirical.yaml" ).value();
    // The guide's orbit with a 2 cm/s along-track burn at 6 h, 12 hours of fixes every 30 s.
    const Tdb t0 = tdb_of( gps( "2026-01-01T00:00:00 GPS" ) );
    const Tdb jump = tdb_of( gps( "2026-01-01T06:00:00 GPS" ) );
    Vec6d x0;
    x0 << 6778.137, 0.0, 0.0, 0.0, 4.766, 6.009;
    const lunorbit::Vec3d dv{ 0.0, 2e-5, 0.0 };
    const auto fixes = fixes_with_impulse( model, dir / "fixes.csv", t0, x0, jump, dv, 1439, 30.0 );
    RunDescription run_description = base;
    run_description.name = "burn";
    run_description.model = examples / "leo_empirical.yaml";
    run_description.fixes.files = { fixes };
    run_description.estimated = { { .name = "Cd" } };
    run_description.manoeuvres = { { .epoch = gps( "2026-01-01T06:00:00 GPS" ) } };
    PredictionDescription prediction = run_description.prediction.value_or( PredictionDescription{} );
    prediction.duration = 7200.0;
    run_description.prediction = prediction;
    OemDescription oem = run_description.products.oem.value_or( OemDescription{} );
    oem.start_before_end = 8.0 * 3600.0; // from 4 h: the burn at 6 h inside
    run_description.products.oem = oem;
    run_description.products.directory = dir / "burn";
    const auto r = run( run_description );
    INFO( ( r ? "" : std::format( "{}", r.error() ) ) );
    REQUIRE( r );
    const RunDocument& doc = r->document;
    REQUIRE( doc.manoeuvres.size() == 1 );
    const ManoeuvreRecord& m = doc.manoeuvres[0];
    CHECK( m.estimated );
    CHECK( m.epoch == jump );
    for ( std::size_t i = 0; i < 3; ++i )
    {
        CHECK( std::abs( m.delta_v[i] - dv[static_cast< Eigen::Index >( i )] ) < 3.5 * m.sigma[i] );
    }
    CHECK( m.significance[1] > 50.0 );
    // 7 of 90 minutes. The burn at 6 h is at the fourth, to the microseconds by which a boundary spaced in TDB and a
    // GPS epoch differ: the boundary gives way to it (spec 0019 test 11), and there is no segment of that length.
    CHECK( doc.arc.boundaries.size() == 7 );
    CHECK( doc.arc.boundaries[3] == jump );
    REQUIRE( doc.statistics.segments.size() == 8 );
    for ( const SegmentRecord& s : doc.statistics.segments )
    {
        UNSCOPED_INFO( "segment residual RMS along-track " << 1e3 * s.residual_rms_rtn[1] << " m" );
        CHECK( s.residual_rms_rtn[1] < 4.5e-3 ); // 2 m of noise per axis
    }
    // The OEM: two segments split at the burn, each interpolating its side of it against the fit to a millimetre.
    const auto written = lunorbit::time_frames::read_oem( doc.products.oem ).value();
    REQUIRE( written.segments.size() == 2 );
    CHECK( written.segments[0].metadata.interpolation_degree == 8 );
    CHECK( written.segments[1].metadata.interpolation_degree == 8 );
    const Tdb last_before = lunorbit::time_frames::oem_epoch(
                                written.segments[0].states.back().epoch, written.segments[0].metadata.time_system )
                                .value();
    const Tdb first_after = lunorbit::time_frames::oem_epoch(
                                written.segments[1].states.front().epoch, written.segments[1].metadata.time_system )
                                .value();
    CHECK( !( jump < last_before ) );
    CHECK( jump < first_after );
    for ( const auto& segment : written.segments )
    {
        const auto& s = segment;
        for ( std::size_t i = 0; i + 1 < s.states.size(); i += 9 )
        {
            const auto mid = lunorbit::time_frames::detail::calendar_from_offset(
                lunorbit::time_frames::detail::calendar_offset( s.states[i].epoch ) +
                lunorbit::time_frames::Duration::from_seconds( 30 ) );
            const Vec6d x = lunorbit::time_frames::interpolate( s, mid ).value();
            const Tdb t = lunorbit::time_frames::oem_epoch( mid, s.metadata.time_system ).value();
            const Vec6d truth = r->prediction.value_or( Prediction{} ).state( t ).value();
            CHECK( ( x - truth ).head< 3 >().norm() < 1e-6 );
        }
    }
    // Continuing from this ephemeris, which the burn splits (spec 0018, `previous`): the segment that covers the next
    // arc's start is the one read, after the burn (from 8 h) and before it (from 5 h, the burn in the next arc too).
    for ( const bool after_burn : { true, false } )
    {
        RunDescription next = run_description;
        next.name = "next";
        next.arc.start = gps( after_burn ? "2026-01-01T08:00:00 GPS" : "2026-01-01T05:00:00 GPS" );
        next.previous = PreviousDescription{ .result = doc.products.result, .parameters = { "Cd" } };
        if ( after_burn )
        {
            next.manoeuvres.clear();
        }
        next.products.directory = dir / "next";
        const auto continued = run( next );
        INFO( ( continued ? "" : std::format( "{}", continued.error() ) ) );
        REQUIRE( continued );
        const Vec6d fitted = r->prediction.value_or( Prediction{} ).state( tdb_of( next.arc.start ) ).value();
        const auto& start = continued->document.estimate.x0_initial;
        REQUIRE( start.size() == 6 );
        CHECK( ( Vec6d{ start.data() } - fitted ).head< 3 >().norm() < 1e-6 );
        CHECK( continued->document.manoeuvres.size() == ( after_burn ? 0U : 1U ) );
    }
    // A planned manoeuvre (spec 0019 test 13): after the arc's end, applied in the prediction. The document records
    // it, the ephemeris starts another segment after it, and the prediction after it is the one with the burn.
    {
        RunDescription with_plan = run_description;
        with_plan.manoeuvres.push_back(
            { .epoch = gps( "2026-01-01T12:30:00 GPS" ),
              .along_track = 1e-5,
              .sigma = RtnVelocityDescription{ .radial = 0.0, .along_track = 1e-6, .cross_track = 0.0 } } );
        with_plan.products.directory = dir / "plan";
        const auto planned = run( with_plan );
        INFO( ( planned ? "" : std::format( "{}", planned.error() ) ) );
        REQUIRE( planned );
        const RunDocument& plan_doc = planned->document;
        REQUIRE( plan_doc.manoeuvres.size() == 2 );
        CHECK( !plan_doc.manoeuvres[0].planned );
        CHECK( plan_doc.manoeuvres[1].planned );
        CHECK( !plan_doc.manoeuvres[1].estimated );
        CHECK( plan_doc.manoeuvres[1].delta_v == std::vector< double >{ 0.0, 1e-5, 0.0 } );
        CHECK( plan_doc.manoeuvres[1].sigma == std::vector< double >{ 0.0, 1e-6, 0.0 } );
        CHECK( plan_doc.estimate.q == doc.estimate.q ); // the fit knows nothing of the plan
        const auto with_segments = lunorbit::time_frames::read_oem( plan_doc.products.oem ).value();
        CHECK( with_segments.segments.size() == 3 );
        const Tdb burn = tdb_of( gps( "2026-01-01T12:30:00 GPS" ) );
        const Tdb later = tdb_of( gps( "2026-01-01T13:30:00 GPS" ) );
        const Prediction with = planned->prediction.value_or( Prediction{} );
        const Prediction without = r->prediction.value_or( Prediction{} );
        // Up to the burn the two predictions are one (to the steps' rounding: one of them ends a step there). An
        // hour after it the satellite has moved along the track as Hill's equations say for a burn of 1 cm/s:
        // dv ( 4 sin( n t ) / n - 3 t ), 136 m against the flight direction.
        CHECK( ( with.state( burn ).value() - without.state( burn ).value() ).head< 3 >().norm() < 1e-8 );
        const Vec6d x = without.state( later ).value();
        const Vec6d moved = with.state( later ).value() - x;
        const double along = moved.head< 3 >().dot( x.tail< 3 >().normalized() );
        const double n = std::sqrt( 398600.4415 / std::pow( x.head< 3 >().norm(), 3 ) );
        const double hill = 1e-5 * ( 4.0 * std::sin( n * 3600.0 ) / n - 3.0 * 3600.0 );
        CHECK( std::abs( along - hill ) < 0.03 * std::abs( hill ) );
        // The burn's uncertainty is in the covariance after it, and not before.
        const lunorbit::Mat6d plan_before =
            with.state_covariance( burn ).value() - without.state_covariance( burn ).value();
        CHECK( plan_before.norm() < 1e-6 * without.state_covariance( burn ).value().norm() );
        // Along the track it adds what Hill's equations give for a sigma of 1 mm/s: ( 0.1 hill )^2.
        const lunorbit::Vec3d track = x.tail< 3 >().normalized();
        const lunorbit::Mat6d added =
            with.state_covariance( later ).value() - without.state_covariance( later ).value();
        const double variance = track.dot( added.topLeftCorner< 3, 3 >() * track );
        CHECK( std::abs( variance - 0.01 * hill * hill ) < 0.08 * 0.01 * hill * hill );
    }
    // Blind: without the manoeuvre, the segments after the burn show it.
    RunDescription blind = run_description;
    blind.manoeuvres.clear();
    blind.products.directory = dir / "blind";
    const auto b = run( blind );
    REQUIRE( b );
    double worst = 0.0;
    for ( const SegmentRecord& s : b->document.statistics.segments )
    {
        worst = std::max( worst, s.residual_rms_rtn[1] );
    }
    CHECK( worst > 0.01 );
    // Errors named by their field.
    RunDescription outside = run_description;
    outside.manoeuvres = { { .epoch = gps( "2026-01-02T00:00:00 GPS" ) } }; // past the prediction's end
    const auto o = run( outside );
    REQUIRE( !o.has_value() );
    CHECK( o.error().path == "manoeuvres[0].epoch" );
    RunDescription no_prediction = run_description;
    no_prediction.prediction.reset();
    no_prediction.products.oem.reset();
    no_prediction.manoeuvres.push_back( { .epoch = gps( "2026-01-01T12:30:00 GPS" ) } );
    const auto np = run( no_prediction );
    REQUIRE( !np.has_value() );
    CHECK( np.error().path == "manoeuvres[1].epoch" );
    RunDescription negative = run_description;
    negative.manoeuvres = { { .epoch = gps( "2026-01-01T06:00:00 GPS" ),
                              .sigma = RtnVelocityDescription{ .radial = -1.0 } } };
    const auto n = run( negative );
    REQUIRE( !n.has_value() );
    CHECK( n.error().path == "manoeuvres[0].sigma" );
    std::filesystem::remove_all( dir );
}

namespace
{

// The description of leo_empirical.yaml with its files' paths made absolute, so that a changed copy can be built or
// written anywhere.
lunorbit::dynamics::ModelDescription guide_model()
{
    const std::filesystem::path examples{ LUNORBIT_EXAMPLES_DIR };
    auto d = lunorbit::dynamics::read_model( text_of( examples / "leo_empirical.yaml" ) ).value();
    REQUIRE( d.earth_orientation.has_value() );
    auto orientation = d.earth_orientation.value_or( lunorbit::dynamics::EarthOrientationDescription{} );
    for ( auto& table : orientation.precession_nutation )
    {
        table = examples / table;
    }
    orientation.eop = examples / orientation.eop;
    d.earth_orientation = orientation;
    return d;
}

} // namespace

TEST_CASE( "Run: a burn's mass change in the description and the document (spec 0019 test 18)", "[estimation][run]" )
{
    const std::filesystem::path examples{ LUNORBIT_EXAMPLES_DIR };
    // Round trip with the two forms.
    RunDescription d = full();
    d.manoeuvres = { { .epoch = gps( "2026-10-01T06:00:00 GPS" ), .along_track = 2e-5, .delta_mass = -0.5 },
                     { .epoch = gps( "2026-10-01T12:00:00 GPS" ), .along_track = 1e-5, .specific_impulse = 220.0 } };
    const std::string yaml = write_run( d );
    // A minus sign needs no quotes; a file written with them (before 0.66.1) reads the same.
    CHECK( yaml.contains( "    along_track: 2e-05 km/s\n    delta_mass: -0.5 kg\n" ) );
    std::string quoted = yaml;
    quoted.replace( quoted.find( "-0.5 kg" ), 7, "\"-0.5 kg\"" );
    CHECK( lunorbit::config::same( read_run( quoted ).value(), d ) );
    CHECK( yaml.contains( "    along_track: 1e-05 km/s\n    specific_impulse: 220 s\n" ) );
    CHECK( lunorbit::config::same( read_run( yaml ).value(), d ) );

    const auto dir = fresh_directory( "manoeuvre_mass" );
    std::filesystem::create_directories( dir );
    const auto base = read_run( text_of( examples / "leo_od.yaml" ), "leo_od.yaml" ).value();
    const auto model = lunorbit::dynamics::load_model( examples / "leo_empirical.yaml" ).value();
    // The guide's satellite of 100 kg spends 20 kg in a burn of 20 cm/s along the track at 6 h: after it, the fixes
    // are those of the model of 80 kg.
    lunorbit::dynamics::ModelDescription lighter_description = guide_model();
    std::get< lunorbit::dynamics::Drag >( lighter_description.dynamics.forces[2] ).mass = 80.0;
    const auto lighter = lunorbit::dynamics::build( std::move( lighter_description ) ).value();
    const Tdb t0 = tdb_of( gps( "2026-01-01T00:00:00 GPS" ) );
    const Tdb jump = tdb_of( gps( "2026-01-01T06:00:00 GPS" ) );
    Vec6d x0;
    x0 << 6778.137, 0.0, 0.0, 0.0, 4.766, 6.009;
    const lunorbit::Vec3d dv{ 0.0, 2e-4, 0.0 };
    const auto fixes = fixes_with_impulse( model, dir / "fixes.csv", t0, x0, jump, dv, 1439, 30.0, &lighter );
    RunDescription run_description = base;
    run_description.name = "burn";
    run_description.model = examples / "leo_empirical.yaml";
    run_description.fixes.files = { fixes };
    run_description.estimated = { { .name = "Cd" } };
    // The burn of the arc with the mass change reported, and a planned one with the thruster's specific impulse.
    run_description.manoeuvres = {
        { .epoch = gps( "2026-01-01T06:00:00 GPS" ), .delta_mass = -20.0 },
        { .epoch = gps( "2026-01-01T12:30:00 GPS" ), .along_track = 1e-5, .specific_impulse = 220.0 }
    };
    PredictionDescription prediction = run_description.prediction.value_or( PredictionDescription{} );
    prediction.duration = 7200.0;
    run_description.prediction = prediction;
    run_description.products.directory = dir / "burn";
    const auto r = run( run_description );
    INFO( ( r ? "" : std::format( "{}", r.error() ) ) );
    REQUIRE( r );
    const RunDocument& doc = r->document;
    REQUIRE( doc.manoeuvres.size() == 2 );
    const ManoeuvreRecord& burn = doc.manoeuvres[0];
    for ( std::size_t i = 0; i < 3; ++i )
    {
        CHECK( std::abs( burn.delta_v[i] - dv[static_cast< Eigen::Index >( i )] ) < 3.5 * burn.sigma[i] );
    }
    CHECK( burn.delta_mass == -20.0 ); // as reported, to the bit
    CHECK( burn.mass == 80.0 );
    for ( const SegmentRecord& s : doc.statistics.segments )
    {
        CHECK( s.residual_rms_rtn[1] < 4.5e-3 ); // 2 m of noise per axis: the lighter spacecraft is met
    }
    // The planned burn: the rocket equation on its 1 cm/s from the 80 kg the arc ends with.
    const ManoeuvreRecord& planned = doc.manoeuvres[1];
    CHECK( planned.planned );
    const double spent = 80.0 * ( 1.0 - std::exp( -1e-5 / ( standard_gravity * 220.0 ) ) );
    CHECK( std::abs( planned.delta_mass + spent ) < 1e-12 );
    CHECK( std::abs( planned.mass - ( 80.0 - spent ) ) < 1e-12 );
    CHECK( spent > 3.7e-4 );
    CHECK( spent < 3.8e-4 );
    // The document as written and read back.
    const std::string json = text_of( doc.products.result );
    CHECK( json.contains( "\"delta_mass\": -20" ) );
    const auto back = read_result( json, doc.products.result.string() ).value();
    CHECK( back.manoeuvres[1].mass == planned.mass );

    // A run without a mass change says nothing of a mass, and the lighter spacecraft's drag shows in its fit. With
    // the data editing on it converges since spec 0015 revision 8 (the edits are frozen); it did not before.
    RunDescription blind = run_description;
    blind.manoeuvres = { { .epoch = gps( "2026-01-01T06:00:00 GPS" ) } };
    blind.products.directory = dir / "blind";
    const auto blind_run = run( blind );
    INFO( ( blind_run ? "" : std::format( "{}", blind_run.error() ) ) );
    REQUIRE( blind_run );
    const auto& b = *blind_run;
    CHECK( b.document.manoeuvres[0].mass == 0.0 );
    CHECK( !text_of( b.document.products.result ).contains( "delta_mass" ) );
    double worst = 0.0;
    for ( const SegmentRecord& s : b.document.statistics.segments )
    {
        worst = std::max( worst, s.residual_rms_rtn[1] );
    }
    UNSCOPED_INFO( "without the mass change: along-track residual RMS up to " << worst * 1e3 << " m" );
    CHECK( worst > 4.5e-3 );

    // Errors named by their field, at the description's stage.
    const auto path_of = [&]( RunDescription changed )
    {
        changed.products.directory = dir / "refused";
        const auto refused = run( changed );
        return refused ? std::string{} : refused.error().path;
    };
    RunDescription positive = run_description;
    positive.manoeuvres[0].delta_mass = 20.0;
    CHECK( path_of( positive ) == "manoeuvres[0].delta_mass" );
    RunDescription both = run_description;
    both.manoeuvres[0].specific_impulse = 220.0;
    CHECK( path_of( both ) == "manoeuvres[0].specific_impulse" );
    RunDescription negative = run_description;
    negative.manoeuvres[1].specific_impulse = -220.0;
    CHECK( path_of( negative ) == "manoeuvres[1].specific_impulse" );
    // A model whose drag has no scale parameter cannot take a mass change.
    lunorbit::dynamics::ModelDescription unscaled = guide_model();
    std::get< lunorbit::dynamics::Drag >( unscaled.dynamics.forces[2] ).scale.clear();
    {
        std::ofstream out{ dir / "unscaled.yaml" };
        out << lunorbit::dynamics::write_model( unscaled );
    }
    RunDescription no_scale = run_description;
    no_scale.model = dir / "unscaled.yaml";
    no_scale.estimated.clear();
    CHECK( path_of( no_scale ) == "manoeuvres[0].delta_mass" );
    std::filesystem::remove_all( dir );
}

TEST_CASE( "Run: the ephemeris ends with the prediction (spec 0018 revision 5)", "[estimation][run]" )
{
    // The guide's run with its arc ending on a whole UTC minute (11:00:18 GPS), as operational arcs do, and six
    // hours of prediction. The OEM's tags are whole minutes of UTC, so its last one is the prediction's end, 17:00:00
    // UTC. With the duration counted in TDB the prediction ended 7 us before that on this day, and the last tag was
    // left out (16:59:00 in version 0.2.0).
    const std::filesystem::path examples{ LUNORBIT_EXAMPLES_DIR };
    const auto dir = fresh_directory( "prediction_end" );
    RunDescription d = read_run( text_of( examples / "leo_od.yaml" ), "leo_od.yaml" ).value();
    d.model = examples / "leo_empirical.yaml";
    d.fixes.files = { examples / "leo_fixes.csv" };
    d.arc.end = gps( "2026-01-01T11:00:18 GPS" );
    d.products.directory = dir;
    const auto r = run( d );
    INFO( ( r ? "" : std::format( "{}", r.error() ) ) );
    REQUIRE( r );
    const auto written = lunorbit::time_frames::read_oem( r->document.products.oem ).value();
    REQUIRE( written.segments.size() == 1 );
    const auto& segment = written.segments[0];
    const Tdb last =
        lunorbit::time_frames::oem_epoch( segment.states.back().epoch, segment.metadata.time_system ).value();
    const Tdb end = tdb_of( gps( "2026-01-01T17:00:18 GPS" ) );
    CHECK( std::abs( ( last - end ).to_seconds() ) < 1e-6 );
    CHECK( r->document.prediction.value_or( PredictionRecord{} ).to == end );
    std::filesystem::remove_all( dir );
}

TEST_CASE( "Run: a model file without a span takes the run's (spec 0020)", "[estimation][run]" )
{
    const std::filesystem::path examples{ LUNORBIT_EXAMPLES_DIR };
    const auto dir = fresh_directory( "span" );
    std::filesystem::create_directories( dir );
    // The guide's model without its span, its relative paths made absolute, in the fresh directory.
    std::string text = without_lines(
        text_of( examples / "leo_empirical.yaml" ),
        { "span:", "start: 2026-01-01T00:00:00 TDB", "end: 2026-01-02T00:00:00 TDB" } );
    const std::string relative = "../oracle/";
    const std::string absolute = ( examples.parent_path() / "oracle/" ).string();
    for ( std::size_t at = text.find( relative ); at != std::string::npos; at = text.find( relative, at ) )
    {
        text.replace( at, relative.size(), absolute );
        at += absolute.size();
    }
    REQUIRE( !text.contains( "span" ) );
    std::ofstream{ dir / "no_span.yaml" } << text;
    RunDescription d = read_run( text_of( examples / "leo_od.yaml" ), "leo_od.yaml" ).value();
    d.fixes.files = { examples / "leo_fixes.csv" };
    d.arc.end = gps( "2026-01-01T06:00:00 GPS" );
    d.estimated = { { .name = "Cd" } };
    d.products.directory = dir / "products";
    PredictionDescription prediction = d.prediction.value_or( PredictionDescription{} );
    prediction.duration = 7200.0;
    d.prediction = prediction;
    RunDescription with_span = d;
    with_span.model = examples / "leo_empirical.yaml";
    const auto a = run( with_span );
    INFO( ( a ? "" : std::format( "{}", a.error() ) ) );
    REQUIRE( a );
    d.model = dir / "no_span.yaml";
    const auto b = run( d );
    INFO( ( b ? "" : std::format( "{}", b.error() ) ) );
    REQUIRE( b );
    // Two days before the arc to a day after the prediction's end (06:00 GPS + 2 h), as TDB durations.
    const auto span = b->model->span().value_or( lunorbit::dynamics::SpanDescription{} );
    REQUIRE( b->model->span().has_value() );
    CHECK( span.start == tdb_of( d.arc.start ) - lunorbit::time_frames::Duration::from_days( 2 ) );
    CHECK(
        span.end == tdb_of( d.arc.end ) + lunorbit::time_frames::Duration::from_seconds( 7200 ) +
                        lunorbit::time_frames::Duration::from_days( 1 ) );
    // The same estimate: the Earth orientation table's pieces are the same over the same days.
    REQUIRE( a->document.estimate.x0.size() == b->document.estimate.x0.size() );
    for ( std::size_t k = 0; k < a->document.estimate.x0.size(); ++k )
    {
        CHECK( std::abs( a->document.estimate.x0[k] - b->document.estimate.x0[k] ) < 1e-9 );
    }
    CHECK( std::abs( a->document.statistics.rms - b->document.statistics.rms ) < 1e-9 );
    std::filesystem::remove_all( dir );
}

namespace
{

// The guide's run copied into a fresh directory, with `change` applied to the run file's text; the file's path.
// The model and the fixes are referred to in the examples' directory.
std::filesystem::path guide_run_with( std::string_view name, const std::function< void( std::string& ) >& change )
{
    const std::filesystem::path examples{ LUNORBIT_EXAMPLES_DIR };
    std::string yaml = text_of( examples / "leo_od.yaml" );
    const auto put = [&yaml]( std::string_view from, const std::string& to )
    {
        const std::size_t at = yaml.find( from );
        REQUIRE( at != std::string::npos );
        yaml.replace( at, from.size(), to );
    };
    put( "model: leo_empirical.yaml", std::format( "model: {}", ( examples / "leo_empirical.yaml" ).string() ) );
    put( "    - leo_fixes.csv", std::format( "    - {}", ( examples / "leo_fixes.csv" ).string() ) );
    change( yaml );
    const auto dir = fresh_directory( name );
    std::filesystem::create_directories( dir );
    std::ofstream{ dir / "run.yaml", std::ios::binary } << yaml;
    return dir / "run.yaml";
}

void replace( std::string& text, std::string_view from, std::string_view to )
{
    const std::size_t at = text.find( from );
    REQUIRE( at != std::string::npos );
    text.replace( at, from.size(), to );
}

} // namespace

TEST_CASE( "Run: a failure names its stage (spec 0018 test 17)", "[estimation][run]" )
{
    struct Case
    {
        std::string_view name;
        std::function< void( std::string& ) > change;
        RunStage stage;
        std::string_view path;
        std::string_view message;
    };
    const std::vector< Case > cases{
        { .name = "arc",
          .change = []( std::string& y )
          { replace( y, "end: 2026-01-01T12:00:00 GPS", "end: 2025-12-31T12:00:00 GPS" ); },
          .stage = RunStage::Description,
          .path = "arc.end",
          .message = "after its start" },
        { .name = "model",
          .change = []( std::string& y ) { replace( y, "/leo_empirical.yaml", "/absent.yaml" ); },
          .stage = RunStage::Model,
          .path = "model",
          .message = "absent.yaml" },
        { .name = "fixes_file",
          .change = []( std::string& y ) { replace( y, "/leo_fixes.csv", "/absent.csv" ); },
          .stage = RunStage::Fixes,
          .path = "fixes.files[0]",
          .message = "absent.csv" },
        { .name = "no_fixes",
          .change =
              []( std::string& y )
          {
              replace( y, "start: 2026-01-01T00:00:00 GPS", "start: 2026-01-01T15:00:00 GPS" );
              replace( y, "end: 2026-01-01T12:00:00 GPS", "end: 2026-01-01T18:00:00 GPS" );
          },
          .stage = RunStage::Fixes,
          .path = "fixes",
          .message = "no fixes in the arc" },
        { .name = "previous",
          .change = []( std::string& y ) { y += "previous:\n  result: absent/result.json\n"; },
          .stage = RunStage::Previous,
          .path = "previous.result",
          .message = "absent" },
        { .name = "frame",
          .change = []( std::string& y )
          { replace( y, "    originator: LUNORBIT", "    originator: LUNORBIT\n    frame: TEME" ); },
          .stage = RunStage::Products,
          .path = "products.oem.frame",
          .message = "GCRF or ITRF" },
    };
    for ( const Case& c : cases )
    {
        CAPTURE( c.name );
        const auto file = guide_run_with( c.name, c.change );
        const auto reported = run_file_reporting( file );
        REQUIRE( !reported.has_value() );
        CHECK( to_string( reported.error().stage ) == to_string( c.stage ) );
        CHECK( reported.error().error.path == c.path );
        CHECK_THAT( reported.error().error.message, ContainsSubstring( std::string{ c.message } ) );
        CHECK( reported.error().document == file.parent_path() / "products" / "error.json" );
        // run_file is as before: the same error, and it writes no document.
        const auto dir = fresh_directory( "plain" );
        const auto plain = run_file( file, dir );
        REQUIRE( !plain.has_value() );
        CHECK( std::format( "{}", plain.error() ) == std::format( "{}", reported.error().error ) );
        CHECK( !std::filesystem::exists( dir / "error.json" ) );
        // The description run directly: the same stage; run() gives the error alone.
        const auto d = read_run( text_of( file ), file.string() ).value();
        const RunOptions options{ .base_directory = file.parent_path(), .products_directory = dir };
        const auto staged = run_staged( d, options );
        REQUIRE( !staged.has_value() );
        CHECK( to_string( staged.error().stage ) == to_string( c.stage ) );
        CHECK( staged.error().document.empty() );
        const auto direct = run( d, options );
        REQUIRE( !direct.has_value() );
        CHECK( direct.error().message == staged.error().error.message );
    }
    CHECK( to_string( RunStage::Prediction ) == "prediction" );
}

TEST_CASE( "Run: the error document (spec 0018 tests 18 and 19)", "[estimation][run]" )
{
    const auto file = guide_run_with(
        "error",
        []( std::string& y )
        {
            replace( y, "start: 2026-01-01T00:00:00 GPS", "start: 2026-01-01T15:00:00 GPS" );
            replace( y, "end: 2026-01-01T12:00:00 GPS", "end: 2026-01-01T18:00:00 GPS" );
        } );
    const auto failure = run_file_reporting( file );
    REQUIRE( !failure.has_value() );
    const std::filesystem::path path = failure.error().document;
    REQUIRE( std::filesystem::exists( path ) );
    const std::string json = text_of( path );
    const auto document = read_error( json, path.string() );
    INFO( ( document ? "" : std::format( "{}", document.error() ) ) );
    REQUIRE( document );
    CHECK( document->engine_version == LUNORBIT_VERSION );
    CHECK( document->name == "leo_od" );
    CHECK( document->stage == "fixes" );
    CHECK( document->component == "estimation.run" );
    CHECK( document->message == "no fixes in the arc" );
    CHECK( document->path == "fixes" );
    CHECK_THAT( document->source, ContainsSubstring( "run.yaml:" ) );
    CHECK( document->text == std::format( "{}", failure.error().error ) );
    CHECK_THAT( document->text, ContainsSubstring( "run.yaml:" ) && ContainsSubstring( "fixes: no fixes in the arc" ) );
    CHECK( document->created.ends_with( " UTC" ) );
    CHECK( write_error( *document ) == json );
    CHECK_THAT( json, ContainsSubstring( "\"schema_version\": 1" ) );

    // A run file that cannot be read as a description: the document lies beside it, without a name.
    const auto broken = guide_run_with( "broken", []( std::string& y ) { y += "mdoel: x\n"; } );
    const auto unread = run_file_reporting( broken );
    REQUIRE( !unread.has_value() );
    CHECK( to_string( unread.error().stage ) == "description" );
    CHECK( unread.error().document == broken.parent_path() / "error.json" );
    const auto beside = read_error( text_of( unread.error().document ) );
    REQUIRE( beside );
    CHECK( beside->name.empty() );
    CHECK_THAT( text_of( unread.error().document ), !ContainsSubstring( "\"name\"" ) );
    // A missing run file: the failure without a document (its directory does not exist either).
    const auto missing = run_file_reporting( "/nonexistent/lunorbit/run.yaml" );
    REQUIRE( !missing.has_value() );
    CHECK( to_string( missing.error().stage ) == "description" );
    CHECK( missing.error().document.empty() );

    // One outcome per directory (test 19): the guide's run, then the failing one, then the guide's again.
    const auto good = guide_run_with( "good", []( std::string& ) {} );
    const std::filesystem::path dir = good.parent_path() / "shared";
    REQUIRE( run_file_reporting( good, dir ).has_value() );
    CHECK( std::filesystem::exists( dir / "result.json" ) );
    CHECK( !std::filesystem::exists( dir / "error.json" ) );
    REQUIRE( !run_file_reporting( file, dir ).has_value() );
    CHECK( std::filesystem::exists( dir / "error.json" ) );
    CHECK( !std::filesystem::exists( dir / "result.json" ) );
    REQUIRE( run_file_reporting( good, dir ).has_value() );
    CHECK( std::filesystem::exists( dir / "result.json" ) );
    CHECK( !std::filesystem::exists( dir / "error.json" ) );
}

TEST_CASE(
    "Run: a parameter's own steps in the description and the document (spec 0015 test 19)", "[estimation][run][steps]" )
{
    const std::filesystem::path examples{ LUNORBIT_EXAMPLES_DIR };
    // The step in the file, with its unit, and back.
    RunDescription d = full();
    d.estimated = { { .name = "Cd", .per_segment = true, .step = 3.0 * 3600.0 },
                    { .name = "aT", .per_segment = true, .sigma = 1e-10 } };
    const std::string yaml = write_run( d );
    CHECK( yaml.contains( "  - name: Cd\n    per_segment: true\n    step: 10800 s\n" ) );
    CHECK( lunorbit::config::same( read_run( yaml ).value(), d ) );
    // In hours too.
    const auto hours = read_run(
        std::string{ yaml }.replace(
            yaml.find( "step: 10800 s" ), std::string_view{ "step: 10800 s" }.size(), "step: 3 h" ) );
    REQUIRE( hours );
    CHECK( hours->estimated[0].step == 10800.0 );

    // The guide's run with Cd in three-hour steps beside the accelerations per 90 minutes.
    const auto dir = fresh_directory( "steps" );
    RunDescription run_description = read_run( text_of( examples / "leo_od.yaml" ), "leo_od.yaml" ).value();
    run_description.name = "steps";
    run_description.model = examples / "leo_empirical.yaml";
    run_description.fixes.files = { examples / "leo_fixes.csv" };
    run_description.estimated[0] = { .name = "Cd", .per_segment = true, .step = 3.0 * 3600.0 };
    run_description.products.directory = dir;
    const auto r = run( run_description );
    INFO( ( r ? "" : std::format( "{}", r.error() ) ) );
    REQUIRE( r );
    const RunDocument& doc = r->document;
    REQUIRE( doc.statistics.segments.size() == 8 );
    const auto cd = std::ranges::find( doc.estimate.parameters, std::string{ "Cd" }, &ParameterRecord::name );
    REQUIRE( cd != doc.estimate.parameters.end() );
    // Four values, each from the first of its two segments; a parameter per segment names none.
    CHECK( cd->values.size() == 4 );
    CHECK( cd->first_segment == std::vector< std::int32_t >{ 0, 2, 4, 6 } );
    const auto at = std::ranges::find( doc.estimate.parameters, std::string{ "aT" }, &ParameterRecord::name );
    REQUIRE( at != doc.estimate.parameters.end() );
    CHECK( at->values.size() == 8 );
    CHECK( at->first_segment.empty() );
    // The document read back has them.
    const auto back = read_result( text_of( doc.products.result ), doc.products.result.string() );
    REQUIRE( back );
    const auto again = std::ranges::find( back->estimate.parameters, std::string{ "Cd" }, &ParameterRecord::name );
    CHECK( again->first_segment == cd->first_segment );

    // A step without per_segment stops the run at the estimation's check.
    run_description.estimated[0] = { .name = "Cd", .step = 3600.0 };
    const auto refused = run( run_description );
    REQUIRE( !refused );
    CHECK( std::format( "{}", refused.error() ).contains( "a step is a positive time and needs per_segment" ) );
}

TEST_CASE(
    "Run: a relative consider sigma in the description and the document (spec 0017 revision 2)", "[estimation][run]" )
{
    const std::filesystem::path examples{ LUNORBIT_EXAMPLES_DIR };
    RunDescription d = read_run( text_of( examples / "leo_od.yaml" ), "leo_od.yaml" ).value();
    PredictionDescription prediction = d.prediction.value_or( PredictionDescription{} );
    prediction.consider = { { .name = "Cd", .relative = 0.075 } };
    d.prediction = prediction;
    const std::string yaml = write_run( d );
    CHECK( yaml.contains( "  consider:\n    - name: Cd\n      relative: 0.075\n" ) );
    CHECK( lunorbit::config::same( read_run( yaml ).value(), d ) );

    const auto dir = fresh_directory( "relative-consider" );
    d.name = "relative";
    d.model = examples / "leo_empirical.yaml";
    d.fixes.files = { examples / "leo_fixes.csv" };
    d.products.directory = dir;
    const auto r = run( d );
    INFO( ( r ? "" : std::format( "{}", r.error() ) ) );
    REQUIRE( r );
    const PredictionRecord record = r->document.prediction.value_or( PredictionRecord{} );
    const auto cd = std::ranges::find( record.parameters, std::string{ "Cd" }, &NamedValue::name );
    REQUIRE( cd != record.parameters.end() );
    REQUIRE( record.consider.size() == 1 );
    // The document has the sigma used: the share of the prediction's Cd.
    CHECK( std::abs( record.consider[0].sigma - 0.075 * cd->value ) <= 1e-12 );

    prediction.consider = { { .name = "Cd", .sigma = 0.3, .relative = 0.075 } };
    d.prediction = prediction;
    const auto both = run( d );
    REQUIRE( !both );
    CHECK( std::format( "{}", both.error() ).contains( "a sigma or a relative one, not both" ) );
}

TEST_CASE( "Run: a run that does not converge says so (spec 0015 revision 8, test 23)", "[estimation][run]" )
{
    const std::filesystem::path examples{ LUNORBIT_EXAMPLES_DIR };
    RunDescription d = read_run( text_of( examples / "leo_od.yaml" ), "leo_od.yaml" ).value();
    d.name = "once";
    d.model = examples / "leo_empirical.yaml";
    d.fixes.files = { examples / "leo_fixes.csv" };
    d.settings.max_iterations = 1;
    const auto dir = fresh_directory( "once" );
    d.products.directory = dir;
    const auto r = run( d );
    INFO( ( r ? "" : std::format( "{}", r.error() ) ) );
    REQUIRE( r );
    CHECK( !r->document.statistics.converged );
    CHECK( r->document.statistics.iterations == 1 );
    CHECK( text_of( r->document.products.result ).contains( "\"converged\": false" ) );
    d.settings.max_iterations = 10;
    d.products.directory = dir / "converged";
    CHECK( run( d ).value().document.statistics.converged );
}

// --- Spec 0027 test 9: finite burns in the run and the document
// -------------------------------------------------------

namespace
{

namespace dyn = lunorbit::dynamics;
using Global = lunorbit::math::Dual< double, lunorbit::math::Dynamic >;

// The guide's model with a spacecraft of 100 kg and its thruster "main" (1 N, Isp 220 s): the run's model file.
dyn::ModelDescription thruster_model()
{
    dyn::ModelDescription d = guide_model();
    std::get< dyn::Drag >( d.dynamics.forces[2] ).mass = 0.0; // the spacecraft's
    d.spacecraft =
        dyn::SpacecraftDescription{ .mass = 100.0,
                                    .thrusters = { { .name = "main", .thrust = 1e-3, .specific_impulse = 220.0 } } };
    return d;
}

// The truth's model, built by hand as the run should build it: the parameter "mass" and a thrust term per frame.
dyn::Model truth_model()
{
    dyn::ModelDescription d = thruster_model();
    dyn::SpacecraftDescription craft = d.spacecraft.value_or( dyn::SpacecraftDescription{} );
    craft.mass_parameter = "mass";
    d.spacecraft = craft;
    d.parameters.push_back( { .name = "mass", .value = 100.0 } );
    for ( const char* name : { "FR", "FT", "FN", "Fx", "Fy", "Fz" } )
    {
        d.parameters.push_back( { .name = name, .value = 0.0 } );
    }
    d.dynamics.forces.emplace_back(
        dyn::Thrust{ .body = "Earth", .radial = "FR", .along_track = "FT", .cross_track = "FN", .thruster = "main" } );
    d.dynamics.forces.emplace_back(
        dyn::Thrust{ .body = "Earth", .x = "Fx", .y = "Fy", .z = "Fz", .thruster = "main" } );
    return dyn::build( std::move( d ) ).value();
}

} // namespace

TEST_CASE( "Run: finite burns in the description and the document (spec 0027 test 9)", "[estimation][run][burn]" )
{
    // The burns: A at 3 h, 10 minutes along-track at 1 N in a profile of levels 0.5, 1, 0.5 (2 + 8 + 2 ... minutes:
    // 1, 8, 1), estimated from a Δv a priori 10 % off; B at 8 h, 5 minutes in ICRF (wheel off-loading), applied as
    // given; C at 13 h, after the arc's end, planned with a sigma on its thrust.
    const auto at = []( std::string_view hhmm ) { return gps( std::format( "2026-01-01T{}:00 GPS", hhmm ) ); };
    const double c = standard_gravity * 220.0;
    const double a_effective = 60.0 * 0.5 + 480.0 + 60.0 * 0.5;
    const double a_spent = 1e-3 * a_effective / c;
    const double a_dv = c * std::log( 100.0 / ( 100.0 - a_spent ) );
    const ManoeuvreDescription a{
        .epoch = at( "03:00" ),
        .duration = 600.0,
        .thruster = "main",
        .thrust = ThrustVectorDescription{ .along_track = 1e-3 },
        .profile = { { .until = 60.0, .level = 0.5 }, { .until = 540.0, .level = 1.0 }, { .level = 0.5 } },
        .delta_v = DeltaVDescription{ .value = 1.1 * a_dv, .sigma = 0.2 * a_dv }
    };
    const ManoeuvreDescription b{ .epoch = at( "08:00" ),
                                  .frame = "icrf",
                                  .estimated = false,
                                  .duration = 300.0,
                                  .thruster = "main",
                                  .thrust = ThrustVectorDescription{ .x = 2e-4, .z = 1e-4 } };
    const ManoeuvreDescription planned{ .epoch = at( "13:00" ),
                                        .duration = 300.0,
                                        .thruster = "main",
                                        .thrust = ThrustVectorDescription{ .along_track = 1e-3 },
                                        .thrust_sigma = ThrustVectorDescription{ .along_track = 5e-5 } };

    // The description's round trip, in newtons as written by hand.
    RunDescription d = full();
    d.manoeuvres = { a, b };
    const std::string yaml = write_run( d );
    CHECK( yaml.contains( "    duration: 600 s\n    thruster: main\n    thrust:\n      along_track: 0.001 kN\n" ) );
    CHECK( yaml.contains( "    frame: icrf\n" ) );
    CHECK( lunorbit::config::same( read_run( yaml ).value(), d ) );
    std::string in_newtons = yaml;
    in_newtons.replace( in_newtons.find( "along_track: 0.001 kN" ), 21, "along_track: 1 N" );
    CHECK(
        read_run( in_newtons ).value().manoeuvres[0].thrust.value_or( ThrustVectorDescription{} ).along_track == 1e-3 );

    // The truth: the guide's orbit with A (at the truth, 1 N) and B, 12 hours of fixes every 30 s, 2 m of noise.
    const auto dir = fresh_directory( "finite_burns" );
    std::filesystem::create_directories( dir );
    {
        std::ofstream out{ dir / "model.yaml" };
        out << dyn::write_model( thruster_model() );
    }
    const dyn::Model truth = truth_model();
    const Tdb t0 = tdb_of( at( "00:00" ) );
    const Tdb t1 = tdb_of( at( "12:00" ) );
    const Tdb a_start = tdb_of( a.epoch );
    const Tdb b_start = tdb_of( b.epoch );
    const auto seconds = []( std::int64_t s ) { return lunorbit::time_frames::Duration::from_seconds( s ); };
    const std::vector< Tdb > boundaries{
        a_start, a_start + seconds( 60 ), a_start + seconds( 540 ), a_start + seconds( 600 ),
        b_start, b_start + seconds( 300 )
    };
    std::vector< std::vector< Global > > p( boundaries.size() + 1 );
    const auto index = [&]( const char* name ) { return truth.parameter_index( name ).value(); };
    for ( auto& piece : p )
    {
        for ( const double v : truth.parameters() )
        {
            piece.emplace_back( v );
        }
    }
    p[1][index( "FT" )] = Global{ 0.5e-3 };
    p[2][index( "FT" )] = Global{ 1e-3 };
    p[3][index( "FT" )] = Global{ 0.5e-3 };
    p[5][index( "Fx" )] = Global{ 2e-4 };
    p[5][index( "Fz" )] = Global{ 1e-4 };
    Vec6d x0;
    x0 << 6778.137, 0.0, 0.0, 0.0, 4.766, 6.009;
    lunorbit::Vec< Global, 6 > x;
    for ( int i = 0; i < 6; ++i )
    {
        x[i] = Global{ x0[i] };
    }
    const auto arc =
        dyn::propagate_segments( truth, t0, x, p, boundaries, t1, dyn::Options{ .rtol = 1e-13, .atol = 1e-13 } )
            .value();
    std::mt19937_64 rng{ 27 };
    std::normal_distribution< double > normal;
    FixSet fixes{ .sigma_r = 2e-3 };
    for ( int k = 0; k < 1440; ++k )
    {
        const Gps e = at( "00:00" ) + seconds( std::int64_t{ 30 } * k );
        const Tdb tau = tdb_of( e );
        Vec6d fix = to_itrf( itrf_map( truth.earth_orientation(), tau ).value(), arc.values( tau ).value() );
        for ( int i = 0; i < 3; ++i )
        {
            fix[i] += 2e-3 * normal( rng );
        }
        fixes.epochs.push_back( e );
        fixes.positions.emplace_back( fix.head< 3 >() );
    }
    REQUIRE( write_fixes_csv( dir / "fixes.csv", fixes ) );

    const std::filesystem::path examples{ LUNORBIT_EXAMPLES_DIR };
    RunDescription r_d = read_run( text_of( examples / "leo_od.yaml" ), "leo_od.yaml" ).value();
    r_d.name = "finite-burns";
    r_d.model = dir / "model.yaml";
    r_d.fixes.files = { dir / "fixes.csv" };
    r_d.estimated = { { .name = "Cd" } };
    r_d.manoeuvres = { a, b, planned };
    PredictionDescription prediction = r_d.prediction.value_or( PredictionDescription{} );
    prediction.consider = { { .name = "Cd", .sigma = 0.3 }, { .name = "mass", .sigma = 2.0 } };
    r_d.prediction = prediction;
    r_d.products.directory = dir / "run";
    const auto r = run( r_d );
    INFO( ( r ? "" : std::format( "{}", r.error() ) ) );
    REQUIRE( r );
    const RunDocument& doc = r->document;
    REQUIRE( doc.burns.size() == 3 );
    const FiniteBurnRecord& ra = doc.burns[0];
    const FiniteBurnRecord& rb = doc.burns[1];
    const FiniteBurnRecord& rc = doc.burns[2];
    UNSCOPED_INFO(
        "A: thrust [mN] " << ra.thrust[0] * 1e6 << ", " << ra.thrust[1] * 1e6 << ", " << ra.thrust[2] * 1e6
                          << "; sigma [mN] " << ra.sigma[0] * 1e6 << ", " << ra.sigma[1] * 1e6 << ", "
                          << ra.sigma[2] * 1e6 << "; dv " << ra.delta_v * 1e3 << " m/s" );
    // A estimated: within 3 sigma of the truth, with the mass and propellant of its levels.
    CHECK( ra.estimated );
    CHECK( ra.frame == "rtn" );
    CHECK( ra.thruster == "main" );
    const lunorbit::Vec3d truth_a{ 0.0, 1e-3, 0.0 };
    for ( std::size_t i = 0; i < 3; ++i )
    {
        CHECK( std::abs( ra.thrust[i] - truth_a[static_cast< Eigen::Index >( i )] ) < 3.0 * ra.sigma[i] );
    }
    CHECK( ra.sigma[1] < 1e-5 ); // within 10 mN
    CHECK( ra.mass_before == 100.0 );
    const double a_size = std::hypot( ra.thrust[0], ra.thrust[1], ra.thrust[2] );
    CHECK( std::abs( ra.propellant - a_size * a_effective / c ) < 1e-12 );
    CHECK( std::abs( ra.mass_after - ( 100.0 - ra.propellant ) ) < 1e-12 );
    // B applied as given, in ICRF, from the mass A left.
    CHECK_FALSE( rb.estimated );
    CHECK( rb.frame == "icrf" );
    CHECK( rb.thrust == std::vector< double >{ 2e-4, 0.0, 1e-4 } );
    CHECK( rb.sigma == std::vector< double >{ 0.0, 0.0, 0.0 } );
    CHECK( std::abs( rb.mass_before - ra.mass_after ) < 1e-12 );
    CHECK( std::abs( rb.propellant - std::hypot( 2e-4, 1e-4 ) * 300.0 / c ) < 1e-12 );
    // C planned, from the mass the arc ends with; the prediction ends with the mass C leaves.
    CHECK( rc.planned );
    CHECK( std::abs( rc.mass_before - rb.mass_after ) < 1e-12 );
    CHECK( std::abs( rc.propellant - 1e-3 * 300.0 / c ) < 1e-12 );
    REQUIRE( doc.prediction );
    CHECK( std::abs( doc.prediction.value_or( PredictionRecord{} ).mass_end - rc.mass_after ) < 1e-12 );
    // The fit meets the noise (2 m per axis): overall, and in each segment of 20 fixes or more (the profile's
    // levels of a minute hold two).
    for ( std::size_t i = 0; i < 3; ++i )
    {
        CHECK( doc.statistics.residual_rms_rtn[i] < 2.5e-3 );
    }
    for ( const SegmentRecord& s : doc.statistics.segments )
    {
        if ( s.fixes >= 20 )
        {
            CHECK( s.residual_rms_rtn[1] < 3e-3 );
        }
    }

    // The prediction's covariance with the mass's column, and C's: the mass's against central differences.
    const Prediction* predicted = r->prediction ? &*r->prediction : nullptr;
    REQUIRE( predicted != nullptr );
    const Prediction& pr = *predicted;
    const auto column = [&]( std::string_view name )
    { return static_cast< std::size_t >( std::ranges::find( pr.columns, name ) - pr.columns.begin() ); };
    REQUIRE( column( "consider:mass" ) < pr.columns.size() );
    REQUIRE( column( "plan:burn[0][T]" ) < pr.columns.size() );
    const auto x_end = pr.state_columns( pr.to ).value();
    PredictionSettings s{ .from = pr.from, .to = pr.to };
    const dyn::Model& m = *r->model;
    s.burns = { { .start = tdb_of( planned.epoch ),
                  .end = tdb_of( planned.epoch ) + seconds( 300 ),
                  .parameters = { m.parameter_index( "thrust.main.R" ).value_or( 0 ),
                                  m.parameter_index( "thrust.main.T" ).value_or( 0 ),
                                  m.parameter_index( "thrust.main.N" ).value_or( 0 ) },
                  .thrust = lunorbit::Vec3d{ 0.0, 1e-3, 0.0 } } };
    for ( const char* name : { "aR", "aT", "aN" } )
    {
        s.values[name] = 0.0;
    }
    const auto with_mass = [&]( double mass )
    {
        PredictionSettings changed = s;
        changed.values["mass"] = mass;
        return predict( m, *r->od, changed ).value().state( pr.to ).value();
    };
    const Vec6d diff = ( with_mass( 100.1 ) - with_mass( 99.9 ) ) / 0.2;
    const std::size_t mc = column( "consider:mass" );
    UNSCOPED_INFO( "the mass's column at the end [m/kg]: " << diff.head< 3 >().norm() * 1e3 );
    for ( int i = 0; i < 3; ++i )
    {
        CHECK( std::abs( x_end[i].d.get( mc ) - diff[i] ) < 1e-4 * diff.head< 3 >().norm() + 1e-9 );
    }
    CHECK( diff.head< 3 >().norm() * 2.0 > 1e-3 ); // 2 kg move the end by more than a metre
    // The document as written and read back.
    const auto back = read_result( text_of( doc.products.result ), doc.products.result.string() ).value();
    REQUIRE( back.burns.size() == 3 );
    CHECK( back.burns[2].planned );
    CHECK( back.burns[1].frame == "icrf" );

    // Errors named by their field.
    const auto path_of = [&]( RunDescription changed )
    {
        changed.products.directory = dir / "refused";
        const auto refused = run( changed );
        UNSCOPED_INFO( ( refused ? std::string{ "accepted" } : std::format( "{}", refused.error() ) ) );
        return refused ? std::string{} : refused.error().path;
    };
    const auto with = [&]( auto change )
    {
        RunDescription changed = r_d;
        change( changed.manoeuvres[0] );
        return path_of( changed );
    };
    CHECK( with( []( ManoeuvreDescription& y ) { y.thruster = "spare"; } ) == "manoeuvres[0].thruster" );
    CHECK( with( []( ManoeuvreDescription& y ) { y.thrust.reset(); } ) == "manoeuvres[0].thrust" );
    CHECK( with( []( ManoeuvreDescription& y ) { y.thrust->x = 1e-4; } ) == "manoeuvres[0].thrust" );
    CHECK( with( []( ManoeuvreDescription& y ) { y.along_track = 1e-5; } ) == "manoeuvres[0]" );
    CHECK( with( []( ManoeuvreDescription& y ) { y.profile.back().until = 570.0; } ) == "manoeuvres[0].profile" );
    CHECK( with( []( ManoeuvreDescription& y ) { y.profile[1].level = 1.5; } ) == "manoeuvres[0].profile[1].level" );
    CHECK( with( []( ManoeuvreDescription& y ) { y.frame = "RTN"; } ) == "manoeuvres[0].frame" );
    CHECK( with( []( ManoeuvreDescription& y ) { y.delta_v->value = -1.0; } ) == "manoeuvres[0].delta_v" );
    // A burn wholly before the arc's start (spec 0027 increment 3d: one across it is taken from there).
    CHECK(
        with(
            []( ManoeuvreDescription& y )
            {
                y.epoch = gps( "2025-12-31T23:00:00 GPS" );
                y.profile.clear();
            } ) == "manoeuvres[0].epoch" );
    CHECK(
        with(
            []( ManoeuvreDescription& y )
            {
                y.duration = 0.0;
                y.profile.clear();
                y.delta_v.reset();
            } ) == "manoeuvres[0].duration" );
    // An impulse in ICRF takes x, y, z only.
    CHECK(
        with( []( ManoeuvreDescription& y )
              { y = ManoeuvreDescription{ .epoch = y.epoch, .frame = "icrf", .along_track = 1e-5 }; } ) ==
        "manoeuvres[0]" );
    // A model without the spacecraft block has no thrusters.
    {
        std::ofstream out{ dir / "plain.yaml" };
        out << dyn::write_model( guide_model() );
    }
    RunDescription plain = r_d;
    plain.model = dir / "plain.yaml";
    CHECK( path_of( plain ) == "manoeuvres[0].thruster" );
    std::filesystem::remove_all( dir );
}

// --- Spec 0027 tests 11 to 13: a burn across the arc's start or end (increment 3d)
// -------------------------------------------------------

TEST_CASE( "Run: a burn across the arc's start or end (spec 0027 tests 11 to 13)", "[estimation][run][burn]" )
{
    // The truth: the guide's orbit from midnight on 100 kg, 10 minutes at 1 N along-track from 11:55, to 18:00.
    const auto at = []( std::string_view hhmm ) { return gps( std::format( "2026-01-01T{}:00 GPS", hhmm ) ); };
    const auto seconds = []( std::int64_t s ) { return lunorbit::time_frames::Duration::from_seconds( s ); };
    const double c = standard_gravity * 220.0;
    const dyn::Model truth = truth_model();
    const Tdb midnight = tdb_of( at( "00:00" ) );
    const Tdb noon = tdb_of( at( "12:00" ) );
    const Tdb burn_start = tdb_of( at( "11:55" ) );
    const Tdb burn_end = burn_start + seconds( 600 );
    const std::vector< Tdb > boundaries{ burn_start, burn_end };
    std::vector< std::vector< Global > > p( boundaries.size() + 1 );
    for ( auto& piece : p )
    {
        for ( const double v : truth.parameters() )
        {
            piece.emplace_back( v );
        }
    }
    p[1][truth.parameter_index( "FT" ).value_or( 0 )] = Global{ 1e-3 };
    Vec6d x0;
    x0 << 6778.137, 0.0, 0.0, 0.0, 4.766, 6.009;
    lunorbit::Vec< Global, 6 > x;
    for ( int i = 0; i < 6; ++i )
    {
        x[i] = Global{ x0[i] };
    }
    const auto arc =
        dyn::propagate_segments(
            truth, midnight, x, p, boundaries, tdb_of( at( "18:00" ) ), dyn::Options{ .rtol = 1e-13, .atol = 1e-13 } )
            .value();
    const auto dir = fresh_directory( "burn_across" );
    std::filesystem::create_directories( dir );
    const auto write_fixes =
        [&]( std::string_view from, std::string_view to, const std::filesystem::path& file, std::uint64_t seed )
    {
        std::mt19937_64 rng{ seed };
        std::normal_distribution< double > normal;
        FixSet fixes{ .sigma_r = 2e-3 };
        for ( Gps e = at( from ); !( at( to ) < e ); e = e + seconds( 30 ) )
        {
            const Tdb tau = tdb_of( e );
            Vec6d fix = to_itrf( itrf_map( truth.earth_orientation(), tau ).value(), arc.values( tau ).value() );
            for ( int i = 0; i < 3; ++i )
            {
                fix[i] += 2e-3 * normal( rng );
            }
            fixes.epochs.push_back( e );
            fixes.positions.emplace_back( fix.head< 3 >() );
        }
        return write_fixes_csv( file, fixes ).has_value();
    };
    REQUIRE( write_fixes( "00:00", "12:00", dir / "morning.csv", 11 ) );
    REQUIRE( write_fixes( "12:00", "18:00", dir / "afternoon.csv", 12 ) );
    const auto write_model = [&]( double mass, const std::filesystem::path& file )
    {
        dyn::ModelDescription m = thruster_model();
        dyn::SpacecraftDescription craft = m.spacecraft.value_or( dyn::SpacecraftDescription{} );
        craft.mass = mass;
        m.spacecraft = craft;
        std::ofstream out{ file };
        out << dyn::write_model( m );
    };
    const double m_noon = 100.0 - 1e-3 * 300.0 / c; // the mass at noon, after the burn's first five minutes
    write_model( 100.0, dir / "model.yaml" );
    write_model( m_noon, dir / "model_noon.yaml" );

    // The burn as reported: its thrust 20 % low, with a sigma of 0.2 N on each component.
    const ManoeuvreDescription across{ .epoch = at( "11:55" ),
                                       .duration = 600.0,
                                       .thruster = "main",
                                       .thrust = ThrustVectorDescription{ .along_track = 0.8e-3 },
                                       .thrust_sigma = ThrustVectorDescription{
                                           .radial = 2e-4, .along_track = 2e-4, .cross_track = 2e-4 } };
    const std::filesystem::path examples{ LUNORBIT_EXAMPLES_DIR };
    const auto description = [&]( std::string_view name, std::string_view from, std::string_view to,
                                  const std::filesystem::path& model, const std::filesystem::path& fixes,
                                  const ManoeuvreDescription& burn )
    {
        RunDescription d = read_run( text_of( examples / "leo_od.yaml" ), "leo_od.yaml" ).value();
        d.name = name;
        d.model = model;
        d.arc.start = at( from );
        d.arc.end = at( to );
        d.fixes.files = { fixes };
        d.estimated = { { .name = "Cd" } };
        d.manoeuvres = { burn };
        PredictionDescription prediction = d.prediction.value_or( PredictionDescription{} );
        prediction.consider.clear(); // the covariance is the estimate's alone
        d.prediction = prediction;
        d.products.directory = dir / name;
        return d;
    };
    const lunorbit::Vec3d truth_thrust{ 0.0, 1e-3, 0.0 };
    const auto thrust_within = [&]( const FiniteBurnRecord& b )
    {
        for ( std::size_t i = 0; i < 3; ++i )
        {
            CHECK( std::abs( b.thrust[i] - truth_thrust[static_cast< Eigen::Index >( i )] ) < 3.0 * b.sigma[i] );
        }
    };

    // Test 11: the arc ends in the burn's middle; the prediction continues it with the estimate.
    const auto end_run =
        run( description( "across_end", "00:00", "12:00", dir / "model.yaml", dir / "morning.csv", across ) );
    INFO( ( end_run ? "" : std::format( "{}", end_run.error() ) ) );
    REQUIRE( end_run );
    REQUIRE( end_run->document.burns.size() == 1 );
    const FiniteBurnRecord& b11 = end_run->document.burns[0];
    UNSCOPED_INFO(
        "11: thrust [mN] " << b11.thrust[0] * 1e6 << ", " << b11.thrust[1] * 1e6 << ", " << b11.thrust[2] * 1e6
                           << "; sigma [mN] " << b11.sigma[0] * 1e6 << ", " << b11.sigma[1] * 1e6 << ", "
                           << b11.sigma[2] * 1e6 );
    CHECK( b11.estimated );
    CHECK_FALSE( b11.planned );
    CHECK( b11.continued );
    CHECK( b11.start == burn_start );
    CHECK( b11.end == burn_end );
    CHECK( b11.part_start == burn_start );
    CHECK( b11.part_end == burn_end );
    thrust_within( b11 );
    const double size11 = std::hypot( b11.thrust[0], b11.thrust[1], b11.thrust[2] );
    CHECK( std::abs( b11.propellant - size11 * 600.0 / c ) < 1e-12 ); // the two parts': the whole burn's
    CHECK( std::abs( b11.mass_after - ( 100.0 - b11.propellant ) ) < 1e-12 );
    CHECK( std::abs( b11.delta_v - c * std::log( 100.0 / b11.mass_after ) ) < 1e-15 );
    const Prediction* predicted = end_run->prediction ? &*end_run->prediction : nullptr;
    REQUIRE( predicted != nullptr );
    const Prediction& pr = *predicted;
    const auto error_of = [&]( const Prediction& q, const Tdb& t )
    {
        const Vec6d xt = arc.values( t ).value();
        return lunorbit::Vec3d{ ( q.state( t ).value() - xt ).head< 3 >() };
    };
    for ( const char* hhmm : { "12:05", "13:00", "15:00", "18:00" } )
    {
        const Tdb t = tdb_of( at( hhmm ) );
        const Vec6d xt = arc.values( t ).value();
        const auto rtn = dyn::rtn_axes( lunorbit::Vec3d{ xt.head< 3 >() }, lunorbit::Vec3d{ xt.tail< 3 >() } ).axes;
        const lunorbit::Mat3d covariance = pr.state_covariance( t ).value().topLeftCorner< 3, 3 >();
        const lunorbit::Vec3d e = error_of( pr, t );
        for ( const auto& axis : rtn )
        {
            const double sigma = std::sqrt( axis.dot( covariance * axis ) );
            UNSCOPED_INFO( hhmm << ": " << axis.dot( e ) * 1e3 << " m, sigma " << sigma * 1e3 << " m" );
            CHECK( std::abs( axis.dot( e ) ) < 3.0 * sigma );
        }
    }
    // The continuation by hand gives the run's prediction; the same part at its a priori (0.8 N) misses by more.
    const dyn::Model& m = *end_run->model;
    PredictionSettings s{ .from = pr.from, .to = pr.to };
    for ( const char* name : { "aR", "aT", "aN" } )
    {
        s.values[name] = 0.0;
    }
    s.burns = { { .start = noon,
                  .end = burn_end,
                  .parameters = { m.parameter_index( "thrust.main.R" ).value_or( 0 ),
                                  m.parameter_index( "thrust.main.T" ).value_or( 0 ),
                                  m.parameter_index( "thrust.main.N" ).value_or( 0 ) },
                  .thrust = lunorbit::Vec3d{ 0.0, 0.8e-3, 0.0 } } };
    const Prediction a_priori = predict( m, *end_run->od, s ).value();
    s.burns[0].continues = 0;
    const Prediction by_hand = predict( m, *end_run->od, s ).value();
    const Tdb evening = tdb_of( at( "18:00" ) );
    CHECK( ( by_hand.state( evening ).value() - pr.state( evening ).value() ).norm() < 1e-9 );
    UNSCOPED_INFO(
        "11: at 18:00 continued " << error_of( pr, evening ).norm() * 1e3 << " m, at the a priori "
                                  << error_of( a_priori, evening ).norm() * 1e3 << " m" );
    CHECK( error_of( a_priori, evening ).norm() > error_of( pr, evening ).norm() );

    // Test 12: the next arc starts in the burn's middle, with the mass at noon.
    RunDescription afternoon =
        description( "across_start", "12:00", "18:00", dir / "model_noon.yaml", dir / "afternoon.csv", across );
    afternoon.prediction.reset(); // the guide's model ends at midnight
    afternoon.products.oem.reset();
    const auto start_run = run( afternoon );
    INFO( ( start_run ? "" : std::format( "{}", start_run.error() ) ) );
    REQUIRE( start_run );
    REQUIRE( start_run->document.burns.size() == 1 );
    const FiniteBurnRecord& b12 = start_run->document.burns[0];
    UNSCOPED_INFO(
        "12: thrust [mN] " << b12.thrust[0] * 1e6 << ", " << b12.thrust[1] * 1e6 << ", " << b12.thrust[2] * 1e6
                           << "; sigma [mN] " << b12.sigma[0] * 1e6 << ", " << b12.sigma[1] * 1e6 << ", "
                           << b12.sigma[2] * 1e6 );
    CHECK( b12.estimated );
    CHECK_FALSE( b12.continued );
    CHECK( b12.start == burn_start );
    CHECK( b12.part_start == noon );
    CHECK( b12.part_end == burn_end );
    thrust_within( b12 );
    CHECK( std::abs( b12.mass_before - m_noon ) < 1e-12 );
    const double size12 = std::hypot( b12.thrust[0], b12.thrust[1], b12.thrust[2] );
    CHECK( std::abs( b12.propellant - size12 * ( burn_end - noon ).to_seconds() / c ) < 1e-12 ); // TDB seconds
    for ( std::size_t i = 0; i < 3; ++i )
    {
        CHECK( start_run->document.statistics.residual_rms_rtn[i] < 2.5e-3 );
    }

    // Test 13: (10), the a priori from the whole burn's dv executed, for its part from noon.
    std::vector< InputRecord > inputs;
    ManoeuvreDescription with_dv = across;
    const double dv = 6e-3; // km/s, about the burn's
    with_dv.delta_v = DeltaVDescription{ .value = dv, .sigma = 1e-3 };
    with_dv.thrust_sigma.reset();
    const auto prepared = detail::run_impl::prepare(
        description( "a_priori", "12:00", "18:00", dir / "model_noon.yaml", dir / "afternoon.csv", with_dv ), dir,
        inputs );
    REQUIRE( prepared );
    REQUIRE( prepared->burns.size() == 1 );
    const FiniteBurn& part = prepared->burns[0];
    CHECK( part.start == noon );
    CHECK( part.end == burn_end );
    const double f = part.thrust.norm();
    const double m_on = m_noon + f * 300.0 / c; // the mass at the burn's start
    CHECK( std::abs( f - c * m_on * ( 1.0 - std::exp( -dv / c ) ) / 600.0 ) < 1e-12 * f );
    // A burn starting at the arc's end is planned; one across the prediction's end is cut there, with its levels.
    ManoeuvreDescription late = across;
    late.epoch = at( "12:00" );
    late.duration = 300.0;
    inputs.clear();
    const auto planned = detail::run_impl::prepare(
        description( "planned_at_end", "00:00", "12:00", dir / "model.yaml", dir / "morning.csv", late ), dir, inputs );
    REQUIRE( planned );
    CHECK( planned->burns.empty() );
    REQUIRE( planned->planned_burns.size() == 1 );
    CHECK( planned->planned_burns[0].start == noon );
    CHECK_FALSE( planned->planned_burns[0].continues );
    ManoeuvreDescription beyond = across;
    beyond.epoch = at( "17:59" );
    beyond.profile = { { .until = 30.0, .level = 0.5 }, { .until = 570.0, .level = 1.0 }, { .level = 0.5 } };
    inputs.clear();
    const auto cut = detail::run_impl::prepare(
        description( "cut", "00:00", "12:00", dir / "model.yaml", dir / "morning.csv", beyond ), dir, inputs );
    REQUIRE( cut );
    REQUIRE( cut->planned_burns.size() == 1 );
    const FiniteBurn& tail = cut->planned_burns[0];
    CHECK( tail.end == tdb_of( at( "18:00" ) ) );
    REQUIRE( tail.levels.size() == 2 );
    CHECK( tail.levels[0].level == 0.5 );
    CHECK( tail.levels[1].until == tail.end );
    CHECK( tail.levels[1].level == 1.0 );
}

} // namespace lunorbit_unity_id
