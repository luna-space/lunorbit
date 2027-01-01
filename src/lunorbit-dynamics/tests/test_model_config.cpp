// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Model files and API parity (spec 0007 increment 2, tests 8-11 and 13): round trips, the slice model from a
// file, errors with file positions, the committed schema, and the optional span.
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <format>
#include <fstream>
#include <limits>
#include <optional>
#include <random>
#include <string>
#include <string_view>
#include <vector>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/model_config.hpp"
#include "lunorbit/dynamics/model.hpp"
#include "lunorbit/host/config/codec.hpp"
#include "lunorbit/host/config/describe.hpp"
#include "lunorbit/host/config/yaml.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/spk.hpp"

#include "slice_support.hpp"
#include "spk_test_support.hpp"

namespace lunorbit_unity_id
{

using Catch::Matchers::ContainsSubstring;
using Catch::Matchers::StartsWith;
using lunorbit::Vec6d;
using lunorbit::dynamics::BodyDescription;
using lunorbit::dynamics::DynamicsDescription;
using lunorbit::dynamics::ForceDescription;
using lunorbit::dynamics::ModelDescription;
using lunorbit::dynamics::ModelErrorKind;
using lunorbit::dynamics::ParameterDescription;
using lunorbit::dynamics::PointMass;
using lunorbit::dynamics::SpanDescription;
using lunorbit::dynamics::ThirdBody;
using lunorbit::dynamics::ZonalJ2;
using lunorbit::dynamics::test::slice_data;
using lunorbit::dynamics::test::slice_description;
using lunorbit::dynamics::test::Tdb;
using lunorbit::time_frames::Duration;
namespace cfg = lunorbit::config;
namespace tft = lunorbit::time_frames::test;

// Spec 0007 test 9: every member of every description type has a table entry (also checked wherever a table is
// used).
static_assert( cfg::complete< BodyDescription >() );
static_assert( cfg::complete< ParameterDescription >() );
static_assert( cfg::complete< PointMass >() );
static_assert( cfg::complete< ZonalJ2 >() );
static_assert( cfg::complete< ThirdBody >() );
static_assert( cfg::complete< SpanDescription >() );
static_assert( cfg::complete< DynamicsDescription >() );
static_assert( cfg::complete< ModelDescription >() );

namespace
{

bool identical( const Vec6d& a, const Vec6d& b )
{
    for ( Eigen::Index i = 0; i < 6; ++i )
    {
        if ( std::bit_cast< std::uint64_t >( a[i] ) != std::bit_cast< std::uint64_t >( b[i] ) )
        {
            return false;
        }
    }
    return true;
}

// A random orbit-like state.
Vec6d random_state( std::mt19937_64& rng )
{
    std::normal_distribution< double > normal{ 0.0, 1.0 };
    std::uniform_real_distribution< double > radius{ 6600.0, 45'000.0 };
    const lunorbit::Vec3d r{ normal( rng ), normal( rng ), normal( rng ) };
    const lunorbit::Vec3d v{ normal( rng ), normal( rng ), normal( rng ) };
    Vec6d x;
    x << radius( rng ) * r.normalized(), 5.0 * v.normalized();
    return x;
}

// A file in a fresh temporary directory.
std::filesystem::path write_temp( std::string_view name, std::string_view bytes )
{
    std::random_device device;
    const std::filesystem::path dir =
        std::filesystem::temp_directory_path() /
        std::format( "lunorbit_test_{:016x}", ( std::uint64_t{ device() } << 32 ) | device() );
    std::filesystem::create_directories( dir );
    const std::filesystem::path file = dir / name;
    std::ofstream out{ file, std::ios::binary };
    out.write( bytes.data(), static_cast< std::streamsize >( bytes.size() ) );
    return file;
}

// Random descriptions with every field set, including text that needs quoting and doubles over the full range.
class RandomDescription
{
public:
    explicit RandomDescription( std::uint64_t seed )
        : rng_( seed )
    {
    }

    ModelDescription operator()()
    {
        ModelDescription d;
        for ( std::size_t i = 0; i < pick( 3 ); ++i )
        {
            d.ephemerides.emplace_back( text() );
        }
        for ( std::size_t i = 0; i < pick( 4 ); ++i )
        {
            d.bodies.push_back(
                BodyDescription{ .name = text(),
                                 .naif_id = static_cast< std::int32_t >( rng_() ),
                                 .gm = number(),
                                 .radius = number(),
                                 .j2 = number() } );
        }
        for ( std::size_t i = 0; i < pick( 3 ); ++i )
        {
            d.parameters.push_back(
                ParameterDescription{
                    .name = text(), .value = pick( 4 ) == 0 ? std::numeric_limits< double >::infinity() : number() } );
        }
        d.dynamics.name = text();
        d.dynamics.center = text();
        if ( pick( 2 ) == 0 )
        {
            d.dynamics.span = SpanDescription{ .start = epoch(), .end = epoch() };
        }
        for ( std::size_t i = 0; i < pick( 5 ); ++i )
        {
            switch ( pick( 3 ) )
            {
            case 0:
                d.dynamics.forces.emplace_back( PointMass{ .body = text(), .scale = text() } );
                break;
            case 1:
                d.dynamics.forces.emplace_back( ZonalJ2{ .body = text(), .scale = text() } );
                break;
            default:
                d.dynamics.forces.emplace_back(
                    ThirdBody{ .body = text(), .scale = text(), .indirect_oblateness = pick( 2 ) == 0 } );
            }
        }
        return d;
    }

private:
    std::size_t pick( std::size_t n ) { return std::uniform_int_distribution< std::size_t >{ 0, n - 1 }( rng_ ); }

    std::string text()
    {
        static constexpr std::array< std::string_view, 16 > pool{
            "Earth", "",          "yes",         "1",      "-2.5e3",     "a: b",         "#c",  "null",
            "x y",   "tab\there", "line\nbreak", "Möbius", "de432s.bsp", "dir/file.bsp", "'q'", "2026-01-01"
        };
        return std::string{ pool[pick( pool.size() )] };
    }

    double number()
    {
        switch ( pick( 4 ) )
        {
        case 0:
            return 0.0;
        case 1:
            return -0.0;
        case 2:
            return std::bit_cast< double >( rng_() & 0x000f'ffff'ffff'ffffULL ); // subnormal
        default:
        {
            auto x = std::bit_cast< double >( rng_() );
            while ( !std::isfinite( x ) )
            {
                x = std::bit_cast< double >( rng_() );
            }
            return x;
        }
        }
    }

    Tdb epoch()
    {
        const auto seconds = std::uniform_int_distribution< std::int64_t >{ -3'000'000'000, 3'000'000'000 }( rng_ );
        const auto atto = std::uniform_int_distribution< std::int64_t >{ 0, 999'999'999'999'999'999 }( rng_ );
        const std::int64_t round = pick( 3 ) == 0 ? 1'000'000'000'000'000'000 : 1; // some whole seconds
        return Tdb::from_offset( Duration::from_parts( seconds, atto / round * round ) );
    }

    std::mt19937_64 rng_;
};

std::string text_of( const std::filesystem::path& file )
{
    return cfg::read_file( file ).value();
}

// The slice description with the file's relative ephemeris path, for comparison with slice_model.yaml.
ModelDescription slice_as_in_file()
{
    ModelDescription d = slice_description( "J2ThirdBody" );
    d.ephemerides = { "../../../../oracle/cache/de432s.bsp" };
    return d;
}

} // namespace

TEST_CASE( "Model files: random descriptions round trip bit for bit (spec 0007 test 8)", "[model][config]" )
{
    RandomDescription random{ 20261108 };
    for ( int k = 0; k < 1000; ++k )
    {
        const ModelDescription d = random();
        const std::string yaml = lunorbit::dynamics::write_model( d );
        INFO( yaml );
        const auto back = lunorbit::dynamics::read_model( yaml );
        if ( !back )
        {
            FAIL( std::format( "{}", back.error() ) );
        }
        CHECK( cfg::same( *back, d ) );
        CHECK( lunorbit::dynamics::write_model( *back ) == yaml );
    }
}

TEST_CASE( "Model files: the slice model from its file (spec 0007 test 8)", "[model][config]" )
{
    const auto d = lunorbit::dynamics::read_model( text_of( LUNORBIT_SLICE_MODEL_PATH ), "slice_model.yaml" );
    REQUIRE( d );
    CHECK( cfg::same( *d, slice_as_in_file() ) );

    // load_model: read, then build with paths relative to the file; right-hand sides bitwise equal to the model
    // built from the C++ description.
    const auto from_file = lunorbit::dynamics::load_model( LUNORBIT_SLICE_MODEL_PATH );
    if ( !from_file )
    {
        FAIL( std::format( "{}", from_file.error() ) );
    }
    const auto from_code = lunorbit::dynamics::build( slice_description( "J2ThirdBody" ) );
    REQUIRE( from_code );
    const auto f = from_file->dynamics();
    const auto g = from_code->dynamics();
    std::mt19937_64 rng{ 8 };
    std::uniform_real_distribution< double > offset{ 0.0, 11.0 * 86400.0 };
    for ( int k = 0; k < 1000; ++k )
    {
        const Vec6d x = random_state( rng );
        const double dt = offset( rng );
        const auto a = f( slice_data().t0, dt, x );
        const auto b = g( slice_data().t0, dt, x );
        REQUIRE( a );
        REQUIRE( b );
        CHECK( identical( *a, *b ) );
    }

    // Written back, it reads to the same description.
    const auto again = lunorbit::dynamics::read_model( lunorbit::dynamics::write_model( *d ) );
    REQUIRE( again );
    CHECK( cfg::same( *again, *d ) );
}

TEST_CASE( "Model files: errors give the file, line and column (spec 0007 test 10)", "[model][config]" )
{
    const std::string base = R"(schema_version: 1
ephemerides:
  - de432s.bsp
bodies:
  - name: Earth
    naif_id: 399
    gm: 398600.4415 km^3/s^2
    radius: 6378.1363 km
    j2: 1.0826359e-3
  - name: Moon
    naif_id: 301
    gm: 4902.800066 km^3/s^2
dynamics:
  center: Earth
  span:
    start: 2026-01-01T00:00:00 TDB
    end: 2026-01-02T00:00:00 TDB
  forces:
    - type: point_mass
      body: Earth
    - type: third_body
      body: Moon
)";
    REQUIRE( lunorbit::dynamics::read_model( base, "model.yaml" ) );
    const auto error = [&]( std::string_view from, std::string_view to )
    {
        std::string text = base;
        const std::size_t at = text.find( from );
        REQUIRE( at != std::string::npos );
        text.replace( at, from.size(), to );
        const auto d = lunorbit::dynamics::read_model( text, "model.yaml" );
        REQUIRE( !d );
        return std::format( "{}", d.error() );
    };

    CHECK_THAT(
        error( "  forces:\n", "  forces: [\n" ), StartsWith( "model.yaml:" ) && ContainsSubstring( "config.yaml: " ) );
    CHECK(
        error( "    j2: 1.0826359e-3\n", "    j2: 1.0826359e-3\n    mass: 1 kg\n" ) ==
        "model.yaml:10:5: config: bodies[0].mass: unknown key 'mass' (expected: name, naif_id, gm, radius, j2, "
        "shape)" );
    CHECK(
        error( "    naif_id: 301\n", "    naif_id: 301\n    naif_id: 302\n" ) ==
        "model.yaml:12:5: config: bodies[1].naif_id: duplicate key 'naif_id'" );
    CHECK( error( "    gm: 4902.800066 km^3/s^2\n", "" ) == "model.yaml:10:5: config: bodies[1]: missing key 'gm'" );
    CHECK(
        error(
            "    - type: point_mass\n      body: Earth\n    - type: third_body\n      body: Moon\n",
            "    type: point_mass\n" ) ==
        "model.yaml:18:3: config: dynamics.forces: expected a sequence, got a mapping" );
    CHECK(
        error( "naif_id: 301", "naif_id: 3x01" ) ==
        "model.yaml:11:14: config: bodies[1].naif_id: '3x01' is not an integer" );
    CHECK(
        error( "gm: 4902.800066 km^3/s^2", "gm: 4902.800066" ) ==
        "model.yaml:12:9: config: bodies[1].gm: '4902.800066' needs a unit of gravitational parameter (km^3/s^2)" );
    CHECK(
        error( "radius: 6378.1363 km", "radius: 6378.1363 s" ) ==
        "model.yaml:8:13: config: bodies[0].radius: unit 's' is a time, expected a length (km)" );
    CHECK(
        error( "radius: 6378.1363 km", "radius: 6378.1363 furlong" ) ==
        "model.yaml:8:13: config: bodies[0].radius: unit 'furlong': unknown symbol 'furlong'" );
    CHECK_THAT(
        error( "start: 2026-01-01", "start: 2026-13-01" ),
        StartsWith( "model.yaml:16:12: config: dynamics.span.start: " ) &&
            ContainsSubstring( "'2026-13-01T00:00:00 TDB'" ) );
    CHECK(
        error( "start: 2026-01-01T00:00:00 TDB", "start: 2026-01-01T00:00:00 UTC" ) ==
        "model.yaml:16:12: config: dynamics.span.start: '2026-01-01T00:00:00 UTC' is not an epoch in TDB "
        "(YYYY-MM-DDThh:mm:ss[.f] TDB, or days from 2000-01-01T00:00:00 TDB)" );
    CHECK(
        error( "type: third_body", "type: thirdbody" ) ==
        "model.yaml:21:13: config: dynamics.forces[1].type: unknown type 'thirdbody' (one of: point_mass, zonal_j2, "
        "third_body, spherical_harmonics, drag, solar_radiation_pressure, empirical, solid_tides, thrust, cr3bp, "
        "bicircular); did you mean 'third_body'?" );
    CHECK(
        error( "      body: Earth\n", "      body: Earth\n      indirect_oblateness: true\n" ) ==
        "model.yaml:21:7: config: dynamics.forces[0].indirect_oblateness: unknown key 'indirect_oblateness' "
        "(expected: body, scale)" );
    CHECK(
        error( "schema_version: 1", "schema_version: 2" ) ==
        "model.yaml:1:17: config: schema_version: version '2' is not supported; this reader reads version 1" );
    // A model may say its kind (spec 0032 increment 1.8), and then it must be the model's.
    CHECK(
        lunorbit::dynamics::read_model(
            "schema_version: 1\nkind: model\n" + base.substr( base.find( '\n' ) + 1 ), "model.yaml" ) );
    CHECK(
        error( "schema_version: 1\n", "schema_version: 1\nkind: run\n" ) ==
        "model.yaml:2:7: config: kind: expected kind 'model', got 'run'" );

    // Build errors through load_model point into the file too.
    const auto load_error = [&]( std::string_view from, std::string_view to )
    {
        std::string text = base;
        text.replace( text.find( from ), from.size(), to );
        const std::filesystem::path file = write_temp( "model.yaml", text );
        const auto m = lunorbit::dynamics::load_model( file );
        REQUIRE( !m );
        return std::pair{ file.string(), std::format( "{}", m.error() ) };
    };
    const auto [unknown_file, unknown] = load_error( "body: Moon", "body: Mon" );
    CHECK( unknown == unknown_file + ":22:13: dynamics.model: dynamics.forces[1].body: unknown body 'Mon'" );
    const auto [missing_file, missing] = load_error( "de432s.bsp", "no-such-file.bsp" );
    CHECK_THAT( missing, StartsWith( missing_file + ":3:5: dynamics.model: ephemerides[0]: cannot open" ) );
}

TEST_CASE( "Model files: the committed schema is current (spec 0007 tests 9 and 11)", "[model][config]" )
{
    const std::string schema = lunorbit::dynamics::model_schema();
    INFO( "regenerate: build/gcc/src/lunorbit-dynamics/tests/lunorbit_print_model_schema > schema/model.schema.json" );
    CHECK( text_of( LUNORBIT_MODEL_SCHEMA_PATH ) == schema );
    for ( const std::string_view key :
          { "ephemerides", "bodies", "parameters", "dynamics", "name", "naif_id", "gm", "radius", "j2", "value",
            "center", "span", "forces", "start", "end", "body", "scale", "indirect_oblateness" } )
    {
        CHECK( schema.find( std::format( "\"{}\": {{", key ) ) != std::string::npos );
    }
}

TEST_CASE( "Model without a span covers the ephemerides' common coverage (spec 0007 test 13)", "[model][config]" )
{
    ModelDescription open = slice_description( "J2ThirdBody" );
    open.dynamics.span.reset();
    const auto model = lunorbit::dynamics::build( open );
    REQUIRE( model );
    REQUIRE( model->span() );
    const SpanDescription span = model->span().value_or( SpanDescription{} );

    // de432s: every segment covers the same interval, so that is the common coverage.
    const auto segments = slice_data().kernels.segments();
    for ( const auto& s : segments )
    {
        REQUIRE( s.start == segments.front().start );
        REQUIRE( s.end == segments.front().end );
    }
    CHECK( lunorbit::time_frames::spk_et( span.start, 0.0 ) == segments.front().start );
    CHECK( lunorbit::time_frames::spk_et( span.end, 0.0 ) == segments.front().end );

    // Bitwise equal to the model with that span written out, inside and at the ends; OutOfSpan outside.
    ModelDescription closed = slice_description( "J2ThirdBody" );
    closed.dynamics.span = span;
    const auto explicit_span = lunorbit::dynamics::build( closed );
    REQUIRE( explicit_span );
    const auto f = model->dynamics();
    const auto g = explicit_span->dynamics();
    std::mt19937_64 rng{ 13 };
    const double length = ( span.end - span.start ).to_seconds();
    std::uniform_real_distribution< double > offset{ 0.0, length };
    for ( int k = 0; k < 500; ++k )
    {
        const Vec6d x = random_state( rng );
        double dt = offset( rng ); // and both ends
        if ( k < 2 )
        {
            dt = k == 0 ? 0.0 : length;
        }
        const auto a = f( span.start, dt, x );
        const auto b = g( span.start, dt, x );
        REQUIRE( a );
        REQUIRE( b );
        CHECK( identical( *a, *b ) );
    }
    const Vec6d x = random_state( rng );
    CHECK( f( span.start, -1.0, x ).error().kind == ModelErrorKind::OutOfSpan );
    CHECK( f( span.end, 1.0, x ).error().kind == ModelErrorKind::OutOfSpan );

    // Without third bodies and without a span: no limit.
    ModelDescription two_body = slice_description( "TwoBodyJ2" );
    two_body.dynamics.span.reset();
    two_body.ephemerides.clear();
    const auto unlimited = lunorbit::dynamics::build( two_body );
    REQUIRE( unlimited );
    CHECK( !unlimited->span() );
    const auto h = unlimited->dynamics();
    const auto now = h( slice_data().t0, 0.0, x );
    const auto later = h( slice_data().t0 + Duration::from_days( 365 * 500 ), 0.0, x );
    REQUIRE( now );
    REQUIRE( later );
    CHECK( identical( *now, *later ) );
}

TEST_CASE( "Model without a span: coverage with gaps needs a span (spec 0007 test 13)", "[model][config]" )
{
    // Synthetic kernels (ET seconds): the Moon in two pieces with a gap; the Sun only after the gap.
    const auto segment = []( std::int32_t target, double start, double end )
    {
        tft::TestSegment s{
            .target = target, .center = 399, .frame = 1, .type = 2, .start = start, .end = end, .data = {}
        };
        s.data = tft::chebyshev_data(
            start, end - start, 1, 2, 3, []( std::size_t, std::size_t c, std::size_t k )
            { return k == 0 ? 384'000.0 * static_cast< double >( c + 1 ) : 1.0; } );
        return s;
    };
    const auto kernel = [&]( const std::vector< tft::TestSegment >& segments )
    {
        const auto bytes = tft::write_spk( segments, lunorbit::time_frames::ByteOrder::Little );
        return write_temp(
            "synthetic.bsp",
            std::string_view{ reinterpret_cast< const char* >( bytes.data() ), // NOLINT(*-reinterpret-cast)
                              bytes.size() } );
    };
    const auto description = [&]( const std::filesystem::path& file, bool with_sun )
    {
        ModelDescription d;
        d.ephemerides = { file };
        d.bodies = { BodyDescription{ .name = "Earth", .naif_id = 399, .gm = 398600.4415 },
                     BodyDescription{ .name = "Moon", .naif_id = 301, .gm = 4902.800066 },
                     BodyDescription{ .name = "Sun", .naif_id = 10, .gm = 1.3271244004193938e11 } };
        d.dynamics.center = "Earth";
        d.dynamics.forces = { PointMass{ .body = "Earth" }, ThirdBody{ .body = "Moon" } };
        if ( with_sun )
        {
            d.dynamics.forces.emplace_back( ThirdBody{ .body = "Sun" } );
        }
        return d;
    };
    const std::string prefix = "dynamics.model: dynamics.span: no span given, and the ephemerides ";

    const auto gap =
        kernel( { segment( 301, 0.0, 400.0 ), segment( 301, 600.0, 1000.0 ), segment( 10, 600.0, 1000.0 ) } );
    const auto two = lunorbit::dynamics::build( description( gap, false ) );
    REQUIRE( !two );
    CHECK(
        std::format( "{}", two.error() ) ==
        prefix + "cover 'Moon' w.r.t. 'Earth' in 2 separate intervals; give a span" );

    // With the Sun, the common coverage is one interval again: [600, 1000].
    const auto one = lunorbit::dynamics::build( description( gap, true ) );
    REQUIRE( one );
    CHECK( lunorbit::time_frames::spk_et( one->span().value_or( SpanDescription{} ).start, 0.0 ) == 600.0 );
    CHECK( lunorbit::time_frames::spk_et( one->span().value_or( SpanDescription{} ).end, 0.0 ) == 1000.0 );

    // A span inside one piece builds.
    ModelDescription inside = description( gap, false );
    inside.dynamics.span = SpanDescription{ .start = tft::at_et( 100.0 ), .end = tft::at_et( 300.0 ) };
    CHECK( lunorbit::dynamics::build( inside ) );

    // Touching pieces merge into one interval.
    const auto touching = kernel( { segment( 301, 0.0, 400.0 ), segment( 301, 400.0, 1000.0 ) } );
    const auto merged = lunorbit::dynamics::build( description( touching, false ) );
    REQUIRE( merged );
    CHECK( lunorbit::time_frames::spk_et( merged->span().value_or( SpanDescription{} ).end, 0.0 ) == 1000.0 );

    const auto apart = kernel( { segment( 301, 0.0, 400.0 ), segment( 10, 600.0, 1000.0 ) } );
    const auto none = lunorbit::dynamics::build( description( apart, true ) );
    REQUIRE( !none );
    CHECK( std::format( "{}", none.error() ) == prefix + "have no common coverage of 'Moon', 'Sun' w.r.t. 'Earth'" );
}

} // namespace lunorbit_unity_id
