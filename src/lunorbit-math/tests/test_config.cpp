// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Configuration layer (spec 0007, "Files and API parity"; tests 9, 10 and 12 for the generic parts): units,
// the YAML reader and writers, the field-table codec and the schema, on small test types.
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <limits>
#include <numbers>
#include <optional>
#include <random>
#include <string>
#include <string_view>
#include <tuple>
#include <variant>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/host/config/codec.hpp"
#include "lunorbit/host/config/describe.hpp"
#include "lunorbit/host/config/emit.hpp"
#include "lunorbit/host/config/node.hpp"
#include "lunorbit/host/config/schema.hpp"
#include "lunorbit/host/config/units.hpp"
#include "lunorbit/host/config/yaml.hpp"
#include "lunorbit/host/config/yaml_style.hpp"
#include "lunorbit/host/error.hpp"

namespace lunorbit_unity_id
{

namespace cfg = lunorbit::config;

namespace
{
namespace test
{

// NOLINTBEGIN(readability-redundant-member-init)
struct Circle
{
    double radius{ 0.0 };
};

struct Square
{
    double side{ 0.0 };
    bool filled{ false };
};

struct Thing
{
    std::string name{};
    std::int32_t id{ 0 };
    double mass{ 0.0 };
    double ratio{ 1.0 };
    std::optional< std::string > note{};
    std::vector< std::string > tags{};
    std::filesystem::path file{};
    std::vector< std::variant< Circle, Square > > shapes{};
};

struct Incomplete // one member has no table entry
{
    std::string name{};
    double value{ 0.0 };
};
// NOLINTEND(readability-redundant-member-init)

} // namespace test
} // namespace

} // namespace lunorbit_unity_id

template<>
struct lunorbit::config::Describe< lunorbit_unity_id::test::Circle >
{
    static constexpr std::string_view name = "Circle";
    static constexpr std::string_view doc = "A circle.";
    static constexpr std::string_view tag = "circle";
    static constexpr auto fields =
        std::tuple{ field( "radius", &lunorbit_unity_id::test::Circle::radius, "Radius.", units::length ) };
};

template<>
struct lunorbit::config::Describe< lunorbit_unity_id::test::Square >
{
    static constexpr std::string_view name = "Square";
    static constexpr std::string_view doc = "A square.";
    static constexpr std::string_view tag = "square";
    static constexpr auto fields = std::tuple{
        field( "side", &lunorbit_unity_id::test::Square::side, "Side.", units::length ),
        field( "filled", &lunorbit_unity_id::test::Square::filled, "Filled or not." ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit_unity_id::test::Thing >
{
    static constexpr std::string_view name = "Thing";
    static constexpr std::string_view doc = "A thing.";
    static constexpr auto fields = std::tuple{
        field( "name", &lunorbit_unity_id::test::Thing::name, "Name." ),
        field( "id", &lunorbit_unity_id::test::Thing::id, "Identifier." ),
        field( "mass", &lunorbit_unity_id::test::Thing::mass, "Mass.", units::mass ),
        field( "ratio", &lunorbit_unity_id::test::Thing::ratio, "A plain number." ).optional(),
        field( "note", &lunorbit_unity_id::test::Thing::note, "A note." ),
        field( "tags", &lunorbit_unity_id::test::Thing::tags, "Tags." ).optional(),
        field( "file", &lunorbit_unity_id::test::Thing::file, "A file." ).optional(),
        field( "shapes", &lunorbit_unity_id::test::Thing::shapes, "Shapes." ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit_unity_id::test::Incomplete >
{
    static constexpr std::string_view name = "Incomplete";
    static constexpr std::string_view doc = "Missing an entry.";
    static constexpr auto fields = std::tuple{ field( "name", &lunorbit_unity_id::test::Incomplete::name, "Name." ) };
};

namespace lunorbit_unity_id
{

namespace
{

static_assert( cfg::complete< test::Thing >() );
static_assert( cfg::complete< test::Square >() );
static_assert( !cfg::complete< test::Incomplete >() );

[[nodiscard]] std::uint64_t bits( double x )
{
    return std::bit_cast< std::uint64_t >( x );
}

// Reads a test::Thing document; the error as "source: path: message".
[[nodiscard]] std::expected< test::Thing, std::string > read_thing( std::string_view yaml )
{
    const auto tree = cfg::parse_yaml( yaml, "thing.yaml" );
    if ( !tree )
    {
        return std::unexpected{ std::format( "{}", tree.error() ) };
    }
    cfg::ReadContext c{ .file = "thing.yaml" };
    auto t = cfg::read_document< test::Thing >( *tree, 1, c );
    if ( !t )
    {
        return std::unexpected{ std::format( "{}", t.error() ) };
    }
    return *t;
}

} // namespace

TEST_CASE( "units: symbols, powers and dimensions (spec 0007 test 12)", "[config]" )
{
    const auto f = []( std::string_view u ) { return cfg::parse_unit( u ).value(); };
    CHECK( f( "km" ).dimension == cfg::units::length.dimension );
    CHECK( f( "km" ).decimal_exponent == 0 );
    CHECK( f( "m" ).decimal_exponent == -3 );
    CHECK( f( "km^3/s^2" ).dimension == cfg::units::gravitational_parameter.dimension );
    CHECK( f( "m^3/s^2" ).decimal_exponent == -9 );
    CHECK( f( "km*s^-1" ).dimension == cfg::units::velocity.dimension );
    CHECK( f( "m/s" ).dimension == cfg::units::velocity.dimension );
    CHECK( f( "g" ).decimal_exponent == -3 );
    CHECK( f( "d" ).other == 86400.0L );
    CHECK( f( "h/min" ).dimension == cfg::Dimension{} );
    CHECK( f( "h/min" ).other == 60.0L );
    CHECK( f( "au" ).other == 149597870.7L );

    const cfg::Unit& gm = cfg::units::gravitational_parameter;
    CHECK( bits( cfg::parse_quantity( "398600.4415 km^3/s^2", gm ).value() ) == bits( 398600.4415 ) );
    // Decimal prefixes go into the exponent of the text: one rounding, as if written in km^3/s^2.
    CHECK( bits( cfg::parse_quantity( "398600441500000 m^3/s^2", gm ).value() ) == bits( 398600.4415 ) );
    CHECK( bits( cfg::parse_quantity( "3.986004415e14 m^3/s^2", gm ).value() ) == bits( 398600.4415 ) );
    CHECK( cfg::parse_quantity( "1 d", cfg::units::time ).value() == 86400.0 );
    CHECK(
        cfg::parse_quantity( "90 deg", cfg::units::angle ).value() ==
        static_cast< double >( 90.0L * std::numbers::pi_v< long double > / 180.0L ) );
    CHECK( cfg::parse_quantity( "+2.5e-1 km", cfg::units::length ).value() == 0.25 );
    CHECK( cfg::parse_quantity( "7.5  km/s", cfg::units::velocity ).value() == 7.5 );

    CHECK(
        cfg::parse_quantity( "398600.4415", gm ).error() ==
        "'398600.4415' needs a unit of gravitational parameter (km^3/s^2)" );
    CHECK(
        cfg::parse_quantity( "1 km", gm ).error() ==
        "unit 'km' is a length, expected a gravitational parameter (km^3/s^2)" );
    CHECK(
        cfg::parse_quantity( "1 km^3/s", gm ).error() ==
        "unit 'km^3/s' is a L^3 T^-1, expected a gravitational parameter (km^3/s^2)" );
    CHECK(
        cfg::parse_quantity( "1 furlong", cfg::units::length ).error() == "unit 'furlong': unknown symbol 'furlong'" );
    CHECK( cfg::parse_quantity( "1 km/s/s", cfg::units::length ).error().starts_with( "unit 'km/s/s': expected" ) );
    CHECK( cfg::parse_quantity( "1 km^", cfg::units::length ).error() == "unit 'km^': bad power after 'km^'" );
    CHECK( cfg::parse_quantity( "1 km*", cfg::units::length ).error() == "unit 'km*' is incomplete" );
    CHECK( cfg::parse_quantity( "1e400 km", cfg::units::length ).error() == "'1e400' is out of the range of double" );
    CHECK( cfg::parse_quantity( "x km", cfg::units::length ).error() == "'x' is not a number" );
    CHECK( cfg::parse_quantity( ".inf km", cfg::units::length ).error() == "'.inf' is not a number" );
}

TEST_CASE( "units: a value in the reader's unit (spec 0007 test 12, revision 7)", "[config]" )
{
    const auto in = []( std::string_view text, std::string_view unit ) { return cfg::parse_quantity_in( text, unit ); };
    CHECK( in( "53 deg", "deg" ).value() == 53.0 );
    CHECK( in( "53.5 deg", "deg" ).value() == 53.5 );
    CHECK( in( "0.3 N", "mN" ).value() == 300.0 );
    CHECK( in( "15 mN", "mN" ).value() == 15.0 );
    CHECK( in( "15 mN", "kN" ).value() == 1.5e-5 );
    CHECK( in( "42164137 m", "km" ).value() == 42164.137 );
    CHECK( in( "1 m", "m" ).value() == 1.0 );
    CHECK( in( "1 d", "h" ).value() == 24.0 );
    CHECK( in( "1500 s", "s" ).value() == 1500.0 );
    CHECK( in( "7.5 km/s", "m/s" ).value() == 7500.0 );
    // Not decimal: deg to rad in extended precision, rounded once.
    CHECK(
        bits( in( "90 deg", "rad" ).value() ) == bits( cfg::parse_quantity( "90 deg", cfg::units::angle ).value() ) );
    CHECK( in( "1 rad", "deg" ).value() == static_cast< double >( 180.0L / std::numbers::pi_v< long double > ) );
    // The internal unit gives parse_quantity's value, bit for bit.
    CHECK( bits( in( "3.986004415e14 m^3/s^2", "km^3/s^2" ).value() ) == bits( 398600.4415 ) );
    CHECK( in( "500", "km" ).error() == "'500' needs a unit of length (km)" );
    CHECK( in( "500 km", "deg" ).error() == "unit 'km' is a length, expected an angle (deg)" );
    CHECK( in( "500 km", "furlong" ).error() == "unit 'furlong': unknown symbol 'furlong'" );
    CHECK( in( "x km", "km" ).error() == "'x' is not a number" );
}

TEST_CASE( "YAML: tree, positions and errors", "[config]" )
{
    const auto tree = cfg::parse_yaml( "a: 1\nb:\n  - x\n  - 'y'\nc:\n  d: ~\n  e:\n", "t.yaml" ).value();
    REQUIRE( tree.kind == cfg::NodeKind::Map );
    REQUIRE( tree.entries.size() == 3 );
    CHECK( tree.entries[0].key == "a" );
    CHECK( tree.entries[0].position.line == 1 );
    CHECK( tree.entries[0].position.column == 1 );
    CHECK( tree.entries[0].value.scalar == "1" );
    CHECK( !tree.entries[0].value.quoted );
    CHECK( tree.entries[0].value.position.line == 1 );
    CHECK( tree.entries[0].value.position.column == 4 );
    const cfg::Node& b = tree.entries[1].value;
    REQUIRE( b.kind == cfg::NodeKind::Seq );
    CHECK( b.items[1].scalar == "y" );
    CHECK( b.items[1].quoted );
    CHECK( b.items[1].position.line == 4 );
    const cfg::Node& c = tree.entries[2].value;
    CHECK( c.entries[0].value.kind == cfg::NodeKind::Null );
    CHECK( c.entries[1].value.kind == cfg::NodeKind::Null );
    CHECK( c.entries[1].position.line == 7 );
    CHECK( c.entries[1].position.column == 3 );

    const auto bad = cfg::parse_yaml( "a: 1\nb: [1, 2\n", "bad.yaml" );
    REQUIRE( !bad );
    CHECK( bad.error().source == "bad.yaml:3:1" );
    CHECK( bad.error().message == "missing terminating ]" );
    CHECK( bad.error().component == "config.yaml" );

    CHECK( !cfg::parse_yaml( "a: &x 1\nb: *x\n" ) );
    CHECK( !cfg::parse_yaml( "a: !!str 1\n" ) );
    CHECK( !cfg::parse_yaml( "a: 1\n---\nb: 2\n" ) );
}

TEST_CASE( "result documents: the engine's version under its former name (ADR-0034)", "[config]" )
{
    const auto tree = cfg::parse_result( "ngfd_version: 0.65.0\nrun:\n  ngfd_version: kept\n" ).value();
    REQUIRE( tree.entries.size() == 2 );
    CHECK( tree.entries[0].key == "engine_version" );
    CHECK( tree.entries[0].value.scalar == "0.65.0" );
    CHECK( tree.entries[1].value.entries[0].key == "ngfd_version" );
    CHECK( cfg::parse_result( "engine_version: 0.66.0\n" ).value().entries[0].key == "engine_version" );
    CHECK( !cfg::parse_result( "a: [1, 2\n" ) );
}

TEST_CASE( "YAML: where flow style is used (spec 0032 section 8.4)", "[config]" )
{
    CHECK( cfg::flow_style( "a: 1\nb:\n  - x\n  - c: 2\n" ).value().empty() );
    // The value of a key is placed at its key; an inner flow node after the one holding it.
    const auto at = cfg::flow_style( "a: {b: 1}\nc:\n  - [1, [2, 3]]\n  - d: []\n" ).value();
    REQUIRE( at.size() == 4 );
    CHECK( at[0].line == 1 );
    CHECK( at[0].column == 1 );
    CHECK( at[1].line == 3 );
    CHECK( at[2].line == 3 );
    CHECK( at[3].line == 4 );
    const auto bad = cfg::flow_style( "a: [1\n", "bad.yaml" );
    REQUIRE( !bad );
    CHECK( bad.error().source.starts_with( "bad.yaml:" ) );
}

TEST_CASE( "YAML writer: strings read back unchanged", "[config]" )
{
    std::mt19937_64 rng{ 20261108 };
    const std::string alphabet = "aZ09 -_:#'\"{}[],.&*!|>%@`?~\\\t\n+eE";
    const std::array< std::string, 24 > specials{ "",
                                                  " ",
                                                  "true",
                                                  "no",
                                                  "Off",
                                                  "null",
                                                  "~",
                                                  "1",
                                                  "-1.5e3",
                                                  ".inf",
                                                  "0x1F",
                                                  "1:30",
                                                  "2026-01-01",
                                                  "2026-01-01T00:00:00",
                                                  "2026-01-01T00:00:00 TDB",
                                                  "- x",
                                                  "a: b",
                                                  "a #b",
                                                  "#a",
                                                  "a:",
                                                  "'q'",
                                                  "\"q\"",
                                                  "multi\nline",
                                                  "tab\there" };
    for ( std::size_t k = 0; k < 2000; ++k )
    {
        std::string s;
        if ( k < specials.size() )
        {
            s = specials[k];
        }
        else
        {
            const auto n = std::uniform_int_distribution< std::size_t >{ 0, 8 }( rng );
            for ( std::size_t i = 0; i < n; ++i )
            {
                s += alphabet[std::uniform_int_distribution< std::size_t >{ 0, alphabet.size() - 1 }( rng )];
            }
        }
        cfg::Node doc = cfg::map();
        cfg::add( doc, "key", cfg::quoted( s ) );
        cfg::add( doc, s.empty() ? "empty" : s, cfg::quoted( "v" ) );
        cfg::Node& list = cfg::add( doc, "list", cfg::seq() );
        list.items.push_back( cfg::quoted( s ) );
        const std::string yaml = cfg::emit_yaml( doc );
        INFO( "string: [" << s << "]\n" << yaml );
        const auto back = cfg::parse_yaml( yaml ).value();
        REQUIRE( back.entries.size() == 3 );
        CHECK( back.entries[0].value.kind == cfg::NodeKind::Scalar );
        CHECK( back.entries[0].value.scalar == s );
        CHECK( back.entries[1].key == ( s.empty() ? "empty" : s ) );
        CHECK( back.entries[2].value.items[0].scalar == s );
        // Typed-looking text is quoted, so a YAML 1.1 or 1.2 reader keeps it a string.
        if ( cfg::resolves_as_non_string( s ) )
        {
            CHECK( back.entries[0].value.quoted );
        }
    }
}

TEST_CASE( "YAML writer: no quotes where none are needed", "[config]" )
{
    cfg::Node doc = cfg::map();
    const std::array< std::string, 6 > plain{
        "-70320.26819645052 km | 400 km", "-2.1e-12 km/s", "-.5 deg", "-x + y", "~ 3 km", "../universes/moon.yaml"
    };
    for ( const std::string& s : plain )
    {
        cfg::add( doc, std::format( "k{}", doc.entries.size() ), cfg::quoted( s ) );
    }
    for ( const std::string key : { "x", "y", "n" } )
    {
        cfg::add( doc, key, cfg::quoted( "0 km" ) );
    }
    cfg::Node& list = cfg::add( doc, "list", cfg::seq() );
    list.items.push_back( cfg::quoted( "-5 km" ) );
    const std::string yaml = cfg::emit_yaml( doc );
    INFO( yaml );
    CHECK( !yaml.contains( '"' ) );
    CHECK( yaml.starts_with( "k0: -70320.26819645052 km | 400 km\n" ) );
    CHECK( yaml.contains( "\ny: 0 km\n" ) );
    CHECK( yaml.ends_with( "list:\n  - -5 km\n" ) );
    const auto back = cfg::parse_yaml( yaml ).value();
    REQUIRE( back.entries.size() == plain.size() + 4 );
    for ( std::size_t k = 0; k < plain.size(); ++k )
    {
        CHECK( back.entries[k].value.scalar == plain[k] );
    }
    CHECK( back.entries[plain.size() + 1].key == "y" );
    CHECK( back.entries.back().value.items[0].scalar == "-5 km" );

    // What YAML would read as something else keeps them: a list's item, a document's start, a number, a boolean.
    for ( const std::string s : { "- 5 km", "-", "--- x", "-5", "y", "on" } )
    {
        INFO( "string: [" << s << "]" );
        cfg::Node one = cfg::map();
        cfg::add( one, "key", cfg::quoted( s ) );
        CHECK( cfg::emit_yaml( one ) == std::format( "key: \"{}\"\n", s ) );
    }
    cfg::Node on = cfg::map();
    cfg::add( on, "on", cfg::quoted( "v" ) );
    CHECK( cfg::emit_yaml( on ) == "\"on\": v\n" );
}

TEST_CASE( "codec: read, write and compare through the field table", "[config]" )
{
    const std::string_view yaml = R"(schema_version: 1
name: probe
id: -42
mass: 2000 kg
note: "1.5"
tags:
  - a
  - "true"
file: data/x.bsp
shapes:
  - type: circle
    radius: 1500 m
  - type: square
    side: 2 km
    filled: true
)";
    const test::Thing t = read_thing( yaml ).value();
    CHECK( t.name == "probe" );
    CHECK( t.id == -42 );
    CHECK( t.mass == 2000.0 );
    CHECK( t.ratio == 1.0 );
    CHECK( t.note == std::optional< std::string >{ "1.5" } );
    CHECK( t.tags == std::vector< std::string >{ "a", "true" } );
    CHECK( t.file == std::filesystem::path{ "data/x.bsp" } );
    REQUIRE( t.shapes.size() == 2 );
    CHECK( std::get< test::Circle >( t.shapes[0] ).radius == 1.5 );
    CHECK( std::get< test::Square >( t.shapes[1] ).filled );

    // Written: internal units, defaults omitted, typed-looking text quoted; reads back to the same value.
    const std::string written = cfg::emit_yaml( cfg::write_document( t, 1 ) );
    CHECK( written == R"(schema_version: 1
name: probe
id: -42
mass: 2000 kg
note: "1.5"
tags:
  - a
  - "true"
file: data/x.bsp
shapes:
  - type: circle
    radius: 1.5 km
  - type: square
    side: 2 km
    filled: true
)" );
    CHECK( cfg::same( read_thing( written ).value(), t ) );

    test::Thing u = t;
    u.ratio = -0.0;
    CHECK( !cfg::same( u, t ) ); // -0.0 differs bitwise from the default 1.0, and from 0.0
    const test::Thing back = read_thing( cfg::emit_yaml( cfg::write_document( u, 1 ) ) ).value();
    CHECK( bits( back.ratio ) == bits( -0.0 ) );
}

TEST_CASE( "codec: round trip of random values (spec 0007 test 8, generic part)", "[config]" )
{
    std::mt19937_64 rng{ 7 };
    const auto random_double = [&]()
    {
        auto x = std::bit_cast< double >( rng() );
        while ( !std::isfinite( x ) )
        {
            x = std::bit_cast< double >( rng() );
        }
        return x;
    };
    for ( int k = 0; k < 500; ++k )
    {
        test::Thing t;
        t.name = std::format( "n{}", rng() % 1000 );
        t.id = static_cast< std::int32_t >( rng() );
        t.mass = random_double();
        t.ratio = k % 3 == 0 ? std::numeric_limits< double >::infinity() : random_double();
        if ( k % 2 == 0 )
        {
            t.note = std::format( "{}", rng() % 7 ); // digits only: must be quoted to stay text
        }
        for ( std::uint64_t i = 0; i < rng() % 3; ++i )
        {
            t.tags.emplace_back( i == 0 ? "yes" : "x y" );
        }
        if ( k % 5 == 0 )
        {
            t.shapes.emplace_back( test::Circle{ .radius = random_double() } );
            t.shapes.emplace_back( test::Square{ .side = 5e-324, .filled = k % 2 == 0 } );
        }
        const std::string yaml = cfg::emit_yaml( cfg::write_document( t, 1 ) );
        INFO( yaml );
        const auto back = read_thing( yaml );
        REQUIRE( back );
        CHECK( cfg::same( *back, t ) );
    }
}

TEST_CASE( "codec: errors name the entry and its position (spec 0007 test 10, generic part)", "[config]" )
{
    const auto error = []( std::string_view yaml ) { return read_thing( yaml ).error(); };
    const std::string head = "schema_version: 1\nname: probe\nid: 1\n";
    CHECK(
        error( head + "mass: 1 kg\nnote: x\nsize: 3\n" ) ==
        "thing.yaml:6:1: config: size: unknown key 'size' (expected: name, id, mass, ratio, note, tags, file, "
        "shapes)" );
    CHECK( error( head + "mass: 1 kg\nname: other\n" ) == "thing.yaml:5:1: config: name: duplicate key 'name'" );
    CHECK( error( head + "note: x\n" ) == "thing.yaml:1:1: config: missing key 'mass'" );
    CHECK( error( head + "mass: 1\n" ) == "thing.yaml:4:7: config: mass: '1' needs a unit of mass (kg)" );
    CHECK(
        error( head + "mass: 1 km\n" ) == "thing.yaml:4:7: config: mass: unit 'km' is a length, expected a mass (kg)" );
    CHECK(
        error( "schema_version: 1\nname: probe\nid: 1.5\nmass: 1 kg\n" ) ==
        "thing.yaml:3:5: config: id: '1.5' is not an integer" );
    CHECK(
        error( "schema_version: 1\nname: probe\nid: \"1\"\nmass: 1 kg\n" ) ==
        "thing.yaml:3:6: config: id: expected an integer, got the text \"1\"" );
    CHECK(
        error( "schema_version: 1\nname: 12\nid: 1\nmass: 1 kg\n" ) ==
        "thing.yaml:2:7: config: name: '12' does not read as text in YAML; write it in quotes" );
    CHECK(
        error( "schema_version: 1\nname:\n  - x\nid: 1\nmass: 1 kg\n" ) ==
        "thing.yaml:2:1: config: name: expected text, got a sequence" ); // a container: its key's position
    CHECK( error( head + "mass: 1 kg\nratio: 1x\n" ) == "thing.yaml:5:8: config: ratio: '1x' is not a number" );
    CHECK(
        error( head + "mass: 1 kg\nshapes:\n  - type: triangle\n" ) ==
        "thing.yaml:6:11: config: shapes[0].type: unknown type 'triangle' (one of: circle, square)" );
    CHECK(
        error( head + "mass: 1 kg\nshapes:\n  - type: circle\n    side: 1 km\n" ) ==
        "thing.yaml:7:5: config: shapes[0].side: unknown key 'side' (expected: radius)" );
    CHECK(
        error( head + "mass: 1 kg\nshapes:\n  - radius: 1 km\n" ) ==
        "thing.yaml:6:5: config: shapes[0]: missing key 'type' (one of: circle, square)" );
    CHECK(
        error( "schema_version: 2\nname: probe\n" ) ==
        "thing.yaml:1:17: config: schema_version: version '2' is not supported; this reader reads version 1" );
    CHECK( error( "name: probe\n" ) == "thing.yaml:1:1: config: missing key 'schema_version'" );
    CHECK( error( "- a\n" ) == "thing.yaml:1:1: config: expected a mapping at the top, got a sequence" );

    // Errors from a later stage carry a path; the context finds the nearest recorded position.
    const auto tree = cfg::parse_yaml( head + "mass: 1 kg\nshapes:\n  - type: circle\n    radius: 1 km\n" ).value();
    cfg::ReadContext c{ .file = "thing.yaml" };
    REQUIRE( cfg::read_document< test::Thing >( tree, 1, c ) );
    const lunorbit::Error later =
        c.locate( lunorbit::Error{ .component = "x", .message = "m", .path = "shapes[0].radius" } );
    CHECK( later.source == "thing.yaml:7:13" );
    CHECK(
        c.locate( lunorbit::Error{ .component = "x", .message = "m", .path = "shapes[0].colour" } ).source ==
        "thing.yaml:6:5" );
}

TEST_CASE( "schema: generated from the field table", "[config]" )
{
    const std::string s = cfg::document_schema< test::Thing >( "Test thing", 1 );
    CHECK( s.starts_with( "{\n  \"$schema\": \"https://json-schema.org/draft/2020-12/schema\",\n" ) );
    CHECK( s.find( R"("required": [ "schema_version", "name", "id", "mass" ])" ) != std::string::npos );
    CHECK( s.find( R"("additionalProperties": false)" ) != std::string::npos );
    CHECK( s.find( R"("$ref": "#/$defs/Circle")" ) != std::string::npos );
    CHECK( s.find( R"("const": "square")" ) != std::string::npos );
    CHECK( s.find( R"("description": "Mass. Unit: kg or another unit of mass.")" ) != std::string::npos );
    CHECK( s.find( R"("minimum": -2147483648)" ) != std::string::npos );
    // Every field of every table appears (spec 0007 test 9).
    for ( const std::string_view key :
          { "name", "id", "mass", "ratio", "note", "tags", "file", "shapes", "radius", "side", "filled" } )
    {
        CHECK( s.find( std::format( "\"{}\": {{", key ) ) != std::string::npos );
    }
}

} // namespace lunorbit_unity_id
