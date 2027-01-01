// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// The field tables' mechanism for scenario documents (spec 0032, stage 1): choices, limits, ratios and lists of
// quantities, "did you mean"; on small test types.
#include <array>
#include <cmath>
#include <cstdint>
#include <expected>
#include <format>
#include <limits>
#include <optional>
#include <print>
#include <string>
#include <string_view>
#include <tuple>
#include <type_traits>
#include <variant>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/host/config/adjustable.hpp"
#include "lunorbit/host/config/codec.hpp"
#include "lunorbit/host/config/describe.hpp"
#include "lunorbit/host/config/emit.hpp"
#include "lunorbit/host/config/names.hpp"
#include "lunorbit/host/config/node.hpp"
#include "lunorbit/host/config/schema.hpp"
#include "lunorbit/host/config/suggest.hpp"
#include "lunorbit/host/config/units.hpp"
#include "lunorbit/host/config/yaml.hpp"
#include "lunorbit/host/error.hpp"

namespace lunorbit_unity_id
{

namespace cfg = lunorbit::config;

namespace
{
namespace test
{

enum class Law : std::uint8_t
{
    AlongTrack,
    AgainstTrack,
    Normal,
};

enum class Unlisted : std::uint8_t // a value without a name: written as its number
{
    Named,
    Other,
};

// NOLINTBEGIN(readability-redundant-member-init)
struct Arc
{
    Law law{ Law::AlongTrack };
    std::int32_t degree{ 2 };
    double fraction{ 1.0 };
    double radius{ 1.0 };
    std::optional< double > margin{};
    std::vector< double > steps{};
    double weight{ 1.0 };
};

struct Hold
{
    Unlisted kind{ Unlisted::Named };
};

struct Coast
{
    double length{ 0.0 };
};

struct Burn
{
    double thrust{ 0.0 };
};

struct Plan
{
    std::vector< std::variant< Coast, Burn > > pieces{};
};

struct Body // a named list's entry that may be written by its name alone
{
    std::string name{};
    std::optional< double > gm{};
};

struct Craft // one that may not: it needs its mass
{
    std::string name{};
    double mass{ 0.0 };
};

struct Universe
{
    std::vector< Body > bodies{};
    std::vector< Craft > craft{};
};

struct Leg // a reference to a body, and an optional one to a spacecraft
{
    std::string name{};
    cfg::Ref< Body > center{};
    std::optional< cfg::Ref< Craft > > craft{};
};

struct Trajectory
{
    std::vector< Leg > legs{};
};

struct Scenario // references from one document into another: one read, one context
{
    Universe universe{};
    Trajectory trajectory{};
};

struct Note // a document of a new kind: it must say its kind
{
    std::string text{};
};

struct Tuned // adjustable values in several units, an optional one, a list, and a plain quantity beside them
{
    cfg::Adjustable<> duration{};
    cfg::Adjustable<> inclination{};
    cfg::Adjustable<> thrust{};
    std::optional< cfg::Adjustable<> > fraction{};
    std::vector< cfg::Adjustable<> > radii{};
    double length{ 0.0 };
};
// NOLINTEND(readability-redundant-member-init)

} // namespace test
} // namespace

} // namespace lunorbit_unity_id

template<>
struct lunorbit::config::Choices< lunorbit_unity_id::test::Law >
{
    using Law = lunorbit_unity_id::test::Law;
    static constexpr std::array names{
        Choice< Law >{ .value = Law::AlongTrack, .name = "along_track", .doc = "Along the velocity." },
        Choice< Law >{ .value = Law::AgainstTrack, .name = "against_track", .doc = "Against the velocity." },
        Choice< Law >{ .value = Law::Normal, .name = "normal", .doc = "Along the orbit's normal." },
    };
};

template<>
struct lunorbit::config::Choices< lunorbit_unity_id::test::Unlisted >
{
    using Unlisted = lunorbit_unity_id::test::Unlisted;
    static constexpr std::array names{ Choice< Unlisted >{ .value = Unlisted::Named, .name = "named" } };
};

template<>
struct lunorbit::config::Describe< lunorbit_unity_id::test::Arc >
{
    using T = lunorbit_unity_id::test::Arc;
    static constexpr std::string_view name = "Arc";
    static constexpr std::string_view doc = "An arc.";
    static constexpr std::string_view kind = "arc"; // as an existing kind: may be left out
    static constexpr auto fields = std::tuple{
        field( "law", &T::law, "The steering law." ).optional(),
        field( "degree", &T::degree, "A degree." ).between( 2.0, 200.0 ).optional(),
        field( "fraction", &T::fraction, "The share with the engine on.", units::ratio ).between( 0.0, 1.0 ).optional(),
        field( "radius", &T::radius, "A radius.", units::length ).positive().optional(),
        field( "margin", &T::margin, "A margin.", units::length ).at_least( 0.0 ),
        field( "steps", &T::steps, "Steps.", units::time ).positive().optional(),
        field( "weight", &T::weight, "A weight below one." ).below( 1.0 ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit_unity_id::test::Hold >
{
    using T = lunorbit_unity_id::test::Hold;
    static constexpr std::string_view name = "Hold";
    static constexpr std::string_view doc = "A hold.";
    static constexpr auto fields = std::tuple{ field( "kind", &T::kind, "Its kind." ) };
};

template<>
struct lunorbit::config::Describe< lunorbit_unity_id::test::Coast >
{
    static constexpr std::string_view name = "Coast";
    static constexpr std::string_view doc = "A coast.";
    static constexpr std::string_view tag = "coast";
    static constexpr auto fields =
        std::tuple{ field( "length", &lunorbit_unity_id::test::Coast::length, "Its length.", units::time ) };
};

template<>
struct lunorbit::config::Describe< lunorbit_unity_id::test::Burn >
{
    static constexpr std::string_view name = "Burn";
    static constexpr std::string_view doc = "A burn.";
    static constexpr std::string_view tag = "burn";
    static constexpr auto fields =
        std::tuple{ field( "thrust", &lunorbit_unity_id::test::Burn::thrust, "Its thrust.", units::force ) };
};

template<>
struct lunorbit::config::Describe< lunorbit_unity_id::test::Plan >
{
    static constexpr std::string_view name = "Plan";
    static constexpr std::string_view doc = "A plan.";
    static constexpr auto fields =
        std::tuple{ field( "pieces", &lunorbit_unity_id::test::Plan::pieces, "Its pieces." ) };
};

template<>
struct lunorbit::config::Describe< lunorbit_unity_id::test::Body >
{
    using T = lunorbit_unity_id::test::Body;
    static constexpr std::string_view name = "Body";
    static constexpr std::string_view doc = "A body.";
    static constexpr std::string_view key = "name";
    static constexpr auto fields = std::tuple{
        field( "name", &T::name, "Its name." ),
        field( "gm", &T::gm, "Its gravitational parameter.", units::gravitational_parameter ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit_unity_id::test::Craft >
{
    using T = lunorbit_unity_id::test::Craft;
    static constexpr std::string_view name = "Craft";
    static constexpr std::string_view doc = "A spacecraft.";
    static constexpr std::string_view key = "name";
    static constexpr auto fields = std::tuple{
        field( "name", &T::name, "Its name." ),
        field( "mass", &T::mass, "Its mass.", units::mass ).positive(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit_unity_id::test::Universe >
{
    using T = lunorbit_unity_id::test::Universe;
    static constexpr std::string_view name = "Universe";
    static constexpr std::string_view doc = "A universe.";
    static constexpr auto fields = std::tuple{
        field( "bodies", &T::bodies, "Its bodies." ).optional(),
        field( "craft", &T::craft, "Its spacecraft." ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit_unity_id::test::Leg >
{
    using T = lunorbit_unity_id::test::Leg;
    static constexpr std::string_view name = "Leg";
    static constexpr std::string_view doc = "A leg.";
    static constexpr std::string_view key = "name";
    static constexpr auto fields = std::tuple{
        field( "name", &T::name, "Its name." ),
        field( "center", &T::center, "The body at its centre." ),
        field( "craft", &T::craft, "The spacecraft that flies it." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit_unity_id::test::Trajectory >
{
    using T = lunorbit_unity_id::test::Trajectory;
    static constexpr std::string_view name = "Trajectory";
    static constexpr std::string_view doc = "A trajectory.";
    static constexpr auto fields = std::tuple{ field( "legs", &T::legs, "Its legs." ) };
};

template<>
struct lunorbit::config::Describe< lunorbit_unity_id::test::Scenario >
{
    using T = lunorbit_unity_id::test::Scenario;
    static constexpr std::string_view name = "Scenario";
    static constexpr std::string_view doc = "A scenario.";
    static constexpr auto fields = std::tuple{
        field( "universe", &T::universe, "Its universe." ),
        field( "trajectory", &T::trajectory, "Its trajectory." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit_unity_id::test::Note >
{
    static constexpr std::string_view name = "Note";
    static constexpr std::string_view doc = "A note.";
    static constexpr std::string_view kind = "note";
    static constexpr bool kind_required = true;
    static constexpr auto fields = std::tuple{ field( "text", &lunorbit_unity_id::test::Note::text, "Its text." ) };
};

template<>
struct lunorbit::config::Describe< lunorbit_unity_id::test::Tuned >
{
    using T = lunorbit_unity_id::test::Tuned;
    static constexpr std::string_view name = "Tuned";
    static constexpr std::string_view doc = "Adjustable values.";
    static constexpr auto fields = std::tuple{
        field( "duration", &T::duration, "A duration.", units::time ),
        field( "inclination", &T::inclination, "An inclination.", units::angle ).optional(),
        field( "thrust", &T::thrust, "A thrust.", units::force ).positive().optional(),
        field( "fraction", &T::fraction, "A share.", units::ratio ).between( 0.0, 1.0 ),
        field( "radii", &T::radii, "Radii.", units::length ).optional(),
        field( "length", &T::length, "A length.", units::length ).optional(),
    };
};

namespace lunorbit_unity_id
{

namespace
{

static_assert( cfg::complete< test::Arc >() );

// Reads a T document; the error as "source: path: message".
template< class T >
[[nodiscard]] std::expected< T, std::string > read_as( std::string_view yaml )
{
    const auto tree = cfg::parse_yaml( yaml, "arc.yaml" );
    if ( !tree )
    {
        return std::unexpected{ std::format( "{}", tree.error() ) };
    }
    cfg::ReadContext c{ .file = "arc.yaml" };
    auto t = cfg::read_document< T >( *tree, 1, c );
    if ( !t )
    {
        return std::unexpected{ std::format( "{}", t.error() ) };
    }
    return *t;
}

[[nodiscard]] std::string error_of( std::string_view yaml )
{
    const auto r = read_as< test::Arc >( yaml );
    return r ? std::string{ "(read)" } : r.error();
}

// A document written and read back.
template< class T >
[[nodiscard]] T round_trip( const T& v )
{
    const std::string text = cfg::emit_yaml( cfg::write_document( v, 1 ) );
    const auto back = read_as< T >( text );
    REQUIRE( back );
    return *back;
}

} // namespace

TEST_CASE( "did you mean: the nearest candidate (spec 0032 increment 1.4)", "[config]" )
{
    CHECK( cfg::edit_distance( "until", "until" ) == 0 );
    CHECK( cfg::edit_distance( "untill", "until" ) == 1 );
    CHECK( cfg::edit_distance( "along_trak", "along_track" ) == 1 );
    CHECK( cfg::edit_distance( "thrid_body", "third_body" ) == 1 ); // a transposition is one edit
    CHECK( cfg::edit_distance( "", "abc" ) == 3 );
    const std::array< std::string_view, 3 > laws{ "along_track", "against_track", "normal" };
    CHECK( cfg::nearest( "along_trak", laws ) == "along_track" );
    CHECK( cfg::nearest( "agianst_track", laws ) == "against_track" );
    CHECK( cfg::nearest( "radial", laws ) == std::nullopt );      // nothing near
    CHECK( cfg::nearest( "along_track", laws ) == std::nullopt ); // known: nothing to suggest
    // Short words are not corrected into others: the distance must be less than half the word.
    const std::array< std::string_view, 2 > short_ones{ "dt", "x" };
    CHECK( cfg::nearest( "dx", short_ones ) == std::nullopt );
    CHECK(
        cfg::did_you_mean( "untill", std::array< std::string_view, 2 >{ "duration", "until" } ) ==
        "; did you mean 'until'?" );
    CHECK( cfg::did_you_mean( "zzz", laws ).empty() );
}

TEST_CASE( "choices: names in files, an enum in the schema (spec 0032 increment 1.1)", "[config]" )
{
    const std::string head = "schema_version: 1\nmargin: 1 km\n";
    for ( const auto law : { test::Law::AlongTrack, test::Law::AgainstTrack, test::Law::Normal } )
    {
        test::Arc a{};
        a.law = law;
        a.margin = 1.0;
        CHECK( round_trip( a ).law == law );
    }
    const auto read = read_as< test::Arc >( head + "law: against_track\n" );
    REQUIRE( read );
    CHECK( read->law == test::Law::AgainstTrack );
    CHECK(
        error_of( head + "law: along_trak\n" ) ==
        "arc.yaml:3:6: config: law: unknown choice 'along_trak' (one of: along_track, against_track, normal); did you "
        "mean 'along_track'?" );
    CHECK(
        error_of( head + "law: radial\n" ) ==
        "arc.yaml:3:6: config: law: unknown choice 'radial' (one of: along_track, against_track, normal)" );
    CHECK( error_of( head + "law:\n  - normal\n" ) == "arc.yaml:3:1: config: law: expected a choice, got a sequence" );

    // An enumerator without a name is written as its number, which reads as no choice.
    const cfg::Node written = cfg::write( test::Hold{ .kind = test::Unlisted::Other } );
    REQUIRE( cfg::find( written, "kind" ) != nullptr );
    CHECK( cfg::find( written, "kind" )->value.scalar == "1" );

    const std::string s = cfg::document_schema< test::Arc >( "Test arc", 1 );
    CHECK( s.find( R"("enum": [ "along_track", "against_track", "normal" ])" ) != std::string::npos );
    CHECK(
        s.find(
            R"("enumDescriptions": [ "Along the velocity.", "Against the velocity.", "Along the orbit's normal." ])" ) !=
        std::string::npos );
    const std::string hold = cfg::document_schema< test::Hold >( "Test hold", 1 );
    CHECK( hold.find( "enumDescriptions" ) == std::string::npos ); // no lines given: none written
}

TEST_CASE( "limits: numbers, quantities, optional and listed ones (spec 0032 increment 1.2)", "[config]" )
{
    const std::string head = "schema_version: 1\nmargin: 1 km\n";
    // At the limits: read.
    CHECK( read_as< test::Arc >( head + "degree: 2\n" ) );
    CHECK( read_as< test::Arc >( head + "degree: 200\n" ) );
    CHECK( read_as< test::Arc >( "schema_version: 1\nmargin: 0 km\n" ) );
    // Beyond them: refused, with the value as written and the limit in the field's unit.
    CHECK( error_of( head + "degree: 1\n" ) == "arc.yaml:3:9: config: degree: '1' must be at least 2" );
    CHECK( error_of( head + "degree: 201\n" ) == "arc.yaml:3:9: config: degree: '201' must be at most 200" );
    CHECK( error_of( head + "radius: 0 m\n" ) == "arc.yaml:3:9: config: radius: '0 m' must be greater than 0 km" );
    CHECK( error_of( head + "radius: -3 m\n" ) == "arc.yaml:3:9: config: radius: '-3 m' must be greater than 0 km" );
    CHECK(
        error_of( "schema_version: 1\nmargin: -1 m\n" ) ==
        "arc.yaml:2:9: config: margin: '-1 m' must be at least 0 km" );
    CHECK( error_of( head + "weight: 1\n" ) == "arc.yaml:3:9: config: weight: '1' must be less than 1" );
    CHECK( error_of( head + "weight: .nan\n" ) == "arc.yaml:3:9: config: weight: '.nan' must be less than 1" );
    CHECK(
        error_of( head + "steps:\n  - 1 s\n  - 0 s\n" ) ==
        "arc.yaml:5:5: config: steps[1]: '0 s' must be greater than 0 s" );
    CHECK( error_of( head + "fraction: 120 %\n" ) == "arc.yaml:3:11: config: fraction: '120 %' must be at most 1" );

    // The schema: minimum and maximum for plain numbers (in place of the integer's range), the text for all.
    const std::string s = cfg::document_schema< test::Arc >( "Test arc", 1 );
    CHECK( s.find( R"("description": "A degree. At least 2 and at most 200.")" ) != std::string::npos );
    CHECK( s.find( R"("minimum": 2)" ) != std::string::npos );
    CHECK( s.find( R"("maximum": 200)" ) != std::string::npos );
    CHECK( s.find( R"("minimum": -2147483648)" ) == std::string::npos );
    CHECK( s.find( R"("exclusiveMaximum": 1)" ) != std::string::npos );
    CHECK(
        s.find( R"("description": "A radius. Greater than 0 km. Unit: km or another unit of length.")" ) !=
        std::string::npos );
}

TEST_CASE( "ratios and lists of quantities (spec 0032 increment 1.3)", "[config]" )
{
    const std::string head = "schema_version: 1\nmargin: 1 km\n";
    const auto percent = read_as< test::Arc >( head + "fraction: 80 %\n" );
    const auto number = read_as< test::Arc >( head + "fraction: 0.8\n" );
    REQUIRE( percent );
    REQUIRE( number );
    CHECK( percent->fraction == 0.8 ); // the percentage shifted in the text: one rounding, the same double
    CHECK( number->fraction == 0.8 );
    CHECK( read_as< test::Arc >( head + "fraction: 12.5 %\n" )->fraction == 0.125 );
    CHECK(
        error_of( head + "fraction: 80%\n" ) == "arc.yaml:3:11: config: fraction: '80%': write the percentage with a "
                                                "space, '80 %'" );
    CHECK(
        error_of( head + "fraction: 0.8 km\n" ) ==
        "arc.yaml:3:11: config: fraction: unit 'km' is a length, expected a ratio (1)" );
    CHECK(
        error_of( head + "radius: 5 %\n" ) ==
        "arc.yaml:3:9: config: radius: unit '%' is a ratio, expected a length (km)" );

    // An optional quantity and a list of them, written in the internal unit; a ratio as its number.
    test::Arc a{};
    a.margin = 0.25;
    a.steps = { 60.0, 3600.0, 86400.0 };
    a.fraction = 0.8;
    const cfg::Node w = cfg::write( a );
    REQUIRE( cfg::find( w, "fraction" ) != nullptr );
    CHECK( cfg::find( w, "fraction" )->value.scalar == "0.8" );
    CHECK( !cfg::find( w, "fraction" )->value.quoted );
    CHECK( cfg::find( w, "margin" )->value.scalar == "0.25 km" );
    REQUIRE( cfg::find( w, "steps" )->value.items.size() == 3 );
    CHECK( cfg::find( w, "steps" )->value.items[2].scalar == "86400 s" );
    const test::Arc back = round_trip( a );
    CHECK( cfg::same( back, a ) );
    const auto listed = read_as< test::Arc >( head + "steps:\n  - 1 min\n  - 2 h\n" );
    REQUIRE( listed );
    CHECK( listed->steps == std::vector< double >{ 60.0, 7200.0 } );
    CHECK(
        error_of( head + "steps:\n  - 1 min\n  - 2 km\n" ) ==
        "arc.yaml:5:5: config: steps[1]: unit 'km' is a length, expected a time (s)" );
    CHECK( error_of( head + "steps: 1 s\n" ) == "arc.yaml:3:8: config: steps: expected a sequence, got a value" );

    const std::string s = cfg::document_schema< test::Arc >( "Test arc", 1 );
    CHECK(
        s.find(
            R"("description": "The share with the engine on. At least 0 and at most 1. A number, or a percentage (80 %).")" ) !=
        std::string::npos );
    CHECK( s.find( R"("examples": [ "80 %" ])" ) != std::string::npos );
    CHECK( s.find( R"("examples": [ "1 s" ])" ) != std::string::npos ); // each step's
}

TEST_CASE( "did you mean: unknown keys and types (spec 0032 increment 1.4)", "[config]" )
{
    CHECK(
        error_of( "schema_version: 1\nmargin: 1 km\nradiuss: 1 km\n" ) ==
        "arc.yaml:3:1: config: radiuss: unknown key 'radiuss' (expected: law, degree, fraction, radius, margin, steps, "
        "weight); did you mean 'radius'?" );
    const auto plan = []( std::string_view yaml )
    {
        const auto r = read_as< test::Plan >( yaml );
        return r ? std::string{ "(read)" } : r.error();
    };
    CHECK(
        plan( "schema_version: 1\npieces:\n  - type: burm\n    thrust: 1 N\n" ) ==
        "arc.yaml:3:11: config: pieces[0].type: unknown type 'burm' (one of: coast, burn); did you mean 'burn'?" );
    CHECK(
        plan( "schema_version: 1\npieces:\n  - type: drift\n" ) ==
        "arc.yaml:3:11: config: pieces[0].type: unknown type 'drift' (one of: coast, burn)" );
}

TEST_CASE( "every error: collected in the order of the file (spec 0032 increment 1.5)", "[config]" )
{
    const auto all = []( std::string_view yaml, auto type )
    {
        using T = decltype( type )::type;
        const auto tree = cfg::parse_yaml( yaml, "arc.yaml" ).value();
        cfg::ReadContext c{ .file = "arc.yaml" };
        const auto r = cfg::read_document_errors< T >( tree, 1, c );
        return r ? std::string{ "(read)" } : cfg::errors_text( r.error() );
    };
    const std::string yaml = "schema_version: 1\n"
                             "radiuss: 1 km\n"
                             "degree: 1\n"
                             "margin: 1 kg\n"
                             "steps:\n"
                             "  - 1 s\n"
                             "  - 2 km\n"
                             "  - 0 s\n"
                             "law:\n"
                             "  - normal\n"
                             "  - radial\n";
    CHECK(
        all( yaml, std::type_identity< test::Arc >{} ) ==
        "arc.yaml:2:1: config: radiuss: unknown key 'radiuss' (expected: law, degree, fraction, radius, margin, steps, "
        "weight); did you mean 'radius'?\n"
        "arc.yaml:3:9: config: degree: '1' must be at least 2\n"
        "arc.yaml:4:9: config: margin: unit 'kg' is a mass, expected a length (km)\n"
        "arc.yaml:7:5: config: steps[1]: unit 'km' is a length, expected a time (s)\n"
        "arc.yaml:9:1: config: law: expected a choice, got a sequence" ); // one error for the node, none for its items
    // The list whose item failed is not checked against the limits: '0 s' is not reported a second time over.

    // Without collecting, the reading stops at the first, as it did before.
    CHECK( error_of( yaml ).starts_with( "arc.yaml:2:1: config: radiuss: unknown key 'radiuss'" ) );

    // A valid document reads the same both ways.
    const std::string valid = "schema_version: 1\nmargin: 1 km\nlaw: normal\nsteps:\n  - 1 min\n";
    CHECK( all( valid, std::type_identity< test::Arc >{} ) == "(read)" );
    const auto tree = cfg::parse_yaml( valid, "arc.yaml" ).value();
    cfg::ReadContext c{ .file = "arc.yaml" };
    const auto both = cfg::read_document_errors< test::Arc >( tree, 1, c );
    REQUIRE( both );
    CHECK( cfg::same( *both, read_as< test::Arc >( valid ).value() ) );

    // Every item of a list; a misspelt key is reported once, with its suggestion, not also as missing.
    CHECK(
        all( "schema_version: 1\npieces:\n  - type: burm\n    thrust: 1 N\n  - type: coast\n    lenght: 1 s\n"
             "  - type: coast\n    length: 1 kg\n",
             std::type_identity< test::Plan >{} ) ==
        "arc.yaml:3:11: config: pieces[0].type: unknown type 'burm' (one of: coast, burn); did you mean 'burn'?\n"
        "arc.yaml:6:5: config: pieces[1].lenght: unknown key 'lenght' (expected: length); did you mean 'length'?\n"
        "arc.yaml:8:13: config: pieces[2].length: unit 'kg' is a mass, expected a time (s)" );
    // A missing key that nothing near was written for is reported.
    CHECK(
        all( "schema_version: 1\npieces:\n  - type: coast\n", std::type_identity< test::Plan >{} ) ==
        "arc.yaml:3:5: config: pieces[0]: missing key 'length'" );
    // A document of another version is not read further.
    CHECK(
        all( "schema_version: 2\nradiuss: 1 km\n", std::type_identity< test::Arc >{} ) ==
        "arc.yaml:1:17: config: schema_version: version '2' is not supported; this reader reads version 1" );
}

TEST_CASE( "named lists: unique names, addresses by name, an entry by its name (spec 0032 increment 1.6)", "[config]" )
{
    const auto read = []( std::string_view body )
    { return read_as< test::Universe >( "schema_version: 1\n" + std::string{ body } ); };
    const auto error = [&]( std::string_view body )
    {
        const auto r = read( body );
        return r ? std::string{ "(read)" } : r.error();
    };

    // An entry whose other fields may all be left out is written by its name; read either way.
    const auto u = read( "bodies:\n  - Earth\n  - name: Moon\n    gm: 4902.8 km^3/s^2\n" );
    REQUIRE( u );
    REQUIRE( u->bodies.size() == 2 );
    CHECK( u->bodies[0].name == "Earth" );
    CHECK( !u->bodies[0].gm );
    CHECK( u->bodies[1].name == "Moon" );
    CHECK( u->bodies[1].gm == 4902.8 );
    const cfg::Node w = cfg::write( *u );
    const cfg::Node& bodies = cfg::find( w, "bodies" )->value;
    REQUIRE( bodies.items.size() == 2 );
    CHECK( bodies.items[0].kind == cfg::NodeKind::Scalar );
    CHECK( bodies.items[0].scalar == "Earth" );
    CHECK( bodies.items[1].kind == cfg::NodeKind::Map );
    CHECK( cfg::same( round_trip( *u ), *u ) );

    // Names: unique, of letters, digits, '_' and '-'; an entry's address carries its name.
    CHECK(
        error( "bodies:\n  - Earth\n  - name: Moon\n  - Earth\n" ) ==
        "arc.yaml:5:5: config: bodies.Earth: duplicate name 'Earth' (the first at line 3)" );
    CHECK(
        error( "bodies:\n  - name: a.b\n" ) ==
        "arc.yaml:3:11: config: bodies[0].name: 'a.b' is not a name: letters, digits, '_' and '-', starting with a "
        "letter" );
    CHECK(
        error( "bodies:\n  - 2nd\n" ) ==
        "arc.yaml:3:5: config: bodies[0].name: '2nd' is not a name: letters, digits, '_' and '-', starting with a "
        "letter" );
    CHECK(
        error( "bodies:\n  - name: Moon\n    gm: 1 kg\n" ) ==
        "arc.yaml:4:9: config: bodies.Moon.gm: unit 'kg' is a mass, expected a gravitational parameter (km^3/s^2)" );
    // An entry that needs more than its name cannot be written by it alone.
    CHECK( error( "craft:\n  - sat\n" ) == "arc.yaml:3:5: config: craft.sat: missing key 'mass'" );
    CHECK( read( "craft:\n  - name: sat\n    mass: 1042 kg\n" ) );

    // The schema: the name's pattern; a list whose entries may be written by name takes either form.
    const std::string s = cfg::document_schema< test::Universe >( "Test universe", 1 );
    CHECK( s.find( R"("pattern": "^[A-Za-z][A-Za-z0-9_-]*$")" ) != std::string::npos );
    CHECK( s.find( R"("anyOf": [)" ) != std::string::npos );
}

TEST_CASE( "references: resolved after the read, across documents (spec 0032 increment 1.7)", "[config]" )
{
    const std::string universe = "universe:\n"
                                 "  bodies:\n"
                                 "    - Earth\n"
                                 "    - Moon\n"
                                 "  craft:\n"
                                 "    - name: sat\n"
                                 "      mass: 1042 kg\n";
    const auto read = [&]( std::string_view legs )
    {
        return read_as< test::Scenario >(
            "schema_version: 1\n" + universe + "trajectory:\n  legs:\n" + std::string{ legs } );
    };
    const auto error = [&]( std::string_view legs )
    {
        const auto r = read( legs );
        return r ? std::string{ "(read)" } : r.error();
    };

    // A reference into the other document, read and written as the name.
    const auto s =
        read( "    - name: raise\n      center: Earth\n      craft: sat\n    - name: drift\n      center: Moon\n" );
    REQUIRE( s );
    REQUIRE( s->trajectory.legs.size() == 2 );
    CHECK( s->trajectory.legs[0].center.name == "Earth" );
    CHECK( s->trajectory.legs[0].craft == cfg::Ref< test::Craft >{ .name = "sat" } );
    CHECK( s->trajectory.legs[1].craft == std::nullopt );
    CHECK( cfg::same( round_trip( *s ), *s ) );

    // One that does not resolve: the names of its type defined, and the nearest one.
    CHECK(
        error( "    - name: raise\n      center: Eart\n" ) ==
        "arc.yaml:12:15: config: trajectory.legs.raise.center: no Body named 'Eart' (defined: Earth, Moon); did you "
        "mean 'Earth'?" );
    CHECK(
        error( "    - name: raise\n      center: Earth\n      craft: Moon\n" ) ==
        "arc.yaml:13:14: config: trajectory.legs.raise.craft: no Craft named 'Moon' (defined: sat)" );
    CHECK(
        error( "    - name: raise\n      center: a.b\n" ) ==
        "arc.yaml:12:15: config: trajectory.legs.raise.center: 'a.b' is not a name: letters, digits, '_' and '-', "
        "starting with a letter" );

    // A reference before its entry resolves: the document is read first.
    const auto forward =
        read_as< test::Scenario >( "schema_version: 1\ntrajectory:\n  legs:\n    - name: raise\n      center: Earth\n"
                                   "universe:\n  bodies:\n    - Earth\n" );
    CHECK( forward );
    const auto none = read_as< test::Scenario >(
        "schema_version: 1\nuniverse:\n  craft:\n    - name: sat\n      mass: 1 kg\ntrajectory:\n  legs:\n"
        "    - name: raise\n      center: Earth\n" );
    REQUIRE( !none );
    CHECK(
        none.error() == "arc.yaml:9:15: config: trajectory.legs.raise.center: no Body named 'Earth' (none defined)" );

    // Every unresolved reference is collected with the other errors, in the order of the file.
    const auto tree = cfg::parse_yaml(
                          "schema_version: 1\n" + universe +
                              "trajectory:\n  legs:\n    - name: raise\n      center: Eart\n      craft: sats\n"
                              "    - name: drift\n      center: Mars\n      extra: 1\n",
                          "arc.yaml" )
                          .value();
    cfg::ReadContext c{ .file = "arc.yaml" };
    const auto all = cfg::read_document_errors< test::Scenario >( tree, 1, c );
    REQUIRE( !all );
    CHECK(
        cfg::errors_text( all.error() ) ==
        "arc.yaml:12:15: config: trajectory.legs.raise.center: no Body named 'Eart' (defined: Earth, Moon); did you "
        "mean 'Earth'?\n"
        "arc.yaml:13:14: config: trajectory.legs.raise.craft: no Craft named 'sats' (defined: sat); did you mean "
        "'sat'?\n"
        "arc.yaml:15:15: config: trajectory.legs.drift.center: no Body named 'Mars' (defined: Earth, Moon)\n"
        "arc.yaml:16:7: config: trajectory.legs.drift.extra: unknown key 'extra' (expected: name, center, craft)" );

    // The schema: a reference is a name.
    const std::string schema = cfg::document_schema< test::Scenario >( "Test scenario", 1 );
    CHECK( schema.find( R"("center")" ) != std::string::npos );
}

TEST_CASE( "kind: required in the new kinds, checked in the others (spec 0032 increment 1.8)", "[config]" )
{
    // An existing kind: read with and without it, written without it, checked where given.
    CHECK( read_as< test::Arc >( "schema_version: 1\nmargin: 1 km\n" ) );
    CHECK( read_as< test::Arc >( "schema_version: 1\nkind: arc\nmargin: 1 km\n" ) );
    CHECK(
        error_of( "schema_version: 1\nkind: plan\nmargin: 1 km\n" ) ==
        "arc.yaml:2:7: config: kind: expected kind 'arc', got 'plan'" );
    CHECK(
        error_of( "schema_version: 1\nkind:\n  - arc\nmargin: 1 km\n" ) ==
        "arc.yaml:2:1: config: kind: expected kind 'arc', got a sequence" );
    const std::string arc = cfg::emit_yaml( cfg::write_document( test::Arc{ .margin = 1.0 }, 1 ) );
    CHECK( arc.find( "kind" ) == std::string::npos );

    // A new kind: required, and written after the version.
    const auto note = read_as< test::Note >( "schema_version: 1\nkind: note\ntext: hello\n" );
    REQUIRE( note );
    CHECK( note->text == "hello" );
    CHECK( cfg::emit_yaml( cfg::write_document( *note, 1 ) ) == "schema_version: 1\nkind: note\ntext: hello\n" );
    const auto missing = read_as< test::Note >( "schema_version: 1\ntext: hello\n" );
    REQUIRE( !missing );
    CHECK( missing.error() == "arc.yaml:1:1: config: missing key 'kind' (expected 'kind: note')" );
    const auto wrong = read_as< test::Note >( "schema_version: 1\nkind: arc\ntext: hello\n" );
    REQUIRE( !wrong );
    CHECK( wrong.error() == "arc.yaml:2:7: config: kind: expected kind 'note', got 'arc'" );

    // Collected with the other errors.
    cfg::ReadContext c{ .file = "arc.yaml" };
    const auto all = cfg::read_document_errors< test::Note >(
        cfg::parse_yaml( "schema_version: 1\nkind: noet\ntxt: hello\n", "arc.yaml" ).value(), 1, c );
    REQUIRE( !all );
    CHECK(
        cfg::errors_text( all.error() ) ==
        "arc.yaml:2:7: config: kind: expected kind 'note', got 'noet'\n"
        "arc.yaml:3:1: config: txt: unknown key 'txt' (expected: text); did you mean 'text'?" );

    // The schema: a constant, required in the new kinds only, after the version.
    const std::string with = cfg::document_schema< test::Note >( "Test note", 1 );
    CHECK( with.find( R"("kind": {
      "const": "note")" ) != std::string::npos );
    CHECK( with.find( R"("required": [ "schema_version", "kind", "text" ])" ) != std::string::npos );
    const std::string without = cfg::document_schema< test::Arc >( "Test arc", 1 );
    CHECK( without.find( R"("const": "arc")" ) != std::string::npos );
    CHECK( without.find( R"("required": [ "schema_version" ])" ) != std::string::npos );
}

TEST_CASE( "adjustable values: the line, its checks, the long form (spec 0032 increment 2.1)", "[config]" )
{
    const auto quantity = []( std::string_view text, const cfg::Unit& unit )
    { return cfg::parse_quantity( text, unit ).value(); };
    const auto read = []( std::string_view body )
    { return read_as< test::Tuned >( "schema_version: 1\n" + std::string{ body } ); };
    const auto error = [&]( std::string_view body )
    {
        const auto r = read( body );
        return r ? std::string{ "(read)" } : r.error();
    };

    // Section 1.2's table.
    const auto t = read(
        "duration: ~ 150 d in (90 d, 240 d) | 10 d\n"
        "inclination: = 53 deg\n"
        "thrust: = 1300 mN in (1200 mN, 1400 mN)\n"
        "fraction: ~ 0.5 in (10 %, 100 %)\n" );
    REQUIRE( t );
    CHECK( t->duration.free );
    CHECK( t->duration.value == 150.0 * 86400.0 );
    CHECK( t->duration.min == 90.0 * 86400.0 );
    CHECK( t->duration.max == 240.0 * 86400.0 );
    CHECK( t->duration.scale == 10.0 * 86400.0 );
    CHECK( !t->inclination.free );
    CHECK( t->inclination.value == quantity( "53 deg", cfg::units::angle ) );
    CHECK( !t->inclination.min );
    CHECK( !t->inclination.scale );
    CHECK( t->thrust.min == quantity( "1200 mN", cfg::units::force ) );
    const cfg::Adjustable<> fraction = t->fraction.value_or( cfg::Adjustable<>{} );
    CHECK( fraction.min == 0.1 );
    CHECK( fraction.max == 1.0 );
    CHECK( cfg::same( round_trip( *t ), *t ) );
    CHECK( read( "duration: ~0 s\n" ) ); // the sign joined to the value
    CHECK( read( "duration: = 1 s in (-inf, 2 s)\n" ) );
    CHECK( !read( "duration: = 1 s in (-inf, 2 s)\n" )->duration.min );

    // Written in the field's unit, with a sign only where the rule would give the other state (increment 2.6).
    test::Tuned w{ .duration = cfg::free( 60.0 ), .inclination = cfg::fixed( 0.5 ) };
    w.duration.max = 120.0;
    const std::string text = cfg::emit_yaml( cfg::write_document( w, 1 ) );
    CHECK( text.find( "duration: 60 s in (, 120 s)\n" ) != std::string::npos );
    CHECK( text.find( "inclination: 0.5 rad\n" ) != std::string::npos );
    CHECK( cfg::same( round_trip( w ), w ) );

    // Each check at its token's column (the value starts at column 11).
    CHECK(
        error( "duration: ~ 150 d in (90 d 240 d)\n" ) ==
        "arc.yaml:2:28: config: duration: expected ',' between the bounds, found '240 d)'" );
    CHECK(
        error( "duration: \"~ 150 d in (90 d 240 d)\"\n" ) ==
        "arc.yaml:2:29: config: duration: expected ',' between the bounds, found '240 d)'" ); // counted from inside the
                                                                                              // quotes
    CHECK(
        error( "duration: ~ 150 km\n" ) ==
        "arc.yaml:2:13: config: duration: unit 'km' is a length, expected a time (s)" );
    CHECK(
        error( "duration: ~ 150 d in (240 d, 90 d)\n" ) ==
        "arc.yaml:2:23: config: duration: the lower bound 240 d is not below the upper bound 90 d" );
    CHECK(
        error( "duration: ~ 300 d in (90 d, 240 d)\n" ) ==
        "arc.yaml:2:13: config: duration: the value 300 d lies outside its bounds (90 d, 240 d)" );
    CHECK(
        error( "duration: ~ 150 d | 0 d\n" ) ==
        "arc.yaml:2:21: config: duration: the scale must be positive, got '0 d'" );
    CHECK(
        error( "duration: = 5 s extra\n" ) == "arc.yaml:2:17: config: duration: unexpected 'extra' after the value" );
    CHECK(
        error( "duration: ~ in (1 s, 2 s)\n" ) ==
        "arc.yaml:2:13: config: duration: expected a value, found 'in (1 s, 2 s)'" );
    CHECK(
        error( "duration: ~\n" ) ==
        "arc.yaml:2:11: config: duration: expected a value, got nothing (a free value is '~ VALUE', its first guess)" );

    // The long form: its errors at their keys.
    const auto long_form = read( "duration:\n  value: 150 d\n  free: true\n  min: 90 d\n  max: inf\n" );
    REQUIRE( long_form );
    CHECK( long_form->duration.free );
    CHECK( long_form->duration.min == 90.0 * 86400.0 );
    CHECK( !long_form->duration.max );
    CHECK(
        error( "duration:\n  value: 150 d\n  free: true\n  min: 240 d\n  max: 90 d\n" ) ==
        "arc.yaml:5:8: config: duration.min: the lower bound 240 d is not below the upper bound 90 d" );
    CHECK(
        error( "duration:\n  value: 150 km\n  free: true\n" ) ==
        "arc.yaml:3:10: config: duration.value: unit 'km' is a length, expected a time (s)" );
    CHECK(
        error( "duration:\n  - = 1 s\n" ) ==
        "arc.yaml:2:1: config: duration: expected an adjustable value: its line or its mapping, got a sequence" );

    // The field's limits on the value and the finite bounds; a list; a sign where the value cannot be freed.
    CHECK(
        error( "duration: = 1 s\nthrust: ~ 1 N in (-1 N, 2 N)\n" ) ==
        "arc.yaml:3:9: config: thrust: -0.001 kN must be greater than 0 kN" );
    CHECK(
        error( "duration: = 1 s\nfraction: ~ 50 % in (0, 120 %)\n" ) ==
        "arc.yaml:3:11: config: fraction: 1.2 must be at most 1" );
    const auto listed = read( "duration: = 1 s\nradii:\n  - = 1 km\n  - ~ 2 km | 10 m\n" );
    REQUIRE( listed );
    REQUIRE( listed->radii.size() == 2 );
    CHECK( listed->radii[1].free );
    CHECK( listed->radii[1].scale == 0.01 );
    CHECK(
        error( "duration: = 1 s\nlength: = 20 km\n" ) ==
        "arc.yaml:3:9: config: length: this value cannot be freed; write '20 km'" );

    // The schema: the line's pattern or the long form.
    const std::string schema = cfg::document_schema< test::Tuned >( "Test tuned", 1 );
    CHECK( schema.find( R"("$ref": "#/$defs/AdjustableValue")" ) != std::string::npos );
    CHECK( schema.find( R"("pattern": "^([~=] *)?)" ) != std::string::npos );
    CHECK( schema.find( R"x("examples": [ "1 s", "1 s in (0 s, 2 s)", "~ 1 s" ])x" ) != std::string::npos );
}

TEST_CASE( "adjustable values: the sign's rule and a bound left out (spec 0032 increment 2.6)", "[config]" )
{
    using L = cfg::Line< cfg::Adjustable<> >;
    const cfg::Unit& s = cfg::units::time;
    const auto read = []( std::string_view body )
    { return read_as< test::Tuned >( "schema_version: 1\n" + std::string{ body } ); };

    // Section 1.2's table: a value alone fixed, bounds or a scale free, a sign overriding either; each line written
    // back to its own text.
    struct Row
    {
        std::string_view text;
        bool free;
        bool min;
        bool max;
        bool scale;
    };
    for ( const Row& row : {
              Row{ .text = "53 s", .free = false, .min = false, .max = false, .scale = false },
              Row{ .text = "~ 53 s", .free = true, .min = false, .max = false, .scale = false },
              Row{ .text = "0 s in (-180 s, 180 s)", .free = true, .min = true, .max = true, .scale = false },
              Row{ .text = "150 s in (90 s, 240 s) | 10 s", .free = true, .min = true, .max = true, .scale = true },
              Row{ .text = "1000 s in (900 s, )", .free = true, .min = true, .max = false, .scale = false },
              Row{ .text = "1000 s in (, 1100 s)", .free = true, .min = false, .max = true, .scale = false },
              Row{ .text = "46 s | 1 s", .free = true, .min = false, .max = false, .scale = true },
              Row{ .text = "= 1300 s in (1200 s, 1400 s)", .free = false, .min = true, .max = true, .scale = false },
              Row{ .text = "= 46 s | 1 s", .free = false, .min = false, .max = false, .scale = true },
          } )
    {
        INFO( row.text );
        const auto a = L::read( row.text, s );
        REQUIRE( a );
        CHECK( a->free == row.free );
        CHECK( a->min.has_value() == row.min );
        CHECK( a->max.has_value() == row.max );
        CHECK( a->scale.has_value() == row.scale );
        CHECK( L::write( *a, s ) == row.text );
    }

    // Other spellings of the same records, written in the shortest form.
    const auto rewritten = [&]( std::string_view text ) { return L::write( L::read( text, s ).value(), s ).value(); };
    CHECK( rewritten( "= 53 s" ) == "53 s" );
    CHECK( rewritten( "~ 1 s in (0 s, 2 s)" ) == "1 s in (0 s, 2 s)" );
    CHECK( rewritten( "1 s in (-inf, 2 s)" ) == "1 s in (, 2 s)" );
    CHECK( rewritten( "1 s in (-inf, inf)" ) == "~ 1 s" ); // bounds written: free, though none is finite
    CHECK( rewritten( "1 s in ( 0 s ,  )" ) == "1 s in (0 s, )" );

    // `in (, )` bounds nothing, at its parenthesis; a value outside a half bound shows the bounds as written.
    CHECK(
        L::read( "1 s in (, )", s ).error().message ==
        "no bound given; leave out 'in (, )' (a free value without bounds is '~ 1 s')" );
    CHECK( L::read( "1 s in (, )", s ).error().offset == 7 );
    CHECK( L::read( "5 s in (, 2 s)", s ).error().message == "the value 5 s lies outside its bounds (, 2 s)" );

    // In documents: a bare value, a list's items, a dimensionless field's plain number.
    const auto t = read( "duration: 150 d\nradii:\n  - 1 km\n  - 2 km | 10 m\nfraction: 0.5\n" );
    REQUIRE( t );
    CHECK( !t->duration.free );
    CHECK( t->duration.value == 150.0 * 86400.0 );
    REQUIRE( t->radii.size() == 2 );
    CHECK( !t->radii[0].free );
    CHECK( t->radii[1].free );
    CHECK( t->fraction.value_or( cfg::Adjustable<>{} ).value == 0.5 );
    CHECK( !t->fraction.value_or( cfg::free( 0.0 ) ).free );
    CHECK( cfg::same( round_trip( *t ), *t ) );

    // The long form: a missing `free` by the same rule; `free` given overrides it.
    CHECK( !read( "duration:\n  value: 150 d\n" ).value().duration.free );
    CHECK( read( "duration:\n  value: 150 d\n  min: 90 d\n" ).value().duration.free );
    CHECK( read( "duration:\n  value: 150 d\n  scale: 1 d\n" ).value().duration.free );
    CHECK( !read( "duration:\n  value: 150 d\n  free: false\n  max: 200 d\n" ).value().duration.free );

    // The schema: the sign optional, a plain number where the field is dimensionless.
    const std::string schema = cfg::document_schema< test::Tuned >( "Test tuned", 1 );
    CHECK( schema.find( R"("type": [ "string", "number" ])" ) != std::string::npos );
}

TEST_CASE(
    "units as read: a value unchanged as read, a changed one in its units (spec 0032 increment 4.7)", "[config]" )
{
    const std::string in = "schema_version: 1\n"
                           "duration: 2 h in (0 h, 10 h) | 10 min\n"
                           "inclination: 30 deg\n"
                           "thrust: 46 mN\n"
                           "fraction: 80 %\n"
                           "radii:\n"
                           "  - 7000 km\n"
                           "  - 6.9e6 m\n"
                           "length: 1 au\n";
    const auto tree = cfg::parse_yaml( in, "t.yaml" );
    REQUIRE( tree );
    cfg::ReadContext c{ .file = "t.yaml" };
    auto t = cfg::read_document< test::Tuned >( *tree, 1, c );
    REQUIRE( t );
    CHECK( c.texts.at( "duration" ) == "2 h in (0 h, 10 h) | 10 min" );
    CHECK( c.texts.at( "radii[1]" ) == "6.9e6 m" );
    CHECK( c.texts.at( "length" ) == "1 au" );

    // Unchanged: as read, its spelling kept.
    CHECK( cfg::emit_yaml( cfg::write_document( *t, 1, &c.texts ) ) == in );

    // Changed: each quantity in the one of its line's units that writes it shortest, reading back to its bits.
    test::Tuned changed = *t;
    changed.duration.value += 1.0;
    changed.inclination.value = cfg::parse_quantity( "30.5 deg", cfg::units::angle ).value();
    changed.thrust.value *= 2.0;
    changed.fraction = cfg::fixed( 0.85 );
    changed.radii[1].value = 6950.0;
    changed.length *= 2.0;
    const std::string out = cfg::emit_yaml( cfg::write_document( changed, 1, &c.texts ) );
    CHECK(
        out == "schema_version: 1\n"
               "duration: 2.000277777777778 h in (0 h, 10 h) | 10 min\n"
               "inclination: 30.5 deg\n"
               "thrust: 92 mN\n"
               "fraction: 85 %\n"
               "radii:\n"
               "  - 7000 km\n"
               "  - 6950000 m\n"
               "length: 2 au\n" );
    const auto back = read_as< test::Tuned >( out );
    REQUIRE( back );
    CHECK( cfg::same( *back, changed ) );

    // Without the texts: the fields' units, as before.
    const std::string internal = cfg::emit_yaml( cfg::write_document( changed, 1 ) );
    CHECK( internal.find( "duration: 7201 s in (0 s, 36000 s) | 600 s\n" ) != std::string::npos );
    CHECK( internal.find( "length: 299195741.4 km\n" ) != std::string::npos );
}

TEST_CASE( "units as read: every value in a unit reads back to its bits (spec 0032 increment 4.7)", "[config]" )
{
    // Values over thirteen decades in units whose factors are powers of ten (mN, %: every value in them) and others
    // (deg, h, au: the reader rounds the number before it multiplies, so not every double is reached; those are written
    // in the internal unit). Every text reads back to the same bits.
    struct Case
    {
        cfg::Unit unit;
        std::string_view symbol;
        int at_least; // of 2000 in the unit asked for
    };
    const std::array cases{ Case{ .unit = cfg::units::force, .symbol = "mN", .at_least = 2000 },
                            Case{ .unit = cfg::units::ratio, .symbol = "%", .at_least = 2000 },
                            Case{ .unit = cfg::units::angle, .symbol = "deg", .at_least = 1600 },
                            Case{ .unit = cfg::units::time, .symbol = "h", .at_least = 1600 },
                            Case{ .unit = cfg::units::length, .symbol = "au", .at_least = 1600 } };
    std::uint64_t state = 88172645463325252ULL; // xorshift64
    for ( const Case& k : cases )
    {
        const std::array< std::string_view, 1 > written{ k.symbol };
        cfg::Unit u = k.unit;
        u.written = written;
        int in_unit = 0;
        for ( int i = 0; i < 2000; ++i )
        {
            state ^= state << 13U;
            state ^= state >> 7U;
            state ^= state << 17U;
            const double mantissa = static_cast< double >( state >> 11U ) / 9007199254740992.0; // [0, 1)
            const double v = ( 0.5 + mantissa ) * std::pow( 10.0, static_cast< double >( i % 13 ) - 6.0 );
            const std::string text = cfg::format_quantity( v, u );
            const auto back = cfg::parse_quantity( text, k.unit );
            REQUIRE( back );
            CHECK( cfg::same( *back, v ) );
            const bool asked = text.ends_with( std::format( " {}", k.symbol ) );
            in_unit += asked ? 1 : 0;
            if ( !asked && k.unit.dimension != cfg::Dimension{} )
            {
                CHECK( text.ends_with( std::format( " {}", k.unit.symbol ) ) ); // else the internal unit
            }
        }
        std::println( "  {}: {} of 2000 written in it", k.symbol, in_unit );
        CHECK( in_unit >= k.at_least );
    }

    // The units of a text, each once, in order; names and numbers are not units.
    CHECK(
        cfg::unit_words( "Earth.semi_major_axis = 7010 km @ burn.end | 1 m" ) ==
        std::vector< std::string_view >{ "km", "m" } );
    CHECK( cfg::unit_words( "~ 2 h in (0 h, 10 h) | 10 min" ) == std::vector< std::string_view >{ "h", "min" } );
    CHECK( cfg::unit_words( "0.5 in (10 %, 100 %)" ) == std::vector< std::string_view >{ "%" } );
    CHECK( cfg::unit_words( "2026-01-02T00:00:00 TDB" ).empty() );
}

} // namespace lunorbit_unity_id
