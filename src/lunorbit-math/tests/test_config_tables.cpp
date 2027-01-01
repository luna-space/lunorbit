// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// The field tables as data (spec 0032 section 8.1, increment 5.1): a type with a field of every kind gives the
// expected document; every type it reaches once; the defaults as the writer writes them.
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <limits>
#include <optional>
#include <string>
#include <string_view>
#include <tuple>
#include <variant>
#include <vector>

#include <Eigen/Core>
#include <catch2/catch_test_macros.hpp>

#include "lunorbit/host/config/adjustable.hpp"
#include "lunorbit/host/config/codec.hpp"
#include "lunorbit/host/config/describe.hpp"
#include "lunorbit/host/config/emit.hpp"
#include "lunorbit/host/config/names.hpp"
#include "lunorbit/host/config/node.hpp"
#include "lunorbit/host/config/tables.hpp"
#include "lunorbit/host/config/units.hpp"

namespace lunorbit_unity_id
{

namespace cfg = lunorbit::config;

namespace
{
namespace tables_test
{

enum class Mode : std::uint8_t
{
    Fast,
    Slow,
};

// NOLINTBEGIN(readability-redundant-member-init)
struct Stop
{
    double at{ 0.0 };
};

struct Go // every field may be left out: written by its type alone
{
    double thrust{ 0.0 };
};

struct Part // a named list's entry
{
    std::string name{};
    double mass{ 1.0 };
};

struct Inner
{
    bool on{ false };
};

struct Everything
{
    Mode mode{ Mode::Slow };
    std::int32_t count{ 3 };
    bool on{ true };
    std::string label{ "a" };
    std::filesystem::path file{};
    double share{ 0.5 };
    double radius{ 7000.0 };
    double open{ std::numeric_limits< double >::quiet_NaN() };
    std::optional< double > margin{};
    std::vector< double > steps{};
    std::vector< std::variant< Stop, Go > > pieces{};
    std::vector< Part > parts{};
    cfg::Ref< Part > main{};
    cfg::Adjustable<> duration{ .value = 3600.0 };
    Eigen::Vector3d axis{ 0.0, 0.0, 1.0 };
    Eigen::Matrix2d gain = Eigen::Matrix2d::Identity();
    Inner inner{};
};
// NOLINTEND(readability-redundant-member-init)

} // namespace tables_test
} // namespace

} // namespace lunorbit_unity_id

template<>
struct lunorbit::config::Choices< lunorbit_unity_id::tables_test::Mode >
{
    using Mode = lunorbit_unity_id::tables_test::Mode;
    static constexpr std::array names{
        Choice< Mode >{ .value = Mode::Fast, .name = "fast", .doc = "Fast." },
        Choice< Mode >{ .value = Mode::Slow, .name = "slow", .doc = "Slow." },
    };
};

template<>
struct lunorbit::config::Describe< lunorbit_unity_id::tables_test::Stop >
{
    static constexpr std::string_view name = "Stop";
    static constexpr std::string_view doc = "A stop.";
    static constexpr std::string_view tag = "stop";
    static constexpr auto fields =
        std::tuple{ field( "at", &lunorbit_unity_id::tables_test::Stop::at, "Where.", units::time ) };
};

template<>
struct lunorbit::config::Describe< lunorbit_unity_id::tables_test::Go >
{
    static constexpr std::string_view name = "Go";
    static constexpr std::string_view doc = "A go.";
    static constexpr std::string_view tag = "go";
    static constexpr auto fields = std::tuple{
        field( "thrust", &lunorbit_unity_id::tables_test::Go::thrust, "Its thrust.", units::force ).optional()
    };
};

template<>
struct lunorbit::config::Describe< lunorbit_unity_id::tables_test::Part >
{
    using T = lunorbit_unity_id::tables_test::Part;
    static constexpr std::string_view name = "Part";
    static constexpr std::string_view doc = "A part.";
    static constexpr std::string_view key = "name";
    static constexpr auto fields = std::tuple{
        field( "name", &T::name, "Its name." ),
        field( "mass", &T::mass, "Its mass.", units::mass ).positive().optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit_unity_id::tables_test::Inner >
{
    static constexpr std::string_view name = "Inner";
    static constexpr std::string_view doc = "An inner section.";
    static constexpr auto fields =
        std::tuple{ field( "on", &lunorbit_unity_id::tables_test::Inner::on, "Whether it is on." ).optional() };
};

template<>
struct lunorbit::config::Describe< lunorbit_unity_id::tables_test::Everything >
{
    using T = lunorbit_unity_id::tables_test::Everything;
    static constexpr std::string_view name = "Everything";
    static constexpr std::string_view doc = "A field of every kind.";
    static constexpr std::string_view kind = "everything";
    static constexpr auto fields = std::tuple{
        field( "mode", &T::mode, "A choice." ).optional(),
        field( "count", &T::count, "An integer." ).at_least( 2.0 ).optional(),
        field( "on", &T::on, "A flag." ).optional(),
        field( "label", &T::label, "A text." ).optional(),
        field( "file", &T::file, "A path." ),
        field( "share", &T::share, "A share.", units::ratio ).between( 0.0, 1.0 ).optional(),
        field( "radius", &T::radius, "A radius.", units::length ).positive().optional(),
        field( "open", &T::open, "A value NaN marks as absent.", units::angle ).nan_when_absent(),
        field( "margin", &T::margin, "An optional length.", units::length ),
        field( "steps", &T::steps, "Durations.", units::time ).optional(),
        field( "pieces", &T::pieces, "Stops and goes." ).optional(),
        field( "parts", &T::parts, "Named parts." ).optional(),
        field( "main", &T::main, "The main part." ),
        field( "duration", &T::duration, "An adjustable duration.", units::time ).optional(),
        field( "axis", &T::axis, "A direction." ).optional(),
        field( "gain", &T::gain, "A matrix." ).optional(),
        field( "inner", &T::inner, "A section." ).optional(),
    };
};

namespace lunorbit_unity_id
{

namespace
{

// The entry `key` of a mapping, which must be there.
[[nodiscard]] const cfg::Node& at( const cfg::Node& m, std::string_view key )
{
    const cfg::Entry* e = cfg::find( m, key );
    REQUIRE( e != nullptr );
    return e->value;
}

// A scalar's text at `key`, or "-" where the key is absent.
[[nodiscard]] std::string text_at( const cfg::Node& m, std::string_view key )
{
    const cfg::Entry* e = cfg::find( m, key );
    return e == nullptr ? std::string{ "-" } : e->value.scalar;
}

// A type's field by its key.
[[nodiscard]] const cfg::Node& field_of( const cfg::Node& d, std::string_view type, std::string_view key )
{
    for ( const cfg::Node& f : at( at( at( d, "types" ), type ), "fields" ).items )
    {
        if ( text_at( f, "key" ) == key )
        {
            return f;
        }
    }
    FAIL( "no field " << key << " in " << type );
    static const cfg::Node none{};
    return none;
}

[[nodiscard]] std::vector< std::string > texts( const cfg::Node& s )
{
    std::vector< std::string > out;
    out.reserve( s.items.size() );
    for ( const cfg::Node& n : s.items )
    {
        out.push_back( n.scalar );
    }
    return out;
}

} // namespace

TEST_CASE( "the table document: every kind of field", "[config][tables]" )
{
    const cfg::Node d = cfg::tables< tables_test::Everything >();
    CHECK( text_at( d, "root" ) == "Everything" );
    std::vector< std::string > names;
    names.reserve( at( d, "types" ).entries.size() );
    for ( const cfg::Entry& e : at( d, "types" ).entries )
    {
        names.push_back( e.key );
    }
    CHECK( names == std::vector< std::string >{ "Everything", "Stop", "Go", "Part", "Inner" } );
    const cfg::Node& everything = at( at( d, "types" ), "Everything" );
    CHECK( text_at( everything, "doc" ) == "A field of every kind." );
    CHECK( text_at( everything, "kind" ) == "everything" );
    CHECK( at( everything, "fields" ).items.size() == 17 );
    CHECK( text_at( at( at( d, "types" ), "Part" ), "key" ) == "name" );
    CHECK( text_at( at( at( d, "types" ), "Go" ), "tag" ) == "go" );

    const auto& mode = field_of( d, "Everything", "mode" );
    CHECK( text_at( mode, "type" ) == "choice" );
    CHECK( texts( at( mode, "choices" ) ) == std::vector< std::string >{ "fast", "slow" } );
    CHECK( text_at( mode, "default" ) == "slow" );
    CHECK( text_at( mode, "required" ) == "false" );
    CHECK( text_at( mode, "doc" ) == "A choice." );

    const auto& count = field_of( d, "Everything", "count" );
    CHECK( text_at( count, "type" ) == "integer" );
    CHECK( text_at( at( count, "lower" ), "value" ) == "2" );
    CHECK( text_at( at( count, "lower" ), "exclusive" ) == "false" );
    CHECK( text_at( count, "upper" ) == "-" );
    CHECK( text_at( count, "default" ) == "3" );

    CHECK( text_at( field_of( d, "Everything", "on" ), "type" ) == "boolean" );
    CHECK( text_at( field_of( d, "Everything", "on" ), "default" ) == "true" );
    CHECK( text_at( field_of( d, "Everything", "label" ), "type" ) == "text" );
    CHECK( text_at( field_of( d, "Everything", "label" ), "default" ) == "a" );
    CHECK( text_at( field_of( d, "Everything", "file" ), "type" ) == "path" );
    CHECK( text_at( field_of( d, "Everything", "file" ), "required" ) == "true" );
    CHECK( text_at( field_of( d, "Everything", "file" ), "default" ) == "-" );

    const auto& share = field_of( d, "Everything", "share" );
    CHECK( text_at( share, "type" ) == "ratio" );
    CHECK( text_at( share, "default" ) == "0.5" );
    CHECK( text_at( at( share, "upper" ), "value" ) == "1" );

    const auto& radius = field_of( d, "Everything", "radius" );
    CHECK( text_at( radius, "type" ) == "quantity" );
    CHECK( text_at( radius, "unit" ) == "km" );
    CHECK( text_at( radius, "dimension" ) == "length" );
    CHECK( texts( at( radius, "units" ) ) == std::vector< std::string >{ "km", "m" } );
    CHECK( text_at( at( radius, "lower" ), "exclusive" ) == "true" );
    CHECK( text_at( radius, "default" ) == "7000 km" );

    const auto& open = field_of( d, "Everything", "open" );
    CHECK( text_at( open, "type" ) == "quantity" );
    CHECK( text_at( open, "absent" ) == "nan" );
    CHECK( text_at( open, "required" ) == "false" );
    CHECK( text_at( open, "default" ) == "-" );
    CHECK( texts( at( open, "units" ) ) == std::vector< std::string >{ "deg", "rad" } );

    const auto& margin = field_of( d, "Everything", "margin" );
    CHECK( text_at( margin, "type" ) == "quantity" );
    CHECK( text_at( margin, "required" ) == "false" );
    CHECK( text_at( margin, "default" ) == "-" );

    const auto& steps = field_of( d, "Everything", "steps" );
    CHECK( text_at( steps, "type" ) == "list" );
    CHECK( text_at( at( steps, "item" ), "type" ) == "quantity" );
    CHECK( text_at( at( steps, "item" ), "unit" ) == "s" );
    CHECK( text_at( steps, "default" ) == "-" );

    const auto& pieces = field_of( d, "Everything", "pieces" );
    CHECK( text_at( pieces, "type" ) == "list" );
    const auto& alternatives = at( at( pieces, "item" ), "alternatives" );
    REQUIRE( alternatives.items.size() == 2 );
    CHECK( text_at( alternatives.items[0], "tag" ) == "stop" );
    CHECK( text_at( alternatives.items[0], "of" ) == "Stop" );
    CHECK( text_at( alternatives.items[0], "alone" ) == "false" );
    CHECK( text_at( alternatives.items[1], "of" ) == "Go" );
    CHECK( text_at( alternatives.items[1], "alone" ) == "true" );

    CHECK( text_at( field_of( d, "Everything", "parts" ), "type" ) == "named_list" );
    CHECK( text_at( field_of( d, "Everything", "parts" ), "of" ) == "Part" );
    CHECK( text_at( field_of( d, "Everything", "main" ), "type" ) == "reference" );
    CHECK( text_at( field_of( d, "Everything", "main" ), "of" ) == "Part" );
    CHECK( text_at( field_of( d, "Everything", "main" ), "required" ) == "true" );

    const auto& duration = field_of( d, "Everything", "duration" );
    CHECK( text_at( duration, "type" ) == "adjustable" );
    CHECK( text_at( at( duration, "value" ), "type" ) == "quantity" );
    CHECK( text_at( at( duration, "value" ), "unit" ) == "s" );
    CHECK( text_at( duration, "default" ) == "3600 s" );

    const auto& axis = field_of( d, "Everything", "axis" );
    CHECK( text_at( axis, "type" ) == "vector" );
    CHECK( text_at( axis, "rows" ) == "3" );
    CHECK( texts( at( axis, "default" ) ) == std::vector< std::string >{ "0", "0", "1" } );
    const auto& gain = field_of( d, "Everything", "gain" );
    CHECK( text_at( gain, "type" ) == "matrix" );
    CHECK( text_at( gain, "columns" ) == "2" );

    const auto& inner = field_of( d, "Everything", "inner" );
    CHECK( text_at( inner, "type" ) == "object" );
    CHECK( text_at( inner, "of" ) == "Inner" );
    CHECK( text_at( inner, "default" ) == "-" );
    CHECK( text_at( field_of( d, "Inner", "on" ), "default" ) == "false" );

    // JSON as it is: the emitter takes the document.
    const std::string json = cfg::emit_json( d );
    CHECK( json.contains( "\"root\": \"Everything\"" ) );
}

} // namespace lunorbit_unity_id
