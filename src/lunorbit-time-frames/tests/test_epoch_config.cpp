// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Epochs in configuration files (lunorbit/time_frames/host/config.hpp): the calendar date and the day count from
// 2000-01-01T00:00:00 of the scale, and the adjustable epoch (spec 0032 increment 2.2).
#include <expected>
#include <format>
#include <optional>
#include <string>
#include <string_view>
#include <tuple>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/host/config/adjustable.hpp"
#include "lunorbit/host/config/codec.hpp"
#include "lunorbit/host/config/describe.hpp"
#include "lunorbit/host/config/emit.hpp"
#include "lunorbit/host/config/schema.hpp"
#include "lunorbit/host/config/yaml.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/config.hpp"

namespace lunorbit_unity_id
{
namespace
{

namespace cfg = lunorbit::config;
using lunorbit::time_frames::Duration;
using Tdb = lunorbit::time_frames::Epoch< lunorbit::time_frames::TimeScale::TDB >;

namespace test
{
// NOLINTBEGIN(readability-redundant-member-init)
struct Window // an adjustable epoch, an optional one, and a plain epoch beside them
{
    cfg::Adjustable< Tdb > start{};
    std::optional< cfg::Adjustable< Tdb > > end{};
    Tdb at{};
};
// NOLINTEND(readability-redundant-member-init)
} // namespace test

} // namespace
} // namespace lunorbit_unity_id

template<>
struct lunorbit::config::Describe< lunorbit_unity_id::test::Window >
{
    using T = lunorbit_unity_id::test::Window;
    static constexpr std::string_view name = "Window";
    static constexpr std::string_view doc = "Epochs.";
    static constexpr auto fields = std::tuple{
        field( "start", &T::start, "The start." ),
        field( "end", &T::end, "The end." ),
        field( "at", &T::at, "An epoch." ).optional(),
    };
};

namespace lunorbit_unity_id
{
namespace
{

[[nodiscard]] std::expected< test::Window, std::string > read( std::string_view body )
{
    const std::string yaml = "schema_version: 1\n" + std::string{ body };
    const auto tree = cfg::parse_yaml( yaml, "window.yaml" );
    if ( !tree )
    {
        return std::unexpected{ std::format( "{}", tree.error() ) };
    }
    cfg::ReadContext c{ .file = "window.yaml" };
    auto w = cfg::read_document< test::Window >( *tree, 1, c );
    if ( !w )
    {
        return std::unexpected{ std::format( "{}", w.error() ) };
    }
    return *w;
}

[[nodiscard]] std::string error( std::string_view body )
{
    const auto r = read( body );
    return r ? std::string{ "(read)" } : r.error();
}

[[nodiscard]] std::expected< Tdb, std::string > epoch( std::string_view text )
{
    return cfg::Scalar< Tdb >::read( text );
}

[[nodiscard]] Tdb days( std::int64_t whole, std::int64_t seconds = 0, std::int64_t attoseconds = 0 )
{
    return Tdb::from_offset( Duration::from_days( whole ) + Duration::from_parts( seconds, attoseconds ) );
}

} // namespace

TEST_CASE(
    "epochs in files: a calendar date or a day count from 2000-01-01T00:00:00 (spec 0032 increment 2.2)", "[config]" )
{
    // A day count, read exactly from its decimal text: 0.23 d is 19 872 s.
    CHECK( epoch( "9800.23 TDB" ) == days( 9800, 19'872 ) );
    CHECK( epoch( "9800.23 TDB" ) == epoch( "2026-10-31T05:31:12 TDB" ) );
    CHECK( epoch( "0 TDB" ) == Tdb{} );
    CHECK( epoch( "+1 TDB" ) == days( 1 ) );
    CHECK( epoch( ".5 TDB" ) == days( 0, 43'200 ) );
    CHECK( epoch( "-0.5 TDB" ) == days( 0, -43'200 ) );
    CHECK( epoch( "11139. TDB" ) == epoch( "2030-07-01T00:00:00 TDB" ) );
    CHECK( epoch( "0.000000000000000001 TDB" ) == days( 0, 0, 86'400 ) ); // 1e-18 d
    CHECK( epoch( "0.123456789012345678 TDB" ) == days( 0, 10'666, 666'570'666'666'579'200 ) );

    // The calendar's years bound it, so that the writer can write it.
    CHECK( epoch( "-730485 TDB" ) == epoch( "0000-01-01T00:00:00 TDB" ) );
    CHECK( cfg::Scalar< Tdb >::write( *epoch( "-730485 TDB" ) ).scalar == "0000-01-01T00:00:00 TDB" );
    CHECK( epoch( "2921939.5 TDB" ) );
    CHECK( epoch( "2921940 TDB" ).error() == "'2921940 TDB' lies outside the years 0000 to 9999" );
    CHECK( epoch( "-730485.5 TDB" ).error() == "'-730485.5 TDB' lies outside the years 0000 to 9999" );
    CHECK( epoch( "123456789012 TDB" ).error() == "'123456789012 TDB' lies outside the years 0000 to 9999" );
    CHECK(
        epoch( "0.1234567890123456789 TDB" ).error() ==
        "'0.1234567890123456789 TDB': a day count has at most 18 fraction digits" );

    // Its own scale only; no exponent; no sign of an adjustable value.
    CHECK(
        epoch( "9800.23 TT" ).error() ==
        "'9800.23 TT' is not an epoch in TDB (YYYY-MM-DDThh:mm:ss[.f] TDB, or days from 2000-01-01T00:00:00 TDB)" );
    CHECK( !epoch( "9.8e3 TDB" ) );
    CHECK( !epoch( ". TDB" ) );
    CHECK( epoch( "= 9800 TDB" ).error() == "this value cannot be freed; write '9800 TDB'" );

    // The schema's pattern has both forms.
    const std::string pattern = cfg::Scalar< Tdb >::schema().entries[1].value.scalar;
    CHECK( pattern.starts_with( "^([0-9]{4}-" ) );
    CHECK( pattern.ends_with( R"(|[-+]?([0-9]+(\.[0-9]{0,18})?|\.[0-9]{1,18})) TDB$)" ) );
}

TEST_CASE( "adjustable epochs: the line, its checks, the long form (spec 0032 increment 2.2)", "[config]" )
{
    // The examples' two epoch lines (reports/scenario-examples, raise.yaml and two-ended.yaml): a bare epoch fixed,
    // one with bounds and a scale free (increment 2.6).
    const auto w = read(
        "start: 2030-03-01T00:00:00 TDB\n"
        "end: 2030-07-01T00:00:00 TDB in (2030-06-01T00:00:00 TDB, 2030-08-01T00:00:00 TDB) | 1 d\n" );
    REQUIRE( w );
    CHECK( !w->start.free );
    CHECK( w->start.value == days( 11'017 ) );
    CHECK( !w->start.min );
    CHECK( !w->start.scale );
    REQUIRE( w->end );
    const cfg::Adjustable< Tdb > end = w->end.value_or( cfg::Adjustable< Tdb >{} );
    CHECK( end.free );
    CHECK( end.value == days( 11'139 ) );
    CHECK( end.min == days( 11'109 ) );
    CHECK( end.max == days( 11'170 ) );
    CHECK( end.scale == 86'400.0 );

    // The same in day counts; an open bound.
    const auto counted = read( "start: = 11017 TDB\nend: ~ 11139 TDB in (11109 TDB, 11170 TDB) | 1 d\n" );
    REQUIRE( counted );
    CHECK( cfg::same( *counted, *w ) );
    const auto open = read( "start: ~ 11017 TDB in (-inf, 11020.5 TDB)\n" );
    REQUIRE( open );
    CHECK( !open->start.min );
    CHECK( open->start.max == days( 11'020, 43'200 ) );
    const auto half = read( "start: 11017 TDB in (, 11020.5 TDB)\n" );
    REQUIRE( half );
    CHECK( cfg::same( *half, *open ) );
    CHECK(
        error( "start: 11017 TDB in (, )\n" ) ==
        "window.yaml:2:21: config: start: no bound given; leave out 'in (, )' (a free value without bounds is '~ 11017 "
        "TDB')" );

    // Written with a sign only where the rule needs one, its epochs as calendar dates, its scale in s; read back the
    // same.
    const std::string text = cfg::emit_yaml( cfg::write_document( *counted, 1 ) );
    CHECK( text.find( "start: 2030-03-01T00:00:00 TDB\n" ) != std::string::npos );
    CHECK(
        text.find( "end: 2030-07-01T00:00:00 TDB in (2030-06-01T00:00:00 TDB, 2030-08-01T00:00:00 TDB) | 86400 s\n" ) !=
        std::string::npos );
    const auto back = read( text.substr( text.find( '\n' ) + 1 ) );
    REQUIRE( back );
    CHECK( cfg::same( *back, *counted ) );
    test::Window made{ .start = cfg::free( days( 1 ) ) };
    made.start.min = days( 0 );
    CHECK(
        cfg::emit_yaml( cfg::write_document( made, 1 ) )
            .find( "start: 2000-01-02T00:00:00 TDB in (2000-01-01T00:00:00 TDB, )\n" ) != std::string::npos );
    CHECK(
        cfg::emit_yaml( cfg::write_document( test::Window{ .start = cfg::free( days( 1 ) ) }, 1 ) )
            .find( "start: ~ 2000-01-02T00:00:00 TDB\n" ) != std::string::npos );

    // Each check at its token's column (the line starts at column 8).
    CHECK(
        error( "start: ~ 2030-03-01T00:00:00 TDB | 10 km\n" ) ==
        "window.yaml:2:36: config: start: the scale of an epoch is a duration, got '10 km'" );
    CHECK(
        error( "start: ~ 2030-03-01T00:00:00 TDB in (inf, 2030-04-01T00:00:00 TDB)\n" ) ==
        "window.yaml:2:38: config: start: the lower bound is an epoch or -inf, got 'inf'" );
    CHECK(
        error( "start: ~ 2030-03-01T00:00:00 TDB in (2030-04-01T00:00:00 TDB, 2030-02-01T00:00:00 TDB)\n" ) ==
        "window.yaml:2:38: config: start: the lower bound 2030-04-01T00:00:00 TDB is not below the upper bound "
        "2030-02-01T00:00:00 TDB" );
    CHECK(
        error( "start: ~ 11200 TDB in (11109 TDB, 11170 TDB)\n" ) ==
        "window.yaml:2:10: config: start: the value 11200 TDB lies outside its bounds (11109 TDB, 11170 TDB)" );
    CHECK(
        error( "start: = 2030-03-01T00:00:00 TT\n" ) ==
        "window.yaml:2:10: config: start: '2030-03-01T00:00:00 TT' is not an epoch in TDB (YYYY-MM-DDThh:mm:ss[.f] "
        "TDB, or days from 2000-01-01T00:00:00 TDB)" );
    CHECK(
        error( "start: ~ 2030-03-01T00:00:00 TDB in (2030-02-01T00:00:00 TDB, 2030-04-01T00:00:00 TDB\n" ) ==
        "window.yaml:2:86: config: start: expected ')' after the bounds, found the end" );
    CHECK(
        error( "start: ~\n" ) ==
        "window.yaml:2:8: config: start: expected an epoch, got nothing (a free epoch is '~ EPOCH', its first guess)" );

    // The long form: its errors at their keys.
    const auto long_form = read( "start:\n  value: 11017 TDB\n  free: true\n  scale: 2 h\n" );
    REQUIRE( long_form );
    CHECK( long_form->start.scale == 7'200.0 );
    CHECK( !read( "start:\n  value: 11017 TDB\n" ).value().start.free );
    CHECK( read( "start:\n  value: 11017 TDB\n  scale: 2 h\n" ).value().start.free );
    CHECK(
        error( "start:\n  value: 11017 TDB\n  free: true\n  scale: 2 km\n" ) ==
        "window.yaml:5:10: config: start.scale: the scale of an epoch is a duration, got '2 km'" );
    CHECK(
        error( "start:\n  value: 11017 TDB\n  free: true\n  min: 11020 TDB\n" ) ==
        "window.yaml:3:10: config: start.value: the value 11017 TDB lies outside its bounds (11020 TDB, inf)" );
    CHECK(
        error( "start:\n  value: 11017 TDB\n  free: true\n  max: -inf\n" ) ==
        "window.yaml:5:8: config: start.max: the upper bound is an epoch or inf, got '-inf'" );

    // A plain epoch field takes a day count, and refuses a sign.
    const auto plain = read( "start: = 0 TDB\nat: 9800.23 TDB\n" );
    REQUIRE( plain );
    CHECK( plain->at == days( 9800, 19'872 ) );
    CHECK(
        error( "start: = 0 TDB\nat: ~ 9800.23 TDB\n" ) ==
        "window.yaml:3:5: config: at: this value cannot be freed; write '9800.23 TDB'" );

    // The schema: the line's pattern or the long form.
    const std::string schema = cfg::document_schema< test::Window >( "Test window", 1 );
    CHECK( schema.find( R"("$ref": "#/$defs/AdjustableValue")" ) != std::string::npos );
    CHECK( schema.find( R"("pattern": "^([~=] *)?([0-9]{4}-)" ) != std::string::npos );
    CHECK( schema.find( "\"2030-01-01T00:00:00 TDB\"" ) != std::string::npos );
}

} // namespace lunorbit_unity_id
