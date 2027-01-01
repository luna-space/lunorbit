// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Epoch text: CCSDS ASCII time codes A and B, exact parsing and formatting, conversions while parsing
// (spec 0006, "Text format"; acceptance test 7).
#include <array>
#include <cstdint>
#include <random>
#include <string>
#include <string_view>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/time_frames/calendar.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/epoch_text.hpp"
#include "lunorbit/time_frames/time_error.hpp"
#include "lunorbit/time_frames/utc.hpp"

namespace lunorbit_unity_id
{

using lunorbit::time_frames::Duration;
using lunorbit::time_frames::Epoch;
using lunorbit::time_frames::TimeError;
using lunorbit::time_frames::TimeScale;

namespace tf = lunorbit::time_frames;

namespace
{

template< TimeScale S >
Epoch< S > parse( std::string_view text )
{
    const auto e{ tf::parse_epoch< S >( text ) };
    INFO( text << ( e ? "" : ": " + e.error().message ) );
    REQUIRE( e );
    return *e;
}

template< TimeScale S >
int round_trip_failures()
{
    std::mt19937_64 rng{ 9 + static_cast< unsigned >( S ) };
    std::uniform_int_distribution< std::int64_t > s{ -3'000'000'000, 3'000'000'000 }; // 1905 .. 2095
    std::uniform_int_distribution< std::int64_t > a{ 0, 999'999'999'999'999'999 };
    int failures{ 0 };
    for ( int i{ 0 }; i < 10'000; ++i )
    {
        const auto e{ Epoch< S >::from_offset( Duration::from_parts( s( rng ), a( rng ) ) ) };
        const auto back{ tf::parse_epoch< S >( tf::format_epoch( e, 18 ) ) };
        failures += ( back && *back == e ) ? 0 : 1;
    }
    return failures;
}

} // namespace

TEST_CASE( "Epoch text: known values and both CCSDS forms", "[time][text]" )
{
    const auto t0{ parse< TimeScale::TDB >( "2026-01-01T00:00:00 TDB" ) };
    CHECK( t0.offset() == Duration::from_seconds( 820'540'800 ) );
    CHECK( tf::format_epoch( t0, 0 ) == "2026-01-01T00:00:00 TDB" );
    CHECK( tf::format_epoch( t0 ) == "2026-01-01T00:00:00.000000000 TDB" );
    CHECK( tf::format_epoch( Epoch< TimeScale::TT >{} ) == "2000-01-01T00:00:00.000000000 TT" );
    CHECK(
        parse< TimeScale::TT >( "2026-032T12:00:00.25 TT" ) == parse< TimeScale::TT >( "2026-02-01T12:00:00.25 TT" ) );
    CHECK( parse< TimeScale::TT >( "2024-366T00:00:00 TT" ) == parse< TimeScale::TT >( "2024-12-31T00:00:00 TT" ) );
    CHECK(
        parse< TimeScale::GPS >( "2026-01-01T00:00:00.123456789012345678 GPS" ).offset().attoseconds() ==
        123'456'789'012'345'678 );
    CHECK(
        tf::format_epoch( parse< TimeScale::TAI >( "1999-12-31T23:59:59.5 TAI" ), 3 ) ==
        "1999-12-31T23:59:59.500 TAI" );
}

TEST_CASE( "Epoch text: format then parse is the identity with 18 digits (spec 0006 test 7)", "[time][text]" )
{
    CHECK( round_trip_failures< TimeScale::TAI >() == 0 );
    CHECK( round_trip_failures< TimeScale::TT >() == 0 );
    CHECK( round_trip_failures< TimeScale::TDB >() == 0 );
    CHECK( round_trip_failures< TimeScale::GPS >() == 0 );
}

TEST_CASE( "Epoch text: rounding to fewer digits carries exactly", "[time][text]" )
{
    const auto e{ parse< TimeScale::TT >( "2025-12-31T23:59:59.9999999995 TT" ) };
    CHECK( tf::format_epoch( e, 9 ) == "2026-01-01T00:00:00.000000000 TT" ); // tie: toward the later epoch
    const auto f{ parse< TimeScale::TT >( "2025-12-31T23:59:59.9999999994999 TT" ) };
    CHECK( tf::format_epoch( f, 9 ) == "2025-12-31T23:59:59.999999999 TT" );
    CHECK( tf::format_epoch( parse< TimeScale::TT >( "2026-06-30T12:00:00.5 TT" ), 0 ) == "2026-06-30T12:00:01 TT" );
    CHECK(
        tf::format_epoch( parse< TimeScale::TT >( "1999-12-31T23:59:59.25 TT" ), 1 ) ==
        "1999-12-31T23:59:59.3 TT" ); // negative offset, tie rounds up as well
    CHECK( tf::format_epoch( e, 30 ) == tf::format_epoch( e, 18 ) );
}

TEST_CASE( "Epoch text: conversions while parsing (spec 0006 eqs. (9), (10))", "[time][text]" )
{
    CHECK(
        parse< TimeScale::TAI >( "2026-01-01T00:00:32.184 TT" ) ==
        parse< TimeScale::TAI >( "2026-01-01T00:00:00 TAI" ) );
    CHECK(
        parse< TimeScale::GPS >( "2026-01-01T00:00:00 TAI" ) == parse< TimeScale::GPS >( "2025-12-31T23:59:41 GPS" ) );
    CHECK(
        tf::format_epoch( parse< TimeScale::TT >( "2016-12-31T23:59:60.5 UTC" ), 3 ) == "2017-01-01T00:01:08.684 TT" );
    CHECK(
        parse< TimeScale::TAI >( "2017-01-01T00:00:00 UTC" ) == parse< TimeScale::TAI >( "2017-01-01T00:00:37 TAI" ) );

    const auto tdb_from_tt{ tf::parse_epoch< TimeScale::TDB >( "2026-01-01T00:00:00 TT" ) };
    REQUIRE( !tdb_from_tt );
    CHECK( tdb_from_tt.error().message.find( tf::describe( TimeError::UnsupportedConversion ) ) != std::string::npos );
    CHECK( !tf::parse_epoch< TimeScale::TDB >( "2026-01-01T00:00:00 UTC" ) );
    CHECK( !tf::parse_epoch< TimeScale::TT >( "2026-01-01T00:00:00 TDB" ) );
}

TEST_CASE( "Epoch text: UTC formatting shows 23:59:60 (spec 0006 eq. (11))", "[time][text]" )
{
    const auto inside{ parse< TimeScale::TAI >( "2017-01-01T00:00:36.5 TAI" ) };
    CHECK( *tf::format_utc( inside, tf::LeapSecondTable::iers(), 3 ) == "2016-12-31T23:59:60.500 UTC" );
    // Rounded in TAI first: 36.9996 s -> 37.000 s TAI, the first instant of 2017 UTC.
    const auto late{ parse< TimeScale::TAI >( "2017-01-01T00:00:36.9996 TAI" ) };
    CHECK( *tf::format_utc( late, tf::LeapSecondTable::iers(), 3 ) == "2017-01-01T00:00:00.000 UTC" );
    CHECK( !tf::format_utc( parse< TimeScale::TAI >( "1960-01-01T00:00:00 TAI" ) ) );
}

TEST_CASE( "Epoch text: malformed strings are rejected", "[time][text]" )
{
    struct Case
    {
        std::string_view text;
        TimeError error;
    };
    const std::array cases{
        Case{ .text = "", .error = TimeError::Syntax },
        Case{ .text = "2026-01-01", .error = TimeError::Syntax },
        Case{ .text = "2026-01-01T00:00:00", .error = TimeError::Syntax },
        Case{ .text = "2026-01-01T00:00:00 XYZ", .error = TimeError::UnknownScale },
        Case{ .text = "2026-01-01T00:00:00 TT ", .error = TimeError::UnknownScale },
        Case{ .text = "2026-01-01T00:00:00  TT", .error = TimeError::UnknownScale },
        Case{ .text = "2026-01-01T00:00:00 tt", .error = TimeError::UnknownScale },
        Case{ .text = "2026-1-01T00:00:00 TT", .error = TimeError::Syntax },
        Case{ .text = "2026-01-01 00:00:00 TT", .error = TimeError::Syntax },
        Case{ .text = "2026-01-01T00:00 TT", .error = TimeError::Syntax },
        Case{ .text = "2026-01-01T00:00:00. TT", .error = TimeError::Syntax },
        Case{ .text = "2026-01-01T00:00:00.1234567890123456789 TT", .error = TimeError::Syntax },
        Case{ .text = "+2026-01-01T00:00:00 TT", .error = TimeError::Syntax },
        Case{ .text = "2026-02-30T00:00:00 TT", .error = TimeError::InvalidDate },
        Case{ .text = "2026-00-10T00:00:00 TT", .error = TimeError::InvalidDate },
        Case{ .text = "2026-366T00:00:00 TT", .error = TimeError::InvalidDate },
        Case{ .text = "2026-000T00:00:00 TT", .error = TimeError::InvalidDate },
        Case{ .text = "2026-01-01T24:00:00 TT", .error = TimeError::InvalidTime },
        Case{ .text = "2026-01-01T00:60:00 TT", .error = TimeError::InvalidTime },
        Case{ .text = "2026-01-01T00:00:60 TT", .error = TimeError::InvalidTime },
        Case{ .text = "2016-12-30T23:59:60 UTC", .error = TimeError::InvalidLeapSecond },
        Case{ .text = "1971-06-30T00:00:00 UTC", .error = TimeError::OutsideLeapSecondTable },
    };
    for ( const auto& c : cases )
    {
        const auto e{ tf::parse_epoch< TimeScale::TT >( c.text ) };
        INFO( "'" << c.text << "'" );
        REQUIRE( !e );
        CHECK( e.error().component == "time_frames.epoch" );
        CHECK( e.error().message.find( tf::describe( c.error ) ) != std::string::npos );
        CHECK( e.error().message.find( c.text ) != std::string::npos );
    }
}

} // namespace lunorbit_unity_id
