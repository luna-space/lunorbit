// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Calendar, leap seconds and UTC -> TAI against PyERFA reference data (spec 0006, acceptance tests 3, 4
// and 5; oracle/independent/gen_time_reference.py). Tier K only, so it also runs in the on-board build.
#include <charconv>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <sstream>
#include <string>
#include <system_error>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/time_frames/calendar.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/utc.hpp"

namespace lunorbit_unity_id
{

using lunorbit::time_frames::CalendarDate;
using lunorbit::time_frames::DateTime;
using lunorbit::time_frames::Duration;
using lunorbit::time_frames::LeapSecondTable;

namespace tf = lunorbit::time_frames;

namespace
{

constexpr std::int64_t mjd_2000{ 51'544 };

std::vector< std::vector< std::string > > reference_lines( char kind )
{
    std::ifstream in{ LUNORBIT_TIME_REFERENCE_PATH };
    REQUIRE( in );
    std::vector< std::vector< std::string > > out;
    std::string line;
    while ( std::getline( in, line ) )
    {
        if ( line.empty() || line[0] != kind )
        {
            continue;
        }
        std::istringstream fields{ line.substr( 1 ) };
        std::vector< std::string > f;
        std::string w;
        while ( fields >> w )
        {
            f.push_back( w );
        }
        out.push_back( f );
    }
    return out;
}

std::int64_t to_int( const std::string& s )
{
    std::int64_t v{};
    const auto r{ std::from_chars( s.data(), s.data() + s.size(), v ) };
    REQUIRE( r.ec == std::errc{} );
    return v;
}

// "59.123456789" -> second 59 and attoseconds, exactly.
void parse_seconds( const std::string& text, std::int32_t& second, std::int64_t& atto )
{
    const auto dot{ text.find( '.' ) };
    second = static_cast< std::int32_t >( to_int( text.substr( 0, dot ) ) );
    atto = 0;
    if ( dot != std::string::npos )
    {
        std::string digits{ text.substr( dot + 1 ) };
        REQUIRE( digits.size() <= 18 );
        digits.resize( 18, '0' );
        atto = to_int( digits );
    }
}

} // namespace

TEST_CASE( "Calendar day numbers equal ERFA cal2jd (spec 0006 test 3)", "[time][erfa]" )
{
    const auto lines{ reference_lines( 'C' ) };
    REQUIRE( lines.size() > 10'000 );
    int failures{ 0 };
    for ( const auto& f : lines )
    {
        const CalendarDate d{ .year = to_int( f[0] ),
                              .month = static_cast< std::int32_t >( to_int( f[1] ) ),
                              .day = static_cast< std::int32_t >( to_int( f[2] ) ) };
        const std::int64_t n{ to_int( f[3] ) - mjd_2000 };
        failures += ( tf::days_from_civil( d ) == n && tf::civil_from_days( n ) == d ) ? 0 : 1;
    }
    CHECK( failures == 0 );
}

TEST_CASE( "TAI - UTC equals ERFA dat on every day 1972 .. 2026 (spec 0006 test 4)", "[time][erfa]" )
{
    const auto runs{ reference_lines( 'A' ) };
    REQUIRE( runs.size() == 28 );
    const LeapSecondTable table{ LeapSecondTable::iers() };
    std::int64_t days{ 0 };
    int failures{ 0 };
    for ( const auto& f : runs )
    {
        for ( std::int64_t mjd{ to_int( f[0] ) }; mjd <= to_int( f[1] ); ++mjd )
        {
            const auto dat{ table.tai_minus_utc( mjd - mjd_2000 ) };
            failures += ( dat && *dat == to_int( f[2] ) ) ? 0 : 1;
            ++days;
        }
    }
    CHECK(
        days == tf::days_from_civil( { .year = 2026, .month = 12, .day = 31 } ) -
                    tf::days_from_civil( { .year = 1972, .month = 1, .day = 1 } ) + 1 );
    CHECK( failures == 0 );
    CHECK( !table.tai_minus_utc( to_int( runs[0][0] ) - mjd_2000 - 1 ) ); // 1971-12-31: before the table
}

TEST_CASE( "UTC -> TAI equals ERFA dtf2d + utctai, leap seconds included (spec 0006 test 5)", "[time][erfa]" )
{
    const auto lines{ reference_lines( 'U' ) };
    REQUIRE( lines.size() > 400 );
    const LeapSecondTable table{ LeapSecondTable::iers() };
    double worst{ 0.0 };
    int failures{ 0 };
    for ( const auto& f : lines )
    {
        DateTime utc{ .date = { .year = to_int( f[0] ),
                                .month = static_cast< std::int32_t >( to_int( f[1] ) ),
                                .day = static_cast< std::int32_t >( to_int( f[2] ) ) },
                      .time = { .hour = static_cast< std::int32_t >( to_int( f[3] ) ),
                                .minute = static_cast< std::int32_t >( to_int( f[4] ) ) } };
        parse_seconds( f[5], utc.time.second, utc.time.attoseconds );
        const auto tai{ tf::utc_to_tai( utc, table ) };
        if ( !tai )
        {
            ++failures;
            continue;
        }
        const Duration erfa{ Duration::from_parts( to_int( f[6] ), to_int( f[7] ) ) };
        worst = std::fmax( worst, std::fabs( ( tai->offset() - erfa ).to_seconds() ) );
        const auto back{ tf::tai_to_utc( *tai, table ) };
        failures += ( back && *back == utc ) ? 0 : 1;
    }
    INFO( "largest |ours - ERFA| " << worst << " s" );
    CHECK( failures == 0 );
    CHECK( worst <= 1e-10 ); // ERFA's two-part JD resolution
}

} // namespace lunorbit_unity_id
