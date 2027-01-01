// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Epochs, calendar, fixed-offset scales and UTC (spec 0006, eqs. (2), (7)-(11), (12); acceptance tests 3, 5
// and 6 by construction; the PyERFA comparisons are in test_time_erfa.cpp).
#include <array>
#include <cstdint>
#include <random>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/time_frames/calendar.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/spk.hpp"
#include "lunorbit/time_frames/time_error.hpp"
#include "lunorbit/time_frames/utc.hpp"

namespace lunorbit_unity_id
{

using lunorbit::time_frames::CalendarDate;
using lunorbit::time_frames::DateTime;
using lunorbit::time_frames::Duration;
using lunorbit::time_frames::Epoch;
using lunorbit::time_frames::LeapSecond;
using lunorbit::time_frames::LeapSecondTable;
using lunorbit::time_frames::TimeError;
using lunorbit::time_frames::TimeScale;

namespace tf = lunorbit::time_frames;

namespace
{

// Epochs of different scales do not mix without convert<>() (ADR-0014).
template< class A, class B >
concept Subtractable = requires( A a, B b ) { a - b; };
static_assert( Subtractable< Epoch< TimeScale::TT >, Epoch< TimeScale::TT > > );
static_assert( !Subtractable< Epoch< TimeScale::TT >, Epoch< TimeScale::TAI > > );

template< TimeScale To, TimeScale From >
concept Convertible = requires( Epoch< From > e ) { tf::convert< To >( e ); };
static_assert( Convertible< TimeScale::TT, TimeScale::GPS > && !Convertible< TimeScale::TDB, TimeScale::TT > );

DateTime at(
    std::int64_t y, std::int32_t mo, std::int32_t d, std::int32_t h, std::int32_t mi, std::int32_t s,
    std::int64_t atto = 0 )
{
    return { .date = { .year = y, .month = mo, .day = d },
             .time = { .hour = h, .minute = mi, .second = s, .attoseconds = atto } };
}

template< TimeScale S >
Epoch< S > epoch( const DateTime& t )
{
    return tf::epoch_from_calendar< S >( t ).value();
}

constexpr std::int64_t half{ 500'000'000'000'000'000 };

} // namespace

TEST_CASE( "Calendar: known day numbers and a bijection over 14 800 years (spec 0006 eq. (7), test 3)", "[time]" )
{
    CHECK( tf::days_from_civil( { .year = 2000, .month = 1, .day = 1 } ) == 0 );
    CHECK( tf::days_from_civil( { .year = 1999, .month = 12, .day = 31 } ) == -1 );
    CHECK( tf::days_from_civil( { .year = 2000, .month = 3, .day = 1 } ) == 60 );
    CHECK( tf::days_from_civil( { .year = 2026, .month = 1, .day = 1 } ) == 9'497 );
    CHECK( tf::days_from_civil( { .year = 1972, .month = 1, .day = 1 } ) == -10'227 );

    const std::int64_t first{ tf::days_from_civil( { .year = -4799, .month = 1, .day = 1 } ) };
    const std::int64_t last{ tf::days_from_civil( { .year = 9999, .month = 12, .day = 31 } ) };
    std::int64_t failures{ 0 };
    CalendarDate previous{ tf::civil_from_days( first - 1 ) };
    for ( std::int64_t n{ first }; n <= last; ++n )
    {
        const CalendarDate d{ tf::civil_from_days( n ) };
        // Valid, inverse of eq. (7), and the calendar successor of the previous day.
        const bool next{ ( d.day == previous.day + 1 && d.month == previous.month && d.year == previous.year ) ||
                         ( d.day == 1 && previous.day == tf::days_in_month( previous.year, previous.month ) &&
                           ( ( d.month == previous.month + 1 && d.year == previous.year ) ||
                             ( d.month == 1 && previous.month == 12 && d.year == previous.year + 1 ) ) ) };
        failures += ( tf::is_valid( d ) && tf::days_from_civil( d ) == n && next ) ? 0 : 1;
        previous = d;
    }
    CHECK( failures == 0 );

    for ( std::int64_t y{ 1999 }; y <= 2101; ++y )
    {
        const std::int32_t n_days{ tf::is_leap_year( y ) ? 366 : 365 };
        for ( std::int32_t k{ 1 }; k <= n_days; ++k )
        {
            const auto d{ tf::date_from_day_of_year( y, k ) };
            REQUIRE( d );
            REQUIRE( tf::day_of_year( *d ) == k );
        }
        CHECK( tf::date_from_day_of_year( y, n_days + 1 ).error() == TimeError::InvalidDate );
        CHECK( tf::date_from_day_of_year( y, 0 ).error() == TimeError::InvalidDate );
    }
    CHECK( !tf::is_valid( CalendarDate{ .year = 1900, .month = 2, .day = 29 } ) );
    CHECK( tf::is_valid( CalendarDate{ .year = 2000, .month = 2, .day = 29 } ) );
    CHECK( !tf::is_valid( CalendarDate{ .year = 2026, .month = 13, .day = 1 } ) );
    CHECK( !tf::is_valid( CalendarDate{ .year = 2026, .month = 4, .day = 31 } ) );
}

TEST_CASE( "Uniform-scale date-times (spec 0006 eq. (8))", "[time]" )
{
    const auto e{ epoch< TimeScale::TDB >( at( 2026, 1, 1, 0, 0, 0 ) ) };
    CHECK( e.offset() == Duration::from_seconds( 820'540'800 ) );
    CHECK( tf::spk_time( e ).whole == 820'497'600.0 ); // eq. (12)
    CHECK( Epoch< TimeScale::TT >{}.offset() == Duration{} );
    CHECK( tf::to_calendar( Epoch< TimeScale::TT >{} ) == at( 2000, 1, 1, 0, 0, 0 ) );
    // Before the origin: floor representation.
    const auto before{ Epoch< TimeScale::TT >::from_offset( Duration::from_attoseconds( -1 ) ) };
    CHECK( tf::to_calendar( before ) == at( 1999, 12, 31, 23, 59, 59, 999'999'999'999'999'999 ) );

    std::mt19937_64 rng{ 7 };
    std::uniform_int_distribution< std::int64_t > s{ -10'000'000'000, 10'000'000'000 };
    std::uniform_int_distribution< std::int64_t > a{ 0, 999'999'999'999'999'999 };
    int failures{ 0 };
    for ( int i{ 0 }; i < 100'000; ++i )
    {
        const auto x{ Epoch< TimeScale::TAI >::from_offset( Duration::from_parts( s( rng ), a( rng ) ) ) };
        const auto back{ tf::epoch_from_calendar< TimeScale::TAI >( tf::to_calendar( x ) ) };
        failures += ( back && *back == x ) ? 0 : 1;
    }
    CHECK( failures == 0 );

    CHECK( tf::epoch_from_calendar< TimeScale::TT >( at( 2026, 2, 29, 0, 0, 0 ) ).error() == TimeError::InvalidDate );
    CHECK( tf::epoch_from_calendar< TimeScale::TT >( at( 2026, 1, 1, 24, 0, 0 ) ).error() == TimeError::InvalidTime );
    CHECK( tf::epoch_from_calendar< TimeScale::TT >( at( 2026, 1, 1, 0, 60, 0 ) ).error() == TimeError::InvalidTime );
    CHECK(
        tf::epoch_from_calendar< TimeScale::TT >( at( 2016, 12, 31, 23, 59, 60 ) ).error() ==
        TimeError::InvalidTime ); // 60 only in UTC
    CHECK(
        tf::epoch_from_calendar< TimeScale::TT >( at( 2026, 1, 1, 0, 0, 0, -1 ) ).error() == TimeError::InvalidTime );
}

TEST_CASE( "TAI, TT and GPS differ by exact offsets (spec 0006 eq. (9), test 6)", "[time]" )
{
    CHECK( tf::tt_minus_tai() == Duration::from_parts( 32, 184'000'000'000'000'000 ) );
    CHECK( tf::gps_minus_tai() == Duration::from_seconds( -19 ) );
    const auto tai{ epoch< TimeScale::TAI >( at( 2026, 1, 1, 0, 0, 0 ) ) };
    const auto tt{ tf::convert< TimeScale::TT >( tai ) };
    CHECK( tf::to_calendar( tt ) == at( 2026, 1, 1, 0, 0, 32, 184'000'000'000'000'000 ) );
    CHECK( tf::to_calendar( tf::convert< TimeScale::GPS >( tai ) ) == at( 2025, 12, 31, 23, 59, 41 ) );
    CHECK( tf::convert< TimeScale::TAI >( tt ) == tai );
    CHECK(
        tf::convert< TimeScale::TAI >( tf::convert< TimeScale::GPS >( tf::convert< TimeScale::TT >( tai ) ) ) == tai );
    CHECK( tf::convert< TimeScale::TAI >( tai ) == tai );
    CHECK( tf::convert< TimeScale::GPS >( tt ).offset() - tt.offset() == Duration::from_milliseconds( -51'184 ) );
}

TEST_CASE( "Epoch arithmetic (spec 0006, Arithmetic)", "[time]" )
{
    const auto t0{ epoch< TimeScale::TDB >( at( 2026, 1, 1, 0, 0, 0 ) ) };
    const Duration h{ Duration::from_milliseconds( 333 ) };
    // Output grid t0 + k h (eq. (3)): exact, so grid points are equal to repeated additions.
    auto t{ t0 };
    for ( std::int32_t k{ 1 }; k <= 10'000; ++k )
    {
        t += h;
        REQUIRE( t == t0 + h * k );
    }
    CHECK( t - t0 == Duration::from_seconds( 3'330 ) );
    CHECK( ( t0 - h ) < t0 );
    CHECK( ( h + t0 ) - h == t0 );
}

TEST_CASE( "UTC: leap seconds and invalid inputs (spec 0006 eqs. (10), (11), test 5)", "[time]" )
{
    const LeapSecondTable table{ LeapSecondTable::iers() };
    const auto tai_of = [&]( const DateTime& utc ) { return tf::utc_to_tai( utc, table ); };
    const auto tai_at = [&]( std::int32_t s, std::int64_t atto )
    { return epoch< TimeScale::TAI >( at( 2017, 1, 1, 0, 0, s, atto ) ); };

    REQUIRE( table.entries().size() == 28 );
    CHECK( *table.tai_minus_utc( tf::days_from_civil( { .year = 2016, .month = 12, .day = 31 } ) ) == 36 );
    CHECK( *table.tai_minus_utc( tf::days_from_civil( { .year = 2017, .month = 1, .day = 1 } ) ) == 37 );
    CHECK( *table.tai_minus_utc( tf::days_from_civil( { .year = 2026, .month = 11, .day = 6 } ) ) == 37 );

    // The leap second at the end of 2016: 23:59:59 -> 00:00:35 TAI, 23:59:60 -> 00:00:36, 00:00:00 -> 00:00:37.
    CHECK( *tai_of( at( 2016, 12, 31, 23, 59, 59 ) ) == tai_at( 35, 0 ) );
    CHECK( *tai_of( at( 2016, 12, 31, 23, 59, 60 ) ) == tai_at( 36, 0 ) );
    CHECK( *tai_of( at( 2016, 12, 31, 23, 59, 60, half ) ) == tai_at( 36, half ) );
    CHECK( *tai_of( at( 2017, 1, 1, 0, 0, 0 ) ) == tai_at( 37, 0 ) );
    CHECK( *tf::tai_to_utc( tai_at( 36, half ), table ) == at( 2016, 12, 31, 23, 59, 60, half ) );
    CHECK( *tf::tai_to_utc( tai_at( 37, 0 ), table ) == at( 2017, 1, 1, 0, 0, 0 ) );
    CHECK( *tf::tai_to_utc( tai_at( 35, half ), table ) == at( 2016, 12, 31, 23, 59, 59, half ) );

    CHECK( tai_of( at( 2016, 12, 30, 23, 59, 60 ) ).error() == TimeError::InvalidLeapSecond );
    CHECK( tai_of( at( 2016, 12, 31, 12, 0, 60 ) ).error() == TimeError::InvalidTime );
    CHECK( tai_of( at( 2016, 12, 31, 23, 59, 61 ) ).error() == TimeError::InvalidTime );
    CHECK( tai_of( at( 2016, 2, 30, 0, 0, 0 ) ).error() == TimeError::InvalidDate );
    CHECK( tai_of( at( 1971, 12, 31, 23, 59, 59 ) ).error() == TimeError::OutsideLeapSecondTable );
    CHECK(
        tf::tai_to_utc( epoch< TimeScale::TAI >( at( 1971, 12, 31, 0, 0, 0 ) ), table ).error() ==
        TimeError::OutsideLeapSecondTable );
    CHECK(
        tf::utc_to_tai( at( 2026, 1, 1, 0, 0, 0 ), LeapSecondTable{} ).error() == TimeError::OutsideLeapSecondTable );
}

TEST_CASE( "UTC: TAI -> UTC -> TAI is the identity (spec 0006 test 5)", "[time]" )
{
    const LeapSecondTable table{ LeapSecondTable::iers() };
    std::vector< Epoch< TimeScale::TAI > > instants;
    // Around every leap second, every quarter second over +-3 s (after the start of the table only).
    for ( const LeapSecond& e : table.entries() )
    {
        const auto start{ Epoch< TimeScale::TAI >::from_offset(
            Duration::from_seconds( e.day * 86'400 + e.tai_minus_utc ) ) };
        for ( std::int32_t q{ e.day == table.entries()[0].day ? 0 : -12 }; q <= 12; ++q )
        {
            instants.push_back( start + Duration::from_milliseconds( 250 ) * q );
        }
    }
    std::mt19937_64 rng{ 8 };
    std::uniform_int_distribution< std::int64_t > s{ -883'612'800 + 10, 946'684'800 }; // 1972 .. 2030
    std::uniform_int_distribution< std::int64_t > a{ 0, 999'999'999'999'999'999 };
    for ( int i{ 0 }; i < 100'000; ++i )
    {
        instants.push_back( Epoch< TimeScale::TAI >::from_offset( Duration::from_parts( s( rng ), a( rng ) ) ) );
    }
    int failures{ 0 };
    for ( const auto& t : instants )
    {
        const auto utc{ tf::tai_to_utc( t, table ) };
        if ( !utc )
        {
            ++failures;
            continue;
        }
        const auto back{ tf::utc_to_tai( *utc, table ) };
        failures += ( back && *back == t ) ? 0 : 1;
    }
    CHECK( failures == 0 );
}

TEST_CASE( "UTC: a negative leap second removes 23:59:59 (spec 0006, UTC)", "[time]" )
{
    const std::int64_t d1{ tf::days_from_civil( { .year = 2030, .month = 1, .day = 1 } ) };
    const std::array< LeapSecond, 3 > entries{ { { .day = d1 - 365, .tai_minus_utc = 40 },
                                                 { .day = d1 - 181, .tai_minus_utc = 41 },
                                                 { .day = d1, .tai_minus_utc = 40 } } };
    const auto table{ LeapSecondTable::create( entries ) };
    REQUIRE( table );
    CHECK( tf::utc_to_tai( at( 2029, 12, 31, 23, 59, 59 ), *table ).error() == TimeError::InvalidLeapSecond );
    const auto last{ tf::utc_to_tai( at( 2029, 12, 31, 23, 59, 58, half ), *table ) };
    const auto next{ tf::utc_to_tai( at( 2030, 1, 1, 0, 0, 0 ), *table ) };
    REQUIRE( last );
    REQUIRE( next );
    CHECK( *next - *last == Duration::from_milliseconds( 500 ) ); // continuous across the removed second
    for ( std::int32_t q{ -12 }; q <= 12; ++q )
    {
        const auto t{ *next + Duration::from_milliseconds( 250 ) * q };
        const auto utc{ tf::tai_to_utc( t, *table ) };
        REQUIRE( utc );
        const bool removed{ utc->date == CalendarDate{ .year = 2029, .month = 12, .day = 31 } && utc->time.hour == 23 &&
                            utc->time.minute == 59 && utc->time.second == 59 };
        CHECK( !removed );
        CHECK( *tf::utc_to_tai( *utc, *table ) == t );
    }
}

TEST_CASE( "Leap-second tables are validated (spec 0006, UTC)", "[time]" )
{
    const auto iers{ LeapSecondTable::iers() };
    const auto copy{ LeapSecondTable::create( iers.entries() ) };
    REQUIRE( copy );
    CHECK( copy->entries().size() == iers.entries().size() );
    CHECK( LeapSecondTable::create( {} ).error() == TimeError::BadLeapSecondTable );
    const std::array< LeapSecond, 2 > step_two{ { { .day = 0, .tai_minus_utc = 32 },
                                                  { .day = 10, .tai_minus_utc = 34 } } };
    CHECK( LeapSecondTable::create( step_two ).error() == TimeError::BadLeapSecondTable );
    const std::array< LeapSecond, 2 > unordered{ { { .day = 10, .tai_minus_utc = 32 },
                                                   { .day = 10, .tai_minus_utc = 33 } } };
    CHECK( LeapSecondTable::create( unordered ).error() == TimeError::BadLeapSecondTable );
    const std::array< LeapSecond, 1 > far{ { { .day = 1'000'000'000'000, .tai_minus_utc = 10 } } };
    CHECK( LeapSecondTable::create( far ).error() == TimeError::BadLeapSecondTable );
}

} // namespace lunorbit_unity_id
