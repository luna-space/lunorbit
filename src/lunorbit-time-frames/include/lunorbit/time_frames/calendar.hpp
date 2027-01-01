// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Proleptic Gregorian calendar and date-times in uniform time scales (spec 0006, eqs. (7), (8)).
// Tier K (ADR-0025).

#include <array>
#include <cstddef>
#include <cstdint>

#include "lunorbit/config.hpp"
#include "lunorbit/expected.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/time_error.hpp"

namespace lunorbit::time_frames
{

struct CalendarDate
{
    std::int64_t year{ 2000 };
    std::int32_t month{ 1 };
    std::int32_t day{ 1 };

    [[nodiscard]] constexpr bool operator==( const CalendarDate& ) const noexcept = default;
};

struct TimeOfDay
{
    std::int32_t hour{};
    std::int32_t minute{};
    std::int32_t second{};      // 0 .. 59; 60 only for a UTC leap second
    std::int64_t attoseconds{}; // 0 .. 10^18 - 1

    [[nodiscard]] constexpr bool operator==( const TimeOfDay& ) const noexcept = default;
};

struct DateTime
{
    CalendarDate date{};
    TimeOfDay time{};

    [[nodiscard]] constexpr bool operator==( const DateTime& ) const noexcept = default;
};

// Years accepted by the calendar functions: far inside the int64-seconds range of Duration.
inline constexpr std::int64_t calendar_max_abs_year{ 1'000'000'000 };

[[nodiscard]] LUNORBIT_HD constexpr bool is_leap_year( std::int64_t year ) noexcept
{
    return ( year % 4 == 0 && year % 100 != 0 ) || year % 400 == 0;
}

[[nodiscard]] LUNORBIT_HD constexpr std::int32_t days_in_month( std::int64_t year, std::int32_t month ) noexcept
{
    constexpr std::array< std::int32_t, 12 > days{ 31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31 };
    return month == 2 && is_leap_year( year ) ? 29 : days[static_cast< std::size_t >( month - 1 )];
}

[[nodiscard]] LUNORBIT_HD constexpr bool is_valid( const CalendarDate& d ) noexcept
{
    return d.year >= -calendar_max_abs_year && d.year <= calendar_max_abs_year && d.month >= 1 && d.month <= 12 &&
           d.day >= 1 && d.day <= days_in_month( d.year, d.month );
}

// Hour, minute, second and fraction in range; second up to last_second (59, or 60 for a leap second).
[[nodiscard]] LUNORBIT_HD constexpr bool is_valid( const TimeOfDay& t, std::int32_t last_second = 59 ) noexcept
{
    return t.hour >= 0 && t.hour <= 23 && t.minute >= 0 && t.minute <= 59 && t.second >= 0 && t.second <= last_second &&
           t.attoseconds >= 0 && t.attoseconds < detail::atto_per_second;
}

// Eq. (7): days from 2000-01-01 to a valid date. Era-based algorithm of Hinnant (2013): days from
// 0000-03-01 in 400-year eras of 146 097 days, then shifted by the 730 425 days to 2000-01-01.
[[nodiscard]] LUNORBIT_HD constexpr std::int64_t days_from_civil( const CalendarDate& d ) noexcept
{
    const std::int64_t y{ d.year - ( d.month <= 2 ? 1 : 0 ) };
    const std::int64_t era{ detail::floor_div( y, 400 ) };
    const std::int64_t yoe{ y - era * 400 };                          // [0, 399]
    const std::int64_t mp{ d.month > 2 ? d.month - 3 : d.month + 9 }; // March = 0
    const std::int64_t doy{ ( 153 * mp + 2 ) / 5 + d.day - 1 };       // [0, 365]
    const std::int64_t doe{ yoe * 365 + yoe / 4 - yoe / 100 + doy };  // [0, 146 096]
    return era * 146'097 + doe - 730'425;
}

// Inverse of eq. (7), for any day number.
[[nodiscard]] LUNORBIT_HD constexpr CalendarDate civil_from_days( std::int64_t days ) noexcept
{
    const std::int64_t z{ days + 730'425 };
    const std::int64_t era{ detail::floor_div( z, 146'097 ) };
    const std::int64_t doe{ z - era * 146'097 };                                          // [0, 146 096]
    const std::int64_t yoe{ ( doe - doe / 1'460 + doe / 36'524 - doe / 146'096 ) / 365 }; // [0, 399]
    const std::int64_t doy{ doe - ( 365 * yoe + yoe / 4 - yoe / 100 ) };                  // [0, 365]
    const std::int64_t mp{ ( 5 * doy + 2 ) / 153 };                                       // [0, 11]
    const std::int64_t month{ mp < 10 ? mp + 3 : mp - 9 };
    return { .year = yoe + era * 400 + ( month <= 2 ? 1 : 0 ),
             .month = static_cast< std::int32_t >( month ),
             .day = static_cast< std::int32_t >( doy - ( 153 * mp + 2 ) / 5 + 1 ) };
}

// Day of year, 1 .. 366, of a valid date.
[[nodiscard]] LUNORBIT_HD constexpr std::int32_t day_of_year( const CalendarDate& d ) noexcept
{
    return static_cast< std::int32_t >(
        days_from_civil( d ) - days_from_civil( { .year = d.year, .month = 1, .day = 1 } ) + 1 );
}

[[nodiscard]] LUNORBIT_HD constexpr Expected< CalendarDate, TimeError > date_from_day_of_year(
    std::int64_t year, std::int32_t day ) noexcept
{
    const CalendarDate first{ .year = year, .month = 1, .day = 1 };
    if ( !is_valid( first ) || day < 1 || day > ( is_leap_year( year ) ? 366 : 365 ) )
    {
        return Unexpected{ TimeError::InvalidDate };
    }
    return civil_from_days( days_from_civil( first ) + day - 1 );
}

namespace detail
{

// Eq. (8) for validated fields; also used for UTC with the day's own second count (utc.hpp).
[[nodiscard]] LUNORBIT_HD constexpr Duration calendar_offset( const DateTime& t ) noexcept
{
    const std::int64_t sod{ std::int64_t{ t.time.hour } * 3'600 + std::int64_t{ t.time.minute } * 60 + t.time.second };
    return Duration::from_parts( days_from_civil( t.date ) * 86'400 + sod, t.time.attoseconds );
}

// Inverse of eq. (8): floor division by 86 400 s.
[[nodiscard]] LUNORBIT_HD constexpr DateTime calendar_from_offset( const Duration& d ) noexcept
{
    const std::int64_t day{ floor_div( d.seconds(), 86'400 ) };
    const std::int64_t sod{ d.seconds() - day * 86'400 };
    return { .date = civil_from_days( day ),
             .time = { .hour = static_cast< std::int32_t >( sod / 3'600 ),
                       .minute = static_cast< std::int32_t >( sod % 3'600 / 60 ),
                       .second = static_cast< std::int32_t >( sod % 60 ),
                       .attoseconds = d.attoseconds() } };
}

} // namespace detail

// Eq. (8): a date-time read in the uniform scale S (every day 86 400 s, so second <= 59).
template< TimeScale S >
[[nodiscard]] LUNORBIT_HD constexpr Expected< Epoch< S >, TimeError > epoch_from_calendar( const DateTime& t ) noexcept
{
    if ( !is_valid( t.date ) )
    {
        return Unexpected{ TimeError::InvalidDate };
    }
    if ( !is_valid( t.time ) )
    {
        return Unexpected{ TimeError::InvalidTime };
    }
    return Epoch< S >::from_offset( detail::calendar_offset( t ) );
}

template< TimeScale S >
[[nodiscard]] LUNORBIT_HD constexpr DateTime to_calendar( const Epoch< S >& e ) noexcept
{
    return detail::calendar_from_offset( e.offset() );
}

} // namespace lunorbit::time_frames
