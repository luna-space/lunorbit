// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// UTC: conversions between UTC date-times and TAI epochs through a leap-second table (spec 0006,
// "UTC", eqs. (10), (11)). UTC is not a stored scale. Tier K (ADR-0025): the table is a value passed
// in by the caller, no global state (ADR-0007).

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>

#include "lunorbit/config.hpp"
#include "lunorbit/expected.hpp"
#include "lunorbit/time_frames/calendar.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/time_error.hpp"

namespace lunorbit::time_frames
{

// From 00:00:00 UTC of `day` (days since 2000-01-01) on, TAI - UTC = tai_minus_utc seconds.
struct LeapSecond
{
    std::int64_t day{};
    std::int32_t tai_minus_utc{};
};

inline constexpr std::size_t max_leap_seconds{ 64 };

// A validated leap-second table (spec 0006): non-empty, days strictly increasing, steps of +-1 s.
// Owns its entries (a small fixed-size array), so it can be copied to a device or stored in a Model.
class LeapSecondTable
{
public:
    // Empty: every UTC conversion reports outside_leap_second_table.
    constexpr LeapSecondTable() noexcept = default;

    [[nodiscard]] LUNORBIT_HD static constexpr Expected< LeapSecondTable, TimeError > create(
        std::span< const LeapSecond > entries ) noexcept
    {
        if ( entries.empty() || entries.size() > max_leap_seconds )
        {
            return Unexpected{ TimeError::BadLeapSecondTable };
        }
        LeapSecondTable t;
        for ( std::size_t k{ 0 }; k < entries.size(); ++k )
        {
            const LeapSecond& e{ entries[k] };
            const bool day_ok{ e.day > -max_abs_day && e.day < max_abs_day &&
                               ( k == 0 || e.day > entries[k - 1].day ) };
            const bool step_ok{ k == 0 || e.tai_minus_utc - entries[k - 1].tai_minus_utc == 1 ||
                                e.tai_minus_utc - entries[k - 1].tai_minus_utc == -1 };
            if ( !day_ok || !step_ok )
            {
                return Unexpected{ TimeError::BadLeapSecondTable };
            }
            t.entries_[k] = e;
        }
        t.n_ = entries.size();
        return t;
    }

    // IERS (Bulletin C): 1972-01-01 (10 s) to 2017-01-01 (37 s). No expiry is claimed; operational use
    // loads the current IERS file (spec 0006).
    [[nodiscard]] LUNORBIT_HD static constexpr LeapSecondTable iers() noexcept
    {
        constexpr std::array< std::array< std::int32_t, 3 >, 28 > dates{ {
            { 1972, 1, 1 }, { 1972, 7, 1 }, { 1973, 1, 1 }, { 1974, 1, 1 }, { 1975, 1, 1 }, { 1976, 1, 1 },
            { 1977, 1, 1 }, { 1978, 1, 1 }, { 1979, 1, 1 }, { 1980, 1, 1 }, { 1981, 7, 1 }, { 1982, 7, 1 },
            { 1983, 7, 1 }, { 1985, 7, 1 }, { 1988, 1, 1 }, { 1990, 1, 1 }, { 1991, 1, 1 }, { 1992, 7, 1 },
            { 1993, 7, 1 }, { 1994, 7, 1 }, { 1996, 1, 1 }, { 1997, 7, 1 }, { 1999, 1, 1 }, { 2006, 1, 1 },
            { 2009, 1, 1 }, { 2012, 7, 1 }, { 2015, 7, 1 }, { 2017, 1, 1 },
        } };
        LeapSecondTable t;
        for ( std::size_t k{ 0 }; k < dates.size(); ++k )
        {
            t.entries_[k] = { .day =
                                  days_from_civil( { .year = dates[k][0], .month = dates[k][1], .day = dates[k][2] } ),
                              .tai_minus_utc = 10 + static_cast< std::int32_t >( k ) };
        }
        t.n_ = dates.size();
        return t;
    }

    [[nodiscard]] LUNORBIT_HD constexpr std::span< const LeapSecond > entries() const noexcept
    {
        return std::span< const LeapSecond >{ entries_ }.first( n_ );
    }

    // TAI - UTC on UTC day `day`: the last entry with entry.day <= day.
    [[nodiscard]] LUNORBIT_HD constexpr Expected< std::int32_t, TimeError > tai_minus_utc(
        std::int64_t day ) const noexcept
    {
        for ( std::size_t k{ n_ }; k > 0; --k )
        {
            if ( entries_[k - 1].day <= day )
            {
                return entries_[k - 1].tai_minus_utc;
            }
        }
        return Unexpected{ TimeError::OutsideLeapSecondTable };
    }

private:
    static constexpr std::int64_t max_abs_day{ 100'000'000'000 }; // 2.7e8 years: 86 400 day stays in int64

    std::array< LeapSecond, max_leap_seconds > entries_{};
    std::size_t n_{ 0 };
};

// Eq. (10): UTC date-time to TAI. Second 60 only at 23:59 of a day that ends with a positive leap
// second; the last second of a day that ends with a negative one does not exist.
[[nodiscard]] LUNORBIT_HD constexpr Expected< Epoch< TimeScale::TAI >, TimeError > utc_to_tai(
    const DateTime& utc, const LeapSecondTable& table ) noexcept
{
    if ( !is_valid( utc.date ) )
    {
        return Unexpected{ TimeError::InvalidDate };
    }
    const TimeOfDay& t{ utc.time };
    if ( !is_valid( t, 60 ) || ( t.second == 60 && ( t.hour != 23 || t.minute != 59 ) ) )
    {
        return Unexpected{ TimeError::InvalidTime };
    }
    const std::int64_t day{ days_from_civil( utc.date ) };
    const auto dat{ table.tai_minus_utc( day ) };
    if ( !dat )
    {
        return Unexpected{ dat.error() };
    }
    const std::int64_t length{ 86'400 + *table.tai_minus_utc( day + 1 ) - *dat }; // seconds in this UTC day
    const std::int64_t sod{ std::int64_t{ t.hour } * 3'600 + std::int64_t{ t.minute } * 60 + t.second };
    if ( sod >= length )
    {
        return Unexpected{ TimeError::InvalidLeapSecond };
    }
    return Epoch< TimeScale::TAI >::from_offset( Duration::from_parts( day * 86'400 + sod + *dat, t.attoseconds ) );
}

// Eq. (11): TAI epoch to UTC date-time, 23:59:60 inside a positive leap second.
[[nodiscard]] LUNORBIT_HD constexpr Expected< DateTime, TimeError > tai_to_utc(
    const Epoch< TimeScale::TAI >& tai, const LeapSecondTable& table ) noexcept
{
    const auto entries{ table.entries() };
    const Duration& t{ tai.offset() };
    for ( std::size_t k{ entries.size() }; k > 0; --k )
    {
        const LeapSecond& e{ entries[k - 1] };
        const Duration start_of_day{ Duration::from_seconds( e.day * 86'400 + e.tai_minus_utc ) }; // E_k
        const Duration leap_start{ k > 1 ? Duration::from_seconds( e.day * 86'400 + entries[k - 2].tai_minus_utc )
                                         : start_of_day }; // B_k
        if ( t < ( leap_start < start_of_day ? leap_start : start_of_day ) )
        {
            continue;
        }
        if ( t < start_of_day )
        {
            const Duration in_leap{ t - leap_start }; // [0, 1) s
            return DateTime{ .date = civil_from_days( e.day - 1 ),
                             .time = { .hour = 23,
                                       .minute = 59,
                                       .second = 60 + static_cast< std::int32_t >( in_leap.seconds() ),
                                       .attoseconds = in_leap.attoseconds() } };
        }
        return detail::calendar_from_offset( t - Duration::from_seconds( e.tai_minus_utc ) );
    }
    return Unexpected{ TimeError::OutsideLeapSecondTable };
}

} // namespace lunorbit::time_frames
