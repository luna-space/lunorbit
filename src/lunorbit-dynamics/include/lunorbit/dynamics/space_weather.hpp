// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Space weather for NRLMSISE-00 (spec 0016 (12), (13)), tier K: CelesTrak's daily indices as a table of rows (built
// on the host by host/space_weather.hpp), and NRLMSISE-00's inputs at a UT1 day and second: the day of the year,
// F10.7 of the previous day, its 81-day mean centred on the day and the Ap array. The inputs are piecewise constant
// (days, 3-hour slots), as NRL defines them.
#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <utility>

#include "lunorbit/config.hpp"
#include "lunorbit/expected.hpp"
#include "lunorbit/time_frames/calendar.hpp"

namespace lunorbit::dynamics
{

// The columns of a row: F10.7 observed [sfu], its 81-day mean centred on the day, the daily Ap, then the eight
// 3-hour ap of the day from 00-03 h.
enum class SpaceWeatherColumn : std::uint8_t
{
    F107,
    F107Mean,
    Ap,
    Ap3, // the first of the eight
};
inline constexpr std::size_t space_weather_columns = 11;

// A table of consecutive days. NOLINTBEGIN(readability-redundant-member-init): designated initialisers omit members
struct SpaceWeatherTable
{
    std::int64_t first_day{ 0 };       // the first row's day, in days from 2000-01-01
    std::int64_t first_predicted{ 0 }; // the first row of CelesTrak's predictions (count past the end: none)
    std::size_t count{ 0 };            // rows
    std::span< const double > rows{};  // count x space_weather_columns
};
// NOLINTEND(readability-redundant-member-init)

// NRLMSISE-00's inputs from the epoch (spec 0016 (12), (13)).
struct SpaceWeatherInputs
{
    std::int32_t day_of_year{ 1 };
    double seconds{ 0.0 };   // of the day [s]
    double f107{ 0.0 };      // the previous day's [sfu]
    double f107_mean{ 0.0 }; // the 81-day mean centred on the day [sfu]
    // The day's Ap; the 3-hour ap at t, t - 3 h, t - 6 h, t - 9 h; the means of the eight 3-hour values from 12 to 33 h
    // and from 36 to 57 h before t.
    std::array< double, 7 > ap{};
};

enum class SpaceWeatherError : std::uint8_t
{
    OutsideTable, // the day or one of the three before it has no row
};

// Rows the inputs at a day read: the day and the three before it (the 3-hour ap 57 hours back).
inline constexpr std::int64_t space_weather_days_before = 3;

// Eq. (13) at day `day` (days from 2000-01-01) and `seconds` of it, in [0, 86 400).
[[nodiscard]] LUNORBIT_HD inline Expected< SpaceWeatherInputs, SpaceWeatherError > space_weather_inputs(
    const SpaceWeatherTable& t, std::int64_t day, double seconds ) noexcept
{
    const std::int64_t i = day - t.first_day;
    if ( i < space_weather_days_before || std::cmp_greater_equal( i, t.count ) )
    {
        return Unexpected{ SpaceWeatherError::OutsideTable };
    }
    const auto value = [&]( std::int64_t row, std::size_t column )
    { return t.rows[static_cast< std::size_t >( row ) * space_weather_columns + column]; };
    constexpr auto ap3 = static_cast< std::size_t >( SpaceWeatherColumn::Ap3 );
    // The 3-hour slots counted from the table's first: slot g is in row g / 8.
    const auto ap_slot = [&]( std::int64_t g ) { return value( g / 8, ap3 + static_cast< std::size_t >( g % 8 ) ); };
    // The slot of the day, 0 .. 7 (<algorithm>'s clamp is not tier K).
    const auto raw = static_cast< std::int64_t >( seconds / 10800.0 );
    const std::int64_t low = raw < 0 ? 0 : raw;
    const std::int64_t slot = low > 7 ? 7 : low;
    const std::int64_t g = 8 * i + slot;
    const auto mean8 = [&]( std::int64_t from )
    {
        double s = 0.0;
        for ( std::int64_t k = 0; k < 8; ++k )
        {
            s += ap_slot( from - k );
        }
        return s / 8.0;
    };
    SpaceWeatherInputs out;
    out.day_of_year = time_frames::day_of_year( time_frames::civil_from_days( day ) );
    out.seconds = seconds;
    out.f107 = value( i - 1, static_cast< std::size_t >( SpaceWeatherColumn::F107 ) );
    out.f107_mean = value( i, static_cast< std::size_t >( SpaceWeatherColumn::F107Mean ) );
    out.ap[0] = value( i, static_cast< std::size_t >( SpaceWeatherColumn::Ap ) );
    for ( std::int64_t k = 0; k < 4; ++k )
    {
        out.ap[static_cast< std::size_t >( k ) + 1] = ap_slot( g - k );
    }
    out.ap[5] = mean8( g - 4 );
    out.ap[6] = mean8( g - 12 );
    return out;
}

} // namespace lunorbit::dynamics
