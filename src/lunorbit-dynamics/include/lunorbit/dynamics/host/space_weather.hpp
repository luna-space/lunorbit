// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// CelesTrak's space weather file SW-All.csv (the CSSI format; spec 0016, "Space weather"), tier H: its daily rows
// into the rows of the tier-K table (space_weather.hpp). The observed rows (OBS, and INT for interpolated F10.7) and
// the 45 days of predictions (PRD) are read; the monthly predictions (PRM) have no Ap and end the table.
//
//   const auto sw = lunorbit::dynamics::read_space_weather( "SW-All.csv" );
//   const auto cut = lunorbit::dynamics::space_weather_within( *sw, first_day, last_day );
#include <algorithm>
#include <array>
#include <charconv>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <filesystem>
#include <format>
#include <fstream>
#include <string>
#include <string_view>
#include <system_error>
#include <vector>

#include "lunorbit/dynamics/space_weather.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/time_frames/calendar.hpp"

namespace lunorbit::dynamics
{

// The daily rows of a file; the view is valid while the object lives and is not modified.
// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit members
struct SpaceWeather
{
    std::string file{};
    std::int64_t first_day{ 0 };       // days from 2000-01-01
    std::int64_t first_predicted{ 0 }; // the first PRD row; first_day + count(): none
    std::vector< double > rows{};      // count() x space_weather_columns

    [[nodiscard]] std::size_t count() const noexcept { return rows.size() / space_weather_columns; }
    [[nodiscard]] std::int64_t last_day() const noexcept
    {
        return first_day + static_cast< std::int64_t >( count() ) - 1;
    }

    [[nodiscard]] SpaceWeatherTable view() const noexcept
    {
        return { .first_day = first_day, .first_predicted = first_predicted, .count = count(), .rows = rows };
    }
};
// NOLINTEND(readability-redundant-member-init)

namespace detail::space_weather_host
{

inline Error error( std::string message )
{
    return Error{ .component = "dynamics.space_weather", .message = std::move( message ) };
}

// Comma-separated fields, kept empty when empty; a trailing carriage return dropped.
inline std::vector< std::string_view > split( std::string_view line )
{
    if ( line.ends_with( '\r' ) )
    {
        line.remove_suffix( 1 );
    }
    std::vector< std::string_view > out;
    std::size_t start = 0;
    while ( true )
    {
        const std::size_t comma = line.find( ',', start );
        out.push_back( line.substr( start, comma == std::string_view::npos ? std::string_view::npos : comma - start ) );
        if ( comma == std::string_view::npos )
        {
            return out;
        }
        start = comma + 1;
    }
}

inline bool parse_double( std::string_view text, double& out )
{
    const auto r = std::from_chars( text.data(), text.data() + text.size(), out );
    return !text.empty() && r.ec == std::errc{} && r.ptr == text.data() + text.size();
}

inline bool parse_int( std::string_view text, std::int64_t& out )
{
    const auto r = std::from_chars( text.data(), text.data() + text.size(), out );
    return !text.empty() && r.ec == std::errc{} && r.ptr == text.data() + text.size();
}

// "YYYY-MM-DD" -> days from 2000-01-01.
inline bool parse_date( std::string_view text, std::int64_t& day )
{
    std::int64_t y = 0;
    std::int64_t m = 0;
    std::int64_t d = 0;
    if ( text.size() != 10 || text[4] != '-' || text[7] != '-' || !parse_int( text.substr( 0, 4 ), y ) ||
         !parse_int( text.substr( 5, 2 ), m ) || !parse_int( text.substr( 8, 2 ), d ) )
    {
        return false;
    }
    const time_frames::CalendarDate date{ .year = y,
                                          .month = static_cast< std::int32_t >( m ),
                                          .day = static_cast< std::int32_t >( d ) };
    if ( !time_frames::is_valid( date ) )
    {
        return false;
    }
    day = time_frames::days_from_civil( date );
    return true;
}

// The columns read, by their header names, in the order of SpaceWeatherColumn.
inline constexpr std::array< std::string_view, space_weather_columns > column_names{
    "F10.7_OBS", "F10.7_OBS_CENTER81", "AP_AVG", "AP1", "AP2", "AP3", "AP4", "AP5", "AP6", "AP7", "AP8"
};

// The positions of the columns read, DATE and F10.7_DATA_TYPE in a header line.
struct Columns
{
    std::array< std::size_t, space_weather_columns > at{};
    std::size_t date{ 0 };
    std::size_t type{ 0 };
    std::size_t count{ 0 }; // fields per line
};

inline std::expected< Columns, std::string > columns( const std::vector< std::string_view >& header )
{
    const auto find = [&]( std::string_view name ) -> std::expected< std::size_t, std::string >
    {
        const auto it = std::ranges::find( header, name );
        if ( it == header.end() )
        {
            return std::unexpected{ std::format( "no column {}", name ) };
        }
        return static_cast< std::size_t >( it - header.begin() );
    };
    Columns c{ .count = header.size() };
    for ( std::size_t k = 0; k < space_weather_columns; ++k )
    {
        const auto at = find( column_names[k] );
        if ( !at )
        {
            return std::unexpected{ at.error() };
        }
        c.at[k] = *at;
    }
    const auto date = find( "DATE" );
    const auto type = find( "F10.7_DATA_TYPE" );
    if ( !date || !type )
    {
        return std::unexpected{ !date ? date.error() : type.error() };
    }
    c.date = *date;
    c.type = *type;
    return c;
}

// One data line into sw (false: the monthly predictions, which end the table); an error message otherwise.
inline std::expected< bool, std::string > read_row(
    const std::vector< std::string_view >& f, const Columns& c, bool& predicted, SpaceWeather& sw )
{
    if ( f.size() != c.count )
    {
        return std::unexpected{ std::format( "{} fields, the header has {}", f.size(), c.count ) };
    }
    const std::string_view type = f[c.type];
    if ( type == "PRM" )
    {
        return false; // monthly predictions: no Ap
    }
    if ( type != "OBS" && type != "INT" && type != "PRD" )
    {
        return std::unexpected{ std::format( "unknown F10.7_DATA_TYPE '{}'", type ) };
    }
    std::int64_t day = 0;
    if ( !parse_date( f[c.date], day ) )
    {
        return std::unexpected{ std::format( "bad date '{}'", f[c.date] ) };
    }
    if ( !sw.rows.empty() && day != sw.last_day() + 1 )
    {
        return std::unexpected{ std::format( "{} does not follow the previous row's day", f[c.date] ) };
    }
    if ( sw.rows.empty() )
    {
        sw.first_day = day;
    }
    if ( type == "PRD" && !predicted )
    {
        predicted = true;
        sw.first_predicted = day;
    }
    for ( std::size_t k = 0; k < space_weather_columns; ++k )
    {
        double v = 0.0;
        if ( !parse_double( f[c.at[k]], v ) || v < 0.0 )
        {
            return std::unexpected{ std::format( "bad {} '{}'", column_names[k], f[c.at[k]] ) };
        }
        sw.rows.push_back( v );
    }
    return true;
}

} // namespace detail::space_weather_host

[[nodiscard]] inline std::expected< SpaceWeather, Error > read_space_weather( const std::filesystem::path& file )
{
    using namespace detail::space_weather_host;
    std::ifstream in( file );
    if ( !in )
    {
        return std::unexpected{ error( std::format( "cannot open '{}'", file.string() ) ) };
    }
    SpaceWeather sw{ .file = file.string() };
    std::string line;
    if ( !std::getline( in, line ) )
    {
        return std::unexpected{ error( std::format( "{}: empty file", sw.file ) ) };
    }
    const auto c = columns( split( line ) );
    if ( !c )
    {
        return std::unexpected{ error( std::format( "{}:1: {}", sw.file, c.error() ) ) };
    }
    std::size_t line_number = 1;
    bool predicted = false;
    while ( std::getline( in, line ) )
    {
        ++line_number;
        const auto more = read_row( split( line ), *c, predicted, sw );
        if ( !more )
        {
            return std::unexpected{ error( std::format( "{}:{}: {}", sw.file, line_number, more.error() ) ) };
        }
        if ( !*more )
        {
            break;
        }
    }
    if ( sw.rows.empty() )
    {
        return std::unexpected{ error( std::format( "{}: no daily rows", sw.file ) ) };
    }
    if ( !predicted )
    {
        sw.first_predicted = sw.last_day() + 1;
    }
    return sw;
}

// The rows of days first to last (days from 2000-01-01); an error unless the file covers them.
[[nodiscard]] inline std::expected< SpaceWeather, Error > space_weather_within(
    const SpaceWeather& sw, std::int64_t first, std::int64_t last )
{
    using namespace detail::space_weather_host;
    if ( first < sw.first_day || last > sw.last_day() || last < first )
    {
        const auto date = []( std::int64_t d )
        {
            const auto c = time_frames::civil_from_days( d );
            return std::format( "{:04}-{:02}-{:02}", c.year, c.month, c.day );
        };
        return std::unexpected{ error(
            std::format(
                "{}: needs the days {} to {}; its daily rows are {} to {}", sw.file, date( first ), date( last ),
                date( sw.first_day ), date( sw.last_day() ) ) ) };
    }
    SpaceWeather out{ .file = sw.file,
                      .first_day = first,
                      .first_predicted = sw.first_predicted < first ? first : sw.first_predicted,
                      .rows = {} };
    const auto from = static_cast< std::size_t >( first - sw.first_day ) * space_weather_columns;
    const auto to = static_cast< std::size_t >( last - sw.first_day + 1 ) * space_weather_columns;
    out.rows.assign(
        sw.rows.begin() + static_cast< std::ptrdiff_t >( from ),
        sw.rows.begin() + static_cast< std::ptrdiff_t >( to ) );
    if ( out.first_predicted > last )
    {
        out.first_predicted = last + 1;
    }
    return out;
}

} // namespace lunorbit::dynamics
