// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The fixes file (spec 0018, "The fixes file"), tier H: navigation fixes as plain text, the runs' canonical input
// (ADR-0029). Comment lines ("#"), a header naming the columns (epoch, x, y, z and, all or none, vx, vy, vz), then one
// fix per line; the epoch as spec 0006 text in GPS, UTC, TAI or TT, read into GPS time; positions and velocities in
// ITRF [km, km/s]. The sigmas are the run's, not the file's.
//
//   const auto fixes = estimation::read_fixes_csv( "fixes.csv", 1e-3, 0.0 ).value();   // sigma_r 1 m
//   estimation::write_fixes_csv( "fixes.csv", fixes ).value();
#include <array>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <filesystem>
#include <format>
#include <fstream>
#include <iterator>
#include <optional>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>
#include <vector>

#include "lunorbit/estimation/host/fixes.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/epoch_text.hpp"

namespace lunorbit::estimation
{

namespace detail::fixes_file_impl
{

inline constexpr std::array< std::string_view, 7 > column_names{ "epoch", "x", "y", "z", "vx", "vy", "vz" };

[[nodiscard]] inline Error error( std::string_view file, std::size_t line, std::string_view message )
{
    return Error{ .component = "estimation.fixes_file",
                  .message = std::string{ message },
                  .path = {},
                  .source = file.empty() ? std::format( "line {}", line ) : std::format( "{}:{}", file, line ) };
}

[[nodiscard]] inline std::string_view trim( std::string_view s ) noexcept
{
    const auto blank = []( char c ) { return c == ' ' || c == '\t' || c == '\r'; };
    while ( !s.empty() && blank( s.front() ) )
    {
        s.remove_prefix( 1 );
    }
    while ( !s.empty() && blank( s.back() ) )
    {
        s.remove_suffix( 1 );
    }
    return s;
}

[[nodiscard]] inline std::vector< std::string_view > fields( std::string_view line )
{
    std::vector< std::string_view > out;
    std::size_t first = 0;
    while ( true )
    {
        const std::size_t comma = line.find( ',', first );
        out.push_back( trim( line.substr( first, comma - first ) ) );
        if ( comma == std::string_view::npos )
        {
            return out;
        }
        first = comma + 1;
    }
}

[[nodiscard]] inline std::optional< double > number( std::string_view s ) noexcept
{
    if ( !s.empty() && s.front() == '+' )
    {
        s.remove_prefix( 1 );
    }
    double x = 0.0;
    if ( s.empty() )
    {
        return std::nullopt;
    }
    const auto r = std::from_chars( s.data(), s.data() + s.size(), x );
    if ( r.ec != std::errc{} || r.ptr != s.data() + s.size() || !std::isfinite( x ) )
    {
        return std::nullopt;
    }
    return x;
}

// The column of each name of column_names in the header, or -1; velocities all or none.
struct Columns
{
    std::array< int, 7 > index{ -1, -1, -1, -1, -1, -1, -1 };
    std::size_t count{ 0 };

    [[nodiscard]] bool velocities() const noexcept { return index[4] >= 0; }
};

[[nodiscard]] inline std::expected< Columns, Error > header(
    std::string_view line, std::string_view file, std::size_t n )
{
    Columns c;
    const auto names = fields( line );
    c.count = names.size();
    for ( std::size_t j = 0; j < names.size(); ++j )
    {
        bool known = false;
        for ( std::size_t k = 0; k < column_names.size(); ++k )
        {
            if ( names[j] == column_names[k] )
            {
                if ( c.index[k] >= 0 )
                {
                    return std::unexpected{ error( file, n, std::format( "column '{}' given twice", names[j] ) ) };
                }
                c.index[k] = static_cast< int >( j );
                known = true;
            }
        }
        if ( !known )
        {
            return std::unexpected{ error( file, n, std::format( "unknown column '{}'", names[j] ) ) };
        }
    }
    for ( std::size_t k = 0; k < 4; ++k )
    {
        if ( c.index[k] < 0 )
        {
            return std::unexpected{ error( file, n, std::format( "column '{}' missing", column_names[k] ) ) };
        }
    }
    int given = 0;
    for ( std::size_t k = 4; k < 7; ++k )
    {
        given += c.index[k] >= 0 ? 1 : 0;
    }
    if ( given != 0 && given != 3 )
    {
        return std::unexpected{ error( file, n, "velocity columns vx, vy, vz: all or none" ) };
    }
    return c;
}

// A "# key: value" comment; the frame must be ITRF.
[[nodiscard]] inline std::expected< void, Error > comment( std::string_view line, std::string_view file, std::size_t n )
{
    const std::string_view text = trim( line.substr( 1 ) );
    constexpr std::string_view key{ "frame:" };
    if ( text.starts_with( key ) )
    {
        const std::string_view frame = trim( text.substr( key.size() ) );
        if ( frame != "ITRF" )
        {
            return std::unexpected{ error( file, n, std::format( "frame '{}': ITRF only", frame ) ) };
        }
    }
    return {};
}

[[nodiscard]] inline std::expected< void, Error > record(
    std::string_view line, const Columns& c, std::string_view file, std::size_t n, FixSet& out )
{
    const auto f = fields( line );
    if ( f.size() != c.count )
    {
        return std::unexpected{ error( file, n, std::format( "{} fields, the header has {}", f.size(), c.count ) ) };
    }
    const auto t =
        time_frames::parse_epoch< time_frames::TimeScale::GPS >( f[static_cast< std::size_t >( c.index[0] )] );
    if ( !t )
    {
        return std::unexpected{ error( file, n, t.error().message ) };
    }
    if ( !out.epochs.empty() && !( out.epochs.back() < *t ) )
    {
        return std::unexpected{ error( file, n, "epoch not after the previous one" ) };
    }
    std::array< double, 6 > v{};
    const std::size_t last = c.velocities() ? 7 : 4;
    for ( std::size_t k = 1; k < last; ++k )
    {
        const std::string_view s = f[static_cast< std::size_t >( c.index[k] )];
        const auto x = number( s );
        if ( !x )
        {
            return std::unexpected{ error( file, n, std::format( "{}: not a number: '{}'", column_names[k], s ) ) };
        }
        v[k - 1] = *x;
    }
    out.epochs.push_back( *t );
    out.positions.emplace_back( v[0], v[1], v[2] );
    if ( c.velocities() )
    {
        out.velocities.emplace_back( v[3], v[4], v[5] );
    }
    return {};
}

// A GPS epoch as text with the fraction digits it needs (none for whole seconds).
[[nodiscard]] inline std::string epoch_text( const Gps& e )
{
    std::int64_t atto = e.offset().attoseconds();
    int digits = atto == 0 ? 0 : 18;
    while ( atto != 0 && atto % 10 == 0 )
    {
        atto /= 10;
        --digits;
    }
    return time_frames::format_epoch( e, digits );
}

} // namespace detail::fixes_file_impl

// The fixes of the text, with the given sigmas; `file` names the text in errors.
[[nodiscard]] std::expected< FixSet, Error > parse_fixes_csv(
    std::string_view text, double sigma_r, double sigma_v, std::string_view file = {} );

[[nodiscard]] std::expected< FixSet, Error > read_fixes_csv(
    const std::filesystem::path& path, double sigma_r, double sigma_v = 0.0 );

// The fixes as text: positions with 9 decimals (a micrometre), velocities with 12 (a nanometre per second).
[[nodiscard]] std::string format_fixes_csv( const FixSet& fixes );

[[nodiscard]] std::expected< void, Error > write_fixes_csv( const std::filesystem::path& path, const FixSet& fixes );

} // namespace lunorbit::estimation
