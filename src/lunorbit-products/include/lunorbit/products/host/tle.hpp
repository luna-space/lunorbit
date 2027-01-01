// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Two-line element sets (spec 0023, "The formats"): read and written column by column as the TLE format has them
// (Hoots and Roehrich 1980, appendix; Vallado et al. 2006), with each line's checksum (the digits plus one for each
// minus sign, modulo 10), the Alpha-5 catalogue numbers above 99999, the epoch YYDDD.DDDDDDDD in UTC and the
// exponent fields (+-NNNNN+-E: 0.NNNNN times ten to E). The elements in SGP4's units on request.
#include <array>
#include <cctype>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <expected>
#include <format>
#include <numbers>
#include <optional>
#include <string>
#include <string_view>
#include <utility>

#include "lunorbit/dynamics/sgp4.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/products/host/orbit.hpp"
#include "lunorbit/time_frames/calendar.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/host/oem.hpp"

namespace lunorbit::products
{

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them

// A TLE's fields in the units it writes them in.
struct Tle
{
    std::string name{};                     // the title line; empty: none
    std::int32_t catalog{ 99999 };          // 0 to 339 999 (Alpha-5 above 99 999)
    char classification{ 'U' };             //
    std::string international_designator{}; // YYNNNPPP, as in the line (up to 8 characters); empty: blanks
    std::int32_t epoch_year{ 2000 };        // four digits
    double epoch_day{ 1.0 };                // day of the year and its fraction, 1.0 at 0h UTC of 1 January
    double mean_motion_dot{ 0.0 };          // n_dot / 2 [rev/day^2]
    double mean_motion_ddot{ 0.0 };         // n_ddot / 6 [rev/day^3]
    double bstar{ 0.0 };                    // [1 / Earth radii]
    std::int32_t ephemeris_type{ 0 };       //
    std::int32_t element_set{ 0 };          // 0 to 9999
    double inclination{ 0.0 };              // deg
    double node{ 0.0 };                     // deg
    double eccentricity{ 0.0 };             //
    double argument_of_perigee{ 0.0 };      // deg
    double mean_anomaly{ 0.0 };             // deg
    double mean_motion{ 0.0 };              // rev/day
    std::int32_t revolution{ 0 };           // 0 to 99 999
};

// NOLINTEND(readability-redundant-member-init)

namespace detail::tle_impl
{

inline constexpr std::size_t line_length = 69;
inline constexpr double degree = std::numbers::pi / 180.0;
inline constexpr double minutes_per_day = 1440.0;

[[nodiscard]] inline Error error( std::string path, std::string message )
{
    return Error{ .component = "products.tle", .message = std::move( message ), .path = std::move( path ) };
}

// The digits plus one for each minus sign of the first 68 columns, modulo 10.
[[nodiscard]] inline int checksum( std::string_view line ) noexcept
{
    int sum = 0;
    for ( const char c : line.substr( 0, line_length - 1 ) )
    {
        if ( c >= '0' && c <= '9' )
        {
            sum += c - '0';
        }
        else if ( c == '-' )
        {
            sum += 1;
        }
    }
    return sum % 10;
}

[[nodiscard]] inline std::string_view trimmed( std::string_view s ) noexcept
{
    while ( !s.empty() && s.front() == ' ' )
    {
        s.remove_prefix( 1 );
    }
    while ( !s.empty() && s.back() == ' ' )
    {
        s.remove_suffix( 1 );
    }
    return s;
}

[[nodiscard]] inline std::expected< double, Error > real( std::string_view field, std::string_view name )
{
    const std::string_view s = trimmed( field );
    double out = 0.0;
    // "+.123" and ".123": from_chars takes neither a plus sign nor a missing leading digit.
    std::string text{ s };
    if ( !text.empty() && text.front() == '+' )
    {
        text.erase( 0, 1 );
    }
    if ( !text.empty() && text.front() == '.' )
    {
        text.insert( 0, "0" );
    }
    else if ( text.size() > 1 && text.front() == '-' && text[1] == '.' )
    {
        text.insert( 1, "0" );
    }
    const auto r = std::from_chars( text.data(), text.data() + text.size(), out );
    if ( text.empty() || r.ec != std::errc{} || r.ptr != text.data() + text.size() )
    {
        return std::unexpected{ error( std::string{ name }, std::format( "'{}' is not a number", field ) ) };
    }
    return out;
}

[[nodiscard]] inline std::expected< std::int32_t, Error > integer( std::string_view field, std::string_view name )
{
    const std::string_view s = trimmed( field );
    std::int32_t out = 0;
    const auto r = std::from_chars( s.data(), s.data() + s.size(), out );
    if ( s.empty() || r.ec != std::errc{} || r.ptr != s.data() + s.size() )
    {
        return std::unexpected{ error( std::string{ name }, std::format( "'{}' is not a whole number", field ) ) };
    }
    return out;
}

// An exponent field: [ +-]NNNNN[+-]E, 0.NNNNN times ten to the E.
[[nodiscard]] inline std::expected< double, Error > exponent_field( std::string_view field, std::string_view name )
{
    std::string_view s = trimmed( field );
    if ( s.size() < 7 )
    {
        return std::unexpected{ error( std::string{ name }, std::format( "'{}' is not an exponent field", field ) ) };
    }
    double sign = 1.0;
    if ( s.front() == '-' || s.front() == '+' )
    {
        sign = s.front() == '-' ? -1.0 : 1.0;
        s.remove_prefix( 1 );
    }
    const auto mantissa = integer( s.substr( 0, s.size() - 2 ), name );
    const char power_sign = s[s.size() - 2];
    const auto power = integer( s.substr( s.size() - 1 ), name );
    if ( !mantissa || !power || ( power_sign != '+' && power_sign != '-' ) )
    {
        return std::unexpected{ !mantissa
                                    ? mantissa.error()
                                    : error( std::string{ name }, std::format( "'{}': an exponent ±E", field ) ) };
    }
    return sign * static_cast< double >( *mantissa ) * 1e-5 * std::pow( 10.0, power_sign == '-' ? -*power : *power );
}

// Five digits and the exponent: " 28098-4"; zero as " 00000-0".
[[nodiscard]] inline std::string exponent_text( double x )
{
    if ( x == 0.0 )
    {
        return " 00000-0";
    }
    int e = static_cast< int >( std::floor( std::log10( std::fabs( x ) ) ) ) + 1;
    auto digits = std::lround( std::fabs( x ) / std::pow( 10.0, e ) * 1e5 );
    if ( digits >= 100000 )
    {
        digits /= 10;
        e += 1;
    }
    return std::format( "{}{:05d}{}{}", x < 0.0 ? '-' : ' ', digits, e <= 0 ? '-' : '+', std::abs( e ) ); // 0 as -0
}

// " .00000023" or "-.00000084": the first derivative's field, eight decimals without the leading zero.
[[nodiscard]] inline std::string derivative_text( double x )
{
    const std::string s = std::format( "{:.8f}", std::fabs( x ) ); // "0.00000023"
    return std::format( "{}{}", x < 0.0 ? '-' : ' ', s.substr( 1 ) );
}

// Alpha-5: A0000 is 100 000, the letters without I and O.
[[nodiscard]] inline std::expected< std::int32_t, Error > catalog_of( std::string_view field )
{
    const std::string_view s = trimmed( field );
    if ( !s.empty() && std::isalpha( static_cast< unsigned char >( s.front() ) ) != 0 )
    {
        constexpr std::string_view letters = "ABCDEFGHJKLMNPQRSTUVWXYZ";
        const auto k = letters.find( s.front() );
        const auto rest = integer( s.substr( 1 ), "catalog" );
        if ( k == std::string_view::npos || !rest || s.size() != 5 )
        {
            return std::unexpected{ error( "catalog", std::format( "'{}' is not a catalogue number", field ) ) };
        }
        return static_cast< std::int32_t >( ( k + 10 ) * 10000 ) + *rest;
    }
    return integer( s, "catalog" );
}

[[nodiscard]] inline std::string catalog_text( std::int32_t n )
{
    if ( n < 100000 )
    {
        return std::format( "{:05d}", n );
    }
    constexpr std::string_view letters = "ABCDEFGHJKLMNPQRSTUVWXYZ";
    return std::format( "{}{:04d}", letters[static_cast< std::size_t >( n / 10000 - 10 )], n % 10000 );
}

// The first error among parsed fields, if any.
template< class... R >
[[nodiscard]] std::optional< Error > first_error( const R&... results )
{
    std::optional< Error > out;
    ( ( out = out || results ? out : std::optional< Error >{ results.error() } ), ... );
    return out;
}

} // namespace detail::tle_impl

// A TLE from its two lines (and a title line, or empty); the field at fault named in an error.
[[nodiscard]] std::expected< Tle, Error > parse_tle(
    std::string_view line1, std::string_view line2, std::string_view title = {} );

// The two lines (without the title), with their checksums.
[[nodiscard]] inline std::pair< std::string, std::string > format_tle_lines( const Tle& t )
{
    using namespace detail::tle_impl;
    const std::string catalog = catalog_text( t.catalog );
    const std::string ecc = std::format( "{:.7f}", t.eccentricity ); // "0.1859667"
    std::string line1 = std::format(
        "1 {}{} {:<8} {:02d}{:012.8f} {} {} {} {} {:4d}", catalog, t.classification, t.international_designator,
        t.epoch_year % 100, t.epoch_day, derivative_text( t.mean_motion_dot ), exponent_text( t.mean_motion_ddot ),
        exponent_text( t.bstar ), t.ephemeris_type, t.element_set );
    std::string line2 = std::format(
        "2 {} {:8.4f} {:8.4f} {} {:8.4f} {:8.4f} {:11.8f}{:5d}", catalog, t.inclination, t.node, ecc.substr( 2 ),
        t.argument_of_perigee, t.mean_anomaly, t.mean_motion, t.revolution );
    line1 += static_cast< char >( '0' + checksum( line1 ) );
    line2 += static_cast< char >( '0' + checksum( line2 ) );
    return { line1, line2 };
}

// The three-line form: the title (the name, or the catalogue number), then the two lines.
[[nodiscard]] inline std::string format_tle( const Tle& t )
{
    const auto [line1, line2] = format_tle_lines( t );
    const std::string title = t.name.empty() ? detail::tle_impl::catalog_text( t.catalog ) : t.name;
    return std::format( "{}\n{}\n{}\n", title, line1, line2 );
}

// The TLE's epoch (its year and UTC day of the year) as a TDB epoch.
[[nodiscard]] inline std::expected< Tdb, Error > tle_epoch( std::int32_t year, double day )
{
    const double whole = std::floor( day );
    const auto date = time_frames::date_from_day_of_year( year, static_cast< std::int32_t >( whole ) );
    const auto offset = Duration::nearest( ( day - whole ) * 86400.0 );
    if ( !date || !offset )
    {
        return std::unexpected{ detail::tle_impl::error( "epoch", std::format( "year {} day {}", year, day ) ) };
    }
    const time_frames::DateTime midnight{ .date = *date, .time = {} };
    return time_frames::oem_epoch(
        time_frames::detail::calendar_from_offset( time_frames::detail::calendar_offset( midnight ) + *offset ),
        "UTC" );
}

// The TLE's epoch as UTC text, YYYY-MM-DDThh:mm:ss.ffffff (the OMM's EPOCH).
[[nodiscard]] inline std::expected< std::string, Error > tle_epoch_text( std::int32_t year, double day )
{
    const auto t = tle_epoch( year, day );
    const auto tag = t ? time_frames::oem_time_tag( *t, "UTC" ) : std::unexpected{ t.error() };
    if ( !tag )
    {
        return std::unexpected{ tag.error() };
    }
    return time_frames::format_time_tag( *tag, 6 );
}

// SGP4's elements as a TLE's fields (angles in [0, 360) degrees, rev/day), the other fields from `base`.
[[nodiscard]] Tle tle_of( const dynamics::Sgp4Elements< double >& e, std::int32_t year, double day, Tle base );

// The elements in SGP4's units (rad, rad/min, Kozai's mean motion), as the paper's twoline2rv converts them.
[[nodiscard]] inline dynamics::Sgp4Elements< double > sgp4_elements( const Tle& t ) noexcept
{
    using namespace detail::tle_impl;
    return { .mean_motion = t.mean_motion * 2.0 * std::numbers::pi / minutes_per_day,
             .eccentricity = t.eccentricity,
             .inclination = t.inclination * degree,
             .node = t.node * degree,
             .argument_of_perigee = t.argument_of_perigee * degree,
             .mean_anomaly = t.mean_anomaly * degree,
             .bstar = t.bstar };
}

} // namespace lunorbit::products
