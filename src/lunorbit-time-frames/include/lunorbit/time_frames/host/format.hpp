// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// std::format support for lunorbit-time-frames types (tier H).
//
//   std::println( "{}", 1.25_s );     // 1.25 s           (exact: as many digits as needed, at most 18)
//   std::println( "{:.3}", d );       // 1.250 s          (rounded to 3 decimals, ties toward later)
//   std::println( "{}", t );          // 2026-01-01T01:32:24.187976000 TDB   (9 decimals by default)
//   std::println( "{:.3}", t );       // 2026-01-01T01:32:24.188 TDB
//   std::println( "{}", TimeScale::TDB );          // TDB
//   std::println( "{}", DafError::NoCoverage );    // no segment covers the epoch
#include <cstdint>
#include <format>
#include <string>
#include <string_view>

#include "lunorbit/time_frames/daf.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/epoch_text.hpp"
#include "lunorbit/time_frames/time_error.hpp"

namespace lunorbit::time_frames::detail
{

// Parses an optional ".N" precision (0 .. 18 decimal digits of a second); -1 if absent.
constexpr auto parse_digits( std::format_parse_context& ctx, int& digits )
{
    std::format_parse_context::iterator it = ctx.begin();
    if ( it != ctx.end() && *it == '.' )
    {
        ++it;
        int n = 0;
        bool any = false;
        while ( it != ctx.end() && *it >= '0' && *it <= '9' )
        {
            n = n * 10 + ( *it - '0' );
            any = true;
            ++it;
        }
        if ( !any || n > 18 )
        {
            throw std::format_error( "lunorbit: time precision must be .0 to .18" );
        }
        digits = n;
    }
    if ( it != ctx.end() && *it != '}' )
    {
        throw std::format_error( "lunorbit: epochs and durations take {} or {:.N}" );
    }
    return it;
}

// |d| as "s.fffff" with exactly `digits` decimals, or with trailing zeros removed when digits < 0.
inline std::string magnitude_text( const Duration& magnitude, int digits )
{
    std::string text = std::format( "{}", magnitude.seconds() );
    std::string fraction = std::format( "{:018}", magnitude.attoseconds() );
    if ( digits < 0 )
    {
        const auto last = fraction.find_last_not_of( '0' );
        fraction = last == std::string::npos ? std::string{} : fraction.substr( 0, last + 1 );
    }
    else
    {
        fraction = fraction.substr( 0, static_cast< std::size_t >( digits ) );
    }
    if ( !fraction.empty() )
    {
        text += '.';
        text += fraction;
    }
    return text;
}

} // namespace lunorbit::time_frames::detail

// Durations in seconds: exact by default, or rounded to N decimals with {:.N}.
template<>
struct std::formatter< lunorbit::time_frames::Duration, char >
{
    int digits = -1;

    constexpr auto parse( std::format_parse_context& ctx )
    {
        return lunorbit::time_frames::detail::parse_digits( ctx, digits );
    }

    auto format( const lunorbit::time_frames::Duration& d, std::format_context& ctx ) const
    {
        using lunorbit::time_frames::Duration;
        const Duration rounded = digits < 0 ? d : lunorbit::time_frames::detail::round_to_digits( d, digits );
        const bool negative = rounded < Duration{};
        const std::string text = lunorbit::time_frames::detail::magnitude_text( negative ? -rounded : rounded, digits );
        return std::format_to( ctx.out(), "{}{} s", negative ? "-" : "", text );
    }
};

// Epochs as "YYYY-MM-DDThh:mm:ss.fffffffff SCALE" (spec 0006 text format), 9 decimals unless {:.N}.
template< lunorbit::time_frames::TimeScale S >
// NOLINTNEXTLINE(bugprone-std-namespace-modification): allowed for program-defined types ([format.formatter.spec])
struct std::formatter< lunorbit::time_frames::Epoch< S >, char >
{
    int digits = 9;

    constexpr auto parse( std::format_parse_context& ctx )
    {
        int n = -1;
        const std::format_parse_context::iterator it = lunorbit::time_frames::detail::parse_digits( ctx, n );
        if ( n >= 0 )
        {
            digits = n;
        }
        return it;
    }

    auto format( const lunorbit::time_frames::Epoch< S >& e, std::format_context& ctx ) const
    {
        return std::format_to( ctx.out(), "{}", lunorbit::time_frames::format_epoch( e, digits ) );
    }
};

// Time scales by name; width and alignment as for strings.
template<>
struct std::formatter< lunorbit::time_frames::TimeScale, char > : std::formatter< std::string_view, char >
{
    auto format( lunorbit::time_frames::TimeScale s, std::format_context& ctx ) const
    {
        return std::formatter< std::string_view, char >::format( lunorbit::time_frames::scale_name( s ), ctx );
    }
};

// Errors by their description.
template<>
struct std::formatter< lunorbit::time_frames::TimeError, char > : std::formatter< std::string_view, char >
{
    auto format( lunorbit::time_frames::TimeError e, std::format_context& ctx ) const
    {
        return std::formatter< std::string_view, char >::format( describe( e ), ctx );
    }
};

template<>
struct std::formatter< lunorbit::time_frames::DafError, char > : std::formatter< std::string_view, char >
{
    auto format( lunorbit::time_frames::DafError e, std::format_context& ctx ) const
    {
        return std::formatter< std::string_view, char >::format( describe( e ), ctx );
    }
};
