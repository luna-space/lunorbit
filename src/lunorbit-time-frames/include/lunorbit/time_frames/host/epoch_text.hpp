// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Epochs as text (spec 0006, "Text format"): CCSDS ASCII time codes A (YYYY-MM-DDThh:mm:ss[.f] SCALE) and
// B (YYYY-DDDThh:mm:ss[.f] SCALE), exact to the attosecond. Tier H (ADR-0025).

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <format>
#include <string>
#include <string_view>

#include "lunorbit/host/error.hpp"
#include "lunorbit/time_frames/calendar.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/time_error.hpp"
#include "lunorbit/time_frames/utc.hpp"

namespace lunorbit::time_frames
{

[[nodiscard]] constexpr std::string_view scale_name( TimeScale s ) noexcept
{
    switch ( s )
    {
    case TimeScale::TAI:
        return "TAI";
    case TimeScale::TT:
        return "TT";
    case TimeScale::TDB:
        return "TDB";
    case TimeScale::GPS:
        return "GPS";
    }
    return "?";
}

namespace detail
{

inline constexpr const char* epoch_component{ "time_frames.epoch" };

// Fields of an epoch string; utc set for "UTC" (then scale is unused).
struct EpochText
{
    DateTime date_time{};
    TimeScale scale{ TimeScale::TAI };
    bool utc{ false };
};

// Cursor over the text with fixed-width digit fields.
class TextCursor
{
public:
    explicit TextCursor( std::string_view text ) noexcept
        : text_{ text }
    {
    }

    // Exactly n decimal digits.
    [[nodiscard]] bool digits( std::size_t n, std::int64_t& out ) noexcept
    {
        if ( text_.size() - pos_ < n )
        {
            return false;
        }
        std::int64_t v{ 0 };
        for ( std::size_t k{ 0 }; k < n; ++k )
        {
            const char c{ text_[pos_ + k] };
            if ( c < '0' || c > '9' )
            {
                return false;
            }
            v = v * 10 + ( c - '0' );
        }
        pos_ += n;
        out = v;
        return true;
    }

    [[nodiscard]] bool literal( char c ) noexcept
    {
        if ( pos_ < text_.size() && text_[pos_] == c )
        {
            ++pos_;
            return true;
        }
        return false;
    }

    // Number of decimal digits starting at the cursor.
    [[nodiscard]] std::size_t digit_run() const noexcept
    {
        std::size_t n{ 0 };
        while ( pos_ + n < text_.size() && text_[pos_ + n] >= '0' && text_[pos_ + n] <= '9' )
        {
            ++n;
        }
        return n;
    }

    [[nodiscard]] std::string_view rest() const noexcept { return text_.substr( pos_ ); }

private:
    std::string_view text_;
    std::size_t pos_{ 0 };
};

[[nodiscard]] inline std::int64_t power_of_ten( std::size_t n ) noexcept
{
    std::int64_t p{ 1 };
    for ( std::size_t k{ 0 }; k < n; ++k )
    {
        p *= 10;
    }
    return p;
}

// Date: YYYY-MM-DD or YYYY-DDD.
[[nodiscard]] inline TimeError parse_date( TextCursor& c, CalendarDate& date ) noexcept
{
    std::int64_t year{};
    if ( !c.digits( 4, year ) || !c.literal( '-' ) )
    {
        return TimeError::Syntax;
    }
    std::int64_t a{};
    if ( c.digit_run() == 3 )
    {
        if ( !c.digits( 3, a ) )
        {
            return TimeError::Syntax;
        }
        const auto d{ date_from_day_of_year( year, static_cast< std::int32_t >( a ) ) };
        if ( !d )
        {
            return d.error();
        }
        date = *d;
        return TimeError::Ok;
    }
    std::int64_t b{};
    if ( !c.digits( 2, a ) || !c.literal( '-' ) || !c.digits( 2, b ) )
    {
        return TimeError::Syntax;
    }
    date = { .year = year, .month = static_cast< std::int32_t >( a ), .day = static_cast< std::int32_t >( b ) };
    return is_valid( date ) ? TimeError::Ok : TimeError::InvalidDate;
}

// Time: hh:mm:ss[.f], f with 1 to 18 digits. Range checks are left to the conversion (second 60 is
// valid for UTC only).
[[nodiscard]] inline TimeError parse_time( TextCursor& c, TimeOfDay& time ) noexcept
{
    std::int64_t h{};
    std::int64_t m{};
    std::int64_t s{};
    if ( !c.digits( 2, h ) || !c.literal( ':' ) || !c.digits( 2, m ) || !c.literal( ':' ) || !c.digits( 2, s ) )
    {
        return TimeError::Syntax;
    }
    std::int64_t atto{ 0 };
    if ( c.literal( '.' ) )
    {
        const std::size_t n{ c.digit_run() };
        std::int64_t f{};
        if ( n == 0 || n > 18 || !c.digits( n, f ) )
        {
            return TimeError::Syntax;
        }
        atto = f * power_of_ten( 18 - n );
    }
    time = { .hour = static_cast< std::int32_t >( h ),
             .minute = static_cast< std::int32_t >( m ),
             .second = static_cast< std::int32_t >( s ),
             .attoseconds = atto };
    return TimeError::Ok;
}

[[nodiscard]] inline std::expected< EpochText, TimeError > parse_fields( std::string_view text ) noexcept
{
    TextCursor c{ text };
    EpochText out{};
    if ( const TimeError e{ parse_date( c, out.date_time.date ) }; e != TimeError::Ok )
    {
        return std::unexpected{ e };
    }
    if ( !c.literal( 'T' ) )
    {
        return std::unexpected{ TimeError::Syntax };
    }
    if ( const TimeError e{ parse_time( c, out.date_time.time ) }; e != TimeError::Ok )
    {
        return std::unexpected{ e };
    }
    if ( !c.literal( ' ' ) )
    {
        return std::unexpected{ TimeError::Syntax };
    }
    const std::string_view name{ c.rest() };
    if ( name == "UTC" )
    {
        out.utc = true;
        return out;
    }
    for ( const TimeScale s : { TimeScale::TAI, TimeScale::TT, TimeScale::TDB, TimeScale::GPS } )
    {
        if ( name == scale_name( s ) )
        {
            out.scale = s;
            return out;
        }
    }
    return std::unexpected{ TimeError::UnknownScale };
}

template< TimeScale To, TimeScale From >
[[nodiscard]] Expected< Epoch< To >, TimeError > from_fixed_offset_scale( const DateTime& t ) noexcept
{
    const auto e{ epoch_from_calendar< From >( t ) };
    if ( !e )
    {
        return Unexpected{ e.error() };
    }
    return convert< To >( *e );
}

// A date-time read in the run-time scale `from`, as an epoch in S (spec 0006 eq. (9)).
template< TimeScale S >
[[nodiscard]] Expected< Epoch< S >, TimeError > epoch_in_scale(
    const EpochText& p, const LeapSecondTable& table ) noexcept
{
    if ( p.utc )
    {
        const auto tai{ utc_to_tai( p.date_time, table ) };
        if ( !tai )
        {
            return Unexpected{ tai.error() };
        }
        if constexpr ( has_fixed_offset_to_tai( S ) )
        {
            return convert< S >( *tai );
        }
        return Unexpected{ TimeError::UnsupportedConversion };
    }
    if ( p.scale == S )
    {
        return epoch_from_calendar< S >( p.date_time );
    }
    if constexpr ( has_fixed_offset_to_tai( S ) )
    {
        switch ( p.scale )
        {
        case TimeScale::TAI:
            return from_fixed_offset_scale< S, TimeScale::TAI >( p.date_time );
        case TimeScale::TT:
            return from_fixed_offset_scale< S, TimeScale::TT >( p.date_time );
        case TimeScale::GPS:
            return from_fixed_offset_scale< S, TimeScale::GPS >( p.date_time );
        case TimeScale::TDB:
            break;
        }
    }
    return Unexpected{ TimeError::UnsupportedConversion };
}

// The duration rounded to `digits` decimal digits of a second, ties toward the later epoch.
[[nodiscard]] inline Duration round_to_digits( const Duration& d, int digits ) noexcept
{
    const std::int64_t unit{ power_of_ten( static_cast< std::size_t >( 18 - digits ) ) };
    return Duration::from_parts( d.seconds(), ( d.attoseconds() + unit / 2 ) / unit * unit );
}

[[nodiscard]] inline std::string format_fields( const DateTime& t, int digits, std::string_view scale )
{
    std::string out{ std::format(
        "{:04}-{:02}-{:02}T{:02}:{:02}:{:02}", t.date.year, t.date.month, t.date.day, t.time.hour, t.time.minute,
        t.time.second ) };
    if ( digits > 0 )
    {
        // All 18 digits, then the leading ones (the caller has already rounded to that resolution).
        out += '.';
        out += std::format( "{:018}", t.time.attoseconds ).substr( 0, static_cast< std::size_t >( digits ) );
    }
    out += ' ';
    out += scale;
    return out;
}

[[nodiscard]] inline Error epoch_error( TimeError e, std::string_view text )
{
    return Error{ .component = epoch_component,
                  .message = std::string{ describe( e ) } + ": '" + std::string{ text } + "'" };
}

} // namespace detail

// Parses an epoch and converts it to scale S where spec 0006 defines the conversion (TAI, TT, GPS and
// UTC into TAI, TT or GPS); UTC uses `leap_seconds`.
template< TimeScale S >
[[nodiscard]] std::expected< Epoch< S >, Error > parse_epoch(
    std::string_view text, const LeapSecondTable& leap_seconds = LeapSecondTable::iers() )
{
    const auto fields{ detail::parse_fields( text ) };
    if ( !fields )
    {
        return std::unexpected{ detail::epoch_error( fields.error(), text ) };
    }
    const auto e{ detail::epoch_in_scale< S >( *fields, leap_seconds ) };
    if ( !e )
    {
        return std::unexpected{ detail::epoch_error( e.error(), text ) };
    }
    return *e;
}

// "YYYY-MM-DDThh:mm:ss.fff SCALE" with `digits` (0 .. 18) fraction digits, rounded to nearest with
// ties toward the later epoch; the rounding is exact, carries included.
template< TimeScale S >
[[nodiscard]] std::string format_epoch( const Epoch< S >& e, int digits = 9 )
{
    const int n{ std::clamp( digits, 0, 18 ) };
    const Duration rounded{ detail::round_to_digits( e.offset(), n ) };
    return detail::format_fields( detail::calendar_from_offset( rounded ), n, scale_name( S ) );
}

// A TAI epoch as UTC text, 23:59:60 inside a leap second. Rounded in TAI first, so the UTC fields are
// exact at the requested resolution.
[[nodiscard]] inline std::expected< std::string, Error > format_utc(
    const Epoch< TimeScale::TAI >& e, const LeapSecondTable& leap_seconds = LeapSecondTable::iers(), int digits = 9 )
{
    const int n{ std::clamp( digits, 0, 18 ) };
    const auto rounded{ Epoch< TimeScale::TAI >::from_offset( detail::round_to_digits( e.offset(), n ) ) };
    const auto utc{ tai_to_utc( rounded, leap_seconds ) };
    if ( !utc )
    {
        return std::unexpected{ detail::epoch_error( utc.error(), format_epoch( e, n ) ) };
    }
    return detail::format_fields( *utc, n, "UTC" );
}

} // namespace lunorbit::time_frames
