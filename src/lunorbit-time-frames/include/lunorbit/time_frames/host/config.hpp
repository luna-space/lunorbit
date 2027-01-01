// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Epochs in configuration files (spec 0007, "Files and API parity", table "Values"; spec 0006 text; spec 0032
// section 5.2), tier H: read in their own scale only, as a calendar date or as a day count from 2000-01-01T00:00:00
// of the scale (MJD 2000), written as a calendar date with the fewest fraction digits that are exact. An adjustable
// epoch (`~ 2030-07-01T00:00:00 TDB in (..., ...) | 1 d`) has its line here.
#include <algorithm>
#include <charconv>
#include <cstdint>
#include <expected>
#include <format>
#include <optional>
#include <string>
#include <string_view>
#include <utility>

#include "lunorbit/host/config/adjustable.hpp"
#include "lunorbit/host/config/line.hpp"
#include "lunorbit/host/config/node.hpp"
#include "lunorbit/host/config/scalars.hpp"
#include "lunorbit/host/config/units.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/epoch_text.hpp"

namespace lunorbit::config
{

namespace detail::epoch_config_impl
{

// A day count as written: its sign, its whole days and its fraction digits.
// NOLINTBEGIN(readability-redundant-member-init)
struct DayCount
{
    bool negative{ false };
    std::string_view whole{};
    std::string_view fraction{};
};
// NOLINTEND(readability-redundant-member-init)

// The days of 2000-01-01 from 0000-01-01 and to 10000-01-01: the calendar's years, which the writer needs.
inline constexpr std::int64_t days_before = 730'485;
inline constexpr std::int64_t days_after = 2'921'940;
inline constexpr std::size_t fraction_digits = 18;

// `head` (an epoch's text before its scale) as a day count, `[-+]?D[.F]` or `[-+]?.F`; none for anything else.
[[nodiscard]] inline std::optional< DayCount > day_count( std::string_view head )
{
    DayCount d{};
    if ( !head.empty() && ( head.front() == '-' || head.front() == '+' ) )
    {
        d.negative = head.front() == '-';
        head.remove_prefix( 1 );
    }
    const std::size_t dot = head.find( '.' );
    d.whole = head.substr( 0, dot );
    d.fraction = dot == std::string_view::npos ? std::string_view{} : head.substr( dot + 1 );
    const auto digits = []( std::string_view x )
    { return std::ranges::all_of( x, []( char c ) { return c >= '0' && c <= '9'; } ); };
    if ( ( d.whole.empty() && d.fraction.empty() ) || !digits( d.whole ) || !digits( d.fraction ) )
    {
        return std::nullopt;
    }
    return d;
}

[[nodiscard]] constexpr std::int64_t power_of_ten( std::size_t n ) noexcept
{
    std::int64_t p = 1;
    for ( std::size_t i = 0; i < n; ++i )
    {
        p *= 10;
    }
    return p;
}

// A day count's duration, exact: fraction digit i (from 1) is d * 864 * 10^(2 - i) s.
[[nodiscard]] inline std::expected< time_frames::Duration, std::string > days(
    const DayCount& d, std::string_view text )
{
    std::int64_t whole = 0;
    if ( d.fraction.size() > fraction_digits )
    {
        return std::unexpected{ std::format(
            "'{}': a day count has at most {} fraction digits", text, fraction_digits ) };
    }
    if ( !d.whole.empty() &&
         ( d.whole.size() > 8 || std::from_chars( d.whole.begin(), d.whole.end(), whole ).ec != std::errc{} ) )
    {
        return std::unexpected{ std::format( "'{}' lies outside the years 0000 to 9999", text ) };
    }
    time_frames::Duration t = time_frames::Duration::from_days( whole );
    for ( std::size_t i = 1; i <= d.fraction.size(); ++i )
    {
        const std::int64_t c = std::int64_t{ d.fraction[i - 1] - '0' } * 864;
        if ( i <= 2 )
        {
            t += time_frames::Duration::from_seconds( c * power_of_ten( 2 - i ) );
        }
        else
        {
            const std::int64_t p = power_of_ten( i - 2 );
            t += time_frames::Duration::from_parts( c / p, ( c % p ) * power_of_ten( 20 - i ) );
        }
    }
    if ( d.negative )
    {
        t = -t;
    }
    if ( t < time_frames::Duration::from_days( -days_before ) ||
         !( t < time_frames::Duration::from_days( days_after ) ) )
    {
        return std::unexpected{ std::format( "'{}' lies outside the years 0000 to 9999", text ) };
    }
    return t;
}

// The regular expression of an epoch in `scale`, either form, without anchors.
[[nodiscard]] inline std::string epoch_pattern( time_frames::TimeScale scale )
{
    return std::format(
        "([0-9]{{4}}-([0-9]{{2}}-[0-9]{{2}}|[0-9]{{3}})T[0-9]{{2}}:[0-9]{{2}}:[0-9]{{2}}(\\.[0-9]{{1,18}})?"
        "|[-+]?([0-9]+(\\.[0-9]{{0,18}})?|\\.[0-9]{{1,18}})) {}",
        time_frames::scale_name( scale ) );
}

} // namespace detail::epoch_config_impl

template< time_frames::TimeScale S >
struct Scalar< time_frames::Epoch< S > >
{
    static constexpr bool text = true;
    static constexpr std::string_view what = "an epoch";

    static std::expected< time_frames::Epoch< S >, std::string > read( std::string_view s )
    {
        namespace impl = detail::epoch_config_impl;
        const std::string suffix = std::format( " {}", time_frames::scale_name( S ) );
        if ( const auto bare = without_sign( s ) )
        {
            return std::unexpected{ std::format( "this value cannot be freed; write '{}'", *bare ) };
        }
        if ( !s.ends_with( suffix ) )
        {
            return std::unexpected{ std::format(
                "'{0}' is not an epoch in {1} (YYYY-MM-DDThh:mm:ss[.f] {1}, or days from 2000-01-01T00:00:00 {1})", s,
                time_frames::scale_name( S ) ) };
        }
        if ( const auto d = impl::day_count( s.substr( 0, s.size() - suffix.size() ) ) )
        {
            const auto t = impl::days( *d, s );
            if ( !t )
            {
                return std::unexpected{ t.error() };
            }
            return time_frames::Epoch< S >::from_offset( *t );
        }
        const auto e = time_frames::parse_epoch< S >( s );
        if ( !e )
        {
            return std::unexpected{ e.error().message };
        }
        return *e;
    }

    // Exact: as many fraction digits as the attoseconds need, none for whole seconds.
    static Node write( const time_frames::Epoch< S >& e )
    {
        std::int64_t atto = e.offset().attoseconds();
        int digits = atto == 0 ? 0 : 18;
        while ( atto != 0 && atto % 10 == 0 )
        {
            atto /= 10;
            --digits;
        }
        return quoted( time_frames::format_epoch( e, digits ) );
    }

    static Node schema()
    {
        Node n = map();
        add( n, "type", quoted( "string" ) );
        add( n, "pattern", quoted( std::format( "^{}$", detail::epoch_config_impl::epoch_pattern( S ) ) ) );
        return n;
    }

    // Its entries in the table document (spec 0032 section 8.1): an epoch and its time scale.
    static void table( Node& n )
    {
        add( n, "type", quoted( "epoch" ) );
        add( n, "scale", quoted( std::string{ time_frames::scale_name( S ) } ) );
    }
};

namespace detail::epoch_adjustable_impl
{

using Part = adjustable_impl::Part;

// A bound's text: an epoch, or `none` (-inf below, inf above) for no bound.
template< time_frames::TimeScale S >
[[nodiscard]] std::expected< std::optional< time_frames::Epoch< S > >, std::string > bound(
    std::string_view text, std::string_view none, std::string_view which )
{
    if ( text == none )
    {
        return std::nullopt;
    }
    if ( text == "inf" || text == "-inf" )
    {
        return std::unexpected{ std::format( "the {} bound is an epoch or {}, got '{}'", which, none, text ) };
    }
    return Scalar< time_frames::Epoch< S > >::read( text );
}

// The scale: a duration, in seconds.
[[nodiscard]] inline std::expected< double, std::string > duration( std::string_view text )
{
    const auto d = parse_quantity( text, units::time );
    if ( !d )
    {
        return std::unexpected{ std::format( "the scale of an epoch is a duration, got '{}'", text ) };
    }
    return *d;
}

// Section 1.2's checks between the parts: the part at fault and the message.
template< time_frames::TimeScale S >
[[nodiscard]] std::optional< std::pair< Part, std::string > > check(
    const Adjustable< time_frames::Epoch< S > >& a, const Part& value, const Part& min, const Part& max,
    const Part& scale )
{
    if ( a.min && a.max && !( *a.min < *a.max ) )
    {
        return std::pair{ min,
                          std::format( "the lower bound {} is not below the upper bound {}", min.text, max.text ) };
    }
    if ( ( a.min && a.value < *a.min ) || ( a.max && *a.max < a.value ) )
    {
        return std::pair{
            value, std::format( "the value {} lies outside its bounds ({}, {})", value.text, min.text, max.text )
        };
    }
    if ( a.scale && !( *a.scale > 0.0 ) )
    {
        return std::pair{ scale, std::format( "the scale must be positive, got '{}'", scale.text ) };
    }
    return std::nullopt;
}

// Whether the cursor stands at a word: not a single-character token, not a reserved word.
[[nodiscard]] inline bool at_word( const LineCursor& cursor )
{
    return !cursor.done() && !single_token( cursor.peek().front() ) && !reserved_word( cursor.peek() );
}

// An epoch's words at the cursor, its date (or day count) and its scale, into `part`; then the epoch.
template< time_frames::TimeScale S >
[[nodiscard]] std::expected< time_frames::Epoch< S >, LineError > epoch( LineCursor& cursor, Part& part )
{
    part.offset = cursor.offset();
    if ( !at_word( cursor ) )
    {
        return std::unexpected{ LineError{ .offset = part.offset,
                                           .message = std::format( "expected an epoch, found {}", cursor.found() ) } };
    }
    cursor.take();
    if ( at_word( cursor ) )
    {
        cursor.take();
    }
    part.text = cursor.since( part.offset );
    const auto e = Scalar< time_frames::Epoch< S > >::read( part.text );
    if ( !e )
    {
        return std::unexpected{ LineError{ .offset = part.offset, .message = e.error() } };
    }
    return *e;
}

// A bound at the cursor: an epoch, `none` or nothing before ',' or ')' (an empty text) for no bound.
template< time_frames::TimeScale S >
[[nodiscard]] std::expected< std::optional< time_frames::Epoch< S > >, LineError > bound(
    LineCursor& cursor, Part& part, std::string_view none, std::string_view which )
{
    if ( cursor.peek() == "," || cursor.peek() == ")" )
    {
        part.offset = cursor.offset();
        part.text = {};
        return std::nullopt;
    }
    if ( cursor.peek() == "inf" || cursor.peek() == "-inf" )
    {
        part.offset = cursor.offset();
        part.text = cursor.take().text;
        const auto b = bound< S >( part.text, none, which );
        if ( !b )
        {
            return std::unexpected{ LineError{ .offset = part.offset, .message = b.error() } };
        }
        return *b;
    }
    const auto e = epoch< S >( cursor, part );
    if ( !e )
    {
        return std::unexpected{ e.error() };
    }
    return *e;
}

template< time_frames::TimeScale S >
[[nodiscard]] std::string text_of( const time_frames::Epoch< S >& e )
{
    return Scalar< time_frames::Epoch< S > >::write( e ).scalar;
}

} // namespace detail::epoch_adjustable_impl

// An adjustable epoch (spec 0032 section 5.2): the value and the bounds epochs in S, the scale a duration (seconds
// inside, written in s, read in any unit of time). The field's unit plays no part.
template< time_frames::TimeScale S >
struct Line< Adjustable< time_frames::Epoch< S > > >
{
    using T = Adjustable< time_frames::Epoch< S > >;
    using long_form = AdjustableForm;
    using Part = detail::adjustable_impl::Part;

    static constexpr std::string_view what = "an adjustable epoch";
    static constexpr std::string_view nothing =
        "expected an epoch, got nothing (a free epoch is '~ EPOCH', its first guess)";

    static std::expected< T, LineError > read( std::string_view text, const Unit& /*unit*/ )
    {
        namespace impl = detail::epoch_adjustable_impl;
        LineCursor cursor( text );
        std::string_view sign{};
        if ( cursor.peek() == "~" || cursor.peek() == "=" )
        {
            sign = cursor.take().text;
        }
        T a{};
        Part value{};
        Part min{};
        Part max{};
        Part scale{};
        const auto v = impl::epoch< S >( cursor, value );
        if ( !v )
        {
            return std::unexpected{ v.error() };
        }
        a.value = *v;
        const bool bounded = cursor.peek() == "in";
        if ( bounded )
        {
            if ( auto r = read_bounds( cursor, a, value, min, max ); !r )
            {
                return std::unexpected{ r.error() };
            }
        }
        if ( cursor.peek() == "|" )
        {
            cursor.take();
            scale.offset = cursor.offset();
            const auto s = cursor.quantity( units::time, scale.text );
            if ( !s )
            {
                std::string message = s.error().message;
                if ( !scale.text.empty() )
                {
                    message = std::format( "the scale of an epoch is a duration, got '{}'", scale.text );
                }
                return std::unexpected{ LineError{ .offset = scale.offset, .message = std::move( message ) } };
            }
            a.scale = *s;
        }
        if ( !cursor.done() )
        {
            return std::unexpected{ LineError{ .offset = cursor.offset(),
                                               .message =
                                                   std::format( "unexpected {} after the value", cursor.found() ) } };
        }
        a.free = detail::adjustable_impl::implied( sign, bounded || a.scale.has_value() );
        if ( const auto fault = impl::check( a, value, min, max, scale ) )
        {
            return std::unexpected{ LineError{ .offset = fault->first.offset, .message = fault->second } };
        }
        return a;
    }

    static std::expected< T, KeyError > from_long( const AdjustableForm& l, const Unit& /*unit*/ )
    {
        namespace impl = detail::epoch_adjustable_impl;
        T a{ .free = l.free.value_or( l.min || l.max || l.scale ) };
        const Part value{ .text = l.value.text, .key = "value" };
        const Part min{ .text = l.min ? std::string_view{ l.min->text } : "-inf", .key = "min" };
        const Part max{ .text = l.max ? std::string_view{ l.max->text } : "inf", .key = "max" };
        const Part scale{ .text = l.scale ? std::string_view{ l.scale->text } : "", .key = "scale" };
        const auto v = Scalar< time_frames::Epoch< S > >::read( value.text );
        if ( !v )
        {
            return std::unexpected{ KeyError{ .key = "value", .message = v.error() } };
        }
        a.value = *v;
        const auto lo = impl::bound< S >( min.text, "-inf", "lower" );
        if ( !lo )
        {
            return std::unexpected{ KeyError{ .key = "min", .message = lo.error() } };
        }
        const auto hi = impl::bound< S >( max.text, "inf", "upper" );
        if ( !hi )
        {
            return std::unexpected{ KeyError{ .key = "max", .message = hi.error() } };
        }
        a.min = *lo;
        a.max = *hi;
        if ( l.scale )
        {
            const auto s = impl::duration( scale.text );
            if ( !s )
            {
                return std::unexpected{ KeyError{ .key = "scale", .message = s.error() } };
            }
            a.scale = *s;
        }
        if ( const auto fault = impl::check( a, value, min, max, scale ) )
        {
            return std::unexpected{ KeyError{ .key = std::string{ fault->first.key }, .message = fault->second } };
        }
        return a;
    }

    static std::optional< std::string > write( const T& a, const Unit& /*unit*/ )
    {
        namespace impl = detail::epoch_adjustable_impl;
        const bool implied = a.min || a.max || a.scale;
        std::string s =
            std::format( "{}{}", detail::adjustable_impl::sign_for( a.free, implied ), impl::text_of( a.value ) );
        if ( a.min || a.max )
        {
            s += std::format(
                " in ({}, {})", a.min ? impl::text_of( *a.min ) : "", a.max ? impl::text_of( *a.max ) : "" );
        }
        if ( a.scale )
        {
            s += std::format( " | {}", format_quantity( *a.scale, units::time ) );
        }
        return s;
    }

    static AdjustableForm to_long( const T& a, const Unit& /*unit*/ )
    {
        namespace impl = detail::epoch_adjustable_impl;
        const auto text = []( const std::optional< time_frames::Epoch< S > >& x )
        { return x ? std::optional< LineText >{ LineText{ impl::text_of( *x ) } } : std::nullopt; };
        return AdjustableForm{ .value = LineText{ impl::text_of( a.value ) },
                               .free = a.free,
                               .min = text( a.min ),
                               .max = text( a.max ),
                               .scale = a.scale ? std::optional< LineText >{ LineText{
                                                      format_quantity( *a.scale, units::time ) } }
                                                : std::nullopt };
    }

    static Node schema( const Unit& /*unit*/ )
    {
        namespace adj = detail::adjustable_impl;
        const std::string_view scale = time_frames::scale_name( S );
        return adj::line_schema(
            adj::line_pattern( detail::epoch_config_impl::epoch_pattern( S ), adj::quantity_pattern() ), false,
            std::format( "An epoch in {}. {} The scale is a duration.", scale, adj::line_description ),
            { std::format( "2030-01-01T00:00:00 {}", scale ),
              std::format(
                  "2030-01-01T00:00:00 {0} in (2029-12-01T00:00:00 {0}, 2030-02-01T00:00:00 {0}) | 1 d", scale ),
              std::format( "~ 10958.5 {}", scale ) } );
    }

private:
    // `in (MIN, MAX)` after the value, each bound an epoch, its infinity or left out (not both), into the record and
    // the parts.
    static std::expected< void, LineError > read_bounds(
        LineCursor& cursor, T& a, const Part& value, Part& min, Part& max )
    {
        namespace impl = detail::epoch_adjustable_impl;
        cursor.take();
        const std::size_t open = cursor.offset();
        if ( auto r = cursor.expect( "(", "after 'in'" ); !r )
        {
            return r;
        }
        const auto lo = impl::bound< S >( cursor, min, "-inf", "lower" );
        if ( !lo )
        {
            return std::unexpected{ lo.error() };
        }
        if ( auto r = cursor.expect( ",", "between the bounds" ); !r )
        {
            return r;
        }
        const auto hi = impl::bound< S >( cursor, max, "inf", "upper" );
        if ( !hi )
        {
            return std::unexpected{ hi.error() };
        }
        if ( auto r = cursor.expect( ")", "after the bounds" ); !r )
        {
            return r;
        }
        if ( min.text.empty() && max.text.empty() )
        {
            return std::unexpected{ LineError{ .offset = open,
                                               .message = detail::adjustable_impl::no_bound( value.text ) } };
        }
        a.min = *lo;
        a.max = *hi;
        return {};
    }
};

} // namespace lunorbit::config
