// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The adjustable value (ADR-0032 decision 4; spec 0032 sections 1.2 and 5.2), tier H: a value an optimisation may
// change. A value alone is fixed (`53 deg`), a value with bounds or a scale free (`150 d in (90 d, 240 d) | 10 d`),
// and a sign overrides either: `~ 46 mN` free, `= 1300 s in (1200 s, 1400 s)` fixed. A bound may be left out.
#include <cmath>
#include <expected>
#include <format>
#include <limits>
#include <optional>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>
#include <vector>

#include "lunorbit/host/config/describe.hpp"
#include "lunorbit/host/config/line.hpp"
#include "lunorbit/host/config/node.hpp"
#include "lunorbit/host/config/scalars.hpp"
#include "lunorbit/host/config/units.hpp"

namespace lunorbit::config
{

// NOLINTBEGIN(readability-redundant-member-init)

// A value an optimisation (later an estimation) may change. V: double, in the field's internal unit, or an epoch.
template< class V = double >
struct Adjustable
{
    V value{};
    bool free{ false };
    std::optional< V > min{};        // none: unbounded (-inf)
    std::optional< V > max{};        // none: unbounded (inf)
    std::optional< double > scale{}; // a typical change, in the internal unit of V's differences; none: the table's
};

// Its long form: `value` required, `free` by the line's rule where left out, the values as written in the field's unit.
struct AdjustableForm
{
    LineText value{};
    std::optional< bool > free{};
    std::optional< LineText > min{};
    std::optional< LineText > max{};
    std::optional< LineText > scale{};
};

// NOLINTEND(readability-redundant-member-init)

// A fixed value, and a free one (the first guess).
template< class V >
[[nodiscard]] Adjustable< V > fixed( V v )
{
    return Adjustable< V >{ .value = std::move( v ), .free = false };
}

template< class V >
[[nodiscard]] Adjustable< V > free( V v )
{
    return Adjustable< V >{ .value = std::move( v ), .free = true };
}

template<>
struct Describe< AdjustableForm >
{
    static constexpr std::string_view name = "AdjustableValue";
    static constexpr std::string_view doc =
        "An adjustable value's long form: what its line says, key by key, each quantity in the field's unit.";
    static constexpr auto fields = std::tuple{
        field( "value", &AdjustableForm::value, "The value; a free value's first guess." ),
        field(
            "free", &AdjustableForm::free,
            "true: an optimisation may change it; false: it is fixed. Left out: true where min, max or scale is "
            "given." ),
        field( "min", &AdjustableForm::min, "The lower bound, or -inf." ),
        field( "max", &AdjustableForm::max, "The upper bound, or inf." ),
        field( "scale", &AdjustableForm::scale, "A typical change: the optimiser's scale." ),
    };
};

namespace detail::adjustable_impl
{

// A part of an adjustable value as written, for messages: its text, its offset in a line, its key in a long form.
// NOLINTBEGIN(readability-redundant-member-init)
struct Part
{
    std::string_view text{};
    std::size_t offset{ 0 };
    std::string_view key{};
};
// NOLINTEND(readability-redundant-member-init)

inline constexpr double infinity = std::numeric_limits< double >::infinity();

// The sign's rule (section 1.2): a sign decides; without one a value is free where bounds or a scale were written.
[[nodiscard]] constexpr bool implied( std::string_view sign, bool bounded_or_scaled ) noexcept
{
    return sign.empty() ? bounded_or_scaled : sign == "~";
}

// The sign the writer writes, with its space: none where the rule gives the record's state.
[[nodiscard]] constexpr std::string_view sign_for( bool free, bool bounded_or_scaled ) noexcept
{
    if ( free == bounded_or_scaled )
    {
        return "";
    }
    return free ? "~ " : "= ";
}

// The message for `in (, )`, at its parenthesis.
[[nodiscard]] inline std::string no_bound( std::string_view value )
{
    return std::format( "no bound given; leave out 'in (, )' (a free value without bounds is '~ {}')", value );
}

// Section 1.2's checks between the parts, on a record read from either form: the part at fault and the message.
[[nodiscard]] inline std::optional< std::pair< Part, std::string > > check(
    const Adjustable< double >& a, const Part& value, const Part& min, const Part& max, const Part& scale )
{
    if ( a.min && a.max && !( *a.min < *a.max ) )
    {
        return std::pair{ min,
                          std::format( "the lower bound {} is not below the upper bound {}", min.text, max.text ) };
    }
    if ( ( a.min && !( a.value >= *a.min ) ) || ( a.max && !( a.value <= *a.max ) ) )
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

// A bound's text: inf, -inf or a quantity.
[[nodiscard]] inline std::expected< double, std::string > bound( std::string_view text, const Unit& unit )
{
    if ( text == "inf" )
    {
        return infinity;
    }
    if ( text == "-inf" )
    {
        return -infinity;
    }
    return parse_quantity( text, unit );
}

// The bounds into the record: -inf below and inf above are no bound.
inline void set_bounds( Adjustable< double >& a, double lo, double hi )
{
    if ( lo != -infinity )
    {
        a.min = lo;
    }
    if ( hi != infinity )
    {
        a.max = hi;
    }
}

// The regular expression of a quantity, a number and its unit where written, without anchors.
[[nodiscard]] inline std::string quantity_pattern()
{
    const std::string number = R"([-+]?([0-9]+(\.[0-9]*)?|\.[0-9]+)([eE][-+]?[0-9]+)?)";
    const std::string symbol = R"([A-Za-z]+(\^-?[0-9]+)?)";
    const std::string unit = std::format( R"((%|{0}([*/]{0})*))", symbol );
    return std::format( "{}( +{})?", number, unit );
}

// The regular expression of a line with `value` (a quantity's, an epoch's) and `scale`: an optional sign, the value,
// the bounds (either may be left out) and the scale.
[[nodiscard]] inline std::string line_pattern( std::string_view value, std::string_view scale )
{
    const std::string bound = std::format( "({}|-?inf)", value );
    return std::format( R"(^([~=] *)?{0}( +in +\( *{1}? *, *{1}? *\))?( +\| +{2})?$)", value, bound, scale );
}

// The line's schema: a string of `pattern`, or a plain number too in a dimensionless field.
[[nodiscard]] inline Node line_schema(
    const std::string& pattern, bool number, std::string_view description, const std::vector< std::string >& examples )
{
    Node n = map();
    if ( number )
    {
        Node types = seq();
        types.items.push_back( quoted( "string" ) );
        types.items.push_back( quoted( "number" ) );
        add( n, "type", std::move( types ) );
    }
    else
    {
        add( n, "type", quoted( "string" ) );
    }
    add( n, "pattern", quoted( pattern ) );
    add( n, "description", quoted( std::string{ description } ) );
    Node e = seq();
    for ( const std::string& x : examples )
    {
        e.items.push_back( quoted( x ) );
    }
    add( n, "examples", std::move( e ) );
    return n;
}

inline constexpr std::string_view line_description =
    "A value alone is fixed; with 'in (MIN, MAX)' or '| SCALE' it is free; '~' before it frees it and '=' fixes it "
    "either way. A bound may be left out: (MIN, ) or (, MAX).";

} // namespace detail::adjustable_impl

template<>
struct Line< Adjustable< double > >
{
    using long_form = AdjustableForm;
    using Part = detail::adjustable_impl::Part;

    static constexpr std::string_view what = "an adjustable value";
    static constexpr std::string_view nothing =
        "expected a value, got nothing (a free value is '~ VALUE', its first guess)";

    static std::expected< Adjustable< double >, LineError > read( std::string_view text, const Unit& unit )
    {
        namespace impl = detail::adjustable_impl;
        LineCursor cursor( text );
        std::string_view sign{};
        if ( cursor.peek() == "~" || cursor.peek() == "=" )
        {
            sign = cursor.take().text;
        }
        Adjustable< double > a{};
        Part value{ .offset = cursor.offset() };
        Part min{};
        Part max{};
        Part scale{};
        bool bounded = false;
        const auto v = cursor.quantity( unit, value.text );
        if ( !v )
        {
            return std::unexpected{ v.error() };
        }
        a.value = *v;
        if ( cursor.peek() == "in" )
        {
            auto bounds = read_bounds( cursor, unit, value, min, max );
            if ( !bounds )
            {
                return std::unexpected{ bounds.error() };
            }
            impl::set_bounds( a, bounds->first, bounds->second );
            bounded = true;
        }
        if ( cursor.peek() == "|" )
        {
            cursor.take();
            scale.offset = cursor.offset();
            const auto s = cursor.quantity( unit, scale.text );
            if ( !s )
            {
                return std::unexpected{ s.error() };
            }
            a.scale = *s;
        }
        if ( !cursor.done() )
        {
            return std::unexpected{ LineError{ .offset = cursor.offset(),
                                               .message =
                                                   std::format( "unexpected {} after the value", cursor.found() ) } };
        }
        a.free = impl::implied( sign, bounded || a.scale.has_value() );
        if ( const auto fault = impl::check( a, value, min, max, scale ) )
        {
            return std::unexpected{ LineError{ .offset = fault->first.offset, .message = fault->second } };
        }
        return a;
    }

    static std::expected< Adjustable< double >, KeyError > from_long( const AdjustableForm& l, const Unit& unit )
    {
        namespace impl = detail::adjustable_impl;
        using Bound = std::expected< double, std::string >;
        Adjustable< double > a{ .free = l.free.value_or( l.min || l.max || l.scale ) };
        const Part value{ .text = l.value.text, .key = "value" };
        const Part min{ .text = l.min ? std::string_view{ l.min->text } : "", .key = "min" };
        const Part max{ .text = l.max ? std::string_view{ l.max->text } : "", .key = "max" };
        const Part scale{ .text = l.scale ? std::string_view{ l.scale->text } : "", .key = "scale" };
        const auto v = parse_quantity( value.text, unit );
        if ( !v )
        {
            return std::unexpected{ KeyError{ .key = "value", .message = v.error() } };
        }
        a.value = *v;
        const Bound lo = l.min ? impl::bound( min.text, unit ) : Bound{ -impl::infinity };
        if ( !lo )
        {
            return std::unexpected{ KeyError{ .key = "min", .message = lo.error() } };
        }
        const Bound hi = l.max ? impl::bound( max.text, unit ) : Bound{ impl::infinity };
        if ( !hi )
        {
            return std::unexpected{ KeyError{ .key = "max", .message = hi.error() } };
        }
        impl::set_bounds( a, *lo, *hi );
        if ( l.scale )
        {
            const auto s = parse_quantity( scale.text, unit );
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

    static std::optional< std::string > write( const Adjustable< double >& a, const Unit& unit )
    {
        const bool implied = a.min || a.max || a.scale;
        std::string s = std::format(
            "{}{}", detail::adjustable_impl::sign_for( a.free, implied ), format_quantity( a.value, unit ) );
        if ( a.min || a.max )
        {
            s += std::format(
                " in ({}, {})", a.min ? format_quantity( *a.min, unit ) : "",
                a.max ? format_quantity( *a.max, unit ) : "" );
        }
        if ( a.scale )
        {
            s += std::format( " | {}", format_quantity( *a.scale, unit ) );
        }
        return s;
    }

    static AdjustableForm to_long( const Adjustable< double >& a, const Unit& unit )
    {
        const auto text = [&]( const std::optional< double >& x )
        { return x ? std::optional< LineText >{ LineText{ format_quantity( *x, unit ) } } : std::nullopt; };
        return AdjustableForm{ .value = LineText{ format_quantity( a.value, unit ) },
                               .free = a.free,
                               .min = text( a.min ),
                               .max = text( a.max ),
                               .scale = text( a.scale ) };
    }

    static Node schema( const Unit& unit )
    {
        namespace impl = detail::adjustable_impl;
        const std::string quantity = impl::quantity_pattern();
        const std::string one = format_quantity( 1.0, unit );
        return impl::line_schema(
            impl::line_pattern( quantity, quantity ), unit.dimension == Dimension{}, impl::line_description,
            { one, std::format( "{} in ({}, {})", one, format_quantity( 0.0, unit ), format_quantity( 2.0, unit ) ),
              std::format( "~ {}", one ) } );
    }

    // The numbers a field's limits apply to: the value and the finite bounds.
    static std::vector< double > values( const Adjustable< double >& a )
    {
        std::vector< double > out{ a.value };
        if ( a.min )
        {
            out.push_back( *a.min );
        }
        if ( a.max )
        {
            out.push_back( *a.max );
        }
        return out;
    }

private:
    // `in (MIN, MAX)` after the value, either bound left out but not both; the parts' texts and offsets into min and
    // max.
    static std::expected< std::pair< double, double >, LineError > read_bounds(
        LineCursor& cursor, const Unit& unit, const Part& value, Part& min, Part& max )
    {
        cursor.take();
        const std::size_t open = cursor.offset();
        if ( auto r = cursor.expect( "(", "after 'in'" ); !r )
        {
            return std::unexpected{ r.error() };
        }
        min.offset = cursor.offset();
        const auto lo = cursor.bound( unit, min.text, -detail::adjustable_impl::infinity );
        if ( !lo )
        {
            return std::unexpected{ lo.error() };
        }
        if ( auto r = cursor.expect( ",", "between the bounds" ); !r )
        {
            return std::unexpected{ r.error() };
        }
        max.offset = cursor.offset();
        const auto hi = cursor.bound( unit, max.text, detail::adjustable_impl::infinity );
        if ( !hi )
        {
            return std::unexpected{ hi.error() };
        }
        if ( auto r = cursor.expect( ")", "after the bounds" ); !r )
        {
            return std::unexpected{ r.error() };
        }
        if ( min.text.empty() && max.text.empty() )
        {
            return std::unexpected{ LineError{ .offset = open,
                                               .message = detail::adjustable_impl::no_bound( value.text ) } };
        }
        return std::pair{ *lo, *hi };
    }
};

} // namespace lunorbit::config
