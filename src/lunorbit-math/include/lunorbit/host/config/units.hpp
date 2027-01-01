// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Units of dimensioned values in configuration files (ADR-0023; spec 0007, "Files and API parity"), tier H.
// Values are stored in internal units (km, s, kg, rad); a file writes "value unit", and the unit is a product
// of symbols with integer powers and at most one '/': "km^3/s^2", "m/s", "deg".
#include <algorithm>
#include <array>
#include <bit>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <expected>
#include <format>
#include <limits>
#include <numbers>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

#include "lunorbit/host/config/node.hpp"
#include "lunorbit/host/config/scalars.hpp"

namespace lunorbit::config
{

// Powers of length, time, mass and angle.
struct Dimension
{
    std::int8_t length{ 0 };
    std::int8_t time{ 0 };
    std::int8_t mass{ 0 };
    std::int8_t angle{ 0 };

    friend constexpr bool operator==( const Dimension&, const Dimension& ) = default;
};

// The internal unit of a dimensioned field: its text, the name of its dimension, the dimension. An empty
// symbol means "no unit": the field is a plain number.
// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit members
struct Unit
{
    std::string_view symbol{};
    std::string_view name{};
    Dimension dimension{};
    // The units a value is written in where they were read (spec 0032 increment 4.7): format_quantity writes it in the
    // one of them that writes it shortest and reads back exactly; none: the internal unit.
    std::span< const std::string_view > written{};

    [[nodiscard]] constexpr bool none() const noexcept { return symbol.empty(); }
};
// NOLINTEND(readability-redundant-member-init)

namespace units
{
inline constexpr Unit length{ .symbol = "km", .name = "length", .dimension = { .length = 1 } };
inline constexpr Unit time{ .symbol = "s", .name = "time", .dimension = { .time = 1 } };
inline constexpr Unit mass{ .symbol = "kg", .name = "mass", .dimension = { .mass = 1 } };
inline constexpr Unit angle{ .symbol = "rad", .name = "angle", .dimension = { .angle = 1 } };
inline constexpr Unit velocity{ .symbol = "km/s", .name = "velocity", .dimension = { .length = 1, .time = -1 } };
inline constexpr Unit gravitational_parameter{ .symbol = "km^3/s^2",
                                               .name = "gravitational parameter",
                                               .dimension = { .length = 3, .time = -2 } };
inline constexpr Unit angular_rate{ .symbol = "rad/s",
                                    .name = "angular rate",
                                    .dimension = { .time = -1, .angle = 1 } };
inline constexpr Unit area{ .symbol = "km^2", .name = "area", .dimension = { .length = 2 } };
inline constexpr Unit density{ .symbol = "kg/km^3", .name = "density", .dimension = { .length = -3, .mass = 1 } };
inline constexpr Unit frequency{ .symbol = "Hz", .name = "frequency", .dimension = { .time = -1 } };
// kg km / s^2 = kN: a thrust (spec 0027).
inline constexpr Unit force{ .symbol = "kN", .name = "force", .dimension = { .length = 1, .time = -2, .mass = 1 } };
// km^2 / s^2: an energy per unit mass, C3 (spec 0036).
inline constexpr Unit specific_energy{ .symbol = "km^2/s^2",
                                       .name = "specific energy",
                                       .dimension = { .length = 2, .time = -2 } };
// A share or a factor without a dimension (spec 0032 increment 1.3): a number, or a percentage ("80 %" is 0.8); written
// as the number.
inline constexpr Unit ratio{ .symbol = "1", .name = "ratio", .dimension = {} };
inline constexpr std::array known{ length,  time,      mass,  angle, velocity,     gravitational_parameter, area,
                                   density, frequency, force, ratio, angular_rate, specific_energy };

// The units a file usually writes a value of this unit's dimension in, for a form's choice (spec 0032 section 8.1); the
// reader takes any unit of the dimension. A unit not listed here: its own symbol alone.
[[nodiscard]] inline std::vector< std::string_view > usual( const Unit& unit )
{
    struct Usual
    {
        std::string_view name;
        std::array< std::string_view, 4 > symbols;
    };
    static constexpr std::array table{
        Usual{ .name = "length", .symbols = { "km", "m" } },
        Usual{ .name = "time", .symbols = { "s", "min", "h", "d" } },
        Usual{ .name = "mass", .symbols = { "kg", "g" } },
        Usual{ .name = "angle", .symbols = { "deg", "rad" } },
        Usual{ .name = "velocity", .symbols = { "km/s", "m/s" } },
        Usual{ .name = "gravitational parameter", .symbols = { "km^3/s^2" } },
        Usual{ .name = "angular rate", .symbols = { "deg/s", "rad/s" } },
        Usual{ .name = "area", .symbols = { "m^2", "km^2" } },
        Usual{ .name = "density", .symbols = { "kg/m^3", "kg/km^3" } },
        Usual{ .name = "frequency", .symbols = { "Hz" } },
        Usual{ .name = "force", .symbols = { "N", "mN", "kN" } },
        Usual{ .name = "specific energy", .symbols = { "km^2/s^2" } },
    };
    std::vector< std::string_view > out;
    for ( const Usual& u : table )
    {
        if ( u.name == unit.name )
        {
            for ( const std::string_view s : u.symbols )
            {
                if ( !s.empty() )
                {
                    out.push_back( s );
                }
            }
            return out;
        }
    }
    if ( !unit.none() )
    {
        out.push_back( unit.symbol );
    }
    return out;
}
} // namespace units

// A parsed unit: its dimension, and the factor to internal units, 10^decimal_exponent * other. Decimal
// prefixes go into the exponent, so that they are applied exactly to the decimal text of the value.
struct UnitFactor
{
    Dimension dimension{};
    int decimal_exponent{ 0 };
    long double other{ 1.0L };
};

namespace detail::units_impl
{

struct Symbol
{
    std::string_view text;
    Dimension dimension;
    int decimal_exponent;
    long double other;
};

// au: IAU 2012 Resolution B2, exactly 149 597 870 700 m.
inline constexpr std::array symbols{
    Symbol{ .text = "m", .dimension = { .length = 1 }, .decimal_exponent = -3, .other = 1.0L },
    Symbol{ .text = "cm", .dimension = { .length = 1 }, .decimal_exponent = -5, .other = 1.0L },
    Symbol{ .text = "mm", .dimension = { .length = 1 }, .decimal_exponent = -6, .other = 1.0L },
    Symbol{ .text = "km", .dimension = { .length = 1 }, .decimal_exponent = 0, .other = 1.0L },
    Symbol{ .text = "au", .dimension = { .length = 1 }, .decimal_exponent = 0, .other = 149597870.7L },
    Symbol{ .text = "s", .dimension = { .time = 1 }, .decimal_exponent = 0, .other = 1.0L },
    Symbol{ .text = "min", .dimension = { .time = 1 }, .decimal_exponent = 0, .other = 60.0L },
    Symbol{ .text = "h", .dimension = { .time = 1 }, .decimal_exponent = 0, .other = 3600.0L },
    Symbol{ .text = "d", .dimension = { .time = 1 }, .decimal_exponent = 0, .other = 86400.0L },
    Symbol{ .text = "Hz", .dimension = { .time = -1 }, .decimal_exponent = 0, .other = 1.0L },
    Symbol{ .text = "kHz", .dimension = { .time = -1 }, .decimal_exponent = 3, .other = 1.0L },
    Symbol{ .text = "MHz", .dimension = { .time = -1 }, .decimal_exponent = 6, .other = 1.0L },
    Symbol{ .text = "GHz", .dimension = { .time = -1 }, .decimal_exponent = 9, .other = 1.0L },
    Symbol{ .text = "kg", .dimension = { .mass = 1 }, .decimal_exponent = 0, .other = 1.0L },
    Symbol{ .text = "g", .dimension = { .mass = 1 }, .decimal_exponent = -3, .other = 1.0L },
    Symbol{ .text = "kN", .dimension = { .length = 1, .time = -2, .mass = 1 }, .decimal_exponent = 0, .other = 1.0L },
    Symbol{ .text = "N", .dimension = { .length = 1, .time = -2, .mass = 1 }, .decimal_exponent = -3, .other = 1.0L },
    Symbol{ .text = "mN", .dimension = { .length = 1, .time = -2, .mass = 1 }, .decimal_exponent = -6, .other = 1.0L },
    Symbol{ .text = "rad", .dimension = { .angle = 1 }, .decimal_exponent = 0, .other = 1.0L },
    Symbol{ .text = "deg",
            .dimension = { .angle = 1 },
            .decimal_exponent = 0,
            .other = std::numbers::pi_v< long double > / 180.0L },
};

[[nodiscard]] constexpr bool letter( char c ) noexcept
{
    return ( c >= 'a' && c <= 'z' ) || ( c >= 'A' && c <= 'Z' );
}

[[nodiscard]] constexpr std::int8_t scaled( std::int8_t a, int power ) noexcept
{
    return static_cast< std::int8_t >( a * power );
}

[[nodiscard]] constexpr std::int8_t sum( std::int8_t a, std::int8_t b ) noexcept
{
    return static_cast< std::int8_t >( a + b );
}

} // namespace detail::units_impl

// "L^3 T^-2" for dimensions without a name.
[[nodiscard]] inline std::string dimension_text( const Dimension& d )
{
    for ( const Unit& u : units::known )
    {
        if ( u.dimension == d )
        {
            return std::string{ u.name };
        }
    }
    std::string out;
    const auto part = [&]( std::string_view s, int p )
    {
        if ( p != 0 )
        {
            out += std::format( "{}{}{}", out.empty() ? "" : " ", s, p == 1 ? "" : std::format( "^{}", p ) );
        }
    };
    part( "L", d.length );
    part( "T", d.time );
    part( "M", d.mass );
    part( "A", d.angle );
    return out.empty() ? "dimensionless" : out;
}

// "a length", "an angle": a dimension's name with its article, for messages.
[[nodiscard]] inline std::string with_article( std::string_view name )
{
    const bool vowel = !name.empty() && std::string_view{ "aeiou" }.contains( name.front() );
    return std::format( "{} {}", vowel ? "an" : "a", name );
}

namespace detail::units_impl
{

struct Term
{
    const Symbol* symbol{ nullptr };
    int power{ 1 };
};

// A symbol with an optional power ("km", "s^-2") from text[i], advancing i.
[[nodiscard]] inline std::expected< Term, std::string > read_term( std::string_view text, std::size_t& i )
{
    const std::size_t start = i;
    while ( i < text.size() && letter( text[i] ) )
    {
        ++i;
    }
    const std::string_view name = text.substr( start, i - start );
    Term t{};
    for ( const Symbol& candidate : symbols )
    {
        t.symbol = candidate.text == name ? &candidate : t.symbol;
    }
    if ( t.symbol == nullptr )
    {
        return std::unexpected{ std::format( "unit '{}': unknown symbol '{}'", text, name ) };
    }
    if ( i == text.size() || text[i] != '^' )
    {
        return t;
    }
    const std::size_t p0 = ++i;
    while ( i < text.size() && ( text[i] == '-' || ( text[i] >= '0' && text[i] <= '9' ) ) )
    {
        ++i;
    }
    const auto p = Scalar< int >::read( text.substr( p0, i - p0 ) );
    const bool valid = p && *p != 0 && *p <= 9 && *p >= -9;
    if ( !valid )
    {
        return std::unexpected{ std::format( "unit '{}': bad power after '{}^'", text, name ) };
    }
    t.power = *p;
    return t;
}

inline void apply( UnitFactor& f, const Symbol& s, int power ) noexcept
{
    f.dimension = { .length = sum( f.dimension.length, scaled( s.dimension.length, power ) ),
                    .time = sum( f.dimension.time, scaled( s.dimension.time, power ) ),
                    .mass = sum( f.dimension.mass, scaled( s.dimension.mass, power ) ),
                    .angle = sum( f.dimension.angle, scaled( s.dimension.angle, power ) ) };
    f.decimal_exponent += s.decimal_exponent * power;
    for ( int k = 0; k < ( power > 0 ? power : -power ); ++k )
    {
        f.other = power > 0 ? f.other * s.other : f.other / s.other;
    }
}

} // namespace detail::units_impl

[[nodiscard]] inline std::expected< UnitFactor, std::string > parse_unit( std::string_view text )
{
    UnitFactor f{};
    std::size_t i = 0;
    int sign = 1; // +1 before '/', -1 after
    while ( true )
    {
        if ( i == text.size() )
        {
            return std::unexpected{ std::format( "unit '{}' is incomplete", text ) };
        }
        const auto term = detail::units_impl::read_term( text, i );
        if ( !term )
        {
            return std::unexpected{ term.error() };
        }
        detail::units_impl::apply( f, *term->symbol, term->power * sign );
        if ( i == text.size() )
        {
            return f;
        }
        const bool divide = text[i] == '/' && sign == 1;
        if ( text[i] != '*' && !divide )
        {
            return std::unexpected{ std::format( "unit '{}': expected '*' or '/' at '{}'", text, text.substr( i ) ) };
        }
        sign = divide ? -1 : sign;
        ++i;
    }
}

// "value unit" in internal units: the decimal part of the factor is applied to the text (one rounding), the
// rest (min, h, d, au, deg) in extended precision, then rounded to double.
// A ratio (units::ratio) is a number alone, or a number and '%'.
[[nodiscard]] inline std::expected< double, std::string > parse_quantity( std::string_view text, const Unit& unit )
{
    const bool ratio = unit.dimension == Dimension{};
    const std::size_t space = text.find( ' ' );
    if ( space == std::string_view::npos )
    {
        if ( ratio )
        {
            if ( text.size() > 1 && text.ends_with( '%' ) )
            {
                return std::unexpected{ std::format(
                    "'{}': write the percentage with a space, '{} %'", text, text.substr( 0, text.size() - 1 ) ) };
            }
            return parse_decimal( text );
        }
        return std::unexpected{ std::format( "'{}' needs a unit of {} ({})", text, unit.name, unit.symbol ) };
    }
    const std::string_view number = text.substr( 0, space );
    std::string_view symbol = text.substr( space );
    while ( symbol.starts_with( ' ' ) )
    {
        symbol.remove_prefix( 1 );
    }
    if ( symbol == "%" )
    {
        if ( !ratio )
        {
            return std::unexpected{ std::format(
                "unit '%' is a ratio, expected {} ({})", with_article( unit.name ), unit.symbol ) };
        }
        return parse_decimal( number, -2 );
    }
    const auto f = parse_unit( symbol );
    if ( !f )
    {
        return std::unexpected{ f.error() };
    }
    if ( !( f->dimension == unit.dimension ) )
    {
        return std::unexpected{ std::format(
            "unit '{}' is {}, expected {} ({})", symbol, with_article( dimension_text( f->dimension ) ),
            with_article( unit.name ), unit.symbol ) };
    }
    const auto v = parse_decimal( number, f->decimal_exponent );
    if ( !v )
    {
        return std::unexpected{ v.error() };
    }
    if ( f->other == 1.0L )
    {
        return *v;
    }
    return static_cast< double >( static_cast< long double >( *v ) * f->other );
}

// "value unit" in the unit `target` of the reader's choice ("km", "deg", "mN"; spec 0007 revision 7): the two units
// parsed and their dimensions compared, the decimal parts of both factors applied to the text (one rounding), the
// rest in extended precision. A value in the target unit itself reads exactly ("53 deg" in deg is 53).
[[nodiscard]] inline std::expected< double, std::string > parse_quantity_in(
    std::string_view text, std::string_view target )
{
    const auto to = parse_unit( target );
    if ( !to )
    {
        return std::unexpected{ to.error() };
    }
    const std::size_t space = text.find( ' ' );
    if ( space == std::string_view::npos )
    {
        return std::unexpected{ std::format(
            "'{}' needs a unit of {} ({})", text, dimension_text( to->dimension ), target ) };
    }
    const std::string_view number = text.substr( 0, space );
    std::string_view symbol = text.substr( space );
    while ( symbol.starts_with( ' ' ) )
    {
        symbol.remove_prefix( 1 );
    }
    const auto f = parse_unit( symbol );
    if ( !f )
    {
        return std::unexpected{ f.error() };
    }
    if ( !( f->dimension == to->dimension ) )
    {
        return std::unexpected{ std::format(
            "unit '{}' is {}, expected {} ({})", symbol, with_article( dimension_text( f->dimension ) ),
            with_article( dimension_text( to->dimension ) ), target ) };
    }
    const auto v = parse_decimal( number, f->decimal_exponent - to->decimal_exponent );
    if ( !v )
    {
        return std::unexpected{ v.error() };
    }
    const long double ratio = f->other / to->other;
    if ( ratio == 1.0L )
    {
        return *v;
    }
    return static_cast< double >( static_cast< long double >( *v ) * ratio );
}

namespace detail::units_impl
{

// v's shortest text with its decimal point moved `shift` places to the right ("0.85", 2: "85"): a text that a unit
// whose factor is a power of ten alone reads back to v exactly, as its exponent is applied to the text.
[[nodiscard]] inline std::string shifted( double v, int shift )
{
    std::array< char, 32 > buffer{};
    const auto r = std::to_chars( buffer.data(), buffer.data() + buffer.size(), v, std::chars_format::scientific );
    const std::string_view text( buffer.data(), static_cast< std::size_t >( r.ptr - buffer.data() ) );
    const std::size_t e = text.find( 'e' );
    const bool negative = text.starts_with( '-' );
    std::string digits;
    for ( const char ch : text.substr( negative ? 1 : 0, e - ( negative ? 1 : 0 ) ) )
    {
        if ( ch != '.' )
        {
            digits += ch;
        }
    }
    int exponent = 0;
    std::from_chars( text.data() + e + 1 + ( text[e + 1] == '+' ? 1 : 0 ), text.data() + text.size(), exponent );
    exponent += shift;              // the value is 0.DIGITS x 10^( exponent + 1 )
    const int point = exponent + 1; // digits before the decimal point
    const auto n = static_cast< int >( digits.size() );
    std::string out = negative ? "-" : "";
    if ( point > 21 || point < -5 )
    {
        out += digits.substr( 0, 1 );
        if ( n > 1 )
        {
            out += "." + digits.substr( 1 );
        }
        return out + std::format( "e{}", exponent );
    }
    if ( point <= 0 )
    {
        return out + "0." + std::string( static_cast< std::size_t >( -point ), '0' ) + digits;
    }
    if ( point >= n )
    {
        return out + digits + std::string( static_cast< std::size_t >( point - n ), '0' );
    }
    return out + digits.substr( 0, static_cast< std::size_t >( point ) ) + "." +
           digits.substr( static_cast< std::size_t >( point ) );
}

// v in the unit `symbol` (its dimension the unit's, or '%' for a ratio): the shortest text that reads back to v's bits,
// among v over the unit's factor and its neighbours up to four ulps either side, and for a factor that is a power of
// ten alone v's own digits moved; none where none does (a factor with another part does not reach every double: the
// reader rounds the number before it multiplies).
[[nodiscard]] inline std::optional< std::string > format_in( double v, const Unit& unit, std::string_view symbol )
{
    int decimal_exponent = -2;
    long double other = 1.0L;
    if ( symbol != "%" )
    {
        const auto f = parse_unit( symbol );
        if ( !f || !( f->dimension == unit.dimension ) )
        {
            return std::nullopt;
        }
        decimal_exponent = f->decimal_exponent;
        other = f->other;
    }
    else if ( !( unit.dimension == Dimension{} ) )
    {
        return std::nullopt;
    }
    if ( !std::isfinite( v ) )
    {
        return std::nullopt;
    }
    std::optional< std::string > best;
    const auto consider = [&]( std::string number )
    {
        std::string text = std::format( "{} {}", number, symbol );
        const auto back = parse_quantity( text, unit );
        if ( back && std::bit_cast< std::uint64_t >( *back ) == std::bit_cast< std::uint64_t >( v ) &&
             ( !best || text.size() < best->size() ) )
        {
            best = std::move( text );
        }
    };
    if ( other == 1.0L )
    {
        consider( shifted( v, -decimal_exponent ) );
    }
    const long double factor = other * std::pow( 10.0L, static_cast< long double >( decimal_exponent ) );
    const auto u = static_cast< double >( static_cast< long double >( v ) / factor );
    consider( format_double( u ) );
    double up = u;
    double down = u;
    for ( int k = 0; k < 4; ++k )
    {
        up = std::nextafter( up, std::numeric_limits< double >::infinity() );
        down = std::nextafter( down, -std::numeric_limits< double >::infinity() );
        consider( format_double( up ) );
        consider( format_double( down ) );
    }
    return best;
}

} // namespace detail::units_impl

// In the internal unit, so that reading it back is exact; a ratio as its number. With `written` (spec 0032 increment
// 4.7), in the one of those units that writes it shortest and reads back to its bits exactly (the first on a tie),
// else in the internal unit.
[[nodiscard]] inline std::string format_quantity( double v, const Unit& unit )
{
    std::optional< std::string > best;
    for ( const std::string_view symbol : unit.written )
    {
        auto text = detail::units_impl::format_in( v, unit, symbol );
        if ( text && ( !best || text->size() < best->size() ) )
        {
            best = std::move( text );
        }
    }
    if ( best )
    {
        return std::move( *best );
    }
    if ( unit.dimension == Dimension{} )
    {
        return format_double( v );
    }
    return std::format( "{} {}", format_double( v ), unit.symbol );
}

// The words of a text that are units ('%' too), each once, in the order written: the units of a line or a quantity
// as read (spec 0032 increment 4.7).
[[nodiscard]] inline std::vector< std::string_view > unit_words( std::string_view text )
{
    std::vector< std::string_view > out;
    std::size_t at = 0;
    while ( at < text.size() )
    {
        const std::size_t start = text.find_first_not_of( " (),|", at );
        if ( start == std::string_view::npos )
        {
            break;
        }
        const std::size_t end = std::min( text.find_first_of( " (),|", start ), text.size() );
        const std::string_view word = text.substr( start, end - start );
        if ( ( word == "%" || parse_unit( word ) ) && std::ranges::find( out, word ) == out.end() )
        {
            out.push_back( word );
        }
        at = end;
    }
    return out;
}

// A number, one or more spaces, a unit; the unit's dimension is checked by the reader, not the schema. A ratio: a
// number, or a number and '%'.
[[nodiscard]] inline Node quantity_schema( const Unit& unit )
{
    if ( unit.dimension == Dimension{} )
    {
        Node number = map();
        add( number, "type", quoted( "number" ) );
        Node percent = map();
        add( percent, "type", quoted( "string" ) );
        add( percent, "pattern", quoted( "^[-+]?([0-9]+(\\.[0-9]*)?|\\.[0-9]+)([eE][-+]?[0-9]+)? +%$" ) );
        add( percent, "examples", seq() ).items.push_back( quoted( "80 %" ) );
        Node s = map();
        Node alternatives = seq();
        alternatives.items.push_back( std::move( number ) );
        alternatives.items.push_back( std::move( percent ) );
        add( s, "anyOf", std::move( alternatives ) );
        return s;
    }
    Node s = map();
    add( s, "type", quoted( "string" ) );
    add( s, "pattern", quoted( "^[-+]?([0-9]+(\\.[0-9]*)?|\\.[0-9]+)([eE][-+]?[0-9]+)? +[A-Za-z][A-Za-z0-9^*/-]*$" ) );
    add( s, "examples", seq() ).items.push_back( quoted( format_quantity( 1.0, unit ) ) );
    return s;
}

} // namespace lunorbit::config
