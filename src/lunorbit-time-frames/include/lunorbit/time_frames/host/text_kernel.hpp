// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// NAIF text kernels (spec 0008, "Text kernels"), tier H: assignments between \begindata and \begintext, values
// as arrays of numbers or strings; and the IAU orientation model of a body from a text PCK (eqs. (4)-(7)).
#include <algorithm>
#include <charconv>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <filesystem>
#include <format>
#include <fstream>
#include <iterator>
#include <map>
#include <string>
#include <string_view>
#include <system_error>
#include <vector>

#include "lunorbit/host/error.hpp"
#include "lunorbit/time_frames/axes.hpp"

namespace lunorbit::time_frames
{

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
struct KernelValue
{
    std::vector< double > numbers{};
    std::vector< std::string > strings{};
};

struct TextKernel
{
    std::string file{};
    std::map< std::string, KernelValue, std::less<> > values{};

    [[nodiscard]] const KernelValue* find( std::string_view name ) const
    {
        const auto it = values.find( name );
        return it == values.end() ? nullptr : &it->second;
    }
};
// NOLINTEND(readability-redundant-member-init)

namespace detail::text_kernel_impl
{

struct Token
{
    std::string text;
    std::size_t line{ 0 };
    bool string{ false };
};

[[nodiscard]] inline Error error( const std::string& file, std::size_t line, std::string message )
{
    return Error{ .component = "time_frames.text_kernel",
                  .message = std::move( message ),
                  .source = line == 0 ? file : std::format( "{}:{}", file, line ) };
}

[[nodiscard]] constexpr bool word_end( std::string_view line, std::size_t i ) noexcept
{
    const bool assign_append = line[i] == '+' && i + 1 < line.size() && line[i + 1] == '=';
    return std::string_view{ " \t\r,()=" }.contains( line[i] ) || assign_append;
}

// A quoted string from line[i] (the opening quote); '' is a quote.
[[nodiscard]] inline std::expected< std::string, std::string > quoted( std::string_view line, std::size_t& i )
{
    std::string s;
    ++i;
    while ( i < line.size() )
    {
        const bool doubled = line[i] == '\'' && i + 1 < line.size() && line[i + 1] == '\'';
        if ( doubled )
        {
            s += '\'';
            i += 2;
        }
        else if ( line[i] == '\'' )
        {
            ++i;
            return s;
        }
        else
        {
            s += line[i++];
        }
    }
    return std::unexpected{ "unterminated string" };
}

// The tokens of one data line.
[[nodiscard]] inline std::expected< void, std::string > scan(
    std::string_view line, std::size_t number, std::vector< Token >& out )
{
    std::size_t i = 0;
    while ( i < line.size() )
    {
        const char c = line[i];
        if ( std::string_view{ " \t\r," }.contains( c ) )
        {
            ++i;
        }
        else if ( std::string_view{ "()=" }.contains( c ) )
        {
            out.push_back( Token{ .text = std::string( 1, c ), .line = number } );
            ++i;
        }
        else if ( c == '+' && i + 1 < line.size() && line[i + 1] == '=' )
        {
            out.push_back( Token{ .text = "+=", .line = number } );
            i += 2;
        }
        else if ( c == '\'' )
        {
            auto s = quoted( line, i );
            if ( !s )
            {
                return std::unexpected{ s.error() };
            }
            out.push_back( Token{ .text = std::move( *s ), .line = number, .string = true } );
        }
        else
        {
            const std::size_t start = i;
            while ( i < line.size() && !word_end( line, i ) )
            {
                ++i;
            }
            out.push_back( Token{ .text = std::string{ line.substr( start, i - start ) }, .line = number } );
        }
    }
    return {};
}

// The tokens of the data blocks: names, '=', '+=', '(', ')', numbers and strings; commas separate like spaces.
// The markers \begindata and \begintext count only alone on their line (with surrounding blanks).
[[nodiscard]] inline std::expected< std::vector< Token >, Error > tokens(
    std::string_view text, const std::string& file )
{
    std::vector< Token > out;
    bool data = false;
    std::size_t number = 0;
    while ( !text.empty() )
    {
        const std::size_t eol = text.find( '\n' );
        const std::string_view line = text.substr( 0, eol );
        text = eol == std::string_view::npos ? std::string_view{} : text.substr( eol + 1 );
        ++number;
        const auto first = line.find_first_not_of( " \t\r" );
        const auto last = line.find_last_not_of( " \t\r" );
        const std::string_view trimmed =
            first == std::string_view::npos ? std::string_view{} : line.substr( first, last - first + 1 );
        if ( trimmed == "\\begindata" || trimmed == "\\begintext" )
        {
            data = trimmed == "\\begindata";
            continue;
        }
        if ( !data )
        {
            continue;
        }
        if ( auto ok = scan( line, number, out ); !ok )
        {
            return std::unexpected{ error( file, number, ok.error() ) };
        }
    }
    return out;
}

[[nodiscard]] inline std::expected< double, std::string > number( std::string text )
{
    std::ranges::replace( text, 'D', 'E' );
    std::ranges::replace( text, 'd', 'e' );
    const std::string_view s =
        text.starts_with( '+' ) ? std::string_view{ text }.substr( 1 ) : std::string_view{ text };
    double v = 0.0;
    const auto [end, ec] = std::from_chars( s.data(), s.data() + s.size(), v );
    if ( ec != std::errc{} || end != s.data() + s.size() )
    {
        return std::unexpected{ std::format( "'{}' is not a number", text ) };
    }
    return v;
}

} // namespace detail::text_kernel_impl

namespace detail::text_kernel_impl
{

// Stores the items of one assignment: numbers, or strings, as written.
[[nodiscard]] inline std::expected< void, Error > assign(
    KernelValue& v, const std::string& name, const std::vector< const Token* >& items, const std::string& file )
{
    for ( const Token* item : items )
    {
        if ( item->string )
        {
            v.strings.push_back( item->text );
            continue;
        }
        if ( item->text.starts_with( '@' ) )
        {
            return std::unexpected{ error( file, item->line, std::format( "'{}': dates are not supported", name ) ) };
        }
        const auto x = number( item->text );
        if ( !x )
        {
            return std::unexpected{ error( file, item->line, std::format( "'{}': {}", name, x.error() ) ) };
        }
        v.numbers.push_back( *x );
    }
    return {};
}

[[nodiscard]] inline bool is( const Token& t, std::string_view text ) noexcept
{
    return !t.string && t.text == text;
}

} // namespace detail::text_kernel_impl

// Parses the text of a kernel; `file` names it in errors.
[[nodiscard]] inline std::expected< TextKernel, Error > parse_text_kernel(
    std::string_view text, const std::string& file = {} )
{
    using namespace detail::text_kernel_impl;
    const auto list = tokens( text, file );
    if ( !list )
    {
        return std::unexpected{ list.error() };
    }
    const std::vector< Token >& t = *list;
    TextKernel kernel{ .file = file };
    std::size_t i = 0;
    while ( i < t.size() )
    {
        const Token& name = t[i];
        const bool assignment = i + 1 < t.size() && ( is( t[i + 1], "=" ) || is( t[i + 1], "+=" ) );
        if ( !assignment )
        {
            return std::unexpected{ error(
                file, name.line, std::format( "expected '=' or '+=' after '{}'", name.text ) ) };
        }
        const bool append = is( t[i + 1], "+=" );
        i += 2;
        std::vector< const Token* > items;
        if ( i < t.size() && is( t[i], "(" ) )
        {
            ++i;
            while ( i < t.size() && !is( t[i], ")" ) )
            {
                items.push_back( &t[i++] );
            }
            if ( i == t.size() )
            {
                return std::unexpected{ error( file, name.line, std::format( "'{}': missing ')'", name.text ) ) };
            }
            ++i;
        }
        else if ( i < t.size() )
        {
            items.push_back( &t[i++] );
        }
        KernelValue& v = kernel.values[name.text];
        if ( !append )
        {
            v = KernelValue{};
        }
        if ( auto ok = assign( v, name.text, items, file ); !ok )
        {
            return std::unexpected{ ok.error() };
        }
    }
    return kernel;
}

[[nodiscard]] inline std::expected< TextKernel, Error > read_text_kernel( const std::filesystem::path& file )
{
    std::ifstream in( file, std::ios::binary );
    if ( !in )
    {
        return std::unexpected{ Error{ .component = "time_frames.text_kernel",
                                       .message = std::format( "cannot open '{}'", file.string() ) } };
    }
    const std::string text{ std::istreambuf_iterator< char >{ in }, std::istreambuf_iterator< char >{} };
    return parse_text_kernel( text, file.string() );
}

// The IAU orientation model of `body` from a text PCK (spec 0008, "IAU body orientation").
[[nodiscard]] inline std::expected< IauOrientation, Error > iau_orientation(
    const TextKernel& kernel, std::int32_t body )
{
    const auto fail = [&]( std::string message )
    {
        return std::unexpected{ Error{
            .component = "time_frames.iau", .message = std::move( message ), .source = kernel.file } };
    };
    const auto key = [&]( std::int32_t id, std::string_view what ) { return std::format( "BODY{}_{}", id, what ); };
    IauOrientation m{ .body = body };
    for ( const auto& [what, target] :
          { std::pair{ "POLE_RA", &m.ra }, std::pair{ "POLE_DEC", &m.dec }, std::pair{ "PM", &m.pm } } )
    {
        const KernelValue* v = kernel.find( key( body, what ) );
        if ( v == nullptr || v->numbers.empty() || v->numbers.size() > 3 )
        {
            return fail( std::format( "{}: missing, or not 1 to 3 numbers", key( body, what ) ) );
        }
        std::ranges::copy( v->numbers, target->begin() );
    }
    for ( const char* what : { "CONSTANTS_REF_FRAME", "CONSTANTS_JED_EPOCH" } )
    {
        if ( kernel.find( key( body, what ) ) != nullptr )
        {
            return fail( std::format( "{} is not supported", key( body, what ) ) );
        }
    }
    const KernelValue* ra = kernel.find( key( body, "NUT_PREC_RA" ) );
    const KernelValue* dec = kernel.find( key( body, "NUT_PREC_DEC" ) );
    const KernelValue* pm = kernel.find( key( body, "NUT_PREC_PM" ) );
    if ( ra == nullptr && dec == nullptr && pm == nullptr )
    {
        return m;
    }
    const std::int32_t system = body >= 100 ? body / 100 : body; // the barycentre: 301 -> 3, 599 -> 5
    const KernelValue* angles = kernel.find( key( system, "NUT_PREC_ANGLES" ) );
    if ( angles == nullptr )
    {
        return fail(
            std::format(
                "{} needed by the nutation-precession terms of body {}", key( system, "NUT_PREC_ANGLES" ), body ) );
    }
    const KernelValue* degree = kernel.find( key( system, "MAX_PHASE_DEGREE" ) );
    m.phase_degree =
        degree != nullptr && degree->numbers.size() == 1 ? static_cast< std::size_t >( degree->numbers[0] ) : 1;
    const std::size_t width = m.phase_degree + 1;
    if ( m.phase_degree > max_phase_degree || angles->numbers.size() % width != 0 ||
         angles->numbers.size() / width > max_nutation_terms )
    {
        return fail(
            std::format(
                "{}: {} numbers for degree {}, at most {} angles", key( system, "NUT_PREC_ANGLES" ),
                angles->numbers.size(), m.phase_degree, max_nutation_terms ) );
    }
    m.terms = angles->numbers.size() / width;
    for ( std::size_t j = 0; j < m.terms; ++j )
    {
        for ( std::size_t k = 0; k < width; ++k )
        {
            m.angles[j][k] = angles->numbers[j * width + k];
        }
    }
    for ( const auto& [v, target] :
          { std::pair{ ra, &m.ra_amplitude }, std::pair{ dec, &m.dec_amplitude }, std::pair{ pm, &m.pm_amplitude } } )
    {
        if ( v == nullptr )
        {
            continue;
        }
        if ( v->numbers.size() > m.terms )
        {
            return fail(
                std::format(
                    "body {}: {} nutation-precession amplitudes for {} angles", body, v->numbers.size(), m.terms ) );
        }
        std::ranges::copy( v->numbers, target->begin() );
    }
    return m;
}

} // namespace lunorbit::time_frames
