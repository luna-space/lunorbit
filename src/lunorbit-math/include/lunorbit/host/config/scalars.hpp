// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Scalar values in configuration files (spec 0007, "Files and API parity", table "Values"), tier H. Each type
// has a Scalar< T > specialisation that reads it from the text of a scalar node, writes it, and gives its JSON
// Schema. Other components add specialisations (epochs: lunorbit/time_frames/host/config.hpp).
#include <charconv>
#include <cmath>
#include <concepts>
#include <cstdint>
#include <expected>
#include <filesystem>
#include <format>
#include <limits>
#include <regex>
#include <string>
#include <string_view>
#include <system_error>
#include <type_traits>
#include <vector>

#include "lunorbit/host/config/node.hpp"
#include "lunorbit/host/config/suggest.hpp"

namespace lunorbit::config
{

// Would a plain scalar with this text read as something other than a string (null, a boolean, a number, a
// timestamp) in YAML 1.2 (core schema) or YAML 1.1? Such text is quoted when written, and a field that holds
// text rejects it unquoted, as a schema validator would.
[[nodiscard]] inline bool resolves_as_non_string( const std::string& s )
{
    static const std::regex typed{
        "|~|null|Null|NULL"
        "|y|Y|yes|Yes|YES|n|N|no|No|NO|true|True|TRUE|false|False|FALSE|on|On|ON|off|Off|OFF"
        "|[-+]?(\\.[0-9_]+|[0-9][0-9_]*(\\.[0-9_]*)?)([eE][-+]?[0-9]+)?"
        "|[-+]?0x[0-9a-fA-F_]+|0o[0-7]+|[-+]?0b[01_]+"
        "|[-+]?[0-9][0-9_]*(:[0-5]?[0-9])+(\\.[0-9_]*)?"
        "|[-+]?\\.(inf|Inf|INF)|\\.(nan|NaN|NAN)"
        "|[0-9]{4}-[0-9]{1,2}-[0-9]{1,2}"
        "(([Tt]|[ \\t]+)[0-9]{1,2}:[0-9]{2}:[0-9]{2}(\\.[0-9]*)?([ \\t]*(Z|[-+][0-9]{1,2}(:[0-9]{2})?))?)?"
    };
    return std::regex_match( s, typed );
}

// Specialised per value type:
//   static constexpr bool text;                         // written as a string (quoted where needed)
//   static constexpr std::string_view what;             // for messages: "a number"
//   static std::expected< T, std::string > read( std::string_view );
//   static Node write( const T& );
//   static Node schema();
template< class T >
struct Scalar;

namespace detail::scalar_impl
{

// YAML 1.2 core decimal syntax: [-+]? ( . digits | digits [ . digits? ] ) ( [eE] [-+]? digits )?
[[nodiscard]] constexpr bool decimal_syntax( std::string_view s ) noexcept
{
    std::size_t i = 0;
    const auto digits = [&]()
    {
        const std::size_t start = i;
        while ( i < s.size() && s[i] >= '0' && s[i] <= '9' )
        {
            ++i;
        }
        return i - start;
    };
    if ( i < s.size() && ( s[i] == '-' || s[i] == '+' ) )
    {
        ++i;
    }
    const std::size_t whole = digits();
    std::size_t fraction = 0;
    if ( i < s.size() && s[i] == '.' )
    {
        ++i;
        fraction = digits();
    }
    if ( whole == 0 && fraction == 0 )
    {
        return false;
    }
    if ( i < s.size() && ( s[i] == 'e' || s[i] == 'E' ) )
    {
        ++i;
        if ( i < s.size() && ( s[i] == '-' || s[i] == '+' ) )
        {
            ++i;
        }
        if ( digits() == 0 )
        {
            return false;
        }
    }
    return i == s.size();
}

[[nodiscard]] inline Node type_schema( std::string_view type )
{
    Node s = map();
    add( s, "type", quoted( std::string{ type } ) );
    return s;
}

} // namespace detail::scalar_impl

// A decimal number times 10^shift, correctly rounded to double: the shift is applied to the text, so that
// unit prefixes (m, g) round once. Errors: syntax, out of range.
[[nodiscard]] inline std::expected< double, std::string > parse_decimal( std::string_view text, int shift = 0 )
{
    if ( !detail::scalar_impl::decimal_syntax( text ) )
    {
        return std::unexpected{ std::format( "'{}' is not a number", text ) };
    }
    std::string s{ text.starts_with( '+' ) ? text.substr( 1 ) : text };
    if ( shift != 0 )
    {
        const std::size_t e = s.find_first_of( "eE" );
        long long exponent = 0;
        if ( e != std::string::npos )
        {
            const std::string_view digits{ s.data() + e + 1, s.size() - e - 1 };
            const bool plus = digits.starts_with( '+' );
            std::from_chars( digits.data() + ( plus ? 1 : 0 ), digits.data() + digits.size(), exponent );
            s.resize( e );
        }
        s += std::format( "e{}", exponent + shift );
    }
    double v = 0.0;
    const auto [end, ec] = std::from_chars( s.data(), s.data() + s.size(), v );
    if ( ec == std::errc::result_out_of_range )
    {
        return std::unexpected{ std::format( "'{}' is out of the range of double", text ) };
    }
    if ( ec != std::errc{} || end != s.data() + s.size() )
    {
        return std::unexpected{ std::format( "'{}' is not a number", text ) };
    }
    return v;
}

// Shortest text that reads back to the same double; YAML's .inf and .nan for the others.
[[nodiscard]] inline std::string format_double( double v )
{
    if ( std::isnan( v ) )
    {
        return ".nan";
    }
    if ( std::isinf( v ) )
    {
        return v > 0.0 ? ".inf" : "-.inf";
    }
    return std::format( "{}", v );
}

template<>
struct Scalar< std::string >
{
    static constexpr bool text = true;
    static constexpr std::string_view what = "text";
    static std::expected< std::string, std::string > read( std::string_view s ) { return std::string{ s }; }
    static Node write( const std::string& v ) { return quoted( v ); }
    static Node schema() { return detail::scalar_impl::type_schema( "string" ); }
};

template<>
struct Scalar< std::filesystem::path >
{
    static constexpr bool text = true;
    static constexpr std::string_view what = "a path";
    static std::expected< std::filesystem::path, std::string > read( std::string_view s )
    {
        return std::filesystem::path{ s };
    }
    static Node write( const std::filesystem::path& v ) { return quoted( v.string() ); }
    static Node schema() { return detail::scalar_impl::type_schema( "string" ); }
};

template<>
struct Scalar< bool >
{
    static constexpr bool text = false;
    static constexpr std::string_view what = "true or false";
    static std::expected< bool, std::string > read( std::string_view s )
    {
        if ( s == "true" )
        {
            return true;
        }
        if ( s == "false" )
        {
            return false;
        }
        return std::unexpected{ std::format( "'{}' is not true or false", s ) };
    }
    static Node write( bool v ) { return plain( v ? "true" : "false" ); }
    static Node schema() { return detail::scalar_impl::type_schema( "boolean" ); }
};

template< std::integral T >
    requires( !std::same_as< T, bool > )
struct Scalar< T >
{
    static constexpr bool text = false;
    static constexpr std::string_view what = "an integer";
    static std::expected< T, std::string > read( std::string_view s )
    {
        const std::string_view digits = s.starts_with( '+' ) ? s.substr( 1 ) : s;
        T v{};
        const auto [end, ec] = std::from_chars( digits.data(), digits.data() + digits.size(), v );
        if ( ec == std::errc::result_out_of_range )
        {
            return std::unexpected{ std::format(
                "'{}' is out of range [{}, {}]", s, std::numeric_limits< T >::min(),
                std::numeric_limits< T >::max() ) };
        }
        if ( digits.empty() || ec != std::errc{} || end != digits.data() + digits.size() )
        {
            return std::unexpected{ std::format( "'{}' is not an integer", s ) };
        }
        return v;
    }
    static Node write( T v ) { return plain( std::format( "{}", v ) ); }
    static Node schema()
    {
        Node n = detail::scalar_impl::type_schema( "integer" );
        add( n, "minimum", plain( std::format( "{}", std::numeric_limits< T >::min() ) ) );
        add( n, "maximum", plain( std::format( "{}", std::numeric_limits< T >::max() ) ) );
        return n;
    }
};

template<>
struct Scalar< double >
{
    static constexpr bool text = false;
    static constexpr std::string_view what = "a number";
    static std::expected< double, std::string > read( std::string_view s )
    {
        if ( s == ".inf" || s == ".Inf" || s == ".INF" || s == "+.inf" || s == "+.Inf" || s == "+.INF" )
        {
            return std::numeric_limits< double >::infinity();
        }
        if ( s == "-.inf" || s == "-.Inf" || s == "-.INF" )
        {
            return -std::numeric_limits< double >::infinity();
        }
        if ( s == ".nan" || s == ".NaN" || s == ".NAN" )
        {
            return std::numeric_limits< double >::quiet_NaN();
        }
        return parse_decimal( s );
    }
    static Node write( double v ) { return plain( format_double( v ) ); }
    static Node schema() { return detail::scalar_impl::type_schema( "number" ); }
};

// An enumeration in files (spec 0032 increment 1.1): Choices< E >::names lists every enumerator with its name, in the
// order that the schema and the messages give them, and optionally a line of documentation for the editor:
//
//   template<>
//   struct Choices< Law >
//   {
//       static constexpr std::array names{
//           Choice< Law >{ .value = Law::AlongTrack, .name = "along_track", .doc = "Along the velocity." },
//           Choice< Law >{ .value = Law::Normal, .name = "normal" },
//       };
//   };
// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit members
template< class E >
struct Choice
{
    E value{};
    std::string_view name{};
    std::string_view doc{};
};
// NOLINTEND(readability-redundant-member-init)

template< class E >
struct Choices;

template< class E >
concept Chosen = std::is_enum_v< E > && requires {
    { Choices< E >::names.size() } -> std::convertible_to< std::size_t >;
};

template< Chosen E >
struct Scalar< E >
{
    static constexpr bool text = true;
    static constexpr std::string_view what = "a choice";

    [[nodiscard]] static std::string list()
    {
        std::string out;
        for ( const Choice< E >& c : Choices< E >::names )
        {
            out += std::format( "{}{}", out.empty() ? "" : ", ", c.name );
        }
        return out;
    }

    static std::expected< E, std::string > read( std::string_view s )
    {
        std::vector< std::string_view > names;
        for ( const Choice< E >& c : Choices< E >::names )
        {
            if ( c.name == s )
            {
                return c.value;
            }
            names.push_back( c.name );
        }
        return std::unexpected{ std::format(
            "unknown choice '{}' (one of: {}){}", s, list(), did_you_mean( s, names ) ) };
    }

    // An enumerator without a name is written as its number, which no reader takes.
    static Node write( E v )
    {
        for ( const Choice< E >& c : Choices< E >::names )
        {
            if ( c.value == v )
            {
                return quoted( std::string{ c.name } );
            }
        }
        return quoted( std::format( "{}", static_cast< std::underlying_type_t< E > >( v ) ) );
    }

    // The names as an enum; their lines as the editor's descriptions where any is given.
    static Node schema()
    {
        Node n = detail::scalar_impl::type_schema( "string" );
        Node names = seq();
        Node docs = seq();
        bool documented = false;
        for ( const Choice< E >& c : Choices< E >::names )
        {
            names.items.push_back( quoted( std::string{ c.name } ) );
            docs.items.push_back( quoted( std::string{ c.doc } ) );
            documented = documented || !c.doc.empty();
        }
        add( n, "enum", std::move( names ) );
        if ( documented )
        {
            add( n, "enumDescriptions", std::move( docs ) );
        }
        return n;
    }
};

} // namespace lunorbit::config
