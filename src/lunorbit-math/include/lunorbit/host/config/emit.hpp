// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Writers for document trees (spec 0007, "Files and API parity"), tier H: block-style YAML (never inline
// mappings) and JSON. String scalars are written plain where that reads back as the same string, in
// YAML 1.2 and in YAML 1.1 readers, and double-quoted otherwise; a key also where it is a coordinate's `y`.
#include <algorithm>
#include <cctype>
#include <cstddef>
#include <format>
#include <string>
#include <string_view>

#include "lunorbit/host/config/node.hpp"
#include "lunorbit/host/config/scalars.hpp"

namespace lunorbit::config
{

namespace detail::emit_impl
{

// Can this string be written as a plain scalar in block context and read back unchanged?
[[nodiscard]] inline bool plain_safe( const std::string& s )
{
    if ( s.empty() || s.front() == ' ' || s.back() == ' ' || s.back() == ':' )
    {
        return false;
    }
    if ( s.front() == '-' )
    {
        // A list's item before a space, a document's start before another "-"; a minus sign before anything else.
        const bool sign = s.size() > 1 && ( std::isalnum( static_cast< unsigned char >( s[1] ) ) != 0 || s[1] == '.' );
        if ( !sign )
        {
            return false;
        }
    }
    else if ( std::string_view{ "?:,[]{}#&*!|>'\"%@`" }.contains( s.front() ) )
    {
        return false;
    }
    for ( const char c : s )
    {
        if ( static_cast< unsigned char >( c ) < 0x20 || c == 0x7f )
        {
            return false;
        }
    }
    if ( s.contains( ": " ) || s.contains( " #" ) )
    {
        return false;
    }
    return !resolves_as_non_string( s );
}

[[nodiscard]] inline std::string double_quoted( const std::string& s )
{
    std::string out = "\"";
    for ( const char c : s )
    {
        const auto u = static_cast< unsigned char >( c );
        if ( c == '"' || c == '\\' )
        {
            out += '\\';
            out += c;
        }
        else if ( c == '\n' )
        {
            out += "\\n";
        }
        else if ( c == '\t' )
        {
            out += "\\t";
        }
        else if ( u < 0x20 || u == 0x7f )
        {
            out += std::format( "\\x{:02x}", u );
        }
        else
        {
            out += c;
        }
    }
    return out + "\"";
}

[[nodiscard]] inline std::string yaml_scalar( const Node& n )
{
    if ( n.kind == NodeKind::Null )
    {
        return "null";
    }
    if ( !n.quoted || plain_safe( n.scalar ) )
    {
        return n.scalar;
    }
    return double_quoted( n.scalar );
}

// YAML 1.1's list of booleans has y and n, which its readers in use (PyYAML) take as text, and YAML 1.2 does; a key is
// text to ours whatever it says. So the coordinate y is written as everyone writes it.
[[nodiscard]] inline std::string yaml_key( const std::string& k )
{
    return k == "y" || k == "Y" || k == "n" || k == "N" || plain_safe( k ) ? k : double_quoted( k );
}

[[nodiscard]] inline bool is_block( const Node& n ) noexcept
{
    return ( n.kind == NodeKind::Map && !n.entries.empty() ) || ( n.kind == NodeKind::Seq && !n.items.empty() );
}

// The writers recurse over the tree; documents are shallow (the reader limits nesting to 64 levels).
// NOLINTBEGIN(misc-no-recursion)
inline void yaml_block( const Node& n, std::size_t indent, std::string& out );

// A block node as a sequence item: "- " then the node, its first line on the same line.
inline void yaml_item( const Node& n, std::size_t indent, std::string& out )
{
    std::string block;
    yaml_block( n, indent + 2, block );
    out += std::string( indent, ' ' ) + "- " + block.substr( indent + 2 );
}

// Value after "key:" or "-": a scalar on the same line, a block on the following lines.
inline void yaml_value( const Node& n, std::size_t indent, std::string& out )
{
    if ( is_block( n ) )
    {
        out += "\n";
        yaml_block( n, indent, out );
    }
    else if ( n.kind == NodeKind::Map )
    {
        out += " {}\n";
    }
    else if ( n.kind == NodeKind::Seq )
    {
        out += " []\n";
    }
    else
    {
        out += " " + yaml_scalar( n ) + "\n";
    }
}

inline void yaml_block( const Node& n, std::size_t indent, std::string& out )
{
    const std::string pad( indent, ' ' );
    if ( n.kind == NodeKind::Map )
    {
        for ( const Entry& e : n.entries )
        {
            out += pad + yaml_key( e.key ) + ":";
            yaml_value( e.value, indent + 2, out );
        }
        return;
    }
    for ( const Node& item : n.items )
    {
        if ( is_block( item ) )
        {
            yaml_item( item, indent, out );
        }
        else
        {
            out += pad + "-";
            yaml_value( item, indent + 2, out );
        }
    }
}

[[nodiscard]] inline std::string json_string( const std::string& s )
{
    std::string out = "\"";
    for ( const char c : s )
    {
        const auto u = static_cast< unsigned char >( c );
        if ( c == '"' || c == '\\' )
        {
            out += '\\';
            out += c;
        }
        else if ( c == '\n' )
        {
            out += "\\n";
        }
        else if ( c == '\t' )
        {
            out += "\\t";
        }
        else if ( u < 0x20 )
        {
            out += std::format( "\\u{:04x}", u );
        }
        else
        {
            out += c;
        }
    }
    return out + "\"";
}

[[nodiscard]] inline bool all_scalars( const Node& n ) noexcept
{
    return std::ranges::all_of(
        n.items, []( const Node& item ) { return item.kind != NodeKind::Map && item.kind != NodeKind::Seq; } );
}

inline void json_value( const Node& n, std::size_t indent, std::string& out );

inline void json_map( const Node& n, std::size_t indent, std::string& out )
{
    if ( n.entries.empty() )
    {
        out += "{}";
        return;
    }
    out += "{\n";
    for ( std::size_t i = 0; i < n.entries.size(); ++i )
    {
        out += std::string( indent + 2, ' ' ) + json_string( n.entries[i].key ) + ": ";
        json_value( n.entries[i].value, indent + 2, out );
        out += i + 1 < n.entries.size() ? ",\n" : "\n";
    }
    out += std::string( indent, ' ' ) + "}";
}

inline void json_seq( const Node& n, std::size_t indent, std::string& out )
{
    if ( all_scalars( n ) ) // short lists on one line: "required": [ "name", "gm" ]
    {
        out += "[";
        for ( std::size_t i = 0; i < n.items.size(); ++i )
        {
            out += i == 0 ? " " : ", ";
            json_value( n.items[i], indent, out );
        }
        out += n.items.empty() ? "]" : " ]";
        return;
    }
    out += "[\n";
    for ( std::size_t i = 0; i < n.items.size(); ++i )
    {
        out += std::string( indent + 2, ' ' );
        json_value( n.items[i], indent + 2, out );
        out += i + 1 < n.items.size() ? ",\n" : "\n";
    }
    out += std::string( indent, ' ' ) + "]";
}

inline void json_value( const Node& n, std::size_t indent, std::string& out )
{
    switch ( n.kind )
    {
    case NodeKind::Null:
        out += "null";
        return;
    case NodeKind::Scalar:
        out += n.quoted ? json_string( n.scalar ) : n.scalar;
        return;
    case NodeKind::Map:
        json_map( n, indent, out );
        return;
    case NodeKind::Seq:
        json_seq( n, indent, out );
        return;
    }
}
// NOLINTEND(misc-no-recursion)

} // namespace detail::emit_impl

// Block-style YAML; the document is a mapping or a sequence.
[[nodiscard]] inline std::string emit_yaml( const Node& document )
{
    std::string out;
    detail::emit_impl::yaml_block( document, 0, out );
    return out;
}

// JSON with two-space indents; quoted scalars as strings, the others as written (numbers, true, false).
[[nodiscard]] inline std::string emit_json( const Node& document )
{
    std::string out;
    detail::emit_impl::json_value( document, 0, out );
    return out + "\n";
}

} // namespace lunorbit::config
