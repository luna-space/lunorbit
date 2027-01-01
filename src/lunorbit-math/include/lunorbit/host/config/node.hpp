// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The document tree of configuration files (spec 0007, "Files and API parity"), tier H: what the YAML reader
// produces and the writers consume, independent of the YAML library. Scalars keep their text; the field tables
// (describe.hpp) give them a type.
#include <cstdint>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace lunorbit::config
{

// 1-based line and column in a file; 0: unknown (a tree built in code).
struct Position
{
    std::int32_t line{ 0 };
    std::int32_t column{ 0 };
};

enum class NodeKind : std::uint8_t
{
    Null,
    Scalar,
    Map,
    Seq,
};

struct Entry;

// `entries` has no default member initialiser: Entry is incomplete here, and Clang would instantiate the vector
// for it. Build nodes with the functions below, not with designated initialisers.
// NOLINTBEGIN(readability-redundant-member-init)
struct Node
{
    NodeKind kind{ NodeKind::Null };
    std::string scalar{};         // Scalar: the text
    bool quoted{ false };         // Scalar: a string (written quoted where it would read as anything else)
    std::vector< Entry > entries; // Map, in order
    std::vector< Node > items{};  // Seq
    Position position{};
};

struct Entry
{
    std::string key{};
    Node value{};
    Position position{}; // of the key
};
// NOLINTEND(readability-redundant-member-init)

[[nodiscard]] inline Node node( NodeKind kind, std::string text = {}, bool quoted = false )
{
    Node n;
    n.kind = kind;
    n.scalar = std::move( text );
    n.quoted = quoted;
    return n;
}

// A scalar written as is: a number, true or false.
[[nodiscard]] inline Node plain( std::string text )
{
    return node( NodeKind::Scalar, std::move( text ) );
}

// A string scalar.
[[nodiscard]] inline Node quoted( std::string text )
{
    return node( NodeKind::Scalar, std::move( text ), true );
}

[[nodiscard]] inline Node map()
{
    return node( NodeKind::Map );
}

[[nodiscard]] inline Node seq()
{
    return node( NodeKind::Seq );
}

// Appends key: value to a mapping and returns the value.
inline Node& add( Node& m, std::string key, Node value )
{
    m.entries.push_back( Entry{ .key = std::move( key ), .value = std::move( value ) } );
    return m.entries.back().value;
}

// The entry with this key, or nullptr.
[[nodiscard]] inline const Entry* find( const Node& m, std::string_view key ) noexcept
{
    for ( const Entry& e : m.entries )
    {
        if ( e.key == key )
        {
            return &e;
        }
    }
    return nullptr;
}

[[nodiscard]] constexpr const char* kind_name( NodeKind k ) noexcept
{
    switch ( k )
    {
    case NodeKind::Null:
        return "nothing";
    case NodeKind::Scalar:
        return "a value";
    case NodeKind::Map:
        return "a mapping";
    case NodeKind::Seq:
        return "a sequence";
    }
    return "unknown";
}

} // namespace lunorbit::config
