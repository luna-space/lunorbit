// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Names in configuration files (spec 0032 section 3.1), tier H: named lists, whose entries a name identifies, and
// references to their entries.
#include <algorithm>
#include <concepts>
#include <expected>
#include <format>
#include <string>
#include <string_view>

#include "lunorbit/host/config/describe.hpp"
#include "lunorbit/host/config/node.hpp"
#include "lunorbit/host/config/scalars.hpp"

namespace lunorbit::config
{

// A table may name its key field (spec 0032 increment 1.6): `static constexpr std::string_view key = "name";` in
// Describe< T >. A list of T is then a named list: each entry's name is a name and unique in the list, an entry's
// address carries its name in place of its index ("bodies.Moon.gm"), and an entry whose other fields may all be
// left out is written as its name alone ("- Moon").
template< class T >
concept Named = Described< T > && requires {
    { Describe< T >::key } -> std::convertible_to< std::string_view >;
};

// A name: letters, digits, '_' and '-', starting with a letter (so that addresses can join names with '.').
[[nodiscard]] constexpr bool is_name( std::string_view s ) noexcept
{
    const auto letter = []( char ch ) { return ( ch >= 'a' && ch <= 'z' ) || ( ch >= 'A' && ch <= 'Z' ); };
    const auto allowed = [&]( char ch )
    { return letter( ch ) || ( ch >= '0' && ch <= '9' ) || ch == '_' || ch == '-'; };
    return !s.empty() && letter( s.front() ) && std::ranges::all_of( s, allowed );
}

inline constexpr std::string_view name_pattern = "^[A-Za-z][A-Za-z0-9_-]*$";
inline constexpr std::string_view name_rule = "letters, digits, '_' and '-', starting with a letter";

// A reference to an entry of a named list of T (spec 0032 increment 1.7): its name. The reader records it and, after
// the document is read, finds it among the entries of the lists of T read in the same context (read_document,
// resolve_references); T needs only be complete where a reference is read or written.
template< class T >
struct Ref
{
    using target_type = T;

    std::string name{}; // NOLINT(readability-redundant-member-init)

    friend bool operator==( const Ref&, const Ref& ) = default;
};

template< class T >
inline constexpr bool is_ref_v = false;
template< class T >
inline constexpr bool is_ref_v< Ref< T > > = true;

template< class T >
struct Scalar< Ref< T > >
{
    static_assert( Named< T >, "a reference names an entry of a named list: T's table needs its key" );

    static constexpr bool text = true;
    static constexpr std::string_view what = "a name";
    static std::expected< Ref< T >, std::string > read( std::string_view s )
    {
        if ( !is_name( s ) )
        {
            return std::unexpected{ std::format( "'{}' is not a name: {}", s, name_rule ) };
        }
        return Ref< T >{ .name = std::string{ s } };
    }
    static Node write( const Ref< T >& v ) { return quoted( v.name ); }
    static Node schema()
    {
        Node n = detail::scalar_impl::type_schema( "string" );
        add( n, "pattern", quoted( std::string{ name_pattern } ) );
        return n;
    }
};

} // namespace lunorbit::config
