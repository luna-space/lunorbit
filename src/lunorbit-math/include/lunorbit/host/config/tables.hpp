// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// The field tables as data (spec 0032 section 8.1, increment 5.1), tier H: a type's table and the table of every
// type it reaches, as a document tree that JSON and Python's dictionaries carry as they are, for the type stubs, the
// reference pages and the forms made from them.
//
//   root: Universe
//   types:
//     Universe:
//       doc: ...
//       kind: universe
//       fields:
//         - key: bodies
//           doc: ...
//           type: named_list
//           of: Body
//           required: false
//
// A field's `type`: number, integer, boolean, text, path, quantity (unit, dimension, units), ratio, choice
// (choices), epoch (scale), adjustable (value: its value's entries), line (what, of: its long form), reference (of),
// object (of), variant (alternatives: tag, of, alone), list (of a described type, or item: an item's entries),
// named_list (of), keyed_list (item), vector (rows) and matrix (rows, columns). A value type of another kind says its
// entries by its Scalar's `table( Node& )`.
#pragma once

#include <cmath>
#include <cstddef>
#include <filesystem>
#include <format>
#include <optional>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

#include "lunorbit/host/config/adjustable.hpp"
#include "lunorbit/host/config/codec.hpp"
#include "lunorbit/host/config/describe.hpp"
#include "lunorbit/host/config/line.hpp"
#include "lunorbit/host/config/names.hpp"
#include "lunorbit/host/config/node.hpp"
#include "lunorbit/host/config/scalars.hpp"
#include "lunorbit/host/config/units.hpp"

namespace lunorbit::config
{

// The types defined so far, by their tables' names.
struct TablesContext
{
    Node types = map();
};

template< class T >
void type_entries( TablesContext& c, Node& n, const Unit& unit );

template< Described T >
std::string_view define_table( TablesContext& c );

namespace detail::tables_impl
{

template< class T >
inline constexpr bool is_adjustable_v = false;
template< class V >
inline constexpr bool is_adjustable_v< Adjustable< V > > = true;

template< class T >
inline constexpr bool always_false_v = false;

[[nodiscard]] inline Node text( std::string_view s )
{
    return quoted( std::string{ s } );
}

[[nodiscard]] inline Node flag( bool b )
{
    return plain( b ? "true" : "false" );
}

[[nodiscard]] inline Node limit( const Limit& l )
{
    Node n = map();
    add( n, "value", plain( std::format( "{}", l.value ) ) );
    add( n, "exclusive", flag( l.exclusive ) );
    return n;
}

// A number's entries by its field's unit: a plain number, a ratio, or a quantity with its unit and the usual ones.
inline void number( Node& n, const Unit& unit )
{
    if ( unit.none() )
    {
        add( n, "type", text( "number" ) );
        return;
    }
    if ( unit.name == units::ratio.name )
    {
        add( n, "type", text( "ratio" ) );
        return;
    }
    add( n, "type", text( "quantity" ) );
    add( n, "unit", text( unit.symbol ) );
    add( n, "dimension", text( unit.name ) );
    Node usual = seq();
    for ( const std::string_view s : units::usual( unit ) )
    {
        usual.items.push_back( text( s ) );
    }
    add( n, "units", std::move( usual ) );
}

// A number's or a fixed matrix's unit entries, without its type.
inline void unit_entries( Node& n, const Unit& unit )
{
    if ( unit.none() || unit.name == units::ratio.name )
    {
        return;
    }
    Node typed = map();
    number( typed, unit );
    for ( Entry& e : typed.entries )
    {
        if ( e.key != "type" )
        {
            add( n, e.key, std::move( e.value ) );
        }
    }
}

template< class... A >
void alternatives( TablesContext& c, Node& n, std::type_identity< std::variant< A... > > /*type*/ )
{
    add( n, "type", text( "variant" ) );
    Node list = seq();
    const auto alternative = [&]< class X >( std::type_identity< X > )
    {
        Node a = map();
        add( a, "tag", text( Describe< X >::tag ) );
        add( a, "of", text( define_table< X >( c ) ) );
        add( a, "alone", flag( by_tag_alone< X >() ) );
        list.items.push_back( std::move( a ) );
    };
    ( alternative( std::type_identity< A >{} ), ... );
    add( n, "alternatives", std::move( list ) );
}

// A list's entries: a described type's entries by `of`, anything else's in an `item` (a type with a line too: its
// entries are its line or its long form).
template< class V >
void list_entries( TablesContext& c, Node& n, std::string_view type, const Unit& unit )
{
    add( n, "type", text( type ) );
    if constexpr ( Described< V > && !Lined< V > )
    {
        add( n, "of", text( define_table< V >( c ) ) );
    }
    else
    {
        Node item = map();
        type_entries< V >( c, item, unit );
        add( n, "item", std::move( item ) );
    }
}

// Whether a default is shown: not an absent value, an empty list, text or reference, or a NaN that marks absence.
template< class M >
[[nodiscard]] bool shown( const M& x )
{
    if constexpr ( is_optional_v< M > )
    {
        return x.has_value();
    }
    else if constexpr ( is_vector_v< M > || std::same_as< M, std::string > || std::same_as< M, std::filesystem::path > )
    {
        return !x.empty();
    }
    else if constexpr ( std::same_as< M, double > )
    {
        return !std::isnan( x );
    }
    else if constexpr ( is_ref_v< M > )
    {
        return !x.name.empty();
    }
    else
    {
        return true;
    }
}

// A field's default as the writer writes it, where it has one to show (`shown`); a section has none, its fields have
// theirs.
template< class F, class M >
[[nodiscard]] std::optional< Node > default_of( const F& f, const M& x )
{
    if constexpr ( Described< M > )
    {
        return std::nullopt;
    }
    else
    {
        if ( !shown( x ) )
        {
            return std::nullopt;
        }
        if constexpr ( lined_member_v< M > )
        {
            return codec_impl::write_lined_member( x, f.unit );
        }
        else if constexpr ( QuantityMember< M > )
        {
            if ( !f.unit.none() )
            {
                return codec_impl::write_quantities( x, f.unit );
            }
        }
        return write( x );
    }
}

// One field's entry: its key, doc, type and the rest, whether it is required, its limits and its default.
template< Described T, class F >
[[nodiscard]] Node field_entry( TablesContext& c, const F& f, const T& defaults )
{
    using M = F::member_type;
    Node n = map();
    add( n, "key", text( f.key ) );
    add( n, "doc", text( f.doc ) );
    if constexpr ( codec_impl::keyable_v< M > )
    {
        if ( f.by_key )
        {
            list_entries< typename M::value_type >( c, n, "keyed_list", f.unit );
        }
        else
        {
            type_entries< M >( c, n, f.unit );
        }
    }
    else
    {
        type_entries< M >( c, n, f.unit );
    }
    add( n, "required", flag( !may_be_left_out( f ) ) );
    if ( f.nan_absent )
    {
        add( n, "absent", text( "nan" ) );
    }
    if ( f.lower )
    {
        add( n, "lower", limit( *f.lower ) );
    }
    if ( f.upper )
    {
        add( n, "upper", limit( *f.upper ) );
    }
    if ( may_be_left_out( f ) && !f.nan_absent )
    {
        if ( auto d = default_of( f, defaults.*( f.member ) ) )
        {
            add( n, "default", std::move( *d ) );
        }
    }
    return n;
}

} // namespace detail::tables_impl

// T's entries in a field's or an item's node: its type and what goes with it.
template< class T >
void type_entries( TablesContext& c, Node& n, const Unit& unit )
{
    namespace impl = detail::tables_impl;
    if constexpr ( is_optional_v< T > )
    {
        type_entries< typename T::value_type >( c, n, unit );
    }
    else if constexpr ( is_vector_v< T > )
    {
        using V = T::value_type;
        if constexpr ( Named< V > )
        {
            impl::list_entries< V >( c, n, "named_list", unit );
        }
        else
        {
            impl::list_entries< V >( c, n, "list", unit );
        }
    }
    else if constexpr ( is_variant_v< T > )
    {
        impl::alternatives( c, n, std::type_identity< T >{} );
    }
    else if constexpr ( FixedMatrix< T > )
    {
        add( n, "type", impl::text( T::ColsAtCompileTime == 1 ? "vector" : "matrix" ) );
        add( n, "rows", plain( std::format( "{}", static_cast< int >( T::RowsAtCompileTime ) ) ) );
        if constexpr ( T::ColsAtCompileTime != 1 )
        {
            add( n, "columns", plain( std::format( "{}", static_cast< int >( T::ColsAtCompileTime ) ) ) );
        }
        impl::unit_entries( n, unit );
    }
    else if constexpr ( impl::is_adjustable_v< T > )
    {
        add( n, "type", impl::text( "adjustable" ) );
        Node value = map();
        type_entries< decltype( T::value ) >( c, value, unit );
        add( n, "value", std::move( value ) );
    }
    else if constexpr ( Lined< T > )
    {
        add( n, "type", impl::text( "line" ) );
        add( n, "what", impl::text( Line< T >::what ) );
        add( n, "of", impl::text( define_table< typename Line< T >::long_form >( c ) ) );
    }
    else if constexpr ( Described< T > )
    {
        add( n, "type", impl::text( "object" ) );
        add( n, "of", impl::text( define_table< T >( c ) ) );
    }
    else if constexpr ( std::same_as< T, double > )
    {
        impl::number( n, unit );
    }
    else if constexpr ( std::same_as< T, bool > )
    {
        add( n, "type", impl::text( "boolean" ) );
    }
    else if constexpr ( std::integral< T > )
    {
        add( n, "type", impl::text( "integer" ) );
    }
    else if constexpr ( std::same_as< T, std::string > )
    {
        add( n, "type", impl::text( "text" ) );
    }
    else if constexpr ( std::same_as< T, std::filesystem::path > )
    {
        add( n, "type", impl::text( "path" ) );
    }
    else if constexpr ( Chosen< T > )
    {
        add( n, "type", impl::text( "choice" ) );
        Node names = seq();
        for ( const Choice< T >& choice : Choices< T >::names )
        {
            names.items.push_back( impl::text( choice.name ) );
        }
        add( n, "choices", std::move( names ) );
    }
    else if constexpr ( is_ref_v< T > )
    {
        add( n, "type", impl::text( "reference" ) );
        add( n, "of", impl::text( Describe< typename T::target_type >::name ) );
    }
    else if constexpr ( requires( Node& m ) { Scalar< T >::table( m ); } )
    {
        Scalar< T >::table( n );
    }
    else
    {
        static_assert(
            impl::always_false_v< T >, "a value type without a table form: give its Scalar a table( Node& )" );
    }
}

// Adds T's table once, by its name, and gives the name.
template< Described T >
std::string_view define_table( TablesContext& c )
{
    namespace impl = detail::tables_impl;
    const std::string_view name = Describe< T >::name;
    if ( find( c.types, name ) != nullptr )
    {
        return name;
    }
    // Its place first: a type that reaches itself finds it there. Its index stays valid as other types are added.
    const std::size_t at = c.types.entries.size();
    add( c.types, std::string{ name }, map() );
    Node t = map();
    add( t, "doc", impl::text( Describe< T >::doc ) );
    if constexpr ( Kinded< T > )
    {
        add( t, "kind", impl::text( Describe< T >::kind ) );
    }
    if constexpr ( Named< T > )
    {
        add( t, "key", impl::text( Describe< T >::key ) );
    }
    if constexpr ( Tagged< T > )
    {
        add( t, "tag", impl::text( Describe< T >::tag ) );
    }
    const T defaults{};
    Node fields = seq();
    for_each_field< T >( [&]( const auto& f ) { fields.items.push_back( impl::field_entry< T >( c, f, defaults ) ); } );
    add( t, "fields", std::move( fields ) );
    c.types.entries[at].value = std::move( t );
    return name;
}

// The table document of T (spec 0032 section 8.1): its root and every type it reaches.
template< Described T >
[[nodiscard]] Node tables()
{
    TablesContext c;
    const std::string_view root = define_table< T >( c );
    Node d = map();
    add( d, "root", quoted( std::string{ root } ) );
    add( d, "types", std::move( c.types ) );
    return d;
}

} // namespace lunorbit::config
