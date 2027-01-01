// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// JSON Schema (draft 2020-12) generated from the field tables (ADR-0011 item 5; spec 0007, "JSON Schema"),
// tier H. Described types become definitions under $defs, referenced by $ref; variants become oneOf over their
// alternatives, each with its `type` as a const.
#include <format>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

#include "lunorbit/host/config/codec.hpp"
#include "lunorbit/host/config/describe.hpp"
#include "lunorbit/host/config/emit.hpp"
#include "lunorbit/host/config/line.hpp"
#include "lunorbit/host/config/node.hpp"
#include "lunorbit/host/config/scalars.hpp"
#include "lunorbit/host/config/units.hpp"

namespace lunorbit::config
{

struct SchemaContext
{
    Node defs = map();
};

template< class T >
[[nodiscard]] Node schema( SchemaContext& s );

namespace detail::schema_impl
{

// A quantity, an optional one or a list of them (spec 0032 increment 1.3).
template< QuantityMember M >
[[nodiscard]] Node quantities( const Unit& unit )
{
    if constexpr ( std::same_as< M, std::vector< double > > )
    {
        Node a = map();
        add( a, "type", quoted( "array" ) );
        add( a, "items", quantity_schema( unit ) );
        return a;
    }
    else
    {
        return quantity_schema( unit );
    }
}

// A type with a line (one, an optional one, a list): its line's alternative or its long form (spec 0032 section 5.1).
template< class M >
[[nodiscard]] Node lined( SchemaContext& s, const Unit& unit )
{
    if constexpr ( is_optional_v< M > )
    {
        return lined< typename M::value_type >( s, unit );
    }
    else if constexpr ( is_vector_v< M > )
    {
        Node a = map();
        add( a, "type", quoted( "array" ) );
        add( a, "items", lined< typename M::value_type >( s, unit ) );
        return a;
    }
    else
    {
        Node alternatives = seq();
        alternatives.items.push_back( Line< M >::schema( unit ) );
        alternatives.items.push_back( schema< typename Line< M >::long_form >( s ) );
        Node n = map();
        add( n, "anyOf", std::move( alternatives ) );
        return n;
    }
}

// A plain number's (or integer's, or each item's) limits as minimum and maximum, replacing the type's range.
template< class F >
[[nodiscard]] Node bounded( Node n, const F& f )
{
    if ( !f.lower && !f.upper )
    {
        return n;
    }
    Node* target = &n;
    for ( Entry& e : n.entries )
    {
        target = e.key == "items" ? &e.value : target;
    }
    std::erase_if( target->entries, []( const Entry& e ) { return e.key == "minimum" || e.key == "maximum"; } );
    if ( f.lower )
    {
        add( *target, f.lower->exclusive ? "exclusiveMinimum" : "minimum", plain( format_double( f.lower->value ) ) );
    }
    if ( f.upper )
    {
        add( *target, f.upper->exclusive ? "exclusiveMaximum" : "maximum", plain( format_double( f.upper->value ) ) );
    }
    return n;
}

[[nodiscard]] inline Node with_description( Node n, std::string_view doc )
{
    if ( !doc.empty() )
    {
        add( n, "description", quoted( std::string{ doc } ) );
    }
    return n;
}

// " Unit: km or another unit of length." for a field with a unit; a ratio's " A number, or a percentage (80 %).".
[[nodiscard]] inline std::string unit_text( const Unit& unit )
{
    if ( unit.none() )
    {
        return {};
    }
    return unit.dimension == Dimension{} ? std::string{ " A number, or a percentage (80 %)." }
                                         : std::format( " Unit: {} or another unit of {}.", unit.symbol, unit.name );
}

// One field's property: its schema, its description with its limits and its unit, a named list's key's pattern.
template< Described T, class F >
[[nodiscard]] Node property( SchemaContext& s, const F& f )
{
    using M = F::member_type;
    const std::string limits = detail::codec_impl::limits_text( f );
    const std::string doc = limits.empty() ? std::string{ f.doc } : std::format( "{} {}", f.doc, limits );
    Node p;
    if constexpr ( detail::codec_impl::keyable_v< M > )
    {
        if ( f.by_key )
        {
            // A keyed list (Field::keyed): an object from names to the entries' lines or long forms.
            Node names = map();
            add( names, "pattern", quoted( std::string{ name_pattern } ) );
            Node o = map();
            add( o, "type", quoted( "object" ) );
            add( o, "propertyNames", std::move( names ) );
            add( o, "additionalProperties", lined< typename M::value_type >( s, f.unit ) );
            return with_description( std::move( o ), doc + unit_text( f.unit ) );
        }
    }
    if constexpr ( lined_member_v< M > )
    {
        p = with_description( lined< M >( s, f.unit ), doc + unit_text( f.unit ) );
    }
    else if constexpr ( QuantityMember< M > )
    {
        p = f.unit.none() ? with_description( bounded( schema< M >( s ), f ), doc )
                          : with_description( quantities< M >( f.unit ), doc + unit_text( f.unit ) );
    }
    else
    {
        p = with_description( bounded( schema< M >( s ), f ), doc );
    }
    if constexpr ( Named< T > )
    {
        if ( f.key == Describe< T >::key )
        {
            add( p, "pattern", quoted( std::string{ name_pattern } ) );
        }
    }
    return p;
}

// The object schema of T's fields; with a tag, the `type` property comes first.
template< Described T >
[[nodiscard]] Node object(
    SchemaContext& s, std::string_view tag = {}, std::string_view extra_key = {}, Node extra = {} )
{
    Node o = map();
    add( o, "type", quoted( "object" ) );
    add( o, "description", quoted( std::string{ Describe< T >::doc } ) );
    Node properties = map();
    Node required = seq();
    if ( !tag.empty() )
    {
        Node t = map();
        add( t, "const", quoted( std::string{ tag } ) );
        add( properties, "type", std::move( t ) );
        required.items.push_back( quoted( "type" ) );
    }
    if ( !extra_key.empty() )
    {
        add( properties, std::string{ extra_key }, std::move( extra ) );
        required.items.push_back( quoted( std::string{ extra_key } ) );
    }
    for_each_field< T >(
        [&]( const auto& f )
        {
            using M = std::remove_cvref_t< decltype( f ) >::member_type;
            add( properties, std::string{ f.key }, property< T >( s, f ) );
            if ( !f.omittable && !f.nan_absent && !is_optional_v< M > )
            {
                required.items.push_back( quoted( std::string{ f.key } ) );
            }
        } );
    add( o, "properties", std::move( properties ) );
    add( o, "required", std::move( required ) );
    add( o, "additionalProperties", plain( "false" ) );
    return o;
}

[[nodiscard]] inline Node reference( std::string_view name )
{
    Node r = map();
    add( r, "$ref", quoted( std::format( "#/$defs/{}", name ) ) );
    return r;
}

// Adds T's definition once and refers to it.
template< Described T >
[[nodiscard]] Node define( SchemaContext& s, std::string_view tag = {} )
{
    if ( find( s.defs, Describe< T >::name ) == nullptr )
    {
        Node o = object< T >( s, tag );
        add( s.defs, std::string{ Describe< T >::name }, std::move( o ) );
    }
    return reference( Describe< T >::name );
}

template< class... A >
[[nodiscard]] Node one_of( SchemaContext& s, std::type_identity< std::variant< A... > > /*type*/ )
{
    Node o = map();
    Node alternatives = seq();
    const auto alternative = [&]< class X >( std::type_identity< X > )
    {
        if constexpr ( by_tag_alone< X >() )
        {
            // Its type alone (spec 0032 section 1.4).
            Node alone = map();
            add( alone, "const", quoted( std::string{ Describe< X >::tag } ) );
            add( alone, "description",
                 quoted( std::format( "A {} by its type alone, its fields left out.", Describe< X >::name ) ) );
            alternatives.items.push_back( std::move( alone ) );
        }
        alternatives.items.push_back( define< X >( s, Describe< X >::tag ) );
    };
    ( alternative( std::type_identity< A >{} ), ... );
    add( o, "oneOf", std::move( alternatives ) );
    return o;
}

} // namespace detail::schema_impl

template< class T >
[[nodiscard]] Node schema( SchemaContext& s )
{
    if constexpr ( is_optional_v< T > )
    {
        return schema< typename T::value_type >( s );
    }
    else if constexpr ( is_vector_v< T > )
    {
        using V = T::value_type;
        Node a = map();
        add( a, "type", quoted( "array" ) );
        Node items = schema< V >( s );
        if constexpr ( Named< V > )
        {
            if constexpr ( by_name_alone< V >() )
            {
                Node alone = map();
                add( alone, "type", quoted( "string" ) );
                add( alone, "pattern", quoted( std::string{ name_pattern } ) );
                add( alone, "description",
                     quoted(
                         std::format(
                             "A {} by its name alone, its other fields at their defaults.", Describe< V >::name ) ) );
                Node either = seq();
                either.items.push_back( std::move( alone ) );
                either.items.push_back( std::move( items ) );
                items = map();
                add( items, "anyOf", std::move( either ) );
            }
        }
        add( a, "items", std::move( items ) );
        return a;
    }
    else if constexpr ( is_variant_v< T > )
    {
        return detail::schema_impl::one_of( s, std::type_identity< T >{} );
    }
    else if constexpr ( FixedMatrix< T > )
    {
        // Spec 0032 section 6.7: a sequence of numbers, or of rows of numbers, each of its length.
        const auto array = []( Node items, int count )
        {
            Node a = map();
            add( a, "type", quoted( "array" ) );
            add( a, "items", std::move( items ) );
            add( a, "minItems", plain( std::format( "{}", count ) ) );
            add( a, "maxItems", plain( std::format( "{}", count ) ) );
            return a;
        };
        Node number = map();
        add( number, "type", quoted( "number" ) );
        if constexpr ( T::ColsAtCompileTime == 1 )
        {
            return array( std::move( number ), T::RowsAtCompileTime );
        }
        else
        {
            return array( array( std::move( number ), T::ColsAtCompileTime ), T::RowsAtCompileTime );
        }
    }
    else if constexpr ( Lined< T > )
    {
        return detail::schema_impl::lined< T >( s, Unit{} );
    }
    else if constexpr ( Described< T > )
    {
        return detail::schema_impl::define< T >( s );
    }
    else
    {
        return Scalar< T >::schema();
    }
}

namespace detail::schema_impl
{

// A document's `kind` (spec 0032 increment 1.8) after its `schema_version`: required in the new kinds.
template< Kinded T >
void add_kind( Node& body )
{
    Node kind = map();
    add( kind, "const", quoted( std::string{ Describe< T >::kind } ) );
    add( kind, "description",
         quoted( kind_required< T >() ? "The document's kind." : "The document's kind; may be left out." ) );
    for ( Entry& e : body.entries )
    {
        if ( e.key == "required" && kind_required< T >() )
        {
            e.value.items.insert( e.value.items.begin() + 1, quoted( "kind" ) );
        }
    }
    for ( Entry& e : body.entries )
    {
        if ( e.key == "properties" )
        {
            e.value.entries.insert( e.value.entries.begin() + 1, Entry{ .key = "kind", .value = std::move( kind ) } );
            return;
        }
    }
}

} // namespace detail::schema_impl

// The schema of a document of T (write_document / read_document) as JSON text.
template< Described T >
[[nodiscard]] std::string document_schema( std::string_view title, int schema_version )
{
    SchemaContext s;
    Node version = map();
    add( version, "const", plain( std::format( "{}", schema_version ) ) );
    add( version, "description", quoted( "Version of the file format." ) );
    Node body = detail::schema_impl::object< T >( s, {}, "schema_version", std::move( version ) );
    if constexpr ( Kinded< T > )
    {
        detail::schema_impl::add_kind< T >( body );
    }
    Node root = map();
    add( root, "$schema", quoted( "https://json-schema.org/draft/2020-12/schema" ) );
    add( root, "title", quoted( std::string{ title } ) );
    for ( Entry& e : body.entries )
    {
        root.entries.push_back( std::move( e ) );
    }
    add( root, "$defs", std::move( s.defs ) );
    return emit_json( root );
}

} // namespace lunorbit::config
