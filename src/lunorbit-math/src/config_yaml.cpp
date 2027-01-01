// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// The YAML reader of lunorbit::config on rapidyaml (spec 0007, "YAML library"). The only file that sees rapidyaml
// types (ADR-0020 item 7); rapidyaml reports errors as exceptions (RYML_DEFAULT_CALLBACK_USES_EXCEPTIONS), which
// end here.
#include <cstddef>
#include <cstdint>
#include <exception>
#include <expected>
#include <filesystem>
#include <format>
#include <fstream>
#include <iterator>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "lunorbit/host/config/node.hpp"
#include "lunorbit/host/config/yaml.hpp"
#include "lunorbit/host/config/yaml_style.hpp"
#include "lunorbit/host/error.hpp"

#ifndef RYML_SINGLE_HEADER_AMALGAMATED_HPP_
#include <rapidyaml.hpp>
#endif

namespace lunorbit::config
{

namespace
{

constexpr std::string_view component = "config.yaml";

[[nodiscard]] std::string_view view( ryml::csubstr s ) noexcept
{
    return s.str == nullptr ? std::string_view{} : std::string_view{ s.str, s.len };
}

// rapidyaml counts the lines and columns of nodes from 0 (`first` = 1), and of parse errors from 1 (`first` = 0).
[[nodiscard]] Position position( const ryml::Location& at, std::size_t first = 1 ) noexcept
{
    if ( at.line == ryml::npos )
    {
        return {};
    }
    return Position{ .line = static_cast< std::int32_t >( at.line + first ),
                     .column = static_cast< std::int32_t >( at.col == ryml::npos ? 1 : at.col + first ) };
}

[[nodiscard]] std::string source( std::string_view file, const Position& at )
{
    if ( at.line == 0 )
    {
        return std::string{ file };
    }
    return file.empty() ? std::format( "{}:{}", at.line, at.column )
                        : std::format( "{}:{}:{}", file, at.line, at.column );
}

// rapidyaml's errors, thrown by the callbacks below (which must not return) and caught in parse_yaml, without
// rapidyaml's default printing to stderr.
struct Failure : std::exception
{
    Failure( std::string m, Position p )
        : message( std::move( m ) )
        , at( p )
    {
    }
    [[nodiscard]] const char* what() const noexcept override { return message.c_str(); }
    std::string message;
    Position at;
};

[[noreturn]] void fail_basic( ryml::csubstr message, const ryml::ErrorDataBasic& /*data*/, void* /*user*/ )
{
    throw Failure{ std::string{ view( message ) }, Position{} };
}

[[noreturn]] void fail_parse( ryml::csubstr message, const ryml::ErrorDataParse& data, void* /*user*/ )
{
    throw Failure{ std::string{ view( message ) }, position( data.ymlloc, 0 ) };
}

[[noreturn]] void fail_visit( ryml::csubstr message, const ryml::ErrorDataVisit& /*data*/, void* /*user*/ )
{
    throw Failure{ std::string{ view( message ) }, Position{} };
}

[[nodiscard]] ryml::Callbacks callbacks() noexcept
{
    ryml::Callbacks cb;
    cb.set_error_basic( &fail_basic ).set_error_parse( &fail_parse ).set_error_visit( &fail_visit );
    return cb;
}

class Converter
{
public:
    Converter( const ryml::Tree& tree, const ryml::Parser& parser, std::string_view file ) noexcept
        : tree_( &tree )
        , parser_( &parser )
        , file_( file )
    {
    }

    // Recursive over the tree, at most max_depth levels deep (so that a crafted file cannot exhaust the stack).
    // NOLINTNEXTLINE(misc-no-recursion)
    [[nodiscard]] std::expected< Node, Error > convert( ryml::id_type id, std::size_t depth = 0 ) const
    {
        const ryml::Tree& tree = *tree_;
        Node n;
        n.position = node_position( id );
        if ( depth > max_depth )
        {
            return std::unexpected{ error( n.position, std::format( "nested deeper than {} levels", max_depth ) ) };
        }
        if ( tree.has_val_anchor( id ) || tree.has_key_anchor( id ) || tree.is_val_ref( id ) || tree.is_key_ref( id ) ||
             tree.has_val_tag( id ) || tree.has_key_tag( id ) )
        {
            return std::unexpected{ error( n.position, "anchors, aliases and tags are not supported" ) };
        }
        if ( tree.is_map( id ) )
        {
            n.kind = NodeKind::Map;
            for ( ryml::id_type child = tree.first_child( id ); child != ryml::NONE;
                  child = tree.next_sibling( child ) )
            {
                auto value = convert( child, depth + 1 );
                if ( !value )
                {
                    return value;
                }
                n.entries.push_back(
                    Entry{ .key = std::string{ view( tree.key( child ) ) },
                           .value = std::move( *value ),
                           .position = text_position( tree.key( child ), child ) } );
            }
            return n;
        }
        if ( tree.is_seq( id ) )
        {
            n.kind = NodeKind::Seq;
            for ( ryml::id_type child = tree.first_child( id ); child != ryml::NONE;
                  child = tree.next_sibling( child ) )
            {
                auto item = convert( child, depth + 1 );
                if ( !item )
                {
                    return item;
                }
                n.items.push_back( std::move( *item ) );
            }
            return n;
        }
        if ( !tree.has_val( id ) )
        {
            return n;
        }
        const std::string_view text = view( tree.val( id ) );
        n.position = text_position( tree.val( id ), id );
        n.quoted = tree.is_val_quoted( id );
        const bool null =
            !n.quoted && ( text.empty() || text == "~" || text == "null" || text == "Null" || text == "NULL" );
        if ( !null )
        {
            n.kind = NodeKind::Scalar;
            n.scalar = std::string{ text };
        }
        return n;
    }

    // The positions of the flow-style containers at and below id, in document order.
    // NOLINTNEXTLINE(misc-no-recursion)
    void flows( ryml::id_type id, std::vector< Position >& out, std::size_t depth = 0 ) const
    {
        const ryml::Tree& tree = *tree_;
        if ( depth > max_depth || !tree.is_container( id ) )
        {
            return;
        }
        if ( tree.type( id ).is_flow() )
        {
            out.push_back( node_position( id ) );
        }
        for ( ryml::id_type child = tree.first_child( id ); child != ryml::NONE; child = tree.next_sibling( child ) )
        {
            flows( child, out, depth + 1 );
        }
    }

private:
    [[nodiscard]] Position node_position( ryml::id_type id ) const
    {
        return position( tree_->location( *parser_, id ) );
    }

    // The position of a key or value text, which points into the parsed buffer; the node's otherwise.
    [[nodiscard]] Position text_position( ryml::csubstr text, ryml::id_type id ) const
    {
        if ( text.str == nullptr || text.len == 0 )
        {
            return node_position( id );
        }
        const Position p = position( parser_->val_location( text.str ) );
        return p.line == 0 ? node_position( id ) : p;
    }

    [[nodiscard]] Error error( const Position& at, std::string message ) const
    {
        return Error{ .component = std::string{ component },
                      .message = std::move( message ),
                      .source = source( file_, at ) };
    }

    static constexpr std::size_t max_depth = 64;
    const ryml::Tree* tree_;
    const ryml::Parser* parser_;
    std::string_view file_;
};

} // namespace

std::expected< Node, Error > parse_yaml( std::string_view text, std::string_view file )
{
    try
    {
        ryml::EventHandlerTree handler( callbacks() );
        ryml::Parser parser( &handler, ryml::ParserOptions().locations( true ) );
        const std::string name{ file };
        const ryml::Tree tree =
            ryml::parse_in_arena( &parser, ryml::to_csubstr( name ), ryml::csubstr{ text.data(), text.size() } );
        ryml::id_type root = tree.root_id();
        if ( tree.is_stream( root ) )
        {
            if ( tree.num_children( root ) != 1 )
            {
                return std::unexpected{ Error{
                    .component = std::string{ component },
                    .message = std::format( "expected one YAML document, got {}", tree.num_children( root ) ),
                    .source = std::string{ file } } };
            }
            root = tree.first_child( root );
        }
        return Converter{ tree, parser, file }.convert( root );
    }
    catch ( const Failure& e )
    {
        return std::unexpected{ Error{
            .component = std::string{ component }, .message = e.message, .source = source( file, e.at ) } };
    }
}

std::expected< std::vector< Position >, Error > flow_style( std::string_view text, std::string_view file )
{
    try
    {
        ryml::EventHandlerTree handler( callbacks() );
        ryml::Parser parser( &handler, ryml::ParserOptions().locations( true ) );
        const std::string name{ file };
        const ryml::Tree tree =
            ryml::parse_in_arena( &parser, ryml::to_csubstr( name ), ryml::csubstr{ text.data(), text.size() } );
        std::vector< Position > out;
        Converter{ tree, parser, file }.flows( tree.root_id(), out );
        return out;
    }
    catch ( const Failure& e )
    {
        return std::unexpected{ Error{
            .component = std::string{ component }, .message = e.message, .source = source( file, e.at ) } };
    }
}

std::expected< Node, Error > parse_result( std::string_view text, std::string_view file )
{
    auto tree = parse_yaml( text, file );
    if ( tree )
    {
        for ( Entry& e : tree->entries )
        {
            if ( e.key == "ngfd_version" )
            {
                e.key = "engine_version";
            }
        }
    }
    return tree;
}

std::expected< std::string, Error > read_file( const std::filesystem::path& file )
{
    std::ifstream in( file, std::ios::binary );
    if ( !in )
    {
        return std::unexpected{ Error{ .component = std::string{ component },
                                       .message = std::format( "cannot open '{}'", file.string() ) } };
    }
    return std::string{ std::istreambuf_iterator< char >{ in }, std::istreambuf_iterator< char >{} };
}

} // namespace lunorbit::config
