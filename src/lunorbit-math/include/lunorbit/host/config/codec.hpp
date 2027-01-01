// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Reading, writing and comparing described types (spec 0007, "Files and API parity"), tier H, generated from
// the field tables (describe.hpp):
// - read( node, path, out, context ): strict (unknown, duplicate and missing keys, wrong node kinds), stops at
//   the first error, records the position of every node it reads;
// - write( value ): a document tree; omittable fields equal to their default and empty optionals are left out;
// - same( a, b ): equality with doubles compared bitwise, the round-trip property of ADR-0011 item 9.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <expected>
#include <format>
#include <limits>
#include <map>
#include <optional>
#include <regex>
#include <span>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

#include "lunorbit/host/config/describe.hpp"
#include "lunorbit/host/config/line.hpp"
#include "lunorbit/host/config/names.hpp"
#include "lunorbit/host/config/node.hpp"
#include "lunorbit/host/config/scalars.hpp"
#include "lunorbit/host/config/suggest.hpp"
#include "lunorbit/host/config/units.hpp"
#include "lunorbit/host/error.hpp"

namespace lunorbit::config
{

template< class T >
inline constexpr bool is_optional_v = false;
template< class T >
inline constexpr bool is_optional_v< std::optional< T > > = true;

template< class T >
inline constexpr bool is_vector_v = false;
template< class T, class A >
inline constexpr bool is_vector_v< std::vector< T, A > > = true;

// Eigen's fixed-size matrices of doubles (spec 0032 section 6.7), known by their compile-time sizes: a column
// vector as a sequence of numbers, a matrix as a sequence of rows.
template< class T >
concept FixedMatrix = requires {
    typename T::Scalar;
    T::RowsAtCompileTime;
    T::ColsAtCompileTime;
} && std::same_as< typename T::Scalar, double > && ( T::RowsAtCompileTime > 0 ) && ( T::ColsAtCompileTime > 0 );

// Whether a field may be left out of a file.
template< class F >
[[nodiscard]] constexpr bool may_be_left_out( const F& f ) noexcept
{
    return f.omittable || f.nan_absent || is_optional_v< typename F::member_type >;
}

template< class T >
inline constexpr bool is_variant_v = false;
template< class... A >
inline constexpr bool is_variant_v< std::variant< A... > > = true;

// A member that may carry a unit (spec 0032 increment 1.3): a number, an optional one, a list of them.
template< class M >
concept QuantityMember =
    std::same_as< M, double > || std::same_as< M, std::optional< double > > || std::same_as< M, std::vector< double > >;

// A member that may carry limits (spec 0032 increment 1.2): a number, an optional one, a list of them.
template< class M >
inline constexpr bool limited_number_v = std::is_arithmetic_v< M > && !std::same_as< M, bool >;
template< class M >
inline constexpr bool limitable_v = limited_number_v< M >;
template< class M >
inline constexpr bool limitable_v< std::optional< M > > = limited_number_v< M >;
template< class M, class A >
inline constexpr bool limitable_v< std::vector< M, A > > = limited_number_v< M >;

// Whether an entry of T may be written by its name alone: every other field may be left out.
template< Named T >
[[nodiscard]] consteval bool by_name_alone()
{
    bool alone = true;
    for_each_field< T >( [&]( const auto& f )
                         { alone = alone && ( f.key == Describe< T >::key || may_be_left_out( f ) ); } );
    return alone;
}

// Whether an alternative of a variant may be written by its type alone (spec 0032 section 1.4, revision 14): every
// field may be left out.
template< Tagged T >
[[nodiscard]] consteval bool by_tag_alone()
{
    bool alone = true;
    for_each_field< T >( [&]( const auto& f ) { alone = alone && may_be_left_out( f ); } );
    return alone;
}

// The keys of T that must be given.
template< Described T >
[[nodiscard]] std::string required_keys()
{
    std::string out;
    for_each_field< T >(
        [&]( const auto& f )
        {
            if ( !may_be_left_out( f ) )
            {
                out += std::format( "{}{}", out.empty() ? "" : ", ", f.key );
            }
        } );
    return out;
}

// An entry of a named list read, and a reference read (spec 0032 increment 1.7). `type` identifies the list's
// entry type (type_key).
// NOLINTBEGIN(readability-redundant-member-init)
struct NameRead
{
    const void* type{ nullptr };
    std::string name{};
};

struct ReferenceRead
{
    const void* type{ nullptr };
    std::string_view what{}; // the type's name, for messages
    std::string name{};
    std::string path{};
    Position position{};
};
// NOLINTEND(readability-redundant-member-init)

namespace detail::codec_impl
{
template< class T >
inline constexpr char type_tag = 0;
} // namespace detail::codec_impl

// The identity of a type for the records above: the address of a variable of its own.
template< class T >
[[nodiscard]] constexpr const void* type_key() noexcept
{
    return &detail::codec_impl::type_tag< T >;
}

// The texts of the quantities and the lines read, by address (spec 0032 increment 4.7): a writer writes a value
// unchanged since it was read as it was read, and a changed one in the units it was read in.
using TextsRead = std::map< std::string, std::string, std::less<> >;

// What a read needs besides the tree: the file name for messages, and the positions of the nodes read, by path,
// so that errors found later (by build()) can point into the file.
struct ReadContext
{
    std::string file{}; // NOLINT(readability-redundant-member-init)
    std::string component{ "config" };
    std::vector< std::pair< std::string, Position > > positions{}; // NOLINT(readability-redundant-member-init)
    // Go on after an error, recording every one with its position (spec 0032 increment 1.5): an error stops the
    // reading of its own node and what is under it, nothing else.
    bool collect{ false };
    std::vector< std::pair< Position, Error > > errors{}; // NOLINT(readability-redundant-member-init)
    // The named lists' entries and the references read, for resolve_references (spec 0032 increment 1.7).
    std::vector< NameRead > names{};           // NOLINT(readability-redundant-member-init)
    std::vector< ReferenceRead > references{}; // NOLINT(readability-redundant-member-init)
    TextsRead texts{};                         // NOLINT(readability-redundant-member-init)

    // "file:line:column" ("line:column" without a file); empty for an unknown position.
    [[nodiscard]] std::string source( const Position& at ) const
    {
        if ( at.line == 0 )
        {
            return file;
        }
        return file.empty() ? std::format( "{}:{}", at.line, at.column )
                            : std::format( "{}:{}:{}", file, at.line, at.column );
    }

    [[nodiscard]] Error error( std::string path, const Position& at, std::string message ) const
    {
        return Error{
            .component = component, .message = std::move( message ), .path = std::move( path ), .source = source( at )
        };
    }

    // An error of the reader: recorded when collecting, and the failure of the node being read.
    [[nodiscard]] std::unexpected< Error > fail( std::string path, const Position& at, std::string message )
    {
        Error e = error( std::move( path ), at, std::move( message ) );
        if ( collect )
        {
            errors.emplace_back( at, e );
        }
        return std::unexpected{ std::move( e ) };
    }

    // The position recorded for path, or for the nearest enclosing entry ("dynamics.forces[2].body", then
    // "dynamics.forces[2]", ...).
    [[nodiscard]] Position position( std::string_view path ) const
    {
        while ( true )
        {
            for ( const auto& [p, at] : positions )
            {
                if ( p == path )
                {
                    return at;
                }
            }
            const std::size_t cut = path.find_last_of( ".[" );
            if ( cut == std::string_view::npos )
            {
                return {};
            }
            path = path.substr( 0, cut );
        }
    }

    // An error from a later stage (with a path) located in the file.
    [[nodiscard]] Error locate( Error e ) const
    {
        if ( e.source.empty() && !e.path.empty() )
        {
            e.source = source( position( e.path ) );
        }
        return e;
    }
};

[[nodiscard]] inline std::string join( const std::string& path, std::string_view key )
{
    return path.empty() ? std::string{ key } : std::format( "{}.{}", path, key );
}

template< class T >
[[nodiscard]] std::expected< void, Error > read( const Node& n, const std::string& path, T& out, ReadContext& c );

namespace detail::codec_impl
{

template< class T >
[[nodiscard]] std::expected< void, Error > read_scalar( const Node& n, const std::string& path, T& out, ReadContext& c )
{
    if ( n.kind != NodeKind::Scalar )
    {
        return c.fail( path, n.position, std::format( "expected {}, got {}", Scalar< T >::what, kind_name( n.kind ) ) );
    }
    constexpr bool any = requires { Scalar< T >::any; }; // quoted or not (a long form's LineText)
    if constexpr ( Scalar< T >::text )
    {
        if ( !n.quoted && resolves_as_non_string( n.scalar ) )
        {
            return c.fail(
                path, n.position, std::format( "'{}' does not read as text in YAML; write it in quotes", n.scalar ) );
        }
    }
    else if ( n.quoted && !any )
    {
        return c.fail(
            path, n.position, std::format( "expected {}, got the text \"{}\"", Scalar< T >::what, n.scalar ) );
    }
    else if ( const auto bare = without_sign( n.scalar ); bare && !any )
    {
        return c.fail( path, n.position, std::format( "this value cannot be freed; write '{}'", *bare ) );
    }
    auto v = Scalar< T >::read( n.scalar );
    if ( !v )
    {
        return c.fail( path, n.position, v.error() );
    }
    out = std::move( *v );
    return {};
}

[[nodiscard]] inline std::expected< void, Error > read_quantity(
    const Node& n, const std::string& path, double& out, const Unit& unit, ReadContext& c )
{
    c.positions.emplace_back( path, n.position );
    if ( n.kind != NodeKind::Scalar )
    {
        return c.fail(
            path, n.position, std::format( "expected a {} with a unit, got {}", unit.name, kind_name( n.kind ) ) );
    }
    if ( const auto bare = without_sign( n.scalar ) )
    {
        return c.fail( path, n.position, std::format( "this value cannot be freed; write '{}'", *bare ) );
    }
    const auto v = parse_quantity( n.scalar, unit );
    if ( !v )
    {
        return c.fail( path, n.position, v.error() );
    }
    out = *v;
    c.texts.insert_or_assign( path, n.scalar );
    return {};
}

// A quantity, an optional one or a list of them (spec 0032 increment 1.3).
template< QuantityMember M >
[[nodiscard]] std::expected< void, Error > read_quantities(
    const Node& n, const std::string& path, M& out, const Unit& unit, ReadContext& c )
{
    if constexpr ( std::same_as< M, double > )
    {
        return read_quantity( n, path, out, unit, c );
    }
    else if constexpr ( std::same_as< M, std::optional< double > > )
    {
        double v = 0.0;
        auto r = read_quantity( n, path, v, unit, c );
        if ( r )
        {
            out = v;
        }
        return r;
    }
    else
    {
        c.positions.emplace_back( path, n.position );
        if ( n.kind != NodeKind::Seq )
        {
            return c.fail( path, n.position, std::format( "expected a sequence, got {}", kind_name( n.kind ) ) );
        }
        out.clear();
        std::expected< void, Error > first{};
        for ( std::size_t i = 0; i < n.items.size(); ++i )
        {
            double v = 0.0;
            auto r = read_quantity( n.items[i], std::format( "{}[{}]", path, i ), v, unit, c );
            if ( !r && !c.collect )
            {
                return r;
            }
            first = first ? r : first;
            out.push_back( v );
        }
        return first;
    }
}

// A limit as written in messages and descriptions: in the field's unit.
template< class F >
[[nodiscard]] std::string limit_text( double v, const F& f )
{
    return f.unit.none() ? format_double( v ) : format_quantity( v, f.unit );
}

// "At least 0 km.", "Greater than 0 and at most 1."; empty without limits.
template< class F >
[[nodiscard]] std::string limits_text( const F& f )
{
    std::string out;
    if ( f.lower )
    {
        out = std::format( "{} {}", f.lower->exclusive ? "greater than" : "at least", limit_text( f.lower->value, f ) );
    }
    if ( f.upper )
    {
        out += std::format(
            "{}{} {}", out.empty() ? "" : " and ", f.upper->exclusive ? "less than" : "at most",
            limit_text( f.upper->value, f ) );
    }
    if ( !out.empty() )
    {
        out[0] = static_cast< char >( out[0] - 'a' + 'A' );
        out += ".";
    }
    return out;
}

// One value read from node n against the field's limits (spec 0032 increment 1.2); NaN is refused by any limit.
// `shown`: the value in the message (the scalar in quotes; a line's number in the field's unit).
template< class F >
[[nodiscard]] std::expected< void, Error > check_limit(
    const Node& n, const std::string& path, double x, std::string_view shown, const F& f, ReadContext& c )
{
    if ( f.lower && !( f.lower->exclusive ? x > f.lower->value : x >= f.lower->value ) )
    {
        return c.fail(
            path, n.position,
            std::format(
                "{} must be {} {}", shown, f.lower->exclusive ? "greater than" : "at least",
                limit_text( f.lower->value, f ) ) );
    }
    if ( f.upper && !( f.upper->exclusive ? x < f.upper->value : x <= f.upper->value ) )
    {
        return c.fail(
            path, n.position,
            std::format(
                "{} must be {} {}", shown, f.upper->exclusive ? "less than" : "at most",
                limit_text( f.upper->value, f ) ) );
    }
    return {};
}

// A number, an optional one or each of a list against the field's limits.
template< class M, class F >
[[nodiscard]] std::expected< void, Error > check_limits(
    const Node& n, const std::string& path, const M& v, const F& f, ReadContext& c )
{
    if constexpr ( is_optional_v< M > )
    {
        return v ? check_limits( n, path, *v, f, c ) : std::expected< void, Error >{};
    }
    else if constexpr ( is_vector_v< M > )
    {
        std::expected< void, Error > first{};
        for ( std::size_t i = 0; i < v.size() && i < n.items.size(); ++i )
        {
            auto r = check_limit(
                n.items[i], std::format( "{}[{}]", path, i ), static_cast< double >( v[i] ),
                std::format( "'{}'", n.items[i].scalar ), f, c );
            if ( !r && !c.collect )
            {
                return r;
            }
            first = first ? r : first;
        }
        return first;
    }
    else
    {
        return check_limit( n, path, static_cast< double >( v ), std::format( "'{}'", n.scalar ), f, c );
    }
}

template< Described T >
[[nodiscard]] std::vector< std::string_view > keys()
{
    std::vector< std::string_view > out;
    for_each_field< T >( [&]( const auto& f ) { out.push_back( f.key ); } );
    return out;
}

template< Described T >
[[nodiscard]] std::string key_list()
{
    std::string out;
    for_each_field< T >( [&]( const auto& f ) { out += std::format( "{}{}", out.empty() ? "" : ", ", f.key ); } );
    return out;
}

// The mapping's keys: each one T's or one of the enclosing level's `extra` ("type" of a variant, "schema_version"
// and "kind" of a document), and none twice. `taken_for` gains the keys that unknown ones were taken for ("did you
// mean"), which are then not reported missing as well.
template< Described T >
[[nodiscard]] std::expected< void, Error > check_keys(
    const Node& n, const std::string& path, ReadContext& c, std::span< const std::string_view > extra,
    std::vector< std::string >& taken_for )
{
    std::expected< void, Error > first{};
    for ( std::size_t i = 0; i < n.entries.size(); ++i )
    {
        const Entry& e = n.entries[i];
        bool duplicate = false;
        for ( std::size_t j = 0; j < i; ++j )
        {
            duplicate = duplicate || n.entries[j].key == e.key;
        }
        bool known = std::ranges::find( extra, e.key ) != extra.end();
        for_each_field< T >( [&]( const auto& f ) { known = known || f.key == e.key; } );
        if ( !duplicate && known )
        {
            continue;
        }
        auto near = duplicate ? std::nullopt : nearest( e.key, keys< T >() );
        const std::unexpected< Error > r =
            duplicate ? c.fail( join( path, e.key ), e.position, std::format( "duplicate key '{}'", e.key ) )
                      : c.fail(
                            join( path, e.key ), e.position,
                            std::format(
                                "unknown key '{}' (expected: {}){}", e.key, key_list< T >(),
                                near ? std::format( "; did you mean '{}'?", *near ) : std::string{} ) );
        if ( !c.collect )
        {
            return r;
        }
        first = first ? std::expected< void, Error >{ r } : first;
        if ( near )
        {
            taken_for.push_back( std::move( *near ) );
        }
    }
    return first;
}

// A type with a line (spec 0032 section 5.1): a scalar is its line, a mapping its long form.
template< Lined T >
[[nodiscard]] std::expected< void, Error > read_lined(
    const Node& n, const std::string& path, T& out, const Unit& unit, ReadContext& c )
{
    using L = Line< T >;
    if ( n.kind == NodeKind::Scalar )
    {
        auto v = L::read( n.scalar, unit );
        if ( !v )
        {
            // A quoted scalar's position is its first character inside the quotes, where its offsets count from.
            const auto offset = static_cast< std::int32_t >( v.error().offset );
            return c.fail(
                path, Position{ .line = n.position.line, .column = n.position.column + offset }, v.error().message );
        }
        out = std::move( *v );
        c.texts.insert_or_assign( path, n.scalar );
        return {};
    }
    if ( n.kind == NodeKind::Map )
    {
        typename L::long_form l{};
        auto r = read( n, path, l, c );
        if ( !r )
        {
            return r;
        }
        auto v = L::from_long( l, unit );
        if ( !v )
        {
            const std::string at = v.error().key.empty() ? path : join( path, v.error().key );
            return c.fail( at, c.position( at ), v.error().message );
        }
        out = std::move( *v );
        return {};
    }
    if constexpr ( requires { L::nothing; } )
    {
        if ( n.kind == NodeKind::Null )
        {
            return c.fail( path, n.position, std::string{ L::nothing } );
        }
    }
    return c.fail(
        path, n.position, std::format( "expected {}: its line or its mapping, got {}", L::what, kind_name( n.kind ) ) );
}

// A member that holds a type with a line (one, an optional one, a list), in the field's unit and against its limits.
template< class M, class F >
[[nodiscard]] std::expected< void, Error > read_lined_member(
    const Node& n, const std::string& path, M& out, const F& f, ReadContext& c )
{
    c.positions.emplace_back( path, n.position );
    if constexpr ( is_optional_v< M > )
    {
        typename M::value_type v{};
        auto r = read_lined_member( n, path, v, f, c );
        if ( r )
        {
            out = std::move( v );
        }
        return r;
    }
    else if constexpr ( is_vector_v< M > )
    {
        if ( n.kind != NodeKind::Seq )
        {
            return c.fail( path, n.position, std::format( "expected a sequence, got {}", kind_name( n.kind ) ) );
        }
        out.clear();
        std::expected< void, Error > first{};
        for ( std::size_t i = 0; i < n.items.size(); ++i )
        {
            typename M::value_type v{};
            auto r = read_lined_member( n.items[i], std::format( "{}[{}]", path, i ), v, f, c );
            first = first ? r : first;
            if ( !r && !c.collect )
            {
                return first;
            }
            out.push_back( std::move( v ) );
        }
        return first;
    }
    else
    {
        auto r = read_lined( n, path, out, f.unit, c );
        if constexpr ( requires { Line< M >::values( out ); } )
        {
            for ( const double x : Line< M >::values( out ) )
            {
                r = r ? check_limit( n, path, x, limit_text( x, f ), f, c ) : r;
            }
        }
        return r;
    }
}

// A keyed list's member (Field::keyed): a list of a named type with a line.
template< class M >
inline constexpr bool keyable_v = false;
template< class V, class A >
    requires Named< V > && Lined< V >
inline constexpr bool keyable_v< std::vector< V, A > > = true;

// A named entry's name, its key field's value; and set.
template< Named T >
[[nodiscard]] std::string name_of( const T& v )
{
    std::string out;
    for_each_field< T >(
        [&]( const auto& f )
        {
            if constexpr ( std::same_as< typename std::remove_cvref_t< decltype( f ) >::member_type, std::string > )
            {
                if ( f.key == Describe< T >::key )
                {
                    out = v.*( f.member );
                }
            }
        } );
    return out;
}

template< Named T >
void set_name( T& v, const std::string& name )
{
    for_each_field< T >(
        [&]( const auto& f )
        {
            if constexpr ( std::same_as< typename std::remove_cvref_t< decltype( f ) >::member_type, std::string > )
            {
                if ( f.key == Describe< T >::key )
                {
                    v.*( f.member ) = name;
                }
            }
        } );
}

// A keyed list (spec 0032 section 7.5): a mapping from each entry's name to the entry, its line or its long form
// without the name; the names checked and recorded as a named list's, each entry addressed by its name.
template< class M, class F >
[[nodiscard]] std::expected< void, Error > read_keyed(
    const Node& n, const std::string& path, M& out, const F& f, ReadContext& c )
{
    using T = M::value_type;
    c.positions.emplace_back( path, n.position );
    out.clear();
    if ( n.kind != NodeKind::Map )
    {
        return c.fail(
            path, n.position,
            std::format( "expected a mapping from names to {}s, got {}", Describe< T >::name, kind_name( n.kind ) ) );
    }
    std::expected< void, Error > first{};
    for ( std::size_t i = 0; i < n.entries.size(); ++i )
    {
        const Entry& e = n.entries[i];
        const std::string at = join( path, e.key );
        std::expected< void, Error > r{};
        T v{};
        const auto before = std::ranges::find(
            n.entries.begin(), n.entries.begin() + static_cast< std::ptrdiff_t >( i ), e.key, &Entry::key );
        if ( !is_name( e.key ) )
        {
            r = c.fail( at, e.position, std::format( "'{}' is not a name: {}", e.key, name_rule ) );
        }
        else if ( before != n.entries.begin() + static_cast< std::ptrdiff_t >( i ) )
        {
            r = c.fail(
                at, e.position,
                std::format( "duplicate name '{}' (the first at line {})", e.key, before->position.line ) );
        }
        else
        {
            c.positions.emplace_back( at, e.value.position );
            c.names.push_back( NameRead{ .type = type_key< T >(), .name = e.key } );
            r = read_lined( e.value, at, v, f.unit, c );
            set_name( v, e.key );
        }
        first = first ? r : first;
        if ( !r && !c.collect )
        {
            return first;
        }
        out.push_back( std::move( v ) );
    }
    return first;
}

// One field of the mapping n into out, with its unit and its limits.
template< class F, class T >
[[nodiscard]] std::expected< void, Error > read_field(
    const Node& n, const std::string& path, const F& f, T& out, ReadContext& c,
    const std::vector< std::string >& taken_for )
{
    using M = F::member_type;
    const Entry* e = find( n, f.key );
    if ( e == nullptr )
    {
        if constexpr ( std::same_as< M, double > )
        {
            if ( f.nan_absent )
            {
                out.*( f.member ) = std::numeric_limits< double >::quiet_NaN();
                return {};
            }
        }
        if ( !may_be_left_out( f ) && std::ranges::find( taken_for, f.key ) == taken_for.end() )
        {
            return c.fail( path, n.position, std::format( "missing key '{}'", f.key ) );
        }
        return {};
    }
    const std::string p = join( path, f.key );
    std::expected< void, Error > r{};
    if constexpr ( keyable_v< M > )
    {
        if ( f.by_key )
        {
            return read_keyed( e->value, p, out.*( f.member ), f, c );
        }
    }
    if constexpr ( lined_member_v< M > )
    {
        return read_lined_member( e->value, p, out.*( f.member ), f, c );
    }
    if constexpr ( QuantityMember< M > )
    {
        if ( !f.unit.none() )
        {
            r = read_quantities( e->value, p, out.*( f.member ), f.unit, c );
            return r ? check_limits( e->value, p, out.*( f.member ), f, c ) : r;
        }
    }
    r = read( e->value, p, out.*( f.member ), c );
    if constexpr ( limitable_v< M > )
    {
        if ( r )
        {
            r = check_limits( e->value, p, out.*( f.member ), f, c );
        }
    }
    return r;
}

// The fields of T from a mapping; `extra` are keys that belong to the enclosing level.
template< Described T >
[[nodiscard]] std::expected< void, Error > read_fields(
    const Node& n, const std::string& path, T& out, ReadContext& c, std::span< const std::string_view > extra = {} )
{
    if ( n.kind != NodeKind::Map )
    {
        return c.fail(
            path, n.position,
            std::format( "expected a mapping ({}), got {}", Describe< T >::name, kind_name( n.kind ) ) );
    }
    std::vector< std::string > taken_for;
    std::expected< void, Error > result = check_keys< T >( n, path, c, extra, taken_for );
    for_each_field< T >(
        [&]( const auto& f )
        {
            if ( result || c.collect )
            {
                auto r = read_field( n, path, f, out, c, taken_for );
                result = result ? r : result;
            }
        } );
    return result;
}

// The node that holds an entry's name: the entry itself (a name alone) or its key's value; none where neither is
// a scalar.
template< Named T >
[[nodiscard]] const Node* name_node( const Node& item )
{
    if ( item.kind == NodeKind::Scalar )
    {
        return &item;
    }
    const Entry* e = item.kind == NodeKind::Map ? find( item, Describe< T >::key ) : nullptr;
    return e != nullptr && e->value.kind == NodeKind::Scalar ? &e->value : nullptr;
}

// An entry's address: by its name where it has one, checked (a name, unique in the list) and recorded in `seen`; by
// its index where it has none (an entry of the wrong kind, reported by its reader).
template< Named T >
[[nodiscard]] std::expected< std::string, Error > entry_address(
    const Node& item, const std::string& path, std::size_t i, std::vector< std::pair< std::string, Position > >& seen,
    ReadContext& c )
{
    const Node* name = name_node< T >( item );
    if ( name == nullptr )
    {
        return std::format( "{}[{}]", path, i );
    }
    if ( !is_name( name->scalar ) )
    {
        return c.fail(
            std::format( "{}[{}].{}", path, i, Describe< T >::key ), name->position,
            std::format( "'{}' is not a name: {}", name->scalar, name_rule ) );
    }
    std::string at = join( path, name->scalar );
    const auto before = std::ranges::find( seen, name->scalar, &std::pair< std::string, Position >::first );
    if ( before != seen.end() )
    {
        return c.fail(
            at, name->position,
            std::format( "duplicate name '{}' (the first at line {})", name->scalar, before->second.line ) );
    }
    seen.emplace_back( name->scalar, name->position );
    c.names.push_back( NameRead{ .type = type_key< T >(), .name = name->scalar } );
    return at;
}

// A named list (spec 0032 increment 1.6): each entry's name checked and unique, its address by name, an entry written
// by its name alone read as one whose other fields are left out.
template< Named T >
[[nodiscard]] std::expected< void, Error > read_named(
    const Node& n, const std::string& path, std::vector< T >& out, ReadContext& c )
{
    out.clear();
    std::expected< void, Error > first{};
    std::vector< std::pair< std::string, Position > > seen;
    for ( std::size_t i = 0; i < n.items.size(); ++i )
    {
        const Node& item = n.items[i];
        const auto at = entry_address< T >( item, path, i, seen, c );
        T v{};
        std::expected< void, Error > r{};
        if ( !at )
        {
            r = std::unexpected{ at.error() };
        }
        else if ( item.kind == NodeKind::Scalar )
        {
            // The entry as a mapping of its key alone (a new scalar: copying a node is recursive).
            Node alone = map();
            alone.position = item.position;
            Node name = node( NodeKind::Scalar, item.scalar, item.quoted );
            name.position = item.position;
            add( alone, std::string{ Describe< T >::key }, std::move( name ) );
            alone.entries.back().position = item.position;
            r = read( alone, *at, v, c );
        }
        else
        {
            r = read( item, *at, v, c );
        }
        first = first ? r : first;
        if ( !r && !c.collect )
        {
            return first;
        }
        if ( at )
        {
            out.push_back( std::move( v ) );
        }
    }
    return first;
}

template< class... A >
[[nodiscard]] std::string tag_list()
{
    std::string out;
    ( ( out += std::format( "{}{}", out.empty() ? "" : ", ", Describe< A >::tag ) ), ... );
    return out;
}

template< class... A >
[[nodiscard]] std::vector< std::string_view > tags()
{
    return std::vector< std::string_view >{ Describe< A >::tag... };
}

// An alternative by its type alone (section 1.4): `law: along_track`, every field of the alternative left out.
template< class... A >
[[nodiscard]] std::expected< void, Error > read_variant_tag(
    const Node& n, const std::string& path, std::variant< A... >& out, ReadContext& c )
{
    c.positions.emplace_back( join( path, "type" ), n.position );
    bool found = false;
    std::expected< void, Error > result{};
    const auto try_alternative = [&]< class X >( std::type_identity< X > )
    {
        if ( found || n.scalar != Describe< X >::tag )
        {
            return;
        }
        found = true;
        if constexpr ( by_tag_alone< X >() )
        {
            X x{};
            Node empty = map();
            empty.position = n.position;
            result = read_fields( empty, path, x, c );
            if ( result )
            {
                out = std::move( x );
            }
        }
        else
        {
            result = c.fail(
                path, n.position,
                std::format(
                    "type '{}' needs {}: give a mapping with 'type: {}' and them", Describe< X >::tag,
                    required_keys< X >(), Describe< X >::tag ) );
        }
    };
    ( try_alternative( std::type_identity< A >{} ), ... );
    if ( !found )
    {
        return c.fail(
            path, n.position,
            std::format(
                "unknown type '{}' (one of: {}){}", n.scalar, tag_list< A... >(),
                did_you_mean( n.scalar, tags< A... >() ) ) );
    }
    return result;
}

template< class... A >
[[nodiscard]] std::expected< void, Error > read_variant(
    const Node& n, const std::string& path, std::variant< A... >& out, ReadContext& c )
{
    static_assert( ( Tagged< A > && ... ), "variant alternatives need a Describe< T >::tag" );
    if ( n.kind == NodeKind::Scalar && ( by_tag_alone< A >() || ... ) )
    {
        return read_variant_tag( n, path, out, c );
    }
    if ( n.kind != NodeKind::Map )
    {
        return c.fail(
            path, n.position, std::format( "expected a mapping with a 'type', got {}", kind_name( n.kind ) ) );
    }
    const Entry* t = find( n, "type" );
    if ( t == nullptr )
    {
        return c.fail( path, n.position, std::format( "missing key 'type' (one of: {})", tag_list< A... >() ) );
    }
    const std::string type_path = join( path, "type" );
    c.positions.emplace_back( type_path, t->value.position );
    bool found = false;
    std::expected< void, Error > result{};
    const auto try_alternative = [&]< class X >( std::type_identity< X > )
    {
        if ( !found && t->value.kind == NodeKind::Scalar && t->value.scalar == Describe< X >::tag )
        {
            found = true;
            X x{};
            static constexpr std::array< std::string_view, 1 > type_key{ "type" };
            result = read_fields( n, path, x, c, type_key );
            if ( result )
            {
                out = std::move( x );
            }
        }
    };
    ( try_alternative( std::type_identity< A >{} ), ... );
    if ( !found )
    {
        return c.fail(
            type_path, t->value.position,
            std::format(
                "unknown type '{}' (one of: {}){}", t->value.scalar, tag_list< A... >(),
                did_you_mean( t->value.scalar, tags< A... >() ) ) );
    }
    return result;
}

// A sequence of exactly `count` items (spec 0032 section 6.7), else an error that counts them.
[[nodiscard]] inline std::expected< void, Error > sequence_of(
    const Node& n, const std::string& path, std::size_t count, std::string_view what, ReadContext& c )
{
    if ( n.kind != NodeKind::Seq )
    {
        return c.fail(
            path, n.position, std::format( "expected a sequence of {} {}, got {}", count, what, kind_name( n.kind ) ) );
    }
    if ( n.items.size() != count )
    {
        return c.fail( path, n.position, std::format( "expected {} {}, not {}", count, what, n.items.size() ) );
    }
    return {};
}

// A matrix's row i: a number of a column vector, or a sequence of C numbers.
template< FixedMatrix T >
[[nodiscard]] std::expected< void, Error > read_row(
    const Node& n, const std::string& path, T& out, int i, ReadContext& c )
{
    if constexpr ( T::ColsAtCompileTime == 1 )
    {
        double x = 0.0;
        auto r = read_scalar( n, path, x, c );
        if ( r )
        {
            out( i, 0 ) = x;
        }
        return r;
    }
    else
    {
        if ( auto r = sequence_of( n, path, T::ColsAtCompileTime, "numbers", c ); !r )
        {
            return r;
        }
        std::expected< void, Error > first{};
        for ( int j = 0; j < T::ColsAtCompileTime; ++j )
        {
            double x = 0.0;
            auto r = read_scalar( n.items[static_cast< std::size_t >( j )], std::format( "{}[{}]", path, j ), x, c );
            if ( r )
            {
                out( i, j ) = x;
            }
            first = first ? r : first;
            if ( !r && !c.collect )
            {
                return first;
            }
        }
        return first;
    }
}

// Eigen's fixed-size matrix (spec 0032 section 6.7): a column vector a sequence of its numbers, a matrix one of its
// rows, each a sequence of numbers; the counts checked.
template< FixedMatrix T >
[[nodiscard]] std::expected< void, Error > read_matrix( const Node& n, const std::string& path, T& out, ReadContext& c )
{
    if ( auto r = sequence_of( n, path, T::RowsAtCompileTime, T::ColsAtCompileTime == 1 ? "numbers" : "rows", c ); !r )
    {
        return r;
    }
    std::expected< void, Error > first{};
    for ( int i = 0; i < T::RowsAtCompileTime; ++i )
    {
        auto r = read_row( n.items[static_cast< std::size_t >( i )], std::format( "{}[{}]", path, i ), out, i, c );
        first = first ? r : first;
        if ( !r && !c.collect )
        {
            return first;
        }
    }
    return first;
}

} // namespace detail::codec_impl

template< class T >
[[nodiscard]] std::expected< void, Error > read( const Node& n, const std::string& path, T& out, ReadContext& c )
{
    c.positions.emplace_back( path, n.position );
    if constexpr ( is_optional_v< T > )
    {
        typename T::value_type v{};
        auto r = read( n, path, v, c );
        if ( r )
        {
            out = std::move( v );
        }
        return r;
    }
    else if constexpr ( is_vector_v< T > )
    {
        if ( n.kind != NodeKind::Seq )
        {
            return c.fail( path, n.position, std::format( "expected a sequence, got {}", kind_name( n.kind ) ) );
        }
        if constexpr ( Named< typename T::value_type > )
        {
            return detail::codec_impl::read_named( n, path, out, c );
        }
        out.clear();
        std::expected< void, Error > first{};
        for ( std::size_t i = 0; i < n.items.size(); ++i )
        {
            typename T::value_type v{};
            auto r = read( n.items[i], std::format( "{}[{}]", path, i ), v, c );
            if ( !r && !c.collect )
            {
                return r;
            }
            first = first ? r : first;
            out.push_back( std::move( v ) );
        }
        return first;
    }
    else if constexpr ( is_variant_v< T > )
    {
        return detail::codec_impl::read_variant( n, path, out, c );
    }
    else if constexpr ( FixedMatrix< T > )
    {
        return detail::codec_impl::read_matrix( n, path, out, c );
    }
    else if constexpr ( is_ref_v< T > )
    {
        using Target = T::target_type;
        auto r = detail::codec_impl::read_scalar( n, path, out, c );
        if ( r )
        {
            c.references.push_back(
                ReferenceRead{ .type = type_key< Target >(),
                               .what = Describe< Target >::name,
                               .name = out.name,
                               .path = path,
                               .position = n.position } );
        }
        return r;
    }
    else if constexpr ( Lined< T > )
    {
        return detail::codec_impl::read_lined( n, path, out, Unit{}, c );
    }
    else if constexpr ( Described< T > )
    {
        return detail::codec_impl::read_fields( n, path, out, c );
    }
    else
    {
        return detail::codec_impl::read_scalar( n, path, out, c );
    }
}

namespace detail::codec_impl
{

// Every element bitwise.
template< FixedMatrix T >
[[nodiscard]] bool same_matrix( const T& a, const T& b )
{
    for ( int i = 0; i < T::RowsAtCompileTime; ++i )
    {
        for ( int j = 0; j < T::ColsAtCompileTime; ++j )
        {
            if ( std::bit_cast< std::uint64_t >( a( i, j ) ) != std::bit_cast< std::uint64_t >( b( i, j ) ) )
            {
                return false;
            }
        }
    }
    return true;
}

} // namespace detail::codec_impl

// Doubles bitwise; everything else as ==, through the tables for described types.
template< class T >
[[nodiscard]] bool same( const T& a, const T& b )
{
    if constexpr ( std::same_as< T, double > )
    {
        return std::bit_cast< std::uint64_t >( a ) == std::bit_cast< std::uint64_t >( b );
    }
    else if constexpr ( FixedMatrix< T > )
    {
        return detail::codec_impl::same_matrix( a, b );
    }
    else if constexpr ( is_optional_v< T > )
    {
        return a.has_value() == b.has_value() && ( !a || same( *a, *b ) );
    }
    else if constexpr ( is_vector_v< T > )
    {
        if ( a.size() != b.size() )
        {
            return false;
        }
        for ( std::size_t i = 0; i < a.size(); ++i )
        {
            if ( !same( a[i], b[i] ) )
            {
                return false;
            }
        }
        return true;
    }
    else if constexpr ( is_variant_v< T > )
    {
        return a.index() == b.index() &&
               std::visit( [&]< class X >( const X& x ) { return same( x, std::get< X >( b ) ); }, a );
    }
    else if constexpr ( Lined< T > )
    {
        // Through the long forms: their numbers' text is exact (ADR-0011 item 9).
        return same( Line< T >::to_long( a, Unit{} ), Line< T >::to_long( b, Unit{} ) );
    }
    else if constexpr ( Described< T > )
    {
        bool equal = true;
        for_each_field< T >( [&]( const auto& f ) { equal = equal && same( a.*( f.member ), b.*( f.member ) ); } );
        return equal;
    }
    else
    {
        return a == b;
    }
}

template< class T >
[[nodiscard]] Node write( const T& v );

namespace detail::codec_impl
{

// The writer's place: the address of the value being written, and the texts read (none: every value in its field's
// unit; spec 0032 increment 4.7).
struct WriteAt
{
    std::string path;
    const TextsRead* texts{};

    [[nodiscard]] WriteAt at( std::string_view key ) const
    {
        return WriteAt{ .path = join( path, key ), .texts = texts };
    }

    [[nodiscard]] WriteAt index( std::size_t i ) const
    {
        return WriteAt{ .path = std::format( "{}[{}]", path, i ), .texts = texts };
    }

    // The text read at this address, or none.
    [[nodiscard]] const std::string* read() const
    {
        if ( texts == nullptr )
        {
            return nullptr;
        }
        const auto found = texts->find( path );
        return found == texts->end() ? nullptr : &found->second;
    }
};

template< class T >
[[nodiscard]] Node write_at( const T& v, const WriteAt& w );

// A text read written back: quoted where it has a unit, as a plain number where it has none.
[[nodiscard]] inline Node text_node( const std::string& text )
{
    return text.contains( ' ' ) ? quoted( text ) : plain( text );
}

// In the internal unit, a ratio as a plain number; where it was read, unchanged as it was read, changed in the units
// it was read in.
[[nodiscard]] inline Node write_quantity( double v, const Unit& unit, const std::string* read = nullptr )
{
    if ( read != nullptr )
    {
        const auto back = parse_quantity( *read, unit );
        if ( back && same( *back, v ) )
        {
            return text_node( *read );
        }
        const std::vector< std::string_view > words = unit_words( *read );
        if ( !words.empty() )
        {
            Unit u = unit;
            u.written = words;
            return quoted( format_quantity( v, u ) );
        }
    }
    return unit.dimension == Dimension{} ? plain( format_double( v ) ) : quoted( format_quantity( v, unit ) );
}

template< QuantityMember M >
[[nodiscard]] Node write_quantities( const M& v, const Unit& unit, const WriteAt& w = {} )
{
    if constexpr ( std::same_as< M, double > )
    {
        return write_quantity( v, unit, w.read() );
    }
    else if constexpr ( std::same_as< M, std::optional< double > > )
    {
        return v ? write_quantity( *v, unit, w.read() ) : Node{};
    }
    else
    {
        Node s = seq();
        for ( std::size_t i = 0; i < v.size(); ++i )
        {
            s.items.push_back( write_quantity( v[i], unit, w.index( i ).read() ) );
        }
        return s;
    }
}

// A line as a scalar: an unsigned number alone (a dimensionless value's line, spec 0032 section 5.1) plain, as it reads
// back, else a string, quoted where it would read as anything else.
[[nodiscard]] inline Node line_node( std::string text )
{
    static const std::regex number{ "([0-9]+(\\.[0-9]*)?|\\.[0-9]+)([eE][-+]?[0-9]+)?" };
    return std::regex_match( text, number ) ? plain( std::move( text ) ) : quoted( std::move( text ) );
}

// A type with a line: the line where it can say the record, else the long form at the line's address (its fields'
// texts read there); where it was read as a line, unchanged as it was read, changed with its quantities in the units
// its line was read in.
template< Lined T >
[[nodiscard]] Node write_lined( const T& v, const Unit& unit, const WriteAt& w = {} )
{
    Unit u = unit;
    std::vector< std::string_view > words;
    if ( const std::string* read = w.read(); read != nullptr )
    {
        const auto back = Line< T >::read( *read, unit );
        if ( back && same( *back, v ) )
        {
            return line_node( *read );
        }
        words = unit_words( *read );
        u.written = words;
    }
    auto line = Line< T >::write( v, u );
    return line ? line_node( std::move( *line ) ) : write_at( Line< T >::to_long( v, u ), w );
}

template< class M >
[[nodiscard]] Node write_lined_member( const M& v, const Unit& unit, const WriteAt& w = {} )
{
    if constexpr ( is_optional_v< M > )
    {
        return v ? write_lined_member( *v, unit, w ) : Node{};
    }
    else if constexpr ( is_vector_v< M > )
    {
        Node s = seq();
        for ( std::size_t i = 0; i < v.size(); ++i )
        {
            s.items.push_back( write_lined_member( v[i], unit, w.index( i ) ) );
        }
        return s;
    }
    else
    {
        return write_lined( v, unit, w );
    }
}

// Whether a field's value is left out of a file: an empty optional, NaN where it marks the value absent, a default
// where the field may be left out.
template< class F, class M >
[[nodiscard]] bool left_out( const F& f, const M& x, const M& d )
{
    if constexpr ( is_optional_v< M > )
    {
        if ( !x )
        {
            return true;
        }
    }
    if constexpr ( std::same_as< M, double > )
    {
        if ( f.nan_absent )
        {
            return std::isnan( x );
        }
    }
    return f.omittable && same( x, d );
}

// A fixed-size matrix: a column vector a sequence of its numbers, a matrix one of its rows.
template< FixedMatrix T >
[[nodiscard]] Node write_matrix( const T& v )
{
    Node s = seq();
    for ( int i = 0; i < T::RowsAtCompileTime; ++i )
    {
        if constexpr ( T::ColsAtCompileTime == 1 )
        {
            s.items.push_back( plain( format_double( v( i, 0 ) ) ) );
        }
        else
        {
            Node row = seq();
            for ( int j = 0; j < T::ColsAtCompileTime; ++j )
            {
                row.items.push_back( plain( format_double( v( i, j ) ) ) );
            }
            s.items.push_back( std::move( row ) );
        }
    }
    return s;
}

// The fields of v that differ from `defaults`: T's own, or for a member the enclosing type's default of it, which the
// reader starts from (a field left out keeps it; spec 0032 section 6.7, where TransferSetup's integration found it).
template< Described T >
void write_fields( const T& v, Node& m, const T& defaults, const WriteAt& w = {} )
{
    for_each_field< T >(
        [&]( const auto& f )
        {
            using M = std::remove_cvref_t< decltype( f ) >::member_type;
            const M& x = v.*( f.member );
            if ( left_out( f, x, defaults.*( f.member ) ) )
            {
                return;
            }
            const WriteAt at = w.at( f.key );
            if constexpr ( keyable_v< M > )
            {
                if ( f.by_key )
                {
                    Node keyed = map();
                    for ( const auto& entry : x )
                    {
                        const std::string name = name_of( entry );
                        add( keyed, name, write_lined_member( entry, f.unit, at.at( name ) ) );
                    }
                    add( m, std::string{ f.key }, std::move( keyed ) );
                    return;
                }
            }
            if constexpr ( lined_member_v< M > )
            {
                add( m, std::string{ f.key }, write_lined_member( x, f.unit, at ) );
                return;
            }
            if constexpr ( QuantityMember< M > )
            {
                if ( !f.unit.none() )
                {
                    add( m, std::string{ f.key }, write_quantities( x, f.unit, at ) );
                    return;
                }
            }
            if constexpr ( Described< M > )
            {
                Node sub = map();
                write_fields( x, sub, defaults.*( f.member ), at );
                add( m, std::string{ f.key }, std::move( sub ) );
                return;
            }
            add( m, std::string{ f.key }, write_at( x, at ) );
        } );
}

template< Described T >
void write_fields( const T& v, Node& m )
{
    write_fields( v, m, T{} );
}

// A variant's alternative: its type and its fields, or its type alone where it says nothing else (spec 0032 section
// 1.4).
template< Tagged X >
[[nodiscard]] Node write_alternative( const X& x, const WriteAt& w = {} )
{
    Node m = map();
    add( m, "type", quoted( std::string{ Describe< X >::tag } ) );
    write_fields( x, m, X{}, w );
    if constexpr ( by_tag_alone< X >() )
    {
        if ( m.entries.size() == 1 )
        {
            return std::move( m.entries[0].value );
        }
    }
    return m;
}

// A value at the writer's place: a list's entries at their names (a named list's) or indices, a variant's fields at the
// variant's own address (the reader's addresses).
template< class T >
[[nodiscard]] Node write_at( const T& v, const WriteAt& w )
{
    if constexpr ( is_optional_v< T > )
    {
        return v ? write_at( *v, w ) : Node{};
    }
    else if constexpr ( is_vector_v< T > )
    {
        Node s = seq();
        for ( std::size_t i = 0; i < v.size(); ++i )
        {
            const auto& item = v[i];
            if constexpr ( Named< typename T::value_type > )
            {
                Node n = write_at( item, w.at( name_of( item ) ) );
                if ( n.entries.size() == 1 && n.entries[0].key == Describe< typename T::value_type >::key )
                {
                    Node name = std::move( n.entries[0].value );
                    n = std::move( name );
                }
                s.items.push_back( std::move( n ) );
            }
            else
            {
                s.items.push_back( write_at( item, w.index( i ) ) );
            }
        }
        return s;
    }
    else if constexpr ( FixedMatrix< T > )
    {
        return write_matrix( v );
    }
    else if constexpr ( is_variant_v< T > )
    {
        return std::visit( [&]( const auto& x ) { return write_alternative( x, w ); }, v );
    }
    else if constexpr ( Lined< T > )
    {
        return write_lined( v, Unit{}, w );
    }
    else if constexpr ( Described< T > )
    {
        Node m = map();
        write_fields( v, m, T{}, w );
        return m;
    }
    else
    {
        return Scalar< T >::write( v );
    }
}

} // namespace detail::codec_impl

template< class T >
[[nodiscard]] Node write( const T& v )
{
    return detail::codec_impl::write_at( v, detail::codec_impl::WriteAt{} );
}

// A document: `schema_version` first, its `kind` for the new kinds (spec 0032 increment 1.8), then the fields of T
// (spec 0007, "Document").
// With the texts read (spec 0032 increment 4.7), a value unchanged since it was read is written as it was read and a
// changed one in the units it was read in.
template< Described T >
[[nodiscard]] Node write_document( const T& v, int schema_version, const TextsRead* texts = nullptr )
{
    Node m = map();
    add( m, "schema_version", plain( std::format( "{}", schema_version ) ) );
    if constexpr ( Kinded< T > )
    {
        if ( kind_required< T >() )
        {
            add( m, "kind", quoted( std::string{ Describe< T >::kind } ) );
        }
    }
    detail::codec_impl::write_fields( v, m, T{}, detail::codec_impl::WriteAt{ .path = {}, .texts = texts } );
    return m;
}

// Every reference read in c against the entries of the named lists read in c (spec 0032 increment 1.7, section
// 3.1): one without its entry is an error that lists the names defined and the nearest one. The document readers call
// it after the read; a reader of several documents into one context calls it once, after the last.
[[nodiscard]] inline std::expected< void, Error > resolve_references( ReadContext& c )
{
    std::expected< void, Error > first{};
    for ( const ReferenceRead& r : c.references )
    {
        std::vector< std::string_view > defined;
        for ( const NameRead& d : c.names )
        {
            if ( d.type == r.type )
            {
                defined.push_back( d.name );
            }
        }
        if ( std::ranges::find( defined, r.name ) != defined.end() )
        {
            continue;
        }
        std::string list;
        for ( const std::string_view d : defined )
        {
            list += std::format( "{}{}", list.empty() ? "" : ", ", d );
        }
        const std::unexpected< Error > e = c.fail(
            r.path, r.position,
            std::format(
                "no {} named '{}' ({}){}", r.what, r.name, defined.empty() ? "none defined" : "defined: " + list,
                did_you_mean( r.name, defined ) ) );
        if ( !c.collect )
        {
            return e;
        }
        first = first ? std::expected< void, Error >{ e } : first;
    }
    return first;
}

namespace detail::codec_impl
{

// The document's kind against T's: required in the new kinds, checked where given in the others.
template< Kinded T >
[[nodiscard]] std::expected< void, Error > check_kind( const Node& root, ReadContext& c )
{
    const Entry* k = find( root, "kind" );
    if ( k == nullptr )
    {
        if ( kind_required< T >() )
        {
            return c.fail(
                "", root.position, std::format( "missing key 'kind' (expected 'kind: {}')", Describe< T >::kind ) );
        }
        return {};
    }
    c.positions.emplace_back( "kind", k->value.position );
    if ( k->value.kind != NodeKind::Scalar || k->value.scalar != Describe< T >::kind )
    {
        return c.fail(
            "kind", k->value.position,
            std::format(
                "expected kind '{}', got {}", Describe< T >::kind,
                k->value.kind == NodeKind::Scalar ? std::format( "'{}'", k->value.scalar )
                                                  : kind_name( k->value.kind ) ) );
    }
    return {};
}

// check_kind for a T with a kind; nothing to check for the others.
template< Described T >
[[nodiscard]] std::expected< void, Error > document_kind( const Node& root, ReadContext& c )
{
    if constexpr ( Kinded< T > )
    {
        return check_kind< T >( root, c );
    }
    else
    {
        return {};
    }
}

// The document's version, its kind, then its fields into out, then its references.
template< Described T >
[[nodiscard]] std::expected< void, Error > read_document_into(
    const Node& root, int schema_version, ReadContext& c, T& out )
{
    if ( root.kind != NodeKind::Map )
    {
        return c.fail(
            "", root.position, std::format( "expected a mapping at the top, got {}", kind_name( root.kind ) ) );
    }
    const Entry* v = find( root, "schema_version" );
    if ( v == nullptr )
    {
        return c.fail( "", root.position, "missing key 'schema_version'" );
    }
    const std::string expected_version = std::format( "{}", schema_version );
    if ( v->value.kind != NodeKind::Scalar || v->value.quoted || v->value.scalar != expected_version )
    {
        return c.fail(
            "schema_version", v->value.position,
            std::format(
                "version '{}' is not supported; this reader reads version {}", v->value.scalar, schema_version ) );
    }
    static constexpr std::array< std::string_view, 2 > top{ "schema_version", "kind" };
    const std::expected< void, Error > kind = document_kind< T >( root, c );
    if ( !kind && !c.collect )
    {
        return kind;
    }
    auto r = read_fields( root, "", out, c, std::span{ top }.first( Kinded< T > ? 2 : 1 ) );
    r = kind ? r : kind;
    if ( !r && !c.collect )
    {
        return r;
    }
    auto resolved = resolve_references( c );
    return r ? resolved : r;
}

} // namespace detail::codec_impl

// The document, or its first error (the reading stops there).
template< Described T >
[[nodiscard]] std::expected< T, Error > read_document( const Node& root, int schema_version, ReadContext& c )
{
    // Built in place: a value moved out of a local trips GCC 16's -Wmaybe-uninitialized at -O3 on large documents.
    std::expected< T, Error > out{ std::in_place };
    auto r = detail::codec_impl::read_document_into( root, schema_version, c, *out );
    if ( !r )
    {
        return std::unexpected{ r.error() };
    }
    return out;
}

// The document, or every error in it in the order of the file (spec 0032 increment 1.5): an error stops the reading of
// its own node only, so independent errors are all found, and none is reported twice.
template< Described T >
[[nodiscard]] std::expected< T, std::vector< Error > > read_document_errors(
    const Node& root, int schema_version, ReadContext& c )
{
    c.collect = true;
    std::expected< T, std::vector< Error > > out{ std::in_place };
    auto r = detail::codec_impl::read_document_into( root, schema_version, c, *out );
    if ( r && c.errors.empty() )
    {
        return out;
    }
    std::ranges::stable_sort(
        c.errors, []( const auto& a, const auto& b )
        { return std::pair{ a.first.line, a.first.column } < std::pair{ b.first.line, b.first.column }; } );
    std::vector< Error > errors;
    errors.reserve( c.errors.size() + 1 );
    for ( auto& [at, e] : c.errors )
    {
        errors.push_back( std::move( e ) );
    }
    if ( errors.empty() )
    {
        errors.push_back( r.error() );
    }
    return std::unexpected{ std::move( errors ) };
}

// One error a line, each as std::format writes it.
[[nodiscard]] inline std::string errors_text( const std::vector< Error >& errors )
{
    std::string out;
    for ( const Error& e : errors )
    {
        out += std::format( "{}{}", out.empty() ? "" : "\n", e );
    }
    return out;
}

} // namespace lunorbit::config
