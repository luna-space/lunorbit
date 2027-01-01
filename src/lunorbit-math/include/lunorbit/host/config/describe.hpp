// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Field tables (ADR-0011 item 1; spec 0007, "Files and API parity"), tier H. A type that appears in
// configuration files specialises Describe< T >:
//
//   template<>
//   struct Describe< BodyDescription >
//   {
//       static constexpr std::string_view name = "Body";                  // JSON Schema definition name
//       static constexpr std::string_view doc = "A body: ...";
//       static constexpr std::string_view tag = "third_body";             // only for std::variant alternatives
//       static constexpr std::string_view key = "name";                   // only for named lists' entries (names.hpp)
//       static constexpr std::string_view kind = "model";                 // only for documents: their `kind`
//       static constexpr bool kind_required = true;                       // only for documents of the new kinds
//       static constexpr auto fields = std::tuple{
//           field( "name", &BodyDescription::name, "Unique name ..." ),
//           field( "gm", &BodyDescription::gm, "Gravitational parameter.", units::gravitational_parameter ),
//           field( "j2", &BodyDescription::j2, "Unnormalised J2." ).optional(),
//       };
//   };
//
// The reader, the writer, the comparison and the JSON Schema are generated from the table (codec.hpp,
// schema.hpp), and so are the Python bindings later. complete< T >() checks at compile time that the table has
// one entry per member, so a new member without an entry does not compile. Compiled with C++26 reflection (GCC
// 16's -freflection, the build option LUNORBIT_REFLECTION; spec 0032 increment 1.9) it checks more: entry I names
// member I, of its type, so a table out of order or pointing at the wrong member does not compile either, and the
// error names the entry and the member.
#include <concepts>
#include <cstddef>
#include <optional>
#include <string_view>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

#ifdef __cpp_impl_reflection
#include <meta>
#include <string>
#endif

#include "lunorbit/host/config/units.hpp"

namespace lunorbit::config
{

template< class T >
struct Describe;

template< class T >
concept Described = requires {
    { Describe< T >::name } -> std::convertible_to< std::string_view >;
    { Describe< T >::doc } -> std::convertible_to< std::string_view >;
    Describe< T >::fields;
};

template< class T >
concept Tagged = Described< T > && requires {
    { Describe< T >::tag } -> std::convertible_to< std::string_view >;
};

// A document's kind (spec 0032 increment 1.8), the value of its `kind` key. A document of a new kind (scenario,
// universe, trajectory, problem) must say it and is written with it; the kinds before them (each its schema file's
// name: model, run, result, ...) may say it, are checked where they do, and are written without it.
template< class T >
concept Kinded = Described< T > && requires {
    { Describe< T >::kind } -> std::convertible_to< std::string_view >;
};

template< Kinded T >
[[nodiscard]] consteval bool kind_required() noexcept
{
    if constexpr ( requires { Describe< T >::kind_required; } )
    {
        return Describe< T >::kind_required;
    }
    else
    {
        return false;
    }
}

// A bound on a number (spec 0032 increment 1.2), in the field's internal unit.
struct Limit
{
    double value{ 0.0 };
    bool exclusive{ false }; // the bound itself is refused
};

// Explicit {} so that designated initialisers may omit members.
// NOLINTBEGIN(readability-redundant-member-init)
template< class Owner, class Member >
struct Field
{
    using owner_type = Owner;
    using member_type = Member;

    std::string_view key{};
    Member Owner::* member{ nullptr };
    std::string_view doc{};
    Unit unit{};             // a dimensioned double: its internal unit; none: a plain value
    bool omittable{ false }; // may be left out: the member keeps its default, and the writer omits it when default
    bool nan_absent{
        false
    }; // a number that NaN marks as absent: left out, it is NaN; NaN is written by leaving it out
    std::optional< Limit > lower{}; // numbers only: the reader refuses a value below it, the schema says it
    std::optional< Limit > upper{};
    bool by_key{ false }; // a named list of a type with a line written as a mapping keyed by name (keyed())

    // May be left out of a file (std::optional members always may).
    [[nodiscard]] constexpr Field optional() const noexcept
    {
        Field f = *this;
        f.omittable = true;
        return f;
    }

    // A named list of a type with a line written as a mapping from each entry's name to its line or its long form
    // (spec 0032 section 7.5: a problem's `constraints`).
    [[nodiscard]] constexpr Field keyed() const noexcept
    {
        Field f = *this;
        f.by_key = true;
        return f;
    }

    // A number that NaN marks as absent (spec 0032 section 6.7: spec 0028's free values and open ends): a missing key
    // reads as NaN and NaN is written by leaving the key out; any other value is written, its default too.
    [[nodiscard]] constexpr Field nan_when_absent() const noexcept
    {
        Field f = *this;
        f.nan_absent = true;
        return f;
    }

    // Limits on a number, an optional number or each number of a list, in the field's internal unit.
    [[nodiscard]] constexpr Field at_least( double v ) const noexcept
    {
        return bounded( Limit{ .value = v, .exclusive = false }, upper );
    }
    [[nodiscard]] constexpr Field above( double v ) const noexcept
    {
        return bounded( Limit{ .value = v, .exclusive = true }, upper );
    }
    [[nodiscard]] constexpr Field at_most( double v ) const noexcept
    {
        return bounded( lower, Limit{ .value = v, .exclusive = false } );
    }
    [[nodiscard]] constexpr Field below( double v ) const noexcept
    {
        return bounded( lower, Limit{ .value = v, .exclusive = true } );
    }
    [[nodiscard]] constexpr Field positive() const noexcept { return above( 0.0 ); }
    [[nodiscard]] constexpr Field between( double a, double b ) const noexcept
    {
        return bounded( Limit{ .value = a, .exclusive = false }, Limit{ .value = b, .exclusive = false } );
    }

private:
    [[nodiscard]] constexpr Field bounded( std::optional< Limit > l, std::optional< Limit > u ) const noexcept
    {
        Field f = *this;
        f.lower = l;
        f.upper = u;
        return f;
    }
};
// NOLINTEND(readability-redundant-member-init)

template< class Owner, class Member >
[[nodiscard]] constexpr Field< Owner, Member > field(
    std::string_view key, Member Owner::* member, std::string_view doc ) noexcept
{
    return Field< Owner, Member >{ .key = key, .member = member, .doc = doc };
}

// A dimensioned value: stored in the unit's internal unit, written with a unit in files. Also an optional one and a
// list of them (spec 0032 increment 1.3).
template< class Owner >
[[nodiscard]] constexpr Field< Owner, double > field(
    std::string_view key, double Owner::* member, std::string_view doc, const Unit& unit ) noexcept
{
    return Field< Owner, double >{ .key = key, .member = member, .doc = doc, .unit = unit };
}

template< class Owner >
[[nodiscard]] constexpr Field< Owner, std::optional< double > > field(
    std::string_view key, std::optional< double > Owner::* member, std::string_view doc, const Unit& unit ) noexcept
{
    return Field< Owner, std::optional< double > >{ .key = key, .member = member, .doc = doc, .unit = unit };
}

template< class Owner >
[[nodiscard]] constexpr Field< Owner, std::vector< double > > field(
    std::string_view key, std::vector< double > Owner::* member, std::string_view doc, const Unit& unit ) noexcept
{
    return Field< Owner, std::vector< double > >{ .key = key, .member = member, .doc = doc, .unit = unit };
}

namespace detail::describe_impl
{

// Converts to any member type, so that T{ AnyMember{}... } is valid exactly up to T's member count (each
// initialiser initialises one member: a conversion to the member's type is found, so no brace elision).
struct AnyMember
{
    // Used in unevaluated operands only, but defined: Clang's -Wundefined-internal asks for a body where M has
    // internal linkage (a type in an unnamed namespace).
    template< class M >
    // NOLINTNEXTLINE(google-explicit-constructor, hicpp-explicit-conversions): implicit by design
    operator M() const noexcept
    {
        std::unreachable();
    }
};

template< class T, std::size_t... I >
constexpr bool constructible_from_n( std::index_sequence< I... > /*indices*/ ) noexcept
{
    return requires { T{ ( static_cast< void >( I ), AnyMember{} )... }; };
}

template< class T, std::size_t N = 0 >
constexpr std::size_t member_count() noexcept
{
    if constexpr ( N <= 32 && constructible_from_n< T >( std::make_index_sequence< N + 1 >{} ) )
    {
        return member_count< T, N + 1 >();
    }
    else
    {
        return N;
    }
}

#ifdef __cpp_impl_reflection

// The table against T's members by reflection (spec 0032 increment 1.9).

template< class T >
using Fields = std::remove_cvref_t< decltype( Describe< T >::fields ) >;

// libstdc++'s std::to_string is not constexpr yet.
consteval std::string digits( std::size_t n )
{
    std::string out( 1, static_cast< char >( '0' + ( n % 10 ) ) );
    while ( ( n /= 10 ) != 0 )
    {
        out.insert( out.begin(), static_cast< char >( '0' + ( n % 10 ) ) );
    }
    return out;
}

// Whether entry I of T's table is T's I-th non-static data member, of that member's type.
template< class T, std::size_t I >
consteval bool entry_is_member()
{
    constexpr std::meta::info m =
        std::meta::nonstatic_data_members_of( ^^T, std::meta::access_context::unchecked() )[I];
    using F = std::tuple_element_t< I, Fields< T > >;
    if constexpr ( std::meta::dealias( std::meta::type_of( m ) ) != std::meta::dealias( ^^typename F::member_type ) )
    {
        return false;
    }
    else
    {
        return std::get< I >( Describe< T >::fields ).member == &[:m:];
    }
}

// What is wrong with T's table, for the compiler's message; empty when entry I is member I for every I.
template< class T >
consteval std::string_view misplaced()
{
    constexpr std::size_t members =
        std::meta::nonstatic_data_members_of( ^^T, std::meta::access_context::unchecked() ).size();
    constexpr std::size_t entries = std::tuple_size_v< Fields< T > >;
    const std::string type{ std::meta::display_string_of( ^^T ) };
    std::string out;
    if constexpr ( members != entries )
    {
        out = "Describe< " + type + " >: " + digits( entries ) + " entries for " + digits( members ) +
              " members: every member needs an entry";
    }
    else
    {
        [&]< std::size_t... I >( std::index_sequence< I... > /*indices*/ )
        {
            const auto entry = [&]< std::size_t J >()
            {
                if ( out.empty() && !entry_is_member< T, J >() )
                {
                    const std::meta::info m =
                        std::meta::nonstatic_data_members_of( ^^T, std::meta::access_context::unchecked() )[J];
                    out = "Describe< " + type + " >: entry " + digits( J ) + " ('" +
                          std::string{ std::get< J >( Describe< T >::fields ).key } + "') is not member " +
                          digits( J ) + " ('" + std::string{ std::meta::identifier_of( m ) } +
                          "'): list the members in their order";
                }
            };
            ( entry.template operator()< I >(), ... );
        }( std::make_index_sequence< members >{} );
    }
    return std::define_static_string( out );
}

#endif

} // namespace detail::describe_impl

// True when the table of T has exactly one entry per member (for aggregates); with reflection, when entry I is
// member I for every I.
template< Described T >
[[nodiscard]] consteval bool complete() noexcept
{
#ifdef __cpp_impl_reflection
    return detail::describe_impl::misplaced< T >().empty();
#else
    return std::tuple_size_v< std::remove_cvref_t< decltype( Describe< T >::fields ) > > ==
           detail::describe_impl::member_count< T >();
#endif
}

// Calls f( field ) for every entry of T's table, in order.
template< Described T, class F >
constexpr void for_each_field( const F& f )
{
#ifdef __cpp_impl_reflection
    static_assert( complete< T >(), detail::describe_impl::misplaced< T >() );
#else
    static_assert( complete< T >(), "every member needs an entry in the Describe< T >::fields table" );
#endif
    std::apply( [&]( const auto&... fs ) { ( f( fs ), ... ); }, Describe< T >::fields );
}

} // namespace lunorbit::config
