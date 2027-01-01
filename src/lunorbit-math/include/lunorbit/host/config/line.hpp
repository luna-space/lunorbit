// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// One-line forms (spec 0032 sections 1 and 5.1), tier H: a type with a line beside its mapping, the line's tokens and
// the errors that point into it. A type has a line when Line< T > is specialised; the codec (codec.hpp) and the
// schema (schema.hpp) read, write and describe a field of that type with the field's unit.
#include <concepts>
#include <cstddef>
#include <expected>
#include <format>
#include <limits>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

#include "lunorbit/host/config/describe.hpp"
#include "lunorbit/host/config/node.hpp"
#include "lunorbit/host/config/scalars.hpp"
#include "lunorbit/host/config/units.hpp"

namespace lunorbit::config
{

// NOLINTBEGIN(readability-redundant-member-init)

// An error inside a line: the offset of the token at fault in the scalar's text, and the message.
struct LineError
{
    std::size_t offset{ 0 };
    std::string message{};
};

// An error of a long form: the key at fault (empty: the mapping), and the message.
struct KeyError
{
    std::string key{};
    std::string message{};
};

// A token of a line and its offset in the line's text.
struct LineToken
{
    std::string_view text{};
    std::size_t offset{ 0 };
};

// A long form's value whose unit is its field's: the text as written, quoted or not ("150 d", 0.5, inf).
struct LineText
{
    std::string text{};

    friend bool operator==( const LineText&, const LineText& ) = default;
};

// NOLINTEND(readability-redundant-member-init)

template<>
struct Scalar< LineText >
{
    static constexpr bool text = false;
    static constexpr bool any = true; // quoted or not
    static constexpr std::string_view what = "a value";
    static std::expected< LineText, std::string > read( std::string_view s ) { return LineText{ std::string{ s } }; }
    static Node write( const LineText& v ) { return quoted( v.text ); }
    // Its entries in the table document (spec 0032 section 8.1): a value read as written, a number or a text.
    static void table( Node& n ) { add( n, "type", quoted( "value" ) ); }
    static Node schema()
    {
        Node types = seq();
        types.items.push_back( quoted( "string" ) );
        types.items.push_back( quoted( "number" ) );
        Node n = map();
        add( n, "type", std::move( types ) );
        return n;
    }
};

// Specialised by each type with a line (spec 0032 section 5.1):
//   using long_form = L;                                      described; values with the field's unit as LineText
//   static constexpr std::string_view what;                   for messages: "an adjustable value"
//   static std::expected< T, LineError > read( std::string_view text, const Unit& unit );
//   static std::expected< T, KeyError > from_long( const L&, const Unit& unit );
//   static std::optional< std::string > write( const T&, const Unit& unit );   none: the long form
//   static L to_long( const T&, const Unit& unit );
//   static Node schema( const Unit& unit );                   the line's alternative: a string and its pattern
// and, where a field's limits apply to it, static std::vector< double > values( const T& ): the numbers to check.
template< class T >
struct Line;

template< class T >
concept Lined = requires( std::string_view text, const Unit& unit, const T& v, const Line< T >::long_form& l ) {
    requires Described< typename Line< T >::long_form >;
    { Line< T >::what } -> std::convertible_to< std::string_view >;
    { Line< T >::read( text, unit ) } -> std::same_as< std::expected< T, LineError > >;
    { Line< T >::from_long( l, unit ) } -> std::same_as< std::expected< T, KeyError > >;
    { Line< T >::write( v, unit ) } -> std::same_as< std::optional< std::string > >;
    { Line< T >::to_long( v, unit ) } -> std::same_as< typename Line< T >::long_form >;
    { Line< T >::schema( unit ) } -> std::same_as< Node >;
};

// A member that holds a type with a line: one, an optional one, a list of them.
template< class M >
inline constexpr bool lined_member_v = Lined< M >;
template< class M >
inline constexpr bool lined_member_v< std::optional< M > > = Lined< M >;
template< class M, class A >
inline constexpr bool lined_member_v< std::vector< M, A > > = Lined< M >;

// A field of a type with a line in the field's unit (an adjustable duration's `s`), its limits on the record's numbers.
template< class Owner, class Member >
    requires lined_member_v< Member >
[[nodiscard]] constexpr Field< Owner, Member > field(
    std::string_view key, Member Owner::* member, std::string_view doc, const Unit& unit ) noexcept
{
    return Field< Owner, Member >{ .key = key, .member = member, .doc = doc, .unit = unit };
}

// A value written with an adjustable value's sign (`~` or `=` and then something): its text without the sign; none
// for any other text. A field that cannot be freed refuses such a value (spec 0032 section 5.2).
[[nodiscard]] inline std::optional< std::string > without_sign( std::string_view s )
{
    if ( s.size() < 2 || ( s.front() != '~' && s.front() != '=' ) )
    {
        return std::nullopt;
    }
    s.remove_prefix( 1 );
    while ( !s.empty() && s.front() == ' ' )
    {
        s.remove_prefix( 1 );
    }
    return std::string{ s };
}

// `in`, `over`, `inf` and `@` have their own meaning in a line and are never units (sections 1.1 and 1.3).
[[nodiscard]] constexpr bool reserved_word( std::string_view w ) noexcept
{
    return w == "in" || w == "over" || w == "inf" || w == "-inf" || w == "@";
}

// Characters that are tokens of their own wherever they stand (section 5.1).
[[nodiscard]] constexpr bool single_token( char ch ) noexcept
{
    return ch == '~' || ch == '=' || ch == '(' || ch == ')' || ch == ',' || ch == '|';
}

[[nodiscard]] inline std::vector< LineToken > line_tokens( std::string_view line )
{
    std::vector< LineToken > out;
    std::size_t i = 0;
    while ( i < line.size() )
    {
        if ( line[i] == ' ' || line[i] == '\t' )
        {
            ++i;
        }
        else if ( single_token( line[i] ) )
        {
            out.push_back( LineToken{ .text = line.substr( i, 1 ), .offset = i } );
            ++i;
        }
        else
        {
            const std::size_t start = i;
            while ( i < line.size() && line[i] != ' ' && line[i] != '\t' && !single_token( line[i] ) )
            {
                ++i;
            }
            out.push_back( LineToken{ .text = line.substr( start, i - start ), .offset = start } );
        }
    }
    return out;
}

// A line's tokens read in order, with the readers of its quantities.
class LineCursor
{
public:
    explicit LineCursor( std::string_view line )
        : line_( line )
        , tokens_( line_tokens( line ) )
    {
    }

    [[nodiscard]] bool done() const noexcept { return next_ >= tokens_.size(); }

    // The next token's text; empty at the end.
    [[nodiscard]] std::string_view peek() const noexcept { return done() ? std::string_view{} : tokens_[next_].text; }

    // The next token's offset; the line's length at the end.
    [[nodiscard]] std::size_t offset() const noexcept { return done() ? line_.size() : tokens_[next_].offset; }

    LineToken take() noexcept { return tokens_[next_++]; }

    // The text from the token at `from` to the end of the last token taken.
    [[nodiscard]] std::string_view since( std::size_t from ) const noexcept
    {
        const LineToken& last = tokens_[next_ - 1];
        return line_.substr( from, last.offset + last.text.size() - from );
    }

    // The next token, which must be `token`; `after` says where ("between the bounds").
    [[nodiscard]] std::expected< void, LineError > expect( std::string_view token, std::string_view after )
    {
        if ( peek() != token )
        {
            return std::unexpected{ LineError{
                .offset = offset(), .message = std::format( "expected '{}' {}, found {}", token, after, found() ) } };
        }
        take();
        return {};
    }

    // What stands at the cursor, for messages: "'240 d)'" (the rest of the line) or "the end".
    [[nodiscard]] std::string found() const
    {
        return done() ? std::string{ "the end" } : std::format( "'{}'", line_.substr( offset() ) );
    }

    // A quantity in `unit`: a number word and its unit word (a ratio's unit, '%', may be left out); its text in `text`.
    [[nodiscard]] std::expected< double, LineError > quantity( const Unit& unit, std::string_view& text )
    {
        const std::size_t at = offset();
        if ( done() || single_token( peek().front() ) || reserved_word( peek() ) )
        {
            return std::unexpected{ LineError{ .offset = at,
                                               .message = std::format( "expected a value, found {}", found() ) } };
        }
        take();
        const bool ratio = unit.dimension == Dimension{};
        if ( !done() && !single_token( peek().front() ) && !reserved_word( peek() ) && ( !ratio || peek() == "%" ) )
        {
            take();
        }
        text = since( at );
        const auto v = parse_quantity( text, unit );
        if ( !v )
        {
            return std::unexpected{ LineError{ .offset = at, .message = v.error() } };
        }
        return *v;
    }

    // A bound: a quantity, inf or -inf; or nothing before ',' or ')', which is `none` (-inf below, inf above) with an
    // empty text.
    [[nodiscard]] std::expected< double, LineError > bound( const Unit& unit, std::string_view& text, double none )
    {
        if ( peek() == "," || peek() == ")" )
        {
            text = {};
            return none;
        }
        if ( peek() == "inf" || peek() == "-inf" )
        {
            text = take().text;
            return text == "inf" ? std::numeric_limits< double >::infinity()
                                 : -std::numeric_limits< double >::infinity();
        }
        return quantity( unit, text );
    }

private:
    std::string_view line_;
    std::vector< LineToken > tokens_;
    std::size_t next_{ 0 };
};

} // namespace lunorbit::config
