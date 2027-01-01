// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Minimal JSON reader for the oracle data files (oracle/independent/data/*.json; ADR-0021). Test support only:
// objects, arrays, numbers, strings (without escapes beyond \" and \\), true, false, null. Numbers are read
// with std::from_chars, which is exact for the shortest round-trip form that Python's json module writes.
#include <cctype>
#include <charconv>
#include <cstddef>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace lunorbit::dynamics::test
{

struct Json
{
    enum class Kind : unsigned char
    {
        Null,
        Boolean,
        Number,
        String,
        Array,
        Object
    };

    Kind kind{ Kind::Null };
    bool boolean{ false };
    double number{ 0.0 };
    std::string text;
    std::vector< Json > items;       // array elements, or object member values
    std::vector< std::string > keys; // object member names, in file order (items[i] belongs to keys[i])

    [[nodiscard]] const Json& operator[]( std::string_view key ) const
    {
        for ( std::size_t i = 0; i < keys.size(); ++i )
        {
            if ( keys[i] == key )
            {
                return items[i];
            }
        }
        throw std::out_of_range{ "json: no member " + std::string{ key } };
    }

    [[nodiscard]] const Json& operator[]( std::size_t i ) const { return items.at( i ); }

    [[nodiscard]] std::size_t size() const { return items.size(); }

    [[nodiscard]] double num() const
    {
        if ( kind != Kind::Number )
        {
            throw std::runtime_error{ "json: not a number" };
        }
        return number;
    }

    [[nodiscard]] const std::string& str() const { return text; }
};

namespace detail
{

class JsonParser
{
public:
    explicit JsonParser( std::string_view s )
        : s_{ s }
    {
    }

    Json parse()
    {
        Json v = value();
        skip();
        if ( i_ != s_.size() )
        {
            fail( "trailing characters" );
        }
        return v;
    }

private:
    [[noreturn]] void fail( const char* what ) const
    {
        throw std::runtime_error{ std::string{ "json: " } + what + " at offset " + std::to_string( i_ ) };
    }

    void skip()
    {
        while ( i_ < s_.size() && std::isspace( static_cast< unsigned char >( s_[i_] ) ) != 0 )
        {
            ++i_;
        }
    }

    char peek()
    {
        skip();
        if ( i_ >= s_.size() )
        {
            fail( "unexpected end" );
        }
        return s_[i_];
    }

    void expect( char c )
    {
        if ( peek() != c )
        {
            fail( "unexpected character" );
        }
        ++i_;
    }

    bool literal( std::string_view word )
    {
        if ( s_.substr( i_, word.size() ) == word )
        {
            i_ += word.size();
            return true;
        }
        return false;
    }

    std::string string()
    {
        expect( '"' );
        std::string out;
        while ( i_ < s_.size() && s_[i_] != '"' )
        {
            if ( s_[i_] == '\\' )
            {
                ++i_;
            }
            out += s_.at( i_++ );
        }
        expect( '"' );
        return out;
    }

    Json value() // NOLINT(misc-no-recursion): JSON values nest
    {
        Json v{};
        const char c = peek();
        if ( c == '{' )
        {
            v.kind = Json::Kind::Object;
            ++i_;
            if ( peek() == '}' )
            {
                ++i_;
                return v;
            }
            while ( true )
            {
                v.keys.push_back( string() );
                expect( ':' );
                v.items.push_back( value() );
                if ( peek() == ',' )
                {
                    ++i_;
                    continue;
                }
                expect( '}' );
                return v;
            }
        }
        if ( c == '[' )
        {
            v.kind = Json::Kind::Array;
            ++i_;
            if ( peek() == ']' )
            {
                ++i_;
                return v;
            }
            while ( true )
            {
                v.items.push_back( value() );
                if ( peek() == ',' )
                {
                    ++i_;
                    continue;
                }
                expect( ']' );
                return v;
            }
        }
        if ( c == '"' )
        {
            v.kind = Json::Kind::String;
            v.text = string();
            return v;
        }
        if ( literal( "true" ) || literal( "false" ) )
        {
            v.kind = Json::Kind::Boolean;
            v.boolean = s_[i_ - 1] == 'e' && s_[i_ - 2] == 'u';
            return v;
        }
        if ( literal( "null" ) )
        {
            return v;
        }
        v.kind = Json::Kind::Number;
        const char* first = s_.data() + i_;
        const auto [end, ec]{ std::from_chars( first, s_.data() + s_.size(), v.number ) };
        if ( ec != std::errc{} )
        {
            fail( "bad number" );
        }
        i_ += static_cast< std::size_t >( end - first );
        return v;
    }

    std::string_view s_;
    std::size_t i_{ 0 };
};

} // namespace detail

inline Json parse_json( std::string_view text )
{
    return detail::JsonParser{ text }.parse();
}

inline Json load_json( const std::string& path )
{
    const std::ifstream in{ path };
    if ( !in )
    {
        throw std::runtime_error{ "cannot open " + path };
    }
    std::stringstream buffer;
    buffer << in.rdbuf();
    return parse_json( buffer.str() );
}

} // namespace lunorbit::dynamics::test
