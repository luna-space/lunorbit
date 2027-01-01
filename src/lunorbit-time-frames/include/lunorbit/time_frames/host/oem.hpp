// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// CCSDS Orbit Ephemeris Messages in KVN (spec 0017, increment 1), tier H. CCSDS 502.0-B-3, "Orbit Data Messages",
// Blue Book, April 2023: section 5 (the OEM) and section 7 (the syntax). The structure of a message; a writer that
// refuses what the standard forbids; a reader of versions 1.0, 2.0 and 3.0 with errors per line; time tags as TDB
// epochs (eq. (1)); Lagrange interpolation of the states.
//
//   const auto oem = lunorbit::time_frames::read_oem( "partner.oem" ).value();
//   const auto& s = oem.segments[0];
//   const auto x = lunorbit::time_frames::interpolate( s, tag ).value();  // km, km/s, in s.metadata.ref_frame
//   const auto t = lunorbit::time_frames::oem_epoch( s.states[0].epoch, s.metadata.time_system ).value();  // TDB
#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <filesystem>
#include <format>
#include <fstream>
#include <iterator>
#include <optional>
#include <set>
#include <span>
#include <string>
#include <string_view>
#include <system_error>
#include <tuple>
#include <utility>
#include <vector>

#include "lunorbit/host/error.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/calendar.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/earth_orientation.hpp"
#include "lunorbit/time_frames/host/epoch_text.hpp"
#include "lunorbit/time_frames/host/format.hpp"
#include "lunorbit/time_frames/utc.hpp"

namespace lunorbit::time_frames
{

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them

// Table 5-2. CLASSIFICATION and MESSAGE_ID exist in version 3.0 only.
struct OemHeader
{
    std::string version{ "3.0" }; // "3.0" or "2.0" written; "1.0" also read
    std::vector< std::string > comments{};
    std::string classification{}; // empty: none
    DateTime creation_date{};     // UTC
    std::string originator{};
    std::string message_id{}; // empty: none
};

// Table 5-3. Time tags in the time system TIME_SYSTEM.
struct OemMetadata
{
    std::vector< std::string > comments{};
    std::string object_name{};
    std::string object_id{};
    std::string center_name{};
    std::string ref_frame{};
    std::optional< DateTime > ref_frame_epoch{};
    std::string time_system{};
    DateTime start_time{};
    std::optional< DateTime > useable_start_time{};
    std::optional< DateTime > useable_stop_time{};
    DateTime stop_time{};
    std::string interpolation{}; // LAGRANGE, HERMITE, LINEAR, ...; empty: none
    int interpolation_degree{ 0 };
};

// An ephemeris data line (5.2.4): the position and velocity [km, km/s], the acceleration [km/s^2] if given.
struct OemState
{
    DateTime epoch{};
    Vec6d x{ Vec6d::Zero() };
    std::optional< Vec3d > acceleration{};
};

// A covariance matrix (5.2.5) [km^2, km^2/s, km^2/s^2] in `frame` (COV_REF_FRAME; empty: the segment's REF_FRAME).
struct OemCovariance
{
    DateTime epoch{};
    std::string frame{};
    Mat6d matrix{ Mat6d::Zero() };
};

// A metadata block, its ephemeris data and its covariance data.
struct OemSegment
{
    OemMetadata metadata{};
    std::vector< std::string > comments{}; // at the start of the ephemeris data
    std::vector< OemState > states{};
    std::vector< std::string > covariance_comments{}; // at the start of the covariance data
    std::vector< OemCovariance > covariances{};
};

struct Oem
{
    OemHeader header{};
    std::vector< OemSegment > segments{};
};

struct OemFormat
{
    int epoch_digits{ 6 }; // fraction digits of the time tags, 0 .. 9
};

// NOLINTEND(readability-redundant-member-init)

namespace detail::oem_impl
{

inline constexpr std::size_t max_line{ 254 }; // 7.3.2

[[nodiscard]] inline Error error( std::string message )
{
    return Error{ .component = "time_frames.oem", .message = std::move( message ) };
}

[[nodiscard]] inline Error line_error( std::size_t line, std::string_view message )
{
    return error( std::format( "line {}: {}", line, message ) );
}

// Time tags in their order: a UTC leap second (23:59:60) between 23:59:59 and the next day.
[[nodiscard]] inline bool before( const DateTime& a, const DateTime& b ) noexcept
{
    const auto key = []( const DateTime& t )
    {
        return std::tuple{ t.date.year,   t.date.month,  t.date.day,        t.time.hour,
                           t.time.minute, t.time.second, t.time.attoseconds };
    };
    return key( a ) < key( b );
}

[[nodiscard]] inline std::string_view trim( std::string_view s ) noexcept
{
    const auto blank = []( char c ) { return c == ' ' || c == '\t' || c == '\r'; };
    while ( !s.empty() && blank( s.front() ) )
    {
        s.remove_prefix( 1 );
    }
    while ( !s.empty() && blank( s.back() ) )
    {
        s.remove_suffix( 1 );
    }
    return s;
}

[[nodiscard]] inline std::string upper( std::string_view s )
{
    std::string out{ s };
    for ( char& c : out )
    {
        if ( c >= 'a' && c <= 'z' )
        {
            c = static_cast< char >( c - 'a' + 'A' );
        }
    }
    return out;
}

[[nodiscard]] inline std::vector< std::string_view > tokens( std::string_view s )
{
    std::vector< std::string_view > out;
    std::size_t i = 0;
    while ( i < s.size() )
    {
        while ( i < s.size() && ( s[i] == ' ' || s[i] == '\t' ) )
        {
            ++i;
        }
        const std::size_t first = i;
        while ( i < s.size() && s[i] != ' ' && s[i] != '\t' )
        {
            ++i;
        }
        if ( i > first )
        {
            out.push_back( s.substr( first, i - first ) );
        }
    }
    return out;
}

// 7.5.4 to 7.5.7: fixed or floating notation, an optional sign; finite.
[[nodiscard]] inline std::optional< double > number( std::string_view s ) noexcept
{
    if ( !s.empty() && s.front() == '+' )
    {
        s.remove_prefix( 1 );
    }
    double x = 0.0;
    if ( s.empty() )
    {
        return std::nullopt;
    }
    const auto r = std::from_chars( s.data(), s.data() + s.size(), x );
    if ( r.ec != std::errc{} || r.ptr != s.data() + s.size() || !std::isfinite( x ) )
    {
        return std::nullopt;
    }
    return x;
}

[[nodiscard]] inline std::optional< int > integer( std::string_view s ) noexcept
{
    if ( !s.empty() && s.front() == '+' )
    {
        s.remove_prefix( 1 );
    }
    int x = 0;
    const auto r = std::from_chars( s.data(), s.data() + s.size(), x );
    if ( s.empty() || r.ec != std::errc{} || r.ptr != s.data() + s.size() )
    {
        return std::nullopt;
    }
    return x;
}

// 7.5.10: YYYY-MM-DDThh:mm:ss[.d...d][Z] or YYYY-DDDThh:mm:ss[.d...d][Z]; second 60 for a leap second.
[[nodiscard]] inline std::optional< DateTime > parse_time_tag( std::string_view s ) noexcept
{
    time_frames::detail::TextCursor c{ s };
    DateTime t;
    if ( time_frames::detail::parse_date( c, t.date ) != TimeError::Ok || !c.literal( 'T' ) ||
         time_frames::detail::parse_time( c, t.time ) != TimeError::Ok )
    {
        return std::nullopt;
    }
    (void)c.literal( 'Z' );
    if ( !c.rest().empty() || !is_valid( t.time, 60 ) )
    {
        return std::nullopt;
    }
    return t;
}

// YYYY-MM-DDThh:mm:ss[.f] with `digits` fraction digits, rounded to nearest (ties up) with the carries; inside a leap
// second (23:59:60) truncated, so that the tag stays in it.
[[nodiscard]] inline std::string time_tag( const DateTime& t, int digits )
{
    const int n = std::clamp( digits, 0, 18 );
    DateTime r = t;
    if ( t.time.second == 60 )
    {
        const std::int64_t unit = time_frames::detail::power_of_ten( static_cast< std::size_t >( 18 - n ) );
        r.time.attoseconds = t.time.attoseconds / unit * unit;
    }
    else
    {
        r = time_frames::detail::calendar_from_offset(
            time_frames::detail::round_to_digits( time_frames::detail::calendar_offset( t ), n ) );
    }
    std::string out = std::format(
        "{:04}-{:02}-{:02}T{:02}:{:02}:{:02}", r.date.year, r.date.month, r.date.day, r.time.hour, r.time.minute,
        r.time.second );
    if ( n > 0 )
    {
        out += '.';
        out += std::format( "{:018}", r.time.attoseconds ).substr( 0, static_cast< std::size_t >( n ) );
    }
    return out;
}

// 7.5.7: a sign, a mantissa of 16 digits with the point in the second position, an exponent.
[[nodiscard]] inline std::string real( double x )
{
    return std::format( "{: .15e}", x );
}

// A COMMENT line's text: what follows "COMMENT" and one blank (7.8.5); none if the line is not a comment.
[[nodiscard]] inline std::optional< std::string > comment( std::string_view line )
{
    constexpr std::string_view keyword{ "COMMENT" };
    if ( !line.starts_with( keyword ) || ( line.size() > keyword.size() && line[keyword.size()] != ' ' ) )
    {
        return std::nullopt;
    }
    std::string_view text = line.substr( keyword.size() );
    if ( !text.empty() )
    {
        text.remove_prefix( 1 );
    }
    while ( !text.empty() && ( text.back() == ' ' || text.back() == '\r' ) )
    {
        text.remove_suffix( 1 );
    }
    return std::string{ text };
}

struct Assignment
{
    std::string key;
    std::string_view value;
};

[[nodiscard]] inline std::optional< Assignment > assignment( std::string_view line )
{
    const auto eq = line.find( '=' );
    if ( eq == std::string_view::npos )
    {
        return std::nullopt;
    }
    return Assignment{ .key = std::string{ trim( line.substr( 0, eq ) ) }, .value = trim( line.substr( eq + 1 ) ) };
}

// The reader (spec 0017, "Reader"): a state machine over the lines, one block at a time.
class Reader
{
public:
    [[nodiscard]] std::expected< void, Error > line( std::size_t n, std::string_view text )
    {
        n_ = n;
        const std::string_view s = trim( text );
        if ( s.empty() )
        {
            return {};
        }
        switch ( block_ )
        {
        case Block::Start:
            return start( s );
        case Block::Header:
            return header( s );
        case Block::Metadata:
            return metadata( s );
        case Block::Data:
            return data( s );
        case Block::Covariance:
            return covariance( s );
        case Block::AfterCovariance:
            if ( s == "META_START" )
            {
                return open_segment();
            }
            return fail( std::format( "'{}' after COVARIANCE_STOP: META_START or the end", s ) );
        }
        return {};
    }

    [[nodiscard]] std::expected< Oem, Error > finish( std::size_t lines )
    {
        n_ = lines;
        if ( block_ == Block::Start )
        {
            return std::unexpected{ error( "an empty message" ) };
        }
        if ( block_ == Block::Header )
        {
            return fail( "no segment (META_START)" );
        }
        if ( block_ == Block::Metadata || block_ == Block::Covariance )
        {
            return fail( block_ == Block::Metadata ? "META_STOP missing" : "COVARIANCE_STOP missing" );
        }
        if ( oem_.segments.back().states.empty() )
        {
            return fail( "a segment without ephemeris data lines" );
        }
        return std::move( oem_ );
    }

private:
    enum class Block : std::uint8_t
    {
        Start,
        Header,
        Metadata,
        Data,
        Covariance,
        AfterCovariance,
    };

    [[nodiscard]] std::unexpected< Error > fail( std::string_view message ) const
    {
        return std::unexpected{ line_error( n_, message ) };
    }

    // A keyword seen once in its block.
    [[nodiscard]] std::expected< void, Error > once( const std::string& key )
    {
        if ( !seen_.insert( key ).second )
        {
            return fail( std::format( "{} given twice", key ) );
        }
        return {};
    }

    [[nodiscard]] std::expected< void, Error > missing( std::span< const std::string_view > keys ) const
    {
        for ( const auto key : keys )
        {
            if ( !seen_.contains( std::string{ key } ) )
            {
                return fail( std::format( "{} missing", key ) );
            }
        }
        return {};
    }

    [[nodiscard]] std::expected< DateTime, Error > tag( std::string_view key, std::string_view value ) const
    {
        const auto t = parse_time_tag( value );
        if ( !t )
        {
            return fail( std::format( "{}: not a time tag: '{}'", key, value ) );
        }
        return *t;
    }

    [[nodiscard]] std::expected< void, Error > start( std::string_view s )
    {
        const auto a = assignment( s );
        if ( !a || a->key != "CCSDS_OEM_VERS" )
        {
            return fail( "the first line is not CCSDS_OEM_VERS" );
        }
        if ( a->value != "1.0" && a->value != "2.0" && a->value != "3.0" )
        {
            return fail( std::format( "CCSDS_OEM_VERS {}: 1.0, 2.0 or 3.0", a->value ) );
        }
        oem_.header.version = std::string{ a->value };
        block_ = Block::Header;
        return {};
    }

    [[nodiscard]] std::expected< void, Error > header( std::string_view s )
    {
        if ( auto c = comment( s ) )
        {
            oem_.header.comments.push_back( std::move( *c ) );
            return {};
        }
        if ( s == "META_START" )
        {
            static constexpr std::array< std::string_view, 2 > mandatory{ "CREATION_DATE", "ORIGINATOR" };
            if ( auto ok = missing( mandatory ); !ok )
            {
                return ok;
            }
            return open_segment();
        }
        const auto a = assignment( s );
        if ( !a )
        {
            return fail( std::format( "'{}' in the header", s ) );
        }
        if ( auto ok = once( a->key ); !ok )
        {
            return ok;
        }
        OemHeader& h = oem_.header;
        if ( a->key == "CREATION_DATE" )
        {
            const auto t = tag( a->key, a->value );
            if ( !t )
            {
                return std::unexpected{ t.error() };
            }
            h.creation_date = *t;
            return {};
        }
        static constexpr std::array< std::pair< std::string_view, std::string OemHeader::* >, 3 > text{
            { { "ORIGINATOR", &OemHeader::originator },
              { "CLASSIFICATION", &OemHeader::classification },
              { "MESSAGE_ID", &OemHeader::message_id } }
        };
        for ( const auto& [key, member] : text )
        {
            if ( a->key == key )
            {
                h.*member = std::string{ a->value };
                return {};
            }
        }
        return fail( std::format( "unknown header keyword {}", a->key ) );
    }

    [[nodiscard]] std::expected< void, Error > open_segment()
    {
        if ( !oem_.segments.empty() && oem_.segments.back().states.empty() )
        {
            return fail( "a segment without ephemeris data lines" );
        }
        oem_.segments.emplace_back();
        seen_.clear();
        block_ = Block::Metadata;
        return {};
    }

    [[nodiscard]] std::expected< void, Error > metadata( std::string_view s )
    {
        OemMetadata& m = oem_.segments.back().metadata;
        if ( auto c = comment( s ) )
        {
            m.comments.push_back( std::move( *c ) );
            return {};
        }
        if ( s == "META_STOP" )
        {
            static constexpr std::array< std::string_view, 7 > mandatory{ "OBJECT_NAME", "OBJECT_ID",   "CENTER_NAME",
                                                                          "REF_FRAME",   "TIME_SYSTEM", "START_TIME",
                                                                          "STOP_TIME" };
            if ( auto ok = missing( mandatory ); !ok )
            {
                return ok;
            }
            if ( !m.interpolation.empty() && m.interpolation_degree < 1 )
            {
                return fail( "INTERPOLATION without INTERPOLATION_DEGREE >= 1" );
            }
            block_ = Block::Data;
            return {};
        }
        const auto a = assignment( s );
        if ( !a )
        {
            return fail( std::format( "'{}' in the metadata", s ) );
        }
        if ( auto ok = once( a->key ); !ok )
        {
            return ok;
        }
        return metadata_value( m, *a );
    }

    [[nodiscard]] std::expected< void, Error > metadata_value( OemMetadata& m, const Assignment& a ) const
    {
        static constexpr std::array< std::pair< std::string_view, std::string OemMetadata::* >, 6 > text{
            { { "OBJECT_NAME", &OemMetadata::object_name },
              { "OBJECT_ID", &OemMetadata::object_id },
              { "CENTER_NAME", &OemMetadata::center_name },
              { "REF_FRAME", &OemMetadata::ref_frame },
              { "TIME_SYSTEM", &OemMetadata::time_system },
              { "INTERPOLATION", &OemMetadata::interpolation } }
        };
        for ( const auto& [key, member] : text )
        {
            if ( a.key == key )
            {
                m.*member = std::string{ a.value };
                return {};
            }
        }
        if ( a.key == "INTERPOLATION_DEGREE" )
        {
            const auto d = integer( a.value );
            if ( !d )
            {
                return fail( std::format( "INTERPOLATION_DEGREE: not an integer: '{}'", a.value ) );
            }
            m.interpolation_degree = *d;
            return {};
        }
        return metadata_tag( m, a );
    }

    [[nodiscard]] std::expected< void, Error > metadata_tag( OemMetadata& m, const Assignment& a ) const
    {
        static constexpr std::array< std::pair< std::string_view, DateTime OemMetadata::* >, 2 > required{
            { { "START_TIME", &OemMetadata::start_time }, { "STOP_TIME", &OemMetadata::stop_time } }
        };
        static constexpr std::array< std::pair< std::string_view, std::optional< DateTime > OemMetadata::* >, 3 >
            optional{ { { "USEABLE_START_TIME", &OemMetadata::useable_start_time },
                        { "USEABLE_STOP_TIME", &OemMetadata::useable_stop_time },
                        { "REF_FRAME_EPOCH", &OemMetadata::ref_frame_epoch } } };
        const auto* const r =
            std::ranges::find( required, a.key, &std::pair< std::string_view, DateTime OemMetadata::* >::first );
        const auto* const o = std::ranges::find(
            optional, a.key, &std::pair< std::string_view, std::optional< DateTime > OemMetadata::* >::first );
        if ( r == required.end() && o == optional.end() )
        {
            return fail( std::format( "unknown metadata keyword {}", a.key ) );
        }
        const auto t = tag( a.key, a.value );
        if ( !t )
        {
            return std::unexpected{ t.error() };
        }
        if ( r != required.end() )
        {
            m.*( r->second ) = *t;
        }
        else
        {
            m.*( o->second ) = *t;
        }
        return {};
    }

    [[nodiscard]] std::expected< void, Error > data( std::string_view s )
    {
        OemSegment& g = oem_.segments.back();
        if ( auto c = comment( s ) )
        {
            if ( !g.states.empty() )
            {
                return fail( "a comment between ephemeris data lines" );
            }
            g.comments.push_back( std::move( *c ) );
            return {};
        }
        if ( s == "META_START" )
        {
            return open_segment();
        }
        if ( s == "COVARIANCE_START" )
        {
            if ( g.states.empty() )
            {
                return fail( "COVARIANCE_START before the ephemeris data lines" );
            }
            block_ = Block::Covariance;
            matrix_ = false;
            return {};
        }
        const auto items = tokens( s );
        if ( items.size() != 7 && items.size() != 10 )
        {
            return fail( std::format( "an ephemeris data line with {} items: 7 or 10", items.size() ) );
        }
        OemState state;
        const auto t = tag( "the epoch", items[0] );
        if ( !t )
        {
            return std::unexpected{ t.error() };
        }
        state.epoch = *t;
        std::array< double, 9 > v{};
        for ( std::size_t i = 1; i < items.size(); ++i )
        {
            const auto x = number( items[i] );
            if ( !x )
            {
                return fail( std::format( "not a number: '{}'", items[i] ) );
            }
            v[i - 1] = *x;
        }
        state.x << v[0], v[1], v[2], v[3], v[4], v[5];
        if ( items.size() == 10 )
        {
            state.acceleration = Vec3d{ v[6], v[7], v[8] };
        }
        g.states.push_back( std::move( state ) );
        return {};
    }

    [[nodiscard]] std::expected< void, Error > close_matrix()
    {
        if ( matrix_ && row_ != 6 )
        {
            return fail( std::format( "a covariance matrix with {} of its 6 rows", row_ ) );
        }
        if ( matrix_ )
        {
            oem_.segments.back().covariances.push_back( current_ );
        }
        matrix_ = false;
        return {};
    }

    [[nodiscard]] std::expected< void, Error > covariance( std::string_view s )
    {
        OemSegment& g = oem_.segments.back();
        if ( auto c = comment( s ) )
        {
            g.covariance_comments.push_back( std::move( *c ) );
            return {};
        }
        if ( s == "COVARIANCE_STOP" )
        {
            if ( auto ok = close_matrix(); !ok )
            {
                return ok;
            }
            block_ = Block::AfterCovariance;
            return {};
        }
        if ( const auto a = assignment( s ) )
        {
            return covariance_keyword( *a );
        }
        if ( !matrix_ )
        {
            return fail( "covariance values before EPOCH" );
        }
        const auto items = tokens( s );
        if ( row_ >= 6 || items.size() != static_cast< std::size_t >( row_ + 1 ) )
        {
            return fail( std::format( "covariance row {} with {} values", row_ + 1, items.size() ) );
        }
        for ( std::size_t c = 0; c < items.size(); ++c )
        {
            const auto x = number( items[c] );
            if ( !x )
            {
                return fail( std::format( "not a number: '{}'", items[c] ) );
            }
            const auto j = static_cast< Eigen::Index >( c );
            current_.matrix( row_, j ) = *x;
            current_.matrix( j, row_ ) = *x;
        }
        ++row_;
        return {};
    }

    [[nodiscard]] std::expected< void, Error > covariance_keyword( const Assignment& a )
    {
        if ( a.key == "EPOCH" )
        {
            if ( auto ok = close_matrix(); !ok )
            {
                return ok;
            }
            const auto t = tag( a.key, a.value );
            if ( !t )
            {
                return std::unexpected{ t.error() };
            }
            current_ = OemCovariance{ .epoch = *t };
            matrix_ = true;
            row_ = 0;
            return {};
        }
        if ( a.key == "COV_REF_FRAME" )
        {
            if ( !matrix_ || row_ != 0 || !current_.frame.empty() )
            {
                return fail( "COV_REF_FRAME not after an EPOCH" );
            }
            current_.frame = std::string{ a.value };
            return {};
        }
        return fail( std::format( "unknown covariance keyword {}", a.key ) );
    }

    Oem oem_{};
    Block block_{ Block::Start };
    std::size_t n_{ 0 };
    std::set< std::string > seen_;
    bool matrix_{ false };
    Eigen::Index row_{ 0 };
    OemCovariance current_{};
};

// The writer's checks (spec 0017, "Writer"), apart from the lines' length and characters (checked on the text).
[[nodiscard]] inline std::optional< Error > check_header( const OemHeader& h )
{
    if ( h.version != "3.0" && h.version != "2.0" )
    {
        return error( std::format( "version '{}': 3.0 or 2.0 are written", h.version ) );
    }
    if ( h.version == "2.0" && ( !h.classification.empty() || !h.message_id.empty() ) )
    {
        return error( "CLASSIFICATION and MESSAGE_ID need version 3.0" );
    }
    if ( h.originator.empty() )
    {
        return error( "ORIGINATOR is empty" );
    }
    return std::nullopt;
}

[[nodiscard]] inline std::optional< Error > check_metadata( const OemMetadata& m, std::size_t states )
{
    const std::array< std::pair< std::string_view, const std::string* >, 5 > mandatory{
        { { "OBJECT_NAME", &m.object_name },
          { "OBJECT_ID", &m.object_id },
          { "CENTER_NAME", &m.center_name },
          { "REF_FRAME", &m.ref_frame },
          { "TIME_SYSTEM", &m.time_system } }
    };
    for ( const auto& [key, value] : mandatory )
    {
        if ( value->empty() )
        {
            return error( std::format( "{} is empty", key ) );
        }
    }
    if ( before( m.stop_time, m.start_time ) )
    {
        return error( "STOP_TIME before START_TIME" );
    }
    const auto inside = [&]( const std::optional< DateTime >& t )
    { return !t || ( !before( *t, m.start_time ) && !before( m.stop_time, *t ) ); };
    if ( !inside( m.useable_start_time ) || !inside( m.useable_stop_time ) )
    {
        return error( "a USEABLE time outside [START_TIME, STOP_TIME]" );
    }
    if ( !m.interpolation.empty() &&
         ( m.interpolation_degree < 1 || states < static_cast< std::size_t >( m.interpolation_degree ) + 1 ) )
    {
        return error(
            std::format(
                "INTERPOLATION_DEGREE {} with {} states: a degree >= 1 and at least degree + 1 states",
                m.interpolation_degree, states ) );
    }
    return std::nullopt;
}

[[nodiscard]] inline std::optional< Error > check_segment( const OemSegment& s, std::size_t index )
{
    const auto fail = [&]( std::string_view message )
    { return error( std::format( "segment {}: {}", index, message ) ); };
    if ( s.states.empty() )
    {
        return fail( "no states" );
    }
    if ( auto e = check_metadata( s.metadata, s.states.size() ) )
    {
        return fail( e->message );
    }
    const OemMetadata& m = s.metadata;
    if ( before( s.states.front().epoch, m.start_time ) || before( m.stop_time, s.states.back().epoch ) )
    {
        return fail( "states outside [START_TIME, STOP_TIME]" );
    }
    for ( std::size_t i = 0; i < s.states.size(); ++i )
    {
        const OemState& x = s.states[i];
        if ( ( i > 0 && !before( s.states[i - 1].epoch, x.epoch ) ) || !x.x.allFinite() ||
             ( x.acceleration && !x.acceleration->allFinite() ) )
        {
            return fail( std::format( "state {}: not after the one before, or not finite", i ) );
        }
    }
    for ( std::size_t i = 0; i < s.covariances.size(); ++i )
    {
        const OemCovariance& c = s.covariances[i];
        const double size = c.matrix.cwiseAbs().maxCoeff();
        if ( ( i > 0 && !before( s.covariances[i - 1].epoch, c.epoch ) ) || before( c.epoch, m.start_time ) ||
             before( m.stop_time, c.epoch ) || !c.matrix.allFinite() ||
             ( c.matrix - c.matrix.transpose() ).cwiseAbs().maxCoeff() > 1e-12 * size )
        {
            return fail(
                std::format(
                    "covariance {}: not after the one before, outside [START_TIME, STOP_TIME], not finite or not "
                    "symmetric",
                    i ) );
        }
    }
    return std::nullopt;
}

[[nodiscard]] inline std::optional< Error > check_text( const std::string& text )
{
    std::size_t n = 1;
    std::size_t first = 0;
    while ( first < text.size() )
    {
        const std::size_t end = std::min( text.find( '\n', first ), text.size() );
        const std::string_view line{ text.data() + first, end - first };
        if ( line.size() > max_line )
        {
            return error( std::format( "line {} has {} characters (at most {})", n, line.size(), max_line ) );
        }
        if ( std::ranges::any_of( line, []( char c ) { return c < ' ' || c > '~'; } ) )
        {
            return error( std::format( "line {} has a character that is not printable ASCII", n ) );
        }
        first = end + 1;
        ++n;
    }
    return std::nullopt;
}

class Writer
{
public:
    explicit Writer( int digits )
        : digits_{ digits }
    {
    }

    void keyword( std::string_view key, std::string_view value )
    {
        text_ += std::format( "{:<20} = {}\n", key, value );
    }

    void time( std::string_view key, const DateTime& t ) { keyword( key, time_tag( t, digits_ ) ); }

    void line( std::string_view s )
    {
        text_ += s;
        text_ += '\n';
    }

    void comments( std::span< const std::string > lines )
    {
        for ( const auto& c : lines )
        {
            line( "COMMENT " + c );
        }
    }

    void header( const OemHeader& h )
    {
        keyword( "CCSDS_OEM_VERS", h.version );
        comments( h.comments );
        if ( !h.classification.empty() )
        {
            keyword( "CLASSIFICATION", h.classification );
        }
        // 7.5.11: CREATION_DATE in UTC, with the time tags' fraction digits.
        time( "CREATION_DATE", h.creation_date );
        keyword( "ORIGINATOR", h.originator );
        if ( !h.message_id.empty() )
        {
            keyword( "MESSAGE_ID", h.message_id );
        }
    }

    void metadata( const OemMetadata& m )
    {
        line( "" );
        line( "META_START" );
        comments( m.comments );
        keyword( "OBJECT_NAME", m.object_name );
        keyword( "OBJECT_ID", m.object_id );
        keyword( "CENTER_NAME", m.center_name );
        keyword( "REF_FRAME", m.ref_frame );
        if ( m.ref_frame_epoch )
        {
            time( "REF_FRAME_EPOCH", *m.ref_frame_epoch );
        }
        keyword( "TIME_SYSTEM", m.time_system );
        time( "START_TIME", m.start_time );
        if ( m.useable_start_time )
        {
            time( "USEABLE_START_TIME", *m.useable_start_time );
        }
        if ( m.useable_stop_time )
        {
            time( "USEABLE_STOP_TIME", *m.useable_stop_time );
        }
        time( "STOP_TIME", m.stop_time );
        if ( !m.interpolation.empty() )
        {
            keyword( "INTERPOLATION", m.interpolation );
            keyword( "INTERPOLATION_DEGREE", std::format( "{}", m.interpolation_degree ) );
        }
        line( "META_STOP" );
    }

    void states( const OemSegment& s )
    {
        line( "" );
        comments( s.comments );
        for ( const auto& x : s.states )
        {
            std::string l = time_tag( x.epoch, digits_ );
            for ( int i = 0; i < 6; ++i )
            {
                l += ' ' + real( x.x[i] );
            }
            if ( x.acceleration.has_value() )
            {
                const Vec3d a = x.acceleration.value_or( Vec3d::Zero() );
                for ( int i = 0; i < 3; ++i )
                {
                    l += ' ' + real( a[i] );
                }
            }
            line( l );
        }
    }

    void covariances( const OemSegment& s )
    {
        if ( s.covariances.empty() )
        {
            return;
        }
        line( "" );
        line( "COVARIANCE_START" );
        comments( s.covariance_comments );
        for ( std::size_t k = 0; k < s.covariances.size(); ++k )
        {
            const OemCovariance& c = s.covariances[k];
            if ( k > 0 )
            {
                line( "" );
            }
            time( "EPOCH", c.epoch );
            if ( !c.frame.empty() )
            {
                keyword( "COV_REF_FRAME", c.frame );
            }
            for ( Eigen::Index i = 0; i < 6; ++i )
            {
                std::string l;
                for ( Eigen::Index j = 0; j <= i; ++j )
                {
                    l += ( j > 0 ? " " : "" ) + real( c.matrix( i, j ) );
                }
                line( l );
            }
        }
        line( "COVARIANCE_STOP" );
    }

    [[nodiscard]] std::string take() { return std::move( text_ ); }

private:
    int digits_;
    std::string text_;
};

} // namespace detail::oem_impl

// The message as KVN text (spec 0017, "Writer"); an error for what the standard forbids.
[[nodiscard]] inline std::expected< std::string, Error > format_oem( const Oem& oem, const OemFormat& format = {} )
{
    using namespace detail::oem_impl;
    if ( format.epoch_digits < 0 || format.epoch_digits > 9 )
    {
        return std::unexpected{ error( std::format( "epoch_digits {}: 0 .. 9", format.epoch_digits ) ) };
    }
    if ( auto e = check_header( oem.header ) )
    {
        return std::unexpected{ *e };
    }
    if ( oem.segments.empty() )
    {
        return std::unexpected{ error( "no segments" ) };
    }
    Writer w{ format.epoch_digits };
    w.header( oem.header );
    for ( std::size_t k = 0; k < oem.segments.size(); ++k )
    {
        const OemSegment& s = oem.segments[k];
        if ( auto e = check_segment( s, k ) )
        {
            return std::unexpected{ *e };
        }
        if ( upper( s.metadata.time_system ) != upper( oem.segments.front().metadata.time_system ) )
        {
            return std::unexpected{ error( std::format( "segment {}: TIME_SYSTEM differs (5.2.4.5)", k ) ) };
        }
        w.metadata( s.metadata );
        w.states( s );
        w.covariances( s );
    }
    std::string text = w.take();
    if ( auto e = check_text( text ) )
    {
        return std::unexpected{ *e };
    }
    return text;
}

// A message from KVN text, versions 1.0, 2.0 and 3.0 (spec 0017, "Reader"); errors name the line.
[[nodiscard]] inline std::expected< Oem, Error > parse_oem( std::string_view text )
{
    detail::oem_impl::Reader reader;
    std::size_t n = 0;
    std::size_t first = 0;
    while ( first < text.size() )
    {
        // 7.3.7: CR, LF, CR LF or LF CR end a line.
        std::size_t end = text.find_first_of( "\r\n", first );
        if ( end == std::string_view::npos )
        {
            end = text.size();
        }
        ++n;
        if ( auto ok = reader.line( n, text.substr( first, end - first ) ); !ok )
        {
            return std::unexpected{ ok.error() };
        }
        first = end + 1;
        if ( end + 1 < text.size() && text[end] != text[end + 1] && ( text[end + 1] == '\r' || text[end + 1] == '\n' ) )
        {
            ++first;
        }
    }
    return reader.finish( n );
}

[[nodiscard]] inline std::expected< Oem, Error > read_oem( const std::filesystem::path& path )
{
    std::ifstream in{ path, std::ios::binary };
    if ( !in )
    {
        return std::unexpected{ detail::oem_impl::error( std::format( "cannot open '{}'", path.string() ) ) };
    }
    const std::string text{ std::istreambuf_iterator< char >{ in }, std::istreambuf_iterator< char >{} };
    auto oem = parse_oem( text );
    if ( !oem )
    {
        return std::unexpected{ detail::oem_impl::error(
            std::format( "'{}': {}", path.string(), oem.error().message ) ) };
    }
    return oem;
}

[[nodiscard]] inline std::expected< void, Error > write_oem(
    const std::filesystem::path& path, const Oem& oem, const OemFormat& format = {} )
{
    const auto text = format_oem( oem, format );
    if ( !text )
    {
        return std::unexpected{ text.error() };
    }
    std::ofstream out{ path, std::ios::binary };
    out << *text;
    if ( !out )
    {
        return std::unexpected{ detail::oem_impl::error( std::format( "cannot write '{}'", path.string() ) ) };
    }
    return {};
}

// A time tag of the time system as text (7.5.10), as written.
[[nodiscard]] inline std::string format_time_tag( const DateTime& t, int digits = 6 )
{
    return detail::oem_impl::time_tag( t, digits );
}

[[nodiscard]] inline std::expected< DateTime, Error > parse_time_tag( std::string_view text )
{
    const auto t = detail::oem_impl::parse_time_tag( detail::oem_impl::trim( text ) );
    if ( !t )
    {
        return std::unexpected{ detail::oem_impl::error( std::format( "not a time tag: '{}'", text ) ) };
    }
    return *t;
}

// Eq. (1): a time tag of the time system as a TDB epoch (UTC, TAI, TT, GPS and TDB; upper or lower case).
[[nodiscard]] inline std::expected< Epoch< TimeScale::TDB >, Error > oem_epoch(
    const DateTime& tag, std::string_view time_system, const LeapSecondTable& leap_seconds = LeapSecondTable::iers() )
{
    using detail::oem_impl::error;
    const std::string s = detail::oem_impl::upper( time_system );
    const auto fail = [&]( TimeError e )
    { return std::unexpected{ error( std::format( "{} {}: {}", format_time_tag( tag ), s, describe( e ) ) ) }; };
    const auto tt = [&]() -> Expected< Epoch< TimeScale::TT >, TimeError >
    {
        if ( s == "UTC" )
        {
            const auto tai = utc_to_tai( tag, leap_seconds );
            return tai ? Expected< Epoch< TimeScale::TT >, TimeError >{ convert< TimeScale::TT >( *tai ) }
                       : Unexpected{ tai.error() };
        }
        if ( s == "TAI" )
        {
            return time_frames::detail::from_fixed_offset_scale< TimeScale::TT, TimeScale::TAI >( tag );
        }
        if ( s == "GPS" )
        {
            return time_frames::detail::from_fixed_offset_scale< TimeScale::TT, TimeScale::GPS >( tag );
        }
        return epoch_from_calendar< TimeScale::TT >( tag );
    };
    if ( s == "TDB" )
    {
        const auto t = epoch_from_calendar< TimeScale::TDB >( tag );
        if ( !t )
        {
            return fail( t.error() );
        }
        return *t;
    }
    if ( s != "UTC" && s != "TAI" && s != "TT" && s != "GPS" )
    {
        return std::unexpected{ error( std::format( "no conversion for the time system '{}'", time_system ) ) };
    }
    const auto t = tt();
    if ( !t )
    {
        return fail( t.error() );
    }
    return tdb_from_tt( *t );
}

// Eq. (1) back: a TDB epoch as a time tag of the time system (23:59:60 inside a UTC leap second).
[[nodiscard]] inline std::expected< DateTime, Error > oem_time_tag(
    const Epoch< TimeScale::TDB >& t, std::string_view time_system,
    const LeapSecondTable& leap_seconds = LeapSecondTable::iers() )
{
    using detail::oem_impl::error;
    const std::string s = detail::oem_impl::upper( time_system );
    if ( s == "TDB" )
    {
        return to_calendar( t );
    }
    const Epoch< TimeScale::TT > tt = tt_from_tdb( t );
    if ( s == "TT" )
    {
        return to_calendar( tt );
    }
    if ( s == "TAI" )
    {
        return to_calendar( convert< TimeScale::TAI >( tt ) );
    }
    if ( s == "GPS" )
    {
        return to_calendar( convert< TimeScale::GPS >( tt ) );
    }
    if ( s == "UTC" )
    {
        const auto utc = tai_to_utc( convert< TimeScale::TAI >( tt ), leap_seconds );
        if ( !utc )
        {
            return std::unexpected{ error( std::format( "{} as UTC: {}", t, describe( utc.error() ) ) ) };
        }
        return *utc;
    }
    return std::unexpected{ error( std::format( "no conversion for the time system '{}'", time_system ) ) };
}

// Spec 0017, "Interpolation": the state at the time tag by Lagrange interpolation of the segment's degree (LINEAR:
// 1) on the degree + 1 states around it, each component alone, in the barycentric form; the time tags as label seconds.
[[nodiscard]] inline std::expected< Vec6d, Error > interpolate( const OemSegment& s, const DateTime& tag )
{
    using namespace detail::oem_impl;
    const std::string method = upper( s.metadata.interpolation );
    if ( method != "LAGRANGE" && method != "LINEAR" )
    {
        return std::unexpected{ error(
            std::format(
                "interpolation '{}': LAGRANGE or LINEAR",
                method.empty() ? std::string{ "(none)" } : s.metadata.interpolation ) ) };
    }
    const int degree = method == "LINEAR" ? 1 : s.metadata.interpolation_degree;
    const auto nodes = static_cast< std::size_t >( degree ) + 1;
    if ( degree < 1 || s.states.size() < nodes )
    {
        return std::unexpected{ error(
            std::format( "degree {} with {} states", s.metadata.interpolation_degree, s.states.size() ) ) };
    }
    // The span of the states and of START_TIME .. STOP_TIME, with 1 us at the ends for the round trip of eq. (1).
    const DateTime& first = std::max( s.states.front().epoch, s.metadata.start_time, before );
    const DateTime& last = std::min( s.states.back().epoch, s.metadata.stop_time, before );
    const Duration slack = Duration::from_microseconds( 1 );
    const Duration label = time_frames::detail::calendar_offset( tag );
    if ( label < time_frames::detail::calendar_offset( first ) - slack ||
         time_frames::detail::calendar_offset( last ) + slack < label )
    {
        return std::unexpected{ error( std::format( "{} outside the segment's states", format_time_tag( tag ) ) ) };
    }
    // The first state after the tag; the window has the interval that ends there in its middle.
    const auto after =
        std::ranges::partition_point( s.states, [&]( const OemState& x ) { return !before( tag, x.epoch ); } );
    const auto upper_index = static_cast< std::size_t >( std::ranges::distance( s.states.begin(), after ) );
    const std::size_t want = upper_index > nodes / 2 ? upper_index - nodes / 2 : 0;
    const std::size_t lo = std::min( want, s.states.size() - nodes );
    const Duration origin = time_frames::detail::calendar_offset( s.states[lo].epoch );
    const double t = ( time_frames::detail::calendar_offset( tag ) - origin ).to_seconds();
    std::vector< double > x( nodes );
    for ( std::size_t j = 0; j < nodes; ++j )
    {
        x[j] = ( time_frames::detail::calendar_offset( s.states[lo + j].epoch ) - origin ).to_seconds();
        if ( x[j] == t )
        {
            return s.states[lo + j].x;
        }
    }
    Vec6d num = Vec6d::Zero();
    double den = 0.0;
    for ( std::size_t j = 0; j < nodes; ++j )
    {
        double w = 1.0;
        for ( std::size_t k = 0; k < nodes; ++k )
        {
            if ( k != j )
            {
                w /= x[j] - x[k];
            }
        }
        const double c = w / ( t - x[j] );
        num += c * s.states[lo + j].x;
        den += c;
    }
    return Vec6d{ num / den };
}

} // namespace lunorbit::time_frames
