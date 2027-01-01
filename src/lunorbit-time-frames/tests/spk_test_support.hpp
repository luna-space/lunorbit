// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Test helpers for the DAF/SPK reader (spec 0002): file loading, a minimal in-memory SPK writer for
// synthetic kernels, little- to big-endian conversion, and the SPICE reference data reader.
#include <array>
#include <bit>
#include <charconv>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <span>
#include <string>
#include <string_view>
#include <vector>

#include "lunorbit/time_frames/daf.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/spk.hpp"

namespace lunorbit::time_frames::test
{

inline std::vector< std::byte > read_file( const std::string& path )
{
    std::ifstream in{ path, std::ios::binary | std::ios::ate };
    const std::streamsize size{ in.tellg() };
    std::vector< std::byte > bytes( static_cast< std::size_t >( size < 0 ? 0 : size ) );
    in.seekg( 0 );
    in.read( reinterpret_cast< char* >( bytes.data() ), size ); // NOLINT(*-reinterpret-cast)
    return bytes;
}

// The image in a static buffer, as on board (spec 0002, acceptance test 8): no heap for the image.
inline std::span< const std::byte > load_static( const std::string& path )
{
    static std::array< std::byte, std::size_t{ 16 } << 20 > buffer{};
    std::ifstream in{ path, std::ios::binary };
    in.read( reinterpret_cast< char* >( buffer.data() ), static_cast< std::streamsize >( buffer.size() ) ); // NOLINT
    return std::span< const std::byte >{ buffer.data(), static_cast< std::size_t >( in.gcount() ) };
}

// The TDB epoch of an SPK/SPICE ET value (seconds from 2000-01-01T12:00:00 TDB, spec 0006 eq. (12)), rounded
// to attoseconds: exact for whole seconds plus up to 18 binary fraction digits.
inline Epoch< TimeScale::TDB > at_et( double et )
{
    return epoch_from_spk_time( et ).value();
}

// ---- writing ------------------------------------------------------------------------------------------

inline void put_bytes( std::vector< std::byte >& out, std::size_t offset, std::string_view text )
{
    for ( std::size_t k{ 0 }; k < text.size(); ++k )
    {
        out[offset + k] = static_cast< std::byte >( text[k] );
    }
}

template< class U >
void put_raw( std::vector< std::byte >& out, std::size_t offset, U value, ByteOrder order )
{
    const bool swap{ ( order == ByteOrder::Little ) != ( std::endian::native == std::endian::little ) };
    const U v{ swap ? std::byteswap( value ) : value };
    const auto raw{ std::bit_cast< std::array< std::byte, sizeof( U ) > >( v ) };
    for ( std::size_t k{ 0 }; k < sizeof( U ); ++k )
    {
        out[offset + k] = raw[k];
    }
}

inline void put_int32( std::vector< std::byte >& out, std::size_t offset, std::int32_t value, ByteOrder order )
{
    put_raw( out, offset, std::bit_cast< std::uint32_t >( value ), order );
}

inline void put_double( std::vector< std::byte >& out, std::size_t offset, double value, ByteOrder order )
{
    put_raw( out, offset, std::bit_cast< std::uint64_t >( value ), order );
}

// A segment for the test writer: descriptor and its data words (records plus directory).
struct TestSegment
{
    std::int32_t target{};
    std::int32_t center{};
    std::int32_t frame{ 1 };
    std::int32_t type{ 2 };
    double start{};
    double end{};
    std::vector< double > data;
};

// Type 2 (components = 3) or type 3 (components = 6) data: n records of interval intlen from init;
// coefficient( record, component, k ) gives the coefficients.
template< class F >
std::vector< double > chebyshev_data(
    double init, double intlen, std::size_t n, std::size_t k, std::size_t components, F coefficient )
{
    std::vector< double > data;
    for ( std::size_t r{ 0 }; r < n; ++r )
    {
        data.push_back( init + ( static_cast< double >( r ) + 0.5 ) * intlen ); // MID
        data.push_back( 0.5 * intlen );                                         // RADIUS
        for ( std::size_t c{ 0 }; c < components; ++c )
        {
            for ( std::size_t j{ 0 }; j < k; ++j )
            {
                data.push_back( coefficient( r, c, j ) );
            }
        }
    }
    data.push_back( init );
    data.push_back( intlen );
    data.push_back( static_cast< double >( 2 + components * k ) );
    data.push_back( static_cast< double >( n ) );
    return data;
}

// Minimal SPK writer, or binary PCK writer (`pck`: NI = 5, the summary's integers the frame's class id in `target`,
// the reference frame, the type and the addresses; spec 0034): file record, one summary record (record 2), one name
// record (3), data from record 4. Up to 25 segments.
inline std::vector< std::byte > write_spk( std::span< const TestSegment > segments, ByteOrder order, bool pck = false )
{
    constexpr std::size_t data_start_word{ 3 * daf_record_words + 1 };
    std::size_t words{ data_start_word - 1 };
    for ( const auto& s : segments )
    {
        words += s.data.size();
    }
    const std::size_t records{ ( words + daf_record_words - 1 ) / daf_record_words };
    std::vector< std::byte > out( records * daf_record_bytes ); // ( n ): n zero bytes

    put_bytes( out, 0, pck ? "DAF/PCK " : "DAF/SPK " );
    put_int32( out, 8, 2, order );
    put_int32( out, 12, pck ? 5 : 6, order );
    put_bytes( out, 16, std::string( 60, ' ' ) );
    put_int32( out, 76, 2, order );
    put_int32( out, 80, 2, order );
    put_int32( out, 84, static_cast< std::int32_t >( words + 1 ), order );
    put_bytes( out, 88, order == ByteOrder::Little ? "LTL-IEEE" : "BIG-IEEE" );
    for ( std::size_t k{ 0 }; k < daf_ftp_string.size(); ++k )
    {
        out[699 + k] = static_cast< std::byte >( daf_ftp_string[k] );
    }

    const std::size_t summary{ daf_record_bytes };
    put_double( out, summary, 0.0, order );
    put_double( out, summary + 8, 0.0, order );
    put_double( out, summary + 16, static_cast< double >( segments.size() ), order );
    put_bytes( out, 2 * daf_record_bytes, std::string( 40 * segments.size(), ' ' ) );
    std::size_t address{ data_start_word };
    for ( std::size_t k{ 0 }; k < segments.size(); ++k )
    {
        const auto& s{ segments[k] };
        const std::size_t o{ summary + 24 + k * 40 };
        put_double( out, o, s.start, order );
        put_double( out, o + 8, s.end, order );
        const auto first{ static_cast< std::int32_t >( address ) };
        const auto last{ static_cast< std::int32_t >( address + s.data.size() - 1 ) };
        const std::array< std::int32_t, 6 > ints{
            pck ? std::array< std::int32_t, 6 >{ s.target, s.frame, s.type, first, last, 0 }
                : std::array< std::int32_t, 6 >{ s.target, s.center, s.frame, s.type, first, last }
        };
        for ( std::size_t j{ 0 }; j < ( pck ? 5U : 6U ); ++j )
        {
            put_int32( out, o + 16 + 4 * j, ints[j], order );
        }
        for ( std::size_t j{ 0 }; j < s.data.size(); ++j )
        {
            put_double( out, ( address - 1 + j ) * 8, s.data[j], order );
        }
        address += s.data.size();
    }
    return out;
}

// Converts a little-endian DAF image to big-endian (spec 0002, acceptance test 5): file-record
// integers, summary records (control doubles, summary doubles and packed integers) and all data words
// are swapped; comment and name records (characters) are copied.
inline std::vector< std::byte > to_big_endian( std::span< const std::byte > little )
{
    const auto image{ DafImage::open( little ) };
    std::vector< std::byte > out( little.begin(), little.end() );
    const auto swap8 = [&]( std::size_t offset )
    { put_double( out, offset, image->double_at( offset ), ByteOrder::Big ); };
    const auto swap4 = [&]( std::size_t offset )
    { put_int32( out, offset, image->int32_at( offset ), ByteOrder::Big ); };
    for ( const std::size_t o : { 8U, 12U, 76U, 80U, 84U } )
    {
        swap4( o );
    }
    put_bytes( out, 88, "BIG-IEEE" );

    std::vector< char > kind( image->records() + 1, 'd' ); // d: data, c: characters, s: summary
    for ( std::size_t r{ 2 }; r < image->first_summary_record(); ++r )
    {
        kind[r] = 'c';
    }
    const std::size_t summary_words{ image->nd() + ( image->ni() + 1 ) / 2 };
    for ( std::size_t r{ image->first_summary_record() }; r != 0; )
    {
        kind[r] = 's';
        kind[r + 1] = 'c'; // name record
        const std::size_t base{ ( r - 1 ) * daf_record_bytes };
        const auto n{ static_cast< std::size_t >( image->double_at( base + 16 ) ) };
        for ( std::size_t w{ 0 }; w < 3; ++w )
        {
            swap8( base + 8 * w );
        }
        for ( std::size_t k{ 0 }; k < n; ++k )
        {
            const std::size_t s{ base + 24 + k * summary_words * 8 };
            for ( std::size_t j{ 0 }; j < image->nd(); ++j )
            {
                swap8( s + 8 * j );
            }
            for ( std::size_t j{ 0 }; j < image->ni(); ++j )
            {
                swap4( s + 8 * image->nd() + 4 * j );
            }
        }
        r = static_cast< std::size_t >( image->double_at( base ) );
    }
    for ( std::size_t r{ 2 }; r <= image->records(); ++r )
    {
        if ( kind[r] == 'd' )
        {
            for ( std::size_t w{ 0 }; w < daf_record_words; ++w )
            {
                swap8( ( r - 1 ) * daf_record_bytes + 8 * w );
            }
        }
    }
    return out;
}

// ---- SPICE reference data (oracle/independent/gen_spk_reference.py) ---------------------------------

struct ReferenceState
{
    std::int32_t target{};
    std::int32_t center{};
    double et{};
    std::array< double, 6 > state{};
};

inline std::vector< ReferenceState > read_reference( const std::string& path )
{
    std::vector< ReferenceState > out;
    std::ifstream in{ path };
    std::string line;
    while ( std::getline( in, line ) )
    {
        if ( line.empty() || line[0] == '#' )
        {
            continue;
        }
        ReferenceState r{};
        const char* p{ line.data() };
        const char* end{ line.data() + line.size() };
        const auto skip = [&]
        {
            while ( p < end && *p == ' ' )
            {
                ++p;
            }
        };
        skip();
        p = std::from_chars( p, end, r.target ).ptr;
        skip();
        p = std::from_chars( p, end, r.center ).ptr;
        skip();
        p = std::from_chars( p, end, r.et ).ptr;
        for ( auto& v : r.state )
        {
            skip();
            p = std::from_chars( p, end, v ).ptr;
        }
        out.push_back( r );
    }
    return out;
}

} // namespace lunorbit::time_frames::test
