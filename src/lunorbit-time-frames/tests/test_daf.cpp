// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// DAF container and SPK segment table (spec 0002: parser requirements, acceptance tests 5 and 7).
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <random>
#include <span>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/time_frames/daf.hpp"
#include "lunorbit/time_frames/spk.hpp"

#include "spk_test_support.hpp"

namespace lunorbit_unity_id
{

using lunorbit::time_frames::ByteOrder;
using lunorbit::time_frames::DafError;
using lunorbit::time_frames::DafImage;
using lunorbit::time_frames::SpkSegment;

namespace test = lunorbit::time_frames::test;

namespace
{

const std::vector< std::byte >& de432s()
{
    static const std::vector< std::byte > bytes{ test::read_file( LUNORBIT_DE432S_PATH ) };
    return bytes;
}

// Parses an image completely (file record and segment table); the first error, or ok.
DafError parse( std::span< const std::byte > bytes )
{
    const auto image{ DafImage::open( bytes ) };
    if ( !image )
    {
        return image.error();
    }
    std::array< SpkSegment, 32 > table{};
    const auto n{ lunorbit::time_frames::read_spk_segments( *image, table ) };
    return n ? DafError::Ok : n.error();
}

constexpr std::size_t summary_record_offset{ std::size_t{ 2 } * 1024 }; // de432s: FWARD = 3
constexpr std::size_t first_summary_offset{ summary_record_offset + 24 };

} // namespace

TEST_CASE( "de432s: file record and segment table", "[daf][spk]" )
{
    REQUIRE( de432s().size() == 10895360 );
    const auto image{ DafImage::open( de432s() ) };
    REQUIRE( image );
    CHECK( image->byte_order() == ByteOrder::Little );
    CHECK( image->nd() == 2 );
    CHECK( image->ni() == 6 );
    CHECK( image->is_kind( "SPK " ) );
    CHECK( image->first_summary_record() == 3 );

    const auto count{ lunorbit::time_frames::read_spk_segments( *image, {} ) };
    REQUIRE( count );
    REQUIRE( *count == 14 );
    std::vector< SpkSegment > table( *count );
    REQUIRE( lunorbit::time_frames::read_spk_segments( *image, table ) );

    // Values from the summary dump (oracle/README.md); Mercury barycentre, Moon, Earth.
    const SpkSegment& mercury{ table[0] };
    CHECK( mercury.target == 1 );
    CHECK( mercury.center == 0 );
    CHECK( mercury.frame == 1 );
    CHECK( mercury.type == 2 );
    CHECK( mercury.first == 513 );
    CHECK( mercury.last == 201508 );
    CHECK( mercury.start == -1579435200.0 );
    CHECK( mercury.end == 1577966400.0 );
    CHECK( mercury.init == -1579435200.0 );
    CHECK( mercury.intlen == 691200.0 );
    CHECK( mercury.rsize == 44 );
    CHECK( mercury.n_records == 4568 );
    CHECK( mercury.n_coefficients == 14 );
    CHECK( mercury.status == DafError::Ok );
    CHECK( table[10].target == 301 );
    CHECK( table[10].center == 3 );
    CHECK( table[10].n_coefficients == 13 );
    CHECK( table[10].intlen == 345600.0 );
    CHECK( table[11].target == 399 );
    CHECK( table[13].target == 299 );
    CHECK( table[13].n_records == 1 );

    std::array< SpkSegment, 5 > small{};
    const auto too_small{ lunorbit::time_frames::read_spk_segments( *image, small ) };
    REQUIRE( !too_small );
    CHECK( too_small.error() == DafError::TableTooSmall );
}

TEST_CASE( "Malformed images are rejected with the right error (spec 0002 test 7)", "[daf][spk]" )
{
    REQUIRE( parse( de432s() ) == DafError::Ok );
    const auto mutated = [&]( auto change )
    {
        std::vector< std::byte > b{ de432s() };
        change( b );
        return parse( b );
    };
    constexpr auto le{ ByteOrder::Little };

    CHECK( parse( std::span{ de432s() }.first( 1000 ) ) == DafError::ImageSize );
    CHECK( parse( std::span< const std::byte >{} ) == DafError::ImageSize );
    CHECK(
        parse( std::span{ de432s() }.first( std::size_t{ 100 } * 1024 ) ) ==
        DafError::BadFileRecord ); // truncated: FREE
    CHECK(
        mutated(
            [&]( auto& b )
            {
                b.resize( std::size_t{ 100 } * 1024 ); // truncated, with a consistent FREE pointer
                test::put_int32( b, 84, 100 * 128, le );
            } ) == DafError::SegmentOutOfRange );
    CHECK( mutated( []( auto& b ) { test::put_bytes( b, 0, "NAIF/DAF" ); } ) == DafError::NotADaf );
    CHECK( mutated( []( auto& b ) { test::put_bytes( b, 0, "DAF/PCK " ); } ) == DafError::NotAnSpk );
    CHECK( mutated( []( auto& b ) { test::put_bytes( b, 88, "VAX-GFLT" ); } ) == DafError::UnsupportedFormat );
    CHECK( mutated( [&]( auto& b ) { test::put_int32( b, 8, 3, le ); } ) == DafError::BadNdNi );
    CHECK( mutated( [&]( auto& b ) { test::put_int32( b, 12, 200, le ); } ) == DafError::BadNdNi );
    CHECK( mutated( []( auto& b ) { b[699 + 9] = std::byte{ '\r' }; } ) == DafError::FtpCorrupted );
    CHECK( mutated( [&]( auto& b ) { test::put_int32( b, 76, 0, le ); } ) == DafError::BadFileRecord );
    CHECK( mutated( [&]( auto& b ) { test::put_int32( b, 76, 1000000, le ); } ) == DafError::BadFileRecord );

    // Summary list: cycle (next = itself), next out of range, count out of range.
    CHECK(
        mutated( [&]( auto& b ) { test::put_double( b, summary_record_offset, 3.0, le ); } ) ==
        DafError::SummaryListCycle );
    CHECK(
        mutated( [&]( auto& b ) { test::put_double( b, summary_record_offset, 99999.0, le ); } ) ==
        DafError::SummaryRecordOutOfRange );
    CHECK(
        mutated( [&]( auto& b ) { test::put_double( b, summary_record_offset + 16, 26.0, le ); } ) ==
        DafError::BadSummaryCount );
    CHECK(
        mutated( [&]( auto& b ) { test::put_double( b, summary_record_offset + 16, 2.5, le ); } ) ==
        DafError::BadSummaryCount );

    // Segment addresses and directory of the first segment (Mercury barycentre: words 513..201508).
    CHECK(
        mutated( [&]( auto& b ) { test::put_int32( b, first_summary_offset + 36, 2000000, le ); } ) ==
        DafError::SegmentOutOfRange );
    CHECK(
        mutated( [&]( auto& b ) { test::put_int32( b, first_summary_offset + 32, 0, le ); } ) ==
        DafError::SegmentOutOfRange );
    CHECK(
        mutated( [&]( auto& b ) { test::put_double( b, ( 201508 - 1 ) * 8, 4567.0, le ); } ) ==
        DafError::BadDirectory ); // N
    CHECK(
        mutated( [&]( auto& b ) { test::put_double( b, ( 201507 - 1 ) * 8, 45.0, le ); } ) ==
        DafError::BadDirectory ); // RSIZE
    CHECK(
        mutated( [&]( auto& b ) { test::put_double( b, ( 201506 - 1 ) * 8, -1.0, le ); } ) ==
        DafError::BadDirectory ); // INTLEN
    CHECK(
        mutated( [&]( auto& b ) { test::put_double( b, ( 513 + 44 * 7 + 1 - 1 ) * 8, 0.0, le ); } ) ==
        DafError::BadRecord ); // RADIUS of record 7
    CHECK(
        mutated(
            [&]( auto& b )
            {
                test::put_double( b, ( 513 + 44 * 9 + 5 - 1 ) * 8, std::numeric_limits< double >::quiet_NaN(), le );
            } ) == DafError::NonfiniteCoefficients );
}

TEST_CASE( "Random corruption of file and summary records never reads out of bounds", "[daf][spk]" )
{
    // A light fuzz pass (the full fuzz target is ADR-0021 work); run under ASan/UBSan in the asan preset.
    std::mt19937_64 rng{ 47 };
    std::uniform_int_distribution< std::size_t > where{ 0, 3 * 1024 - 1 };
    std::uniform_int_distribution< int > value{ 0, 255 };
    std::vector< std::byte > b{ de432s() };
    std::size_t rejected{ 0 };
    for ( int trial{ 0 }; trial < 300; ++trial )
    {
        b = de432s();
        for ( int k{ 0 }; k < 4; ++k )
        {
            b[where( rng )] = static_cast< std::byte >( value( rng ) );
        }
        rejected += parse( b ) == DafError::Ok ? 0U : 1U;
    }
    CHECK( rejected > 0 );
}

TEST_CASE( "Big-endian images give bitwise identical states (spec 0002 test 5)", "[daf][spk]" )
{
    const std::vector< std::byte > big{ test::to_big_endian( de432s() ) };
    const auto li{ DafImage::open( de432s() ) };
    const auto bi{ DafImage::open( big ) };
    REQUIRE( li );
    REQUIRE( bi );
    CHECK( bi->byte_order() == ByteOrder::Big );
    std::array< SpkSegment, 14 > lt{};
    std::array< SpkSegment, 14 > bt{};
    REQUIRE( lunorbit::time_frames::read_spk_segments( *li, lt ) );
    REQUIRE( lunorbit::time_frames::read_spk_segments( *bi, bt ) );

    std::mt19937_64 rng{ 53 };
    std::uniform_real_distribution< double > t{ -1.5e9, 1.5e9 };
    for ( std::size_t k{ 0 }; k < lt.size(); ++k )
    {
        CHECK( lt[k].target == bt[k].target );
        CHECK( lt[k].first == bt[k].first );
        CHECK( lt[k].n_records == bt[k].n_records );
        for ( int i{ 0 }; i < 50; ++i )
        {
            const double et{ t( rng ) };
            const auto a{ lunorbit::time_frames::evaluate_spk_segment( *li, lt[k], et, 0.0 ) };
            const auto b{ lunorbit::time_frames::evaluate_spk_segment( *bi, bt[k], et, 0.0 ) };
            REQUIRE( a );
            REQUIRE( b );
            for ( std::size_t c{ 0 }; c < 6; ++c )
            {
                CHECK( std::bit_cast< std::uint64_t >( ( *a )[c] ) == std::bit_cast< std::uint64_t >( ( *b )[c] ) );
            }
        }
    }
}

} // namespace lunorbit_unity_id
