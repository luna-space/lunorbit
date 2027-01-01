// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// SPK chains resolved into blocks (spec 0007, "Points"; acceptance test 2): pair states are bitwise equal to
// spk_state at random epochs and at segment and record boundaries; the blocks cover the span without gaps.
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <random>
#include <span>
#include <utility>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/math/dual.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/spk_chains.hpp"
#include "lunorbit/time_frames/host/spk_kernels.hpp"
#include "lunorbit/time_frames/spk.hpp"
#include "lunorbit/time_frames/spk_chain.hpp"

#include "spk_test_support.hpp"

namespace lunorbit_unity_id
{

using lunorbit::time_frames::ByteOrder;
using lunorbit::time_frames::ChainBlock;
using lunorbit::time_frames::ChainLink;
using lunorbit::time_frames::ChainTable;
using lunorbit::time_frames::DafError;
using lunorbit::time_frames::Epoch;
using lunorbit::time_frames::PointPair;
using lunorbit::time_frames::SpkKernels;
using lunorbit::time_frames::TimeScale;
using lunorbit::time_frames::test::at_et;
using lunorbit::time_frames::test::chebyshev_data;
using lunorbit::time_frames::test::TestSegment;
using lunorbit::time_frames::test::write_spk;

namespace
{

using D1 = lunorbit::math::Dual< double, lunorbit::math::Static< 1 > >;

// A type 2 segment with smooth, segment-specific coefficients (so that every segment gives different states).
TestSegment segment( std::int32_t target, std::int32_t center, double start, double end, std::size_t n, double seed )
{
    TestSegment s{ .target = target, .center = center, .frame = 1, .type = 2, .start = start, .end = end, .data = {} };
    const double intlen = ( end - start ) / static_cast< double >( n );
    s.data = chebyshev_data(
        start, intlen, n, 4, 3,
        [seed]( std::size_t r, std::size_t c, std::size_t k )
        {
            return seed + ( 10.0 * static_cast< double >( r ) ) +
                   ( 0.37 * static_cast< double >( c + 1 ) / static_cast< double >( k + 1 ) );
        } );
    return s;
}

struct Resolved
{
    std::vector< ChainBlock > blocks;
    std::vector< ChainLink > links;
    PointPair pair{};

    [[nodiscard]] ChainTable table( const SpkKernels& k ) const
    {
        return ChainTable{ .images = k.images(), .segments = k.segments(), .blocks = blocks, .links = links };
    }
};

Resolved resolve( const SpkKernels& k, std::int32_t target, std::int32_t center, double et0, double et1 )
{
    Resolved r;
    const auto pair =
        lunorbit::time_frames::resolve_point_pair( k.segments(), target, center, et0, et1, r.blocks, r.links );
    REQUIRE( pair );
    r.pair = *pair;
    return r;
}

// pair_state equals spk_state bitwise (double, and a dual in dt), or both fail.
bool same_state( const SpkKernels& k, const Resolved& r, const Epoch< TimeScale::TDB >& t_ref, double dt )
{
    const auto expected =
        lunorbit::time_frames::spk_state( k.images(), k.segments(), r.pair.target, r.pair.center, t_ref, dt );
    const auto actual = lunorbit::time_frames::pair_state( r.table( k ), r.pair, t_ref, dt );
    D1 dual_dt{ dt };
    dual_dt.d[0] = 1.0;
    const auto expected_d =
        lunorbit::time_frames::spk_state( k.images(), k.segments(), r.pair.target, r.pair.center, t_ref, dual_dt );
    const auto actual_d = lunorbit::time_frames::pair_state( r.table( k ), r.pair, t_ref, dual_dt );
    if ( !expected || !expected_d )
    {
        return !actual && !actual_d;
    }
    if ( !actual || !actual_d )
    {
        return false;
    }
    for ( std::size_t i = 0; i < 6; ++i )
    {
        if ( ( *actual )[i] != ( *expected )[i] || ( *actual_d )[i].v != ( *expected_d )[i].v ||
             ( *actual_d )[i].d[0] != ( *expected_d )[i].d[0] )
        {
            return false;
        }
    }
    return true;
}

// The blocks start at et0, end at et1 and touch each other.
bool contiguous( const Resolved& r, double et0, double et1 )
{
    const std::span< const ChainBlock > b = std::span{ r.blocks }.subspan( r.pair.first_block, r.pair.block_count );
    const std::size_t n = b.size();
    if ( n == 0 || b[0].start != et0 || b[n - 1].end != et1 || !b[n - 1].end_inclusive )
    {
        return false;
    }
    for ( std::size_t k = 1; k < n; ++k )
    {
        if ( b[k].start != b[k - 1].end )
        {
            return false;
        }
    }
    return true;
}

} // namespace

TEST_CASE( "Chain blocks: chains that change inside the span, point blocks (spec 0007 test 2)", "[spk][chain]" )
{
    // The DE layout (3 w.r.t. 0, 301 and 399 w.r.t. 3) with changes; at a shared boundary the later segment in
    // the file wins (SPICE precedence):
    // - 3: [400, 1000] then [0, 400] (the left segment owns ET 400);
    // - 301: [0, 600] then [600, 1000] (the right segment owns ET 600);
    // - 399: [600, 1000] then [0, 600] (the left segment owns ET 600), and a direct 399 w.r.t. 0 segment over
    //   [250, 350], which the chain takes inside it;
    // - at ET 600, 301 w.r.t. 399 combines 301's right segment with 399's left one: the chain of neither
    //   neighbour, a point block.
    const std::vector< TestSegment > segments{
        segment( 3, 0, 400.0, 1000.0, 3, 1000.0 ),   //
        segment( 3, 0, 0.0, 400.0, 2, 2000.0 ),      //
        segment( 301, 3, 0.0, 600.0, 6, 10.0 ),      //
        segment( 301, 3, 600.0, 1000.0, 4, 20.0 ),   //
        segment( 399, 3, 600.0, 1000.0, 2, -3.0 ),   //
        segment( 399, 3, 0.0, 600.0, 6, -1.0 ),      //
        segment( 399, 0, 250.0, 350.0, 1, -1000.0 ), // direct
    };
    SpkKernels k;
    REQUIRE( k.load_image( write_spk( segments, ByteOrder::Little ), "synthetic" ) );

    const double et0 = 0.0;
    const double et1 = 1000.0;
    for ( const auto& [target, center] : { std::pair{ 301, 399 }, std::pair{ 399, 301 }, std::pair{ 301, 0 },
                                           std::pair{ 0, 399 }, std::pair{ 3, 399 } } )
    {
        const Resolved r = resolve( k, target, center, et0, et1 );
        CHECK( contiguous( r, et0, et1 ) );

        std::vector< double > epochs{ 0.0, 1000.0, 250.0, 350.0, 400.0, 600.0, 200.0, 800.0 };
        for ( const double b : { 250.0, 350.0, 400.0, 600.0, 1000.0 } )
        {
            epochs.push_back( std::nextafter( b, -1e9 ) );
            epochs.push_back( std::nextafter( b, 1e9 ) );
        }
        std::mt19937_64 rng{ 42 };
        std::uniform_real_distribution< double > uniform{ et0, et1 };
        for ( int i = 0; i < 2000; ++i )
        {
            epochs.push_back( uniform( rng ) );
        }
        int failures = 0;
        for ( const double et : epochs )
        {
            // The epoch as a whole-second reference and an offset, and as one epoch.
            const double whole = std::floor( et );
            failures += same_state( k, r, at_et( whole ), et - whole ) ? 0 : 1;
            failures += same_state( k, r, at_et( et ), 0.0 ) ? 0 : 1;
        }
        CHECK( failures == 0 );
    }

    // 301 w.r.t. 399 has a point block at 600.
    const Resolved r = resolve( k, 301, 399, et0, et1 );
    bool point_block = false;
    for ( std::size_t b = 0; b < r.pair.block_count; ++b )
    {
        const ChainBlock& block = r.blocks[r.pair.first_block + b];
        point_block = point_block || ( block.start == 600.0 && block.end == 600.0 );
    }
    CHECK( point_block );

    // Outside the resolved interval: no block.
    const Resolved part = resolve( k, 301, 399, 100.0, 500.0 );
    CHECK( contiguous( part, 100.0, 500.0 ) );
    CHECK(
        lunorbit::time_frames::pair_state( part.table( k ), part.pair, at_et( 99.0 ), 0.0 ).error() ==
        DafError::NoCoverage );
    CHECK(
        lunorbit::time_frames::pair_state( part.table( k ), part.pair, at_et( 500.0 ), 1e-6 ).error() ==
        DafError::NoCoverage );
    CHECK( lunorbit::time_frames::pair_state( part.table( k ), part.pair, at_et( 500.0 ), 0.0 ) );

    // A span not covered by the files fails.
    std::vector< ChainBlock > blocks;
    std::vector< ChainLink > links;
    CHECK( !lunorbit::time_frames::resolve_point_pair( k.segments(), 301, 399, -10.0, 100.0, blocks, links ) );
    CHECK( !lunorbit::time_frames::resolve_point_pair( k.segments(), 499, 399, 0.0, 100.0, blocks, links ) );
    CHECK( blocks.empty() );
    CHECK( links.empty() );
}

TEST_CASE( "Chain blocks on DE432: random epochs and record boundaries (spec 0007 test 2)", "[spk][chain]" )
{
    SpkKernels k;
    REQUIRE( k.load_file( LUNORBIT_DE432S_PATH ) );
    // 2026-01-01 to 2027-01-01 TDB, in ET.
    const double et0 = 820'540'800.0 - 43'200.0;
    const double et1 = et0 + ( 365.0 * 86'400.0 );
    for ( const auto& [target, center] : { std::pair{ 301, 399 }, std::pair{ 10, 399 }, std::pair{ 399, 10 },
                                           std::pair{ 5, 399 }, std::pair{ 301, 10 } } )
    {
        const Resolved r = resolve( k, target, center, et0, et1 );
        CHECK( contiguous( r, et0, et1 ) );
        std::vector< double > epochs;
        // Record boundaries of every segment the pair uses, inside the span.
        for ( const ChainLink& link : r.links )
        {
            const auto& s = k.segments()[link.segment];
            const auto first = static_cast< std::int64_t >( std::ceil( ( et0 - s.init ) / s.intlen ) );
            for ( std::int64_t j = first; epochs.size() < 4000; ++j )
            {
                const double b = s.init + ( static_cast< double >( j ) * s.intlen );
                if ( b > et1 )
                {
                    break;
                }
                epochs.push_back( b );
                epochs.push_back( std::nextafter( b, -std::numeric_limits< double >::infinity() ) );
            }
        }
        std::mt19937_64 rng{ 7 };
        std::uniform_real_distribution< double > uniform{ et0, et1 };
        for ( int i = 0; i < 1000; ++i )
        {
            epochs.push_back( uniform( rng ) );
        }
        int failures = 0;
        for ( const double et : epochs )
        {
            if ( et < et0 || et > et1 )
            {
                continue;
            }
            const double whole = std::floor( et );
            failures += same_state( k, r, at_et( whole ), et - whole ) ? 0 : 1;
        }
        CHECK( failures == 0 );
    }
}

TEST_CASE( "Pair positions equal the position part of pair states, bit for bit", "[spk][chain]" )
{
    SpkKernels k;
    REQUIRE( k.load_file( LUNORBIT_DE432S_PATH ) );
    const double et0 = 820'540'800.0 - 43'200.0;
    const double et1 = et0 + ( 30.0 * 86'400.0 );
    std::mt19937_64 rng{ 11 };
    std::uniform_real_distribution< double > uniform{ et0, et1 };
    for ( const auto& [target, center] : { std::pair{ 301, 399 }, std::pair{ 10, 399 } } )
    {
        const Resolved r = resolve( k, target, center, et0, et1 );
        int failures = 0;
        for ( int i = 0; i < 500; ++i )
        {
            const double et = uniform( rng );
            const double whole = std::floor( et );
            D1 dt{ et - whole };
            dt.d[0] = 1.0;
            const auto state = lunorbit::time_frames::pair_state( r.table( k ), r.pair, at_et( whole ), dt );
            const auto position = lunorbit::time_frames::pair_position( r.table( k ), r.pair, at_et( whole ), dt );
            REQUIRE( state );
            REQUIRE( position );
            for ( std::size_t c = 0; c < 3; ++c )
            {
                failures +=
                    ( *state )[c].v == ( *position )[c].v && ( *state )[c].d[0] == ( *position )[c].d[0] ? 0 : 1;
            }
        }
        CHECK( failures == 0 );
    }
}

} // namespace lunorbit_unity_id
