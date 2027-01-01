// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Resolving SPK chains into blocks (spec 0007, "Points"), tier H: run once when a model is built.
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <format>
#include <span>
#include <string>
#include <utility>
#include <vector>

#include "lunorbit/host/error.hpp"
#include "lunorbit/time_frames/daf.hpp"
#include "lunorbit/time_frames/spk.hpp"
#include "lunorbit/time_frames/spk_chain.hpp"

namespace lunorbit::time_frames
{

namespace detail
{

// The links spk_state uses at ET t: the target's hops (+1), then the centre's (-1), up to their common node.
inline Expected< std::vector< ChainLink >, DafError > chain_links(
    std::span< const SpkSegment > table, std::int32_t target, std::int32_t center, double t )
{
    SpkChain a{};
    SpkChain b{};
    if ( const DafError e = follow_chain( table, target, t, a ); e != DafError::Ok )
    {
        return Unexpected{ e };
    }
    if ( const DafError e = follow_chain( table, center, t, b ); e != DafError::Ok )
    {
        return Unexpected{ e };
    }
    const CommonNode common = lowest_common_node( a, b );
    if ( !common.found )
    {
        return Unexpected{ DafError::NoCoverage };
    }
    std::vector< ChainLink > links;
    links.reserve( common.hops_a + common.hops_b );
    for ( std::size_t h = 0; h < common.hops_a; ++h )
    {
        links.push_back( ChainLink{ .sign = 1.0, .segment = static_cast< std::uint32_t >( a.segment[h] ) } );
    }
    for ( std::size_t h = 0; h < common.hops_b; ++h )
    {
        links.push_back( ChainLink{ .sign = -1.0, .segment = static_cast< std::uint32_t >( b.segment[h] ) } );
    }
    return links;
}

inline bool same_links( const std::vector< ChainLink >& a, const std::vector< ChainLink >& b )
{
    return std::ranges::equal(
        a, b, []( const ChainLink& x, const ChainLink& y ) { return x.segment == y.segment && x.sign == y.sign; } );
}

// The interval's ends and every segment boundary inside it, sorted.
inline std::vector< double > breakpoints( std::span< const SpkSegment > table, double et0, double et1 )
{
    std::vector< double > b{ et0, et1 };
    for ( const SpkSegment& s : table )
    {
        for ( const double x : { s.start, s.end } )
        {
            if ( x > et0 && x < et1 )
            {
                b.push_back( x );
            }
        }
    }
    std::ranges::sort( b );
    const auto [first, last] = std::ranges::unique( b );
    b.erase( first, last );
    return b;
}

struct PendingBlock
{
    ChainBlock block;
    std::vector< ChainLink > links;
};

// Blocks from the chains at the breakpoints b[k] (at[k]) and inside the intervals ( b[k], b[k + 1] ) (inside[k]):
// neighbouring intervals with the same chain merge; a breakpoint belongs to the block on its left if its chain is
// that block's, else to the next interval's block, else to a block [b, b] of its own.
inline std::vector< PendingBlock > merge_blocks(
    const std::vector< double >& b, std::vector< std::vector< ChainLink > > at,
    std::vector< std::vector< ChainLink > > inside )
{
    std::vector< PendingBlock > out;
    const auto push = [&out]( double start, double end, std::vector< ChainLink > l )
    { out.push_back( PendingBlock{ .block = ChainBlock{ .start = start, .end = end }, .links = std::move( l ) } ); };

    if ( !same_links( at[0], inside[0] ) )
    {
        push( b[0], b[0], std::move( at[0] ) );
    }
    for ( std::size_t k = 0; k + 1 < b.size(); ++k )
    {
        const bool extend = !out.empty() && out.back().block.end == b[k] && out.back().block.end_inclusive &&
                            same_links( out.back().links, inside[k] );
        if ( extend )
        {
            out.back().block.end = b[k + 1];
        }
        else
        {
            push( b[k], b[k + 1], std::move( inside[k] ) );
        }
        out.back().block.end_inclusive = same_links( at[k + 1], out.back().links );
        const bool next_owns = k + 2 < b.size() && same_links( at[k + 1], inside[k + 1] );
        if ( !out.back().block.end_inclusive && !next_owns )
        {
            push( b[k + 1], b[k + 1], std::move( at[k + 1] ) );
        }
    }
    return out;
}

} // namespace detail

// Resolves the chain of target relative to center over ET [et0, et1] (et0 < et1) into blocks, appended to
// `blocks` and `links`. Fails if any epoch of the interval is not covered; nothing is appended then.
inline std::expected< PointPair, Error > resolve_point_pair(
    std::span< const SpkSegment > table, std::int32_t target, std::int32_t center, double et0, double et1,
    std::vector< ChainBlock >& blocks, std::vector< ChainLink >& links )
{
    const std::vector< double > b = detail::breakpoints( table, et0, et1 );
    std::vector< std::vector< ChainLink > > at;
    std::vector< std::vector< ChainLink > > inside;
    at.reserve( b.size() );
    inside.reserve( b.size() );
    for ( std::size_t k = 0; k < b.size(); ++k )
    {
        // The chain at the breakpoint and, except after the last one, inside the following interval.
        const double t = b[k];
        auto here = detail::chain_links( table, target, center, t );
        const double mid = k + 1 < b.size() ? 0.5 * ( b[k] + b[k + 1] ) : t;
        auto next = detail::chain_links( table, target, center, mid );
        if ( !here || !next )
        {
            return std::unexpected{ Error{ .component = "time_frames.spk",
                                           .message = std::format(
                                               "no ephemeris chain for body {} w.r.t. {} at ET {} s: {}", target,
                                               center, here ? mid : t,
                                               describe( here ? next.error() : here.error() ) ) } };
        }
        at.push_back( std::move( *here ) );
        inside.push_back( std::move( *next ) );
    }
    std::vector< detail::PendingBlock > out = detail::merge_blocks( b, std::move( at ), std::move( inside ) );

    const PointPair pair{ .target = target,
                          .center = center,
                          .first_block = static_cast< std::uint32_t >( blocks.size() ),
                          .block_count = static_cast< std::uint32_t >( out.size() ) };
    for ( detail::PendingBlock& p : out )
    {
        p.block.first = static_cast< std::uint32_t >( links.size() );
        p.block.count = static_cast< std::uint32_t >( p.links.size() );
        links.insert( links.end(), p.links.begin(), p.links.end() );
        blocks.push_back( p.block );
    }
    return pair;
}

// Where the chain of target relative to center exists (spec 0007, "Build", step 4 without a span): the union of
// the intervals between consecutive segment boundaries of the table whose chain exists at their midpoint (then
// on the whole closed interval), merged where they touch; sorted ET intervals.
[[nodiscard]] inline std::vector< std::pair< double, double > > pair_coverage(
    std::span< const SpkSegment > table, std::int32_t target, std::int32_t center )
{
    std::vector< double > b;
    for ( const SpkSegment& s : table )
    {
        b.push_back( s.start );
        b.push_back( s.end );
    }
    std::ranges::sort( b );
    const auto [first, last] = std::ranges::unique( b );
    b.erase( first, last );
    std::vector< std::pair< double, double > > out;
    for ( std::size_t k = 0; k + 1 < b.size(); ++k )
    {
        const double mid = b[k] + 0.5 * ( b[k + 1] - b[k] );
        if ( !detail::chain_links( table, target, center, mid ) )
        {
            continue;
        }
        if ( !out.empty() && out.back().second == b[k] )
        {
            out.back().second = b[k + 1];
        }
        else
        {
            out.emplace_back( b[k], b[k + 1] );
        }
    }
    return out;
}

} // namespace lunorbit::time_frames
