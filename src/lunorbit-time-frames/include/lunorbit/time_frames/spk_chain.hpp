// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// SPK chains resolved ahead of evaluation (spec 0007, "Points"), tier K.
//
// The state of a point pair (target relative to centre) is a signed sum of SPK segment states along the centre
// tree (spec 0002, "Chaining"; spec 0007 (1)). Which segments take part changes only where a segment's coverage
// begins or ends. A model's build resolves the chain for each pair it needs over its time span into blocks: time
// intervals with a fixed list of ( segment, sign ). Evaluation then finds the block and evaluates the segments
// (record index computed directly, spec 0002): no table scan and no chain search.
//
// The links of a block are in spk_state's order (the target's hops, then the centre's), and the sum is formed in
// the same order, so pair_state is bitwise equal to spk_state at every epoch, including segment boundaries: a
// boundary epoch belongs to the block whose chain spk_state picks there (end_inclusive).
#include <array>
#include <cstddef>
#include <cstdint>
#include <span>

#include "lunorbit/config.hpp"
#include "lunorbit/expected.hpp"
#include "lunorbit/math/real.hpp"
#include "lunorbit/time_frames/daf.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/spk.hpp"

namespace lunorbit::time_frames
{

// One segment of a chain and its sign in the sum.
struct ChainLink
{
    double sign{ 1.0 };
    std::uint32_t segment{ 0 }; // index into the segment table
};

// A time interval [start, end] (ET, as SPK segments) with a fixed chain links[first, first + count).
struct ChainBlock
{
    double start{ 0.0 };
    double end{ 0.0 };
    std::uint32_t first{ 0 };
    std::uint32_t count{ 0 };
    bool end_inclusive{ true }; // the epoch `end` belongs to this block (else to the next)
};

// A target relative to a centre, with its blocks[first_block, first_block + block_count) in time order.
struct PointPair
{
    std::int32_t target{ 0 };
    std::int32_t center{ 0 };
    std::uint32_t first_block{ 0 };
    std::uint32_t block_count{ 0 };
};

// The data the pairs refer to (views; the owner is the model, ADR-0007). Explicit {} so that designated
// initialisers may omit members.
// NOLINTBEGIN(readability-redundant-member-init)
struct ChainTable
{
    std::span< const DafImage > images{};
    std::span< const SpkSegment > segments{};
    std::span< const ChainBlock > blocks{};
    std::span< const ChainLink > links{};
};
// NOLINTEND(readability-redundant-member-init)

// ET of the epoch t_ref + dt as one double, formed as spk_state forms it (whole seconds plus ( fraction + dt )).
// The model's span and the pair blocks use the same formula, so an epoch inside the span finds a block.
[[nodiscard]] constexpr double spk_et( const Epoch< TimeScale::TDB >& t_ref, double dt ) noexcept
{
    const SplitSeconds et = spk_time( t_ref );
    return et.whole + ( et.fraction + dt );
}

namespace detail
{

// The block of the pair that contains ET t, or nullptr: the first block with t < end, or t == end if the block
// owns its end (blocks are contiguous and in time order, so the test is monotone; binary search).
[[nodiscard]] LUNORBIT_HD inline const ChainBlock* find_block(
    const ChainTable& c, const PointPair& p, double t ) noexcept
{
    const std::span< const ChainBlock > blocks = c.blocks.subspan( p.first_block, p.block_count );
    if ( blocks.empty() || !( t >= blocks.front().start ) ) // also NaN
    {
        return nullptr;
    }
    std::size_t lo = 0;
    std::size_t hi = blocks.size();
    while ( lo < hi )
    {
        const std::size_t mid = lo + ( ( hi - lo ) / 2 );
        const ChainBlock& b = blocks[mid];
        if ( t < b.end || ( t == b.end && b.end_inclusive ) )
        {
            hi = mid;
        }
        else
        {
            lo = mid + 1;
        }
    }
    return lo < blocks.size() ? &blocks[lo] : nullptr;
}

} // namespace detail

namespace detail
{

// The signed sum (1) over the links of the pair's block at t_ref + dt, of what `evaluate` returns per segment
// (state or position), in the block's order. `evaluate( index, image, segment, et_ref, offset )`.
template< std::size_t M, math::Real T, class Evaluate >
[[nodiscard]] LUNORBIT_HD Expected< std::array< T, M >, DafError > pair_sum(
    const ChainTable& c, const PointPair& p, const Epoch< TimeScale::TDB >& t_ref, const T& dt,
    const Evaluate& evaluate ) noexcept
{
    const SplitSeconds et = spk_time( t_ref );
    const T offset = et.fraction + dt;
    const double t = et.whole + primal( offset ); // = spk_et( t_ref, primal( dt ) )
    const ChainBlock* block = find_block( c, p, t );
    if ( block == nullptr )
    {
        return Unexpected{ DafError::NoCoverage };
    }
    std::array< T, M > sum{};
    for ( std::uint32_t k = 0; k < block->count; ++k )
    {
        const ChainLink& link = c.links[block->first + k];
        const SpkSegment& s = c.segments[link.segment];
        const auto part = evaluate( link.segment, c.images[s.image], s, et.whole, offset );
        if ( !part )
        {
            return Unexpected{ part.error() };
        }
        for ( std::size_t i = 0; i < M; ++i )
        {
            sum[i] = sum[i] + link.sign * ( *part )[i];
        }
    }
    return sum;
}

} // namespace detail

// State of the pair at the TDB epoch t_ref + dt seconds (km, km/s); bitwise equal to spk_state( images, segments,
// target, center, t_ref, dt ).
template< math::Real T >
[[nodiscard]] LUNORBIT_HD Expected< SpkState< T >, DafError > pair_state(
    const ChainTable& c, const PointPair& p, const Epoch< TimeScale::TDB >& t_ref, const T& dt ) noexcept
{
    return detail::pair_sum< 6 >(
        c, p, t_ref, dt,
        []( std::uint32_t /*index*/, const DafImage& image, const SpkSegment& s, double et_ref, const T& offset )
        { return evaluate_spk_segment( image, s, et_ref, offset ); } );
}

// Segment positions computed during one evaluation of several pairs at the same epoch, so that a segment in more
// than one chain (Earth w.r.t. the Earth-Moon barycentre, for the Moon and for the Sun) is evaluated once. It lives
// for one evaluation only (not a cache across epochs); results are the same with or without it.
template< math::Real T, std::size_t Capacity = 16 >
struct SharedSegments
{
    std::array< std::uint32_t, Capacity > segment{};
    std::array< std::array< T, 3 >, Capacity > position{};
    std::size_t count{ 0 };
};

// Position of the pair (km): the first three components of pair_state, bitwise, at about half the cost (no
// velocity recurrence). Segments already in `shared` are not evaluated again.
template< math::Real T, std::size_t C >
[[nodiscard]] LUNORBIT_HD Expected< std::array< T, 3 >, DafError > pair_position(
    const ChainTable& c, const PointPair& p, const Epoch< TimeScale::TDB >& t_ref, const T& dt,
    SharedSegments< T, C >& shared ) noexcept
{
    const auto evaluate = [&shared](
                              std::uint32_t index, const DafImage& image, const SpkSegment& s, double et_ref,
                              const T& offset ) -> Expected< std::array< T, 3 >, DafError >
    {
        for ( std::size_t k = 0; k < shared.count; ++k )
        {
            if ( shared.segment[k] == index )
            {
                return shared.position[k];
            }
        }
        const auto position = evaluate_spk_position( image, s, et_ref, offset );
        if ( position && shared.count < C )
        {
            shared.segment[shared.count] = index;
            shared.position[shared.count] = *position;
            ++shared.count;
        }
        return position;
    };
    return detail::pair_sum< 3 >( c, p, t_ref, dt, evaluate );
}

template< math::Real T >
[[nodiscard]] LUNORBIT_HD Expected< std::array< T, 3 >, DafError > pair_position(
    const ChainTable& c, const PointPair& p, const Epoch< TimeScale::TDB >& t_ref, const T& dt ) noexcept
{
    SharedSegments< T, 1 > none{};
    return pair_position( c, p, t_ref, dt, none );
}

} // namespace lunorbit::time_frames
