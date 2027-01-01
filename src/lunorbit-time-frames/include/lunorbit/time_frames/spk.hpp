// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// SPK segments of types 2 and 3 (Chebyshev): segment table, evaluation and chaining (spec 0002).
// Tier K (ADR-0025): no allocation, no exceptions, generic over the scalar type (ADR-0005).

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>

#include "lunorbit/config.hpp"
#include "lunorbit/expected.hpp"
#include "lunorbit/math/chebyshev.hpp"
#include "lunorbit/math/real.hpp"
#include "lunorbit/time_frames/daf.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/time_error.hpp"

namespace lunorbit::time_frames
{

// Largest number of Chebyshev coefficients per component supported in-house (DE kernels use up to 14).
inline constexpr std::size_t spk_max_coefficients{ 64 };

// Deepest centre chain followed when chaining segments (e.g. Moon -> EMB -> SSB is 2 hops).
inline constexpr std::size_t spk_max_chain{ 16 };

// NAIF frame IDs handled in-house (spec 0002, parser requirement 5).
inline constexpr std::int32_t spk_frame_j2000{ 1 };
inline constexpr std::int32_t spk_frame_eclipj2000{ 17 };

// SPK files and SPICE count TDB seconds from 2000-01-01T12:00:00 TDB ("ET"); lunorbit epochs count from
// 2000-01-01T00:00:00 (spec 0006 eq. (12)). The segment table keeps the file's ET values; only the
// functions taking an Epoch convert.
inline constexpr std::int64_t spk_time_origin_s{ 43'200 };

// Eq. (12): ET of a TDB epoch as exact whole seconds plus a fraction.
[[nodiscard]] constexpr SplitSeconds spk_time( const Epoch< TimeScale::TDB >& t ) noexcept
{
    return ( t.offset() - Duration::from_seconds( spk_time_origin_s ) ).split();
}

// The TDB epoch of an ET value in seconds (e.g. a segment boundary), rounded to attoseconds.
[[nodiscard]] constexpr Expected< Epoch< TimeScale::TDB >, TimeError > epoch_from_spk_time( double et ) noexcept
{
    const auto d{ Duration::nearest( et ) };
    if ( !d )
    {
        return Unexpected{ d.error() };
    }
    return Epoch< TimeScale::TDB >::from_offset( *d + Duration::from_seconds( spk_time_origin_s ) );
}

// Position and velocity, km and km/s.
template< class T >
using SpkState = std::array< T, 6 >;

// One segment descriptor plus, for types 2 and 3, its validated directory.
struct SpkSegment
{
    std::int32_t target{};
    std::int32_t center{};
    std::int32_t frame{};
    std::int32_t type{};
    double start{}; // ET: TDB seconds from 2000-01-01T12:00:00 TDB, as in the file
    double end{};
    std::size_t first{}; // 1-based double-word addresses of the segment data
    std::size_t last{};
    // Types 2 and 3 (spec 0002): records of RSIZE words, MID, RADIUS, then K coefficients per component.
    double init{};
    double intlen{};
    std::size_t rsize{};
    std::size_t n_records{};
    std::size_t n_coefficients{};
    std::uint16_t image{};           // index of the image this segment belongs to (caller's numbering)
    DafError status{ DafError::Ok }; // ok, unsupported_type or unsupported_frame
};

namespace detail
{

[[nodiscard]] inline bool is_word_count( double x ) noexcept
{
    return std::isfinite( x ) && x >= 1.0 && x <= 1.0e15 && std::floor( x ) == x;
}

// Directory and record validation for types 2 and 3 (spec 0002, parser requirement 3).
[[nodiscard]] inline DafError validate_chebyshev_segment( const DafImage& image, SpkSegment& s ) noexcept
{
    if ( s.last - s.first + 1 < 4 )
    {
        return DafError::BadDirectory;
    }
    s.init = image.word( s.last - 3 );
    s.intlen = image.word( s.last - 2 );
    const double rsize{ image.word( s.last - 1 ) };
    const double n{ image.word( s.last ) };
    if ( !std::isfinite( s.init ) || !std::isfinite( s.intlen ) || !( s.intlen > 0.0 ) || !is_word_count( rsize ) ||
         !is_word_count( n ) )
    {
        return DafError::BadDirectory;
    }
    s.rsize = static_cast< std::size_t >( rsize );
    s.n_records = static_cast< std::size_t >( n );
    const std::size_t components{ s.type == 2 ? 3U : 6U };
    if ( s.rsize < 2 + components || ( s.rsize - 2 ) % components != 0 ||
         s.n_records > ( s.last - s.first + 1 ) / s.rsize || s.n_records * s.rsize + 4 != s.last - s.first + 1 )
    {
        return DafError::BadDirectory;
    }
    s.n_coefficients = ( s.rsize - 2 ) / components;
    if ( s.n_coefficients > spk_max_coefficients )
    {
        return DafError::TooManyCoefficients;
    }
    for ( std::size_t r{ 0 }; r < s.n_records; ++r )
    {
        const std::size_t base{ s.first + r * s.rsize };
        const double mid{ image.word( base ) };
        const double radius{ image.word( base + 1 ) };
        if ( !std::isfinite( mid ) || !std::isfinite( radius ) || !( radius > 0.0 ) )
        {
            return DafError::BadRecord;
        }
        for ( std::size_t k{ 2 }; k < s.rsize; ++k )
        {
            if ( !std::isfinite( image.word( base + k ) ) )
            {
                return DafError::NonfiniteCoefficients;
            }
        }
    }
    return DafError::Ok;
}

[[nodiscard]] inline DafError check_spk_image( const DafImage& image ) noexcept
{
    if ( !image.is_kind( "SPK " ) )
    {
        return DafError::NotAnSpk;
    }
    if ( image.nd() != 2 || image.ni() != 6 )
    {
        return DafError::BadNdNi;
    }
    return DafError::Ok;
}

} // namespace detail

// Reads and validates all segment descriptors of an SPK image into `table` (in summary order) and
// returns their number. With an empty table, only counts (first pass when sizing storage). Segments of
// other types or frames are recorded with status unsupported_type / unsupported_frame; queries that
// need them fail, so the ground can route them to CALCEPH (spec 0002, parser requirement 4).
[[nodiscard]] inline Expected< std::size_t, DafError > read_spk_segments(
    const DafImage& image, std::span< SpkSegment > table, std::uint16_t image_index = 0 ) noexcept
{
    if ( const DafError e{ detail::check_spk_image( image ) }; e != DafError::Ok )
    {
        return Unexpected{ e };
    }
    const bool count_only{ table.empty() };
    std::size_t count{ 0 };
    const DafError e{ image.for_each_summary(
        [&]( const DafSummary& summary ) -> DafError
        {
            SpkSegment s{};
            s.start = summary.d[0];
            s.end = summary.d[1];
            s.target = summary.i[0];
            s.center = summary.i[1];
            s.frame = summary.i[2];
            s.type = summary.i[3];
            if ( summary.i[4] < 1 || summary.i[5] < summary.i[4] ||
                 static_cast< std::size_t >( summary.i[5] ) > image.words() || !std::isfinite( s.start ) ||
                 !std::isfinite( s.end ) || s.end < s.start )
            {
                return DafError::SegmentOutOfRange;
            }
            s.first = static_cast< std::size_t >( summary.i[4] );
            s.last = static_cast< std::size_t >( summary.i[5] );
            s.image = image_index;
            if ( s.type == 2 || s.type == 3 )
            {
                if ( const DafError v{ detail::validate_chebyshev_segment( image, s ) }; v != DafError::Ok )
                {
                    return v;
                }
                if ( s.frame != spk_frame_j2000 && s.frame != spk_frame_eclipj2000 )
                {
                    s.status = DafError::UnsupportedFrame;
                }
            }
            else
            {
                s.status = DafError::UnsupportedType;
            }
            if ( !count_only )
            {
                if ( count >= table.size() )
                {
                    return DafError::TableTooSmall;
                }
                table[count] = s;
            }
            ++count;
            return DafError::Ok;
        } ) };
    if ( e != DafError::Ok )
    {
        return Unexpected{ e };
    }
    return count;
}

namespace detail
{

// The record of a segment that covers ET t = et_ref + dt and the normalised time in it (spec 0002, eqs. (1), (2)).
template< lunorbit::math::Real T >
struct SpkRecord
{
    std::size_t base{ 0 }; // address of the record's MID word
    double radius{ 0.0 };
    T tau{};
};

template< lunorbit::math::Real T >
[[nodiscard]] LUNORBIT_HD Expected< SpkRecord< T >, DafError > spk_record(
    const DafImage& image, const SpkSegment& s, double et_ref, const T& dt ) noexcept
{
    if ( s.status != DafError::Ok )
    {
        return Unexpected{ s.status };
    }
    const double t{ et_ref + primal( dt ) };
    if ( !std::isfinite( t ) || t < s.start || t > s.end )
    {
        return Unexpected{ DafError::NoCoverage };
    }
    // Eq. (1): i = min( floor( ( t - INIT ) / INTLEN ), N - 1 ), and not below 0.
    const double x{ std::floor( ( t - s.init ) / s.intlen ) };
    std::size_t i{ 0 };
    if ( x >= static_cast< double >( s.n_records - 1 ) )
    {
        i = s.n_records - 1;
    }
    else if ( x > 0.0 )
    {
        i = static_cast< std::size_t >( x );
    }
    const std::size_t base{ s.first + i * s.rsize };
    const double mid{ image.word( base ) };
    const double radius{ image.word( base + 1 ) };
    return SpkRecord< T >{ .base = base, .radius = radius, .tau = ( ( et_ref - mid ) + dt ) / radius }; // eq. (2)
}

// The coefficients of one component of a record.
LUNORBIT_HD inline void load_coefficients(
    const DafImage& image, const SpkSegment& s, std::size_t base, std::size_t component,
    std::array< double, spk_max_coefficients >& c ) noexcept
{
    const std::size_t k{ s.n_coefficients };
    const std::size_t a{ base + 2 + component * k };
    for ( std::size_t j{ 0 }; j < k; ++j )
    {
        c[j] = image.word( a + j );
    }
}

// ECLIPJ2000 -> J2000 for the vector at state[o, o + 3): rotation about x by the J2000 obliquity 84381.448 arcsec
// (as SPICE).
template< lunorbit::math::Real T, std::size_t M >
LUNORBIT_HD void ecliptic_to_j2000( std::array< T, M >& state, std::size_t o ) noexcept
{
    constexpr double cos_eps{ 0.9174820620691818 };
    constexpr double sin_eps{ 0.3977771559319137 };
    const T y{ state[o + 1] };
    const T z{ state[o + 2] };
    state[o + 1] = cos_eps * y - sin_eps * z;
    state[o + 2] = sin_eps * y + cos_eps * z;
}

} // namespace detail

// Evaluates one type 2 or 3 segment at ET t = et_ref + dt, in file time (spec 0002, eqs. (1)-(4');
// ADR-0005). spk_state() is the entry point taking an Epoch.
//
// - The record is chosen from the value part of t (a selection, not a differentiable operation); tau and
//   the sums are computed in T, so derivatives with respect to dt are exact.
// - Time precision: tau is formed as ( ( et_ref - MID ) + dt ) / RADIUS. With et_ref the whole seconds
//   of an epoch (exact in double) and the fraction in dt (spec 0006 eq. (12)), et_ref - MID is exact
//   (Sterbenz) and no precision is lost to the 1.2e-7 s resolution of ET in one double.
// - Frame 17 (ECLIPJ2000) is rotated to J2000 axes.
template< lunorbit::math::Real T >
[[nodiscard]] LUNORBIT_HD Expected< SpkState< T >, DafError > evaluate_spk_segment(
    const DafImage& image, const SpkSegment& s, double et_ref, const T& dt ) noexcept
{
    const auto record{ detail::spk_record( image, s, et_ref, dt ) };
    if ( !record )
    {
        return Unexpected{ record.error() };
    }
    const std::size_t k{ s.n_coefficients };
    std::array< double, spk_max_coefficients > c{};
    SpkState< T > state{};
    for ( std::size_t comp{ 0 }; comp < 3; ++comp )
    {
        detail::load_coefficients( image, s, record->base, comp, c );
        if ( s.type == 2 )
        {
            // Eqs. (3), (4): position and its tau derivative in one Clenshaw pass; velocity = p' / RADIUS.
            const auto pv{ lunorbit::math::chebyshev_sum_and_derivative( c.data(), k, record->tau ) };
            state[comp] = pv.value;
            state[comp + 3] = pv.derivative / record->radius;
        }
        else
        {
            state[comp] = lunorbit::math::chebyshev_sum( c.data(), k, record->tau ); // eq. (3)
        }
    }
    if ( s.type == 3 )
    {
        for ( std::size_t comp{ 3 }; comp < 6; ++comp )
        {
            detail::load_coefficients( image, s, record->base, comp, c );
            state[comp] = lunorbit::math::chebyshev_sum( c.data(), k, record->tau ); // eq. (4')
        }
    }
    if ( s.frame == spk_frame_eclipj2000 )
    {
        detail::ecliptic_to_j2000( state, 0 );
        detail::ecliptic_to_j2000( state, 3 );
    }
    return state;
}

// Position only (eq. (3)): half the work of evaluate_spk_segment for type 2, and bitwise equal to its first three
// components (the value recurrence of the Clenshaw pass is the same with and without the derivative).
template< lunorbit::math::Real T >
[[nodiscard]] LUNORBIT_HD Expected< std::array< T, 3 >, DafError > evaluate_spk_position(
    const DafImage& image, const SpkSegment& s, double et_ref, const T& dt ) noexcept
{
    const auto record{ detail::spk_record( image, s, et_ref, dt ) };
    if ( !record )
    {
        return Unexpected{ record.error() };
    }
    std::array< std::array< double, spk_max_coefficients >, 3 > c{};
    for ( std::size_t comp{ 0 }; comp < 3; ++comp )
    {
        detail::load_coefficients( image, s, record->base, comp, c[comp] );
    }
    std::array< T, 3 > position =
        lunorbit::math::chebyshev_sum3( { c[0].data(), c[1].data(), c[2].data() }, s.n_coefficients, record->tau );
    if ( s.frame == spk_frame_eclipj2000 )
    {
        detail::ecliptic_to_j2000( position, 0 );
    }
    return position;
}

// Index of the segment for `target` covering ET t, by SPICE precedence (spec 0002): the table holds the
// segments of all loaded images in load order and, within an image, in summary order; the last
// covering segment wins. Unsupported segments are returned too (evaluation then reports why).
[[nodiscard]] inline Expected< std::size_t, DafError > find_spk_segment(
    std::span< const SpkSegment > table, std::int32_t target, double t ) noexcept
{
    for ( std::size_t k{ table.size() }; k > 0; --k )
    {
        const SpkSegment& s{ table[k - 1] };
        if ( s.target == target && t >= s.start && t <= s.end )
        {
            return k - 1;
        }
    }
    return Unexpected{ DafError::NoCoverage };
}

namespace detail
{

// Bodies and segments from a body towards the root of the centre tree at ET t.
struct SpkChain
{
    std::array< std::int32_t, spk_max_chain + 1 > node{};
    std::array< std::size_t, spk_max_chain > segment{};
    std::size_t length{ 0 }; // number of segments (hops); nodes = length + 1
};

[[nodiscard]] inline DafError follow_chain(
    std::span< const SpkSegment > table, std::int32_t body, double t, SpkChain& chain ) noexcept
{
    chain.node[0] = body;
    while ( true )
    {
        const auto found{ find_spk_segment( table, chain.node[chain.length], t ) };
        if ( !found )
        {
            return DafError::Ok; // root of this chain
        }
        if ( chain.length == spk_max_chain )
        {
            return DafError::ChainTooLong;
        }
        chain.segment[chain.length] = *found;
        chain.node[chain.length + 1] = table[*found].center;
        ++chain.length;
    }
}

// Hops from the start of a and of b to their lowest common node, if any.
struct CommonNode
{
    std::size_t hops_a{ 0 };
    std::size_t hops_b{ 0 };
    bool found{ false };
};

[[nodiscard]] inline CommonNode lowest_common_node( const SpkChain& a, const SpkChain& b ) noexcept
{
    for ( std::size_t ia{ 0 }; ia <= a.length; ++ia )
    {
        for ( std::size_t ib{ 0 }; ib <= b.length; ++ib )
        {
            if ( a.node[ia] == b.node[ib] )
            {
                return { .hops_a = ia, .hops_b = ib, .found = true };
            }
        }
    }
    return {};
}

// state += sign * ( sum of the first `hops` segment states of the chain ).
template< lunorbit::math::Real T >
[[nodiscard]] DafError accumulate_chain(
    std::span< const DafImage > images, std::span< const SpkSegment > table, const SpkChain& chain, std::size_t hops,
    double sign, double et_ref, const T& dt, SpkState< T >& state ) noexcept
{
    for ( std::size_t h{ 0 }; h < hops; ++h )
    {
        const SpkSegment& s{ table[chain.segment[h]] };
        const auto part{ evaluate_spk_segment( images[s.image], s, et_ref, dt ) };
        if ( !part )
        {
            return part.error();
        }
        for ( std::size_t c{ 0 }; c < 6; ++c )
        {
            state[c] = state[c] + sign * ( *part )[c];
        }
    }
    return DafError::Ok;
}

} // namespace detail

// State of `target` relative to `center` at the TDB epoch t_ref + dt seconds, chaining segments along
// the centre tree (spec 0002, "Chaining"): both bodies are followed towards the root until a common node
// is found, and the state is the sum of the target's segment states minus the sum of the centre's, up to
// that node. `images[s.image]` is the image of segment s. Chain resolution happens per call here;
// Models resolve chains once when they are built (spec 0002).
//
// Time (spec 0006 eq. (12)): the whole ET seconds of t_ref are the exact reference, and its fraction is
// added to dt.
template< lunorbit::math::Real T >
[[nodiscard]] Expected< SpkState< T >, DafError > spk_state(
    std::span< const DafImage > images, std::span< const SpkSegment > table, std::int32_t target, std::int32_t center,
    const Epoch< TimeScale::TDB >& t_ref, const T& dt ) noexcept
{
    const SplitSeconds et{ spk_time( t_ref ) };
    const T offset{ et.fraction + dt };
    const double t{ et.whole + primal( offset ) };
    detail::SpkChain a{};
    detail::SpkChain b{};
    if ( const DafError e{ detail::follow_chain( table, target, t, a ) }; e != DafError::Ok )
    {
        return Unexpected{ e };
    }
    if ( const DafError e{ detail::follow_chain( table, center, t, b ) }; e != DafError::Ok )
    {
        return Unexpected{ e };
    }
    const detail::CommonNode common{ detail::lowest_common_node( a, b ) };
    if ( !common.found )
    {
        return Unexpected{ DafError::NoCoverage };
    }
    SpkState< T > state{};
    if ( const DafError e{ detail::accumulate_chain( images, table, a, common.hops_a, 1.0, et.whole, offset, state ) };
         e != DafError::Ok )
    {
        return Unexpected{ e };
    }
    if ( const DafError e{ detail::accumulate_chain( images, table, b, common.hops_b, -1.0, et.whole, offset, state ) };
         e != DafError::Ok )
    {
        return Unexpected{ e };
    }
    return state;
}

} // namespace lunorbit::time_frames
