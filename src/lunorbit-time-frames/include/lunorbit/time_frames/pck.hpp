// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Binary PCK files (spec 0034 section 2.1), tier K: a body frame's Euler angles from type-2 Chebyshev segments and
// the rotation (1) from the segments' reference frame (J2000, taken as ICRF as for the SPK files) to the body frame.
//
// A binary PCK is a DAF of ND = 2 (the segment's start and end, ET) and NI = 5 (the body frame's class id, the
// reference frame, the data type, the first and last address). Its type 2 is SPK type 2 of three components, the
// angles ( phi, delta, w ) in radians, so the segments are read into `SpkSegment` (`target` the body frame's class id,
// `center` 0) and evaluated by spec 0002's code: the record chosen by eq. (1), the angles by Clenshaw's sums in the
// time offset's scalar, whose derivative is the angles' rate as SPICE's (the polynomial's derivative over the
// radius). Other types and reference frames are recorded with their status and refused where evaluated.
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>

#include "lunorbit/config.hpp"
#include "lunorbit/expected.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/real.hpp"
#include "lunorbit/time_frames/axes.hpp"
#include "lunorbit/time_frames/daf.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/spk.hpp"

namespace lunorbit::time_frames
{

// The segments of one or more binary PCK files and their images (views; the owner is the caller, ADR-0007), in load
// order: a later file's segment covering an epoch takes precedence (SPICE's rule, as for the SPK files). Explicit {}
// so that designated initialisers may omit members.
// NOLINTBEGIN(readability-redundant-member-init)
struct PckTable
{
    std::span< const DafImage > images{};
    std::span< const SpkSegment > segments{};
};
// NOLINTEND(readability-redundant-member-init)

// Reads and validates the segment descriptors of a binary PCK image into `table` (in summary order) and returns their
// number; with an empty table only counts. Type 2 relative to J2000 is evaluated; other types are recorded with status
// UnsupportedType, other reference frames with UnsupportedFrame.
[[nodiscard]] inline Expected< std::size_t, DafError > read_pck_segments(
    const DafImage& image, std::span< SpkSegment > table, std::uint16_t image_index = 0 ) noexcept
{
    if ( !image.is_kind( "PCK " ) )
    {
        return Unexpected{ DafError::NotAPck };
    }
    if ( image.nd() != 2 || image.ni() != 5 )
    {
        return Unexpected{ DafError::BadNdNi };
    }
    const bool count_only = table.empty();
    std::size_t count = 0;
    const DafError e = image.for_each_summary(
        [&]( const DafSummary& summary ) -> DafError
        {
            SpkSegment s{};
            s.start = summary.d[0];
            s.end = summary.d[1];
            s.target = summary.i[0];
            s.center = 0;
            s.frame = summary.i[1];
            s.type = summary.i[2];
            if ( summary.i[3] < 1 || summary.i[4] < summary.i[3] ||
                 static_cast< std::size_t >( summary.i[4] ) > image.words() || !std::isfinite( s.start ) ||
                 !std::isfinite( s.end ) || s.end < s.start )
            {
                return DafError::SegmentOutOfRange;
            }
            s.first = static_cast< std::size_t >( summary.i[3] );
            s.last = static_cast< std::size_t >( summary.i[4] );
            s.image = image_index;
            if ( s.type == 2 )
            {
                if ( const DafError v = detail::validate_chebyshev_segment( image, s ); v != DafError::Ok )
                {
                    return v;
                }
                if ( s.frame != spk_frame_j2000 )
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
        } );
    if ( e != DafError::Ok )
    {
        return Unexpected{ e };
    }
    return count;
}

// The segment of the body frame `frame` (its class id) covering ET t: the last in the table's order, or nullptr.
// Unsupported segments are returned too (the evaluation reports why).
[[nodiscard]] LUNORBIT_HD inline const SpkSegment* find_pck_segment(
    std::span< const SpkSegment > segments, std::int32_t frame, double t ) noexcept
{
    for ( std::size_t k = segments.size(); k > 0; --k )
    {
        const SpkSegment& s = segments[k - 1];
        if ( s.target == frame && t >= s.start && t <= s.end )
        {
            return &s;
        }
    }
    return nullptr;
}

// The angles ( phi, delta, w ) [rad] of the body frame `frame` at the TDB epoch t_ref + dt seconds; in Dt a dual
// seeded on dt they carry their rates. Time as spk_state's (spec 0006 eq. (12)): the whole ET seconds of t_ref the
// exact reference, its fraction added to dt.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD Expected< std::array< T, 3 >, DafError > pck_angles(
    const PckTable& table, std::int32_t frame, const Epoch< TimeScale::TDB >& t_ref, const T& dt ) noexcept
{
    const SplitSeconds et = spk_time( t_ref );
    const T offset = et.fraction + dt;
    const SpkSegment* s = find_pck_segment( table.segments, frame, et.whole + primal( offset ) );
    if ( s == nullptr )
    {
        return Unexpected{ DafError::NoCoverage };
    }
    return evaluate_spk_position( table.images[s->image], *s, et.whole, offset );
}

// (1): the rotation from J2000 (ICRF) to the body frame, R = R3( w ) R1( delta ) R3( phi ), R_k a frame rotation
// about axis k (spec 0008), at t_ref + dt in Dt (a dual seeded on dt gives the rate).
template< math::Real Dt >
[[nodiscard]] LUNORBIT_HD Expected< Mat3< Dt >, DafError > pck_rotation(
    const PckTable& table, std::int32_t frame, const Epoch< TimeScale::TDB >& t_ref, const Dt& dt ) noexcept
{
    const auto angles = pck_angles( table, frame, t_ref, dt );
    if ( !angles )
    {
        return Unexpected{ angles.error() };
    }
    using detail::axes_impl::product;
    const auto& [phi, delta, w] = *angles;
    return product( product( rotation_z( w ), rotation_x( delta ) ), rotation_z( phi ) );
}

// R and R_dot (per second) at t_ref + dt, in T: the rate from a dual in dt, as iau_transform's.
template< math::Real T = double >
[[nodiscard]] LUNORBIT_HD Expected< AxesTransform< T >, DafError > pck_transform(
    const PckTable& table, std::int32_t frame, const Epoch< TimeScale::TDB >& t_ref, const T& dt = T{ 0.0 } ) noexcept
{
    using D = math::Dual< T, math::Static< 1 > >;
    const auto r = pck_rotation( table, frame, t_ref, D::variable( dt, 0 ) );
    if ( !r )
    {
        return Unexpected{ r.error() };
    }
    AxesTransform< T > out;
    for ( int i = 0; i < 3; ++i )
    {
        for ( int j = 0; j < 3; ++j )
        {
            out.r( i, j ) = ( *r )( i, j ).v;
            out.r_dot( i, j ) = ( *r )( i, j ).d[0];
        }
    }
    return out;
}

// A body frame given by a binary PCK's frame turned by a fixed rotation (spec 0034 (2)): R = fixed R_pck( t ), R_pck
// from ICRF to the PCK frame of class id `pck` (1); `pck` 0: the frame fixed in ICRF, R = fixed. A frame kernel's
// frame resolves to this on the host (`pck_frame`, host/frame_kernel.hpp).
struct PckFrame
{
    std::int32_t pck{ 0 };
    Mat3< double > fixed{ Mat3< double >::Identity() };
};

// (2) with (1): the rotation from ICRF to the frame at t_ref + dt in Dt (a dual seeded on dt gives the rate).
template< math::Real Dt >
[[nodiscard]] LUNORBIT_HD Expected< Mat3< Dt >, DafError > pck_frame_rotation(
    const PckTable& table, const PckFrame& frame, const Epoch< TimeScale::TDB >& t_ref, const Dt& dt ) noexcept
{
    Mat3< Dt > fixed;
    for ( int i = 0; i < 3; ++i )
    {
        for ( int j = 0; j < 3; ++j )
        {
            fixed( i, j ) = Dt{ frame.fixed( i, j ) };
        }
    }
    if ( frame.pck == 0 )
    {
        return fixed;
    }
    const auto r = pck_rotation( table, frame.pck, t_ref, dt );
    if ( !r )
    {
        return Unexpected{ r.error() };
    }
    return detail::axes_impl::product( fixed, *r );
}

// The rotation from ICRF to the frame and its rate at t_ref + dt, in T: the rate from a dual in dt.
template< math::Real T = double >
[[nodiscard]] LUNORBIT_HD Expected< AxesTransform< T >, DafError > pck_frame_transform(
    const PckTable& table, const PckFrame& frame, const Epoch< TimeScale::TDB >& t_ref,
    const T& dt = T{ 0.0 } ) noexcept
{
    using D = math::Dual< T, math::Static< 1 > >;
    const auto r = pck_frame_rotation( table, frame, t_ref, D::variable( dt, 0 ) );
    if ( !r )
    {
        return Unexpected{ r.error() };
    }
    AxesTransform< T > out;
    for ( int i = 0; i < 3; ++i )
    {
        for ( int j = 0; j < 3; ++j )
        {
            out.r( i, j ) = ( *r )( i, j ).v;
            out.r_dot( i, j ) = ( *r )( i, j ).d[0];
        }
    }
    return out;
}

} // namespace lunorbit::time_frames
