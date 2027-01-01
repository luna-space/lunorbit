// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The axes of orbital elements (spec 0032 sections 7.1, 9.1, 10.3 and 11.3, spec 0034 section 2.3), tier K: ICRF's, the
// Earth's equator, ITRF, the axes that turn with two bodies (the second's orbit about the first, from the ephemerides'
// chain or a three-body model's circles), or another body's body-fixed axes and equator (a binary PCK's frame turned by
// a frame kernel's fixed rotation, or the IAU model of a text PCK), of date or fixed at an epoch. The pole in ICRF and
// the axes' rows are generic over the time offset's scalar, so that a dual offset gives their rate; the argument of
// latitude's score (spec 0030 (4)) about any pole. Plain data: the tables' views.
#include <cstdint>
#include <span>

#include "lunorbit/config.hpp"
#include "lunorbit/dynamics/three_body.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/real.hpp"
#include "lunorbit/math/vector_ops.hpp"
#include "lunorbit/time_frames/axes.hpp"
#include "lunorbit/time_frames/earth_orientation.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/pck.hpp"
#include "lunorbit/time_frames/spk_chain.hpp"
#include "lunorbit/time_frames/time_error.hpp"

namespace lunorbit::dynamics
{

// Where an axes' pole and rows come from.
enum class PoleSource : std::uint8_t
{
    Icrf,  // ICRF's z
    Earth, // the CIP from the Earth orientation table (precession and nutation; spec 0011 (6), spec 0032 revision 27)
    Itrf,  // ITRF's axes from the Earth orientation table, spec 0011 (3)-(6)'s Q R W (spec 0032 section 9.1)
    Rotating, // turning with two bodies: x towards the second, z along its orbit's angular momentum (section 10.3)
    Circular, // the same, two of a three-body model's bodies on their circles (section 11.3 (4))
    Pck,      // a body's axes from a binary PCK's frame and a fixed rotation (spec 0034 (1), (2)): the Moon's PA or ME
    Iau,      // a body's axes from the IAU model of a text PCK (spec 0008 (8))
};

// NOLINTBEGIN(readability-redundant-member-init)

// Axes as plain data: ICRF's, the Earth's equator, z its pole and x ICRF's x projected onto it (spec 0028 (18)), ITRF,
// or turning with two bodies (the second's state about the first from the ephemerides' chain, a pair per interval the
// files cover, in time order, views of the chain's owner, ADR-0007; or from a three-body model's circles and their
// epoch), of date (each use at its own epoch) or fixed at `epoch`.
struct OrbitAxesView
{
    PoleSource source{ PoleSource::Icrf };
    time_frames::EarthOrientationTable earth{}; // for PoleSource::Earth and PoleSource::Itrf
    bool fixed{ false };
    time_frames::Epoch< time_frames::TimeScale::TDB > epoch{}; // the fixed axes' epoch
    time_frames::ChainTable chain{};                           // for PoleSource::Rotating
    std::span< const time_frames::PointPair > pairs{};
    CircularBodies circles{};                                          // for PoleSource::Circular: the model's circles,
    time_frames::Epoch< time_frames::TimeScale::TDB > circles_epoch{}; // their epoch
    CircularBody first{ CircularBody::Primary };                       // and the axes' two bodies
    CircularBody second{ CircularBody::Secondary };
    time_frames::PckTable pck{};                       // for PoleSource::Pck: the orientation files' segments
    time_frames::PckFrame pck_frame{};                 // and the frame in them
    const time_frames::IauOrientation* iau{ nullptr }; // for PoleSource::Iau (its owner beside the view)
    bool equator{ false }; // for Pck and Iau: the body's equator (z its pole, x ICRF's x projected), not its rotation

    [[nodiscard]] LUNORBIT_HD bool icrf() const noexcept { return source == PoleSource::Icrf; }

    // Whether the axes turn with two bodies (section 10.3), from the ephemerides or the circles.
    [[nodiscard]] LUNORBIT_HD bool turning() const noexcept
    {
        return source == PoleSource::Rotating || source == PoleSource::Circular;
    }

    // Whether the axes are another body's than the Earth's, from its orientation (spec 0034 section 2.3).
    [[nodiscard]] LUNORBIT_HD bool body() const noexcept
    {
        return source == PoleSource::Pck || source == PoleSource::Iau;
    }
};

// NOLINTEND(readability-redundant-member-init)

// Section 10.3: the second body's state about the first at t + dt [km, km/s] from the axes' chain, a dual offset
// carrying its rates; outside the intervals the files cover an error. Section 11.3: on a three-body model's circles,
// (1) and (3) at the seconds from their epoch.
template< math::Real Dt >
[[nodiscard]] LUNORBIT_HD Expected< Vec< Dt, 6 >, time_frames::TimeError > rotating_state(
    const OrbitAxesView& a, const time_frames::Epoch< time_frames::TimeScale::TDB >& t, const Dt& dt ) noexcept
{
    if ( a.source == PoleSource::Circular )
    {
        const Dt seconds = Dt{ ( t - a.circles_epoch ).to_seconds() } + dt;
        return Vec< Dt, 6 >{ circular_state( a.circles, a.second, seconds ) -
                             circular_state( a.circles, a.first, seconds ) };
    }
    const double et = time_frames::spk_et( t, primal( dt ) );
    for ( const time_frames::PointPair& p : a.pairs )
    {
        if ( p.block_count == 0 || et < a.chain.blocks[p.first_block].start ||
             a.chain.blocks[p.first_block + p.block_count - 1].end < et )
        {
            continue;
        }
        const auto s = time_frames::pair_state( a.chain, p, t, dt );
        if ( !s )
        {
            break;
        }
        Vec< Dt, 6 > out;
        for ( int i = 0; i < 6; ++i )
        {
            out[i] = ( *s )[static_cast< std::size_t >( i )];
        }
        return out;
    }
    return Unexpected{ time_frames::TimeError::OutsideEphemerides };
}

// Section 10.3 (2): the rows in ICRF of the axes that turn with two bodies, from the second's state s about the first:
// x = r / |r|, z = ( r x v ) / |r x v|, y = z x x.
template< math::Real S >
[[nodiscard]] LUNORBIT_HD Mat3< S > rotating_rows( const Vec< S, 6 >& s ) noexcept
{
    const Vec3< S > r{ s[0], s[1], s[2] };
    const Vec3< S > v{ s[3], s[4], s[5] };
    const Vec3< S > h{ lunorbit::math::cross( r, v ) };
    const Vec3< S > x{ r / lunorbit::math::norm( r ) };
    const Vec3< S > z{ h / lunorbit::math::norm( h ) };
    const Vec3< S > y{ lunorbit::math::cross( z, x ) };
    Mat3< S > q;
    q.row( 0 ) = x.transpose();
    q.row( 1 ) = y.transpose();
    q.row( 2 ) = z.transpose();
    return q;
}

// Spec 0034 section 2.3: the rotation from ICRF to a body's body-fixed axes at t + dt (fixed axes at their epoch, their
// rate zero), from the binary PCK's frame or the IAU model; outside the orientation files' coverage an error.
template< math::Real Dt >
[[nodiscard]] LUNORBIT_HD Expected< Mat3< Dt >, time_frames::TimeError > body_rows(
    const OrbitAxesView& a, const time_frames::Epoch< time_frames::TimeScale::TDB >& t, const Dt& dt ) noexcept
{
    const time_frames::Epoch< time_frames::TimeScale::TDB > at = a.fixed ? a.epoch : t;
    const Dt offset = a.fixed ? Dt{ 0.0 } : dt;
    if ( a.source == PoleSource::Iau )
    {
        return time_frames::iau_rotation( *a.iau, at, offset );
    }
    const auto r = time_frames::pck_frame_rotation( a.pck, a.pck_frame, at, offset );
    if ( !r )
    {
        return Unexpected{ time_frames::TimeError::OutsideOrientation };
    }
    return *r;
}

// The axes' pole in ICRF at t + dt: ICRF's z, the Earth's celestial intermediate pole, the pole of its true equator
// (time_frames::celestial_pole; spec 0032 revision 27, as spec 0028 (18)), ITRF's z (off the CIP by the polar
// motion), or the second body's orbit's (section 10.3). Fixed axes at their epoch, their rate zero.
template< math::Real Dt >
[[nodiscard]] LUNORBIT_HD Expected< Vec3< Dt >, time_frames::TimeError > axes_pole(
    const OrbitAxesView& a, const time_frames::Epoch< time_frames::TimeScale::TDB >& t, const Dt& dt ) noexcept
{
    if ( a.source == PoleSource::Icrf )
    {
        return Vec3< Dt >{ Dt{ 0.0 }, Dt{ 0.0 }, Dt{ 1.0 } };
    }
    const time_frames::Epoch< time_frames::TimeScale::TDB > at = a.fixed ? a.epoch : t;
    const Dt offset = a.fixed ? Dt{ 0.0 } : dt;
    if ( a.turning() )
    {
        const auto s = rotating_state( a, at, offset );
        if ( !s )
        {
            return Unexpected{ s.error() };
        }
        const Vec3< Dt > r{ ( *s )[0], ( *s )[1], ( *s )[2] };
        const Vec3< Dt > v{ ( *s )[3], ( *s )[4], ( *s )[5] };
        const Vec3< Dt > h{ lunorbit::math::cross( r, v ) };
        return Vec3< Dt >{ h / lunorbit::math::norm( h ) };
    }
    if ( a.source == PoleSource::Itrf )
    {
        const auto q = time_frames::icrf_from_itrf( a.earth, at, offset );
        if ( !q )
        {
            return Unexpected{ q.error() };
        }
        return Vec3< Dt >{ ( *q )( 0, 2 ), ( *q )( 1, 2 ), ( *q )( 2, 2 ) };
    }
    if ( a.body() )
    {
        const auto r = body_rows( a, t, dt );
        if ( !r )
        {
            return Unexpected{ r.error() };
        }
        return Vec3< Dt >{ ( *r )( 2, 0 ), ( *r )( 2, 1 ), ( *r )( 2, 2 ) };
    }
    return time_frames::celestial_pole( a.earth, at, offset );
}

// Spec 0028 (18): the rows of the equator's axes about the pole z, in ICRF: x ICRF's x projected onto the equator,
// y = z x x.
template< math::Real S >
[[nodiscard]] LUNORBIT_HD Mat3< S > equator_rows( const Vec3< S >& z ) noexcept
{
    Vec3< S > x;
    if constexpr ( std::same_as< S, double > )
    {
        x = ( Vec3d{ 1.0, 0.0, 0.0 } - z[0] * z ).normalized();
    }
    else
    {
        const Vec3< S > v{ S{ 1.0 } - z[0] * z[0], -( z[0] * z[1] ), -( z[0] * z[2] ) };
        x = v / lunorbit::math::norm( v );
    }
    const Vec3< S > y{ lunorbit::math::cross( z, x ) };
    Mat3< S > q;
    q.row( 0 ) = x.transpose();
    q.row( 1 ) = y.transpose();
    q.row( 2 ) = z.transpose();
    return q;
}

// The axes' rows in ICRF at t + dt (the identity for ICRF's; ITRF's the transpose of spec 0011's Q R W; two bodies'
// section 10.3 (2), on the circles section 11.3 (4) to the rounding; another body's its orientation's rotation, spec
// 0034 (1) and (2) or spec 0008 (8)).
template< math::Real Dt >
[[nodiscard]] LUNORBIT_HD Expected< Mat3< Dt >, time_frames::TimeError > axes_rows(
    const OrbitAxesView& a, const time_frames::Epoch< time_frames::TimeScale::TDB >& t, const Dt& dt ) noexcept
{
    if ( a.icrf() )
    {
        return Mat3< Dt >{ Mat3< Dt >::Identity() };
    }
    if ( a.turning() )
    {
        const auto s = rotating_state( a, a.fixed ? a.epoch : t, a.fixed ? Dt{ 0.0 } : dt );
        if ( !s )
        {
            return Unexpected{ s.error() };
        }
        return rotating_rows( *s );
    }
    if ( a.source == PoleSource::Itrf )
    {
        const auto q = time_frames::icrf_from_itrf( a.earth, a.fixed ? a.epoch : t, a.fixed ? Dt{ 0.0 } : dt );
        if ( !q )
        {
            return Unexpected{ q.error() };
        }
        return Mat3< Dt >{ q->transpose() };
    }
    if ( a.body() && !a.equator )
    {
        return body_rows( a, t, dt );
    }
    const auto z = axes_pole( a, t, dt );
    if ( !z )
    {
        return Unexpected{ z.error() };
    }
    return equator_rows( *z );
}

// Spec 0030 (4) about the pole p: cos^2 of the argument of latitude of x ( r, v ), counted from the ascending node on
// p's equator, ( r . n )^2 / ( | r |^2 | n |^2 ), n = p x ( r x v ). With ICRF's pole, node_score's (arcs.hpp)
// formula, whose bits the flight keeps there.
template< math::Real S, math::Real P >
[[nodiscard]] LUNORBIT_HD S pole_node_score( const Vec< S, 6 >& x, const Vec3< P >& p ) noexcept
{
    const S hx = x[1] * x[5] - x[2] * x[4];
    const S hy = x[2] * x[3] - x[0] * x[5];
    const S hz = x[0] * x[4] - x[1] * x[3];
    const S nx = p[1] * hz - p[2] * hy;
    const S ny = p[2] * hx - p[0] * hz;
    const S nz = p[0] * hy - p[1] * hx;
    const S rn = x[0] * nx + x[1] * ny + x[2] * nz;
    const S r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
    return rn * rn / ( r2 * ( nx * nx + ny * ny + nz * nz ) );
}

// The height above p's equator, p . r: a node where it crosses zero (rising: ascending).
template< math::Real S, math::Real P >
[[nodiscard]] LUNORBIT_HD S pole_height( const Vec< S, 6 >& x, const Vec3< P >& p ) noexcept
{
    return p[0] * x[0] + p[1] * x[1] + p[2] * x[2];
}

} // namespace lunorbit::dynamics
