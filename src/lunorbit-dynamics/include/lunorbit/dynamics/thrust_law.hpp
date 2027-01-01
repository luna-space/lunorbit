// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Thrust laws (spec 0032 section 6.1, revision 14), tier K: the thrust's direction from a law's parameters and the
// state ( r, v ) about the dynamics' centre, in a local orbital frame of three axes: A along, O outward (in the orbit's
// plane, away from the centre's side) and H the orbital momentum's; or in ICRF's axes, fixed in space (revision 67).
// Generic over the state's scalar and the
// parameters' (dual numbers carry the partials); branch-free on data values (ADR-0005): the frame and the law are
// chosen once per arc.
#include <cstdint>

#include "lunorbit/config.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/real.hpp"
#include "lunorbit/math/vector_ops.hpp"

namespace lunorbit::dynamics
{

// The axes of a thrust law.
enum class ThrustFrame : std::uint8_t
{
    Rtn,  // position-based: A = T, O = R, H = N
    Tnw,  // velocity-based: A = T (the velocity), O = -N = T x W, H = W
    Icrf, // fixed in space: A = x, O = y, H = z, the angles a right ascension and a declination
};

template< math::Real S >
struct LawAxes
{
    Vec3< S > along;
    Vec3< S > outward;
    Vec3< S > momentum;
};

// The frame's axes at the state x: h = r x v, H = h / | h |; RTN: O = r / | r |, A = H x O; TNW: A = v / | v |,
// O = A x H. Where a burn turns h over, both turn over with it, at a state where they have no direction; ICRF's stay.
template< math::Real S >
[[nodiscard]] LUNORBIT_HD LawAxes< S > law_axes( ThrustFrame frame, const Vec< S, 6 >& x ) noexcept
{
    if ( frame == ThrustFrame::Icrf )
    {
        const S one{ 1.0 };
        const S zero{ 0.0 };
        LawAxes< S > fixed;
        fixed.along = Vec3< S >{ one, zero, zero };
        fixed.outward = Vec3< S >{ zero, one, zero };
        fixed.momentum = Vec3< S >{ zero, zero, one };
        return fixed;
    }
    const Vec3< S > r{ x.template head< 3 >() };
    const Vec3< S > v{ x.template tail< 3 >() };
    const Vec3< S > h = cross( r, v );
    const Vec3< S > momentum = h / norm( h );
    if ( frame == ThrustFrame::Rtn )
    {
        const Vec3< S > outward = r / norm( r );
        return LawAxes< S >{ .along = cross( momentum, outward ), .outward = outward, .momentum = momentum };
    }
    const Vec3< S > along = v / norm( v );
    return LawAxes< S >{ .along = along, .outward = cross( along, momentum ), .momentum = momentum };
}

// `along_track`: the RTN axes' T.
struct AlongTrackDirection
{
    template< math::Real S >
    [[nodiscard]] LUNORBIT_HD Vec3< S > operator()( const Vec< S, 6 >& x ) const noexcept
    {
        return law_axes( ThrustFrame::Rtn, x ).along;
    }
};

// `spherical`: d = cos b ( cos a A + sin a O ) + sin b H, a in the orbit's plane towards O, b out of it towards H; in
// ICRF the right ascension a and the declination b.
template< math::Real P = double >
struct SphericalDirection
{
    ThrustFrame frame{ ThrustFrame::Rtn };
    P in_plane{};
    P out_of_plane{};

    template< math::Real S >
    [[nodiscard]] LUNORBIT_HD Vec3< S > operator()( const Vec< S, 6 >& x ) const noexcept
    {
        const LawAxes< S > axes = law_axes( frame, x );
        const S a{ in_plane };
        const S b{ out_of_plane };
        const S cb = cos( b );
        const S along = cb * cos( a );
        const S outward = cb * sin( a );
        const S momentum = sin( b );
        Vec3< S > out;
        for ( int k = 0; k < 3; ++k )
        {
            out[k] = along * axes.along[k] + outward * axes.outward[k] + momentum * axes.momentum[k];
        }
        return out;
    }
};

// `stereographic`: d = ( 2u O + 2w H + ( 1 - u^2 - w^2 ) A ) / ( 1 + u^2 + w^2 ), spec 0021 (15)'s projection about A.
template< math::Real P = double >
struct StereographicDirection
{
    ThrustFrame frame{ ThrustFrame::Rtn };
    P u{};
    P w{};

    template< math::Real S >
    [[nodiscard]] LUNORBIT_HD Vec3< S > operator()( const Vec< S, 6 >& x ) const noexcept
    {
        const LawAxes< S > axes = law_axes( frame, x );
        const S su{ u };
        const S sw{ w };
        const S rho2 = su * su + sw * sw;
        const S scale = 1.0 / ( 1.0 + rho2 );
        const S along = ( 1.0 - rho2 ) * scale;
        const S outward = 2.0 * su * scale;
        const S momentum = 2.0 * sw * scale;
        Vec3< S > out;
        for ( int k = 0; k < 3; ++k )
        {
            out[k] = along * axes.along[k] + outward * axes.outward[k] + momentum * axes.momentum[k];
        }
        return out;
    }
};

} // namespace lunorbit::dynamics
