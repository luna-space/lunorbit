// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The `costates` thrust law (spec 0032 section 7.9), tier K: the costates on their sphere (spec 0028 (20)) and the
// law's direction over a piece between two nodes. The thrust's direction depends on the costates' direction alone, so a
// node is moved by four coordinates w of the stereographic map about a centre on the unit sphere, its basis the
// Householder reflection's complement of the centre (moved here from the collocation, which forwards to it with the
// same bits).
#include "lunorbit/config.hpp"
#include "lunorbit/dynamics/averaged.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/real.hpp"
#include "lunorbit/time_frames/epoch.hpp"

namespace lunorbit::dynamics
{

// An orthonormal basis of the complement of a unit vector: four columns.
using CostateBasis = Eigen::Matrix< double, 5, 4 >;

// An orthonormal basis of the complement of the unit vector u: columns 1 to 4 of the Householder reflection that takes
// e_0 to u (or to -u, where u is near e_0).
[[nodiscard]] LUNORBIT_HD inline CostateBasis costate_complement( const Costates< double >& u ) noexcept
{
    Eigen::Matrix< double, 5, 1 > v = u;
    v[0] += u[0] > 0.0 ? 1.0 : -1.0;
    const Eigen::Matrix< double, 5, 5 > h =
        Eigen::Matrix< double, 5, 5 >::Identity() - 2.0 * v * v.transpose() / v.squaredNorm();
    return h.rightCols< 4 >();
}

// (20): the costates at w on the sphere of the unit centre: ( ( 1 - |w|^2 ) centre + 2 basis w ) / ( 1 + |w|^2 ).
template< math::Real T >
[[nodiscard]] LUNORBIT_HD Costates< T > on_sphere(
    const Costates< double >& centre, const CostateBasis& basis, const Vec< T, 4 >& w ) noexcept
{
    const T w2 = w[0] * w[0] + w[1] * w[1] + w[2] * w[2] + w[3] * w[3];
    Costates< T > out;
    for ( int c = 0; c < 5; ++c )
    {
        T v = ( 1.0 - w2 ) * centre[c];
        for ( int k = 0; k < 4; ++k )
        {
            v = v + 2.0 * basis( c, k ) * w[k];
        }
        out[c] = v / ( 1.0 + w2 );
    }
    return out;
}

// Section 7.9: the law over one piece between nodes i and i + 1, in fixed axes (`rows`, ICRF's in their rows) about a
// centre of gm `mu`: lambda( t ) = from + sigma ( to - from ), sigma = offset + ( t - epoch ) / span, the piece's own
// epoch and the nodes' span; the thrust along spec 0028 (16)'s primer of the state turned into the axes, turned back.
// P: double, or pass 2's dual (the nodes, the offset and the span on their columns).
template< math::Real P = double >
struct CostateDirection
{
    using Tdb = time_frames::Epoch< time_frames::TimeScale::TDB >;

    Mat3d rows{ Mat3d::Identity() };
    double mu{ 0.0 }; // km^3/s^2
    Costates< P > from{ Costates< P >::Zero() };
    Costates< P > to{ Costates< P >::Zero() };
    P offset{ 0.0 };
    P span{ 1.0 }; // s
    // NOLINTNEXTLINE(readability-redundant-member-init): reported once pass 2 instantiates the law in duals
    Tdb epoch;

    template< math::Real S, math::Real Dt >
    [[nodiscard]] LUNORBIT_HD Vec3< S > operator()(
        const Tdb& t_ref, const Dt& dt, const Vec< S, 6 >& x ) const noexcept
    {
        const S sigma = S{ offset } + ( S{ ( t_ref - epoch ).to_seconds() } + S{ dt } ) / S{ span };
        Costates< S > lambda;
        for ( int j = 0; j < 5; ++j )
        {
            const S a{ from[j] };
            lambda[j] = a + sigma * ( S{ to[j] } - a );
        }
        Vec6< S > local;
        for ( int r = 0; r < 3; ++r )
        {
            local[r] = rows( r, 0 ) * x[0] + rows( r, 1 ) * x[1] + rows( r, 2 ) * x[2];
            local[3 + r] = rows( r, 0 ) * x[3] + rows( r, 1 ) * x[4] + rows( r, 2 ) * x[5];
        }
        const Vec3< S > d = steered_direction( local, lambda, mu );
        Vec3< S > out;
        for ( int c = 0; c < 3; ++c )
        {
            out[c] = rows( 0, c ) * d[0] + rows( 1, c ) * d[1] + rows( 2, c ) * d[2];
        }
        return out;
    }
};

} // namespace lunorbit::dynamics
