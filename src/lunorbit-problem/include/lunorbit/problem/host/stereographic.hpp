// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// A burn's parametrisation for the optimiser (spec 0021 revision 6, (15)), tier H: the direction by the inverse
// stereographic projection
//
//   d( u, w ) = ( 2u, 2w, 1 - u^2 - w^2 ) / ( 1 + u^2 + w^2 )
//
// about a reference axis (the third column of the axes R, in RTN): a unit vector for every ( u, w ), smooth on the
// whole plane, d( 0, 0 ) the axis, its opposite reached only at infinity; the magnitude as two parts bounded below by
// zero, dv = ( s+ - s- ) R d( u, w ), so that s+ + s- (the objective) is | dv | at the optimum and linear, and dv
// passes smoothly through zero. Generic over the scalar (dual numbers carry the partials).
#include <array>
#include <cmath>

#include <Eigen/Core>
#include <Eigen/Geometry>

#include "lunorbit/math/eigen.hpp"

namespace lunorbit::problem
{

// d( u, w ) in the axes whose third is the reference.
template< class T >
[[nodiscard]] std::array< T, 3 > stereographic( const T& u, const T& w )
{
    const T rho2 = u * u + w * w;
    const T scale = 1.0 / ( 1.0 + rho2 );
    return { 2.0 * u * scale, 2.0 * w * scale, ( 1.0 - rho2 ) * scale };
}

// Orthonormal axes whose third is `axis` (normalised): the first is the component of the axis's least-aligned unit
// vector orthogonal to it, the second their cross product (right-handed).
[[nodiscard]] inline Mat3d axes_about( const Vec3d& axis )
{
    const Vec3d a = axis.normalized();
    Eigen::Index least = 0;
    a.cwiseAbs().minCoeff( &least );
    const Vec3d e = Vec3d::Unit( least );
    const Vec3d first = ( e - a * a.dot( e ) ).normalized();
    Mat3d out;
    out.col( 0 ) = first;
    out.col( 1 ) = a.cross( first );
    out.col( 2 ) = a;
    return out;
}

// ( u, w ) of a unit direction given in the axes' frame (its third component not -1): u = d_x / ( 1 + d_z ),
// w = d_y / ( 1 + d_z ).
[[nodiscard]] inline Eigen::Vector2d stereographic_of( const Vec3d& d )
{
    return Eigen::Vector2d{ d[0] / ( 1.0 + d[2] ), d[1] / ( 1.0 + d[2] ) };
}

// (15): dv = ( s+ - s- ) R d( u, w ) in RTN.
template< class T >
[[nodiscard]] std::array< T, 3 > burn_vector( const T& plus, const T& minus, const T& u, const T& w, const Mat3d& axes )
{
    const std::array< T, 3 > d = stereographic( u, w );
    const T size = plus - minus;
    std::array< T, 3 > out{};
    for ( std::size_t k = 0; k < 3; ++k )
    {
        const auto row = static_cast< Eigen::Index >( k );
        out[k] = size * ( axes( row, 0 ) * d[0] + axes( row, 1 ) * d[1] + axes( row, 2 ) * d[2] );
    }
    return out;
}

} // namespace lunorbit::problem
