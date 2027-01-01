// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Generic test functions shared by the lunorbit-math tests.
#include <array>

#include "lunorbit/config.hpp"
#include "lunorbit/math/real.hpp"
#include "lunorbit/math/vector_ops.hpp"

namespace lunorbit::math::test
{

// A generic expression using every arithmetic form and most elementary functions (two inputs), smooth
// for x in [0.5, 4], y in [-2, 2] so that finite differences are a usable oracle.
template< Real T >
T mixed_expression( const T& x, const T& y )
{
    namespace m = lunorbit::math;
    const T r{ m::sqrt( m::square( x ) + m::square( y ) ) };
    T f{ r * m::sin( x ) / m::exp( y ) - m::atan2( y, x ) };
    f += 2.0 * m::log( m::abs( x ) ) - m::cos( y ) / 3.0;
    f -= m::pow( r, 1.5 ) + 1.0 / ( 2.0 + m::atan( x * y ) ); // atan > -pi/2: no pole
    f *= 0.5 - m::cbrt( y + 3.0 );                            // away from cbrt's infinite slope at 0
    f /= 2.0 + m::tan( 0.1 * x );
    return f + ( 4.0 - m::asin( 0.1 * y ) * m::acos( 0.2 * x ) );
}

} // namespace lunorbit::math::test

namespace lunorbit::math::test
{

// Slice-like right-hand side (spec 0001, eq. (1) without third bodies): u = ( r, v, mu ) ->
// ( v, a ), with a = -mu r / |r|^3 + J2 acceleration (field axis = z). Generic over the scalar.
inline constexpr double earth_radius_km{ 6378.1363 };
inline constexpr double earth_j2{ 1.0826261738522e-3 };

template< class T >
LUNORBIT_HD std::array< T, 6 > two_body_j2_rhs( const std::array< T, 7 >& u )
{
    namespace m = lunorbit::math;
    const std::array< T, 3 > r{ u[0], u[1], u[2] };
    const T& mu{ u[6] };
    const T r_norm2{ m::squared_norm( r ) };
    const T r_norm{ m::sqrt( r_norm2 ) };
    const T central{ -mu / ( r_norm2 * r_norm ) };
    const T z2{ m::square( r[2] ) / r_norm2 };
    const T k{ -1.5 * earth_j2 * m::square( earth_radius_km ) * mu / ( m::square( r_norm2 ) * r_norm ) };
    return { u[3],
             u[4],
             u[5],
             central * r[0] + k * r[0] * ( 1.0 - 5.0 * z2 ),
             central * r[1] + k * r[1] * ( 1.0 - 5.0 * z2 ),
             central * r[2] + k * r[2] * ( 3.0 - 5.0 * z2 ) };
}

// Function object for the RHS (device code cannot call host lambdas).
struct TwoBodyJ2Rhs
{
    template< class T >
    LUNORBIT_HD std::array< T, 6 > operator()( const std::array< T, 7 >& u ) const
    {
        return two_body_j2_rhs( u );
    }
};

} // namespace lunorbit::math::test
