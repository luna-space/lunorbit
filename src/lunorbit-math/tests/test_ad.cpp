// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Derivatives in one call (lunorbit/math/host/ad.hpp): every result equals seeding by hand, bitwise.
#include <cmath>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/host/ad.hpp"
#include "lunorbit/math/jacobian.hpp"
#include "lunorbit/math/real.hpp"
#include "lunorbit/math/vector_ops.hpp"

namespace lunorbit_unity_id
{

namespace
{

using lunorbit::Mat3d;
using lunorbit::Vec3;
using lunorbit::Vec3d;

const auto f = []( const auto& x ) { return lunorbit::sin( x ) * lunorbit::exp( 0.5 * x ); };

const auto acceleration = []( const auto& r, const auto& mu )
{
    using T = std::remove_cvref_t< decltype( r[0] ) >;
    const T r2 = lunorbit::squared_norm( r );
    const T k = -mu / ( r2 * lunorbit::sqrt( r2 ) );
    return Vec3< T >{ k * r };
};

const auto potential = []( const auto& r ) { return 398600.4415 / lunorbit::norm( r ); };

Vec3d r0()
{
    return Vec3d{ 7000.0, 1000.0, -500.0 };
}
constexpr double mu0 = 398600.4415;

} // namespace

TEST_CASE( "lunorbit::ad::derivative: scalar function", "[ad]" )
{
    const auto [y, dy] = lunorbit::ad::derivative( f, 0.7 );
    using D1 = lunorbit::math::Dual< double, lunorbit::math::Static< 1 > >;
    const D1 manual = f( D1::variable( 0.7, 0 ) );
    CHECK( y == manual.v );
    CHECK( dy == manual.d[0] );
    CHECK( std::fabs( dy - ( std::cos( 0.7 ) + 0.5 * std::sin( 0.7 ) ) * std::exp( 0.35 ) ) < 1e-15 );
}

TEST_CASE( "lunorbit::ad::jacobian: blocks per input, constants, bitwise equal to seeding by hand", "[ad]" )
{
    using D4 = lunorbit::math::Dual< double, lunorbit::math::Static< 4 > >;
    const auto manual = acceleration( lunorbit::math::seed< D4 >( r0() ), D4::variable( mu0, 3 ) );
    const auto j = lunorbit::math::jacobian( manual );

    const auto [a, da_dr, da_dmu] = lunorbit::ad::jacobian( acceleration, r0(), mu0 );
    static_assert( std::is_same_v< std::remove_cvref_t< decltype( da_dr ) >, Mat3d > );
    static_assert( std::is_same_v< std::remove_cvref_t< decltype( da_dmu ) >, Vec3d > );
    CHECK( a == lunorbit::math::values( manual ) );
    CHECK( da_dr == j.leftCols< 3 >() );
    CHECK( da_dmu == j.col( 3 ) );

    // mu as a constant: three columns only.
    using D3 = lunorbit::math::Dual< double, lunorbit::math::Static< 3 > >;
    const auto manual3 = acceleration( lunorbit::math::seed< D3 >( r0() ), mu0 );
    const auto [a3, da_dr3] = lunorbit::ad::jacobian( acceleration, r0(), lunorbit::ad::constant( mu0 ) );
    CHECK( a3 == a );
    CHECK( da_dr3 == lunorbit::math::jacobian( manual3 ) );
}

TEST_CASE( "lunorbit::ad::gradient and mixed shapes", "[ad]" )
{
    const auto [u, du] = lunorbit::ad::gradient( potential, r0() );
    static_assert( std::is_same_v< std::remove_cvref_t< decltype( du ) >, Vec3d > );
    CHECK( u == potential( r0() ) );
    CHECK( ( du - acceleration( r0(), mu0 ) ).cwiseAbs().maxCoeff() <= 1e-15 * du.cwiseAbs().maxCoeff() );

    // Two scalar inputs, scalar output: two doubles.
    const auto [z, dz_dx, dz_dy] =
        lunorbit::ad::gradient( []( const auto& x, const auto& y ) { return x * y + lunorbit::sin( x ); }, 2.0, 3.0 );
    CHECK( z == 6.0 + std::sin( 2.0 ) );
    CHECK( dz_dx == 3.0 + std::cos( 2.0 ) );
    CHECK( dz_dy == 2.0 );

    // Scalar input, vector output: a column.
    const auto [p, dp] = lunorbit::ad::jacobian(
        []( const auto& t )
        { return lunorbit::Vec< std::remove_cvref_t< decltype( t ) >, 2 >{ lunorbit::cos( t ), lunorbit::sin( t ) }; },
        0.3 );
    static_assert( std::is_same_v< std::remove_cvref_t< decltype( dp ) >, lunorbit::Vec< double, 2 > > );
    CHECK( p[0] == std::cos( 0.3 ) );
    CHECK( dp[0] == -std::sin( 0.3 ) );
    CHECK( dp[1] == std::cos( 0.3 ) );

    // An Eigen expression of the inputs is evaluated while the inputs exist.
    const auto [twice, d_twice] = lunorbit::ad::jacobian( []( const auto& r ) { return 2.0 * r; }, r0() );
    CHECK( twice == 2.0 * r0() );
    CHECK( d_twice == 2.0 * Mat3d::Identity() );
}

} // namespace lunorbit_unity_id
