// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Fixed-order reductions (vector_ops.hpp) and Eigen vectors of duals (eigen.hpp); ADR-0006 item 4.
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <random>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/vector_ops.hpp"

namespace lunorbit_unity_id
{

using Catch::Matchers::WithinRel;
using lunorbit::math::Dual;
using lunorbit::math::Static;

namespace
{

using D3 = Dual< double, Static< 3 > >;

bool same_bits( double a, double b )
{
    return std::bit_cast< std::uint64_t >( a ) == std::bit_cast< std::uint64_t >( b );
}

} // namespace

TEST_CASE( "dot, squared_norm, norm and cross on std::array and Eigen", "[vector_ops]" )
{
    namespace m = lunorbit::math;
    constexpr std::array< double, 3 > a{ 1.0, 2.0, 3.0 };
    constexpr std::array< double, 3 > b{ -4.0, 0.5, 2.0 };
    STATIC_CHECK( m::dot( a, b ) == -4.0 + 1.0 + 6.0 );
    STATIC_CHECK( m::squared_norm( a ) == 14.0 );
    constexpr auto c = m::cross( a, b ); // (2*2 - 3*0.5, 3*-4 - 1*2, 1*0.5 - 2*-4)
    STATIC_CHECK( c[0] == 2.5 );
    STATIC_CHECK( c[1] == -14.0 );
    STATIC_CHECK( c[2] == 8.5 );

    const lunorbit::Vec3d ea{ 1.0, 2.0, 3.0 };
    const lunorbit::Vec3d eb{ -4.0, 0.5, 2.0 };
    CHECK( m::dot( ea, eb ) == 3.0 );
    CHECK( m::norm( ea ) == std::sqrt( 14.0 ) );
    const lunorbit::Vec3d ec{ m::cross( ea, eb ) };
    CHECK( ec[0] == 2.5 );
    CHECK( ec[1] == -14.0 );
    CHECK( ec[2] == 8.5 );
}

TEST_CASE( "Reductions are bitwise equal across scalar types and containers", "[vector_ops]" )
{
    namespace m = lunorbit::math;
    std::mt19937_64 rng{ 23 };
    std::uniform_real_distribution< double > u{ -1e4, 1e4 };
    for ( int i{ 0 }; i < 1000; ++i )
    {
        const std::array< double, 3 > a{ u( rng ), u( rng ), u( rng ) };
        const std::array< double, 3 > b{ u( rng ), u( rng ), u( rng ) };
        const lunorbit::Vec3d ea{ a[0], a[1], a[2] };
        const lunorbit::Vec3d eb{ b[0], b[1], b[2] };
        lunorbit::Vec3< D3 > da;
        lunorbit::Vec3< D3 > db;
        for ( int k{ 0 }; k < 3; ++k )
        {
            const auto ku = static_cast< std::size_t >( k );
            da[k] = D3::variable( a[ku], ku );
            db[k] = D3{ b[ku] };
        }
        const double d{ m::dot( a, b ) };
        CHECK( same_bits( m::dot( ea, eb ), d ) );
        CHECK( same_bits( m::dot( da, db ).v, d ) );
        CHECK( same_bits( m::squared_norm( a ), m::dot( a, a ) ) );
        CHECK( same_bits( m::norm( da ).v, m::norm( a ) ) );
        const auto cd = m::cross( da, db );
        const auto ce = m::cross( ea, eb );
        for ( int k{ 0 }; k < 3; ++k )
        {
            CHECK( same_bits( cd[k].v, ce[k] ) );
        }
        // Gradient of |a|: a / |a|.
        CHECK_THAT( m::norm( da ).d[0], WithinRel( a[0] / m::norm( a ), 1e-15 ) );
    }
}

TEST_CASE( "Eigen fixed-size vectors and matrices of duals", "[vector_ops][eigen]" )
{
    const lunorbit::Mat3d r{ { 0.0, -1.0, 0.0 }, { 1.0, 0.0, 0.0 }, { 0.0, 0.0, 1.0 } }; // 90 deg about z
    lunorbit::Vec3< D3 > x;
    for ( int k{ 0 }; k < 3; ++k )
    {
        x[k] = D3::variable( 1.0 + k, static_cast< std::size_t >( k ) );
    }
    const lunorbit::Vec3< D3 > y{ r * x };             // Matrix< double > * Vector< Dual >
    const lunorbit::Vec3< D3 > z{ 2.0 * y - x / 4.0 }; // scalar operations
    CHECK( y[0].v == -2.0 );
    CHECK( y[0].d[1] == -1.0 );
    CHECK( y[1].d[0] == 1.0 );
    CHECK( z[2].v == 2.0 * 3.0 - 3.0 / 4.0 );
    CHECK( z[2].d[2] == 2.0 - 0.25 );
}

} // namespace lunorbit_unity_id
