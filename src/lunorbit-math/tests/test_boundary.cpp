// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Default derivative boundary (boundary.hpp): spec 0004, eq. (7) and acceptance test 9.
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <random>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/math/boundary.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/host/dynamic.hpp"

#include "test_functions.hpp"

namespace lunorbit_unity_id
{

using lunorbit::math::Bounded;
using lunorbit::math::Dual;
using lunorbit::math::Dynamic;
using lunorbit::math::Static;
using lunorbit::math::test::two_body_j2_rhs;

namespace
{

constexpr std::size_t p_columns{ 50 };

bool same_bits( double a, double b )
{
    return std::bit_cast< std::uint64_t >( a ) == std::bit_cast< std::uint64_t >( b );
}

// Inputs u = ( r, v, mu ) carrying P random derivative columns (as if from earlier computations).
template< class D >
std::array< D, 7 > random_inputs( std::mt19937_64& rng )
{
    std::uniform_real_distribution< double > u{ -1.0, 1.0 };
    const std::array< double, 7 > values{ 6778.0 + 100.0 * u( rng ),
                                          1234.5 * u( rng ),
                                          2500.0 * u( rng ),
                                          7.6 * u( rng ),
                                          7.6 * u( rng ),
                                          1.0 * u( rng ),
                                          398600.4415 };
    std::array< D, 7 > in{};
    for ( std::size_t i{ 0 }; i < 7; ++i )
    {
        in[i] = D::variable( values[i], 0, p_columns ); // sizes the columns
        for ( std::size_t c{ 0 }; c < p_columns; ++c )
        {
            in[i].d[c] = u( rng ) * ( i == 6 ? 1e3 : 1.0 );
        }
    }
    return in;
}

template< class DA, class DB >
void check_same( const std::array< DA, 6 >& got, const std::array< DB, 6 >& expected )
{
    for ( std::size_t j{ 0 }; j < 6; ++j )
    {
        CHECK( same_bits( got[j].v, expected[j].v ) ); // values: same operations as the plain evaluation
        REQUIRE( got[j].columns() == p_columns );
        double scale{ 0.0 };
        for ( std::size_t c{ 0 }; c < p_columns; ++c )
        {
            scale = std::fmax( scale, std::fabs( expected[j].d[c] ) );
        }
        for ( std::size_t c{ 0 }; c < p_columns; ++c )
        {
            CHECK( std::fabs( got[j].d[c] - expected[j].d[c] ) <= 1e-14 * scale );
        }
    }
}

} // namespace

TEST_CASE( "Boundary composition equals direct evaluation with all columns (spec 0004 test 9)", "[boundary]" )
{
    const auto rhs = []( const auto& u ) { return two_body_j2_rhs( u ); };
    std::mt19937_64 rng{ 37 };
    for ( int trial{ 0 }; trial < 50; ++trial )
    {
        using DD = Dual< double, Dynamic >;
        const auto u = random_inputs< DD >( rng );
        const auto direct = two_body_j2_rhs( u );                        // 50 columns through the model
        const auto bounded = lunorbit::math::through_boundary( rhs, u ); // 7 local columns, then eq. (7)
        check_same( bounded, direct );

        // Same inputs with Bounded and Static storage.
        using DB = Dual< double, Bounded< 64 > >;
        using DS = Dual< double, Static< p_columns > >;
        std::array< DB, 7 > ub{};
        std::array< DS, 7 > us{};
        for ( std::size_t i{ 0 }; i < 7; ++i )
        {
            ub[i] = DB::variable( u[i].v, 0, p_columns );
            us[i] = DS{ u[i].v };
            for ( std::size_t c{ 0 }; c < p_columns; ++c )
            {
                ub[i].d[c] = u[i].d[c];
                us[i].d[c] = u[i].d[c];
            }
        }
        check_same( lunorbit::math::through_boundary( rhs, ub ), direct );
        check_same( lunorbit::math::through_boundary( rhs, us ), direct );
    }
}

TEST_CASE( "Boundary values equal the plain double evaluation", "[boundary]" )
{
    std::mt19937_64 rng{ 41 };
    const auto u = random_inputs< Dual< double, Dynamic > >( rng );
    std::array< double, 7 > plain{};
    for ( std::size_t i{ 0 }; i < 7; ++i )
    {
        plain[i] = u[i].v;
    }
    const auto y = lunorbit::math::through_boundary( []( const auto& x ) { return two_body_j2_rhs( x ); }, u );
    const auto yp = two_body_j2_rhs( plain );
    for ( std::size_t j{ 0 }; j < 6; ++j )
    {
        CHECK( same_bits( y[j].v, yp[j] ) );
    }
}

} // namespace lunorbit_unity_id
