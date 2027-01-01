// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// GPU vs CPU for Dual< double, 3 > (ADR-0018, ADR-0019 R3). The two-body Jacobian uses only IEEE
// + - * / and the correctly rounded sqrt; with FMA contraction disabled on both sides, device and host
// results must be bitwise identical.
#include <array>
#include <cmath>
#include <cstddef>
#include <random>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/math/boundary.hpp"
#include "lunorbit/math/dual.hpp"

#include "../test_functions.hpp"
#include "../two_body_dual.hpp"
#include "chebyshev_kernels.hpp"
#include "dual_kernels.hpp"

TEST_CASE( "CUDA Dual two-body Jacobian is bitwise equal to the host", "[dual][cuda]" )
{
    if ( lunorbit::math::cuda_test::device_count() == 0 )
    {
        SKIP( "no CUDA device" );
    }
    const double mu{ 398600.4415 };
    const std::size_t n{ 50000 };
    std::mt19937_64 rng{ 5 };
    std::uniform_real_distribution< double > u{ -42000.0, 42000.0 };
    std::vector< double > pos( 3 * n ); // ( n ): n elements; { n } would be one element
    for ( auto& x : pos )
    {
        x = u( rng );
    }
    std::vector< double > acc( 3 * n );
    std::vector< double > jac( 9 * n );
    const auto r = lunorbit::math::cuda_test::two_body_jacobian_on_device( pos.data(), mu, acc.data(), jac.data(), n );
    INFO( r.message );
    REQUIRE( r.ok );

    std::size_t mismatches{ 0 };
    for ( std::size_t i{ 0 }; i < n; ++i )
    {
        std::array< double, 3 > a{};
        std::array< double, 9 > j{};
        lunorbit::math::test::two_body_jacobian( pos.data() + 3 * i, mu, a.data(), j.data() );
        for ( std::size_t k{ 0 }; k < 3; ++k )
        {
            mismatches += a[k] != acc[3 * i + k] ? 1U : 0U;
        }
        for ( std::size_t k{ 0 }; k < 9; ++k )
        {
            mismatches += j[k] != jac[9 * i + k] ? 1U : 0U;
        }
    }
    CHECK( mismatches == 0 );
}

TEST_CASE( "CUDA derivative boundary with Bounded storage is bitwise equal to the host", "[boundary][cuda]" )
{
    if ( lunorbit::math::cuda_test::device_count() == 0 )
    {
        SKIP( "no CUDA device" );
    }
    using Bd = lunorbit::math::Dual< double, lunorbit::math::Bounded< 16 > >;
    const std::size_t n_points{ 20000 };
    const std::size_t n{ 10 };
    std::mt19937_64 rng{ 43 };
    std::uniform_real_distribution< double > u{ -1.0, 1.0 };
    std::vector< double > in_values( 7 * n_points );
    std::vector< double > in_derivatives( 7 * n * n_points );
    for ( std::size_t i{ 0 }; i < n_points; ++i )
    {
        const std::array< double, 7 > x{ 7000.0 + 30000.0 * std::fabs( u( rng ) ),
                                         7000.0 * u( rng ),
                                         7000.0 * u( rng ),
                                         7.0 * u( rng ),
                                         7.0 * u( rng ),
                                         7.0 * u( rng ),
                                         398600.4415 };
        for ( std::size_t k{ 0 }; k < 7; ++k )
        {
            in_values[7 * i + k] = x[k];
        }
    }
    for ( auto& d : in_derivatives )
    {
        d = u( rng );
    }
    std::vector< double > out_values( 6 * n_points );
    std::vector< double > out_derivatives( 6 * n * n_points );
    const auto r = lunorbit::math::cuda_test::boundary_rhs_on_device(
        in_values.data(), in_derivatives.data(), n, out_values.data(), out_derivatives.data(), n_points );
    INFO( r.message );
    REQUIRE( r.ok );

    std::size_t mismatches{ 0 };
    for ( std::size_t i{ 0 }; i < n_points; ++i )
    {
        std::array< Bd, 7 > in{};
        for ( std::size_t k{ 0 }; k < 7; ++k )
        {
            in[k] = Bd::variable( in_values[7 * i + k], 0, n );
            for ( std::size_t c{ 0 }; c < n; ++c )
            {
                in[k].d[c] = in_derivatives[7 * n * i + n * k + c];
            }
        }
        const auto y = lunorbit::math::through_boundary( lunorbit::math::test::TwoBodyJ2Rhs{}, in );
        for ( std::size_t j{ 0 }; j < 6; ++j )
        {
            mismatches += y[j].v != out_values[6 * i + j] ? 1U : 0U;
            for ( std::size_t c{ 0 }; c < n; ++c )
            {
                mismatches += y[j].d[c] != out_derivatives[6 * n * i + n * j + c] ? 1U : 0U;
            }
        }
    }
    CHECK( mismatches == 0 );
}
