// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// GPU vs CPU for the tier-K Chebyshev template (ADR-0018, ADR-0019 R3).
// With FMA contraction disabled on both sides (--fmad=false,
// -ffp-contract=off), Clenshaw uses only IEEE add/sub/mul, so device and host
// results must be bitwise identical.
#include <cstddef>
#include <random>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/math/chebyshev.hpp"

#include "chebyshev_kernels.hpp"

TEST_CASE( "CUDA Chebyshev evaluation is bitwise equal to the host", "[chebyshev][cuda]" )
{
    if ( lunorbit::math::cuda_test::device_count() == 0 )
    {
        SKIP( "no CUDA device" );
    }
    std::mt19937_64 rng{ 42 };
    std::uniform_real_distribution< double > u{ -1.0, 1.0 };
    std::vector< double > c( 13 ); // ( n ): n elements; { n } would be one element
    for ( auto& x : c )
    {
        x = u( rng );
    }
    const std::size_t n{ 100000 };
    std::vector< double > tau( n );
    for ( auto& t : tau )
    {
        t = u( rng );
    }
    std::vector< double > value( n );
    std::vector< double > derivative( n );
    const auto r = lunorbit::math::cuda_test::evaluate_on_device(
        c.data(), c.size(), tau.data(), value.data(), derivative.data(), n );
    INFO( r.message );
    REQUIRE( r.ok );
    std::size_t mismatches{ 0 };
    for ( std::size_t i{ 0 }; i < n; ++i )
    {
        const auto host = lunorbit::math::chebyshev_sum_and_derivative( c.data(), c.size(), tau[i] );
        mismatches += ( host.value != value[i] || host.derivative != derivative[i] ) ? 1U : 0U;
    }
    CHECK( mismatches == 0 );
}
