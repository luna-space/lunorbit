// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Tests for lunorbit/math/chebyshev.hpp (spec 0002, eqs. (3)-(4)).
#include <array>
#include <cmath>
#include <cstddef>
#include <random>
#include <vector>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "lunorbit/math/chebyshev.hpp"

namespace lunorbit_unity_id
{

using Catch::Matchers::WithinAbs;
using lunorbit::math::chebyshev_sum;
using lunorbit::math::chebyshev_sum_and_derivative;

namespace
{

// Reference: three-term recurrence, summed term by term (spec 0002).
double recurrence_sum( const std::vector< double >& c, double tau )
{
    double tkm1{ 1.0 };
    double tk{ tau };
    double sum{ c[0] };
    if ( c.size() > 1 )
    {
        sum += c[1] * tau;
    }
    for ( std::size_t k{ 2 }; k < c.size(); ++k )
    {
        const double tkp1{ 2.0 * tau * tk - tkm1 };
        sum += c[k] * tkp1;
        tkm1 = tk;
        tk = tkp1;
    }
    return sum;
}

std::vector< double > unit_coefficients( std::size_t k )
{
    std::vector< double > c( k + 1, 0.0 ); // count constructor: braces would make { k + 1, 0.0 }
    c[k] = 1.0;
    return c;
}

} // namespace

TEST_CASE( "Chebyshev polynomials match cos(k acos(tau))", "[chebyshev]" )
{
    for ( std::size_t k{ 0 }; k <= 20; ++k )
    {
        const auto c = unit_coefficients( k );
        for ( int i{ -50 }; i <= 50; ++i )
        {
            const double tau{ 0.02 * i };
            const double expected{ std::cos( static_cast< double >( k ) * std::acos( tau ) ) };
            CHECK_THAT( chebyshev_sum( c.data(), c.size(), tau ), WithinAbs( expected, 1e-13 ) );
        }
    }
}

TEST_CASE( "Chebyshev derivative matches k sin(k theta) / sin(theta)", "[chebyshev]" )
{
    for ( std::size_t k{ 1 }; k <= 20; ++k )
    {
        const auto c = unit_coefficients( k );
        for ( int i{ -49 }; i <= 49; ++i )
        {
            const double tau{ 0.02 * i };
            const double theta{ std::acos( tau ) };
            const auto kd = static_cast< double >( k );
            const double expected{ kd * std::sin( kd * theta ) / std::sin( theta ) };
            const auto vd = chebyshev_sum_and_derivative( c.data(), c.size(), tau );
            CHECK_THAT( vd.derivative, WithinAbs( expected, 1e-11 * kd * kd ) );
            CHECK( vd.value == chebyshev_sum( c.data(), c.size(), tau ) );
        }
    }
}

TEST_CASE( "Clenshaw agrees with the three-term recurrence for random series", "[chebyshev]" )
{
    std::mt19937_64 rng{ 20261105 };
    std::uniform_real_distribution< double > coeff{ -1.0, 1.0 };
    std::uniform_real_distribution< double > arg{ -1.0, 1.0 };
    for ( int trial{ 0 }; trial < 200; ++trial )
    {
        std::vector< double > c( 1 + static_cast< std::size_t >( trial % 16 ) );
        for ( auto& x : c )
        {
            x = coeff( rng );
        }
        const double tau{ arg( rng ) };
        CHECK_THAT( chebyshev_sum( c.data(), c.size(), tau ), WithinAbs( recurrence_sum( c, tau ), 1e-14 ) );
    }
}

TEST_CASE( "Chebyshev evaluation is usable in constant expressions", "[chebyshev]" )
{
    static constexpr std::array< double, 3 > c{ 1.0, 2.0, 3.0 }; // 1 + 2 t + 3 (2 t^2 - 1)
    static constexpr double v{ chebyshev_sum( c.data(), c.size(), 0.5 ) };
    STATIC_CHECK( v == 1.0 + 2.0 * 0.5 + 3.0 * ( 2.0 * 0.25 - 1.0 ) );
}

} // namespace lunorbit_unity_id
