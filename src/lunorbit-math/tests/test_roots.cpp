// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Brent's method (roots.hpp): roots to the requested tolerance, guaranteed convergence on hard brackets,
// failure reporting.
#include <cmath>
#include <limits>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/math/roots.hpp"

namespace lunorbit_unity_id
{

namespace
{

template< class Fn >
lunorbit::math::BrentResult solve( const Fn& fn, double a, double b, double xtol )
{
    return lunorbit::math::brent_root( fn, a, b, fn( a ), fn( b ), xtol, 200 );
}

} // namespace

TEST_CASE( "Brent: smooth roots to the requested tolerance with few evaluations", "[roots]" )
{
    const auto cosine = []( double x ) { return std::cos( x ) - x; };
    const auto r1 = solve( cosine, 0.0, 1.0, 0.0 );
    REQUIRE( r1.converged );
    CHECK( std::fabs( r1.x - 0.73908513321516064166 ) <= 2.0 * std::numeric_limits< double >::epsilon() );
    CHECK( r1.evaluations <= 8 );

    const auto cubic = []( double x ) { return ( x - 1.0 ) * ( x * x + 1.0 ) * ( x + 3.0 ); };
    const auto r2 = solve( cubic, -0.5, 4.0, 1e-12 );
    REQUIRE( r2.converged );
    CHECK( std::fabs( r2.x - 1.0 ) <= 1e-12 );
    CHECK( r2.evaluations <= 15 );

    // Decreasing function, bracket given as ( b, a ).
    const auto falling = []( double x ) { return 2.0 - std::exp( x ); };
    const auto r3 = solve( falling, 3.0, -1.0, 1e-14 );
    REQUIRE( r3.converged );
    CHECK( std::fabs( r3.x - std::log( 2.0 ) ) <= 1e-14 );
}

TEST_CASE( "Brent: hard brackets converge (multiple root, flat function, jump)", "[roots]" )
{
    // Triple root: interpolation is slow, bisection keeps the bracket shrinking.
    const auto triple = []( double x ) { return ( x - 0.3 ) * ( x - 0.3 ) * ( x - 0.3 ); };
    const auto r1 = solve( triple, 0.0, 1.0, 1e-10 );
    REQUIRE( r1.converged );
    CHECK( std::fabs( r1.x - 0.3 ) <= 1e-10 );
    CHECK( r1.evaluations <= 200 );

    // Very flat except near the root.
    const auto flat = []( double x ) { return std::pow( x - 0.7, 9.0 ); };
    const auto r2 = solve( flat, 0.0, 1.0, 1e-9 );
    REQUIRE( r2.converged );
    CHECK( std::fabs( r2.x - 0.7 ) <= 1e-9 );

    // A sign jump without a root: the bracket still closes on the discontinuity.
    const auto jump = []( double x ) { return x < 0.25 ? -1.0 : 1.0; };
    const auto r3 = solve( jump, 0.0, 1.0, 1e-12 );
    REQUIRE( r3.converged );
    CHECK( std::fabs( r3.x - 0.25 ) <= 1e-12 );
}

TEST_CASE( "Brent: endpoint roots, invalid brackets and failures", "[roots]" )
{
    const auto line = []( double x ) { return x - 2.0; };
    const auto at_end = solve( line, 0.0, 2.0, 0.0 );
    CHECK( at_end.converged );
    CHECK( at_end.x == 2.0 );
    CHECK( at_end.evaluations == 0 );

    const auto same_sign = solve( line, 3.0, 4.0, 0.0 );
    CHECK_FALSE( same_sign.converged );

    // The function reports a failure through NaN partway through.
    const auto failing = []( double x )
    { return x > 0.4 && x < 0.6 ? std::numeric_limits< double >::quiet_NaN() : x - 0.5; };
    const auto failed = solve( failing, 0.0, 1.0, 1e-12 );
    CHECK_FALSE( failed.converged );

    // Evaluation budget exhausted.
    const auto cosine = []( double x ) { return std::cos( x ) - x; };
    const auto budget = lunorbit::math::brent_root( cosine, 0.0, 1.0, cosine( 0.0 ), cosine( 1.0 ), 0.0, 2 );
    CHECK_FALSE( budget.converged );
    CHECK( budget.evaluations == 2 );
}

} // namespace lunorbit_unity_id
