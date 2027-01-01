// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Lobatto IIIA collocation of the variational equations (spec 0009 revision 2, tests 5 and 6): the tableau against
// the textbook values and the simplifying assumptions, and the orders of the step-end values and of the dense
// output on a forced oscillator with a closed-form solution.
#include <array>
#include <cmath>
#include <cstddef>
#include <span>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/dop853.hpp"
#include "lunorbit/dynamics/host/lobatto.hpp"
#include "lunorbit/dynamics/integration.hpp"
#include "lunorbit/dynamics/lobatto.hpp"
#include "lunorbit/expected.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/epoch.hpp"

namespace lunorbit_unity_id
{

using lunorbit::Vec6d;
using lunorbit::dynamics::LobattoStep;
using lunorbit::dynamics::LobattoTableau;
using lunorbit::dynamics::max_lobatto_nodes;
using lunorbit::dynamics::StepTangent;
using lunorbit::time_frames::Duration;
using Tdb = lunorbit::time_frames::Epoch< lunorbit::time_frames::TimeScale::TDB >;

namespace
{

constexpr std::size_t capacity = 8;
using Local = lunorbit::math::Dual< double, lunorbit::math::Static< capacity > >;

// r'' = -r + p exp( t ) e_x (t in seconds from `base`), p seeded on column 6: Phi has the rotation blocks of the
// harmonic oscillator, and the forcing makes B depend on the node epochs.
struct Forced
{
    using Error = lunorbit::dynamics::NoError;
    Local p{ Local::variable( 1.0, 6 ) };
    Tdb base;

    lunorbit::Expected< lunorbit::Vec< Local, 6 >, Error > operator()(
        const Tdb& t_ref, double dt, const lunorbit::Vec< Local, 6 >& x ) const noexcept
    {
        const double t = ( t_ref - base ).to_seconds() + dt;
        lunorbit::Vec< Local, 6 > f;
        f.head< 3 >() = x.tail< 3 >();
        f.tail< 3 >() = -x.head< 3 >();
        f[3] += p * std::exp( t );
        return f;
    }
};

// The exact step tangent from t0 = 0 to h: rotation blocks, and the forced response
// int_0^h sin( h - u ) e^u du = ( e^h - cos h - sin h ) / 2 (and its derivative in h) in column 6.
StepTangent< capacity > exact( double h )
{
    StepTangent< capacity > y = StepTangent< capacity >::Zero();
    for ( int i = 0; i < 3; ++i )
    {
        y( i, i ) = std::cos( h );
        y( i, 3 + i ) = std::sin( h );
        y( 3 + i, i ) = -std::sin( h );
        y( 3 + i, 3 + i ) = std::cos( h );
    }
    y( 0, 6 ) = ( std::exp( h ) - std::cos( h ) - std::sin( h ) ) / 2.0;
    y( 3, 6 ) = ( std::exp( h ) - std::cos( h ) + std::sin( h ) ) / 2.0;
    return y;
}

// One step of length h from t = 0. The pass-1 segment is constant (A does not depend on the state).
LobattoStep< capacity > step( const LobattoTableau& tableau, double h )
{
    const Forced f{};
    lunorbit::dynamics::Dop853Segment< double, 6, lunorbit::time_frames::TimeScale::TDB > segment{};
    segment.t = f.base;
    segment.step = Duration::nearest( h ).value();
    segment.h = h;
    const Vec6d x = Vec6d::Constant( 0.5 );
    segment.r[0] = x;
    const auto j0 = lunorbit::dynamics::node_jacobian< capacity >( f, segment.t, 0.0, x );
    REQUIRE( j0 );
    LobattoStep< capacity > out;
    REQUIRE(
        lunorbit::dynamics::lobatto_step< capacity >( tableau, f, segment, x, *j0, out ).status ==
        lunorbit::dynamics::IntegrationStatus::Ok );
    return out;
}

double error( const StepTangent< capacity >& a, const StepTangent< capacity >& b )
{
    return ( a - b ).cwiseAbs().maxCoeff();
}

} // namespace

TEST_CASE( "Lobatto IIIA tableau: textbook values (spec 0009 test 5)", "[lobatto]" )
{
    const auto t3 = lunorbit::dynamics::lobatto_tableau( 3 ).value();
    const std::array< std::array< double, 3 >, 3 > a3{
        { { 0.0, 0.0, 0.0 }, { 5.0 / 24.0, 1.0 / 3.0, -1.0 / 24.0 }, { 1.0 / 6.0, 2.0 / 3.0, 1.0 / 6.0 } }
    };
    CHECK( t3.c[1] == 0.5 );
    for ( std::size_t i = 0; i < 3; ++i )
    {
        for ( std::size_t j = 0; j < 3; ++j )
        {
            CHECK( std::abs( t3.a[i][j] - a3[i][j] ) <= 1e-16 );
        }
    }
    // Hairer, Wanner, ODE II, Table IV.5.7 (s = 4, order 6).
    const double r5 = std::sqrt( 5.0 );
    const auto t4 = lunorbit::dynamics::lobatto_tableau( 4 ).value();
    const std::array< std::array< double, 4 >, 4 > a4{ {
        { 0.0, 0.0, 0.0, 0.0 },
        { ( 11.0 + r5 ) / 120.0, ( 25.0 - r5 ) / 120.0, ( 25.0 - 13.0 * r5 ) / 120.0, ( -1.0 + r5 ) / 120.0 },
        { ( 11.0 - r5 ) / 120.0, ( 25.0 + 13.0 * r5 ) / 120.0, ( 25.0 + r5 ) / 120.0, ( -1.0 - r5 ) / 120.0 },
        { 1.0 / 12.0, 5.0 / 12.0, 5.0 / 12.0, 1.0 / 12.0 },
    } };
    CHECK( std::abs( t4.c[1] - ( 5.0 - r5 ) / 10.0 ) <= 1e-16 );
    CHECK( std::abs( t4.c[2] - ( 5.0 + r5 ) / 10.0 ) <= 1e-16 );
    for ( std::size_t i = 0; i < 4; ++i )
    {
        for ( std::size_t j = 0; j < 4; ++j )
        {
            CHECK( std::abs( t4.a[i][j] - a4[i][j] ) <= 2e-16 );
        }
    }
    CHECK( !lunorbit::dynamics::lobatto_tableau( 1 ) );
    CHECK( !lunorbit::dynamics::lobatto_tableau( max_lobatto_nodes + 1 ) );
}

TEST_CASE( "Lobatto IIIA tableau: B( 2s - 2 ), C( s ), symmetry, dense output (spec 0009 test 5)", "[lobatto]" )
{
    for ( std::size_t s = 2; s <= max_lobatto_nodes; ++s )
    {
        const auto t = lunorbit::dynamics::lobatto_tableau( s ).value();
        INFO( "s = " << s );
        CHECK( t.c[0] == 0.0 );
        CHECK( t.c[s - 1] == 1.0 );
        for ( std::size_t i = 0; i < s; ++i )
        {
            CHECK( std::abs( t.c[i] + t.c[s - 1 - i] - 1.0 ) <= 1e-16 );
            CHECK( t.a[0][i] == 0.0 );
            CHECK( t.a[s - 1][i] > 0.0 ); // b_j > 0
        }
        // B( 2s - 2 ): sum_j b_j c_j^( q - 1 ) = 1 / q.
        for ( std::size_t q = 1; q <= 2 * s - 2; ++q )
        {
            double sum = 0.0;
            for ( std::size_t j = 0; j < s; ++j )
            {
                sum += t.a[s - 1][j] * std::pow( t.c[j], static_cast< double >( q - 1 ) );
            }
            CHECK( std::abs( sum - 1.0 / static_cast< double >( q ) ) <= 1e-15 );
        }
        // C( s ): sum_j a_ij c_j^( q - 1 ) = c_i^q / q; the dense polynomials L_j( c_i ) = a_ij.
        for ( std::size_t i = 0; i < s; ++i )
        {
            for ( std::size_t q = 1; q <= s; ++q )
            {
                double sum = 0.0;
                for ( std::size_t j = 0; j < s; ++j )
                {
                    sum += t.a[i][j] * std::pow( t.c[j], static_cast< double >( q - 1 ) );
                }
                CHECK(
                    std::abs( sum - std::pow( t.c[i], static_cast< double >( q ) ) / static_cast< double >( q ) ) <=
                    1e-15 );
            }
            for ( std::size_t j = 0; j < s; ++j )
            {
                double l = t.e[j][s];
                for ( std::size_t q = s; q-- > 0; )
                {
                    l = t.e[j][q] + ( t.c[i] - 0.5 ) * l;
                }
                CHECK( std::abs( l - t.a[i][j] ) <= 1e-15 );
            }
        }
    }
}

TEST_CASE( "Lobatto IIIA step: orders 2s - 2 and s + 1 on a forced oscillator (spec 0009 test 6)", "[lobatto]" )
{
    // Local errors: O( h^( 2s - 1 ) ) at the step end, O( h^( s + 1 ) ) for the dense output inside.
    for ( const std::size_t s : { 3U, 4U, 5U } )
    {
        const auto tableau = lunorbit::dynamics::lobatto_tableau( s ).value();
        const double h = 0.5;
        const double end_1 = error( step( tableau, h ).y, exact( h ) );
        const double end_2 = error( step( tableau, h / 2.0 ).y, exact( h / 2.0 ) );
        const double tau = 0.37;
        const auto dense = [&]( double hh )
        {
            const auto st = step( tableau, hh );
            const auto y =
                lunorbit::dynamics::lobatto_dense< capacity >( tableau, hh, std::span{ st.k }.first( s ), tau );
            return error( y, exact( tau * hh ) );
        };
        const double dense_1 = dense( h );
        const double dense_2 = dense( h / 2.0 );
        const double end_order = std::log2( end_1 / end_2 );
        const double dense_order = std::log2( dense_1 / dense_2 );
        UNSCOPED_INFO(
            "s = " << s << ": end " << end_1 << " -> " << end_2 << " (order " << end_order << "), dense " << dense_1
                   << " -> " << dense_2 << " (order " << dense_order << ")" );
        CHECK( std::abs( end_order - static_cast< double >( 2 * s - 1 ) ) <= 0.3 );
        CHECK( std::abs( dense_order - static_cast< double >( s + 1 ) ) <= 0.3 );
        // At the nodes the dense output is the stage value: at the end, Y itself.
        const auto st = step( tableau, h );
        const auto y1 = lunorbit::dynamics::lobatto_dense< capacity >( tableau, h, std::span{ st.k }.first( s ), 1.0 );
        CHECK( error( y1, st.y ) <= 1e-15 );
        // The node derivatives are Y' at the nodes: K_0 = A( 0 ) [ I | 0 ] + [ 0 | B( 0 ) ].
        StepTangent< capacity > k0 = StepTangent< capacity >::Zero();
        k0.block< 3, 3 >( 0, 3 ).setIdentity();
        k0.block< 3, 3 >( 3, 0 ) = -lunorbit::Mat3d::Identity();
        k0( 3, 6 ) = 1.0;
        CHECK( error( st.k[0], k0 ) == 0.0 );
    }
    // Six nodes on a long step (h = 1 against a period of 2 pi): order 10 at the end.
    const auto t6 = lunorbit::dynamics::lobatto_tableau( 6 ).value();
    const double e6 = error( step( t6, 1.0 ).y, exact( 1.0 ) );
    UNSCOPED_INFO( "s = 6, h = 1: " << e6 );
    CHECK( e6 <= 1e-9 );
}

TEST_CASE( "Lobatto IIIA step: composition (spec 0009 (8))", "[lobatto]" )
{
    // L( t_k+1 ) = Phi_k L( t_k ) + [ 0 | Psi_k ]: two half steps against one step of the composed product.
    const StepTangent< capacity > l = StepTangent< capacity >::Identity();
    StepTangent< capacity > y = StepTangent< capacity >::Zero();
    y.leftCols< 6 >() = lunorbit::Mat6d::Constant( 0.25 ) + lunorbit::Mat6d::Identity();
    y.col( 6 ).setConstant( 2.0 );
    const auto once = lunorbit::dynamics::compose_step< capacity >( y, l );
    CHECK( error( once, y ) == 0.0 );
    const auto twice = lunorbit::dynamics::compose_step< capacity >( y, once );
    StepTangent< capacity > expected = StepTangent< capacity >::Zero();
    expected.leftCols< 6 >() = y.leftCols< 6 >() * y.leftCols< 6 >();
    expected.col( 6 ) = y.leftCols< 6 >() * y.col( 6 ) + y.col( 6 );
    CHECK( error( twice, expected ) <= 1e-14 );
}

} // namespace lunorbit_unity_id
