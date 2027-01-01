// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// The square-root information solver (spec 0015 test 3): batch accumulation against a one-shot column-pivoted QR of
// the whole problem, exactly consistent problems, the residual, the covariance and the rank deficiency.
#include <cmath>
#include <cstdint>

#include <Eigen/Core>
#include <Eigen/QR>
#include <catch2/catch_test_macros.hpp>

#include "lunorbit/estimation/host/fixes.hpp"
#include "lunorbit/estimation/host/srif.hpp"

namespace lunorbit_unity_id
{

namespace
{

using lunorbit::estimation::Gaussian;
using lunorbit::estimation::Srif;

// A random problem: Gaussian entries, column j scaled by 10^( 9 j / ( n - 1 ) ).
struct Problem
{
    Eigen::MatrixXd a;
    Eigen::VectorXd b;
    Eigen::VectorXd scale;
};

Problem random_problem( Eigen::Index m, Eigen::Index n, std::uint64_t seed )
{
    Gaussian g{ seed };
    Problem p{ .a = Eigen::MatrixXd( m, n ), .b = Eigen::VectorXd( m ), .scale = Eigen::VectorXd( n ) };
    for ( Eigen::Index j = 0; j < n; ++j )
    {
        p.scale[j] = std::pow( 10.0, 9.0 * static_cast< double >( j ) / static_cast< double >( n - 1 ) );
        for ( Eigen::Index i = 0; i < m; ++i )
        {
            p.a( i, j ) = g() * p.scale[j];
        }
    }
    for ( Eigen::Index i = 0; i < m; ++i )
    {
        p.b[i] = g();
    }
    return p;
}

Srif accumulate( const Problem& p, Eigen::Index batch )
{
    Srif s{ p.a.cols(), batch };
    for ( Eigen::Index i = 0; i < p.a.rows(); ++i )
    {
        auto row = s.row();
        row.head( p.a.cols() ) = p.a.row( i );
        row( p.a.cols() ) = p.b[i];
    }
    return s;
}

// The largest error of x against x_ref in the scaled unknowns ( x_j scale_j ), relative to the largest of x_ref.
double scaled_error( const Eigen::VectorXd& x, const Eigen::VectorXd& x_ref, const Eigen::VectorXd& scale )
{
    return ( x - x_ref ).cwiseProduct( scale ).cwiseAbs().maxCoeff() /
           x_ref.cwiseProduct( scale ).cwiseAbs().maxCoeff();
}

} // namespace

TEST_CASE( "SRIF against a one-shot QR, consistent problems, rank (spec 0015 test 3)", "[estimation][srif]" )
{
    double e_solution = 0.0;
    double e_residual = 0.0;
    double e_covariance = 0.0;
    double e_consistent = 0.0;
    for ( std::uint64_t seed = 1; seed <= 5; ++seed )
    {
        const Problem p = random_problem( 5000, 20, seed );
        Srif s = accumulate( p, 1000 );
        const Eigen::VectorXd x = s.solve().value();
        const Eigen::ColPivHouseholderQR< Eigen::MatrixXd > qr( p.a );
        const Eigen::VectorXd x_ref = qr.solve( p.b );
        e_solution = std::max( e_solution, scaled_error( x, x_ref, p.scale ) );
        const double r = ( p.a * x_ref - p.b ).squaredNorm();
        e_residual = std::max( e_residual, std::abs( s.residual() - r ) / r );
        // ( A^T A )^-1 from the one-shot QR, in scaled unknowns.
        const Eigen::MatrixXd r_ref = qr.matrixR().topLeftCorner( 20, 20 ).triangularView< Eigen::Upper >();
        const Eigen::MatrixXd r_inverse =
            r_ref.triangularView< Eigen::Upper >().solve( Eigen::MatrixXd::Identity( 20, 20 ) );
        const Eigen::MatrixXd p_ref =
            qr.colsPermutation() * ( r_inverse * r_inverse.transpose() ) * qr.colsPermutation().transpose();
        const Eigen::MatrixXd d = p.scale.asDiagonal();
        const Eigen::MatrixXd cov = s.covariance().value();
        e_covariance = std::max(
            e_covariance, ( d * ( cov - p_ref ) * d ).cwiseAbs().maxCoeff() / ( d * p_ref * d ).cwiseAbs().maxCoeff() );

        // Exactly consistent: b = A x_true with x_true chosen so that A x_true has no rounding (integers times
        // powers of two in A, small integers in x_true).
        Problem c = p;
        Eigen::VectorXd x_true( 20 );
        for ( Eigen::Index j = 0; j < 20; ++j )
        {
            x_true[j] = static_cast< double >( j % 7 - 3 ) / std::exp2( std::round( std::log2( p.scale[j] ) ) );
            for ( Eigen::Index i = 0; i < c.a.rows(); ++i )
            {
                c.a( i, j ) =
                    std::round( p.a( i, j ) / p.scale[j] * 64.0 ) * std::exp2( std::round( std::log2( p.scale[j] ) ) );
            }
        }
        c.b = c.a * x_true;
        Srif sc = accumulate( c, 1000 );
        e_consistent = std::max( e_consistent, scaled_error( sc.solve().value(), x_true, p.scale ) );
    }
    UNSCOPED_INFO(
        "solution " << e_solution << ", residual " << e_residual << ", covariance " << e_covariance << ", consistent "
                    << e_consistent );
    CHECK( e_solution <= 1e-10 );
    CHECK( e_residual <= 1e-10 );
    CHECK( e_covariance <= 1e-10 );
    CHECK( e_consistent <= 1e-12 );

    // The batch size does not matter beyond rounding.
    const Problem p = random_problem( 3000, 12, 7 );
    Srif one = accumulate( p, 3000 );
    Srif small = accumulate( p, 7 );
    CHECK( scaled_error( small.solve().value(), one.solve().value(), p.scale ) <= 1e-12 );

    // A column of zeros is not determined.
    Problem z = random_problem( 100, 5, 3 );
    z.a.col( 3 ).setZero();
    Srif s = accumulate( z, 1000 );
    CHECK( s.deficient() == Eigen::Index{ 3 } );
    const auto x = s.solve();
    REQUIRE( !x );
    CHECK( x.error().message == "rank deficient: unknown 3 is not determined by the data" );
}

} // namespace lunorbit_unity_id
