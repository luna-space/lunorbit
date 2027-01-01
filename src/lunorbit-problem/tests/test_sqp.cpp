// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Our own optimiser (spec 0021 revision 6, increment 6): the QP (16) against the KKT system's closed form, with
// bounds that become active against hand solutions and with targets the bounds make unreachable (test 12); the SQP
// on Hock–Schittkowski problems with equality constraints and bounds against their published optima (test 13).
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <expected>
#include <limits>
#include <print>
#include <string>
#include <utility>
#include <vector>

#include <Eigen/Core>
#include <Eigen/LU>
#include <Eigen/SparseCore>
#include <catch2/catch_test_macros.hpp>

#include "lunorbit/problem/host/dense.hpp"
#include "lunorbit/problem/host/derivative_check.hpp"
#include "lunorbit/problem/host/ipopt.hpp"
#include "lunorbit/problem/host/qp.hpp"
#include "lunorbit/problem/host/sparse.hpp"
#include "lunorbit/problem/host/sparse_sqp.hpp"
#include "lunorbit/problem/host/sqp.hpp"
#include "lunorbit/problem/host/stereographic.hpp"

namespace lunorbit_unity_id
{

namespace pr = lunorbit::problem;
using Eigen::MatrixXd;
using Eigen::VectorXd;

namespace
{

constexpr double inf = std::numeric_limits< double >::infinity();

VectorXd vec( std::initializer_list< double > values )
{
    VectorXd out( static_cast< Eigen::Index >( values.size() ) );
    Eigen::Index i = 0;
    for ( const double v : values )
    {
        out[i++] = v;
    }
    return out;
}

// A Hock–Schittkowski problem: its unknowns with bounds, its equality constraints (all = 0), the objective, the
// start and the published optimum; in the dense form (spec 0021) and the sparse one (spec 0028 increment 4), from the
// same functions.
struct HsProblem
{
    std::string name;
    pr::DenseProblem problem;
    pr::Objective objective;
    pr::SparseProblem sparse;
    VectorXd start;
    VectorXd optimum;
    double f_optimum;
    double tolerance; // the optimum's digits as published
};

std::vector< pr::Variable > unbounded( std::size_t n )
{
    return std::vector< pr::Variable >( n, pr::Variable{ .name = "x" } );
}

std::vector< pr::Variable > boxed( std::initializer_list< std::pair< double, double > > bounds )
{
    std::vector< pr::Variable > out;
    for ( const auto& [lo, hi] : bounds )
    {
        out.push_back( pr::Variable{ .name = "x", .lower = lo, .upper = hi } );
    }
    return out;
}

// The constraints g and the objective f are generic over the scalar (double, AdScalar and its dual).
struct HsData
{
    std::string name;
    std::vector< pr::Variable > variables;
    std::size_t m;
    VectorXd start;
    VectorXd optimum;
    double f_optimum;
    double tolerance;
};

template< class G, class F >
HsProblem hs( HsData d, G g, F f )
{
    const std::vector< pr::Constraint > constraints(
        d.m, pr::Constraint{ .name = "c", .target = 0.0, .tolerance = 1e-10 } );
    return HsProblem{ .name = d.name,
                      .problem = pr::DenseProblem{ .variables = d.variables,
                                                   .constraints = constraints,
                                                   .evaluate = pr::by_ad( g, d.m ) },
                      .objective = pr::objective_by_ad( f ),
                      .sparse = pr::sparse_by_ad( d.variables, constraints, g, f ),
                      .start = std::move( d.start ),
                      .optimum = std::move( d.optimum ),
                      .f_optimum = d.f_optimum,
                      .tolerance = d.tolerance };
}

std::vector< HsProblem > hock_schittkowski()
{
    std::vector< HsProblem > out;
    // HS 6: min ( 1 - x1 )^2  s.t.  10 ( x2 - x1^2 ) = 0.
    out.push_back( hs(
        { .name = "HS 6",
          .variables = unbounded( 2 ),
          .m = 1,
          .start = vec( { -1.2, 1.0 } ),
          .optimum = vec( { 1.0, 1.0 } ),
          .f_optimum = 0.0,
          .tolerance = 1e-6 },
        []( const auto& x ) { return std::vector{ 10.0 * ( x[1] - x[0] * x[0] ) }; },
        []( const auto& x ) { return ( 1.0 - x[0] ) * ( 1.0 - x[0] ); } ) );
    // HS 39: min -x1  s.t.  x2 - x1^3 - x3^2 = 0,  x1^2 - x2 - x4^2 = 0.
    out.push_back( hs(
        { .name = "HS 39",
          .variables = unbounded( 4 ),
          .m = 2,
          .start = vec( { 2.0, 2.0, 2.0, 2.0 } ),
          .optimum = vec( { 1.0, 1.0, 0.0, 0.0 } ),
          .f_optimum = -1.0,
          .tolerance = 1e-5 },
        []( const auto& x )
        { return std::vector{ x[1] - x[0] * x[0] * x[0] - x[2] * x[2], x[0] * x[0] - x[1] - x[3] * x[3] }; },
        []( const auto& x ) { return -x[0]; } ) );
    // HS 40: min -x1 x2 x3 x4  s.t.  x1^3 + x2^2 - 1 = 0,  x1^2 x4 - x3 = 0,  x4^2 - x2 = 0.
    out.push_back( hs(
        { .name = "HS 40",
          .variables = unbounded( 4 ),
          .m = 3,
          .start = vec( { 0.8, 0.8, 0.8, 0.8 } ),
          .optimum =
              vec( { std::pow( 2.0, -1.0 / 3.0 ), std::pow( 2.0, -0.5 ), std::pow( 2.0, -11.0 / 12.0 ),
                     std::pow( 2.0, -0.25 ) } ),
          .f_optimum = -0.25,
          .tolerance = 1e-6 },
        []( const auto& x )
        {
            return std::vector{ x[0] * x[0] * x[0] + x[1] * x[1] - 1.0, x[0] * x[0] * x[3] - x[2], x[3] * x[3] - x[1] };
        },
        []( const auto& x ) { return -( x[0] * x[1] * x[2] * x[3] ); } ) );
    // HS 41: min 2 - x1 x2 x3  s.t.  x1 + 2 x2 + 2 x3 - x4 = 0,  0 <= x1, x2, x3 <= 1,  0 <= x4 <= 2.
    out.push_back( hs(
        { .name = "HS 41",
          .variables = boxed( { { 0.0, 1.0 }, { 0.0, 1.0 }, { 0.0, 1.0 }, { 0.0, 2.0 } } ),
          .m = 1,
          .start = vec( { 2.0, 2.0, 2.0, 2.0 } ),
          .optimum = vec( { 2.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0, 2.0 } ),
          .f_optimum = 52.0 / 27.0,
          .tolerance = 1e-6 },
        []( const auto& x ) { return std::vector{ x[0] + 2.0 * x[1] + 2.0 * x[2] - x[3] }; },
        []( const auto& x ) { return 2.0 - x[0] * x[1] * x[2]; } ) );
    // HS 48: min ( x1 - 1 )^2 + ( x2 - x3 )^2 + ( x4 - x5 )^2  s.t.  x1 + ... + x5 - 5 = 0,
    // x3 - 2 ( x4 + x5 ) + 3 = 0.
    out.push_back( hs(
        { .name = "HS 48",
          .variables = unbounded( 5 ),
          .m = 2,
          .start = vec( { 3.0, 5.0, -3.0, 2.0, -2.0 } ),
          .optimum = vec( { 1.0, 1.0, 1.0, 1.0, 1.0 } ),
          .f_optimum = 0.0,
          .tolerance = 1e-6 },
        []( const auto& x )
        { return std::vector{ x[0] + x[1] + x[2] + x[3] + x[4] - 5.0, x[2] - 2.0 * ( x[3] + x[4] ) + 3.0 }; },
        []( const auto& x )
        {
            return ( x[0] - 1.0 ) * ( x[0] - 1.0 ) + ( x[1] - x[2] ) * ( x[1] - x[2] ) +
                   ( x[3] - x[4] ) * ( x[3] - x[4] );
        } ) );
    // HS 71 with a slack s >= 0 for its inequality: min x1 x4 ( x1 + x2 + x3 ) + x3  s.t.  x1 x2 x3 x4 - s - 25 = 0,
    // x1^2 + x2^2 + x3^2 + x4^2 - 40 = 0,  1 <= x <= 5.
    out.push_back( hs(
        { .name = "HS 71",
          .variables = boxed( { { 1.0, 5.0 }, { 1.0, 5.0 }, { 1.0, 5.0 }, { 1.0, 5.0 }, { 0.0, inf } } ),
          .m = 2,
          .start = vec( { 1.0, 5.0, 5.0, 1.0, 0.0 } ),
          .optimum = vec( { 1.0, 4.7429994, 3.8211503, 1.3794082, 0.0 } ),
          .f_optimum = 17.0140173,
          .tolerance = 1e-6 },
        []( const auto& x )
        {
            return std::vector{ x[0] * x[1] * x[2] * x[3] - x[4] - 25.0,
                                x[0] * x[0] + x[1] * x[1] + x[2] * x[2] + x[3] * x[3] - 40.0 };
        },
        []( const auto& x ) { return x[0] * x[3] * ( x[0] + x[1] + x[2] ) + x[2]; } ) );
    return out;
}

} // namespace

TEST_CASE( "The QP (16): equality constraints alone against the KKT system (spec 0021 test 12)", "[problem][qp]" )
{
    // A positive definite H of 6 unknowns, three equality constraints, no bounds.
    MatrixXd r( 6, 6 );
    for ( Eigen::Index i = 0; i < 6; ++i )
    {
        for ( Eigen::Index k = 0; k < 6; ++k )
        {
            r( i, k ) = std::sin( static_cast< double >( 3 * i * k + 7 * k + 1 ) );
        }
    }
    const MatrixXd h = r.transpose() * r + MatrixXd::Identity( 6, 6 );
    MatrixXd a( 3, 6 );
    for ( Eigen::Index i = 0; i < 3; ++i )
    {
        for ( Eigen::Index k = 0; k < 6; ++k )
        {
            // The identity beside a small coupling: rank 3, well conditioned.
            a( i, k ) = ( k == i ? 1.0 : 0.0 ) + 0.25 / static_cast< double >( i + k + 1 );
        }
    }
    const VectorXd g = vec( { 1.0, -2.0, 0.5, 0.0, 3.0, -1.0 } );
    const VectorXd b = vec( { 0.3, -0.7, 1.1 } );
    const VectorXd lo = VectorXd::Constant( 6, -inf );
    const VectorXd hi = VectorXd::Constant( 6, inf );
    const pr::QpResult qp = pr::solve_qp( h, g, a, b, lo, hi );
    MatrixXd kkt = MatrixXd::Zero( 9, 9 );
    kkt.topLeftCorner( 6, 6 ) = h;
    kkt.topRightCorner( 6, 3 ) = a.transpose();
    kkt.bottomLeftCorner( 3, 6 ) = a;
    VectorXd rhs( 9 );
    rhs << -g, b;
    const VectorXd x = kkt.fullPivLu().solve( rhs );
    REQUIRE( qp.feasible );
    REQUIRE( qp.converged );
    CHECK( ( qp.p - x.head( 6 ) ).cwiseAbs().maxCoeff() < 1e-12 );
    CHECK( ( qp.lambda - x.tail( 3 ) ).cwiseAbs().maxCoeff() < 1e-12 );
    CHECK( qp.nu.cwiseAbs().maxCoeff() == 0.0 );
}

TEST_CASE( "The QP (16): bounds that become active, and targets out of reach (spec 0021 test 12)", "[problem][qp]" )
{
    const MatrixXd h = MatrixXd::Identity( 2, 2 );
    const VectorXd g = vec( { -2.0, 3.0 } ); // the unconstrained minimum at ( 2, -3 )
    const VectorXd lo = vec( { -1.0, -1.0 } );
    const VectorXd hi = vec( { 1.0, 1.0 } );
    const MatrixXd none( 0, 2 );
    const VectorXd zero( 0 );
    // Bounds alone: the corner ( 1, -1 ), its multipliers p + g of the right signs.
    const pr::QpResult corner = pr::solve_qp( h, g, none, zero, lo, hi );
    CHECK( corner.p == vec( { 1.0, -1.0 } ) );
    CHECK( corner.nu == vec( { -1.0, 2.0 } ) );
    // With p1 + p2 = 0.5: by hand, p1 at its upper bound and p2 = -0.5, lambda = -2.5, nu1 = -3.5.
    MatrixXd a( 1, 2 );
    a << 1.0, 1.0;
    const pr::QpResult on = pr::solve_qp( h, g, a, vec( { 0.5 } ), lo, hi );
    REQUIRE( on.feasible );
    CHECK( ( on.p - vec( { 1.0, -0.5 } ) ).cwiseAbs().maxCoeff() < 1e-14 );
    CHECK( std::abs( on.lambda[0] + 2.5 ) < 1e-14 );
    CHECK( std::abs( on.nu[0] + 3.5 ) < 1e-14 );
    CHECK( on.nu[1] == 0.0 );
    // p1 + p2 = 5 cannot be met within the bounds: the point of least violation, ( 1, 1 ), 3 short.
    const pr::QpResult out_of_reach = pr::solve_qp( h, g, a, vec( { 5.0 } ), lo, hi );
    CHECK_FALSE( out_of_reach.feasible );
    CHECK( out_of_reach.p == vec( { 1.0, 1.0 } ) );
    CHECK( std::abs( out_of_reach.violation - 3.0 ) < 1e-14 );
}

TEST_CASE( "The SQP on Hock–Schittkowski problems (spec 0021 test 13)", "[problem][sqp]" )
{
    for ( const HsProblem& hs : hock_schittkowski() )
    {
        const auto r = pr::minimise( hs.problem, hs.objective, hs.start );
        INFO( hs.name << ( r ? "" : r.error().message ) );
        REQUIRE( r );
        UNSCOPED_INFO(
            hs.name << ": f " << r->f << ", " << r->iterations << " iterations, " << r->evaluations
                    << " evaluations, stationarity " << r->stationarity );
        CHECK( r->converged );
        CHECK( r->met );
        CHECK( r->within_bounds );
        CHECK( ( r->z - hs.optimum ).cwiseAbs().maxCoeff() < hs.tolerance );
        CHECK( std::abs( r->f - hs.f_optimum ) < 1e-6 * ( 1.0 + std::abs( hs.f_optimum ) ) );
        CHECK( r->iterations < 100 );
    }
}

namespace
{

// The Lagrangian's Hessian (22) of a sparse problem against central differences of its gradient
// sigma grad f + J^T y; the largest difference relative to the largest entry.
double hessian_error( const pr::SparseProblem& p, const VectorXd& z, double sigma, const VectorXd& y )
{
    const auto w = p.hessian( z, sigma, y );
    REQUIRE( w );
    const MatrixXd lower = MatrixXd( *w );
    const MatrixXd full = MatrixXd( lower.selfadjointView< Eigen::Lower >() );
    const auto gradient = [&]( const VectorXd& x )
    {
        const auto f = p.objective( x );
        const auto e = p.derivatives( x );
        REQUIRE( f );
        REQUIRE( e );
        return VectorXd{ sigma * f->gradient + e->jacobian.transpose() * y };
    };
    double worst = 0.0;
    for ( Eigen::Index k = 0; k < z.size(); ++k )
    {
        const double h = 1e-6 * std::max( 1.0, std::abs( z[k] ) );
        VectorXd plus = z;
        VectorXd minus = z;
        plus[k] += h;
        minus[k] -= h;
        const VectorXd column = ( gradient( plus ) - gradient( minus ) ) / ( 2.0 * h );
        worst = std::max( worst, ( column - full.col( k ) ).cwiseAbs().maxCoeff() );
    }
    return worst / std::max( full.cwiseAbs().maxCoeff(), 1e-12 );
}

} // namespace

TEST_CASE( "The sparse SQP on Hock–Schittkowski problems (spec 0028 test 15)", "[problem][sqp][sparse]" )
{
    for ( const HsProblem& hs : hock_schittkowski() )
    {
        const VectorXd y = VectorXd::LinSpaced( static_cast< Eigen::Index >( hs.sparse.equations() ), 0.5, 1.5 );
        CHECK( hessian_error( hs.sparse, hs.start, 0.7, y ) < 1e-6 );
        const auto dense = pr::minimise( hs.problem, hs.objective, hs.start );
        const auto r = pr::minimise_sparse( hs.sparse, hs.start );
        INFO( hs.name << ( r ? "" : r.error().message ) );
        REQUIRE( dense );
        REQUIRE( r );
        std::println(
            "test 15: {}: f {:.9f}, {} iterations (dense {}), {} evaluations (dense {}), stationarity {:.1e}", hs.name,
            r->f, r->iterations, dense->iterations, r->evaluations, dense->evaluations, r->stationarity );
        CHECK( r->converged );
        CHECK( r->met );
        CHECK( r->within_bounds );
        CHECK( ( r->z - hs.optimum ).cwiseAbs().maxCoeff() < hs.tolerance );
        CHECK( std::abs( r->f - hs.f_optimum ) < 1e-6 * ( 1.0 + std::abs( hs.f_optimum ) ) );
        CHECK( r->iterations <= dense->iterations );
    }
}

// Spec 0028 test 16: the double integrator x'' = u from rest at 0 to rest at 1 in unit time, least int u^2 dt, by
// Hermite-Simpson on n intervals. Unknowns: the states ( x, v ) at the points 1 ... 2n (midpoints odd), then u at the
// points 0 ... 2n; constraints: per interval Simpson's and Hermite's defects of x and v, then x( 1 ) = 1, v( 1 ) = 0.
namespace
{

struct DoubleIntegrator
{
    Eigen::Index n;
    [[nodiscard]] static Eigen::Index x( Eigen::Index k ) { return 2 * ( k - 1 ); } // the state of point k >= 1
    [[nodiscard]] Eigen::Index u( Eigen::Index k ) const { return 4 * n + k; }
    [[nodiscard]] Eigen::Index unknowns() const { return 4 * n + 2 * n + 1; }
    [[nodiscard]] Eigen::Index equations() const { return 4 * n + 2; }
    [[nodiscard]] double h() const { return 1.0 / static_cast< double >( n ); }
    // Simpson's weights of the points for int u^2.
    [[nodiscard]] double weight( Eigen::Index k ) const
    {
        if ( k % 2 == 1 )
        {
            return 4.0 * h() / 6.0;
        }
        return ( k == 0 || k == 2 * n ) ? h() / 6.0 : 2.0 * h() / 6.0;
    }

    [[nodiscard]] pr::SparseProblem problem() const
    {
        const DoubleIntegrator d = *this;
        pr::SparseProblem p{ .variables = std::vector< pr::Variable >(
                                 static_cast< std::size_t >( unknowns() ), pr::Variable{ .name = "z" } ),
                             .constraints = std::vector< pr::Constraint >(
                                 static_cast< std::size_t >( equations() ),
                                 pr::Constraint{ .name = "c", .target = 0.0, .tolerance = 1e-10 } ) };
        p.objective = [d]( const VectorXd& z ) -> std::expected< pr::ObjectiveValue, lunorbit::Error >
        {
            pr::ObjectiveValue out{ .f = 0.0, .gradient = VectorXd::Zero( z.size() ) };
            for ( Eigen::Index k = 0; k <= 2 * d.n; ++k )
            {
                const double uk = z[d.u( k )];
                out.f += d.weight( k ) * uk * uk;
                out.gradient[d.u( k )] = 2.0 * d.weight( k ) * uk;
            }
            return out;
        };
        p.values = [d]( const VectorXd& z ) -> std::expected< VectorXd, lunopt::Error >
        { return VectorXd{ d.jacobian() * z - d.offset() }; };
        p.derivatives = [d]( const VectorXd& z ) -> std::expected< pr::SparseEvaluation, lunorbit::Error >
        {
            const pr::SparseMatrix j = d.jacobian();
            return pr::SparseEvaluation{ .g = j * z - d.offset(), .jacobian = j };
        };
        p.hessian = [d]( const VectorXd&, double sigma,
                         const VectorXd& ) -> std::expected< pr::SparseMatrix, lunorbit::Error >
        {
            pr::SparseMatrix w( d.unknowns(), d.unknowns() );
            w.reserve( Eigen::VectorXi::Constant( d.unknowns(), 1 ) );
            for ( Eigen::Index k = 0; k <= 2 * d.n; ++k )
            {
                w.insert( d.u( k ), d.u( k ) ) = 2.0 * sigma * d.weight( k );
            }
            w.makeCompressed();
            return w;
        };
        return p;
    }

    // The constraints are linear: g = J z - offset (the start at rest at 0 adds nothing; the end's targets do).
    [[nodiscard]] VectorXd offset() const
    {
        VectorXd out = VectorXd::Zero( equations() );
        out[4 * n] = 1.0;
        return out;
    }

    [[nodiscard]] pr::SparseMatrix jacobian() const
    {
        std::vector< Eigen::Triplet< double > > e;
        const double hh = h();
        // The state's component c (0: x, 1: v) of point k, or nothing at point 0 (fixed at rest).
        const auto add_state = [&]( Eigen::Index row, Eigen::Index k, Eigen::Index c, double value )
        {
            if ( k > 0 )
            {
                e.emplace_back( row, x( k ) + c, value );
            }
        };
        for ( Eigen::Index i = 0; i < n; ++i )
        {
            const Eigen::Index a = 2 * i;
            const Eigen::Index mid = a + 1;
            const Eigen::Index b = a + 2;
            const Eigen::Index row = 4 * i;
            // Simpson: x_b - x_a - h / 6 ( v_a + 4 v_mid + v_b ),  v_b - v_a - h / 6 ( u_a + 4 u_mid + u_b ).
            add_state( row, b, 0, 1.0 );
            add_state( row, a, 0, -1.0 );
            add_state( row, a, 1, -hh / 6.0 );
            add_state( row, mid, 1, -4.0 * hh / 6.0 );
            add_state( row, b, 1, -hh / 6.0 );
            add_state( row + 1, b, 1, 1.0 );
            add_state( row + 1, a, 1, -1.0 );
            e.emplace_back( row + 1, u( a ), -hh / 6.0 );
            e.emplace_back( row + 1, u( mid ), -4.0 * hh / 6.0 );
            e.emplace_back( row + 1, u( b ), -hh / 6.0 );
            // Hermite: x_mid - ( x_a + x_b ) / 2 - h / 8 ( v_a - v_b ),  v_mid - ( v_a + v_b ) / 2 - h / 8 ( u_a - u_b
            // ).
            add_state( row + 2, mid, 0, 1.0 );
            add_state( row + 2, a, 0, -0.5 );
            add_state( row + 2, b, 0, -0.5 );
            add_state( row + 2, a, 1, -hh / 8.0 );
            add_state( row + 2, b, 1, hh / 8.0 );
            add_state( row + 3, mid, 1, 1.0 );
            add_state( row + 3, a, 1, -0.5 );
            add_state( row + 3, b, 1, -0.5 );
            e.emplace_back( row + 3, u( a ), -hh / 8.0 );
            e.emplace_back( row + 3, u( b ), hh / 8.0 );
        }
        e.emplace_back( 4 * n, x( 2 * n ), 1.0 );
        e.emplace_back( 4 * n + 1, x( 2 * n ) + 1, 1.0 );
        // Every entry is distinct: inserted, not summed (setFromTriplets on a list the analyser takes as possibly
        // empty is reported as an allocation of 0 bytes inside Eigen).
        pr::SparseMatrix out( equations(), unknowns() );
        out.reserve( Eigen::VectorXi::Constant( unknowns(), 8 ) );
        for ( const auto& entry : e )
        {
            out.insert( entry.row(), entry.col() ) = entry.value();
        }
        out.makeCompressed();
        return out;
    }
};

} // namespace

TEST_CASE( "The sparse SQP: the double integrator by Hermite–Simpson (spec 0028 test 16)", "[problem][sqp][sparse]" )
{
    for ( const Eigen::Index n : { Eigen::Index{ 10 }, Eigen::Index{ 100 }, Eigen::Index{ 1000 } } )
    {
        const DoubleIntegrator d{ n };
        const pr::SparseProblem p = d.problem();
        const auto t0 = std::chrono::steady_clock::now();
        // The trust region starts closed (spec 0028 increment 4): a QP takes a few regularised steps before the exact
        // one, so the optimality is asked to the rounding's level.
        const auto r = pr::minimise_sparse( p, VectorXd::Zero( d.unknowns() ), { .optimality = 1e-12 } );
        const double seconds = std::chrono::duration< double >( std::chrono::steady_clock::now() - t0 ).count();
        INFO( n << ( r ? "" : r.error().message ) );
        REQUIRE( r );
        double u_error = 0.0;
        for ( Eigen::Index k = 0; k <= 2 * n; ++k )
        {
            const double t = 0.5 * static_cast< double >( k ) / static_cast< double >( n );
            u_error = std::max( u_error, std::abs( r->z[d.u( k )] - ( 6.0 - 12.0 * t ) ) );
        }
        std::println(
            "test 16: {:4} intervals, {:5} unknowns: cost {:.15f}, u within {:.2e}, {} iterations, {:.3f} s", n,
            d.unknowns(), r->f, u_error, r->iterations, seconds );
        CHECK( r->converged );
        CHECK( r->met );
        CHECK( std::abs( r->f - 12.0 ) < 1e-10 );
        CHECK( u_error < 1e-9 );
        CHECK( r->iterations <= 8 );
    }
}

TEST_CASE( "The SQP: a wrong Jacobian is found before the solve (spec 0021 test 13)", "[problem][sqp]" )
{
    const HsProblem hs40 = hock_schittkowski()[2];
    pr::DenseProblem wrong = hs40.problem;
    wrong.evaluate =
        [right = hs40.problem.evaluate]( const VectorXd& z ) -> std::expected< pr::Evaluation, lunorbit::Error >
    {
        auto e = right( z );
        if ( e )
        {
            e->jacobian( 1, 3 ) *= 1.01;
        }
        return e;
    };
    const auto good = pr::check_derivatives( hs40.problem, hs40.start ).value();
    const auto bad = pr::check_derivatives( wrong, hs40.start ).value();
    CHECK( good.passed() );
    REQUIRE( bad.wrong.size() == 1 );
    CHECK( bad.wrong[0].row == 1 );
    CHECK( bad.wrong[0].column == 3 );
}

TEST_CASE( "The burn's stereographic parametrisation (spec 0021 test 14)", "[problem][stereographic]" )
{
    const lunorbit::Vec3d axis = lunorbit::Vec3d{ 0.3, 0.9, -0.2 }.normalized();
    const lunorbit::Mat3d r = pr::axes_about( axis );
    CHECK( ( r.transpose() * r - lunorbit::Mat3d::Identity() ).cwiseAbs().maxCoeff() < 1e-15 );
    CHECK( std::abs( r.determinant() - 1.0 ) < 1e-15 );
    CHECK( ( r.col( 2 ) - axis ).cwiseAbs().maxCoeff() <= 2.3e-16 ); // an ulp
    // A unit vector everywhere on the plane, the axis at the origin, its opposite approached far out.
    double worst = 0.0;
    for ( const double u : { -1e3, -10.0, -1.0, -0.3, 0.0, 0.7, 2.0, 1e3 } )
    {
        for ( const double w : { -1e3, -5.0, -0.5, 0.0, 0.1, 3.0, 1e3 } )
        {
            const auto d = pr::stereographic( u, w );
            worst = std::max( worst, std::abs( std::hypot( d[0], d[1], d[2] ) - 1.0 ) );
        }
    }
    CHECK( worst <= 2.3e-16 );
    const auto at_origin = pr::burn_vector( 1.0, 0.0, 0.0, 0.0, r );
    CHECK( ( lunorbit::Vec3d{ at_origin[0], at_origin[1], at_origin[2] } - axis ).cwiseAbs().maxCoeff() <= 2.3e-16 );
    const auto far = pr::burn_vector( 1.0, 0.0, 1e4, 0.0, r );
    CHECK( ( lunorbit::Vec3d{ far[0], far[1], far[2] } + axis ).norm() < 1e-3 );
    // The direction to ( u, w ) and back.
    for ( const lunorbit::Vec3d& v :
          { lunorbit::Vec3d{ 1.0, 0.0, 0.0 }, lunorbit::Vec3d{ -0.2, 0.5, 0.8 }, lunorbit::Vec3d{ 0.1, -0.9, -0.4 } } )
    {
        const lunorbit::Vec3d in_axes = r.transpose() * v.normalized();
        const Eigen::Vector2d uw = pr::stereographic_of( in_axes );
        const auto back = pr::burn_vector( 1.0, 0.0, uw[0], uw[1], r );
        CHECK( ( lunorbit::Vec3d{ back[0], back[1], back[2] } - v.normalized() ).cwiseAbs().maxCoeff() < 1e-15 );
    }
    // The partials by dual numbers against central differences, and through zero magnitude.
    const auto dv_of = []( const VectorXd& z, const lunorbit::Mat3d& axes )
    { return pr::burn_vector( z[0], z[1], z[2], z[3], axes ); };
    for ( const VectorXd& z :
          { vec( { 2e-3, 0.0, 0.4, -0.7 } ), vec( { 0.0, 1e-3, -2.0, 0.1 } ), vec( { 0.0, 0.0, 0.3, 0.2 } ) } )
    {
        std::vector< pr::AdScalar > x;
        x.reserve( 4 );
        for ( std::size_t j = 0; j < 4; ++j )
        {
            x.push_back( pr::AdScalar::variable( z[static_cast< Eigen::Index >( j )], j, 4 ) );
        }
        const auto dv = pr::burn_vector( x[0], x[1], x[2], x[3], r );
        for ( std::size_t j = 0; j < 4; ++j )
        {
            const double h = j < 2 ? 1e-6 : 1e-5;
            VectorXd plus = z;
            VectorXd minus = z;
            plus[static_cast< Eigen::Index >( j )] += h;
            minus[static_cast< Eigen::Index >( j )] -= h;
            const auto a = dv_of( plus, r );
            const auto b = dv_of( minus, r );
            for ( std::size_t k = 0; k < 3; ++k )
            {
                const double difference = ( a[k] - b[k] ) / ( 2.0 * h );
                CHECK( std::isfinite( dv[k].d.get( j ) ) );
                CHECK( std::abs( dv[k].d.get( j ) - difference ) < 1e-8 * ( 1e-3 + std::abs( difference ) ) );
            }
        }
    }
    // Where the burn vanishes its direction has no partials, and the magnitude's are the direction itself.
    std::vector< pr::AdScalar > zero;
    zero.reserve( 4 );
    for ( std::size_t j = 0; j < 4; ++j )
    {
        zero.push_back( pr::AdScalar::variable( j < 2 ? 0.0 : 0.3, j, 4 ) );
    }
    const auto vanished = pr::burn_vector( zero[0], zero[1], zero[2], zero[3], r );
    const auto direction = pr::burn_vector( 1.0, 0.0, 0.3, 0.3, r );
    for ( std::size_t k = 0; k < 3; ++k )
    {
        CHECK( vanished[k].v == 0.0 );
        CHECK( vanished[k].d.get( 2 ) == 0.0 );
        CHECK( vanished[k].d.get( 3 ) == 0.0 );
        CHECK( std::abs( vanished[k].d.get( 0 ) - direction[k] ) < 1e-16 );
        CHECK( std::abs( vanished[k].d.get( 1 ) + direction[k] ) < 1e-16 );
    }
}

#ifdef LUNORBIT_WITH_IPOPT
TEST_CASE( "IPOPT on the same Hock–Schittkowski problems (spec 0021 test 16)", "[problem][sqp][ipopt]" )
{
    for ( const HsProblem& hs : hock_schittkowski() )
    {
        const auto ours = pr::minimise( hs.problem, hs.objective, hs.start ).value();
        const auto r = pr::minimise_ipopt( hs.problem, hs.objective, hs.start, pr::SqpOptions{ .optimality = 1e-9 } );
        INFO( hs.name << ( r ? "" : r.error().message ) );
        REQUIRE( r );
        std::printf(
            "%s: IPOPT f %.10g, %d iterations, %d evaluations; ours f %.10g, %d iterations, %d evaluations\n",
            hs.name.c_str(), r->f, r->iterations, r->evaluations, ours.f, ours.iterations, ours.evaluations );
        CHECK( r->converged );
        CHECK( r->met );
        CHECK( ( r->z - hs.optimum ).cwiseAbs().maxCoeff() < 1e-5 );
        CHECK( std::abs( r->f - ours.f ) < 1e-6 * ( 1.0 + std::abs( ours.f ) ) );
    }
}
#endif

} // namespace lunorbit_unity_id
