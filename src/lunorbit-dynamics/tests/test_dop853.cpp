// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// DOP853 (spec 0003): coefficients (test 1), Kepler accuracy (test 2), SciPy reference (test 4), exact epochs
// (test 5), time-shift invariance (test 6), restart (test 7), pure step and zero allocations (test 10),
// backward integration (rule 4).
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/dop853.hpp"
#include "lunorbit/dynamics/dop853_tableau.hpp"
#include "lunorbit/dynamics/host/trajectory.hpp"
#include "lunorbit/dynamics/integration.hpp"
#include "lunorbit/dynamics/slice_dynamics.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/vector_ops.hpp"
#include "lunorbit/time_frames/calendar.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/epoch.hpp"

#include "alloc_counter.hpp"
#include "kepler.hpp"
#include "slice_support.hpp"
#include "test_models.hpp"

namespace lunorbit_unity_id
{

namespace
{

namespace d853 = lunorbit::dynamics::dop853;
using lunorbit::Vec;
using lunorbit::Vec6d;
using lunorbit::dynamics::Dop853Segment;
using lunorbit::dynamics::Dop853Settings;
using lunorbit::dynamics::Dop853State;
using lunorbit::dynamics::Dop853Workspace;
using lunorbit::dynamics::NoError;
using lunorbit::dynamics::SliceDynamics;
using lunorbit::dynamics::test::Kepler;
using lunorbit::dynamics::test::kepler_state;
using lunorbit::dynamics::test::slice_data;
using lunorbit::dynamics::test::Tdb;
using lunorbit::time_frames::Duration;
using lunorbit::time_frames::TimeScale;

// ---- order conditions (test 1) ----------------------------------------------------------------------------

// Rooted trees up to order 8 (1, 1, 2, 4, 9, 20, 48, 115 trees), each as a non-increasing list of child
// indices into the list itself.
struct Tree
{
    int order{ 1 };
    std::vector< std::size_t > children;
};

// NOLINTNEXTLINE(misc-no-recursion): trees are enumerated recursively
void add_trees(
    std::vector< Tree >& trees, int remaining, std::size_t max_index, std::vector< std::size_t >& current, int order )
{
    if ( remaining == 0 )
    {
        trees.push_back( Tree{ .order = order, .children = current } );
        return;
    }
    for ( std::size_t i = max_index + 1; i-- > 0; )
    {
        if ( trees[i].order <= remaining )
        {
            current.push_back( i );
            add_trees( trees, remaining - trees[i].order, i, current, order );
            current.pop_back();
        }
    }
}

std::vector< Tree > rooted_trees( int max_order )
{
    std::vector< Tree > trees{ Tree{} }; // one element: the root
    for ( int n = 2; n <= max_order; ++n )
    {
        const std::size_t last = trees.size() - 1; // all trees of order < n
        std::vector< std::size_t > current;
        add_trees( trees, n - 1, last, current, n );
    }
    return trees;
}

using Stage = std::array< long double, d853::stages >;
using namespace lunorbit::time_frames::literals;

// Elementary weights Phi( t ) of all trees: Phi_i( [u_1 .. u_m] ) = prod_k ( A Phi( u_k ) )_i, and gamma( t ).
void elementary_weights(
    const std::vector< Tree >& trees, std::vector< Stage >& phi, std::vector< long double >& gamma )
{
    phi.assign( trees.size(), Stage{} );
    gamma.assign( trees.size(), 0.0L );
    for ( std::size_t t = 0; t < trees.size(); ++t )
    {
        Stage p{};
        p.fill( 1.0L );
        auto g = static_cast< long double >( trees[t].order );
        for ( const std::size_t u : trees[t].children )
        {
            for ( std::size_t i = 0; i < d853::stages; ++i )
            {
                long double ap = 0.0L;
                for ( std::size_t j = 0; j < i; ++j )
                {
                    ap += static_cast< long double >( d853::tableau.a[i][j] ) * phi[u][j];
                }
                p[i] *= ap;
            }
            g *= gamma[u];
        }
        phi[t] = p;
        gamma[t] = g;
    }
}

// Largest |sum_i w_i Phi_i( t ) - 1 / gamma( t )| over the trees of order <= max_order.
long double order_residual( const std::array< double, d853::stages >& w, int max_order )
{
    const std::vector< Tree > trees = rooted_trees( 8 );
    std::vector< Stage > phi;
    std::vector< long double > gamma;
    elementary_weights( trees, phi, gamma );
    long double worst = 0.0L;
    for ( std::size_t t = 0; t < trees.size(); ++t )
    {
        if ( trees[t].order <= max_order )
        {
            long double s = 0.0L;
            for ( std::size_t i = 0; i < d853::stages; ++i )
            {
                s += static_cast< long double >( w[i] ) * phi[t][i];
            }
            worst = std::max( worst, std::fabs( s - 1.0L / gamma[t] ) );
        }
    }
    return worst;
}

// ---- test dynamics ---------------------------------------------------------------------------------------

// Kepler plus a perturbation that depends on time since `origin` (spec 0003 test 6): exact relative time
// from epochs, or (exact_time = false) from single-double absolute times.
struct PerturbedKepler
{
    using Error = NoError;
    Kepler kepler{};
    Tdb origin;
    bool exact_time{ true };

    template< lunorbit::math::Real T, lunorbit::math::Real Dt >
    lunorbit::Expected< Vec< T, 6 >, Error > operator()(
        const Tdb& t, const Dt& dt, const Vec< T, 6 >& x ) const noexcept
    {
        const Dt tau = exact_time ? ( t - origin ).to_seconds() + dt
                                  : ( t.offset().to_seconds() + dt ) - origin.offset().to_seconds();
        auto f = kepler( t, dt, x );
        f.value()[3] = f.value()[3] + 1e-7 * lunorbit::math::sin( 1e-3 * tau );
        return f;
    }
};

Tdb tdb_date( std::int64_t year )
{
    return lunorbit::time_frames::epoch_from_calendar< TimeScale::TDB >(
               lunorbit::time_frames::DateTime{ .date = { .year = year, .month = 1, .day = 1 }, .time = {} } )
        .value();
}

// Elliptic test orbit in normalised units (mu = 1): e = 0.3, from pericentre.
Vec6d kepler_x0()
{
    constexpr double e = 0.3;
    Vec6d x = Vec6d::Zero();
    x[0] = 1.0 - e;
    x[4] = std::sqrt( ( 1.0 + e ) / ( 1.0 - e ) );
    return x;
}

double position_error( const Vec6d& a, const Vec6d& b )
{
    return ( a.head< 3 >() - b.head< 3 >() ).norm();
}

// Fixed steps of h seconds (dyadic): every step is accepted with tolerance 1 and h_max = h.
Dop853Settings fixed_step( double h )
{
    return Dop853Settings{ .rtol = 1.0, .atol = 1.0, .h_max = h, .h_initial = h };
}

template< class F >
Dop853State< double, 6, TimeScale::TDB > run(
    const F& f, const Dop853Settings& s, const Tdb& t0, const Vec6d& x0, const Tdb& t1 )
{
    const auto start = lunorbit::dynamics::dop853_start( f, s, t0, x0, t1 );
    REQUIRE( start );
    Dop853Workspace< double, 6 > ws{};
    const auto end = lunorbit::dynamics::dop853_integrate( f, s, t1, *start, ws );
    REQUIRE( end );
    return *end;
}

// Least-squares slope of log2( error ) against -log2( h ) for step sizes halving from one entry to the next.
template< std::size_t M >
double observed_order( const std::array< double, M >& err )
{
    double sx = 0.0;
    double sy = 0.0;
    double sxx = 0.0;
    double sxy = 0.0;
    for ( std::size_t k = 0; k < M; ++k )
    {
        const auto x = static_cast< double >( k );
        const double y = -std::log2( err[k] );
        sx += x;
        sy += y;
        sxx += x * x;
        sxy += x * y;
    }
    const auto m = static_cast< double >( M );
    return ( m * sxy - sx * sy ) / ( m * sxx - sx * sx );
}

bool bitwise_equal( const Vec6d& a, const Vec6d& b )
{
    for ( Eigen::Index i = 0; i < 6; ++i )
    {
        if ( std::bit_cast< std::uint64_t >( a[i] ) != std::bit_cast< std::uint64_t >( b[i] ) )
        {
            return false;
        }
    }
    return true;
}

} // namespace

TEST_CASE( "DOP853 coefficients satisfy the order conditions (spec 0003 test 1)", "[dop853]" )
{
    const std::vector< Tree > trees = rooted_trees( 8 );
    std::array< std::size_t, 9 > per_order{};
    for ( const Tree& t : trees )
    {
        ++per_order[static_cast< std::size_t >( t.order )];
    }
    CHECK( per_order == std::array< std::size_t, 9 >{ 0, 1, 1, 2, 4, 9, 20, 48, 115 } );

    // Row sums c_i = sum_j a_ij (also for the FSAL and dense output stages).
    for ( std::size_t i = 1; i < d853::stages_extended; ++i )
    {
        long double s = 0.0L;
        for ( std::size_t j = 0; j < i; ++j )
        {
            s += static_cast< long double >( d853::tableau.a[i][j] );
        }
        // Coefficients up to 43 in magnitude, each rounded to double: sums agree to a few 1e-15.
        CHECK( std::abs( static_cast< double >( s ) - d853::tableau.c[i] ) <= 1e-14 );
    }

    // 8th-order solution; the 5th- and 3rd-order solutions behind the two error estimators.
    std::array< double, d853::stages > bhat{};
    std::array< double, d853::stages > bhh{};
    for ( std::size_t i = 0; i < d853::stages; ++i )
    {
        bhat[i] = d853::tableau.b[i] - d853::tableau.e5[i];
        bhh[i] = d853::tableau.bhh[i];
    }
    const long double r8{ order_residual( d853::tableau.b, 8 ) };
    const long double r5{ order_residual( bhat, 5 ) };
    const long double r3{ order_residual( bhh, 3 ) };
    INFO(
        "residuals: b " << static_cast< double >( r8 ) << ", bhat " << static_cast< double >( r5 ) << ", bhh "
                        << static_cast< double >( r3 ) );
    CHECK( r8 <= 1e-14L );
    CHECK( r5 <= 1e-14L );
    CHECK( r3 <= 1e-14L );
    // ... and not of higher order (the estimators measure the error of b).
    CHECK( order_residual( bhat, 6 ) > 1e-6L );
    CHECK( order_residual( bhh, 4 ) > 1e-6L );
}

TEST_CASE( "DOP853 convergence orders: solution 8, dense output 7 (spec 0003 test 1)", "[dop853]" )
{
    const Kepler f{};
    const Tdb t0{};
    const Vec6d x0 = kepler_x0();

    // Global error at t = 8 with fixed steps h = 1/2 .. 1/16: slope 8 in log-log (least squares over four
    // step sizes; single ratios scatter by +-0.5 before the asymptotic range).
    const Tdb t1 = t0 + 8_s;
    const Vec6d exact = kepler_state( x0, 1.0, 8.0 );
    std::array< double, 4 > err{};
    for ( std::size_t k = 0; k < err.size(); ++k )
    {
        const double h = 0.5 / static_cast< double >( 1U << k );
        err[k] = position_error( run( f, fixed_step( h ), t0, x0, t1 ).x, exact );
    }
    const double p_global = observed_order( err );
    INFO( "global errors " << err[0] << " .. " << err[3] << ", observed order " << p_global );
    CHECK( std::abs( p_global - 8.0 ) <= 0.3 );

    // Local error of the dense output at mid-step after one step from the exact value: h^8 (order 7).
    std::array< double, 4 > dense_err{};
    for ( std::size_t k = 0; k < dense_err.size(); ++k )
    {
        const double h = 0.5 / static_cast< double >( 1U << k );
        const Dop853Settings s = fixed_step( h );
        const Tdb te = t0 + lunorbit::dynamics::quantised_step( h ).duration;
        const auto start = lunorbit::dynamics::dop853_start( f, s, t0, x0, te );
        REQUIRE( start );
        Dop853Workspace< double, 6 > ws{};
        Dop853Segment< double, 6, TimeScale::TDB > seg{};
        const auto step = lunorbit::dynamics::dop853_step( f, s, te, *start, ws, &seg );
        REQUIRE( step );
        REQUIRE( step->accepted );
        dense_err[k] = position_error( lunorbit::dynamics::dense_state( seg, 0.5 ), kepler_state( x0, 1.0, 0.5 * h ) );
        CHECK( bitwise_equal( lunorbit::dynamics::dense_state( seg, 0.0 ), x0 ) );
    }
    const double p_dense = observed_order( dense_err );
    INFO( "dense local errors " << dense_err[0] << " .. " << dense_err[3] << ", observed order " << p_dense );
    CHECK( std::abs( p_dense - 8.0 ) <= 0.3 );
}

TEST_CASE( "DOP853 Kepler LEO: 10 orbits within 1e-6 km; exact step epochs (spec 0003 tests 2 and 5)", "[dop853]" )
{
    const double mu = slice_data().earth.mu;
    const SliceDynamics f{ .earth = { .mu = mu, .radius = slice_data().earth.radius, .j2 = 0.0 } };
    const Vec6d x0 = lunorbit::dynamics::test::vec6( slice_data().reference["scenarios"][0]["x0_km_kms"] );
    const double r0 = x0.head< 3 >().norm();
    const double a = 1.0 / ( 2.0 / r0 - x0.tail< 3 >().squaredNorm() / mu );
    const double period = 2.0 * std::acos( -1.0 ) * std::sqrt( a * a * a / mu );
    const Tdb t0 = slice_data().t0;
    const Tdb t1 = t0 + Duration::nearest( 10.0 * period ).value();

    const Dop853Settings s{ .rtol = 1e-13, .atol = 1e-13 };
    const auto traj = lunorbit::dynamics::propagate( f, s, t0, x0, t1 );
    REQUIRE( traj );
    const Vec6d exact = kepler_state( x0, mu, ( t1 - t0 ).to_seconds() );
    INFO(
        "steps " << traj->end.accepted << ", rejected " << traj->end.rejected << ", position error "
                 << position_error( traj->end.x, exact ) << " km" );
    CHECK( position_error( traj->end.x, exact ) < 1e-6 );

    // Test 5: every step is a multiple of q except the last (clipped), and the epochs add up exactly.
    Duration total{};
    for ( std::size_t k = 0; k < traj->segments.size(); ++k )
    {
        const auto& seg = traj->segments[k];
        CHECK( seg.t == t0 + total );
        if ( k + 1 < traj->segments.size() )
        {
            CHECK( seg.step.attoseconds() % lunorbit::dynamics::atto_per_step_quantum == 0 );
            CHECK( seg.h * 262'144.0 == std::round( seg.h * 262'144.0 ) );
        }
        total += seg.step;
    }
    CHECK( t0 + total == t1 );
    CHECK( traj->end.t == t1 );

    // Stored trajectory: state at step boundaries is the exact step value; in between, dense output.
    const auto& mid = traj->segments[traj->segments.size() / 2];
    const auto at_boundary = traj->state( mid.t );
    REQUIRE( at_boundary );
    CHECK( bitwise_equal( *at_boundary, mid.r[0] ) );
    const Tdb t_half = t0 + 30'000_s;
    const auto x_half = traj->state( t_half );
    REQUIRE( x_half );
    CHECK( position_error( *x_half, kepler_state( x0, mu, 30'000.0 ) ) < 1e-6 );
}

TEST_CASE( "DOP853 against SciPy: step counts within 5 %, states within tolerance (spec 0003 test 4)", "[dop853]" )
{
    std::ifstream in{ LUNORBIT_DOP853_REFERENCE_PATH };
    REQUIRE( in );
    const auto& earth = slice_data().earth;
    std::string line;
    int runs = 0;
    while ( std::getline( in, line ) )
    {
        if ( line.empty() || line[0] == '#' )
        {
            continue;
        }
        std::istringstream row{ line };
        std::string name;
        std::string dynamics;
        double rtol{};
        double atol{};
        double t_end{};
        std::int64_t steps{};
        std::int64_t fev{};
        Vec6d x0;
        Vec6d x_end;
        row >> name >> dynamics >> rtol >> atol >> t_end >> steps >> fev;
        for ( Eigen::Index i = 0; i < 6; ++i )
        {
            row >> x0[i];
        }
        for ( Eigen::Index i = 0; i < 6; ++i )
        {
            row >> x_end[i];
        }
        REQUIRE( row );
        const SliceDynamics f{
            .earth = { .mu = earth.mu, .radius = earth.radius, .j2 = dynamics == "TwoBodyJ2" ? earth.j2 : 0.0 }
        };
        const Tdb t0 = slice_data().t0;
        const Tdb t1 = t0 + Duration::nearest( t_end ).value();
        const auto end = run( f, Dop853Settings{ .rtol = rtol, .atol = atol }, t0, x0, t1 );
        const double dr = position_error( end.x, x_end );
        const double bound = static_cast< double >( steps ) * rtol * x0.head< 3 >().norm() * 50.0;
        INFO(
            name << " " << dynamics << " tol " << rtol << ": steps " << end.accepted << " (SciPy " << steps
                 << "), rejected " << end.rejected << ", |dr| " << dr << " km (bound " << bound << ")" );
        CHECK( std::abs( static_cast< double >( end.accepted - steps ) ) <= 0.05 * static_cast< double >( steps ) );
        CHECK( dr <= bound );
        ++runs;
    }
    CHECK( runs == 12 );
}

TEST_CASE( "DOP853 time-shift invariance with exact epochs (spec 0003 test 6)", "[dop853]" )
{
    const double mu = slice_data().earth.mu;
    const Vec6d x0 = lunorbit::dynamics::test::vec6( slice_data().reference["scenarios"][1]["x0_km_kms"] );
    const Dop853Settings s{ .rtol = 1e-12, .atol = 1e-12 };
    const Duration span = 2_day;

    std::array< Vec6d, 3 > exact{};
    std::array< Vec6d, 3 > absolute{};
    const std::array< std::int64_t, 3 > years{ 2000, 2026, 2100 };
    for ( std::size_t k = 0; k < years.size(); ++k )
    {
        const Tdb t0 = tdb_date( years[k] );
        PerturbedKepler f{ .kepler = { .mu = mu }, .origin = t0, .exact_time = true };
        exact[k] = run( f, s, t0, x0, t0 + span ).x;
        f.exact_time = false;
        absolute[k] = run( f, s, t0, x0, t0 + span ).x;
    }
    CHECK( bitwise_equal( exact[0], exact[1] ) );
    CHECK( bitwise_equal( exact[0], exact[2] ) );
    // With absolute times in one double, stage times are rounded to ulps of up to 5e-7 s (2100): the results
    // depend on the epoch.
    CHECK_FALSE( bitwise_equal( absolute[0], absolute[2] ) );
}

TEST_CASE( "DOP853 restart from a saved step state is bitwise exact (spec 0003 test 7)", "[dop853]" )
{
    const SliceDynamics f = slice_data().dynamics( "J2ThirdBody" );
    const Vec6d x0 = lunorbit::dynamics::test::vec6( slice_data().reference["scenarios"][3]["x0_km_kms"] );
    const Tdb t0 = slice_data().t0;
    const Tdb t2 = t0 + 3_day;
    const Dop853Settings s{ .rtol = 1e-12, .atol = 1e-12 };

    const auto start = lunorbit::dynamics::dop853_start( f, s, t0, x0, t2 );
    REQUIRE( start );
    Dop853Workspace< double, 6 > ws{};
    const auto one_run = lunorbit::dynamics::dop853_integrate( f, s, t2, *start, ws );
    REQUIRE( one_run );

    // Stop after 40 steps, keep the state value, continue with a new workspace.
    auto state = *start;
    while ( state.accepted < 40 )
    {
        const auto r = lunorbit::dynamics::dop853_step( f, s, t2, state, ws );
        REQUIRE( r );
        state = r->state;
    }
    const Dop853State< double, 6, TimeScale::TDB > saved = state;
    Dop853Workspace< double, 6 > ws2{};
    const auto restarted = lunorbit::dynamics::dop853_integrate( f, s, t2, saved, ws2 );
    REQUIRE( restarted );
    CHECK( restarted->t == one_run->t );
    CHECK( restarted->accepted == one_run->accepted );
    CHECK( bitwise_equal( restarted->x, one_run->x ) );
}

TEST_CASE( "DOP853 step: fresh and warm workspaces agree bitwise; no allocation (spec 0003 test 10)", "[dop853]" )
{
    using D6 = lunorbit::math::Dual< double, lunorbit::math::Static< 6 > >;
    const SliceDynamics f = slice_data().dynamics( "J2ThirdBody" );
    const Vec6d x0 = lunorbit::dynamics::test::vec6( slice_data().reference["scenarios"][0]["x0_km_kms"] );
    Vec< D6, 6 > xd;
    for ( Eigen::Index i = 0; i < 6; ++i )
    {
        xd[i] = D6::variable( x0[i], static_cast< std::size_t >( i ) );
    }
    const Tdb t0 = slice_data().t0;
    const Tdb t1 = t0 + 6_h;
    const Dop853Settings s{ .rtol = 1e-12, .atol = 1e-12 };
    const auto start = lunorbit::dynamics::dop853_start( f, s, t0, xd, t1 );
    REQUIRE( start );

    // Warm: a workspace that ran another propagation first.
    Dop853Workspace< D6, 6 > warm{};
    {
        Vec< D6, 6 > other = xd;
        other[0] = other[0] + 500.0;
        const auto s2 = lunorbit::dynamics::dop853_start( f, s, t0, other, t1 );
        REQUIRE( s2 );
        REQUIRE( lunorbit::dynamics::dop853_integrate( f, s, t1, *s2, warm ) );
    }

    auto state = *start;
    Dop853Segment< D6, 6, TimeScale::TDB > seg_fresh{};
    Dop853Segment< D6, 6, TimeScale::TDB > seg_warm{};
    const std::size_t before = lunorbit::dynamics::test::allocation_count();
    bool all_equal = true;
    int steps = 0;
    while ( state.t != t1 )
    {
        Dop853Workspace< D6, 6 > fresh{};
        const auto a = lunorbit::dynamics::dop853_step( f, s, t1, state, fresh, &seg_fresh );
        const auto b = lunorbit::dynamics::dop853_step( f, s, t1, state, warm, &seg_warm );
        if ( !a || !b )
        {
            all_equal = false;
            break;
        }
        for ( Eigen::Index i = 0; i < 6; ++i )
        {
            all_equal = all_equal && a->state.x[i].v == b->state.x[i].v && a->state.x[i].d.data == b->state.x[i].d.data;
            for ( std::size_t r = 0; r < 8 && a->accepted; ++r )
            {
                all_equal = all_equal && seg_fresh.r[r][i].v == seg_warm.r[r][i].v &&
                            seg_fresh.r[r][i].d.data == seg_warm.r[r][i].d.data;
            }
        }
        state = a->state;
        ++steps;
    }
    const std::size_t allocations = lunorbit::dynamics::test::allocation_count() - before;
    INFO( steps << " step attempts" );
    CHECK( all_equal );
    CHECK( allocations == 0 );
    CHECK( steps > 10 );
}

TEST_CASE( "DOP853 backward integration returns to the initial state (spec 0003 rule 4)", "[dop853]" )
{
    const SliceDynamics f = slice_data().dynamics( "J2ThirdBody" );
    const Vec6d x0 = lunorbit::dynamics::test::vec6( slice_data().reference["scenarios"][1]["x0_km_kms"] );
    const Tdb t0 = slice_data().t0;
    const Tdb t1 = t0 + 1_day;
    const Dop853Settings s{ .rtol = 1e-13, .atol = 1e-13 };
    const auto fwd = lunorbit::dynamics::propagate( f, s, t0, x0, t1 );
    REQUIRE( fwd );
    const auto bwd = lunorbit::dynamics::propagate( f, s, t1, fwd->end.x, t0 );
    REQUIRE( bwd );
    CHECK( bwd->end.t == t0 );
    CHECK( position_error( bwd->end.x, x0 ) < 1e-6 );
    CHECK_FALSE( bwd->forward() );
    // Stored backward trajectory: queries between the ends agree with the forward one.
    const Tdb tm = t0 + 43'210_s;
    const auto xf = fwd->state( tm );
    const auto xb = bwd->state( tm );
    REQUIRE( xf );
    REQUIRE( xb );
    CHECK( position_error( *xf, *xb ) < 1e-6 );
    CHECK_FALSE( bwd->state( t1 + 1_s ) );
}

TEST_CASE( "DOP853 rejects invalid settings and reports dynamics errors", "[dop853]" )
{
    const Kepler f{};
    const Tdb t0{};
    const auto bad = lunorbit::dynamics::dop853_start( f, Dop853Settings{ .rtol = 0.0 }, t0, kepler_x0(), t0 + 1_s );
    REQUIRE_FALSE( bad );
    CHECK( bad.error().status == lunorbit::dynamics::IntegrationStatus::InvalidSettings );

    // Outside the ephemeris coverage (de432s.bsp ends in 2050).
    const SliceDynamics slice = slice_data().dynamics( "J2ThirdBody" );
    const Tdb late = tdb_date( 2100 );
    const Vec6d x0 = lunorbit::dynamics::test::vec6( slice_data().reference["scenarios"][0]["x0_km_kms"] );
    const auto r = lunorbit::dynamics::propagate( slice, Dop853Settings{}, late, x0, late + 1_h );
    REQUIRE_FALSE( r );
    CHECK( r.error().component == "dynamics.dop853" );
    CHECK( r.error().message.find( "dynamics failed" ) != std::string::npos );
}

} // namespace lunorbit_unity_id
