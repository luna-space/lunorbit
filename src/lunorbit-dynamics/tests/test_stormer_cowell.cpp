// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Stormer-Cowell with Adams velocities, PEC (spec 0013 increment 2): coefficients (test 1), convergence orders
// (test 2), round-off (test 3), against DOP853 on the slice model (test 4), the co-propagated STM (test 5), exact
// epochs, the stored trajectory, restarts and errors (test 6).
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/dop853.hpp"
#include "lunorbit/dynamics/host/stormer_cowell.hpp"
#include "lunorbit/dynamics/host/trajectory.hpp"
#include "lunorbit/dynamics/integration.hpp"
#include "lunorbit/dynamics/slice_dynamics.hpp"
#include "lunorbit/dynamics/stormer_cowell.hpp"
#include "lunorbit/dynamics/stormer_cowell_tableau.hpp"
#include "lunorbit/expected.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/epoch.hpp"

#include "kepler.hpp"
#include "slice_support.hpp"
#include "test_models.hpp"

namespace lunorbit_unity_id
{

namespace
{

namespace dyn = lunorbit::dynamics;
namespace sc = lunorbit::dynamics::stormer_cowell;
using lunorbit::Vec;
using lunorbit::Vec6d;
using lunorbit::dynamics::NoError;
using lunorbit::dynamics::StormerCowellSegment;
using lunorbit::dynamics::StormerCowellSettings;
using lunorbit::dynamics::StormerCowellState;
using lunorbit::dynamics::test::Kepler;
using lunorbit::dynamics::test::kepler_state;
using lunorbit::dynamics::test::slice_data;
using lunorbit::dynamics::test::Tdb;
using lunorbit::time_frames::Duration;
using lunorbit::time_frames::TimeScale;
using D6 = lunorbit::math::Dual< double, lunorbit::math::Static< 6 > >;
using Vec2d = Vec< double, 2 >;

using namespace lunorbit::time_frames::literals;

constexpr double eps = std::numeric_limits< double >::epsilon();
constexpr auto eps_l = static_cast< long double >( eps ); // in long double sums
constexpr auto ok = lunorbit::dynamics::IntegrationStatus::Ok;

// ---- coefficients (test 1) ------------------------------------------------------------------------------------

// Series 1 / a( z ) for a_0 = 1.
std::vector< long double > inverse( const std::vector< long double >& a )
{
    std::vector< long double > b( a.size() );
    b[0] = 1.0L;
    for ( std::size_t j = 1; j < a.size(); ++j )
    {
        long double s = 0.0L;
        for ( std::size_t i = 1; i <= j; ++i )
        {
            s += a[i] * b[j - i];
        }
        b[j] = -s;
    }
    return b;
}

std::vector< long double > partial_sums( std::vector< long double > a )
{
    for ( std::size_t j = 1; j < a.size(); ++j )
    {
        a[j] += a[j - 1];
    }
    return a;
}

// Backward-difference coefficients from the generating functions (Hairer, Norsett, Wanner I, III.1 and III.10), an
// independent route to the tableau's Lagrange integrals: with L( z ) = -ln( 1 - z ) / z, Adams-Moulton 1 / L,
// Adams-Bashforth 1 / ( ( 1 - z ) L ), Cowell 1 / L^2, Stormer 1 / ( ( 1 - z ) L^2 ).
struct Differences
{
    std::vector< long double > bashforth, moulton, stormer, cowell;
};

Differences differences( std::size_t n )
{
    std::vector< long double > l( n );
    for ( std::size_t j = 0; j < n; ++j )
    {
        l[j] = 1.0L / static_cast< long double >( j + 1 );
    }
    std::vector< long double > l2( n, 0.0L );
    for ( std::size_t i = 0; i < n; ++i )
    {
        for ( std::size_t j = 0; i + j < n; ++j )
        {
            l2[i + j] += l[i] * l[j];
        }
    }
    Differences d;
    d.moulton = inverse( l );
    d.bashforth = partial_sums( d.moulton );
    d.cowell = inverse( l2 );
    d.stormer = partial_sums( d.cowell );
    return d;
}

// Ordinate weights of sum_{j < m} c_j nabla^j g_n: the weight of g_{n-q}.
std::vector< long double > ordinates( const std::vector< long double >& c, std::size_t m )
{
    std::vector< long double > w( m );
    for ( std::size_t q = 0; q < m; ++q )
    {
        long double s = 0.0L;
        long double binomial = 1.0L; // C( j, q ), from j = q
        for ( std::size_t j = q; j < m; ++j )
        {
            s += c[j] * binomial;
            binomial = binomial * static_cast< long double >( j + 1 ) / static_cast< long double >( j + 1 - q );
        }
        w[q] = q % 2 == 0 ? s : -s;
    }
    return w;
}

// The table's weights equal the generating functions' to `ulps` units of rounding.
template< std::size_t W >
void check_weights(
    const std::array< double, W >& table, const std::vector< long double >& reference, int k, long double ulps = 1.0L )
{
    for ( std::size_t q = 0; q < reference.size(); ++q )
    {
        INFO( "k = " << k << ", q = " << q );
        CHECK(
            std::abs( static_cast< long double >( table[q] ) - reference[q] ) <=
            ( ulps + 1.0L ) * eps_l * std::abs( reference[q] ) );
    }
    for ( std::size_t q = reference.size(); q < W; ++q )
    {
        CHECK( table[q] == 0.0 );
    }
}

// Exactness on s^j at the nodes ( origin - q ): sum_q w_q ( origin - q )^j against `exact`, to the rounding of the
// weights (each within eps / 2 of its exact value).
template< std::size_t W >
void check_exact( const std::array< double, W >& w, int count, int origin, int j, long double exact )
{
    long double sum = 0.0L;
    long double bound = 0.0L;
    for ( int q = 0; q < count; ++q )
    {
        const long double term = static_cast< long double >( w[static_cast< std::size_t >( q )] ) *
                                 std::pow( static_cast< long double >( origin - q ), j );
        sum += term;
        bound += std::abs( term );
    }
    INFO( "count = " << count << ", power " << j );
    CHECK( std::abs( sum - exact ) <= eps_l * bound + 1e-18L );
}

// int_-1^1 ( 1 - |s| ) s^j ds and int_0^1 s^j ds.
long double hat_moment( int j )
{
    return j % 2 == 0 ? 2.0L / ( static_cast< long double >( j + 1 ) * static_cast< long double >( j + 2 ) ) : 0.0L;
}

long double unit_moment( int j )
{
    return 1.0L / static_cast< long double >( j + 1 );
}

TEST_CASE(
    "Stormer-Cowell coefficients: generating functions, exactness, published values (spec 0013 test 1)",
    "[stormer_cowell]" )
{
    const Differences d = differences( sc::max_order + 2 );
    for ( int k = sc::min_order; k <= sc::max_order; ++k )
    {
        const sc::Tableau& t = dyn::stormer_cowell_tableau( k );
        REQUIRE( t.order == k );
        const auto uk = static_cast< std::size_t >( k );
        check_weights( t.stormer, ordinates( d.stormer, uk ), k );
        check_weights( t.cowell, ordinates( d.cowell, uk + 1 ), k, 2.0L ); // moved by up to 2 ulps
        // The Cowell weights' first moment sum_q c_q ( 1 - q ), exactly 0: at most 2e-17, not the 1e-15 of weights
        // rounded once for k >= 12 (spec 0013, "Round-off"). The products are exact in long double; the sum is
        // compensated.
        {
            long double sum = 0.0L;
            long double carry = 0.0L;
            for ( int q = 0; q <= k; ++q )
            {
                const long double y =
                    static_cast< long double >( t.cowell[static_cast< std::size_t >( q )] ) * ( 1 - q ) - carry;
                const long double next = sum + y;
                carry = ( next - sum ) - y;
                sum = next;
            }
            INFO( "k = " << k << ": first moment " << static_cast< double >( sum ) );
            CHECK( std::abs( sum ) <= 2e-17L );
        }
        check_weights( t.bashforth, ordinates( d.bashforth, uk ), k );
        check_weights( t.moulton, ordinates( d.moulton, uk + 1 ), k );

        // Predictors exact for polynomials of degree k - 1, correctors of degree k.
        for ( int j = 0; j < k; ++j )
        {
            check_exact( t.stormer, k, 0, j, hat_moment( j ) );
            check_exact( t.bashforth, k, 0, j, unit_moment( j ) );
        }
        for ( int j = 0; j <= k; ++j )
        {
            check_exact( t.cowell, k + 1, 1, j, hat_moment( j ) );
            check_exact( t.moulton, k + 1, 1, j, unit_moment( j ) );
        }

        // Dense output: V_q( 1 ) = m_q, D_q( 0 ) = D_q( 1 ) = 0 (eq. (6)), to the rounding of the coefficients.
        for ( int q = 0; q <= k; ++q )
        {
            const auto& v = t.velocity[static_cast< std::size_t >( q )];
            const auto& p = t.position[static_cast< std::size_t >( q )];
            long double v1 = 0.0L;
            long double p1 = 0.0L;
            long double vb = 0.0L;
            long double pb = 0.0L;
            for ( const double c : v )
            {
                v1 += static_cast< long double >( c );
                vb += std::abs( static_cast< long double >( c ) );
            }
            for ( const double c : p )
            {
                p1 += static_cast< long double >( c );
                pb += std::abs( static_cast< long double >( c ) );
            }
            INFO( "k = " << k << ", q = " << q );
            CHECK( v[0] == 0.0 );
            CHECK( p[0] == 0.0 );
            CHECK(
                std::abs( v1 - static_cast< long double >( t.moulton[static_cast< std::size_t >( q )] ) ) <=
                eps_l * vb );
            CHECK( std::abs( p1 ) <= eps_l * pb );
        }
    }

    // Published ordinate forms of order 4 (Hairer, Norsett, Wanner I, III.10): Stormer ( 14, -5, 4, -1 ) / 12,
    // Cowell ( 19, 204, 14, 4, -1 ) / 240.
    const sc::Tableau& t4 = dyn::stormer_cowell_tableau( 4 );
    CHECK( t4.stormer[0] == 14.0 / 12.0 );
    CHECK( t4.stormer[1] == -5.0 / 12.0 );
    CHECK( t4.stormer[2] == 4.0 / 12.0 );
    CHECK( t4.stormer[3] == -1.0 / 12.0 );
    CHECK( t4.cowell[0] == 19.0 / 240.0 );
    CHECK( t4.cowell[1] == 204.0 / 240.0 );
    CHECK( t4.cowell[2] == 14.0 / 240.0 );
    CHECK( t4.cowell[3] == 4.0 / 240.0 );
    CHECK( t4.cowell[4] == -1.0 / 240.0 );
}

// ---- helpers --------------------------------------------------------------------------------------------------

// Elliptic test orbit in normalised units (mu = 1): e = 0.3, from pericentre (as spec 0003 test 1).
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

// Least-squares slope of log2( error ) against -log2( h ) for steps halving from one entry to the next.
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

template< int N >
bool bitwise_equal( const Vec< double, N >& a, const Vec< double, N >& b )
{
    for ( Eigen::Index i = 0; i < N; ++i )
    {
        if ( std::bit_cast< std::uint64_t >( a[i] ) != std::bit_cast< std::uint64_t >( b[i] ) )
        {
            return false;
        }
    }
    return true;
}

// A damped oscillator, r'' = -w^2 r - c r' (c: a velocity-dependent force), from r( 0 ) = 1, r'( 0 ) = -c / 2:
// r( t ) = e^( -c t / 2 ) cos( w' t ) with w' = sqrt( w^2 - c^2 / 4 ).
struct Oscillator
{
    using Error = NoError;
    double w{ 4.0 };
    double c{ 0.1 };

    template< lunorbit::math::Real T, lunorbit::math::Real Dt, TimeScale S >
    lunorbit::Expected< Vec< T, 2 >, Error > operator()(
        const lunorbit::time_frames::Epoch< S >& /*t*/, const Dt& /*dt*/, const Vec< T, 2 >& x ) const noexcept
    {
        Vec< T, 2 > f;
        f[0] = x[1];
        f[1] = -( w * w ) * x[0] - c * x[1];
        return f;
    }

    [[nodiscard]] Vec2d exact( double t ) const
    {
        const double wd = std::sqrt( w * w - 0.25 * c * c );
        const double e = std::exp( -0.5 * c * t );
        return Vec2d{ e * std::cos( wd * t ), e * ( -0.5 * c * std::cos( wd * t ) - wd * std::sin( wd * t ) ) };
    }
};

// The first half of f is not the velocity.
struct NotSecondOrder
{
    using Error = NoError;

    template< lunorbit::math::Real T, lunorbit::math::Real Dt, TimeScale S >
    lunorbit::Expected< Vec< T, 2 >, Error > operator()(
        const lunorbit::time_frames::Epoch< S >& /*t*/, const Dt& /*dt*/, const Vec< T, 2 >& x ) const noexcept
    {
        return Vec< T, 2 >{ 2.0 * x[1], -x[0] };
    }
};

// A tight start: the start's error stays below the multistep errors measured.
constexpr lunorbit::dynamics::Dop853Settings tight_start{ .rtol = 1e-15, .atol = 1e-15 };

} // namespace

// ---- convergence (test 2) -------------------------------------------------------------------------------------

namespace
{

// Errors at the end and of the dense output half a step before it, for steps h0 / 2^i over [0, 16 s] (or `span`).
template< std::size_t P, class F, int N >
void convergence(
    const F& f, const Vec< double, N >& x0, int k, double h0, std::array< double, P >& err,
    std::array< double, P >& dense, const auto& exact, std::int64_t span = 16 )
{
    const Tdb t0{};
    const Tdb t1 = t0 + Duration::from_seconds( span );
    for ( std::size_t i = 0; i < P; ++i )
    {
        const double h = h0 / static_cast< double >( 1U << i );
        const StormerCowellSettings s{ .step = h, .order = k, .start = tight_start };
        const auto traj = dyn::propagate_stormer_cowell( f, s, t0, x0, t1 );
        REQUIRE( traj );
        REQUIRE( traj->tail.empty() );
        err[i] = ( traj->x_end - exact( ( t1 - t0 ).to_seconds() ) ).template head< N / 2 >().norm();
        const Tdb mid = traj->grid + traj->step * static_cast< std::int32_t >( traj->step_count() - 1 ) +
                        lunorbit::dynamics::quantised_step( 0.5 * h ).duration;
        dense[i] = ( traj->state( mid ).value() - exact( ( mid - t0 ).to_seconds() ) ).template head< N / 2 >().norm();
    }
}

} // namespace

TEST_CASE(
    "Stormer-Cowell convergence: global order k + 1 for the state and the dense output (spec 0013 test 2)",
    "[stormer_cowell]" )
{
    // The damped oscillator (a velocity-dependent force), k = 4 and 6, in the asymptotic range above round-off.
    const Oscillator osc{};
    const auto osc_exact = [&]( double t ) { return osc.exact( t ); };
    for ( const int k : { 4, 6 } )
    {
        std::array< double, 3 > err{};
        std::array< double, 3 > dense{};
        convergence( osc, osc.exact( 0.0 ), k, k == 4 ? 1.0 / 128.0 : 1.0 / 64.0, err, dense, osc_exact );
        const double p = observed_order( err );
        const double pd = observed_order( dense );
        INFO(
            "oscillator, k = " << k << ": errors " << err[0] << " .. " << err[2] << ", order " << p << "; dense "
                               << dense[0] << " .. " << dense[2] << ", order " << pd );
        CHECK( std::abs( p - ( k + 1 ) ) <= 0.3 );
        CHECK( std::abs( pd - ( k + 1 ) ) <= 0.3 );
    }

    // Kepler, e = 0.3 (spec 0003 test 1), k = 4.
    const Kepler f{};
    const Vec6d x0 = kepler_x0();
    const auto kepler_exact = [&]( double t ) { return kepler_state( x0, 1.0, t ); };
    {
        std::array< double, 4 > err{};
        std::array< double, 4 > dense{};
        convergence( f, x0, 4, 1.0 / 64.0, err, dense, kepler_exact );
        const double p = observed_order( err );
        const double pd = observed_order( dense );
        INFO( "Kepler, k = 4: errors " << err[0] << " .. " << err[3] << ", order " << p << "; dense order " << pd );
        CHECK( std::abs( p - 5.0 ) <= 0.3 );
        CHECK( std::abs( pd - 5.0 ) <= 0.3 );
    }

    // Kepler, e = 0.1, k = 10 over 64 s: the order reaches k + 1 before round-off takes over.
    {
        Vec6d x1 = Vec6d::Zero();
        x1[0] = 0.9;
        x1[4] = std::sqrt( 1.1 / 0.9 );
        const auto exact1 = [&]( double t ) { return kepler_state( x1, 1.0, t ); };
        std::array< double, 2 > err{};
        std::array< double, 2 > dense{};
        convergence( f, x1, 10, 1.0 / 16.0, err, dense, exact1, 64 );
        const double p = observed_order( err );
        INFO( "Kepler, k = 10: errors " << err[0] << ", " << err[1] << ", order " << p );
        CHECK( p >= 10.7 );
    }
}

// ---- round-off (test 3) ---------------------------------------------------------------------------------------

TEST_CASE(
    "Stormer-Cowell round-off: no drift of energy or radius over 10^6 steps (spec 0013 test 3)", "[stormer_cowell]" )
{
    // Circular orbit, mu = r = 1, 256 steps per orbit, k = 12: the truncation error is far below round-off. With
    // the Cowell weights rounded once, the energy drifts linearly to 8e-13 (spec 0013, "Round-off").
    const Kepler f{};
    const Tdb t0{};
    Vec6d x0 = Vec6d::Zero();
    x0[0] = 1.0;
    x0[4] = 1.0;
    const double h = 2.0 * std::acos( -1.0 ) / 256.0;
    const StormerCowellSettings s{ .step = h, .order = 12, .start = tight_start };
    const auto energy = []( const Vec6d& x ) { return 0.5 * x.tail< 3 >().squaredNorm() - 1.0 / x.head< 3 >().norm(); };
    const double e0 = energy( x0 );
    lunorbit::dynamics::Dop853Workspace< double, 6 > ws{};
    const Tdb t_far = t0 + Duration::from_seconds( 10'000'000 );
    StormerCowellState< double, 6, TimeScale::TDB > state{};
    REQUIRE( dyn::stormer_cowell_start( f, s, t0, x0, t_far, 0.0, ws, []( const auto& ) {}, state ).status == ok );
    const sc::Tableau& tableau = dyn::stormer_cowell_tableau( 12 );
    std::array< double, 3 > errors{};
    std::array< double, 3 > radius{};
    std::int64_t n = 0;
    for ( std::size_t i = 0; i < errors.size(); ++i )
    {
        constexpr std::array< std::int64_t, 3 > targets{ 10'000, 100'000, 1'000'000 };
        const std::int64_t target = targets[i];
        for ( ; n < target; ++n )
        {
            REQUIRE( dyn::stormer_cowell_step( f, tableau, state ).status == ok );
        }
        errors[i] = std::abs( energy( state.x ) - e0 );
        radius[i] = std::abs( state.x.head< 3 >().norm() - 1.0 );
    }
    INFO(
        "energy errors after 1e4, 1e5, 1e6 steps: " << errors[0] << ", " << errors[1] << ", " << errors[2]
                                                    << "; radius errors " << radius[0] << ", " << radius[1] << ", "
                                                    << radius[2] );
    // At most sqrt( n ) eps (Brouwer's law) after 10^6 steps.
    CHECK( errors[2] <= std::sqrt( 1e6 ) * eps );
    CHECK( radius[2] <= std::sqrt( 1e6 ) * eps );
}

// ---- the slice model (test 4) ---------------------------------------------------------------------------------

TEST_CASE(
    "Stormer-Cowell on the slice model: within 1 cm of DOP853 over 2 days (spec 0013 test 4)", "[stormer_cowell]" )
{
    const auto& data = slice_data();
    const auto f = data.dynamics( "J2ThirdBody" );
    const Vec6d x0 = lunorbit::dynamics::test::vec6( data.reference["scenarios"][0]["x0_km_kms"] );
    const Tdb t0 = data.t0;
    const Tdb t1 = t0 + Duration::from_days( 2 ) + 7_s; // not on the grid: an end piece
    const auto reference = dyn::propagate( f, dyn::Dop853Settings{ .rtol = 1e-13, .atol = 1e-13 }, t0, x0, t1 );
    REQUIRE( reference );
    const StormerCowellSettings s{ .step = 60.0, .order = 10 };
    const auto traj = dyn::propagate_stormer_cowell( f, s, t0, x0, t1 );
    REQUIRE( traj );
    CHECK( !traj->tail.empty() );
    double worst = 0.0;
    for ( int m = 0; m <= 2 * 24 * 60; m += 7 )
    {
        const Tdb t = t0 + Duration::from_minutes( m );
        worst = std::max( worst, position_error( traj->state( t ).value(), reference->state( t ).value() ) );
    }
    worst = std::max( worst, position_error( traj->x_end, reference->end.x ) );
    INFO(
        "worst difference " << worst * 1e3 << " m; evaluations " << traj->evaluations << " against DOP853's "
                            << reference->end.evaluations << "; largest estimate " << traj->max_estimate );
    CHECK( worst < 1e-5 );
    CHECK( traj->evaluations < reference->end.evaluations / 4 );
}

// ---- the STM (test 5) -----------------------------------------------------------------------------------------

TEST_CASE(
    "Stormer-Cowell STM: the derivative of the discrete map, and DOP853's to the method's accuracy (spec "
    "0013 test 5)",
    "[stormer_cowell]" )
{
    const auto& data = slice_data();
    const auto f = data.dynamics( "J2ThirdBody" );
    const Vec6d x0 = lunorbit::dynamics::test::vec6( data.reference["scenarios"][0]["x0_km_kms"] );
    const Tdb t0 = data.t0;
    const Tdb t1 = t0 + Duration::from_hours( 12 );
    const StormerCowellSettings s{ .step = 60.0, .order = 10 };

    Vec< D6, 6 > xd;
    for ( Eigen::Index i = 0; i < 6; ++i )
    {
        xd[i] = D6::variable( x0[i], static_cast< std::size_t >( i ) );
    }
    const auto traj = dyn::propagate_stormer_cowell( f, s, t0, xd, t1 );
    REQUIRE( traj );
    const auto plain = dyn::propagate_stormer_cowell( f, s, t0, x0, t1 );
    REQUIRE( plain );
    Vec6d values;
    for ( Eigen::Index i = 0; i < 6; ++i )
    {
        values[i] = traj->x_end[i].v;
    }
    CHECK( bitwise_equal( values, plain->x_end ) ); // value parts follow the plain run (rule 1)

    // Central differences of the same discrete map (the same grid and the same start steps for small offsets).
    double worst_fd = 0.0;
    for ( Eigen::Index j = 0; j < 6; ++j )
    {
        const double delta = j < 3 ? 1e-3 : 1e-6; // km, km/s
        Vec6d xp = x0;
        Vec6d xm = x0;
        xp[j] += delta;
        xm[j] -= delta;
        const auto a = dyn::propagate_stormer_cowell( f, s, t0, xp, t1 );
        const auto b = dyn::propagate_stormer_cowell( f, s, t0, xm, t1 );
        REQUIRE( a );
        REQUIRE( b );
        const Vec6d column = ( a->x_end - b->x_end ) / ( 2.0 * delta );
        for ( Eigen::Index i = 0; i < 6; ++i )
        {
            const double scale = ( i < 3 ? 1.0 : 1e-3 ) / ( j < 3 ? 1.0 : 1e-3 ); // km per km, km/s per km/s
            worst_fd =
                std::max( worst_fd, std::abs( traj->x_end[i].d[static_cast< std::size_t >( j )] - column[i] ) / scale );
        }
    }

    // DOP853's co-propagated STM at a tight tolerance.
    const auto reference = dyn::propagate( f, dyn::Dop853Settings{ .rtol = 1e-13, .atol = 1e-13 }, t0, xd, t1 );
    REQUIRE( reference );
    double worst_ref = 0.0;
    for ( Eigen::Index i = 0; i < 6; ++i )
    {
        for ( std::size_t j = 0; j < 6; ++j )
        {
            const double scale = ( i < 3 ? 1.0 : 1e-3 ) / ( j < 3 ? 1.0 : 1e-3 );
            worst_ref = std::max( worst_ref, std::abs( traj->x_end[i].d[j] - reference->end.x[i].d[j] ) / scale );
        }
    }
    INFO( "STM against central differences " << worst_fd << ", against DOP853 " << worst_ref );
    CHECK( worst_fd < 1e-6 );
    CHECK( worst_ref < 1e-6 );
}

// ---- epochs, trajectories, restarts, errors (test 6) ----------------------------------------------------------

TEST_CASE(
    "Stormer-Cowell: exact grid epochs, stored dense output, restart, backward (spec 0013 test 6)", "[stormer_cowell]" )
{
    const Kepler f{};
    const Tdb t0 = Tdb{} + 1000_s;
    const Vec6d x0 = kepler_x0();
    const Tdb t1 = t0 + 20_s + 0.01_s;
    const double h = 1.0 / 16.0 + 1.0 / 262'144.0; // a multiple of 2^-18 s that is not dyadic in seconds
    const StormerCowellSettings s{ .step = h, .order = 8 };
    const sc::Tableau& tableau = dyn::stormer_cowell_tableau( 8 );

    // The step-by-step run with its segments, and the stored trajectory.
    lunorbit::dynamics::Dop853Workspace< double, 6 > ws{};
    std::vector< lunorbit::dynamics::Dop853Segment< double, 6, TimeScale::TDB > > head;
    StormerCowellState< double, 6, TimeScale::TDB > started{};
    REQUIRE(
        dyn::stormer_cowell_start(
            f, s, t0, x0, t1, 0.0, ws, [&]( const auto& seg ) { head.push_back( seg ); }, started )
            .status == ok );
    const Duration step = lunorbit::dynamics::quantised_step( h ).duration;
    CHECK( started.t == t0 + step * 7 );
    CHECK( head.back().end() == started.t );
    std::vector< StormerCowellSegment< double, 6, TimeScale::TDB > > segments;
    auto end = started;
    REQUIRE(
        dyn::stormer_cowell_integrate(
            f, tableau, s, t1, end,
            [&]( const StormerCowellSegment< double, 6, TimeScale::TDB >& seg ) { segments.push_back( seg ); } )
            .status == ok );
    CHECK( end.t == t0 + step * static_cast< std::int32_t >( 7 + segments.size() ) );
    CHECK( !( t1 < end.t ) );
    CHECK( t1 < end.t + step );
    for ( std::size_t n = 0; n < segments.size(); ++n )
    {
        CHECK( segments[n].t == started.t + step * static_cast< std::int32_t >( n ) );
    }

    const auto traj = dyn::propagate_stormer_cowell( f, s, t0, x0, t1 );
    REQUIRE( traj );
    REQUIRE( traj->step_count() == segments.size() );
    CHECK( bitwise_equal( traj->x.back(), end.x ) );
    CHECK( traj->evaluations > end.evaluations );
    for ( const std::size_t n : { std::size_t{ 0 }, segments.size() / 2, segments.size() - 1 } )
    {
        const auto stored = traj->segment( n );
        for ( const double theta : { 0.0, 0.3, 0.75 } )
        {
            CHECK( bitwise_equal(
                dyn::dense_state( tableau, stored, theta ), dyn::dense_state( tableau, segments[n], theta ) ) );
        }
        // At a grid epoch, the stored state is the step's result.
        CHECK( bitwise_equal( traj->state( segments[n].t ).value(), segments[n].x0 ) );
    }
    CHECK( bitwise_equal( traj->state( t0 ).value(), x0 ) );
    CHECK( bitwise_equal( traj->state( t1 ).value(), traj->x_end ) );
    CHECK( !traj->state( t0 - 1_s ) );
    CHECK( !traj->state( t1 + 1_s ) );
    // Continuity at the grid epochs: the dense output at theta = 1 ends at the next step's start.
    const auto& mid = segments[segments.size() / 2];
    CHECK( position_error( dyn::dense_state( tableau, mid, 1.0 ), mid.x1 ) < 1e-14 );

    // Restart from a copy of a state: bitwise the same steps.
    auto a = started;
    for ( int i = 0; i < 20; ++i )
    {
        REQUIRE( dyn::stormer_cowell_step( f, tableau, a ).status == ok );
    }
    const auto saved = a;
    for ( int i = 0; i < 20; ++i )
    {
        REQUIRE( dyn::stormer_cowell_step( f, tableau, a ).status == ok );
    }
    auto b = saved;
    for ( int i = 0; i < 20; ++i )
    {
        REQUIRE( dyn::stormer_cowell_step( f, tableau, b ).status == ok );
    }
    CHECK( bitwise_equal( a.x, b.x ) );
    CHECK( bitwise_equal( a.x_carry, b.x_carry ) );
    CHECK( a.t == b.t );

    // Backward from the exact state at t1: errors of the size of the forward run's.
    const Vec6d x1 = kepler_state( x0, 1.0, ( t1 - t0 ).to_seconds() );
    const double forward = position_error( traj->x_end, x1 );
    const auto back = dyn::propagate_stormer_cowell( f, s, t1, x1, t0 );
    REQUIRE( back );
    CHECK( back->h < 0.0 );
    CHECK( !back->tail.empty() );
    const double backward = position_error( back->x_end, x0 );
    const double backward_mid = position_error( back->state( t0 + 10_s ).value(), kepler_state( x0, 1.0, 10.0 ) );
    INFO( "forward error " << forward << ", backward " << backward << ", backward at t0 + 10 s " << backward_mid );
    CHECK( backward < 3.0 * forward );
    CHECK( backward_mid < 3.0 * forward );
}

TEST_CASE( "Stormer-Cowell: short arcs, arcs on the grid, settings and dynamics errors", "[stormer_cowell]" )
{
    const Kepler f{};
    const Tdb t0{};
    const Vec6d x0 = kepler_x0();

    // Shorter than the start: DOP853 alone.
    const auto short_arc =
        dyn::propagate_stormer_cowell( f, StormerCowellSettings{ .step = 0.125, .order = 10 }, t0, x0, t0 + 1_s );
    REQUIRE( short_arc );
    CHECK( short_arc->step_count() == 0 );
    CHECK( short_arc->x.empty() );
    CHECK( position_error( short_arc->x_end, kepler_state( x0, 1.0, 1.0 ) ) < 1e-12 );
    CHECK( position_error( short_arc->state( t0 + 0.5_s ).value(), kepler_state( x0, 1.0, 0.5 ) ) < 1e-12 );

    // An end on the grid: no end piece.
    const auto on_grid =
        dyn::propagate_stormer_cowell( f, StormerCowellSettings{ .step = 0.0625, .order = 8 }, t0, x0, t0 + 5_s );
    REQUIRE( on_grid );
    CHECK( on_grid->tail.empty() );
    CHECK( on_grid->step_count() == 80 - 7 );

    // The stability guard (spec 0013, "The step"): at pericentre sqrt( |a| / |r| ) = 0.7^-1.5, so order 12 at 1/16 s
    // has h w = 0.107, above 0.85 * 0.064; without the guard it starts.
    const auto too_long =
        dyn::propagate_stormer_cowell( f, StormerCowellSettings{ .step = 0.0625, .order = 12 }, t0, x0, t0 + 5_s );
    REQUIRE( !too_long );
    CHECK( too_long.error().message == describe( dyn::IntegrationStatus::StepTooLong ) );
    CHECK(
        dyn::propagate_stormer_cowell(
            f, StormerCowellSettings{ .step = 0.0625, .order = 12, .stability_margin = 0.0 }, t0, x0, t0 + 5_s ) );
    CHECK(
        dyn::propagate_stormer_cowell( f, StormerCowellSettings{ .step = 0.03125, .order = 12 }, t0, x0, t0 + 5_s ) );

    // The divergence check: without the guard the same run diverges over 20 orbits, and stops once the largest
    // estimate times the steps of the arc exceeds 1 (state units); with no limit it runs to the end.
    const StormerCowellSettings unguarded{ .step = 0.0625, .order = 12, .stability_margin = 0.0 };
    const auto diverging = dyn::propagate_stormer_cowell( f, unguarded, t0, x0, t0 + 120_s );
    REQUIRE( !diverging );
    CHECK( diverging.error().message == describe( dyn::IntegrationStatus::StepTooLong ) );
    auto unchecked_settings = unguarded;
    unchecked_settings.max_predicted_error = 0.0;
    const auto unchecked = dyn::propagate_stormer_cowell( f, unchecked_settings, t0, x0, t0 + 120_s );
    REQUIRE( unchecked );
    CHECK( !( position_error( unchecked->x_end, kepler_state( x0, 1.0, 120.0 ) ) < 1.0 ) );
    // A stable run predicts a small error.
    const auto stable =
        dyn::propagate_stormer_cowell( f, StormerCowellSettings{ .step = 0.03125, .order = 10 }, t0, x0, t0 + 120_s );
    REQUIRE( stable );
    CHECK( stable->predicted_error() == stable->max_estimate * static_cast< double >( stable->steps ) );
    CHECK( stable->predicted_error() < 1e-6 );

    // Invalid settings.
    for ( const StormerCowellSettings& bad :
          { StormerCowellSettings{ .step = 0.0 }, StormerCowellSettings{ .step = -1.0 },
            StormerCowellSettings{ .step = 1.0, .order = 3 }, StormerCowellSettings{ .step = 1.0, .order = 15 },
            StormerCowellSettings{ .step = 1.0, .max_steps = 0 },
            StormerCowellSettings{ .step = 1.0, .start = { .rtol = 0.0 } },
            StormerCowellSettings{ .step = 1.0, .stability_margin = -1.0 } } )
    {
        CHECK( !dyn::is_valid( bad ) );
        CHECK( !dyn::propagate_stormer_cowell( f, bad, t0, x0, t0 + 5_s ) );
    }
    lunorbit::dynamics::Dop853Workspace< double, 6 > ws{};
    const auto none = []( const auto& ) {};
    StormerCowellState< double, 6, TimeScale::TDB > state{};
    // The start does not fit into the arc.
    CHECK(
        dyn::stormer_cowell_start(
            f, StormerCowellSettings{ .step = 1.0, .order = 10 }, t0, x0, t0 + 5_s, 0.0, ws, none, state )
            .status == dyn::IntegrationStatus::InvalidSettings );
    // A step below the quantum.
    CHECK(
        dyn::stormer_cowell_start(
            f, StormerCowellSettings{ .step = 1e-7, .order = 10 }, t0, x0, t0 + 5_s, 0.0, ws, none, state )
            .status == dyn::IntegrationStatus::StepSizeUnderflow );
    // Not second order.
    lunorbit::dynamics::Dop853Workspace< double, 2 > ws2{};
    StormerCowellState< double, 2, TimeScale::TDB > state2{};
    CHECK(
        dyn::stormer_cowell_start(
            NotSecondOrder{}, StormerCowellSettings{ .step = 0.125, .order = 6 }, t0, Vec2d{ 1.0, 0.5 }, t0 + 5_s, 0.0,
            ws2, none, state2 )
            .status == dyn::IntegrationStatus::NotSecondOrder );
    // A tableau of another order: an error, and the state unchanged.
    REQUIRE(
        dyn::stormer_cowell_start(
            f, StormerCowellSettings{ .step = 0.125, .order = 6 }, t0, x0, t0 + 5_s, 0.0, ws, none, state )
            .status == ok );
    const auto before = state;
    CHECK(
        dyn::stormer_cowell_step( f, dyn::stormer_cowell_tableau( 8 ), state ).status ==
        dyn::IntegrationStatus::InvalidSettings );
    CHECK( bitwise_equal( state.x, before.x ) );
    CHECK( state.t == before.t );
    // Too many steps.
    const auto capped = dyn::propagate_stormer_cowell(
        f, StormerCowellSettings{ .step = 0.125, .order = 6, .max_steps = 10 }, t0, x0, t0 + 5_s );
    REQUIRE( !capped );
    CHECK( capped.error().component == "dynamics.stormer_cowell" );
    CHECK( capped.error().message == describe( dyn::IntegrationStatus::TooManySteps ) );
}

} // namespace lunorbit_unity_id
