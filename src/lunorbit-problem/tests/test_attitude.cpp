// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Spec 0029: the attitude along a low-thrust transfer, increment 1 (option 1, one design point's revolution): the
// limits not reached at a large beta angle, reached at a small one, and the problem's partials.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <format>
#include <limits>
#include <numbers>
#include <print>
#include <string>

#include <Eigen/Core>
#include <Eigen/Geometry>
#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/averaged.hpp"
#include "lunorbit/dynamics/equinoctial.hpp"
#include "lunorbit/dynamics/low_precision_bodies.hpp"
#include "lunorbit/problem/host/attitude.hpp"
#include "lunorbit/problem/host/collocation.hpp"

namespace lunorbit_unity_id
{

namespace
{

namespace pr = lunorbit::problem;

constexpr double mu = 398600.4415;
constexpr double pi = std::numbers::pi;
constexpr double deg = pi / 180.0;
constexpr double radius = 6378.137;

// A design point of a LEO raise: a circle at 500 km, 53 deg, the node at 30 deg, the law tangential (lambda of ln p
// alone), the thrust on throughout; the Sun beta off the orbit's plane, along the node's line in it.
pr::AttitudeSetup raise_point( double beta, std::size_t intervals = 32 )
{
    pr::AttitudeSetup s{ .model = { .mu = mu, .radius = radius, .thrust = 1.5e-5, .exhaust = 9.80665e-3 * 1500.0 },
                         .intervals = intervals };
    const double t = std::tan( 26.5 * deg );
    const double node = 30.0 * deg;
    s.x << radius + 500.0, 0.0, 0.0, t * std::cos( node ), t * std::sin( node ), 150.0;
    s.lambda << 1.0, 0.0, 0.0, 0.0, 0.0;
    const lunorbit::Vec3d line{ std::cos( node ), std::sin( node ), 0.0 };
    const lunorbit::Vec3d normal{ std::sin( 53.0 * deg ) * std::sin( node ), -std::sin( 53.0 * deg ) * std::cos( node ),
                                  std::cos( 53.0 * deg ) };
    s.sun = std::cos( beta ) * line + std::sin( beta ) * normal;
    return s;
}

pr::AttitudeResult solved( const pr::AttitudeSetup& s, const char* label )
{
    const auto clock = std::chrono::steady_clock::now();
    auto r = pr::attitude_over_revolution( s );
    const double seconds = std::chrono::duration< double >( std::chrono::steady_clock::now() - clock ).count();
    INFO( ( r ? std::string{} : r.error().message ) );
    REQUIRE( r );
    double rate = 0.0;
    double acceleration = 0.0;
    for ( std::size_t k = 0; k < r->rates.size(); ++k )
    {
        rate = std::max( rate, r->rates[k].cwiseAbs().maxCoeff() );
        acceleration = std::max( acceleration, r->accelerations[k].cwiseAbs().maxCoeff() );
    }
    std::println(
        "{}: {} unknowns, {} iterations, {:.3f} s, stop {}; power {:.6f} (the first guess's {:.6f}); the yaw steering "
        "asks {:.3f} deg/s and {:.4f} deg/s^2; flown at most {:.3f} deg/s and {:.4f} deg/s^2; +Z within {:.2e} rad of "
        "the law",
        label, r->sqp.z.size(), r->sqp.iterations, seconds, lunorbit::problem::stop_name( r->sqp.stop ), r->power,
        r->guess_power, r->guess_rate / deg, r->guess_acceleration / deg, rate / deg, acceleration / deg, r->pointing );
    return std::move( *r );
}

} // namespace

TEST_CASE(
    "The attitude over a revolution: a large and a small beta angle (spec 0029 tests 1, 2)", "[problem][attitude]" )
{
    // 1: the Sun 60 deg off the plane: yaw steering stays slow, the array always on the Sun.
    const auto large = solved( raise_point( 60.0 * deg ), "1: beta 60 deg" );
    CHECK( large.sqp.converged );
    CHECK( large.power > 1.0 - 1e-6 );
    CHECK( large.mesh_pointing < 1e-6 );
    CHECK(
        large.pointing <
        1.5 * lunorbit::dynamics::mesh_cone( large.accelerations.size() / 2 ) ); // (30): the midpoints within the cone
    // 2: the Sun 2 deg off the plane: the turn at the thrust's closest pass to the Sun asks more than the limits (at 64
    // intervals, the first mesh that resolves the turn: at 32 the points are 89 s apart, the turn about 30 s long).
    const auto small = solved( raise_point( 2.0 * deg, 64 ), "2: beta 2 deg" );
    CHECK( small.sqp.converged );
    CHECK( small.guess_rate > pr::AttitudeLimits{}.rate );
    CHECK( small.power < 1.0 );
    CHECK( small.power > small.guess_power );
    CHECK( small.mesh_pointing < 1e-6 );
    CHECK(
        small.pointing <
        1.5 * lunorbit::dynamics::mesh_cone( small.accelerations.size() / 2 ) ); // (30): the midpoints within the cone
}

TEST_CASE(
    "The attitude's accelerations are its rates' slopes, without a sawtooth (spec 0029 test 16)",
    "[problem][attitude]" )
{
    // Test 2's point (a circle: dt / dF constant, so Simpson's rule on a linear acceleration is the trapezoid's): over
    // every interval the rates change by the mean of its two mesh points' accelerations times its time (29); a
    // midpoint's acceleration is that mean; and no axis's acceleration changes sign more than once in four points (the
    // transcription before revision 10 changed it at nearly every point).
    const std::size_t intervals = 64;
    const auto r = solved( raise_point( 2.0 * deg, intervals ), "16: beta 2 deg" );
    REQUIRE( r.sqp.converged );
    REQUIRE( r.accelerations.size() == 2 * intervals );
    double slope = 0.0;
    double mean = 0.0;
    for ( std::size_t i = 0; i + 1 < intervals; ++i ) // the last interval ends at the wrapped start
    {
        const std::size_t a = 2 * i;
        const lunorbit::Vec3d mid = 0.5 * ( r.accelerations[a] + r.accelerations[a + 2] );
        const lunorbit::Vec3d change = r.rates[a + 2] - r.rates[a];
        slope = std::max( slope, ( change - mid * ( r.times[a + 2] - r.times[a] ) ).cwiseAbs().maxCoeff() );
        mean = std::max( mean, ( r.accelerations[a + 1] - mid ).cwiseAbs().maxCoeff() );
    }
    std::size_t changes = 0;
    for ( int c = 0; c < 3; ++c )
    {
        std::size_t axis = 0;
        double last = 0.0;
        for ( const auto& alpha : r.accelerations )
        {
            if ( std::fabs( alpha[c] ) > 1e-12 * pr::AttitudeLimits{}.acceleration )
            {
                if ( last * alpha[c] < 0.0 )
                {
                    ++axis;
                }
                last = alpha[c];
            }
        }
        changes = std::max( changes, axis );
    }
    std::println(
        "16: the rates' change against the accelerations' mean within {:.1e} rad/s, the midpoints' accelerations "
        "within {:.1e} rad/s^2 of the mean; at most {} sign changes of an axis's acceleration over {} points; +Z "
        "within {:.1e} rad of the law at the mesh points, {:.1e} at all",
        slope, mean, changes, r.accelerations.size(), r.mesh_pointing, r.pointing );
    CHECK( slope < 1e-9 );
    CHECK( mean < 1e-15 );
    CHECK( changes <= intervals / 2 );
    CHECK( r.mesh_pointing < 1e-6 );
    CHECK( r.pointing < 1.5 * lunorbit::dynamics::mesh_cone( intervals ) );
}

namespace
{

// Spec 0028 test 23's GTO to GEO (250 x 35786 km, 6 deg, the perigee at 178 deg; 1000 kg, 300 mN, 1600 s; the thrust on
// throughout), solved at 72 intervals.
pr::CollocationResult gto_to_geo()
{
    const double rp = radius + 250.0;
    const double ra = radius + 35786.0;
    const double a = 0.5 * ( rp + ra );
    const double e = ( ra - rp ) / ( ra + rp );
    pr::TransferSetup s{ .model = { .mu = mu,
                                    .j2 = 1.0826359e-3,
                                    .radius = radius,
                                    .thrust = 3e-4,
                                    .exhaust = 9.80665e-3 * 1600.0,
                                    .samples = 64 },
                         .target = { .a = 42164.137, .i = 0.0 },
                         .nodes = 10 };
    const double half = std::tan( 3.0 * deg );
    const double perigee = 178.0 * deg; // the node at 0
    s.x0 << a * ( 1.0 - e * e ), e * std::cos( perigee ), e * std::sin( perigee ), half, 0.0, 1000.0;
    auto r = pr::collocated_transfer( pr::CollocationSetup{ .transfer = s, .intervals = 72, .threads = 8 } );
    REQUIRE( r );
    REQUIRE( r->sqp.converged );
    return std::move( *r );
}

// The design's costates at its point k of 2 N + 1: linear between the law's nodes (spec 0028 (20)).
lunorbit::dynamics::Costates< double > costates_at( const pr::CollocationResult& r, std::size_t k )
{
    const double s = static_cast< double >( k ) / static_cast< double >( r.states.size() - 1 );
    const auto nodes = static_cast< double >( r.nodes.size() - 1 );
    const auto j = std::min( static_cast< std::size_t >( s * nodes ), r.nodes.size() - 2 );
    const double theta = s * nodes - static_cast< double >( j );
    return ( 1.0 - theta ) * r.nodes[j] + theta * r.nodes[j + 1];
}

} // namespace

TEST_CASE( "The attitude along GTO to GEO (spec 0029 test 4)", "[problem][attitude][gto][regression]" )
{
    // The transfer starting 2027-01-01 00:00 TDB, the Sun by the low-precision series at each point's date (the
    // transfer's frame taken as EME2000's); each point's revolution at 128 intervals, its 256 points the average's
    // samples (11).
    const auto transfer = gto_to_geo();
    const double epoch = 9861.5 * 86400.0; // 2027-01-01 00:00 TDB [s past J2000.0]
    const std::size_t last = transfer.states.size() - 1;
    std::println( "4: GTO to GEO, {:.3f} days, {} points", transfer.outcome.duration / 86400.0, last + 1 );
    for ( const std::size_t k : { std::size_t{ 0 }, last / 8, last / 4, last / 2, 3 * last / 4, last } )
    {
        const double share = static_cast< double >( k ) / static_cast< double >( last );
        const double t = share * transfer.outcome.duration;
        pr::AttitudeSetup s{ .model = { .mu = mu, .radius = radius, .thrust = 3e-4, .exhaust = 9.80665e-3 * 1600.0 },
                             .x = transfer.states[k],
                             .lambda = costates_at( transfer, k ),
                             .sun = lunorbit::Vec3d{ lunorbit::dynamics::low_precision_sun(
                                 ( epoch + t ) / ( 86400.0 * 36525.0 ) ) },
                             .intervals = 128 };
        const auto& x = transfer.states[k];
        const double e = std::hypot( x[1], x[2] );
        const double a = x[0] / ( 1.0 - e * e );
        const auto label = std::format(
            "4: point {} (day {:.1f}): a {:.0f} km, e {:.4f}, perigee {:.0f} km", k, t / 86400.0, a, e,
            a * ( 1.0 - e ) - radius );
        const auto r = solved( s, label.c_str() );
        CHECK( r.sqp.converged );
        CHECK( r.mesh_pointing < 1e-6 );
        CHECK(
            r.pointing <
            1.5 * lunorbit::dynamics::mesh_cone( r.accelerations.size() / 2 ) ); // (30): the midpoints within the cone
        CHECK( r.power > 0.99 );
        // A slow body (a large GEO spacecraft): 0.1 deg/s and 2e-4 deg/s^2, below what the perigee's pass asks.
        s.limits = pr::AttitudeLimits{ .rate = 0.1 * deg, .acceleration = 2e-4 * deg };
        const auto slow = pr::attitude_over_revolution( s );
        REQUIRE( slow );
        CHECK( slow->sqp.converged );
        CHECK( slow->mesh_pointing < 1e-6 );
        CHECK(
            slow->pointing < 1.5 * lunorbit::dynamics::mesh_cone(
                                       slow->accelerations.size() / 2 ) ); // (30): the midpoints within the cone
        std::println(
            "{}, slow: {} iterations, stop {}; power {:.6f}; +Z within {:.2e} rad of the law", label,
            slow->sqp.iterations, pr::stop_name( slow->sqp.stop ), slow->power, slow->pointing );
    }
}

TEST_CASE( "The attitude problem's partials (spec 0029 test 3)", "[problem][attitude]" )
{
    const auto start = pr::attitude_problem( raise_point( 2.0 * deg, 8 ) );
    REQUIRE( start );
    const auto& p = start->problem;
    Eigen::VectorXd z = start->z;
    // Away from the first guess's exact values, so that every term is exercised.
    for ( Eigen::Index k = 0; k < z.size(); ++k )
    {
        z[k] += 1e-3 * std::sin( 1.7 * static_cast< double >( k ) );
    }
    const auto e = p.derivatives( z );
    REQUIRE( e );
    const Eigen::MatrixXd j = Eigen::MatrixXd( e->jacobian );
    const auto step = [&]( Eigen::Index k ) { return 1e-6 * std::max( 1.0, std::fabs( z[k] ) ); };
    double worst_j = 0.0;
    for ( Eigen::Index k = 0; k < z.size(); ++k )
    {
        Eigen::VectorXd plus = z;
        Eigen::VectorXd minus = z;
        plus[k] += step( k );
        minus[k] -= step( k );
        const Eigen::VectorXd column = ( *p.values( plus ) - *p.values( minus ) ) / ( 2.0 * step( k ) );
        for ( Eigen::Index i = 0; i < j.rows(); ++i )
        {
            const double size = std::max( j.row( i ).cwiseAbs().maxCoeff(), 1e-12 );
            worst_j = std::max( worst_j, std::fabs( column[i] - j( i, k ) ) / size );
        }
    }
    Eigen::VectorXd y( static_cast< Eigen::Index >( p.constraints.size() ) );
    for ( Eigen::Index i = 0; i < y.size(); ++i )
    {
        y[i] = std::cos( 0.9 * static_cast< double >( i ) );
    }
    const double sigma = 0.7;
    const auto w = p.hessian( z, sigma, y );
    REQUIRE( w );
    const Eigen::MatrixXd lower = Eigen::MatrixXd( *w );
    const Eigen::MatrixXd full = Eigen::MatrixXd( lower.selfadjointView< Eigen::Lower >() );
    double worst_w = 0.0;
    for ( Eigen::Index k = 0; k < z.size(); ++k )
    {
        Eigen::VectorXd plus = z;
        Eigen::VectorXd minus = z;
        plus[k] += step( k );
        minus[k] -= step( k );
        const auto ep = p.derivatives( plus );
        const auto em = p.derivatives( minus );
        const Eigen::VectorXd gradient_plus = sigma * p.objective( plus )->gradient + ep->jacobian.transpose() * y;
        const Eigen::VectorXd gradient_minus = sigma * p.objective( minus )->gradient + em->jacobian.transpose() * y;
        const Eigen::VectorXd column = ( gradient_plus - gradient_minus ) / ( 2.0 * step( k ) );
        worst_w = std::max( worst_w, ( column - full.col( k ) ).cwiseAbs().maxCoeff() );
    }
    worst_w /= full.cwiseAbs().maxCoeff();
    std::println( "3: the attitude's partials: the Jacobian within {:.1e}, the Hessian {:.1e}", worst_j, worst_w );
    CHECK( worst_j < 1e-6 );
    CHECK( worst_w < 1e-6 );
}

TEST_CASE( "The attitude over a revolution with coasts (spec 0029 test 8)", "[problem][attitude][coasts][regression]" )
{
    // The GTO's first design point with the thrust on for 0.8 of each revolution (arcs about the nodes, the coasts at
    // the antinodes), a slow body, and the Sun 2 deg off the law's direction at the middle of a coast: held on the law
    // there, the array's turn about the thrust would flip faster than the body can.
    const auto transfer = gto_to_geo();
    pr::AttitudeSetup s{ .model = { .mu = mu, .radius = radius, .thrust = 3e-4, .exhaust = 9.80665e-3 * 1600.0 },
                         .x = transfer.states[0],
                         .lambda = costates_at( transfer, 0 ),
                         .fraction = 0.8,
                         .sun = lunorbit::Vec3d{ 1.0, 0.0, 0.0 },
                         .intervals = 64,
                         .limits = { .rate = 0.1 * deg, .acceleration = 2e-4 * deg } };
    {
        const auto first = pr::attitude_problem( s );
        REQUIRE( first );
        // The middle of the first coast that begins after the start: its points' w below 1e-6.
        const auto& points = first->data->points;
        std::size_t begin = 1;
        while ( begin < points.size() && ( points[begin].w >= 1e-6 || points[begin - 1].w < 1e-6 ) )
        {
            ++begin;
        }
        std::size_t end = begin;
        while ( end < points.size() && points[end].w < 1e-6 )
        {
            ++end;
        }
        REQUIRE( end < points.size() );
        REQUIRE( end - begin >= 8 );
        const auto& middle = points[( begin + end ) / 2];
        s.sun = ( middle.t + std::tan( 2.0 * deg ) * middle.u1 ).normalized();
        std::println( "8: a coast over the points {} to {} of {}", begin, end - 1, points.size() );
    }
    const auto free = solved( s, "8: GTO, a fraction 0.8, +Z free on the coasts" );
    CHECK( free.sqp.converged );
    // +Z on the law wherever the engine is on (w >= 1 / 2), free on the coasts.
    CHECK( free.mesh_pointing < 1e-4 );
    CHECK(
        free.pointing <
        1.5 * lunorbit::dynamics::mesh_cone( free.accelerations.size() / 2 ) ); // (30): the midpoints within the cone
    CHECK( free.coast_pointing > 1e-2 );
    std::size_t thrusting = 0;
    for ( const double w : free.weights )
    {
        thrusting += w >= lunorbit::dynamics::thrusting ? 1 : 0;
    }
    // Against +Z held on the law throughout (the same point with the thrust on throughout: (6)'s rows).
    pr::AttitudeSetup held = s;
    held.fraction = 1.0;
    const auto pinned = solved( held, "8: the same, +Z on the law throughout" );
    CHECK( pinned.mesh_pointing < 1e-6 );
    CHECK(
        pinned.pointing <
        1.5 * lunorbit::dynamics::mesh_cone( pinned.accelerations.size() / 2 ) ); // (30): the midpoints within the cone
    // The freedom is the larger feasible set: the objective (the power lost and the slewing) no larger.
    CHECK( free.sqp.f <= pinned.sqp.f + 1e-9 );
    std::println(
        "8: {} of {} points thrusting; on the coasts +Z up to {:.3f} rad ({:.1f} deg) from the law; the power {:.6f} "
        "against {:.6f} held on the law",
        thrusting, free.weights.size(), free.coast_pointing, free.coast_pointing / deg, free.power, pinned.power );
}

TEST_CASE(
    "The attitude over a revolution with the zone about the Sun's line (spec 0029 test 14)",
    "[problem][attitude][zone][regression]" )
{
    // A circle at 500 km under the tangential law, the Sun 2 deg off its plane at 2027-01-01 (the low-precision
    // series): yaw steering turns fast where the thrust passes the Sun's line (test 2). With the engine off within 10
    // deg of the Sun's line (spec 0028 (85), 1024 points a revolution): +Z on the law wherever it thrusts, free in the
    // zone's middle (27), (28); the power at least the answer's with +Z held throughout.
    pr::AttitudeSetup s{
        .model = { .mu = mu, .radius = radius, .thrust = 1.5e-5, .exhaust = 9.80665e-3 * 1500.0, .samples = 1024 },
        .intervals = 64,
        .sun_at_epoch = true
    };
    s.model.bodies.epoch = 9861.5 * 86400.0; // 2027-01-01 00:00 TDB [s past J2000.0]
    const lunorbit::Vec3d sun =
        lunorbit::dynamics::low_precision_sun( s.model.bodies.epoch / ( 86400.0 * 36525.0 ) ).normalized();
    const lunorbit::Vec3d across = sun.cross( lunorbit::Vec3d::UnitZ() ).cross( sun ).normalized();
    const lunorbit::Vec3d normal = std::cos( 2.0 * deg ) * across + std::sin( 2.0 * deg ) * sun;
    const double inclination = std::acos( normal[2] );
    const double node = std::atan2( normal[0], -normal[1] );
    const double t = std::tan( 0.5 * inclination );
    s.x << radius + 500.0, 0.0, 0.0, t * std::cos( node ), t * std::sin( node ), 150.0;
    s.lambda << 1.0, 0.0, 0.0, 0.0, 0.0;
    const auto held = solved( s, "14: +Z held throughout" );
    CHECK( held.coast_pointing == 0.0 );
    s.model.sun_exclusion = 10.0 * deg;
    const auto zoned = solved( s, "14: the zone 10 deg" );
    CHECK( zoned.sqp.converged );
    CHECK( zoned.mesh_pointing < 1e-4 );
    CHECK(
        zoned.pointing <
        1.5 * lunorbit::dynamics::mesh_cone( zoned.accelerations.size() / 2 ) ); // (30): the midpoints within the cone
    const auto off =
        std::ranges::count_if( zoned.weights, []( double w ) { return w < lunorbit::dynamics::thrusting; } );
    CHECK( off >= 4 );
    CHECK( zoned.sqp.f <= held.sqp.f + 1e-9 );
    std::println(
        "14: {} of {} points off in the zone; +Z up to {:.3f} rad ({:.1f} deg) from the law there; the power {:.6f} "
        "against {:.6f} held",
        off, zoned.weights.size(), zoned.coast_pointing, zoned.coast_pointing / deg, zoned.power, held.power );
}

namespace
{

// A GTO to GEO design's point with coasts and a body that could turn far faster than the revolution asks: test 4's
// design (300 mN, the thrust on throughout) at its point 48 of 145 (day 26.4: a 32 487 km, e 0.60), flown with the
// thrust on for 0.8 of the revolution, the Sun along x, the body 0.1 deg/s and 0.01 deg/s^2.
pr::AttitudeSetup agile_point()
{
    pr::AttitudeSetup s{ .model = { .mu = mu, .radius = radius, .thrust = 3e-4, .exhaust = 9.80665e-3 * 1600.0 },
                         .fraction = 0.8,
                         .sun = lunorbit::Vec3d{ 1.0, 0.0, 0.0 },
                         .intervals = 64,
                         .limits = { .rate = 0.1 * deg, .acceleration = 0.01 * deg } };
    s.x << 20833.719272774255, -0.5979434525250016, -0.03442924382732384, 0.026956624834518203, -0.0034157728059648175,
        956.3524964567138;
    s.lambda << 0.7279362773243336, 0.2462037455851253, 0.014752137150844915, -0.6309585084681879, 0.10567036886529758;
    return s;
}

} // namespace

TEST_CASE( "The smoothing against what the revolution asks (spec 0029 test 22)", "[problem][attitude][coasts]" )
{
    namespace dyn = lunorbit::dynamics;
    const double inf = std::numeric_limits< double >::infinity();
    // (36): the factor on the slewing's and the jerk's weights. A LEO body's limit is the lesser: 1. At GEO a limit
    // of 0.01 deg/s^2 is 66 times five hundred times the mean motion squared: the weights 4309 times.
    const double leo = std::sqrt( mu / std::pow( radius + 500.0, 3 ) );
    CHECK( dyn::smoothing_factor( 0.01 * deg, leo, dyn::attitude_smoothing ) == 1.0 );
    const double geo = std::sqrt( mu / std::pow( 42164.137, 3 ) );
    const double ratio = 0.01 * deg / ( dyn::attitude_smoothing * geo * geo );
    CHECK( dyn::smoothing_factor( 0.01 * deg, geo, dyn::attitude_smoothing ) == ratio * ratio );
    CHECK( std::fabs( ratio * ratio - 4309.0 ) < 1.0 );
    CHECK( dyn::smoothing_factor( 0.01 * deg, geo, inf ) == 1.0 );

    // The problem's weights are the given ones times the point's factor, and the limit alone (an infinite multiple)
    // with the weights so multiplied is the same problem.
    const pr::AttitudeSetup s = agile_point();
    const double a = s.x[0] / ( 1.0 - s.x[1] * s.x[1] - s.x[2] * s.x[2] );
    const double factor =
        dyn::smoothing_factor( s.limits.acceleration, std::sqrt( mu / ( a * a * a ) ), dyn::attitude_smoothing );
    CHECK( std::fabs( factor - 901.70 ) < 0.01 );
    const auto scaled = pr::attitude_problem( s );
    REQUIRE( scaled );
    CHECK( scaled->data->setup.slewing == dyn::attitude_slewing * factor );
    CHECK( scaled->data->setup.jerk == dyn::attitude_jerk * factor );
    pr::AttitudeSetup same = s;
    same.smoothing = inf;
    same.slewing = dyn::attitude_slewing * factor;
    same.jerk = dyn::attitude_jerk * factor;
    const auto given = pr::attitude_problem( same );
    REQUIRE( given );
    REQUIRE( given->z.size() == scaled->z.size() );
    CHECK( ( given->z.array() == scaled->z.array() ).all() );
    const auto f_scaled = scaled->problem.objective( scaled->z );
    const auto f_given = given->problem.objective( given->z );
    REQUIRE( f_scaled );
    REQUIRE( f_given );
    CHECK( f_scaled->f == f_given->f );
    CHECK( ( f_scaled->gradient.array() == f_given->gradient.array() ).all() );
    pr::AttitudeSetup alone = s;
    alone.smoothing = inf;
    const auto plain = pr::attitude_problem( alone );
    REQUIRE( plain );
    CHECK( plain->data->setup.jerk == dyn::attitude_jerk );
    for ( const double refused : { 0.0, -1.0, std::numeric_limits< double >::quiet_NaN() } )
    {
        pr::AttitudeSetup bad = s;
        bad.smoothing = refused;
        CHECK_FALSE( pr::attitude_problem( bad ) );
    }

    std::println( "22: the factor {:.2f} at GTO to GEO's point 48, {:.0f} at GEO", factor, ratio * ratio );
}

TEST_CASE( "The pointing held from the switch's middle (spec 0029 test 24)", "[problem][attitude][coasts]" )
{
    namespace dyn = lunorbit::dynamics;
    // (37): the hold ends where the switch's logistic is one half; the release is 0 from there on into the arc, 1
    // from the margin into the coast, the smoothstep between.
    CHECK( dyn::thrusting == 0.5 );
    CHECK( 1.0 / ( 1.0 + std::exp( dyn::pointing_hold ) ) == dyn::thrusting );
    const double m = dyn::pointing_margin;
    CHECK( dyn::pointing_release( 3.0, m ) == 0.0 );
    CHECK( dyn::pointing_release( 0.0, m ) == 0.0 );
    CHECK( dyn::pointing_release( -0.5 * m, m ) == 0.5 );
    CHECK( dyn::pointing_release( -m, m ) == 1.0 );
    CHECK( dyn::pointing_release( -2.0 * m, m ) == 1.0 );
    double before = 0.0;
    for ( int k = 1; k <= 20; ++k )
    {
        const double r = dyn::pointing_release( -0.05 * k * m, m );
        CHECK( r > before );
        before = r;
    }

    // A revolution with coasts (the switch its only factor, so a node's weight is the logistic itself): +Z is held to
    // the floor at every mesh point where the engine is on, within the cone at such a midpoint, free below the
    // margin's weight, and released part of the way inside the switch's edge, which revision 9's hold pinned from a
    // weight of 1e-3.
    pr::AttitudeSetup s = agile_point();
    s.intervals = 256;
    const auto built = pr::attitude_problem( s );
    REQUIRE( built );
    const auto& points = built->data->points;
    const double cone = built->data->setup.cone;
    const double free_below = 1.0 / ( 1.0 + std::exp( m ) );
    std::size_t on = 0;
    std::size_t edge = 0;
    std::size_t off = 0;
    for ( std::size_t k = 0; k < points.size(); ++k )
    {
        const auto& point = points[k];
        if ( point.w >= dyn::thrusting )
        {
            ++on;
            // 1 - ( 1 - 1e-9 ) is the floor within its rounding.
            CHECK( std::fabs( point.bound - dyn::midpoint_bound( dyn::pointing_floor, cone, k ) ) < 1e-15 );
        }
        else if ( point.w < 0.999 * free_below )
        {
            ++off;
            CHECK( point.bound == 1.0 );
        }
        else if ( point.w > 1.001 * free_below && point.w < 0.499 )
        {
            ++edge;
            CHECK( point.bound > dyn::midpoint_bound( dyn::pointing_floor, cone, k ) );
            CHECK( point.bound < 1.0 );
        }
    }
    CHECK( on > points.size() / 2 );
    CHECK( off >= 8 );
    CHECK( edge >= 2 );

    // The margin: at least one of the switch's widths.
    pr::AttitudeSetup narrow = s;
    narrow.margin = 0.5;
    CHECK_FALSE( pr::attitude_problem( narrow ) );
    narrow.margin = 1.0;
    CHECK( pr::attitude_problem( narrow ) );

    std::println(
        "24: {} of {} nodes with the engine on, {} inside the switch's edge, {} free", on, points.size(), edge, off );
}

TEST_CASE( "What the pointing asks of the body (spec 0029 test 25)", "[problem][attitude][coasts]" )
{
    namespace dyn = lunorbit::dynamics;
    namespace impl = pr::detail::attitude_impl;
    // (38) on a revolution made by hand: four intervals of 1 s, the mesh points 0, 2 and 6 holding +Z, 4 on a coast.
    // The law turns by 10 deg from point 0 to 2, by 100 deg across the coast from 2 to 6, and back by 110 deg over the
    // wrap from 6 to 0: the wrap's 110 deg/s is the most asked, and with a longer wrap the coast's 50 deg/s.
    impl::Data d{};
    d.setup.limits = { .rate = 30.0 * deg, .acceleration = 1.0 * deg };
    d.points.resize( 8 );
    d.h = 1.0;
    d.period = 4.0;
    const std::array< double, 8 > angles{ 0.0, 0.0, 10.0, 10.0, 10.0, 10.0, 110.0, 110.0 };
    for ( std::size_t k = 0; k < 8; ++k )
    {
        d.points[k].tau = 1.0;
        d.points[k].bound = k == 4 ? 1.0 : dyn::pointing_floor;
        d.points[k].t = lunorbit::Vec3d{ std::cos( angles[k] * deg ), std::sin( angles[k] * deg ), 0.0 };
    }
    pr::AttitudeDemand asked = impl::demand_of( d );
    CHECK( asked.available == std::numbers::sqrt2 * 30.0 * deg );
    CHECK( std::fabs( asked.rate - 110.0 * deg ) < 1e-12 );
    CHECK_FALSE( asked.coast );
    CHECK( asked.time == 3.0 );
    CHECK( asked.duration == 1.0 );
    d.period = 13.0; // the wrap's interval 10 s long: 11 deg/s
    asked = impl::demand_of( d );
    CHECK( std::fabs( asked.rate - 50.0 * deg ) < 1e-12 );
    CHECK( asked.coast );
    CHECK( asked.time == 1.0 );
    CHECK( asked.duration == 2.0 );
    // Fewer than two mesh points holding +Z: nothing asked.
    for ( std::size_t k = 2; k < 8; ++k )
    {
        d.points[k].bound = 1.0;
    }
    CHECK( impl::demand_of( d ).rate == 0.0 );

    // A design's point: the law turns far slower than the body reaches, and the revolution is solved as ever. With a
    // body of a thousandth of the law's turn it is answered at once, unsolved, "infeasible"; an infinite refusal has
    // it tried (the solver's restoration takes its own iterations beyond the one allowed). On 16 intervals (64 took
    // 86 s under the thread sanitizer): what is asked is the mesh's own, and every check here is against it.
    pr::AttitudeSetup s = agile_point();
    s.intervals = 16;
    const auto built = pr::attitude_problem( s );
    REQUIRE( built );
    const pr::AttitudeDemand point = impl::demand_of( *built->data );
    CHECK( point.rate > 0.0 );
    CHECK( point.rate < 0.5 * point.available );
    pr::AttitudeSetup slow = s;
    slow.limits.rate = 1e-3 * point.rate;
    const auto refused = pr::attitude_over_revolution( slow );
    REQUIRE( refused );
    CHECK( refused->refused );
    CHECK( refused->sqp.stop == pr::SqpStop::Infeasible );
    CHECK( refused->sqp.iterations == 0 );
    CHECK_FALSE( refused->sqp.converged );
    CHECK_FALSE( refused->sqp.met );
    CHECK( refused->demand.rate == point.rate );
    CHECK( refused->demand.rate > dyn::attitude_refusal * refused->demand.available );
    CHECK( refused->q.size() == built->data->points.size() );
    slow.refusal = std::numeric_limits< double >::infinity();
    pr::SqpOptions once = pr::attitude_options();
    once.max_iterations = 1;
    const auto tried = pr::attitude_over_revolution( slow, once );
    REQUIRE( tried );
    CHECK_FALSE( tried->refused );
    CHECK( tried->sqp.iterations >= 1 );
    CHECK( tried->sqp.evaluations > 1 );

    // Revision 16: no leeway. A body that reaches a thousandth less than the law's turn is refused, one that reaches
    // a thousandth more is tried.
    pr::AttitudeSetup edge = s;
    edge.limits.rate = point.rate / ( 1.001 * std::numbers::sqrt2 );
    const auto above = pr::attitude_over_revolution( edge, once );
    REQUIRE( above );
    CHECK( above->refused );
    CHECK( above->sqp.iterations == 0 );
    edge.limits.rate = point.rate / ( 0.999 * std::numbers::sqrt2 );
    const auto below = pr::attitude_over_revolution( edge, once );
    REQUIRE( below );
    CHECK_FALSE( below->refused );
    slow.refusal = 0.5;
    CHECK_FALSE( pr::attitude_problem( slow ) );

    std::println(
        "25: the point's law asks {:.5f} deg/s of a body that reaches {:.4f} ({}, from {:.0f} s over {:.0f} s)",
        point.rate / deg, point.available / deg, point.coast ? "across a coast" : "along an arc", point.time,
        point.duration );
}

TEST_CASE(
    "A body far more agile than the revolution asks, along GTO to GEO (spec 0029 test 23)",
    "[problem][attitude][coasts][gto][regression]" )
{
    // Every twelfth point of test 4's design with the thrust on for 0.8 of each revolution and a body of 0.1 deg/s and
    // 0.01 deg/s^2, which is 13 to 66 times five hundred times the mean motion squared: (36)'s weights against the
    // limit alone, where the attitude on the coasts was left to weights too small to choose it and the solves crawled.
    // Measured: 25 of 25 converged in 261 iterations against 24 in 942 (point 48 ends feasible after 234), every sixth
    // point; every twelfth since 2026-12-12 (the full gate's time, 59 s against 26): 13 of 13 in 186 against 12 in 539.
    const auto transfer = gto_to_geo();
    const std::size_t count = transfer.states.size();
    std::size_t converged = 0;
    std::size_t converged_alone = 0;
    int iterations = 0;
    int iterations_alone = 0;
    double least = 1.0;
    double least_alone = 1.0;
    for ( std::size_t k = 0; k < count; k += 12 )
    {
        pr::AttitudeSetup s = agile_point();
        s.x = transfer.states[k];
        s.lambda = costates_at( transfer, k );
        const auto r = pr::attitude_over_revolution( s );
        REQUIRE( r );
        s.smoothing = std::numeric_limits< double >::infinity();
        const auto alone = pr::attitude_over_revolution( s );
        REQUIRE( alone );
        CHECK( r->sqp.converged );
        CHECK( r->mesh_pointing < 1e-6 );
        converged += r->sqp.converged ? 1U : 0U;
        converged_alone += alone->sqp.converged ? 1U : 0U;
        iterations += r->sqp.iterations;
        iterations_alone += alone->sqp.iterations;
        least = std::min( least, r->power );
        least_alone = std::min( least_alone, alone->power );
        // The smoothing costs little power: within 5e-4 of the limit alone's at every point.
        CHECK( r->power > alone->power - 5e-4 );
    }
    CHECK( converged == ( count + 11 ) / 12 );
    CHECK( 2 * iterations < iterations_alone );
    std::println(
        "23: {} points: (36) {} converged in {} iterations, the least power {:.6f}; over the limit alone {} converged "
        "in {} iterations, the least power {:.6f}",
        ( count + 11 ) / 12, converged, iterations, least, converged_alone, iterations_alone, least_alone );
}

TEST_CASE( "The attitude's mesh against the beta angle (spec 0029, a scan)", "[problem][attitude][.]" )
{
    for ( const double beta : { 10.0, 5.0, 2.0, 1.0 } )
    {
        for ( const std::size_t m : { 32U, 64U, 128U, 256U } )
        {
            const auto label = std::format( "scan: beta {} deg, M {}", beta, m );
            (void)solved( raise_point( beta * deg, m ), label.c_str() );
        }
    }
}

} // namespace lunorbit_unity_id
