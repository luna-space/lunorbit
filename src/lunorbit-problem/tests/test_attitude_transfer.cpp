// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Spec 0029 increment 3 (option 2): the transfer and each design point's attitude together, the costates the law's
// controls and +Z held on their law: the joint problem's partials, GTO to GEO with a body that follows the law (the
// transfer alone's), and with a body too slow for the law at the GTO's perigee (the law changes, the transfer longer).
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <expected>
#include <format>
#include <numbers>
#include <print>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <Eigen/Core>
#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/averaged.hpp"
#include "lunorbit/dynamics/low_precision_bodies.hpp"
#include "lunorbit/problem/host/attitude.hpp"
#include "lunorbit/problem/host/attitude_transfer.hpp"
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

// Spec 0028 test 23's GTO to GEO (250 x 35786 km, 6 deg, the perigee at 178 deg; 1000 kg, 300 mN, 1600 s; the thrust on
// throughout), K nodes and N intervals; the Sun fixed at 2027-01-01's (the low-precision series, the transfer's frame
// taken as EME2000's).
// (30): the most +Z may be off the law at a midpoint of a joint result's revolutions: 1.5 times their mesh's cone (two
// axes).
double cone_of( const pr::AttitudeTransferResult& r )
{
    return 1.5 * lunorbit::dynamics::mesh_cone( r.attitudes.front().accelerations.size() / 2 );
}

pr::AttitudeTransferSetup gto_to_geo( std::size_t nodes, std::size_t intervals, std::size_t revolution )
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
                         .nodes = nodes };
    const double half = std::tan( 3.0 * deg );
    const double perigee = 178.0 * deg;
    s.x0 << a * ( 1.0 - e * e ), e * std::cos( perigee ), e * std::sin( perigee ), half, 0.0, 1000.0;
    const double epoch = 9861.5 * 86400.0; // 2027-01-01 00:00 TDB [s past J2000.0]
    return pr::AttitudeTransferSetup{
        .transfer = pr::CollocationSetup{ .transfer = s, .intervals = intervals, .threads = 24 },
        .intervals = revolution,
        .sun = lunorbit::Vec3d{ lunorbit::dynamics::low_precision_sun( epoch / ( 86400.0 * 36525.0 ) ) }
    };
}

} // namespace

namespace
{

// The joint problem's Jacobian, objective gradient and Hessian against central differences (spec 0028 test 19's
// measure), away from the first guess's exact values.
struct Partials
{
    double jacobian{ 0.0 };
    double gradient{ 0.0 };
    double hessian{ 0.0 };
    Eigen::Index unknowns{ 0 };
    Eigen::Index rows{ 0 };
    // The Jacobian's worst entry: its row and unknown.
    std::string worst{}; // NOLINT(readability-redundant-member-init): designated initialisers may omit it
};

Partials partials_of( const pr::AttitudeTransferSetup& s )
{
    const auto alone = pr::collocated_transfer( s.transfer );
    INFO( ( alone ? std::string{} : alone.error().message ) );
    REQUIRE( alone );
    const auto start = pr::attitude_transfer_problem( s, *alone );
    INFO( ( start ? std::string{} : start.error().message ) );
    REQUIRE( start );
    const auto& p = start->problem;
    Eigen::VectorXd z = start->z;
    for ( Eigen::Index k = 0; k < z.size(); ++k )
    {
        z[k] += 1e-4 * std::max( 1.0, std::fabs( z[k] ) ) * std::sin( 1.7 * static_cast< double >( k ) );
    }
    const auto e = p.derivatives( z );
    REQUIRE( e );
    const Eigen::MatrixXd j = Eigen::MatrixXd( e->jacobian );
    const auto step = [&]( Eigen::Index k ) { return 1e-6 * std::max( 1.0, std::fabs( z[k] ) ); };
    Partials out{ .unknowns = z.size(), .rows = j.rows() };
    const Eigen::VectorXd gradient = p.objective( z )->gradient;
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
            const double error = std::fabs( column[i] - j( i, k ) ) / size;
            if ( error > out.jacobian )
            {
                out.jacobian = error;
                out.worst = std::format(
                    "{} by {}: {:.6e} against the differences' {:.6e}",
                    p.constraints[static_cast< std::size_t >( i )].name,
                    p.variables[static_cast< std::size_t >( k )].name, j( i, k ), column[i] );
            }
        }
        const double df = ( p.objective( plus )->f - p.objective( minus )->f ) / ( 2.0 * step( k ) );
        out.gradient = std::max(
            out.gradient, std::fabs( df - gradient[k] ) / std::max( gradient.cwiseAbs().maxCoeff(), 1e-300 ) );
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
        out.hessian = std::max( out.hessian, ( column - full.col( k ) ).cwiseAbs().maxCoeff() );
    }
    out.hessian /= full.cwiseAbs().maxCoeff();
    return out;
}

// The transfer starting 2027-01-01 with the engine off in the Earth's shadow (spec 0028 (74)): the Sun's place by the
// low-precision series at the model's epoch, its pull left out.
void with_eclipses( pr::AttitudeTransferSetup& s )
{
    auto& model = s.transfer.transfer.model;
    model.bodies.epoch = 9861.5 * 86400.0;
    model.eclipses = true;
}

} // namespace

TEST_CASE(
    "The transfer and the attitude together: the partials (spec 0029 test 5)",
    "[problem][attitude][joint][regression]" )
{
    // 3 intervals since 2026-12-12 (the full gate's time; 6 before, 2598 unknowns and 52 s against 1404 and 6 s).
    auto s = gto_to_geo( 4, 3, 8 );
    s.limits = pr::AttitudeLimits{ .rate = 0.1 * deg, .acceleration = 2e-4 * deg };
    const Partials r = partials_of( s );
    std::println(
        "5: the joint problem's partials ({} unknowns, {} rows): the Jacobian within {:.1e}, the gradient {:.1e}, the "
        "Hessian {:.1e}",
        r.unknowns, r.rows, r.jacobian, r.gradient, r.hessian );
    CHECK( r.jacobian < 1e-6 );
    CHECK( r.gradient < 1e-6 );
    CHECK( r.hessian < 1e-6 );
}

namespace
{

// Spec 0029 test 13: the joint problem's partials with coasts: the eclipses (21); a given fraction, the switch's
// threshold and radius chained (22); a free fraction (23). A free fraction: a given arrival, 1.3 times the fastest's.
void check_coast_partials(
    const char* name, bool eclipses, lunorbit::dynamics::Placement placement, pr::FractionForm form,
    double inclination = 0.0 )
{
    auto s = gto_to_geo( 4, 3, 8 );
    s.limits = pr::AttitudeLimits{ .rate = 0.1 * deg, .acceleration = 2e-4 * deg };
    auto& t = s.transfer.transfer;
    t.model.fraction = eclipses && form == pr::FractionForm::Given ? 1.0 : 0.8;
    t.model.placement = placement;
    t.target.i = inclination;
    if ( eclipses )
    {
        with_eclipses( s );
    }
    if ( form != pr::FractionForm::Given )
    {
        auto fastest = s.transfer;
        fastest.transfer.model.fraction = 1.0;
        const auto quick = pr::collocated_transfer( fastest );
        REQUIRE( quick );
        t.duration = 1.3 * quick->outcome.duration;
        t.fraction = form;
    }
    const Partials r = partials_of( s );
    std::println(
        "13: the partials with {} ({} unknowns, {} rows): the Jacobian within {:.1e} ({}), the gradient {:.1e}, the "
        "Hessian {:.1e}",
        name, r.unknowns, r.rows, r.jacobian, r.worst, r.gradient, r.hessian );
    CHECK( r.jacobian < 1e-6 );
    CHECK( r.gradient < 1e-6 );
    CHECK( r.hessian < 1e-6 );
}

} // namespace

TEST_CASE( "The joint solve's first solves heard (spec 0029 revision 12)", "[problem][attitude][joint]" )
{
    // Each point's attitude alone heard once as its solve ends, on the calling thread, with its whole result; the joint
    // problem's start the same bits as without it; an exception from it stops the points not yet begun and is rethrown.
    auto s = gto_to_geo( 4, 3, 8 );
    s.transfer.threads = 2;
    const auto alone = pr::collocated_transfer( s.transfer );
    REQUIRE( alone );
    const auto quiet = pr::attitude_transfer_problem( s, *alone );
    REQUIRE( quiet );
    std::vector< std::size_t > heard;
    std::size_t count = 0;
    double seconds = 0.0;
    std::size_t whole = 0;
    s.first_solved = [&]( std::size_t k, std::size_t points, const pr::AttitudeResult& r, double t )
    {
        heard.push_back( k );
        count = points;
        seconds += t;
        if ( r.q.size() == 16 && r.sqp.evaluations > 0 && r.guess_rate > 0.0 )
        {
            ++whole;
        }
    };
    const auto loud = pr::attitude_transfer_problem( s, *alone );
    REQUIRE( loud );
    std::ranges::sort( heard );
    CHECK( count == 7 );
    CHECK( heard == std::vector< std::size_t >{ 0, 1, 2, 3, 4, 5, 6 } );
    CHECK( whole == 7 );
    CHECK( seconds > 0.0 );
    CHECK( loud->z.size() == quiet->z.size() );
    CHECK( loud->z == quiet->z );
    std::size_t calls = 0;
    s.first_solved = [&]( std::size_t, std::size_t, const pr::AttitudeResult&, double )
    {
        ++calls;
        throw std::runtime_error( "stopped" );
    };
    std::string thrown;
    try
    {
        const auto r = pr::attitude_transfer_problem( s, *alone );
        thrown = r ? "returned" : r.error().message;
    }
    catch ( const std::runtime_error& e )
    {
        thrown = e.what();
    }
    CHECK( thrown == "stopped" );
    CHECK( calls == 1 );
}

TEST_CASE(
    "The joint partials with coasts: the eclipses (spec 0029 test 13)",
    "[problem][attitude][joint][coasts][regression]" )
{
    check_coast_partials( "the eclipses", true, lunorbit::dynamics::Placement::Nodes, pr::FractionForm::Given );
}

TEST_CASE(
    "The joint partials with coasts: a fraction by the effectivity (spec 0029 test 13)",
    "[problem][attitude][joint][coasts][regression]" )
{
    // The coasts where the thrust is least effective: the switch through the costates.
    check_coast_partials(
        "a fraction 0.8 by the effectivity", false, lunorbit::dynamics::Placement::Effectivity,
        pr::FractionForm::Given );
}

TEST_CASE(
    "The joint partials with coasts: a fraction at the nodes (spec 0029 test 13)",
    "[problem][attitude][joint][coasts][regression]" )
{
    // The coasts at the antinodes, the plane kept at 6 deg: towards the equator the nodes' score turns with
    // atan2( k, h ) over a width of 0.015, too stiff for differences at a step of 1e-6 (6e-5 at 1 deg, in the
    // transfer's own rows).
    check_coast_partials(
        "a fraction 0.8 at the nodes", false, lunorbit::dynamics::Placement::Nodes, pr::FractionForm::Given,
        6.0 * deg );
}

TEST_CASE(
    "The joint partials with coasts: one free fraction (spec 0029 test 13)",
    "[problem][attitude][joint][coasts][regression]" )
{
    check_coast_partials(
        "one free fraction", false, lunorbit::dynamics::Placement::Effectivity, pr::FractionForm::One );
}

TEST_CASE(
    "The joint partials with coasts: a free fraction a node, the eclipses (spec 0029 test 13)",
    "[problem][attitude][joint][coasts][regression]" )
{
    check_coast_partials(
        "a free fraction a node, the eclipses", true, lunorbit::dynamics::Placement::Effectivity,
        pr::FractionForm::PerNode );
}

TEST_CASE(
    "The joint partials with coasts: the zone (spec 0029 test 13)", "[problem][attitude][joint][zone][regression]" )
{
    // The zone about the Sun's line (spec 0028 (85)), 40 deg wide so that it binds on this small transfer at 64 points:
    // the nodes' release (27) through the law's direction at their state and costates.
    auto s = gto_to_geo( 4, 3, 8 );
    s.limits = pr::AttitudeLimits{ .rate = 0.1 * deg, .acceleration = 2e-4 * deg };
    s.transfer.transfer.model.bodies.epoch = 9861.5 * 86400.0;
    s.transfer.transfer.model.sun_exclusion = 40.0 * deg;
    const Partials r = partials_of( s );
    std::println(
        "13: the partials with the zone ({} unknowns, {} rows): the Jacobian within {:.1e} ({}), the gradient {:.1e}, "
        "the Hessian {:.1e}",
        r.unknowns, r.rows, r.jacobian, r.worst, r.gradient, r.hessian );
    CHECK( r.jacobian < 1e-6 );
    CHECK( r.gradient < 1e-6 );
    CHECK( r.hessian < 1e-6 );
}

TEST_CASE( "The joint partials at lifted places (spec 0029 test 19)", "[problem][attitude][joint][lifted][regression]" )
{
    // Revision 13 (35): the revolutions at places of their own, read from their lifted unknowns: inside intervals (0.1,
    // 0.9), at midpoints (1 / 6, 0.5) and at a mesh point (2 / 3); the thrust on throughout, and one free fraction with
    // its coasts where the thrust is least effective (the switch through the lifted fraction).
    const std::vector< double > places{ 0.1, 1.0 / 6.0, 0.5, 2.0 / 3.0, 0.9 };
    auto s = gto_to_geo( 4, 3, 8 );
    s.limits = pr::AttitudeLimits{ .rate = 0.1 * deg, .acceleration = 2e-4 * deg };
    s.places = places;
    const Partials on = partials_of( s );
    std::println(
        "0029 test 19: the joint partials at places, the thrust on ({} unknowns, {} rows): the Jacobian within {:.1e} "
        "({}), the gradient {:.1e}, the Hessian {:.1e}",
        on.unknowns, on.rows, on.jacobian, on.worst, on.gradient, on.hessian );
    CHECK( on.jacobian < 1e-6 );
    CHECK( on.gradient < 1e-6 );
    CHECK( on.hessian < 1e-6 );
    auto& t = s.transfer.transfer;
    t.model.fraction = 0.8;
    t.model.placement = lunorbit::dynamics::Placement::Effectivity;
    auto fastest = s.transfer;
    fastest.transfer.model.fraction = 1.0;
    const auto quick = pr::collocated_transfer( fastest );
    REQUIRE( quick );
    t.duration = 1.3 * quick->outcome.duration;
    t.fraction = pr::FractionForm::One;
    const Partials free = partials_of( s );
    std::println(
        "0029 test 19: the joint partials at places, one free fraction ({} unknowns, {} rows): the Jacobian within "
        "{:.1e} ({}), the gradient {:.1e}, the Hessian {:.1e}",
        free.unknowns, free.rows, free.jacobian, free.worst, free.gradient, free.hessian );
    CHECK( free.jacobian < 1e-6 );
    CHECK( free.gradient < 1e-6 );
    CHECK( free.hessian < 1e-6 );
}

namespace
{

pr::AttitudeTransferResult joint(
    const pr::AttitudeTransferSetup& s, const char* label,
    const pr::SqpOptions& options = pr::attitude_transfer_options() )
{
    const auto clock = std::chrono::steady_clock::now();
    auto r = pr::attitude_transfer( s, options );
    const double seconds = std::chrono::duration< double >( std::chrono::steady_clock::now() - clock ).count();
    INFO( ( r ? std::string{} : r.error().message ) );
    REQUIRE( r );
    std::println(
        "{}: {} unknowns, {} iterations, {:.1f} s ({:.1f} s factoring), stop {}; {:.4f} days (the transfer alone's "
        "{:.4f}); power {:.6f}; flown at most {:.3f} deg/s and {:.5f} deg/s^2; +Z within {:.1e} rad of the law",
        label, r->sqp.z.size(), r->sqp.iterations, seconds, r->sqp.counters.factor_seconds,
        pr::stop_name( r->sqp.stop ), r->transfer.outcome.duration / 86400.0, r->alone_duration / 86400.0, r->power,
        r->rate / deg, r->acceleration / deg, r->pointing );
    // Increment 4: the nodes that coast (the thrust's weight below one half), the points with any, and +Z's largest
    // angle from the law on them.
    std::size_t coasting = 0;
    std::size_t nodes = 0;
    std::size_t points = 0;
    for ( const auto& a : r->attitudes )
    {
        const auto here = static_cast< std::size_t >(
            std::ranges::count_if( a.weights, []( double w ) { return w < lunorbit::dynamics::thrusting; } ) );
        coasting += here;
        nodes += a.weights.size();
        points += here > 0 ? 1 : 0;
    }
    if ( coasting > 0 )
    {
        std::println(
            "{}: {} of {} nodes coast, at {} of {} points; +Z up to {:.3f} rad ({:.1f} deg) from the law there", label,
            coasting, nodes, points, r->attitudes.size(), r->coast_pointing, r->coast_pointing / deg );
    }
    return std::move( *r );
}

// Revision 6: each point carries the joint solve's verdict and counts (not its iterations), and its first guess's
// figures (9) at its state; the points that do, and yaw steering's largest rate over them.
std::pair< std::size_t, double > carried( const pr::AttitudeTransferResult& r )
{
    std::size_t count = 0;
    double ideal = 0.0;
    for ( const auto& a : r.attitudes )
    {
        const bool same = a.sqp.converged == r.sqp.converged && a.sqp.met == r.sqp.met && a.sqp.stop == r.sqp.stop &&
                          a.sqp.iterations == r.sqp.iterations && a.sqp.evaluations == r.sqp.evaluations &&
                          a.sqp.history.empty() && a.sqp.z.size() == 0;
        count += same && a.guess_rate > 0.0 && a.guess_power > 0.0 ? 1 : 0;
        ideal = std::max( ideal, a.guess_rate );
    }
    return { count, ideal };
}

} // namespace

TEST_CASE(
    "The transfer and the attitude together: GTO to GEO (spec 0029 tests 6, 7)",
    "[problem][attitude][joint][regression]" )
{
    // 6: the default body (0.5 deg/s, 0.01 deg/s^2) follows the law everywhere: the transfer alone's. 18 intervals
    // since 2026-12-12 (the full gate's time; 36 before, 28578 unknowns and 48 s for both against 14502 and 23 s).
    auto s = gto_to_geo( 10, 18, 16 );
    const auto quick = joint( s, "6: GTO to GEO, 0.5 deg/s" );
    CHECK( quick.sqp.converged );
    CHECK( quick.mesh_pointing < 1e-6 );
    CHECK( quick.pointing < cone_of( quick ) ); // (30): the midpoints within the cone
    // Within 1e-4: at 16 intervals a revolution the midpoints' cone is 0.048 rad (30), and the law gives the
    // interpolant a little (about 130 s of 79 days; 88 s at 36 intervals).
    CHECK( std::fabs( quick.transfer.outcome.duration - quick.alone_duration ) < 1e-4 * quick.alone_duration );
    CHECK( carried( quick ).first == quick.attitudes.size() );
    // 7: a body too slow for the tangential law at the GTO's perigee (its RTN axes turn there at 0.09 deg/s): the law
    // changes there, the transfer is longer, and the limits hold.
    s.limits = pr::AttitudeLimits{ .rate = 0.04 * deg, .acceleration = 1e-4 * deg };
    const auto slow = joint( s, "7: GTO to GEO, 0.04 deg/s" );
    CHECK( slow.sqp.met );
    CHECK( slow.mesh_pointing < 1e-6 );
    CHECK( slow.pointing < cone_of( slow ) ); // (30): the midpoints within the cone
    CHECK( slow.rate <= s.limits.rate * ( 1.0 + 1e-9 ) );
    CHECK( slow.transfer.outcome.duration > slow.alone_duration );
    // Yaw steering asks more than the body can at the perigee: its largest rate is above the limit.
    const auto [count, ideal] = carried( slow );
    CHECK( count == slow.attitudes.size() );
    CHECK( ideal > s.limits.rate );
}

TEST_CASE(
    "The transfer and the attitude together at places of their own (spec 0029 test 20)",
    "[problem][attitude][joint][lifted][regression]" )
{
    // Revision 13 (35): test 6's joint transfer with its revolutions at every point's share, lifted (the rows exact at
    // the points): test 6's optimum; then at a third as many places, each inside an interval (the middle of every third
    // half interval): converged, the transfer within the tolerance of the points' answer. Test 6's 18 intervals since
    // 2026-12-12 (36 before).
    auto s = gto_to_geo( 10, 18, 16 );
    const auto points = joint( s, "20: at the points" );
    REQUIRE( points.sqp.converged );
    for ( std::size_t k = 0; k <= 36; ++k )
    {
        s.places.push_back( static_cast< double >( k ) / 36.0 );
    }
    const auto every = joint( s, "20: lifted at every point" );
    CHECK( every.sqp.converged );
    REQUIRE( every.shares.size() == 37 );
    for ( std::size_t k = 0; k < 37; ++k )
    {
        CHECK( std::fabs( every.shares[k] - points.shares[k] ) < 1e-15 );
    }
    CHECK(
        std::fabs( every.transfer.outcome.duration - points.transfer.outcome.duration ) <
        1e-7 * points.transfer.outcome.duration );
    CHECK( std::fabs( every.power - points.power ) < 1e-6 );
    s.places.clear();
    for ( std::size_t j = 0; j < 12; ++j )
    {
        s.places.push_back( ( static_cast< double >( j ) + 0.5 ) / 12.0 );
    }
    const auto third = joint( s, "20: lifted at 12 places inside intervals" );
    CHECK( third.sqp.converged );
    CHECK( third.attitudes.size() == 12 );
    CHECK( third.mesh_pointing < 1e-6 );
    CHECK(
        std::fabs( third.transfer.outcome.duration - points.transfer.outcome.duration ) <
        1e-4 * points.transfer.outcome.duration );
}

namespace
{

// Increment 4's checks of a joint answer: met, +Z on the law wherever the engine thrusts (19), (20), the body's limits
// held, no shorter than the transfer alone.
void check_coasting( const pr::AttitudeTransferResult& r, const pr::AttitudeLimits& limits )
{
    CHECK( r.sqp.met );
    CHECK( r.mesh_pointing < 1e-4 );
    CHECK( r.pointing < cone_of( r ) ); // (30): the midpoints within the cone
    CHECK( r.rate <= limits.rate * ( 1.0 + 1e-9 ) );
    CHECK( r.acceleration <= limits.acceleration * ( 1.0 + 1e-9 ) );
    CHECK( r.transfer.outcome.duration >= r.alone_duration * ( 1.0 - 1e-6 ) );
}

// The thrust on for 0.8 of each revolution, the coasts where it is least effective (GTO to GEO ends on the equator,
// where the nodes' placement has no node to place them by); 128 samples a revolution.
pr::AttitudeTransferSetup with_fraction( pr::AttitudeTransferSetup s )
{
    auto& model = s.transfer.transfer.model;
    model.samples = 128;
    model.fraction = 0.8;
    model.placement = lunorbit::dynamics::Placement::Effectivity;
    return s;
}

const pr::AttitudeLimits slow_body{ .rate = 0.04 * deg, .acceleration = 1e-4 * deg };

} // namespace

TEST_CASE(
    "The transfer and the attitude together: the eclipses (spec 0029 test 9)",
    "[problem][attitude][joint][coasts][regression]" )
{
    // The engine off in the Earth's shadow (increment 4a), 256 samples a revolution: the shadow's edge is a sample
    // wide, the pointing's margin 27 of them, more than these eclipses' half width: +Z stays on the law through them.
    auto s = gto_to_geo( 6, 20, 16 );
    s.transfer.transfer.model.samples = 256;
    with_eclipses( s );
    const auto quick = joint( s, "9: GTO to GEO, the eclipses, 0.5 deg/s" );
    CHECK( quick.sqp.converged );
    check_coasting( quick, s.limits );
    CHECK( std::fabs( quick.transfer.outcome.duration - quick.alone_duration ) < 1e-5 * quick.alone_duration );
}

TEST_CASE(
    "The transfer and the attitude together: the eclipses, a slow body (spec 0029 test 9)",
    "[problem][attitude][joint][coasts][regression]" )
{
    auto s = gto_to_geo( 4, 9, 16 );
    s.transfer.transfer.model.samples = 256;
    with_eclipses( s );
    s.limits = slow_body;
    const auto slow = joint( s, "9: GTO to GEO, the eclipses, 0.04 deg/s" );
    check_coasting( slow, s.limits );
    CHECK( slow.transfer.outcome.duration > slow.alone_duration * ( 1.0 + 1e-5 ) );
}

TEST_CASE(
    "The transfer and the attitude together: a given fraction (spec 0029 test 10)",
    "[problem][attitude][joint][coasts][regression]" )
{
    // Increment 4b: +Z free on the coasts, the switch's threshold and radius following each point's state and
    // costates (22).
    const auto s = with_fraction( gto_to_geo( 4, 9, 16 ) );
    const auto quick = joint( s, "10: GTO to GEO, a fraction 0.8, 0.5 deg/s" );
    CHECK( quick.sqp.converged );
    check_coasting( quick, s.limits );
    CHECK( quick.coast_pointing > 1e-2 );
    CHECK( std::fabs( quick.transfer.outcome.duration - quick.alone_duration ) < 1e-5 * quick.alone_duration );
}

TEST_CASE(
    "The transfer and the attitude together: a given fraction, a slow body (spec 0029 test 10)",
    "[problem][attitude][joint][coasts][regression]" )
{
    auto s = with_fraction( gto_to_geo( 4, 9, 16 ) );
    s.limits = slow_body;
    const auto slow = joint( s, "10: GTO to GEO, a fraction 0.8, 0.04 deg/s" );
    check_coasting( slow, s.limits );
    CHECK( slow.coast_pointing > 1e-2 );
    // Revision 15: with +Z free from the switch's middle the body turns on the coasts (by up to 73 deg) and the
    // transfer is 23 s longer than alone, 3e-6 of it (7 minutes with +Z held from a weight of 1e-3, 23 at first):
    // the limits still bind (the rate flown is the limit) and still lengthen it.
    CHECK( slow.rate > 0.99 * s.limits.rate );
    CHECK( slow.transfer.outcome.duration > slow.alone_duration * ( 1.0 + 1e-6 ) );
}

TEST_CASE(
    "The transfer and the attitude together: a free fraction (spec 0029 test 11)",
    "[problem][attitude][joint][coasts][regression]" )
{
    // Increment 4c: a given arrival, 1.3 times the fastest's, the least propellant; one fraction for the transfer,
    // then one a node (23). 3 intervals since 2026-12-12 (the full gate's time; 9 before, 125 s against 39).
    auto s = with_fraction( gto_to_geo( 4, 3, 16 ) );
    auto& t = s.transfer.transfer;
    {
        auto fastest = s.transfer;
        fastest.transfer.model.fraction = 1.0;
        const auto quick = pr::collocated_transfer( fastest );
        REQUIRE( quick );
        t.duration = 1.3 * quick->outcome.duration;
    }
    for ( const pr::FractionForm form : { pr::FractionForm::One, pr::FractionForm::PerNode } )
    {
        t.fraction = form;
        const bool one = form == pr::FractionForm::One;
        // A fraction a node took about 100 to 300 iterations at 9 intervals (97 to 277 with the Sun's direction, the
        // jerk's weight and the cone moved a little, revision 10; 60 at 3): 400 at most.
        pr::SqpOptions options = pr::attitude_transfer_options();
        options.max_iterations = 400;
        const auto r = joint( s, one ? "11: one free fraction" : "11: a free fraction a node", options );
        CHECK( r.sqp.converged );
        CHECK( r.sqp.met );
        CHECK( r.mesh_pointing < 1e-4 );
        CHECK( r.pointing < cone_of( r ) ); // (30): the midpoints within the cone
        CHECK( r.rate <= s.limits.rate * ( 1.0 + 1e-9 ) );
        CHECK( r.coast_pointing > 1e-2 );
        CHECK( std::fabs( r.transfer.outcome.duration - t.duration ) < 1e-9 * t.duration );
        REQUIRE( r.transfer.fractions.size() == ( one ? 1U : t.nodes ) );
        for ( const double fraction : r.transfer.fractions )
        {
            CHECK( fraction >= t.fraction_min - 1e-9 );
            CHECK( fraction <= t.fraction_max + 1e-9 );
        }
        std::println(
            "11: the fractions {:.4f} to {:.4f}; the final mass {:.4f} kg", std::ranges::min( r.transfer.fractions ),
            std::ranges::max( r.transfer.fractions ), r.transfer.states.back()[5] );
    }
}

TEST_CASE(
    "The transfer and the attitude together: the switch's widths (spec 0029 test 12)",
    "[problem][attitude][joint][coasts][regression]" )
{
    // (25): the widths one after another, each warm from the one before; the answer moves by less than 1e-3 of the
    // transfer from one to the next (the smoothing's bias, as the square of the width: spec 0028 test 28).
    auto s = with_fraction( gto_to_geo( 4, 9, 16 ) );
    s.transfer.transfer.model.samples = 256;
    s.widths = { 0.05, 0.02 };
    const auto r = joint( s, "12: GTO to GEO, a fraction 0.8, the widths 0.05 and 0.02" );
    CHECK( r.sqp.converged );
    check_coasting( r, s.limits );
    REQUIRE( r.steps.size() == 2 );
    for ( const auto& w : r.steps )
    {
        std::println(
            "12: width {}: {:.5f} days (alone {:.5f}), {} iterations", w.width, w.duration / 86400.0,
            w.alone_duration / 86400.0, w.iterations );
    }
    CHECK( r.steps[0].width == 0.05 );
    CHECK( r.steps[1].width == 0.02 );
    CHECK( r.steps[1].duration == r.transfer.outcome.duration );
    CHECK( std::fabs( r.steps[1].duration - r.steps[0].duration ) < 1e-3 * r.steps[0].duration );
    // The narrower switch coasts more sharply: more of each coast is free.
    CHECK( r.coast_pointing > 1e-2 );
}

TEST_CASE(
    "The transfer and the attitude together: the zone about the Sun's line (spec 0029 test 15)",
    "[problem][attitude][joint][zone][regression]" )
{
    // GTO to GEO from 2027-01-01 with the engine off within 10 deg of the Sun's line (spec 0028 (85)), 512 points a
    // revolution: converged, +Z on the law wherever the engine thrusts, the nodes in the zone off; no shorter than the
    // transfer alone with the zone.
    auto s = gto_to_geo( 4, 9, 16 );
    auto& model = s.transfer.transfer.model;
    model.samples = 512;
    model.bodies.epoch = 9861.5 * 86400.0;
    model.sun_exclusion = 10.0 * deg;
    const auto r = joint( s, "15: GTO to GEO, the zone 10 deg, 0.5 deg/s" );
    CHECK( r.sqp.converged );
    check_coasting( r, s.limits );
    std::size_t off = 0;
    for ( const auto& a : r.attitudes )
    {
        off += static_cast< std::size_t >(
            std::ranges::count_if( a.weights, []( double w ) { return w < lunorbit::dynamics::thrusting; } ) );
    }
    CHECK( off > 0 );
}

TEST_CASE( "The transfer and the attitude together: coasts by hand (spec 0029)", "[problem][attitude][coasts][.]" )
{
    // A joint solve with coasts from the environment, for the spec's studies: LUNORBIT_COAST_K nodes, _N intervals, _M
    // attitude intervals, _SAMPLES a revolution, _FRACTION (below 1: the thrust's), _PLACEMENT (nodes, effectivity),
    // _FORM (given, one, nodes: a free fraction, the arrival _STRETCH times the fastest's), _ECLIPSES (1), _ZONE [deg],
    // _MARGIN,
    // _WIDTH (the switch's) or _WIDTHS (a continuation's, by commas), _RATE [deg/s] and _ACCELERATION [deg/s^2],
    // _THREADS (LUNOPT's).
    const auto text = []( const char* name, const char* fallback )
    {
        const char* v = std::getenv( name ); // NOLINT(concurrency-mt-unsafe): read once, no threads yet
        return std::string{ v != nullptr ? v : fallback };
    };
    const auto number = [&]( const char* name, const char* fallback ) { return std::stod( text( name, fallback ) ); };
    const auto count = [&]( const char* name, const char* fallback ) { return std::stoul( text( name, fallback ) ); };
    auto s = gto_to_geo(
        count( "LUNORBIT_COAST_K", "6" ), count( "LUNORBIT_COAST_N", "20" ), count( "LUNORBIT_COAST_M", "16" ) );
    auto& t = s.transfer.transfer;
    t.model.samples = static_cast< int >( count( "LUNORBIT_COAST_SAMPLES", "256" ) );
    t.model.fraction = number( "LUNORBIT_COAST_FRACTION", "0.8" );
    t.model.switch_width = number( "LUNORBIT_COAST_WIDTH", "0.05" );
    t.model.placement = text( "LUNORBIT_COAST_PLACEMENT", "effectivity" ) == "nodes"
                            ? lunorbit::dynamics::Placement::Nodes
                            : lunorbit::dynamics::Placement::Effectivity;
    if ( text( "LUNORBIT_COAST_ECLIPSES", "0" ) == "1" )
    {
        with_eclipses( s );
    }
    if ( const double zone = number( "LUNORBIT_COAST_ZONE", "0" ); zone > 0.0 ) // [deg]
    {
        t.model.bodies.epoch = 9861.5 * 86400.0;
        t.model.sun_exclusion = zone * deg;
    }
    const std::string form = text( "LUNORBIT_COAST_FORM", "given" );
    if ( form != "given" )
    {
        auto fastest = s.transfer;
        fastest.transfer.model.fraction = 1.0;
        const auto quick = pr::collocated_transfer( fastest );
        REQUIRE( quick );
        t.duration = number( "LUNORBIT_COAST_STRETCH", "1.3" ) * quick->outcome.duration;
        t.fraction = form == "one" ? pr::FractionForm::One : pr::FractionForm::PerNode;
    }
    s.margin = number( "LUNORBIT_COAST_MARGIN", "2" );
    std::string widths = text( "LUNORBIT_COAST_WIDTHS", "" );
    while ( !widths.empty() )
    {
        const auto comma = widths.find( ',' );
        s.widths.push_back( std::stod( widths.substr( 0, comma ) ) );
        widths = comma == std::string::npos ? std::string{} : widths.substr( comma + 1 );
    }
    s.limits = pr::AttitudeLimits{ .rate = number( "LUNORBIT_COAST_RATE", "0.5" ) * deg,
                                   .acceleration = number( "LUNORBIT_COAST_ACCELERATION", "0.01" ) * deg };
    const auto label = std::format(
        "coasts: fraction {} ({}, {}), eclipses {}, margin {}, width {}, {} deg/s", t.model.fraction,
        text( "LUNORBIT_COAST_PLACEMENT", "effectivity" ), form, t.model.eclipses, s.margin, t.model.switch_width,
        s.limits.rate / deg );
    const auto clock = std::chrono::steady_clock::now();
    pr::SqpOptions options = pr::attitude_transfer_options();
    options.threads = static_cast< int >( count( "LUNORBIT_COAST_THREADS", "1" ) );
    auto r = pr::attitude_transfer( s, options );
    const double seconds = std::chrono::duration< double >( std::chrono::steady_clock::now() - clock ).count();
    INFO( ( r ? std::string{} : r.error().message ) );
    REQUIRE( r );
    std::size_t coasting = 0;
    std::size_t nodes = 0;
    for ( const auto& a : r->attitudes )
    {
        coasting += static_cast< std::size_t >(
            std::ranges::count_if( a.weights, []( double w ) { return w < lunorbit::dynamics::thrusting; } ) );
        nodes += a.weights.size();
    }
    std::println(
        "{}: {} unknowns, {} iterations, {:.1f} s, stop {}; {:.4f} days (alone {:.4f}), final mass {:.4f} kg; power "
        "{:.6f}; at most {:.3f} deg/s, {:.5f} deg/s^2; +Z within {:.1e} rad thrusting; {} of {} nodes coast, +Z up to "
        "{:.3f} rad from the law there",
        label, r->sqp.z.size(), r->sqp.iterations, seconds, pr::stop_name( r->sqp.stop ),
        r->transfer.outcome.duration / 86400.0, r->alone_duration / 86400.0, r->transfer.states.back()[5], r->power,
        r->rate / deg, r->acceleration / deg, r->pointing, coasting, nodes, r->coast_pointing );
    for ( const auto& w : r->steps )
    {
        std::println(
            "{}: width {}: {:.5f} days (alone {:.5f}), {:.4f} kg, {} iterations", label, w.width, w.duration / 86400.0,
            w.alone_duration / 86400.0, w.mass, w.iterations );
    }
}

TEST_CASE( "The transfer and the attitude together: the benchmark's size (spec 0029)", "[problem][attitude][joint][.]" )
{
    // The size: LUNORBIT_ATTITUDE_K costate nodes, LUNORBIT_ATTITUDE_N intervals (2 N + 1 design points),
    // LUNORBIT_ATTITUDE_M attitude intervals a revolution (2 M points); by default 16 nodes,
    // 61 points, 64 a revolution (39 101 unknowns).
    const auto read = []( const char* name, std::size_t fallback )
    {
        const char* v = std::getenv( name ); // NOLINT(concurrency-mt-unsafe): read once, no threads yet
        return v != nullptr ? std::stoul( v ) : fallback;
    };
    auto s = gto_to_geo(
        read( "LUNORBIT_ATTITUDE_K", 16 ), read( "LUNORBIT_ATTITUDE_N", 30 ), read( "LUNORBIT_ATTITUDE_M", 32 ) );
    s.limits = pr::AttitudeLimits{ .rate = 0.04 * deg, .acceleration = 1e-4 * deg };
    // The split: the transfer alone, the points' attitudes alone, one evaluation of the Jacobian and of the Hessian,
    // then the joint solve's iterations, factors and their seconds.
    const auto seconds = []( const auto& f )
    {
        const auto t0 = std::chrono::steady_clock::now();
        f();
        return std::chrono::duration< double >( std::chrono::steady_clock::now() - t0 ).count();
    };
    std::expected< pr::CollocationResult, lunorbit::Error > alone = std::unexpected{ lunorbit::Error{} };
    const double t_alone = seconds( [&] { alone = pr::collocated_transfer( s.transfer ); } );
    REQUIRE( alone );
    std::expected< pr::AttitudeTransferProblem, lunorbit::Error > start = std::unexpected{ lunorbit::Error{} };
    const double t_first = seconds( [&] { start = pr::attitude_transfer_problem( s, *alone ); } );
    REQUIRE( start );
    const auto& p = start->problem;
    Eigen::VectorXd y = Eigen::VectorXd::Constant( static_cast< Eigen::Index >( p.constraints.size() ), 1e-3 );
    std::expected< pr::SparseEvaluation, lunorbit::Error > e = std::unexpected{ lunorbit::Error{} };
    std::expected< pr::SparseMatrix, lunorbit::Error > w = std::unexpected{ lunorbit::Error{} };
    const double t_j = seconds( [&] { e = p.derivatives( start->z ); } );
    const double t_h = seconds( [&] { w = p.hessian( start->z, 1.0, y ); } );
    REQUIRE( e );
    REQUIRE( w );
    std::expected< pr::SqpResult, lunorbit::Error > r = std::unexpected{ lunorbit::Error{} };
    pr::SqpOptions options = pr::attitude_transfer_options();
    options.threads = static_cast< int >( read( "LUNORBIT_ATTITUDE_THREADS", 1 ) ); // LUNOPT's factor's threads
    const double t_solve = seconds( [&] { r = pr::minimise_sparse( p, start->z, options ); } );
    REQUIRE( r );
    std::println(
        "benchmark: {} unknowns, {} rows, the Jacobian's {} entries, the Hessian's {}; the transfer alone {:.2f} s, "
        "the "
        "points' attitudes alone {:.2f} s; one Jacobian {:.3f} s, one Hessian {:.3f} s; the joint solve {} iterations "
        "in {:.1f} s, {} factors in {:.1f} s ({} Jacobians, {} Hessians), stop {}; objective {:.12e}, stationarity "
        "{:.2e}",
        start->z.size(), p.constraints.size(), e->jacobian.nonZeros(), w->nonZeros(), t_alone, t_first, t_j, t_h,
        r->iterations, t_solve, r->counters.factors, r->counters.factor_seconds, r->counters.jacobians,
        r->counters.hessians, pr::stop_name( r->stop ), r->f, r->stationarity );
}

} // namespace lunorbit_unity_id
