// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// The regression tests' features on small setups, for the Debug and sanitizer presets (unit tests are simple and
// fast, so that those presets check the code itself; the tests tagged [regression] run in the release preset only).
// Spec 0028: a flight on J2 of the fastest transfer by single
// shooting and of a given arrival with the fraction free (tests 13, 50), the optimum's sensitivity (test 38), phases
// and the overshoot (tests 40, 41), multiple shooting (test 42), a start given by its elements and ranged targets
// (tests 46, 47), the hybrid transfer (tests 48, 49), a design with eclipses flown in the Earth's shadow (test 61),
// path constraints (tests 65, 66). Spec 0029: one revolution's attitude with coasts and with the zone about the Sun's
// line (tests 8, 14), the transfer and the attitude together (tests 5 to 13). Each on a raise of 40 km in about three
// days, few nodes and intervals, the partials against central differences on a sample of columns; seconds each in the
// Debug presets (about a minute together), a few seconds together optimised.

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
#include <utility>
#include <vector>

#include <Eigen/Core>
#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/averaged.hpp"
#include "lunorbit/dynamics/eckstein_ustinov.hpp"
#include "lunorbit/dynamics/elements.hpp"
#include "lunorbit/dynamics/equinoctial.hpp"
#include "lunorbit/dynamics/host/mean_elements.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/low_precision_bodies.hpp"
#include "lunorbit/problem/host/attitude.hpp"
#include "lunorbit/problem/host/attitude_transfer.hpp"
#include "lunorbit/problem/host/collocation.hpp"
#include "lunorbit/problem/host/hybrid.hpp"
#include "lunorbit/problem/host/phases.hpp"
#include "lunorbit/problem/host/shooting.hpp"
#include "lunorbit/problem/host/transfer.hpp"
#include "lunorbit/time_frames/host/epoch_text.hpp"

namespace lunorbit_unity_id
{

namespace
{

namespace dyn = lunorbit::dynamics;
namespace pr = lunorbit::problem;
namespace tf = lunorbit::time_frames;
using Tdb = tf::Epoch< tf::TimeScale::TDB >;

constexpr double mu = 398600.4415;
constexpr double pi = std::numbers::pi;
constexpr double deg = pi / 180.0;
constexpr double radius = 6378.137;
constexpr double earth_j2 = 1.0826359e-3;
constexpr double mass = 150.0;

// The small raise: 500 km to 540 km and 53 to 53.05 deg, the node at 30 deg (spec 0028's case 1, 150 kg, 15 mN,
// 1500 s, cut to about three days); J2, 32 points a revolution (smooth laws on circles: exact well before 64, spec
// 0028 test 3).
pr::TransferSetup small_raise( std::size_t nodes = 2 )
{
    const double t = std::tan( 26.5 * deg );
    pr::TransferSetup s{ .model = { .mu = mu,
                                    .j2 = earth_j2,
                                    .radius = radius,
                                    .thrust = 1.5e-5,
                                    .exhaust = 9.80665e-3 * 1500.0,
                                    .samples = 32 },
                         .target = { .a = radius + 540.0, .i = 53.05 * deg },
                         .nodes = nodes };
    s.x0 << radius + 500.0, 0.0, 0.0, t * std::cos( 30.0 * deg ), t * std::sin( 30.0 * deg ), mass;
    return s;
}

double semi_major_axis( const dyn::AveragedState< double >& x )
{
    return x[0] / ( 1.0 - x[1] * x[1] - x[2] * x[2] );
}

double node_of( const dyn::AveragedState< double >& x )
{
    return std::atan2( x[4], x[3] );
}

// A small transfer by collocation, converged and met.
pr::CollocationResult collocated( const pr::CollocationSetup& s, const std::string& label )
{
    const auto clock = std::chrono::steady_clock::now();
    auto r = pr::collocated_transfer( s );
    INFO( ( r ? std::string{} : r.error().message ) );
    REQUIRE( r );
    std::println(
        "{}: {:.4f} days, {:.4f} kg, {} iterations, {:.2f} s", label, r->outcome.duration / 86400.0,
        r->outcome.propellant, r->sqp.iterations,
        std::chrono::duration< double >( std::chrono::steady_clock::now() - clock ).count() );
    CHECK( r->sqp.converged );
    CHECK( r->sqp.met );
    return std::move( *r );
}

// Spec 0028 test 19's measure on a sample of the columns (every `stride`-th and the last): the Jacobian's entries
// against central differences of the values, each against its row's largest; the gradient of the objective against
// its largest entry; the Hessian of sigma f + y^T g against differences of its gradient, against its largest entry.
// The objective's own differences at 1e-4 with one Richardson step: a minimum time's f is the duration in seconds,
// 1e5 times its gradient, and differences at 1e-6 lose eps |f| / h = 5e-5 of it to rounding.
struct Partials
{
    double jacobian{ 0.0 };
    double gradient{ 0.0 };
    double hessian{ 0.0 };
    std::size_t columns{ 0 };
};

Partials sampled_partials( const pr::SparseProblem& p, const Eigen::VectorXd& z, Eigen::Index stride )
{
    const auto e = p.derivatives( z );
    REQUIRE( e );
    const Eigen::MatrixXd j = Eigen::MatrixXd( e->jacobian );
    const auto f = p.objective( z );
    REQUIRE( f );
    const Eigen::VectorXd gradient = f->gradient;
    Eigen::VectorXd y( j.rows() );
    for ( Eigen::Index i = 0; i < y.size(); ++i )
    {
        y[i] = std::cos( 0.9 * static_cast< double >( i ) );
    }
    const double sigma = 0.7;
    const auto w = p.hessian( z, sigma, y );
    REQUIRE( w );
    const Eigen::MatrixXd lower = Eigen::MatrixXd( *w );
    const Eigen::MatrixXd full = Eigen::MatrixXd( lower.selfadjointView< Eigen::Lower >() );
    Partials out;
    for ( Eigen::Index k = 0; k < z.size(); ++k )
    {
        if ( k % stride != 0 && k + 1 != z.size() )
        {
            continue;
        }
        ++out.columns;
        const double h = 1e-6 * std::max( 1.0, std::fabs( z[k] ) );
        Eigen::VectorXd plus = z;
        Eigen::VectorXd minus = z;
        plus[k] += h;
        minus[k] -= h;
        const auto gp = p.values( plus );
        const auto gm = p.values( minus );
        REQUIRE( gp );
        REQUIRE( gm );
        const Eigen::VectorXd column = ( *gp - *gm ) / ( 2.0 * h );
        for ( Eigen::Index i = 0; i < j.rows(); ++i )
        {
            const double size = std::max( j.row( i ).cwiseAbs().maxCoeff(), 1e-12 );
            out.jacobian = std::max( out.jacobian, std::fabs( column[i] - j( i, k ) ) / size );
        }
        const auto fp = p.objective( plus );
        const auto fm = p.objective( minus );
        REQUIRE( fp );
        REQUIRE( fm );
        const auto central = [&]( double step )
        {
            Eigen::VectorXd up = z;
            Eigen::VectorXd down = z;
            up[k] += step;
            down[k] -= step;
            return ( p.objective( up )->f - p.objective( down )->f ) / ( 2.0 * step );
        };
        const double coarse = 1e-4 * std::max( 1.0, std::fabs( z[k] ) );
        const double df = ( 4.0 * central( 0.5 * coarse ) - central( coarse ) ) / 3.0;
        out.gradient = std::max(
            out.gradient, std::fabs( df - gradient[k] ) / std::max( gradient.cwiseAbs().maxCoeff(), 1e-300 ) );
        const auto ep = p.derivatives( plus );
        const auto em = p.derivatives( minus );
        REQUIRE( ep );
        REQUIRE( em );
        const Eigen::VectorXd lagrangian =
            ( sigma * ( fp->gradient - fm->gradient ) + ep->jacobian.transpose() * y - em->jacobian.transpose() * y ) /
            ( 2.0 * h );
        out.hessian = std::max( out.hessian, ( lagrangian - full.col( k ) ).cwiseAbs().maxCoeff() );
    }
    out.hessian /= std::max( full.cwiseAbs().maxCoeff(), 1e-300 );
    return out;
}

// z moved off a first guess (so that every term is exercised): each unknown by 1e-4 of itself, at least 1e-4.
Eigen::VectorXd moved_off( Eigen::VectorXd z )
{
    for ( Eigen::Index k = 0; k < z.size(); ++k )
    {
        z[k] += 1e-4 * std::max( 1.0, std::fabs( z[k] ) ) * std::sin( 1.7 * static_cast< double >( k ) );
    }
    return z;
}

// Spec 0028 test 25's flights start on 2026-01-02.
Tdb flight_start()
{
    return tf::parse_epoch< tf::TimeScale::TDB >( "2026-01-02T00:00:00 TDB" ).value();
}

const dyn::Model& j2_model()
{
    static const dyn::Model m = []
    {
        dyn::ModelDescription d;
        d.bodies = { { .name = "Earth", .naif_id = 399, .gm = mu, .radius = radius, .j2 = earth_j2 } };
        d.dynamics = { .name = "J2",
                       .center = "Earth",
                       .forces = { dyn::PointMass{ .body = "Earth" }, dyn::ZonalJ2{ .body = "Earth" } } };
        return dyn::build( std::move( d ) ).value();
    }();
    return m;
}

// Test 61's model: point mass and J2 with the Earth's shadow (the Sun's radiation pressure's occultation, its pull
// negligible), over ten days from the flights' start.
const dyn::Model& shadow_model()
{
    static const dyn::Model m = []
    {
        dyn::ModelDescription d;
        d.ephemerides = { LUNORBIT_DE432S_PATH };
        d.parameters = { { .name = "Cr", .value = 1.0 } };
        d.bodies = { { .name = "Earth",
                       .naif_id = 399,
                       .gm = mu,
                       .radius = radius,
                       .j2 = earth_j2,
                       .shape = dyn::ShapeDescription{ .equatorial_radius = radius, .flattening = 0.0 } },
                     { .name = "Sun",
                       .naif_id = 10,
                       .gm = 132712440041.93938,
                       .shape = dyn::ShapeDescription{ .equatorial_radius = 695700.0, .flattening = 0.0 } } };
        d.dynamics = { .name = "shadow",
                       .center = "Earth",
                       .span = dyn::SpanDescription{ .start = flight_start() - tf::Duration::from_days( 1 ),
                                                     .end = flight_start() + tf::Duration::from_days( 10 ) },
                       .forces = { dyn::PointMass{ .body = "Earth" }, dyn::ZonalJ2{ .body = "Earth" },
                                   dyn::SolarRadiationPressure{ .body = "Sun",
                                                                .scale = "Cr",
                                                                .area = 1e-12,
                                                                .mass = mass,
                                                                .cr = 1.0,
                                                                .occulters = { "Earth" } } } };
        return dyn::build( std::move( d ) ).value();
    }();
    return m;
}

} // namespace

TEST_CASE( "The optimum's sensitivity on a small raise (spec 0028 test 38, small)", "[problem][transfer][sensitivity]" )
{
    // The arrival fixed at the fastest's, the fraction free: the sensitivity of the final mass to the start's p against
    // re-solves either side.
    auto s = small_raise();
    s.model.fraction = 0.8;
    const auto fastest = collocated( pr::CollocationSetup{ .transfer = s, .intervals = 4 }, "38 small: the fastest" );
    pr::TransferSetup timed = s;
    timed.duration = fastest.outcome.duration;
    timed.fraction = pr::FractionForm::One;
    timed.fraction_min = 0.5;
    timed.target.tolerance_a *= 1e-3;
    timed.target.tolerance_e *= 1e-3;
    timed.target.tolerance_i *= 1e-3;
    const pr::CollocationSetup base{ .transfer = timed,
                                     .intervals = 4,
                                     .guess_nodes = fastest.nodes,
                                     .guess_duration = fastest.outcome.duration,
                                     .guess_fractions = { 0.8 } };
    const auto r = pr::collocated_transfer( base, { .optimality = 1e-9 } );
    REQUIRE( r );
    REQUIRE( r->sqp.converged );
    const auto sens = pr::collocation_sensitivity( base, *r );
    INFO( ( sens ? std::string{} : sens.error().message ) );
    REQUIRE( sens );
    CHECK( sens->residual < 1e-8 );
    CHECK( sens->duration.cwiseAbs().maxCoeff() == 0.0 );
    const double h = 0.05; // [km] of p
    std::array< double, 2 > end_mass{};
    for ( const int side : { 0, 1 } )
    {
        pr::CollocationSetup moved = base;
        moved.transfer.x0[0] += side == 0 ? h : -h;
        moved.guess_nodes = r->nodes;
        moved.guess_duration = r->outcome.duration;
        moved.guess_fractions = r->fractions;
        const auto again = pr::collocated_transfer( moved, { .optimality = 1e-9 } );
        REQUIRE( again );
        REQUIRE( again->sqp.converged );
        end_mass[static_cast< std::size_t >( side )] = again->outcome.end[5];
    }
    const double resolved = ( end_mass[0] - end_mass[1] ) / ( 2.0 * h );
    std::println(
        "38 small: d final mass / d p {:+.7e} kg/km, re-solves {:+.7e}; the KKT residual {:.1e}",
        sens->states.back()( 5, 0 ), resolved, sens->residual );
    CHECK( std::fabs( sens->states.back()( 5, 0 ) - resolved ) < 1e-4 * std::fabs( resolved ) + 1e-9 );
}

TEST_CASE( "Phases on a small raise (spec 0028 test 40, small)", "[problem][transfer][phases]" )
{
    auto s = small_raise();
    s.model.fraction = 0.8;
    // One phase is the lone transfer, to the bit.
    {
        const auto lone = collocated( pr::CollocationSetup{ .transfer = s, .intervals = 2 }, "40 small: alone" );
        const Eigen::VectorXd guess = pr::transfer_guess( s );
        pr::PhaseSetup phase{
            .model = s.model, .nodes = s.nodes, .intervals = 2, .guess_duration = guess[guess.size() - 1]
        };
        for ( std::size_t j = 0; j < s.nodes; ++j )
        {
            const auto at = static_cast< Eigen::Index >( 4 * j );
            dyn::Costates< double > c;
            c << s.gauge, guess[at], guess[at + 1], guess[at + 2], guess[at + 3];
            phase.guess_nodes.push_back( c );
        }
        const auto one = pr::collocated_phases(
            pr::PhasedSetup{ .x0 = s.x0, .target = s.target, .phases = { phase }, .integration = s.integration } );
        REQUIRE( one );
        REQUIRE( one->sqp.z.size() == lone.sqp.z.size() );
        CHECK( ( one->sqp.z - lone.sqp.z ).cwiseAbs().maxCoeff() == 0.0 );
    }
    // The partials of a thrust phase with one fraction free, a coast and a thrust phase down, the total given; and of
    // two thrust phases, the second's fraction joined to the first's (revision 21); the target drifting.
    {
        auto t = s;
        t.target.raan = 30.0 * deg;
        t.target.node_rate = pr::j2_rates( t.model, t.target.a, 0.0, t.target.i ).node;
        const dyn::Costates< double > up{ 1.0, 0.0, 0.0, 0.1, 0.1 };
        const dyn::Costates< double > down{ -1.0, 0.0, 0.0, 0.05, 0.05 };
        pr::PhaseSetup rising{
            .model = t.model, .nodes = 2, .intervals = 2, .guess_nodes = { up, up }, .guess_duration = 3.0 * 86400.0
        };
        rising.fraction = pr::FractionForm::One;
        rising.fraction_min = 0.5;
        const pr::PhaseSetup coast{ .model = t.model, .nodes = 0, .intervals = 2, .guess_duration = 0.5 * 86400.0 };
        const pr::PhaseSetup falling{
            .model = t.model, .nodes = 2, .intervals = 2, .guess_nodes = { down, down }, .guess_duration = 0.5 * 86400.0
        };
        pr::PhaseSetup joined = rising;
        joined.guess_duration = 0.5 * 86400.0;
        joined.fraction_joined = true;
        for ( const auto& [name, phased] :
              { std::pair{ "up with one fraction free, a coast, down; the total given",
                           pr::PhasedSetup{ .x0 = t.x0,
                                            .target = t.target,
                                            .phases = { rising, coast, falling },
                                            .duration = 4.5 * 86400.0 } },
                std::pair{
                    "up twice, the second's fraction joined to the first's; the total given",
                    pr::PhasedSetup{
                        .x0 = t.x0, .target = t.target, .phases = { rising, joined }, .duration = 3.5 * 86400.0 } } } )
        {
            const auto data = pr::detail::phases_impl::phased_of( phased );
            INFO( ( data ? std::string{} : data.error().message ) );
            REQUIRE( data );
            const auto start = pr::detail::phases_impl::start( **data );
            REQUIRE( start );
            const Partials r = sampled_partials( pr::phased_problem( *data ), moved_off( *start ), 5 );
            std::println(
                "40 small: {}: {} columns: the Jacobian within {:.1e}, the gradient {:.1e}, the Hessian {:.1e}", name,
                r.columns, r.jacobian, r.gradient, r.hessian );
            CHECK( r.jacobian < 1e-6 );
            CHECK( r.gradient < 1e-6 );
            CHECK( r.hessian < 1e-5 );
        }
    }
}

TEST_CASE( "The overshoot on a small raise (spec 0028 test 41, small)", "[problem][transfer][phases]" )
{
    // The node's miss by (49)'s arithmetic against the direct transfer's arrival, and the overshoot's setup to a plane
    // ahead of it with a coast at the top (a total given: up, the coast, down); its solve is test 40's (phases).
    auto s = small_raise();
    s.model.fraction = 0.8;
    {
        auto t = s;
        const auto rates = pr::j2_rates( t.model, t.target.a, 0.0, t.target.i );
        const auto free =
            collocated( pr::CollocationSetup{ .transfer = t, .intervals = 4 }, "41 small: the node free" );
        const double arrival = node_of( free.outcome.end ) - rates.node * free.outcome.duration;
        t.target.node_rate = rates.node;
        t.target.raan = arrival;
        const auto level = pr::node_miss( t );
        REQUIRE( level );
        t.target.raan = arrival + 0.02 * deg;
        const auto ahead = pr::node_miss( t );
        REQUIRE( ahead );
        std::println(
            "41 small: the arithmetic's miss {:+.5f} deg at the arrival, {:+.5f} deg 0.02 deg ahead", *level / deg,
            *ahead / deg );
        // The arithmetic (Edelbaum's legs) against the collocation's optimum: within a tenth of a node's drift a day.
        CHECK( std::fabs( *level ) < 0.01 * deg );
        CHECK( std::fabs( *ahead - *level + 0.02 * deg ) < 1e-9 );
        const double total = free.outcome.duration + 3.0 * 86400.0;
        const auto o = pr::overshoot( t, 2, 86400.0, total );
        INFO( ( o ? std::string{} : o.error().message ) );
        REQUIRE( o );
        std::println(
            "41 small: the overshoot to {:.2f} km above the target, a coast of {:.3f} days", o->top - t.target.a,
            o->hold / 86400.0 );
        // Up to a top above the target, a coast there for the rest of the total, down: the total given.
        CHECK( o->miss == *ahead );
        CHECK( o->top > t.target.a );
        CHECK( o->hold > 0.0 );
        CHECK( o->setup.duration == total );
        REQUIRE( o->setup.phases.size() == 3 );
        CHECK( o->setup.phases[0].nodes == 2 );
        CHECK( o->setup.phases[1].nodes == 0 );
        CHECK( o->setup.phases[1].model.thrust == 0.0 );
        CHECK( o->setup.phases[2].guess_nodes.front()[0] == -1.0 ); // the gauge: down
        // At the least time (no total): one phase, one law up and down of 2 K - 1 nodes.
        const auto fastest = pr::overshoot( t, 2, 86400.0 );
        REQUIRE( fastest );
        REQUIRE( fastest->setup.phases.size() == 1 );
        CHECK( fastest->setup.phases[0].nodes == 3 );
        CHECK( fastest->hold == 0.0 );
        // A total too short for up and down is refused; so is a plane the direct transfer does not pass.
        CHECK( !pr::overshoot( t, 2, 86400.0, 0.5 * free.outcome.duration ) );
        t.target.raan = arrival - 0.02 * deg;
        CHECK( !pr::overshoot( t, 2, 86400.0, total ) );
    }
}

TEST_CASE( "Multiple shooting on a small raise (spec 0028 test 42, small)", "[problem][transfer][shooting]" )
{
    // On a fixed step sequence (every step h_max: the frozen steps' derivatives the map's own): the partials, then the
    // optimum against the collocation's.
    auto s = small_raise();
    s.model.fraction = 0.8;
    s.model.samples = 8;
    s.integration = { .rtol = 1.0, .atol = 1.0, .h_max = 1.0 / 4.0, .h_initial = 1.0 / 4.0 };
    auto clock = std::chrono::steady_clock::now();
    {
        const auto start = pr::shooting_start( pr::ShootingSetup{ .transfer = s, .segments = 2 } );
        INFO( ( start ? std::string{} : start.error().message ) );
        REQUIRE( start );
        const Partials r = sampled_partials( pr::shooting_problem( start->data ), moved_off( start->z ), 4 );
        std::println(
            "42 small: fixed steps, {} columns: the Jacobian within {:.1e}, the gradient {:.1e}, the Hessian {:.1e}; "
            "{:.2f} s",
            r.columns, r.jacobian, r.gradient, r.hessian,
            std::chrono::duration< double >( std::chrono::steady_clock::now() - clock ).count() );
        CHECK( r.jacobian < 1e-8 );
        CHECK( r.gradient < 1e-6 );
        CHECK( r.hessian < 1e-6 );
    }
    const auto c = collocated( pr::CollocationSetup{ .transfer = s, .intervals = 4 }, "42 small: the collocation" );
    clock = std::chrono::steady_clock::now();
    const auto m = pr::shot_transfer( pr::ShootingSetup{ .transfer = s, .segments = 1 }, { .optimality = 1e-4 } );
    INFO( ( m ? std::string{} : m.error().message ) );
    REQUIRE( m );
    std::println(
        "42 small: multiple shooting {:.9f} days ({:+.1e} of the collocation's), {} iterations, {:.2f} s",
        m->outcome.duration / 86400.0, m->outcome.duration / c.outcome.duration - 1.0, m->sqp.iterations,
        std::chrono::duration< double >( std::chrono::steady_clock::now() - clock ).count() );
    CHECK( m->sqp.converged );
    CHECK( m->sqp.met );
    // The two transcriptions' errors: 4 fixed steps against 4 intervals.
    CHECK( std::fabs( m->outcome.duration / c.outcome.duration - 1.0 ) < 1e-4 );
}

TEST_CASE( "The hybrid transfer on a small raise (spec 0028 tests 48, 49, small)", "[problem][transfer][hybrid]" )
{
    // (60), (61): the first two hours (1.3 revolutions) flown on point mass and J2 from the osculating state of the
    // mean start, the rest averaged; (62): the same as one problem (its flights on steps of four minutes), its join's
    // partials against differences.
    const auto f = j2_model().dynamics();
    auto s = small_raise();
    s.model.fraction = 0.8;
    const Tdb t0 = flight_start();
    const auto start = dyn::coasting_state( f, t0, lunorbit::Vec< double, 5 >{ s.x0.head< 5 >() }, 0.0, mu );
    REQUIRE( start );
    const pr::HybridSetup hs{ .transfer = s,
                              .epoch = t0,
                              .x0 = start->x,
                              .horizon = 2.0 * 3600.0,
                              .horizon_nodes = 2,
                              .horizon_intervals = 2,
                              .intervals = 2,
                              .fixed_step = 240.0 };
    // Option 2 starts from option 1 (hybrid_transfer), which it carries.
    auto clock = std::chrono::steady_clock::now();
    const auto joint = pr::joint_transfer( f, hs, { .optimality = 1e-4 } );
    INFO( ( joint ? std::string{} : joint.error().message ) );
    REQUIRE( joint );
    const auto& h = joint->first;
    std::println(
        "48 small: agreed {} in {} solves, {:.6f} days, agreement {:.1e}; both options {:.2f} s", h.agreed,
        h.steps.size(), h.design.outcome.duration / 86400.0, h.steps.back().agreement,
        std::chrono::duration< double >( std::chrono::steady_clock::now() - clock ).count() );
    CHECK( h.agreed );
    CHECK( h.design.sqp.met );
    CHECK( h.steps.back().agreement <= 1e-7 );
    std::println(
        "49 small: option 1 {:.9f} days, option 2 {:.9f} days; {} iterations, converged {}, met {}",
        joint->first.design.outcome.duration / 86400.0, joint->duration / 86400.0, joint->sqp.iterations,
        joint->sqp.converged, joint->sqp.met );
    CHECK( joint->sqp.converged );
    CHECK( joint->sqp.met );
    CHECK( joint->duration <= joint->first.design.outcome.duration + 1.0 );
    // The join's rows (its first six) on the horizon's unknowns against central differences, at option 1's point.
    clock = std::chrono::steady_clock::now();
    const auto jp = pr::joint_problem( f, hs, joint->first );
    REQUIRE( jp );
    const auto e = jp->problem.derivatives( jp->z );
    REQUIRE( e );
    const Eigen::MatrixXd jac = Eigen::MatrixXd( e->jacobian );
    double worst = 0.0;
    for ( Eigen::Index k = 0; k < jp->data->horizon_unknowns(); ++k )
    {
        Eigen::VectorXd plus = jp->z;
        Eigen::VectorXd minus = jp->z;
        plus[k] += 3e-4;
        minus[k] -= 3e-4;
        const auto gp = jp->problem.values( plus );
        const auto gm = jp->problem.values( minus );
        REQUIRE( gp );
        REQUIRE( gm );
        const Eigen::VectorXd column = ( *gp - *gm ).head< 6 >() / 6e-4;
        worst = std::max(
            worst, ( column - jac.col( k ).head< 6 >() ).cwiseAbs().maxCoeff() /
                       std::max( jac.col( k ).head< 6 >().cwiseAbs().maxCoeff(), 1e-12 ) );
    }
    std::println(
        "49 small: the join's partials within {:.1e} of central differences, {:.2f} s", worst,
        std::chrono::duration< double >( std::chrono::steady_clock::now() - clock ).count() );
    CHECK( worst < 1e-5 );
}

TEST_CASE(
    "A small raise with eclipses flown in the Earth's shadow (spec 0028 test 61, small)",
    "[problem][transfer][shadow]" )
{
    // Designed with the engine off in the Earth's shadow (2026-01-02: a third of each revolution), flown on J2 with the
    // shadow: the flight follows the design; a design with eclipses refuses a flight without the shadow.
    auto s = small_raise();
    s.model.bodies = dyn::AveragedBodies{ .epoch = ( flight_start() - dyn::j2000() ).to_seconds() };
    s.model.eclipses = true;
    s.model.samples = 64; // the shadow's edge: at 32 the design drifts 1.3 % of the raise from its flight, at 64 0.24 %
    const auto designed =
        collocated( pr::CollocationSetup{ .transfer = s, .intervals = 4 }, "61 small: with eclipses" );
    const auto f = shadow_model().dynamics();
    const auto start =
        dyn::coasting_state( f, flight_start(), lunorbit::Vec< double, 5 >{ s.x0.head< 5 >() }, 0.0, mu );
    REQUIRE( start );
    const auto flight = pr::flown_transfer( f, s, designed.nodes, designed.outcome.duration, flight_start(), start->x );
    INFO( ( flight ? std::string{} : flight.error().message ) );
    REQUIRE( flight );
    REQUIRE( flight->revolutions.size() > 2 );
    double worst = 0.0; // [m] of a, the revolutions' means flown against the design
    for ( const auto& rev : flight->revolutions )
    {
        dyn::AveragedState< double > y = rev.designed;
        y.head< 5 >() = rev.flown;
        worst = std::max( worst, std::fabs( semi_major_axis( y ) - semi_major_axis( rev.designed ) ) * 1e3 );
    }
    const double raised = ( semi_major_axis( designed.outcome.end ) - s.x0[0] ) * 1e3;
    std::println(
        "61 small: {} revolutions flown, a within {:.1f} m of the design ({:.1e} of the raise)",
        flight->revolutions.size(), worst, worst / raised );
    CHECK( worst < 0.01 * raised );
    const auto refused = pr::flown_transfer(
        j2_model().dynamics(), s, designed.nodes, designed.outcome.duration, flight_start(), start->x );
    REQUIRE( !refused );
    CHECK( refused.error().message.find( "shadow" ) != std::string::npos );
}

namespace
{

// Spec 0029 test 3's design point (a circle at 500 km, 53 deg, the tangential law) with 8 intervals: the Sun 2 deg off
// the plane along the node's line.
pr::AttitudeSetup raise_point()
{
    pr::AttitudeSetup s{ .model = { .mu = mu, .radius = radius, .thrust = 1.5e-5, .exhaust = 9.80665e-3 * 1500.0 },
                         .intervals = 8 };
    const double t = std::tan( 26.5 * deg );
    const double node = 30.0 * deg;
    s.x << radius + 500.0, 0.0, 0.0, t * std::cos( node ), t * std::sin( node ), mass;
    s.lambda << 1.0, 0.0, 0.0, 0.0, 0.0;
    const lunorbit::Vec3d line{ std::cos( node ), std::sin( node ), 0.0 };
    const lunorbit::Vec3d normal{ std::sin( 53.0 * deg ) * std::sin( node ), -std::sin( 53.0 * deg ) * std::cos( node ),
                                  std::cos( 53.0 * deg ) };
    s.sun = std::cos( 2.0 * deg ) * line + std::sin( 2.0 * deg ) * normal;
    return s;
}

} // namespace

TEST_CASE(
    "One revolution's attitude with coasts and with the zone: the partials (spec 0029 tests 8, 14, small)",
    "[problem][attitude][coasts]" )
{
    // 8: the thrust on for 0.8 of the revolution, +Z free on the coasts (19), (20); 14: the engine off within 10 deg of
    // the Sun's line (spec 0028 (85)), the Sun at 2027-01-01's.
    auto coasts = raise_point();
    coasts.fraction = 0.8;
    coasts.limits = { .rate = 0.1 * deg, .acceleration = 2e-4 * deg };
    auto zone = raise_point();
    zone.model.samples = 256;
    zone.model.bodies.epoch = 9861.5 * 86400.0;
    zone.model.sun_exclusion = 10.0 * deg;
    zone.sun.reset();
    zone.sun_at_epoch = true;
    for ( const auto& [name, s] : { std::pair{ "coasts", coasts }, std::pair{ "the zone", zone } } )
    {
        const auto start = pr::attitude_problem( s );
        INFO( ( start ? std::string{} : start.error().message ) );
        REQUIRE( start );
        const Partials r = sampled_partials( start->problem, moved_off( start->z ), 1 );
        std::println(
            "8, 14 small: {}: {} columns: the Jacobian within {:.1e}, the gradient {:.1e}, the Hessian {:.1e}", name,
            r.columns, r.jacobian, r.gradient, r.hessian );
        CHECK( r.jacobian < 1e-6 );
        CHECK( r.gradient < 1e-6 );
        CHECK( r.hessian < 1e-6 );
        const auto solved = pr::attitude_over_revolution( s );
        REQUIRE( solved );
        CHECK( solved->sqp.converged );
        CHECK( solved->mesh_pointing < 1e-4 );
        CHECK(
            solved->pointing < 1.5 * lunorbit::dynamics::mesh_cone(
                                         solved->accelerations.size() / 2 ) ); // (30): the midpoints within the cone
    }
}

namespace
{

// The small raise's transfer with each design point's revolution in 4 intervals: 2 intervals of the transfer (5
// design points), the Sun fixed at 2027-01-01's. With a quarter of a revolution between the mesh points the Hermite
// interpolant cannot stay within the default cone of the law at the midpoints (30), and the joint solve would change
// the law to help it (the transfer 1.3 % longer): the cone is 0.2 rad here.
pr::AttitudeTransferSetup small_joint()
{
    const double epoch = 9861.5 * 86400.0; // 2027-01-01 00:00 TDB [s past J2000.0]
    return pr::AttitudeTransferSetup{ .transfer = pr::CollocationSetup{ .transfer = small_raise( 2 ), .intervals = 2 },
                                      .intervals = 4,
                                      .limits = pr::AttitudeLimits{ .rate = 0.1 * deg, .acceleration = 2e-4 * deg },
                                      .cone = 0.2,
                                      .sun =
                                          lunorbit::Vec3d{ dyn::low_precision_sun( epoch / ( 86400.0 * 36525.0 ) ) } };
}

} // namespace

TEST_CASE(
    "The transfer and the attitude together on a small raise: the partials (spec 0029 tests 5, 13, small)",
    "[problem][attitude][joint]" )
{
    // 5: the thrust on throughout; 13: a fraction 0.8 by the effectivity (the switch through the costates, (22)); the
    // eclipses with a free fraction a node (23), the arrival 1.3 times the fastest's; the zone about the Sun's line,
    // 40 deg wide (27). At the transfer's first guess (the joint problem takes any of its unknowns), the points'
    // attitudes from increment 1's first guess (9).
    struct Case
    {
        const char* name{ nullptr };
        pr::AttitudeTransferSetup setup{};
    };
    std::vector< Case > cases{ { .name = "the thrust on", .setup = small_joint() } };
    {
        auto s = small_joint();
        s.transfer.transfer.model.fraction = 0.8;
        s.transfer.transfer.model.placement = dyn::Placement::Effectivity;
        cases.push_back( { .name = "a fraction 0.8 by the effectivity", .setup = s } );
    }
    {
        auto s = small_joint();
        auto& t = s.transfer.transfer;
        t.model.fraction = 0.8;
        t.model.placement = dyn::Placement::Effectivity;
        t.model.bodies.epoch = 9861.5 * 86400.0;
        t.model.eclipses = true;
        t.duration = 3.6 * 86400.0; // 1.3 times the fastest's 2.77 days
        t.fraction = pr::FractionForm::PerNode;
        cases.push_back( { .name = "the eclipses, a free fraction a node", .setup = s } );
    }
    {
        auto s = small_joint();
        s.transfer.transfer.model.bodies.epoch = 9861.5 * 86400.0;
        s.transfer.transfer.model.sun_exclusion = 40.0 * deg;
        cases.push_back( { .name = "the zone", .setup = s } );
    }
    for ( auto& c : cases )
    {
        c.setup.solved_first = false;
        const auto guess = pr::collocation_start( c.setup.transfer );
        REQUIRE( guess );
        pr::CollocationResult alone;
        alone.sqp.z = guess->z;
        const auto start = pr::attitude_transfer_problem( c.setup, alone );
        INFO( ( start ? std::string{} : start.error().message ) );
        REQUIRE( start );
        const Partials r = sampled_partials( start->problem, moved_off( start->z ), 61 );
        std::println(
            "5, 13 small: {}: {} unknowns, {} columns: the Jacobian within {:.1e}, the gradient {:.1e}, the Hessian "
            "{:.1e}",
            c.name, start->z.size(), r.columns, r.jacobian, r.gradient, r.hessian );
        CHECK( r.jacobian < 1e-6 );
        CHECK( r.gradient < 1e-6 );
        CHECK( r.hessian < 1e-6 );
    }
}

TEST_CASE(
    "The transfer and the attitude together on a small raise (spec 0029 tests 6, 10, 12, small)",
    "[problem][attitude][joint]" )
{
    // A fraction 0.8, the switch's widths one after another (25), each point's attitude solved alone first: +Z on the
    // law where the engine thrusts, the limits held; the body (0.1 deg/s) follows the law (the orbit turns at 0.063
    // deg/s): the transfer alone's duration (6), to the joint solve's tolerance.
    {
        auto s = small_joint();
        auto& model = s.transfer.transfer.model;
        model.fraction = 0.8;
        model.placement = dyn::Placement::Effectivity;
        s.widths = { 0.2, 0.1 };
        const auto r = pr::attitude_transfer( s );
        INFO( ( r ? std::string{} : r.error().message ) );
        REQUIRE( r );
        std::println(
            "10, 12 small: {} iterations, {:.5f} days (alone {:.5f}); +Z within {:.1e} rad of the law where it "
            "thrusts, up to {:.1e} on the coasts; at most {:.3f} deg/s",
            r->sqp.iterations, r->transfer.outcome.duration / 86400.0, r->alone_duration / 86400.0, r->pointing,
            r->coast_pointing, r->rate / deg );
        CHECK( r->sqp.met );
        CHECK( r->mesh_pointing < 1e-4 );
        CHECK( r->pointing < 1.5 * s.cone ); // (30): the midpoints within the cone
        CHECK( r->rate <= s.limits.rate * ( 1.0 + 1e-9 ) );
        CHECK( r->acceleration <= s.limits.acceleration * ( 1.0 + 1e-9 ) );
        CHECK( std::fabs( r->transfer.outcome.duration - r->alone_duration ) < 1e-5 * r->alone_duration );
        REQUIRE( r->steps.size() == 2 );
        CHECK( r->steps[1].duration == r->transfer.outcome.duration );
        CHECK( std::fabs( r->steps[1].duration - r->steps[0].duration ) < 1e-3 * r->steps[0].duration );
    }
}

TEST_CASE(
    "A start given by its elements and ranged targets: the partials (spec 0028 tests 46, 47, small)",
    "[problem][transfer]" )
{
    // 46 (56): the start's elements as constraints, its node free (the first guess turned to meet the target's drifting
    // plane); 47 (58): a free, i within a range with the node given, e within a range with the perigee given; then e
    // free with the perigee given from a start whose e is free. At the first guesses, moved.
    const double nan = std::numeric_limits< double >::quiet_NaN();
    auto node = small_raise();
    node.target.raan = 30.0 * deg;
    node.target.node_rate = pr::j2_rates( node.model, node.target.a, 0.0, node.target.i ).node;
    node.start = pr::TransferTarget{ .a = node.x0[0],
                                     .e = 0.0,
                                     .i = 53.0 * deg,
                                     .raan = nan,
                                     .tolerance_a = 1e-6,
                                     .tolerance_e = 1e-9,
                                     .tolerance_i = 1e-9 };
    auto ranged = small_raise();
    ranged.target = pr::TransferTarget{ .a = nan,
                                        .e = nan,
                                        .i = nan,
                                        .aop = 90.0 * deg,
                                        .raan = 20.0 * deg,
                                        .a_min = nan,
                                        .a_max = nan,
                                        .e_min = 0.01,
                                        .e_max = 0.05,
                                        .i_min = 52.0 * deg,
                                        .i_max = 54.0 * deg };
    auto eccentric = small_raise();
    eccentric.target.e = nan;
    eccentric.target.aop = 90.0 * deg;
    const double rp = radius + 520.0;
    eccentric.x0 << rp * ( 1.0 - 0.0001 ), 0.01 * std::cos( 70.0 * deg ), 0.01 * std::sin( 70.0 * deg ),
        std::tan( 26.5 * deg ) * std::cos( 30.0 * deg ), std::tan( 26.5 * deg ) * std::sin( 30.0 * deg ), mass;
    eccentric.start = pr::TransferTarget{ .a = rp, .e = nan, .i = 53.0 * deg, .raan = 30.0 * deg };
    for ( const auto& [name, s] : { std::pair{ "the start's node free", node }, std::pair{ "ranges", ranged },
                                    std::pair{ "e free at both ends", eccentric } } )
    {
        const auto st = pr::collocation_start( pr::CollocationSetup{ .transfer = s, .intervals = 3 } );
        INFO( ( st ? std::string{} : st.error().message ) );
        REQUIRE( st );
        const Partials r = sampled_partials( pr::collocation_problem( st->data ), moved_off( st->z ), 2 );
        std::println(
            "46, 47 small: {}: {} columns: the Jacobian within {:.1e}, the gradient {:.1e}, the Hessian {:.1e}", name,
            r.columns, r.jacobian, r.gradient, r.hessian );
        CHECK( r.jacobian < 1e-6 );
        CHECK( r.gradient < 1e-6 );
        CHECK( r.hessian < 1e-6 );
    }
}

TEST_CASE( "Small raises flown on J2 (spec 0028 tests 13, 50, small)", "[problem][transfer][flown]" )
{
    // 13: the fastest transfer by single shooting from the averaged start (28) of an osculating state, flown on J2
    // against its averaged arc; 50 (b): a given arrival with the fraction free (the switch of (35) through the law's
    // fraction), flown against its design.
    const auto f = j2_model().dynamics();
    const Tdb t0 = flight_start();
    {
        const dyn::ZonalJ2Field field{ .j2 = earth_j2, .radius = radius };
        const dyn::NonsingularElements< double > mean{
            .a = radius + 500.0, .ex = 0.0, .ey = 0.0, .i = 53.0 * deg, .raan = 30.0 * deg, .lambda = 0.0
        };
        const lunorbit::Vec6d x0 = dyn::analytical_mean_state( mean, mu, field );
        auto s = small_raise();
        s.x0 = pr::averaged_start( x0, mass, s.model );
        const auto d = pr::fastest_transfer( s );
        INFO( ( d ? std::string{} : d.error().message ) );
        REQUIRE( d );
        CHECK( d->sqp.converged );
        const auto averaged = pr::transfer_arc( s, d->sqp.z, t0 );
        REQUIRE( averaged );
        const auto flight = pr::fly_transfer( f, s, d->sqp.z, t0, x0, dyn::Options{ .rtol = 1e-10, .atol = 1e-10 } );
        INFO( ( flight ? std::string{} : flight.error().message ) );
        REQUIRE( flight );
        // The last nodal period's mean against the averaged arc at its middle.
        const auto m = dyn::mean_elements( *flight, mu, flight->end.t - tf::Duration::from_hours( 3 ) );
        REQUIRE( m );
        const auto x = averaged->state( m->epoch );
        REQUIRE( x );
        const double off = std::fabs( m->elements.a - semi_major_axis( *x ) ) * 1e3;
        const double raised = ( s.target.a - semi_major_axis( s.x0 ) ) * 1e3;
        std::println(
            "13 small: {} iterations; flown, a within {:.1f} m of the averaged arc at the end ({:.1e} of the raise)",
            d->sqp.iterations, off, off / raised );
        CHECK( off < 1e-3 * raised );
    }
    {
        auto s = small_raise();
        s.duration = 3.0 * 86400.0; // the fastest's 2.77 days
        s.fraction = pr::FractionForm::One;
        s.fraction_min = 0.5;
        const auto r = collocated( pr::CollocationSetup{ .transfer = s, .intervals = 4 }, "50 small: a given arrival" );
        REQUIRE( r.fractions.size() == 1 );
        CHECK( r.fractions[0] < 1.0 );
        const auto start = dyn::coasting_state( f, t0, lunorbit::Vec< double, 5 >{ s.x0.head< 5 >() }, 0.0, mu );
        REQUIRE( start );
        const auto flight = pr::flown_transfer( f, s, r.nodes, r.outcome.duration, t0, start->x, {}, r.fractions );
        INFO( ( flight ? std::string{} : flight.error().message ) );
        REQUIRE( flight );
        double worst = 0.0;
        for ( const auto& rev : flight->revolutions )
        {
            dyn::AveragedState< double > y = rev.designed;
            y.head< 5 >() = rev.flown;
            worst = std::max( worst, std::fabs( semi_major_axis( y ) - semi_major_axis( rev.designed ) ) * 1e3 );
        }
        const double raised = ( semi_major_axis( r.outcome.end ) - s.x0[0] ) * 1e3;
        std::println(
            "50 small: the fraction {:.4f}; {} revolutions flown, a within {:.1f} m of the design ({:.1e} of the "
            "raise)",
            r.fractions[0], flight->revolutions.size(), worst, worst / raised );
        CHECK( worst < 0.01 * raised );
    }
}

TEST_CASE( "Path constraints on a small raise (spec 0028 tests 65, 66, small)", "[problem][transfer][path]" )
{
    // (82): a floor and a ceiling on the radii, a ceiling on e and a range on i, none reached: the same optimum, no
    // excursion; refused: a constraint without bounds, its bounds the wrong way round, a start outside its range.
    const auto s = small_raise();
    const auto free = collocated( pr::CollocationSetup{ .transfer = s, .intervals = 4 }, "65 small: free" );
    auto bounded = s;
    bounded.path = { pr::PathConstraint{ .function = pr::PathFunction::PerigeeRadius, .min = radius + 450.0 },
                     pr::PathConstraint{ .function = pr::PathFunction::ApogeeRadius, .max = radius + 600.0 },
                     pr::PathConstraint{ .function = pr::PathFunction::Eccentricity, .max = 0.01 },
                     pr::PathConstraint{
                         .function = pr::PathFunction::Inclination, .min = 52.0 * deg, .max = 54.0 * deg } };
    const auto inside = collocated( pr::CollocationSetup{ .transfer = bounded, .intervals = 4 }, "65 small: bounded" );
    CHECK( std::fabs( inside.outcome.duration - free.outcome.duration ) < 1e-7 * free.outcome.duration );
    REQUIRE( inside.path_excursions.size() == 4 );
    for ( const double e : inside.path_excursions )
    {
        CHECK( e == 0.0 );
    }
    for ( const auto& c : { pr::PathConstraint{ .function = pr::PathFunction::SemiMajorAxis },
                            pr::PathConstraint{ .function = pr::PathFunction::Eccentricity, .min = 0.05, .max = 0.01 },
                            pr::PathConstraint{ .function = pr::PathFunction::SemiMajorAxis, .min = radius + 520.0 } } )
    {
        auto refused = s;
        refused.path = { c };
        const auto r = pr::collocated_transfer( pr::CollocationSetup{ .transfer = refused, .intervals = 4 } );
        REQUIRE( !r );
        std::println( "65 small: refused: {}", r.error().message );
        CHECK( r.error().message.find( "path constraint" ) != std::string::npos );
    }
}

} // namespace lunorbit_unity_id
