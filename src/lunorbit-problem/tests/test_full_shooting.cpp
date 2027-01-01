// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Spec 0030 increment 3: a transfer solved again in the full dynamics by multiple shooting, on a small raise (1.2 km
// in about two and a half hours, 80 % of each revolution thrusting, point mass and J2, three segments, the
// eccentricity free): the rows' partials against central differences (tests 2 and 3 through the problem), the solve
// from the averaged design's law flown (test 4), the same bits for any number of threads (test 5); seconds in the
// Debug presets. The raise of three days from three places on the orbit, with each quasi-Newton update, is a
// regression test.

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <print>
#include <span>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include <Eigen/Core>
#include <Eigen/Geometry>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>

#include "lunorbit/dynamics/averaged.hpp"
#include "lunorbit/dynamics/host/averaged.hpp"
#include "lunorbit/dynamics/host/equinoctial_means.hpp"
#include "lunorbit/dynamics/host/jacobian_batch.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/state_jacobians.hpp"
#include "lunorbit/dynamics/host/steered.hpp"
#include "lunorbit/problem/host/collocation.hpp"
#include "lunorbit/problem/host/full_shooting.hpp"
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
constexpr double deg = std::numbers::pi / 180.0;
constexpr double radius = 6378.137;
constexpr double earth_j2 = 1.0826359e-3;
constexpr double mass = 150.0;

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

// The averaged design: 500 km to 501.2 km and 53 to 53.0005 deg at 15 mN, 1500 s and 150 kg, the engine on for 80 %
// of each revolution about the nodes.
pr::TransferSetup tiny_raise()
{
    const double t = std::tan( 26.5 * deg );
    pr::TransferSetup s{
        .model = { .mu = mu,
                   .j2 = earth_j2,
                   .radius = radius,
                   .thrust = 1.5e-5,
                   .exhaust = 9.80665e-3 * 1500.0,
                   .samples = 32,
                   .fraction = 0.8 },
        .target = { .a = radius + 501.2, .e = std::numeric_limits< double >::quiet_NaN(), .i = 53.0005 * deg },
        .nodes = 2
    };
    s.x0 << radius + 500.0, 0.0, 0.0, t * std::cos( 30.0 * deg ), t * std::sin( 30.0 * deg ), mass;
    return s;
}

// The problem's setup from the averaged design: its law and duration, the osculating start of its mean start at the
// true longitude given. `free_node`: the start's node free (14), the target's given 0.02 deg from the start's (J2
// takes the plane 0.45 deg the other way meanwhile: the solve turns the start by the difference).
pr::FullShootingSetup tiny_setup( double longitude = 0.3, bool free_node = false )
{
    const std::size_t segments = 3;
    const auto f = j2_model().dynamics();
    const pr::TransferSetup s = tiny_raise();
    const auto design = pr::collocated_transfer( pr::CollocationSetup{ .transfer = s, .intervals = 4 } );
    REQUIRE( design );
    REQUIRE( design->sqp.met );
    const Tdb t0 = tf::parse_epoch< tf::TimeScale::TDB >( "2026-01-02T00:00:00 TDB" ).value();
    const auto start = dyn::coasting_state( f, t0, lunorbit::Vec< double, 5 >{ s.x0.head< 5 >() }, longitude, mu );
    REQUIRE( start );
    pr::FullShootingSetup setup{ .epoch = t0,
                                 .x0 = start->x,
                                 .mass = mass,
                                 .mu = mu,
                                 .thrust = s.model.thrust,
                                 .exhaust = s.model.exhaust,
                                 .fraction = s.model.fraction,
                                 .target = s.target,
                                 .nodes = design->nodes,
                                 .duration = design->outcome.duration,
                                 .segments = segments,
                                 .threads = 4 };
    if ( free_node )
    {
        setup.free_node = true;
        setup.target.raan = 30.02 * deg;
    }
    return setup;
}

} // namespace

TEST_CASE( "A transfer's rows in the full dynamics (spec 0030 tests 2, 3, 5)", "[problem][full_shooting]" )
{
    // The start given, then its node free (14); the inner boundaries fixed epochs (17), then at their shares of the
    // duration.
    const auto f = j2_model().dynamics();
    const bool free_node = GENERATE( false, true );
    const bool sliding = GENERATE( false, true );
    auto setup = tiny_setup( 0.3, free_node );
    setup.sliding_boundaries = sliding;
    const auto p = pr::full_shooting_problem( f, setup );
    INFO( ( p ? std::string{} : p.error().message ) );
    REQUIRE( p );
    const auto& d = *p->data;
    REQUIRE( d.segments == 3 );
    // (19): the two inner boundaries' states are unknowns; the last segment's end is its flight's.
    REQUIRE( p->problem.unknowns() == 8 + 1 + ( free_node ? 1 : 0 ) + 14 );
    REQUIRE( p->problem.equations() == 14 + ( free_node ? 3 : 2 ) );
    // The first guess is the law flown: every defect zero; the arrival off by what the full dynamics add.
    const auto g0 = p->problem.values( p->z );
    REQUIRE( g0 );
    CHECK( g0->head( 14 ).cwiseAbs().maxCoeff() < 1e-15 );
    std::println(
        "full shooting, the first guess: {:.4f} h in {} segments; the arrival's a off by {:.1f} m", //
        setup.duration / 3600.0, d.segments, ( ( *g0 )[14] - setup.target.a ) * 1e3 );
    // A point off the first guess, so that the defects' partials are not those of a continuous flight alone.
    Eigen::VectorXd z = p->z;
    for ( Eigen::Index k = 0; k < z.size(); ++k )
    {
        z[k] += ( k == d.duration() ? 3.0 : 1e-5 ) * std::sin( 1.0 + static_cast< double >( k ) );
    }
    const auto e = p->problem.derivatives( z );
    INFO( ( e ? std::string{} : e.error().message ) );
    REQUIRE( e );
    const auto g = p->problem.values( z );
    REQUIRE( g );
    // The values of pass 1 alone and of both passes: the same bits.
    CHECK( ( e->g - *g ).cwiseAbs().maxCoeff() == 0.0 );
    const Eigen::MatrixXd jac = Eigen::MatrixXd( e->jacobian );
    double worst_defect = 0.0;
    double worst_target = 0.0;
    for ( Eigen::Index k = 0; k < z.size(); ++k )
    {
        // The steps: 1e-3 of a node's w (the on-time's differences are of edge epochs found to 1e-9 s), a second of
        // the duration, 1e-6 of an element's or the mass's scale.
        double h = 1e-6;
        if ( k <= d.duration() )
        {
            h = k < d.duration() ? 1e-3 : 1.0;
        }
        Eigen::VectorXd plus = z;
        Eigen::VectorXd minus = z;
        plus[k] += h;
        minus[k] -= h;
        const auto gp = p->problem.values( plus );
        const auto gm = p->problem.values( minus );
        REQUIRE( gp );
        REQUIRE( gm );
        const Eigen::VectorXd column = ( *gp - *gm ) / ( 2.0 * h );
        for ( Eigen::Index r = 0; r < column.size(); ++r )
        {
            const double scale = std::max( jac.row( r ).cwiseAbs().maxCoeff(), 1e-12 );
            const double off = std::fabs( column[r] - jac( r, k ) ) / scale;
            ( r < 14 ? worst_defect : worst_target ) = std::max( r < 14 ? worst_defect : worst_target, off );
        }
    }
    std::println(
        "full shooting, the partials against central differences (of each row's largest; the boundaries {}): the "
        "defects within {:.1e}, the target's rows within {:.1e}",
        sliding ? "sliding" : "fixed", worst_defect, worst_target );
    // (17): with the boundaries fixed, the duration moves the defects by the law's stretch alone: its column there is
    // a small part of what it is with the boundaries sliding (each row over its largest entry).
    double defects = 0.0;
    for ( Eigen::Index r = 0; r < 14; ++r )
    {
        defects = std::max( defects, std::fabs( jac( r, d.duration() ) ) / jac.row( r ).cwiseAbs().maxCoeff() );
    }
    std::println(
        "    the duration's column in the defects' rows: {:.2e} of each row's largest entry at most", defects );
    CHECK( ( sliding ? defects > 1e-7 : defects < 1e-10 ) );
    CHECK( worst_defect < 1e-5 );
    CHECK( worst_target < 1e-5 );
    // Test 5: the same bits on one thread.
    auto serial = setup;
    serial.threads = 1;
    const auto q = pr::full_shooting_problem( f, serial );
    REQUIRE( q );
    const auto es = q->problem.derivatives( z );
    REQUIRE( es );
    CHECK( ( es->g - e->g ).cwiseAbs().maxCoeff() == 0.0 );
    CHECK( ( Eigen::MatrixXd( es->jacobian ) - jac ).cwiseAbs().maxCoeff() == 0.0 );
    // Spec 0030 increment 5: pass 2 from the model's node Jacobians in one batch a call, on the host's threads and
    // through the model's own batch (the turn the identity): the same bits.
    dyn::HostStateJacobians< std::remove_cvref_t< decltype( f ) > > host{ f, 3 };
    dyn::HostJacobianBatch model_batch{ j2_model(), 2 };
    const std::vector< double > nominal( j2_model().parameters().begin(), j2_model().parameters().end() );
    dyn::TurnedStateJacobians turned{ model_batch, lunorbit::Mat3d::Identity(), nominal, 50 };
    for ( dyn::StateJacobianBatch* batch :
          { static_cast< dyn::StateJacobianBatch* >( &host ), static_cast< dyn::StateJacobianBatch* >( &turned ) } )
    {
        auto batched = setup;
        batched.batch = batch;
        const auto b = pr::full_shooting_problem( f, batched );
        REQUIRE( b );
        const auto eb = b->problem.derivatives( z );
        INFO( ( eb ? std::string{} : eb.error().message ) );
        REQUIRE( eb );
        CHECK( ( eb->g - e->g ).cwiseAbs().maxCoeff() == 0.0 );
        CHECK( ( Eigen::MatrixXd( eb->jacobian ) - jac ).cwiseAbs().maxCoeff() == 0.0 );
        CHECK( b->data->counts->nodes > 100 );
        CHECK( b->data->counts->derivatives == 1 );
        CHECK( b->data->counts->kept == 0 );
        // The values call's flights taken by the partials at its point: the same bits.
        REQUIRE( b->problem.values( z ) );
        const auto taken = b->problem.derivatives( z );
        REQUIRE( taken );
        CHECK( b->data->counts->kept == 1 );
        CHECK( ( taken->g - e->g ).cwiseAbs().maxCoeff() == 0.0 );
        CHECK( ( Eigen::MatrixXd( taken->jacobian ) - jac ).cwiseAbs().maxCoeff() == 0.0 );
    }
    // Spec 0030 increment 5: without a batch too; and with the flights not kept, none taken.
    for ( const bool keep : { true, false } )
    {
        auto kept_setup = setup;
        kept_setup.keep_flights = keep;
        const auto k = pr::full_shooting_problem( f, kept_setup );
        REQUIRE( k );
        REQUIRE( k->problem.values( z ) );
        const auto ek = k->problem.derivatives( z );
        REQUIRE( ek );
        CHECK( k->data->counts->kept == ( keep ? 1 : 0 ) );
        CHECK( ( ek->g - e->g ).cwiseAbs().maxCoeff() == 0.0 );
        CHECK( ( Eigen::MatrixXd( ek->jacobian ) - jac ).cwiseAbs().maxCoeff() == 0.0 );
        // Another point's partials fly pass 1 again.
        REQUIRE( k->problem.values( p->z ) );
        REQUIRE( k->problem.derivatives( z ) );
        CHECK( k->data->counts->kept == ( keep ? 1 : 0 ) );
    }
}

TEST_CASE(
    "The model's node Jacobians turned to a transfer's axes (spec 0030 increment 5)", "[problem][full_shooting]" )
{
    // TurnedStateJacobians through the model's batch against the turned dynamics' own, at states along an orbit.
    const auto f = j2_model().dynamics();
    const lunorbit::Mat3d q =
        ( Eigen::AngleAxisd( 0.7, Eigen::Vector3d::UnitZ() ) * Eigen::AngleAxisd( -0.4, Eigen::Vector3d::UnitX() ) )
            .toRotationMatrix()
            .transpose();
    const dyn::Rotated< std::remove_cvref_t< decltype( f ) > > turned_f{ .f = &f, .q = q };
    const Tdb t0 = tf::parse_epoch< tf::TimeScale::TDB >( "2026-01-02T00:00:00 TDB" ).value();
    std::vector< dyn::StateJacobianBatch::Node > nodes;
    for ( int k = 0; k < 7; ++k )
    {
        const double u = 0.9 * k;
        const double r = radius + 500.0 + 30.0 * k;
        const double v = std::sqrt( mu / r );
        dyn::StateJacobianBatch::Node node{ .t_ref = t0, .dt = 100.0 * k, .x = lunorbit::Vec6d::Zero() };
        node.x << r * std::cos( u ), r * std::sin( u ) * 0.6, r * std::sin( u ) * 0.8, -v * std::sin( u ),
            v * std::cos( u ) * 0.6, v * std::cos( u ) * 0.8;
        nodes.push_back( node );
    }
    dyn::HostStateJacobians< decltype( turned_f ) > own{ turned_f, 2 };
    dyn::HostJacobianBatch model_batch{ j2_model(), 1 };
    const std::vector< double > nominal( j2_model().parameters().begin(), j2_model().parameters().end() );
    dyn::TurnedStateJacobians turned{ model_batch, q, nominal, 3 };
    std::vector< dyn::StateJacobian > a( nodes.size() );
    std::vector< dyn::StateJacobian > b( nodes.size() );
    REQUIRE( own.evaluate( nodes, a ) );
    REQUIRE( turned.evaluate( nodes, b ) );
    double worst = 0.0;
    for ( std::size_t i = 0; i < nodes.size(); ++i )
    {
        worst = std::max( worst, ( a[i] - b[i] ).cwiseAbs().maxCoeff() / a[i].cwiseAbs().maxCoeff() );
    }
    std::println( "the model's node Jacobians turned: within {:.1e} of the turned dynamics' own", worst );
    CHECK( worst < 1e-14 );
    CHECK( !turned.evaluate( nodes, std::span{ b }.first( 3 ) ) );
}

TEST_CASE( "A small raise solved in the full dynamics (spec 0030 test 4)", "[problem][full_shooting]" )
{
    // From two places on the orbit (the second stalled before the longitudes slid with the duration, (13)), then with
    // the start's node free (14), then with the target approached in three stages (15).
    const auto f = j2_model().dynamics();
    double direct = 0.0;
    for ( const int variant : { 0, 1, 2, 3 } )
    {
        const double longitude = variant == 1 ? 0.0 : 0.3;
        auto setup = tiny_setup( longitude, variant == 2 );
        setup.stages = variant == 3 ? 3 : 1;
        setup.diagnose = variant == 0;
        std::string what;
        if ( variant >= 2 )
        {
            what = variant == 2 ? ", the node free" : ", in three stages";
        }
        const auto clock = std::chrono::steady_clock::now();
        const auto r = pr::full_shooting( f, setup, { .max_iterations = 100, .optimality = 1e-5 } );
        INFO( ( r ? std::string{} : r.error().message ) );
        REQUIRE( r );
        const double a = r->arrival[0] / ( 1.0 - r->arrival[1] * r->arrival[1] - r->arrival[2] * r->arrival[2] );
        std::println(
            "full shooting, the small raise from L = {}{}: {} ({} iterations, {} evaluations of the values in "
            "{:.2f} s, {} of the partials in {:.2f} s; {:.2f} s in all); {:.5f} h against the averaged design's "
            "{:.5f}; the engine on {:.4f} of the time, {} switches; a's mean {:.4f} km; {:.3f} g; the start turned "
            "{:.4f} deg",
            longitude, what, pr::stop_name( r->sqp.stop ), r->sqp.iterations, r->counts.values,
            r->counts.values_seconds, r->counts.derivatives, r->counts.derivatives_seconds,
            std::chrono::duration< double >( std::chrono::steady_clock::now() - clock ).count(), r->duration / 3600.0,
            setup.duration / 3600.0, r->on_time / r->duration, r->switches, a - radius, r->propellant * 1e3,
            r->node / deg );
        CHECK( r->sqp.met );
        // From L = 0 the cross build (aarch64 under emulation) ends at its 100 iterations with the same answer to the
        // last digit printed, the stationarity not yet at 1e-5 (x86: converged in 20): the solver's path is that
        // sensitive to the last bits there (LUNOPT's backlog, item 9). The answer is what is required of that start.
        CHECK( ( r->sqp.converged || ( variant == 1 && r->sqp.stop == pr::SqpStop::Feasible ) ) );
        if ( variant == 1 )
        {
            CHECK( std::fabs( r->duration - 8395.5 ) < 1.0 ); // 2.33208 h
        }
        CHECK( std::fabs( a - setup.target.a ) < 1e-3 );
        CHECK( std::fabs( r->duration / setup.duration - 1.0 ) < 0.02 );
        // The mass is the start's less the engine's flow over its time on, to the defects' tolerance a segment.
        CHECK( std::fabs( r->propellant - setup.thrust / setup.exhaust * r->on_time ) < 3.0 * setup.tolerance * mass );
        REQUIRE( r->states.size() == 4 );
        REQUIRE( r->nodes.size() == 2 );
        CHECK( r->stages == setup.stages );
        // Every row by name with its violation, and LUNOPT's diagnosis where asked.
        REQUIRE( r->rows.size() == 14 + ( variant == 2 ? 3 : 2 ) );
        REQUIRE( r->violations.size() == r->rows.size() );
        CHECK( r->rows.front() == "defect[0].p" );
        CHECK( r->rows.back() == ( variant == 2 ? "k" : "tan2_half_i" ) );
        for ( const double violation : r->violations )
        {
            CHECK( std::fabs( violation ) <= 1.0 );
        }
        CHECK( r->diagnosis.has_value() == ( variant == 0 ) );
        REQUIRE( r->times.size() == 4 );
        CHECK( r->times.front() == 0.0 );
        CHECK( std::fabs( r->times.back() - r->duration ) < 1e-9 );
        CHECK( r->stage_iterations.size() == setup.stages + 1 ); // (18): the stages, then the optimisation
        if ( variant == 0 )
        {
            direct = r->duration;
        }
        if ( variant == 3 ) // the same optimum as at once
        {
            CHECK( std::fabs( r->duration - direct ) < 1.0 );
        }
        if ( variant == 2 )
        {
            // The mean node arrives at the target's, the start turned to make it so (0.02 deg and J2's drift).
            const double node = std::atan2( r->arrival[4], r->arrival[3] );
            CHECK( std::fabs( node - setup.target.raan ) < 2e-6 );
            CHECK( r->node / deg > 0.3 );
            CHECK( r->node / deg < 0.6 );
        }
        else
        {
            CHECK( r->node == 0.0 );
        }
    }
}

namespace
{

// J2 with the Earth's shadow (spec 0041): the Sun's radiation pressure on a negligible area (1e-12 km^2 on 150 kg),
// the Earth its occulter, DE432s's Sun; its contacts end the steps, its shadow factor switches the engine (2).
const dyn::Model& shadowed_j2_model()
{
    static const dyn::Model m = []
    {
        const Tdb t0 = tf::parse_epoch< tf::TimeScale::TDB >( "2026-01-02T00:00:00 TDB" ).value();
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
                       .span = dyn::SpanDescription{ .start = t0 - tf::Duration::from_days( 1 ),
                                                     .end = t0 + tf::Duration::from_days( 2 ) },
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

// The small raise with eclipses (spec 0028 (74) to (78): the Sun's place at the start's epoch, no pull) at the thrust
// fraction given. On 2026-01-02 the Sun is 27.7 deg from the orbit's plane: a third of each revolution in the shadow.
pr::TransferSetup shadowed_raise( double fraction )
{
    const Tdb t0 = tf::parse_epoch< tf::TimeScale::TDB >( "2026-01-02T00:00:00 TDB" ).value();
    pr::TransferSetup s = tiny_raise();
    s.model.fraction = fraction;
    s.model.samples = 64;
    s.model.eclipses = true;
    s.model.bodies = dyn::AveragedBodies{ .epoch = ( t0 - dyn::j2000() ).to_seconds() };
    return s;
}

// Its design's setup for the solve with the engine off in the shadow (spec 0041 (3)).
pr::FullShootingSetup shadowed_setup( double fraction )
{
    const auto f = shadowed_j2_model().dynamics();
    const Tdb t0 = tf::parse_epoch< tf::TimeScale::TDB >( "2026-01-02T00:00:00 TDB" ).value();
    const pr::TransferSetup s = shadowed_raise( fraction );
    const auto design = pr::collocated_transfer( pr::CollocationSetup{ .transfer = s, .intervals = 4 } );
    REQUIRE( design );
    REQUIRE( design->sqp.met );
    const auto start = dyn::coasting_state( f, t0, lunorbit::Vec< double, 5 >{ s.x0.head< 5 >() }, 0.3, mu );
    REQUIRE( start );
    return pr::FullShootingSetup{ .epoch = t0,
                                  .x0 = start->x,
                                  .mass = mass,
                                  .mu = mu,
                                  .thrust = s.model.thrust,
                                  .exhaust = s.model.exhaust,
                                  .fraction = fraction,
                                  .eclipses = true,
                                  .target = s.target,
                                  .nodes = design->nodes,
                                  .duration = design->outcome.duration,
                                  .segments = 3,
                                  .threads = 4 };
}

} // namespace

TEST_CASE( "A small raise solved with the engine off in the shadow (spec 0041 test 4)", "[problem][full_shooting]" )
{
    // The design with eclipses its first guess; continuous thrust (the shadow's edges alone), then 80 % of each
    // revolution about the nodes (both edges). The same setup without eclipses arrives sooner.
    const auto f = shadowed_j2_model().dynamics();
    for ( const double fraction : { 1.0, 0.8 } )
    {
        const pr::FullShootingSetup setup = shadowed_setup( fraction );
        const auto r = pr::full_shooting( f, setup, { .max_iterations = 100, .optimality = 1e-5 } );
        INFO( ( r ? std::string{} : r.error().message ) );
        REQUIRE( r );
        pr::FullShootingSetup lit = setup;
        lit.eclipses = false;
        const auto plain = pr::full_shooting( f, lit, { .max_iterations = 100, .optimality = 1e-5 } );
        REQUIRE( plain );
        const double a = r->arrival[0] / ( 1.0 - r->arrival[1] * r->arrival[1] - r->arrival[2] * r->arrival[2] );
        std::println(
            "41: the small raise at {} with eclipses: {} ({} iterations); {:.5f} h against the design's {:.5f} and "
            "{:.5f} without eclipses; the engine on {:.4f} of the time ({:.4f} without), {} switches; a's mean {:.4f} "
            "km; {:.3f} g",
            fraction, pr::stop_name( r->sqp.stop ), r->sqp.iterations, r->duration / 3600.0, setup.duration / 3600.0,
            plain->duration / 3600.0, r->on_time / r->duration, plain->on_time / plain->duration, r->switches,
            a - radius, r->propellant * 1e3 );
        CHECK( r->sqp.converged );
        CHECK( std::fabs( a - setup.target.a ) < 1e-3 );
        // The shadow takes the time more than the propellant: the engine's time on within a few per cent of the raise
        // without it (where the light falls against the nodes moves the plane change's share: 4 % and 5 % here).
        CHECK( r->duration > plain->duration * 1.2 );
        CHECK( std::fabs( r->on_time / plain->on_time - 1.0 ) < 0.1 );
        CHECK( r->switches >= 2 );
        // The mass is the start's less the engine's flow over its time on (4), to the defects' tolerance a segment.
        CHECK( std::fabs( r->propellant - setup.thrust / setup.exhaust * r->on_time ) < 3.0 * setup.tolerance * mass );
        if ( fraction == 1.0 )
        {
            // The design averages the shadow over each revolution; a raise of a revolution and a half ends where its
            // last revolution falls against the shadow: within half a revolution's shadow of the design (3 % here).
            const double period = 2.0 * std::numbers::pi * std::sqrt( std::pow( radius + 500.0, 3 ) / mu );
            const double shadow = ( 1.0 - r->on_time / r->duration ) * period;
            CHECK( std::fabs( r->duration - setup.duration ) < 0.5 * shadow );
        }
        else
        {
            // The design's fraction is of the time in the light (spec 0028 (78)), the flight's arcs of the
            // revolution's (spec 0030 (4)): the flight has the engine on less, and arrives later.
            CHECK( r->duration > setup.duration );
        }
        // The answer's law flown in one flight with the engine's own switch (spec 0041 2.3 item 2): where the
        // segments end, to the defects' tolerance and the integrators' (the shooting's rtol 1e-12, the flight's 1e-11);
        // its mass its own. With the design's switch the mass is the design's (the engine counted on throughout).
        const pr::TransferSetup raise = shadowed_raise( fraction );
        const auto own = pr::flown_transfer(
            f, raise, r->nodes, r->duration, setup.epoch, setup.x0, {}, {}, 0.0, pr::FlightSwitch::Engine );
        INFO( ( own ? std::string{} : own.error().message ) );
        REQUIRE( own );
        const auto designed = pr::flown_transfer( f, raise, r->nodes, r->duration, setup.epoch, setup.x0, {}, {}, 0.0 );
        REQUIRE( designed );
        const double miss = ( own->end.head< 3 >() - r->states.back().head< 3 >() ).norm();
        std::println(
            "41: its law flown with the engine's switch: {:.3f} m from the solve's end, {:.4f} s more on, {} switches; "
            "the mass {:.6f} g from the solve's; the design's switch's mass {:.3f} g less",
            miss * 1e3, own->on_time - r->on_time, own->switches, ( own->end_mass - r->masses.back() ) * 1e3,
            ( own->end_mass - designed->end_mass ) * 1e3 );
        CHECK( miss < 0.01 );
        CHECK( std::fabs( own->on_time - r->on_time ) < 0.01 );
        CHECK( own->switches == r->switches );
        CHECK( std::fabs( own->end_mass - ( mass - setup.thrust / setup.exhaust * own->on_time ) ) < 1e-12 );
        CHECK( std::fabs( own->end_mass - r->masses.back() ) < 3.0 * setup.tolerance * mass );
        if ( fraction == 1.0 )
        {
            CHECK( own->end_mass - designed->end_mass > 0.25 * ( mass - designed->end_mass ) );
        }
    }
    // A model without a shadow, and a threshold outside ( 0, 1 ), are refused.
    pr::FullShootingSetup setup = shadowed_setup( 1.0 );
    const auto refused = pr::full_shooting( j2_model().dynamics(), setup );
    REQUIRE( !refused );
    CHECK( refused.error().message.find( "shadow" ) != std::string::npos );
    setup.light_threshold = 1.0;
    CHECK( !pr::full_shooting( f, setup ) );
}

TEST_CASE(
    "The raise of three days solved in the full dynamics (spec 0030 test 4)", "[problem][full_shooting][regression]" )
{
    // 500 km to 540 km and 53 to 53.05 deg (spec 0028's case 1 cut to three days), 80 % of each revolution
    // thrusting, the eccentricity given: 45 revolutions in segments of a quarter of a day; from three places on the
    // orbit, each quasi-Newton update.
    const auto f = j2_model().dynamics();
    pr::TransferSetup s = tiny_raise();
    s.target = { .a = radius + 540.0, .i = 53.05 * deg };
    s.nodes = 3;
    const auto design = pr::collocated_transfer( pr::CollocationSetup{ .transfer = s, .intervals = 8 } );
    REQUIRE( design );
    REQUIRE( design->sqp.met );
    const Tdb t0 = tf::parse_epoch< tf::TimeScale::TDB >( "2026-01-02T00:00:00 TDB" ).value();
    struct Update
    {
        const char* name;
        pr::QuasiNewtonUpdate update;
        std::size_t memory;
        bool converges; // from every start
    };
    using enum pr::QuasiNewtonUpdate;
    for ( const double longitude : { 0.3, 1.0, 4.0 } )
    {
        const auto start = dyn::coasting_state( f, t0, lunorbit::Vec< double, 5 >{ s.x0.head< 5 >() }, longitude, mu );
        REQUIRE( start );
        pr::FullShootingSetup setup{ .epoch = t0,
                                     .x0 = start->x,
                                     .mass = mass,
                                     .mu = mu,
                                     .thrust = s.model.thrust,
                                     .exhaust = s.model.exhaust,
                                     .fraction = s.model.fraction,
                                     .target = s.target,
                                     .nodes = design->nodes,
                                     .duration = design->outcome.duration,
                                     .segment = 21600.0,
                                     .threads = 12 };
        double first = 0.0;
        for ( const Update& u :
              { Update{ .name = "limited BFGS, 6 pairs", .update = LimitedBfgs, .memory = 6, .converges = true },
                Update{ .name = "rank one", .update = SymmetricRankOne, .memory = 0, .converges = true },
                Update{ .name = "limited BFGS, 40 pairs", .update = LimitedBfgs, .memory = 40, .converges = false },
                Update{ .name = "damped BFGS", .update = DampedBfgs, .memory = 0, .converges = false } } )
        {
            setup.update = u.update;
            setup.memory = u.memory;
            const auto clock = std::chrono::steady_clock::now();
            const auto r = pr::full_shooting( f, setup, { .max_iterations = 300, .optimality = 1e-5 } );
            INFO( u.name << ( r ? std::string{} : ": " + r.error().message ) );
            if ( !r ) // recorded, not required, of the updates that are not the default's
            {
                std::println( "full shooting, three days from L = {}, {}: {}", longitude, u.name, r.error().message );
                CHECK( !u.converges );
                continue;
            }
            const double a = r->arrival[0] / ( 1.0 - r->arrival[1] * r->arrival[1] - r->arrival[2] * r->arrival[2] );
            std::println(
                "full shooting, three days from L = {}, {}: {} ({} iterations, {} evaluations of the values in "
                "{:.2f} s, {} of the partials in {:.2f} s; {:.2f} s in all); {} segments, {} unknowns; {:.5f} days "
                "against the averaged design's {:.5f}; the engine on {:.4f} of the time, {} switches; {:.3f} g",
                longitude, u.name, pr::stop_name( r->sqp.stop ), r->sqp.iterations, r->counts.values,
                r->counts.values_seconds, r->counts.derivatives, r->counts.derivatives_seconds,
                std::chrono::duration< double >( std::chrono::steady_clock::now() - clock ).count(),
                r->states.size() - 1, r->sqp.z.size(), r->duration / 86400.0, setup.duration / 86400.0,
                r->on_time / r->duration, r->switches, r->propellant * 1e3 );
            CHECK( r->sqp.met );
            CHECK( std::fabs( a - setup.target.a ) < 1e-3 );
            if ( u.converges )
            {
                CHECK( r->sqp.converged );
                CHECK( std::fabs( r->duration / setup.duration - 1.0 ) < 0.002 );
                first = first > 0.0 ? first : r->duration;
                CHECK( std::fabs( r->duration - first ) < 1.0 ); // the same optimum, within a second
            }
        }
    }
}

namespace
{

// A flight model with every kind of term the engine's partials pass through (spec 0030 test 6's kinds): EIGEN-5C to
// degree and order 20, the Sun and the Moon, drag in an exponential atmosphere, the Sun's radiation pressure with the
// Earth's shadow (its contacts end the steps); in the Earth's orientation of the IERS.
const dyn::Model& field_model()
{
    static const dyn::Model m = []
    {
        const std::string tables = LUNORBIT_IERS_TABLES_DIR;
        const Tdb t0 = tf::parse_epoch< tf::TimeScale::TDB >( "2026-01-02T00:00:00 TDB" ).value();
        dyn::ModelDescription d;
        d.ephemerides = { LUNORBIT_DE432S_PATH };
        d.parameters = { { .name = "Cd", .value = 2.2 }, { .name = "Cr", .value = 1.3 } };
        d.bodies = { { .name = "Earth",
                       .naif_id = 399,
                       .gm = mu,
                       .radius = 6378.1363,
                       .shape =
                           dyn::ShapeDescription{ .equatorial_radius = radius, .flattening = 1.0 / 298.257223563 } },
                     { .name = "Moon", .naif_id = 301, .gm = 4902.800066 },
                     { .name = "Sun",
                       .naif_id = 10,
                       .gm = 132712440041.93938,
                       .shape = dyn::ShapeDescription{ .equatorial_radius = 695700.0, .flattening = 0.0 } } };
        d.earth_orientation =
            dyn::EarthOrientationDescription{ .precession_nutation = { tables + "/tab5.2a.txt", tables + "/tab5.2b.txt",
                                                                       tables + "/tab5.2d.txt" },
                                              .eop = LUNORBIT_EOP_2026_PATH };
        d.dynamics = { .name = "field",
                       .center = "Earth",
                       .span = dyn::SpanDescription{ .start = t0 - tf::Duration::from_days( 1 ),
                                                     .end = t0 + tf::Duration::from_days( 2 ) },
                       .forces = { dyn::PointMass{ .body = "Earth" },
                                   dyn::SphericalHarmonics{
                                       .body = "Earth", .field = LUNORBIT_EIGEN5C_PATH, .degree = 20, .order = 20 },
                                   dyn::ThirdBody{ .body = "Moon" }, dyn::ThirdBody{ .body = "Sun" },
                                   dyn::Drag{ .body = "Earth",
                                              .scale = "Cd",
                                              .area = 1e-5,
                                              .mass = mass,
                                              .cd = 1.0,
                                              .atmosphere = dyn::ExponentialAtmosphere{ .reference_height = 500.0,
                                                                                        .reference_density = 6.967e-4,
                                                                                        .scale_height = 63.822 } },
                                   dyn::SolarRadiationPressure{ .body = "Sun",
                                                                .scale = "Cr",
                                                                .area = 1e-5,
                                                                .mass = mass,
                                                                .cr = 1.0,
                                                                .occulters = { "Earth" } } } };
        return dyn::build( std::move( d ) ).value();
    }();
    return m;
}

} // namespace

TEST_CASE(
    "A transfer's rows in a real field's dynamics (spec 0030 tests 2, 3 in test 6's model)",
    "[problem][full_shooting][regression]" )
{
    // The small raise's rows in 20 x 20 with the Sun, the Moon, drag and radiation pressure with the shadow, in the
    // transfer's frame, the start's node free: every column's partials against central differences, by the kind of
    // the column.
    const auto& model = field_model();
    const Tdb t0 = tf::parse_epoch< tf::TimeScale::TDB >( "2026-01-02T00:00:00 TDB" ).value();
    const auto axes = pr::equator_axes( model.earth_orientation(), t0 );
    REQUIRE( axes );
    const auto native = model.dynamics();
    const dyn::Rotated< decltype( native ) > f{ .f = &native, .q = *axes };
    pr::FullShootingSetup setup = tiny_setup( 0.3, true );
    const pr::TransferSetup s = tiny_raise();
    const auto start = dyn::coasting_state( f, t0, lunorbit::Vec< double, 5 >{ s.x0.head< 5 >() }, 0.3, mu );
    INFO( ( start ? std::string{} : start.error().message ) );
    REQUIRE( start );
    setup.x0 = start->x;
    const auto p = pr::full_shooting_problem( f, setup );
    INFO( ( p ? std::string{} : p.error().message ) );
    REQUIRE( p );
    const auto& d = *p->data;
    Eigen::VectorXd z = p->z;
    for ( Eigen::Index k = 0; k < z.size(); ++k )
    {
        z[k] += ( k == d.duration() ? 3.0 : 1e-5 ) * std::sin( 1.0 + static_cast< double >( k ) );
    }
    const auto e = p->problem.derivatives( z );
    INFO( ( e ? std::string{} : e.error().message ) );
    REQUIRE( e );
    const Eigen::MatrixXd jac = Eigen::MatrixXd( e->jacobian );
    struct Kind
    {
        const char* name{ "" };
        double defects{ 0.0 };
        double targets{ 0.0 };
    };
    std::array< Kind, 5 > kinds{ Kind{ .name = "the nodes' w" }, Kind{ .name = "the duration" },
                                 Kind{ .name = "the node's angle" }, Kind{ .name = "the elements" },
                                 Kind{ .name = "the masses" } };
    for ( Eigen::Index k = 0; k < z.size(); ++k )
    {
        double h = 1e-6;
        std::size_t kind = ( k - d.state( 1 ) ) % 7 == 6 ? 4 : 3;
        if ( k < d.duration() )
        {
            h = 1e-3;
            kind = 0;
        }
        else if ( k == d.duration() )
        {
            h = 1.0;
            kind = 1;
        }
        else if ( k == d.node() )
        {
            h = 1e-5;
            kind = 2;
        }
        Eigen::VectorXd plus = z;
        Eigen::VectorXd minus = z;
        plus[k] += h;
        minus[k] -= h;
        const auto gp = p->problem.values( plus );
        const auto gm = p->problem.values( minus );
        REQUIRE( gp );
        REQUIRE( gm );
        const Eigen::VectorXd column = ( *gp - *gm ) / ( 2.0 * h );
        for ( Eigen::Index r = 0; r < column.size(); ++r )
        {
            const double scale = std::max( jac.row( r ).cwiseAbs().maxCoeff(), 1e-12 );
            const double off = std::fabs( column[r] - jac( r, k ) ) / scale;
            double& worst = r < 21 ? kinds[kind].defects : kinds[kind].targets;
            worst = std::max( worst, off );
        }
    }
    for ( const Kind& kind : kinds )
    {
        std::println(
            "full shooting in a real field, the partials to {} against central differences (of each row's "
            "largest): the defects within {:.1e}, the target's rows within {:.1e}",
            kind.name, kind.defects, kind.targets );
        CHECK( kind.defects < 1e-5 );
        CHECK( kind.targets < 1e-5 );
    }
}

} // namespace lunorbit_unity_id
