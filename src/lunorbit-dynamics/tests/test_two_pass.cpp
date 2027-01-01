// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Two-pass sensitivities (ADR-0026, spec 0009): against the co-propagated boundary, independent of the thread
// count, consistent across segmentations and node counts; chi = -Phi f( t0, x0 ); the staggered form; the streamed
// pass 2 with a host node-Jacobian batch.
#include <bit>
#include <cmath>
#include <cstdint>
#include <span>
#include <tuple>
#include <utility>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/host/jacobian_batch.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/model_boundary.hpp"
#include "lunorbit/dynamics/host/two_pass.hpp"
#include "lunorbit/math/host/dynamic.hpp"
#include "lunorbit/math/host/variables.hpp"
#include "lunorbit/time_frames/duration.hpp"

#include "slice_support.hpp"

namespace lunorbit_unity_id
{

using lunorbit::Vec6d;
using lunorbit::dynamics::Model;
using lunorbit::dynamics::ModelDescription;
using lunorbit::dynamics::ParameterDescription;
using lunorbit::dynamics::PointMass;
using lunorbit::dynamics::TwoPassMethod;
using lunorbit::dynamics::TwoPassOptions;
using lunorbit::dynamics::ZonalJ2;
using lunorbit::dynamics::test::slice_data;
using lunorbit::dynamics::test::slice_description;
using lunorbit::dynamics::test::Tdb;
using lunorbit::dynamics::test::vec6;
using lunorbit::time_frames::Duration;

namespace
{

Model scaled_model()
{
    ModelDescription d = slice_description( "J2ThirdBody" );
    d.parameters = { ParameterDescription{ .name = "earth_gm_scale" }, ParameterDescription{ .name = "j2_scale" } };
    std::get< PointMass >( d.dynamics.forces[0] ).scale = "earth_gm_scale";
    std::get< ZonalJ2 >( d.dynamics.forces[1] ).scale = "j2_scale";
    auto m = lunorbit::dynamics::build( std::move( d ) );
    REQUIRE( m );
    return std::move( *m );
}

double relative( const Eigen::MatrixXd& a, const Eigen::MatrixXd& b )
{
    return ( a - b ).cwiseAbs().maxCoeff() / b.cwiseAbs().maxCoeff();
}

bool identical( const Eigen::MatrixXd& a, const Eigen::MatrixXd& b )
{
    if ( a.rows() != b.rows() || a.cols() != b.cols() )
    {
        return false;
    }
    for ( Eigen::Index i = 0; i < a.size(); ++i )
    {
        if ( std::bit_cast< std::uint64_t >( a.data()[i] ) != std::bit_cast< std::uint64_t >( b.data()[i] ) )
        {
            return false;
        }
    }
    return true;
}

} // namespace

TEST_CASE( "Two-pass, DOP853 pass 2: Phi and Psi against co-propagation (spec 0009 tests 1-3)", "[two_pass]" )
{
    using Global = lunorbit::math::Dual< double, lunorbit::math::Dynamic >;
    const auto& data = slice_data();
    const Model model = scaled_model();
    const Vec6d x0 = vec6( data.reference["scenarios"][0]["x0_km_kms"] );
    const Tdb t1 = data.t0 + Duration::from_days( 1 );
    const std::vector< double > p{ 1.0, 1.0 };

    // Co-propagated (increment 3 boundary), epoch partials included.
    lunorbit::ad::Variables vars;
    const auto x0v = vars.add( "x0", x0 );
    const auto t0v = vars.add( "t0", 0.0 );
    const std::vector< Global > pg{ Global{ 1.0 }, Global{ 1.0 } };
    const lunorbit::dynamics::Options state{ .rtol = 1e-13, .atol = 1e-13 };
    const auto co = lunorbit::dynamics::propagate_boundary( model, data.t0, t0v, x0v, pg, t1, state );
    REQUIRE( co );
    const auto lc = co->local( t1 ).value();

    const TwoPassOptions options{
        .state = state, .method = TwoPassMethod::Dop853, .rtol = 1e-13, .atol = 1e-13, .segments = 8, .threads = 1
    };
    const auto two = lunorbit::dynamics::propagate_two_pass( model, data.t0, x0, p, t1, options );
    REQUIRE( two );
    CHECK( two->segment_count() == 8 );
    const auto lt = two->local( t1 ).value();
    CHECK( lt.x == lc.x ); // pass 1 is the double propagation
    const double e_phi = relative( lt.phi, lc.phi );
    const double e_psi = relative( lt.psi, lc.psi );
    const double e_chi = relative( lt.chi, lc.chi );
    UNSCOPED_INFO( "two-pass vs co-propagated: Phi " << e_phi << ", Psi " << e_psi << ", chi " << e_chi );
    CHECK( e_phi <= 1e-9 );
    CHECK( e_psi <= 1e-9 );
    CHECK( e_chi <= 1e-9 );

    // Bitwise the same with any number of threads: segments are independent, composition is in order.
    for ( const std::size_t threads : { 2U, 3U, 8U } )
    {
        TwoPassOptions o = options;
        o.threads = threads;
        const auto again = lunorbit::dynamics::propagate_two_pass( model, data.t0, x0, p, t1, o );
        REQUIRE( again );
        CHECK( identical( again->local( t1 ).value().all, lt.all ) );
    }

    // Other segmentations agree to the pass-2 tolerance; inside the arc too.
    for ( const std::size_t segments : { 1U, 3U, 64U } )
    {
        TwoPassOptions o = options;
        o.segments = segments;
        const auto other = lunorbit::dynamics::propagate_two_pass( model, data.t0, x0, p, t1, o );
        REQUIRE( other );
        CHECK( relative( other->local( t1 ).value().all, lt.all ) <= 1e-9 );
        const Tdb mid = data.t0 + Duration::from_seconds( 40'000 );
        CHECK( relative( other->local( mid ).value().phi, co->local( mid ).value().phi ) <= 1e-9 );
    }
}

TEST_CASE(
    "Two-pass, Lobatto pass 2: against co-propagation, threads, nodes, staggered (spec 0009 tests 7-10)", "[two_pass]" )
{
    using Global = lunorbit::math::Dual< double, lunorbit::math::Dynamic >;
    const auto& data = slice_data();
    const Model model = scaled_model();
    const Vec6d x0 = vec6( data.reference["scenarios"][0]["x0_km_kms"] );
    const Tdb t1 = data.t0 + Duration::from_days( 1 );
    const std::vector< double > p{ 1.0, 1.0 };

    lunorbit::ad::Variables vars;
    const auto x0v = vars.add( "x0", x0 );
    const auto t0v = vars.add( "t0", 0.0 );
    const std::vector< Global > pg{ Global{ 1.0 }, Global{ 1.0 } };
    const lunorbit::dynamics::Options state{ .rtol = 1e-13, .atol = 1e-13 };
    const auto co = lunorbit::dynamics::propagate_boundary( model, data.t0, t0v, x0v, pg, t1, state );
    REQUIRE( co );
    const auto lc = co->local( t1 ).value();

    // Test 7: the default method (Lobatto, 6 nodes) against co-propagation, at the end and inside a step.
    const TwoPassOptions options{ .state = state, .threads = 1 };
    const auto two = lunorbit::dynamics::propagate_two_pass( model, data.t0, x0, p, t1, options );
    REQUIRE( two );
    const auto lt = two->local( t1 ).value();
    CHECK( two->segment_count() == two->nominal.segments.size() );
    CHECK( lt.x == lc.x );
    const double e_phi = relative( lt.phi, lc.phi );
    const double e_psi = relative( lt.psi, lc.psi );
    const double e_chi = relative( lt.chi, lc.chi );
    UNSCOPED_INFO( "Lobatto (6 nodes) vs co-propagated: Phi " << e_phi << ", Psi " << e_psi << ", chi " << e_chi );
    CHECK( e_phi <= 1e-10 );
    CHECK( e_psi <= 1e-10 );
    CHECK( e_chi <= 1e-9 ); // as test 1: the co-propagated epoch partials are the less accurate side
    const Tdb mid = data.t0 + Duration::from_seconds( 40'000 );
    const auto lm = two->local( mid ).value();
    const auto cm = co->local( mid ).value();
    const double e_mid = relative( lm.all, cm.all.leftCols( 8 ) );
    UNSCOPED_INFO( "inside a step (t0 + 40000 s): " << e_mid );
    CHECK( e_mid <= 1e-10 );
    // At a step boundary, the composed value.
    const Tdb boundary = two->nominal.segments[100].t;
    CHECK( relative( two->local( boundary ).value().phi, co->local( boundary ).value().phi ) <= 1e-10 );

    // Test 8: bitwise the same with any number of threads (every step is independent; composition in order).
    for ( const std::size_t threads : { 2U, 3U, 8U, 16U } )
    {
        TwoPassOptions o = options;
        o.threads = threads;
        const auto again = lunorbit::dynamics::propagate_two_pass( model, data.t0, x0, p, t1, o );
        REQUIRE( again );
        CHECK( identical( again->local( t1 ).value().all, lt.all ) );
        CHECK( identical( again->local( mid ).value().all, lm.all ) );
    }

    // Test 9: other node counts agree with co-propagation to their orders, and with 8 nodes below its error.
    TwoPassOptions o8 = options;
    o8.nodes = 8;
    const auto eight =
        lunorbit::dynamics::propagate_two_pass( model, data.t0, x0, p, t1, o8 ).value().local( t1 ).value();
    for ( const auto& [nodes, bound, bound8] : { std::tuple{ 4U, 1e-7, 1e-7 }, std::tuple{ 5U, 1e-10, 1e-10 },
                                                 std::tuple{ 6U, 1e-10, 1e-11 }, std::tuple{ 7U, 1e-10, 1e-11 } } )
    {
        TwoPassOptions o = options;
        o.nodes = nodes;
        const auto other = lunorbit::dynamics::propagate_two_pass( model, data.t0, x0, p, t1, o );
        REQUIRE( other );
        const auto lo = other->local( t1 ).value();
        const double e = relative( lo.all, lc.all.leftCols( 8 ) );
        const double e8 = relative( lo.all, eight.all );
        UNSCOPED_INFO( nodes << " nodes: vs co-propagated " << e << ", vs 8 nodes " << e8 );
        CHECK( e <= bound );
        CHECK( e8 <= bound8 );
    }

    // Test 10: the staggered form gives the end values bitwise.
    const auto staggered = lunorbit::dynamics::propagate_staggered( model, data.t0, x0, p, t1, options );
    REQUIRE( staggered );
    CHECK( staggered->x == lt.x );
    CHECK( identical( staggered->all, lt.all ) );
    CHECK( identical( staggered->chi, lt.chi ) );
}

TEST_CASE( "Two-pass, streamed pass 2 with a host batch (spec 0009 test 14)", "[two_pass]" )
{
    const auto& data = slice_data();
    const Model model = scaled_model();
    const Vec6d x0 = vec6( data.reference["scenarios"][0]["x0_km_kms"] );
    const Tdb t1 = data.t0 + Duration::from_days( 1 );
    const Tdb mid = data.t0 + Duration::from_seconds( 40'000 );
    const std::vector< double > p{ 1.0, 1.0 };
    const TwoPassOptions options{ .state = { .rtol = 1e-13, .atol = 1e-13 }, .threads = 1 };
    const auto stored = lunorbit::dynamics::propagate_two_pass( model, data.t0, x0, p, t1, options );
    REQUIRE( stored );
    const Tdb boundary = stored->nominal.segments[100].t;

    // Bitwise the stored form, whatever the chunks and the batch's threads.
    for ( const auto& [steps, threads] :
          { std::pair{ 1U, 1U }, std::pair{ 7U, 3U }, std::pair{ 256U, 1U }, std::pair{ 0U, 4U } } )
    {
        lunorbit::dynamics::HostJacobianBatch batch{ model, threads };
        TwoPassOptions o = options;
        o.batch = &batch;
        o.batch_steps = steps;
        const auto streamed = lunorbit::dynamics::propagate_two_pass( model, data.t0, x0, p, t1, o );
        REQUIRE( streamed );
        INFO( "chunks of " << steps << " steps, " << threads << " threads" );
        CHECK( streamed->nominal.segments.size() == stored->nominal.segments.size() );
        CHECK( streamed->nominal.end.x == stored->nominal.end.x );
        CHECK( identical( streamed->local( t1 ).value().all, stored->local( t1 ).value().all ) );
        CHECK( identical( streamed->local( mid ).value().all, stored->local( mid ).value().all ) );
        CHECK( identical( streamed->local( boundary ).value().all, stored->local( boundary ).value().all ) );
        CHECK( identical( streamed->local( t1 ).value().chi, stored->local( t1 ).value().chi ) );
    }

    // Errors: a batch for another model, the DOP853 method, a pass-1 failure, a node outside the ephemeris.
    const Model other = scaled_model();
    lunorbit::dynamics::HostJacobianBatch batch{ model };
    TwoPassOptions o = options;
    o.batch = &batch;
    const auto a = lunorbit::dynamics::propagate_two_pass( other, data.t0, x0, p, t1, o );
    REQUIRE( !a );
    CHECK( a.error().message.contains( "another model" ) );
    TwoPassOptions od = o;
    od.method = TwoPassMethod::Dop853;
    CHECK( !lunorbit::dynamics::propagate_two_pass( model, data.t0, x0, p, t1, od ) );
    TwoPassOptions few = o;
    few.state.max_steps = 50;
    const auto c = lunorbit::dynamics::propagate_two_pass( model, data.t0, x0, p, t1, few );
    REQUIRE( !c );
    CHECK( c.error().component == "dynamics.dop853" );
    using Node = lunorbit::dynamics::NodeJacobianBatch::Node;
    const std::vector< Node > nodes{ Node{ .t_ref = data.t0, .dt = 0.0, .x = x0 },
                                     Node{ .t_ref = data.t0 + Duration::from_days( 365 * 200 ), .dt = 0.0, .x = x0 } };
    std::vector< lunorbit::dynamics::NodeJacobian< 8 > > out( 2 );
    const auto e = batch.evaluate( p, nodes, std::span< lunorbit::dynamics::NodeJacobian< 8 > >{ out } );
    REQUIRE( !e );
    CHECK( e.error().message.starts_with( "node 1 " ) );
    CHECK( !batch.evaluate( p, nodes, std::span< lunorbit::dynamics::NodeJacobian< 8 > >{ out }.first( 1 ) ) );
}

TEST_CASE( "Two-pass: errors", "[two_pass]" )
{
    const auto& data = slice_data();
    const Model model = scaled_model();
    const Vec6d x0 = vec6( data.reference["scenarios"][0]["x0_km_kms"] );
    const Tdb t1 = data.t0 + Duration::from_days( 1 );
    const std::vector< double > one{ 1.0 };
    const std::vector< double > two{ 1.0, 1.0 };
    CHECK( !lunorbit::dynamics::propagate_two_pass( model, data.t0, x0, one, t1 ) );
    CHECK( !lunorbit::dynamics::propagate_staggered( model, data.t0, x0, one, t1 ) );
    for ( const std::size_t nodes : { 1U, 9U } )
    {
        const TwoPassOptions o{ .nodes = nodes };
        const auto a = lunorbit::dynamics::propagate_two_pass( model, data.t0, x0, two, t1, o );
        REQUIRE( !a );
        CHECK( a.error().message.contains( "Lobatto nodes" ) );
        CHECK( !lunorbit::dynamics::propagate_staggered( model, data.t0, x0, two, t1, o ) );
    }
}

} // namespace lunorbit_unity_id
