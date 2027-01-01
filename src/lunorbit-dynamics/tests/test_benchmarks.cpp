// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Performance measures (recorded, not gated; spec 0003 test 11, spec 0004 test 7, ADR-0028 item 9). Hidden
// test case: run with
//   build/release/src/lunorbit-dynamics/tests/lunorbit_dynamics_tests "[benchmark]"
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <format>
#include <print>
#include <span>
#include <string>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/dop853.hpp"
#include "lunorbit/dynamics/events.hpp"
#include "lunorbit/dynamics/host/lobatto.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/model_boundary.hpp"
#include "lunorbit/dynamics/host/trajectory.hpp"
#include "lunorbit/dynamics/host/two_pass.hpp"
#include "lunorbit/dynamics/lobatto.hpp"
#include "lunorbit/dynamics/slice_dynamics.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/host/dynamic.hpp"
#include "lunorbit/math/host/variables.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/spk.hpp"
#include "lunorbit/time_frames/spk_chain.hpp"

#include "slice_support.hpp"

namespace lunorbit_unity_id
{

namespace
{

using lunorbit::Vec;
using lunorbit::Vec6d;
using lunorbit::dynamics::Dop853Settings;
using lunorbit::dynamics::Dop853Workspace;
using lunorbit::dynamics::SliceDynamics;
using lunorbit::dynamics::test::slice_data;
using lunorbit::dynamics::test::Tdb;
using Clock = std::chrono::steady_clock;
using namespace lunorbit::time_frames::literals;

template< class T >
Vec< T, 6 > seeded( const Vec6d& x )
{
    Vec< T, 6 > xd;
    for ( Eigen::Index i = 0; i < 6; ++i )
    {
        if constexpr ( std::same_as< T, double > )
        {
            xd[i] = x[i];
        }
        else
        {
            xd[i] = T::variable( x[i], static_cast< std::size_t >( i ) );
        }
    }
    return xd;
}

double seconds_since( Clock::time_point start )
{
    return std::chrono::duration< double >( Clock::now() - start ).count();
}

template< class T, class F >
void measure( const char* label, const F& f, const Vec6d& x0 )
{
    const Tdb t0 = slice_data().t0;
    const Tdb t1 = t0 + 1_day;
    const Dop853Settings s{ .rtol = 1e-13, .atol = 1e-13 };
    const Vec< T, 6 > xs = seeded< T >( x0 );

    // Right-hand side alone.
    constexpr int calls = 20'000;
    double sink = 0.0;
    auto start = Clock::now();
    for ( int k = 0; k < calls; ++k )
    {
        const auto r = f( t0, static_cast< double >( k ), xs );
        sink += lunorbit::math::primal( ( *r )[3] );
    }
    const double per_rhs = seconds_since( start ) / calls;

    // Propagation with dense output (one day, LEO).
    constexpr int repeats = 5;
    std::int64_t steps = 0;
    std::int64_t evaluations = 0;
    start = Clock::now();
    for ( int k = 0; k < repeats; ++k )
    {
        const auto st = lunorbit::dynamics::dop853_start( f, s, t0, xs, t1 );
        Dop853Workspace< T, 6 > ws{};
        const auto end = lunorbit::dynamics::dop853_integrate( f, s, t1, *st, ws, []( const auto& /*segment*/ ) {} );
        steps += end->accepted + end->rejected;
        evaluations += end->evaluations;
        sink += lunorbit::math::primal( end->x[0] );
    }
    const double total = seconds_since( start );
    std::println(
        "{:<42} {:9.3f} us/rhs {:9.3f} us/step {:9.3f} us/rhs-in-step {:10.3f} ms/day   ({})", label, per_rhs * 1e6,
        total / static_cast< double >( steps ) * 1e6, total / static_cast< double >( evaluations ) * 1e6,
        total / repeats * 1e3, sink * 0.0 );
}

// A stop condition that never fires (the plane z = -10^6 km): the cost of the event check per step.
struct FarPlane
{
    template< lunorbit::time_frames::TimeScale S, class Dt, class T, int N >
    lunorbit::Expected< T, lunorbit::time_frames::DafError > operator()(
        const lunorbit::time_frames::Epoch< S >& /*t*/, const Dt& /*dt*/, const Vec< T, N >& x ) const noexcept
    {
        return x[2] + 1e6;
    }
};

template< class T >
void measure_event_check( const char* label, const SliceDynamics& f, const Vec6d& x0 )
{
    const Tdb t0 = slice_data().t0;
    const Tdb t1 = t0 + 1_day;
    const Dop853Settings s{ .rtol = 1e-13, .atol = 1e-13 };
    const Vec< T, 6 > xs = seeded< T >( x0 );
    constexpr int repeats = 5;
    double sink = 0.0;

    std::int64_t steps = 0;
    auto start = Clock::now();
    for ( int k = 0; k < repeats; ++k )
    {
        const auto st = lunorbit::dynamics::dop853_start( f, s, t0, xs, t1 );
        Dop853Workspace< T, 6 > ws{};
        const auto end = lunorbit::dynamics::dop853_integrate( f, s, t1, *st, ws, []( const auto& /*segment*/ ) {} );
        steps += end->accepted + end->rejected;
        sink += lunorbit::math::primal( end->x[0] );
    }
    const double plain = seconds_since( start ) / static_cast< double >( steps );

    const lunorbit::dynamics::Unswitched< SliceDynamics > model{ .model = &f };
    const lunorbit::dynamics::StopCondition< FarPlane > stop{};
    const lunorbit::dynamics::EventSettings ev{};
    steps = 0;
    start = Clock::now();
    for ( int k = 0; k < repeats; ++k )
    {
        const auto st =
            lunorbit::dynamics::dop853_event_start( model, s, ev, stop, t0, xs, t1, 0.0, lunorbit::dynamics::NoMode{} );
        Dop853Workspace< T, 6 > ws{};
        const auto end = lunorbit::dynamics::dop853_integrate_events(
            model, s, ev, stop, t1, *st, ws, []( const auto& /*segment*/ ) {}, []( const auto& /*event*/ ) {} );
        steps += end->core.accepted + end->core.rejected;
        sink += lunorbit::math::primal( end->core.x[0] );
    }
    const double checked = seconds_since( start ) / static_cast< double >( steps );
    std::println(
        "{:<42} {:9.3f} us/step {:9.3f} us/step with a stop condition: +{:.3f} us ({:.1f} %)   ({})", label,
        plain * 1e6, checked * 1e6, ( checked - plain ) * 1e6, ( checked / plain - 1.0 ) * 100.0, sink * 0.0 );
}

// The ephemeris part of the J2ThirdBody right-hand side (spec 0007 test 7): Moon and Sun w.r.t. Earth, by the
// per-call chain search (spk_state, full states) and by the model's chain blocks (positions, shared segments).
void measure_ephemeris( const lunorbit::dynamics::ModelView& view )
{
    const auto& data = slice_data();
    const auto images = data.kernels.images();
    const auto segments = data.kernels.segments();
    constexpr int calls = 200'000;
    double sink = 0.0;
    auto start = Clock::now();
    for ( int k = 0; k < calls; ++k )
    {
        const double dt = 0.37 * static_cast< double >( k );
        sink += ( *lunorbit::time_frames::spk_state( images, segments, 301, 399, data.t0, dt ) )[0];
        sink += ( *lunorbit::time_frames::spk_state( images, segments, 10, 399, data.t0, dt ) )[0];
    }
    const double search = seconds_since( start ) / calls;
    start = Clock::now();
    for ( int k = 0; k < calls; ++k )
    {
        const double dt = 0.37 * static_cast< double >( k );
        lunorbit::time_frames::SharedSegments< double > shared{};
        for ( const auto& pair : view.pairs )
        {
            sink += ( *lunorbit::time_frames::pair_position( view.chains, pair, data.t0, dt, shared ) )[0];
        }
    }
    const double blocks = seconds_since( start ) / calls;
    std::println(
        "{:<42} {:9.3f} us chain search {:9.3f} us chain blocks: {:.2f} x   ({})", "Ephemeris, Moon and Sun",
        search * 1e6, blocks * 1e6, search / blocks, sink * 0.0 );
}

// One day of LEO with the slice model and two parameters (GM and J2 scales): the boundary of spec 0007 increment 3
// against carrying the global columns through the integrator (spec 0007 test 14, recorded).
void measure_boundary()
{
    using Global = lunorbit::math::Dual< double, lunorbit::math::Dynamic >;
    using D8 = lunorbit::math::Dual< double, lunorbit::math::Static< 8 > >;
    const auto& data = slice_data();
    lunorbit::dynamics::ModelDescription d = lunorbit::dynamics::test::slice_description( "J2ThirdBody" );
    d.parameters = { { .name = "earth_gm_scale" }, { .name = "j2_scale" } };
    std::get< lunorbit::dynamics::PointMass >( d.dynamics.forces[0] ).scale = "earth_gm_scale";
    std::get< lunorbit::dynamics::ZonalJ2 >( d.dynamics.forces[1] ).scale = "j2_scale";
    const auto model = lunorbit::dynamics::build( std::move( d ) );
    REQUIRE( model );
    const Vec6d x0 = lunorbit::dynamics::test::vec6( data.reference["scenarios"][0]["x0_km_kms"] );
    const Tdb t1 = data.t0 + 1_day;
    const Dop853Settings settings{ .rtol = 1e-13, .atol = 1e-13 };
    const lunorbit::dynamics::Options options{ .rtol = 1e-13, .atol = 1e-13 };
    const auto time = []( const char* label, const auto& run )
    {
        run();
        constexpr int repeats = 5;
        const auto start = Clock::now();
        for ( int k = 0; k < repeats; ++k )
        {
            run();
        }
        std::println( "  {:<54} {:7.2f} ms / day", label, 1e3 * seconds_since( start ) / repeats );
    };

    lunorbit::ad::Variables vars;
    const auto x0v = vars.add( "x0", x0 );
    vars.add( "earth_gm_scale", 1.0 );
    vars.add( "j2_scale", 1.0 );
    const auto p = lunorbit::dynamics::parameter_values( *model, vars ).value();
    // 20 global columns: x0 also depends on 12 more variables.
    const auto extra = vars.add( "extra", Vec< double, 12 >::Zero().eval() );
    Vec< Global, 6 > x0v20;
    for ( int i = 0; i < 6; ++i )
    {
        x0v20[i] = x0v[i] + 1e-3 * extra[i] + 1e-3 * extra[i + 6];
    }
    Vec< D8, 6 > x8;
    for ( int i = 0; i < 6; ++i )
    {
        x8[i] = D8::variable( x0[i], static_cast< std::size_t >( i ) );
    }
    const std::vector< D8 > p8{ D8::variable( 1.0, 6 ), D8::variable( 1.0, 7 ) };

    std::println( "\nParameter columns (slice J2ThirdBody, 2 parameters, LEO, 1 day, rtol = atol = 1e-13)" );
    time(
        "boundary: 8 local columns, 8 global",
        [&] { REQUIRE( lunorbit::dynamics::propagate_boundary( *model, data.t0, x0v, p, t1, options ) ); } );
    time(
        "boundary: 8 local columns, 20 global",
        [&] { REQUIRE( lunorbit::dynamics::propagate_boundary( *model, data.t0, x0v20, p, t1, options ) ); } );
    time(
        "co-propagation: 8 global columns (Dynamic)",
        [&]
        {
            REQUIRE(
                lunorbit::dynamics::propagate(
                    model->dynamics( std::span< const Global >{ p } ).value(), settings, data.t0, x0v, t1 ) );
        } );
    time(
        "co-propagation: 20 global columns (Dynamic)",
        [&]
        {
            REQUIRE(
                lunorbit::dynamics::propagate(
                    model->dynamics( std::span< const Global >{ p } ).value(), settings, data.t0, x0v20, t1 ) );
        } );
    time(
        "co-propagation: 8 columns (Static<8>)",
        [&]
        {
            REQUIRE(
                lunorbit::dynamics::propagate(
                    model->dynamics( std::span< const D8 >{ p8 } ).value(), settings, data.t0, x8, t1 ) );
        } );
}

// Two-pass sensitivities against the co-propagated boundary (spec 0009 test 4, recorded): 1 and 10 days.
void measure_two_pass()
{
    using Global = lunorbit::math::Dual< double, lunorbit::math::Dynamic >;
    const auto& data = slice_data();
    lunorbit::dynamics::ModelDescription d = lunorbit::dynamics::test::slice_description( "J2ThirdBody" );
    d.dynamics.span.reset(); // the ephemeris coverage, for 10 days
    d.parameters = { { .name = "earth_gm_scale" }, { .name = "j2_scale" } };
    std::get< lunorbit::dynamics::PointMass >( d.dynamics.forces[0] ).scale = "earth_gm_scale";
    std::get< lunorbit::dynamics::ZonalJ2 >( d.dynamics.forces[1] ).scale = "j2_scale";
    const auto model = lunorbit::dynamics::build( std::move( d ) );
    REQUIRE( model );
    const Vec6d x0 = lunorbit::dynamics::test::vec6( data.reference["scenarios"][0]["x0_km_kms"] );
    const std::vector< double > p{ 1.0, 1.0 };
    const std::vector< Global > pg{ Global{ 1.0 }, Global{ 1.0 } };
    const lunorbit::dynamics::Options state{ .rtol = 1e-13, .atol = 1e-13 };
    std::println( "\nTwo-pass sensitivities (spec 0009; slice J2ThirdBody, 2 parameters, LEO, 1e-13)" );
    for ( const int days : { 1, 10 } )
    {
        const Tdb t1 = data.t0 + lunorbit::time_frames::Duration::from_days( days );
        const auto time = [&]( const std::string& label, const auto& run )
        {
            run();
            constexpr int repeats = 3;
            const auto start = Clock::now();
            for ( int k = 0; k < repeats; ++k )
            {
                run();
            }
            std::println( "  {:2} d  {:<44} {:8.1f} ms", days, label, 1e3 * seconds_since( start ) / repeats );
        };
        lunorbit::ad::Variables vars;
        const auto x0v = vars.add( "x0", x0 );
        time(
            "co-propagated boundary, 8 local columns",
            [&] { REQUIRE( lunorbit::dynamics::propagate_boundary( *model, data.t0, x0v, pg, t1, state ) ); } );
        const auto f = model->dynamics( std::span< const double >{ p } ).value();
        const lunorbit::dynamics::Dop853Settings settings{ .rtol = 1e-13, .atol = 1e-13 };
        time(
            "pass 1 alone (double)",
            [&] { REQUIRE( lunorbit::dynamics::propagate( f, settings, data.t0, x0, t1 ) ); } );
        {
            // The Jacobians of the Lobatto pass 2 alone (6 nodes: 5 per step), to split its cost.
            using D8 = lunorbit::math::Dual< double, lunorbit::math::Static< 8 > >;
            const std::vector< D8 > p8{ D8::variable( 1.0, 6 ), D8::variable( 1.0, 7 ) };
            const auto f8 = model->dynamics( std::span< const D8 >{ p8 } ).value();
            const auto nominal = lunorbit::dynamics::propagate( f, settings, data.t0, x0, t1 ).value();
            const auto tableau = lunorbit::dynamics::lobatto_tableau( 6 ).value();
            time(
                "Lobatto 6 nodes: the 5 Jacobians per step alone",
                [&]
                {
                    double sum = 0.0;
                    for ( const auto& seg : nominal.segments )
                    {
                        for ( std::size_t j = 1; j < 6; ++j )
                        {
                            const double c = tableau.c[j];
                            const auto jj = lunorbit::dynamics::node_jacobian< 8 >(
                                f8, seg.t, c * seg.h, lunorbit::dynamics::dense_state( seg, c ) );
                            sum += jj.value()( 0, 0 );
                        }
                    }
                    REQUIRE( sum != 0.0 );
                } );
            time(
                "Lobatto 6 nodes: the steps alone (no storage)",
                [&]
                {
                    const auto& segs = nominal.segments;
                    auto jacobian = lunorbit::dynamics::node_jacobian< 8 >( f8, segs[0].t, 0.0, segs[0].r[0] ).value();
                    double sum = 0.0;
                    for ( std::size_t i = 0; i < segs.size(); ++i )
                    {
                        const Vec6d& x_end = i + 1 < segs.size() ? segs[i + 1].r[0] : nominal.end.x;
                        lunorbit::dynamics::LobattoStep< 8 > step;
                        const auto e =
                            lunorbit::dynamics::lobatto_step< 8 >( tableau, f8, segs[i], x_end, jacobian, step );
                        REQUIRE( e.status == lunorbit::dynamics::IntegrationStatus::Ok );
                        jacobian = step.end_jacobian;
                        sum += step.y( 0, 0 );
                    }
                    REQUIRE( sum != 0.0 );
                } );
        }
        for ( const std::size_t threads : { 1U, 2U, 4U, 8U, 16U } )
        {
            const lunorbit::dynamics::TwoPassOptions o{ .state = state,
                                                        .method = lunorbit::dynamics::TwoPassMethod::Dop853,
                                                        .rtol = 1e-13,
                                                        .atol = 1e-13,
                                                        .segments = 64,
                                                        .threads = threads };
            time(
                std::format( "two-pass DOP853 (64 segments), {} threads", threads ),
                [&] { REQUIRE( lunorbit::dynamics::propagate_two_pass( *model, data.t0, x0, p, t1, o ) ); } );
        }
        for ( const std::size_t nodes : { 5U, 6U } )
        {
            for ( const std::size_t threads : { 1U, 2U, 4U, 8U, 16U } )
            {
                const lunorbit::dynamics::TwoPassOptions o{ .state = state, .nodes = nodes, .threads = threads };
                time(
                    std::format( "two-pass Lobatto {} nodes, {} threads", nodes, threads ),
                    [&] { REQUIRE( lunorbit::dynamics::propagate_two_pass( *model, data.t0, x0, p, t1, o ) ); } );
            }
            const lunorbit::dynamics::TwoPassOptions o{ .state = state, .nodes = nodes };
            time(
                std::format( "staggered Lobatto {} nodes (end only)", nodes ),
                [&] { REQUIRE( lunorbit::dynamics::propagate_staggered( *model, data.t0, x0, p, t1, o ) ); } );
        }
    }
}

} // namespace

TEST_CASE( "Performance: DOP853 slice propagation per step and per RHS evaluation", "[.][benchmark]" )
{
    using D6 = lunorbit::math::Dual< double, lunorbit::math::Static< 6 > >;
    using D7 = lunorbit::math::Dual< double, lunorbit::math::Static< 7 > >;
    const Vec6d x0 = lunorbit::dynamics::test::vec6( slice_data().reference["scenarios"][0]["x0_km_kms"] );
    const SliceDynamics j2 = slice_data().dynamics( "TwoBodyJ2" );
    const SliceDynamics third = slice_data().dynamics( "J2ThirdBody" );
    std::println( "\nDOP853, LEO, 1 day, rtol = atol = 1e-13, dense output on" );
    measure< double >( "TwoBodyJ2   double", j2, x0 );
    measure< D6 >( "TwoBodyJ2   Dual<double, Static<6>>", j2, x0 );
    measure< D7 >( "TwoBodyJ2   Dual<double, Static<7>>", j2, x0 );
    measure< double >( "J2ThirdBody double", third, x0 );
    measure< D6 >( "J2ThirdBody Dual<double, Static<6>>", third, x0 );
    measure< D7 >( "J2ThirdBody Dual<double, Static<7>>", third, x0 );
    // The same model built from a description (spec 0007 test 7): chains resolved at build.
    const auto model = lunorbit::dynamics::build( lunorbit::dynamics::test::slice_description( "J2ThirdBody" ) );
    REQUIRE( model );
    const auto plan = model->dynamics();
    measure< double >( "Model J2ThirdBody double", plan, x0 );
    measure< D6 >( "Model J2ThirdBody Dual<double, Static<6>>", plan, x0 );
    measure< D7 >( "Model J2ThirdBody Dual<double, Static<7>>", plan, x0 );
    measure_ephemeris( model->view() );
    measure_boundary();
    measure_two_pass();
    std::println( "\nEvent check overhead (stop condition evaluated after every step, never firing)" );
    measure_event_check< double >( "TwoBodyJ2   double", j2, x0 );
    measure_event_check< D6 >( "TwoBodyJ2   Dual<double, Static<6>>", j2, x0 );
    measure_event_check< double >( "J2ThirdBody double", third, x0 );
    measure_event_check< D6 >( "J2ThirdBody Dual<double, Static<6>>", third, x0 );
    SUCCEED();
}

} // namespace lunorbit_unity_id
