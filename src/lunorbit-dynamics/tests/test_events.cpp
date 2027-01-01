// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Events (spec 0003, "Events"): stop condition (test 8), internal events with a jump of f against a piecewise
// SciPy reference (test 9), and the event step as a pure function: restart from a saved state with a pending
// event, fresh and warm workspaces, zero allocations (tests 7 and 10 with events).
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/dop853.hpp"
#include "lunorbit/dynamics/events.hpp"
#include "lunorbit/dynamics/host/trajectory.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/epoch.hpp"

#include "alloc_counter.hpp"
#include "json_reader.hpp"
#include "kepler.hpp"
#include "slice_support.hpp"
#include "test_models.hpp"

namespace lunorbit_unity_id
{

namespace
{

using lunorbit::Vec;
using lunorbit::Vec3d;
using lunorbit::Vec6d;
using lunorbit::dynamics::Crossing;
using lunorbit::dynamics::Dop853Segment;
using lunorbit::dynamics::Dop853Settings;
using lunorbit::dynamics::Dop853Workspace;
using lunorbit::dynamics::EventKind;
using lunorbit::dynamics::EventSettings;
using lunorbit::dynamics::NoError;
using lunorbit::dynamics::NoStop;
using lunorbit::dynamics::StopCondition;
using lunorbit::dynamics::test::Json;
using lunorbit::dynamics::test::Kepler;
using lunorbit::dynamics::test::kepler_state;
using lunorbit::dynamics::test::NodeEvent;
using lunorbit::dynamics::test::NorthKick;
using lunorbit::dynamics::test::slice_data;
using lunorbit::dynamics::test::Tdb;
using lunorbit::dynamics::test::vec6;
using lunorbit::time_frames::Duration;
using Node = StopCondition< NodeEvent< NoError > >;
using namespace lunorbit::time_frames::literals;

double position_error( const Vec6d& a, const Vec6d& b )
{
    return ( a.head< 3 >() - b.head< 3 >() ).norm();
}

// First node crossing of the analytical Kepler orbit in the given direction (along increasing time), searching
// forwards (sign = +1) or backwards (sign = -1) from t = 0: a 10 s scan of z( t ), then Newton on z with
// z' = v_z.
double analytic_node( const Vec6d& x0, double mu, Crossing crossing, double sign )
{
    double t_prev = 0.0;
    double z_prev = x0[2];
    for ( int k = 1; k < 100'000; ++k )
    {
        const double t = sign * 10.0 * static_cast< double >( k );
        const double z = kepler_state( x0, mu, t )[2];
        const bool crossed = ( z_prev < 0.0 ) != ( z < 0.0 );
        const bool rising = sign > 0.0 ? z > z_prev : z < z_prev;
        if ( crossed && ( crossing == Crossing::Either || ( crossing == Crossing::Rising ) == rising ) )
        {
            double tn = 0.5 * ( t_prev + t );
            for ( int it = 0; it < 50; ++it )
            {
                const Vec6d x = kepler_state( x0, mu, tn );
                const double step = x[2] / x[5];
                tn -= step;
                if ( std::fabs( step ) < 1e-14 )
                {
                    break;
                }
            }
            return tn;
        }
        t_prev = t;
        z_prev = z;
    }
    return std::nan( "" );
}

Vec6d leo_x0()
{
    return vec6( slice_data().reference["scenarios"][0]["x0_km_kms"] );
}

const Json& event_reference()
{
    static const Json ref = lunorbit::dynamics::test::load_json( LUNORBIT_EVENT_REFERENCE_PATH );
    return ref;
}

NorthKick north_kick()
{
    const Json& ref = event_reference();
    const Json& a = ref["accel_km_s2"];
    return NorthKick{ .mu = ref["mu_km3_s2"].num(), .accel = Vec3d{ a[0].num(), a[1].num(), a[2].num() } };
}

} // namespace

TEST_CASE( "Stop condition: node crossings of a Kepler LEO (spec 0003 test 8)", "[events]" )
{
    const double mu = slice_data().earth.mu;
    const Kepler f{ .mu = mu };
    const Vec6d x0 = leo_x0();
    const Tdb t0 = slice_data().t0;
    const Dop853Settings s{ .rtol = 1e-13, .atol = 1e-13 };
    const EventSettings ev{};

    for ( const Crossing c : { Crossing::Rising, Crossing::Falling, Crossing::Either } )
    {
        for ( const double sign : { 1.0, -1.0 } )
        {
            const Tdb t_max = t0 + Duration::from_days( sign > 0.0 ? 1 : -1 );
            const auto arc =
                lunorbit::dynamics::propagate_to_event( f, s, ev, Node{ .crossing = c }, t0, x0, t_max, 0.0 );
            REQUIRE( arc );
            REQUIRE( arc->end.stopped );
            const double t_e = ( arc->end.t - t0 ).to_seconds();
            const double t_ref = analytic_node( x0, mu, c, sign );
            const double dr = position_error( arc->end.x, kepler_state( x0, mu, t_e ) );
            INFO(
                "crossing " << static_cast< int >( c ) << " direction " << sign << ": t_e " << t_e << " s, error "
                            << t_e - t_ref << " s, |dr| " << dr << " km, discarded " << arc->state.discarded );
            CHECK( std::fabs( t_e - t_ref ) <= 1e-9 );
            CHECK( dr <= 1e-6 );
            // The last step was re-taken to end exactly at t_e; the event is recorded once.
            CHECK( arc->state.discarded >= 1 );
            CHECK( arc->trajectory.end.t == arc->end.t );
            CHECK( arc->trajectory.segments.back().end() == arc->end.t );
            REQUIRE( arc->events.size() == 1 );
            CHECK( arc->events[0].kind == EventKind::Stopped );
            CHECK( arc->events[0].t == arc->end.t );
            if ( c != Crossing::Either )
            {
                CHECK( arc->events[0].rising == ( c == Crossing::Rising ) );
            }
        }
    }

    // No crossing before t_max: the arc ends at t_max.
    const double t_first = analytic_node( x0, mu, Crossing::Either, 1.0 );
    const Tdb t_short = t0 + Duration::from_seconds( static_cast< std::int64_t >( 0.5 * t_first ) );
    const auto arc = lunorbit::dynamics::propagate_to_event( f, s, ev, Node{}, t0, x0, t_short, 0.0 );
    REQUIRE( arc );
    CHECK_FALSE( arc->end.stopped );
    CHECK( arc->end.t == t_short );
    CHECK( arc->events.empty() );
}

TEST_CASE( "Stop condition: a root at the initial epoch does not count", "[events]" )
{
    const double mu = slice_data().earth.mu;
    const Kepler f{ .mu = mu };
    const Vec6d x0 = leo_x0();
    const Tdb t0 = slice_data().t0;
    const Dop853Settings s{ .rtol = 1e-13, .atol = 1e-13 };
    const auto first = lunorbit::dynamics::propagate_to_event(
        f, s, EventSettings{}, Node{ .crossing = Crossing::Rising }, t0, x0, t0 + 1_day, 0.0 );
    REQUIRE( first );
    // Restart on the node (z = 0 up to a residual): the next stop is the following ascending node, one orbit later.
    const auto second = lunorbit::dynamics::propagate_to_event(
        f, s, EventSettings{}, Node{ .crossing = Crossing::Rising }, first->end.t, first->end.x, first->end.t + 1_day,
        0.0 );
    REQUIRE( second );
    REQUIRE( second->end.stopped );
    const double r = x0.head< 3 >().norm();
    const double period = 2.0 * std::acos( -1.0 ) * std::sqrt( r * r * r / mu );
    CHECK( ( second->end.t - first->end.t ).to_seconds() > 0.9 * period );
}

TEST_CASE( "Internal events: jump of f at z = 0 against a piecewise SciPy reference (spec 0003 test 9)", "[events]" )
{
    const Json& ref = event_reference();
    const NorthKick f = north_kick();
    const Vec6d x0 = vec6( ref["x0_km_kms"] );
    const Tdb t0 = slice_data().t0;
    const Tdb t_end = t0 + Duration::from_seconds( static_cast< std::int64_t >( ref["t_end_s"].num() ) );
    const Dop853Settings s{ .rtol = 1e-12, .atol = 1e-12 };
    const auto arc = lunorbit::dynamics::propagate_events(
        f, s, EventSettings{}, NoStop{}, t0, x0, t_end, 0.0, NorthKick::mode_at( x0 ) );
    REQUIRE( arc );

    const Json& best = ref["runs"][1]; // SciPy at tolerance 1e-13
    const Json& epochs = best["switch_epochs_s"];
    REQUIRE( arc->events.size() == epochs.size() );
    double dt_max = 0.0;
    for ( std::size_t k = 0; k < arc->events.size(); ++k )
    {
        const auto& e = arc->events[k];
        CHECK( e.kind == EventKind::Switched );
        CHECK( e.rising == ( k % 2 == 1 ) ); // x0 is north and moving north: descending node first
        dt_max = std::max( dt_max, std::fabs( ( e.t - t0 ).to_seconds() - epochs[k].num() ) );
    }

    // No accepted step straddles a switch.
    std::size_t straddling = 0;
    for ( const auto& e : arc->events )
    {
        straddling += static_cast< std::size_t >( std::ranges::count_if(
            arc->trajectory.segments,
            [&]( const Dop853Segment< double, 6, lunorbit::time_frames::TimeScale::TDB >& seg )
            { return seg.t < e.t && e.t < seg.end(); } ) );
    }
    CHECK( straddling == 0 );

    // Final state: 10 x the tolerance-implied error (accepted steps x rtol x |r0|).
    const Vec6d x_ref = vec6( best["x_end_km_kms"] );
    const double dr = position_error( arc->trajectory.end.x, x_ref );
    const auto steps = static_cast< double >( arc->state.core.accepted );
    const double bound = 10.0 * steps * s.rtol * x0.head< 3 >().norm();
    CHECK( arc->state.mode == NorthKick::mode_at( arc->trajectory.end.x ) );

    // Without event handling (f branches on z), steps straddle the jump: many more rejections.
    const lunorbit::dynamics::test::BranchingKick branching{ .model = f };
    const auto plain = lunorbit::dynamics::propagate( branching, s, t0, x0, t_end );
    REQUIRE( plain );
    const double dr_plain = position_error( plain->end.x, x_ref );
    INFO(
        "switches " << arc->events.size() << ", max |dt_switch| " << dt_max << " s (SciPy 1e-12 vs 1e-13: "
                    << ref["reference_error_estimate"]["switch_epoch_s"].num() << " s); steps "
                    << arc->state.core.accepted << ", rejected " << arc->state.core.rejected << ", discarded "
                    << arc->state.discarded << "; |dr| " << dr << " km (bound " << bound << "); without events: steps "
                    << plain->end.accepted << ", rejected " << plain->end.rejected << ", |dr| " << dr_plain << " km" );
    CHECK( dt_max <= 1e-6 );
    CHECK( dr <= bound );
    CHECK( plain->end.rejected > 2 * arc->state.core.rejected + 10 );
}

TEST_CASE(
    "Event step: restart with a pending event, fresh vs warm workspace, no allocations (spec 0003 tests 7, 10)",
    "[events]" )
{
    const NorthKick f = north_kick();
    const Vec6d x0 = leo_x0();
    const Tdb t0 = slice_data().t0;
    const Tdb t_end = t0 + 6_h;
    const Dop853Settings s{ .rtol = 1e-12, .atol = 1e-12 };
    const EventSettings ev{};
    const NoStop stop{};
    const auto start =
        lunorbit::dynamics::dop853_event_start( f, s, ev, stop, t0, x0, t_end, 0.0, NorthKick::mode_at( x0 ) );
    REQUIRE( start );

    // One run, saving the state at the first discarded step (an event pending).
    Dop853Workspace< double, 6 > ws{};
    Dop853Workspace< double, 6 > fresh{};
    Dop853Segment< double, 6, lunorbit::time_frames::TimeScale::TDB > seg{};
    Dop853Segment< double, 6, lunorbit::time_frames::TimeScale::TDB > seg_fresh{};
    auto state = *start;
    auto saved = state;
    bool have_saved = false;
    bool workspaces_agree = true;
    const std::size_t before = lunorbit::dynamics::test::allocation_count();
    while ( state.pending || state.core.t != t_end )
    {
        const auto a = lunorbit::dynamics::dop853_event_step( f, s, ev, stop, t_end, state, ws, seg );
        for ( auto& k : fresh.k ) // poisoned: the workspace never changes a result (ADR-0028)
        {
            k.setConstant( std::numeric_limits< double >::quiet_NaN() );
        }
        const auto b = lunorbit::dynamics::dop853_event_step( f, s, ev, stop, t_end, state, fresh, seg_fresh );
        REQUIRE( a );
        REQUIRE( b );
        workspaces_agree = workspaces_agree && a->state.core.t == b->state.core.t &&
                           a->state.core.x == b->state.core.x && a->state.core.h == b->state.core.h &&
                           a->state.pending == b->state.pending;
        state = a->state;
        if ( !have_saved && state.pending )
        {
            saved = state;
            have_saved = true;
        }
    }
    const std::size_t allocations = lunorbit::dynamics::test::allocation_count() - before;
    REQUIRE( have_saved );
    CHECK( workspaces_agree );
    CHECK( allocations == 0 );
    CHECK( state.switches >= 4 );

    Dop853Workspace< double, 6 > ws2{};
    const auto restarted = lunorbit::dynamics::dop853_integrate_events(
        f, s, ev, stop, t_end, saved, ws2, []( const auto& /*seg*/ ) {}, []( const auto& /*event*/ ) {} );
    REQUIRE( restarted );
    CHECK( restarted->core.t == state.core.t );
    CHECK( restarted->core.x == state.core.x );
    CHECK( restarted->switches == state.switches );
    CHECK( restarted->mode == state.mode );
}

TEST_CASE( "Events: invalid settings are rejected", "[events]" )
{
    const Kepler f{ .mu = slice_data().earth.mu };
    const Tdb t0 = slice_data().t0;
    const auto r = lunorbit::dynamics::propagate_to_event(
        f, Dop853Settings{}, EventSettings{ .tol_t = 0.0 }, Node{}, t0, leo_x0(), t0 + 1_h, 0.0 );
    REQUIRE_FALSE( r );
}

} // namespace lunorbit_unity_id
