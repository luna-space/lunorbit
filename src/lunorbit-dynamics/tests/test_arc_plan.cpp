// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// The arcs' plan (lunorbit/dynamics/host/arc_plan.hpp; spec 0032 increment 3.3): section 2.2's rows of directions, the
// chains and the meetings, and the structure's errors.
#include <cstddef>
#include <cstdint>
#include <format>
#include <string>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/host/arc_plan.hpp"
#include "lunorbit/dynamics/host/trajectory_description.hpp"
#include "lunorbit/host/error.hpp"

namespace lunorbit_unity_id
{
namespace
{

namespace dyn = lunorbit::dynamics;

enum class At : std::uint8_t
{
    Open,
    State,
    Match,
};

// Arcs a, b, c, ... with these entries before them (a control point x<k> or a match m<k> at boundary k), and a
// control point at the last arc's end where `end`.
[[nodiscard]] dyn::TrajectoryDescription trajectory( const std::vector< At >& starts, bool end )
{
    dyn::TrajectoryDescription t{ .name = "t", .spacecraft = { .name = "sat" } };
    for ( std::size_t k = 0; k < starts.size(); ++k )
    {
        if ( starts[k] == At::State )
        {
            t.timeline.push_back(
                dyn::TimelineEntry{ .name = std::format( "x{}", k ), .type = dyn::EntryType::Control } );
        }
        else if ( starts[k] == At::Match )
        {
            t.timeline.push_back(
                dyn::TimelineEntry{ .name = std::format( "m{}", k ), .type = dyn::EntryType::Match } );
        }
        t.timeline.push_back(
            dyn::TimelineEntry{ .name = std::string( 1, static_cast< char >( 'a' + k ) ),
                                .dynamics = { .name = "full" } } );
    }
    if ( end )
    {
        t.timeline.push_back(
            dyn::TimelineEntry{ .name = std::format( "x{}", starts.size() ), .type = dyn::EntryType::Control } );
    }
    return t;
}

// The plan in a line: each arc's direction, origin and * from a state; each chain as direction@state[arcs]; each
// meeting as boundary:forward-backward (or -state).
[[nodiscard]] std::string line_of( const dyn::ArcPlan& p )
{
    const auto letter = []( dyn::ArcDirection d ) { return d == dyn::ArcDirection::Forward ? 'F' : 'B'; };
    std::string out;
    for ( const dyn::PlannedArc& a : p.arcs )
    {
        out +=
            std::format( "{}{}{}{}", out.empty() ? "" : " ", letter( a.direction ), a.origin, a.from_state ? "*" : "" );
    }
    out += " |";
    for ( const dyn::ArcChain& c : p.chains )
    {
        std::string arcs;
        for ( const std::size_t k : c.arcs )
        {
            arcs += std::format( "{}{}", arcs.empty() ? "" : " ", k );
        }
        out += std::format( " {}@{}[{}]", letter( c.direction ), c.state, arcs );
    }
    out += " |";
    for ( const dyn::Meeting& m : p.meetings )
    {
        out += std::format(
            " {}:{}-{}", m.boundary, m.forward_arc,
            m.backward_arc ? std::format( "{}", m.backward_arc.value_or( 0 ) ) : std::string{ "state" } );
    }
    return out;
}

[[nodiscard]] std::string plan_of( const std::vector< At >& starts, bool end )
{
    const auto p = dyn::arc_plan( trajectory( starts, end ) );
    REQUIRE( p );
    return line_of( *p );
}

[[nodiscard]] std::vector< std::string > errors_of( const std::vector< At >& starts, bool end )
{
    const auto p = dyn::arc_plan( trajectory( starts, end ) );
    REQUIRE_FALSE( p );
    std::vector< std::string > out;
    for ( const lunorbit::Error& e : p.error() )
    {
        out.push_back( std::format( "{}: {}", e.path, e.message ) );
    }
    return out;
}

TEST_CASE( "The arcs' plan: section 2.2's rows of directions (spec 0032 increment 3.3)", "[trajectory][plan]" )
{
    using enum At;
    // A state at the first start: everything forward.
    CHECK( plan_of( { State, Open, Open }, false ) == "F0* F1 F2 | F@0[0 1 2] |" );
    // A state at the last end only: everything backward.
    CHECK( plan_of( { Open, Open, Open }, true ) == "B1 B2 B3* | B@3[2 1 0] |" );
    // States at the first start and the last end, a match between: forward to it, backward after it.
    CHECK( plan_of( { State, Match, Open }, true ) == "F0* B2 B3* | F@0[0] B@3[2 1] | 1:0-1" );
    // A state at every arc's start: multiple shooting, forward, each flight meeting the next state.
    CHECK( plan_of( { State, State, State }, false ) == "F0* F1* F2* | F@0[0] F@1[1] F@2[2] | 1:0-state 2:1-state" );
    CHECK(
        plan_of( { State, State, State }, true ) ==
        "F0* F1* F2* | F@0[0] F@1[1] F@2[2] | 1:0-state 2:1-state 3:2-state" );
    // A state in the middle: backward before it, forward after.
    CHECK( plan_of( { Open, Open, State, Open }, false ) == "B1 B2* F2* F3 | B@2[1 0] F@2[2 3] |" );
    // A single arc from either end.
    CHECK( plan_of( { State }, false ) == "F0* | F@0[0] |" );
    CHECK( plan_of( { Open }, true ) == "B1* | B@1[0] |" );
}

TEST_CASE( "The arcs' plan: a match and multiple shooting together (spec 0032 increment 3.3)", "[trajectory][plan]" )
{
    using enum At;
    // States at boundaries 0, 4 and 6, a match at 2: forward from 0 to the match, backward from 4 to it, then
    // forward from 4 to the state at the end.
    CHECK(
        plan_of( { State, Open, Match, Open, State, Open }, true ) ==
        "F0* F1 B3 B4* F4* F5 | F@0[0 1] B@4[3 2] F@4[4 5] | 2:1-2 6:5-state" );
    // Before the first state backward, a match between the next two, after the last forward.
    CHECK(
        plan_of( { Open, State, Match, State, Open }, false ) ==
        "B1* F1* B3* F3* F4 | B@1[0] F@1[1] B@3[2] F@3[3 4] | 2:1-2" );
}

TEST_CASE( "The arcs' plan: the structure's errors (spec 0032 increment 3.3)", "[trajectory][plan]" )
{
    using enum At;
    using V = std::vector< std::string >;
    CHECK(
        errors_of( { Open, Open }, false ) ==
        V{ "timeline: no state: give a control point ('type: control': epoch, mass and orbit)" } );
    CHECK(
        errors_of( { Match, State }, false ) ==
        V{ "timeline.m0: a 'match' before the first state (timeline.x1): nothing propagates to it" } );
    CHECK(
        errors_of( { State, Match, Match }, true ) ==
        V{ "timeline.m2: a second 'match' between the states at timeline.x0 and timeline.x3" } );
    // Two entries at one boundary (section 12.1).
    dyn::TrajectoryDescription t = trajectory( { State, Open }, false );
    t.timeline.insert( t.timeline.begin() + 1, dyn::TimelineEntry{ .name = "m", .type = dyn::EntryType::Match } );
    const auto p = dyn::arc_plan( t );
    REQUIRE_FALSE( p );
    REQUIRE( p.error().size() == 1 );
    CHECK( p.error()[0].path == "timeline.m" );
    CHECK( p.error()[0].message == "a match beside the control point timeline.x0: one entry between two arcs" );
    CHECK( p.error()[0].component == "dynamics.trajectory" );
    CHECK_FALSE( dyn::arc_plan( dyn::TrajectoryDescription{} ) );
}

} // namespace
} // namespace lunorbit_unity_id
