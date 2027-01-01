// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The arcs' plan (spec 0032 sections 2.2 and 6.2), tier H: each arc's direction and the boundary it is flown from, the
// chains of arcs flown one after another from one state, and the meetings, where two propagations meet. Arc k runs
// from boundary k to boundary k + 1; a state sits at an arc's start (boundary k) or the last arc's end (boundary n).
#include <cstddef>
#include <cstdint>
#include <expected>
#include <optional>
#include <utility>
#include <vector>

#include "lunorbit/dynamics/host/trajectory_description.hpp"
#include "lunorbit/host/error.hpp"

namespace lunorbit::dynamics
{

enum class ArcDirection : std::uint8_t
{
    Forward,  // from its start boundary to its end
    Backward, // from its end boundary to its start
};

// NOLINTBEGIN(readability-redundant-member-init)

// An arc's place in the plan: its direction and its origin, the boundary it is flown from (k forward, k + 1
// backward), where a state sits or its neighbour's flight ends (the arc before it forward, after it backward).
struct PlannedArc
{
    ArcDirection direction{ ArcDirection::Forward };
    std::size_t origin{ 0 };
    bool from_state{ false };
};

// Arcs flown one after another from one state, in the order flown: the first from the state, each next from the end
// of the one before. Chains do not depend on each other (spec 0032 section 6.4: a task each).
struct ArcChain
{
    ArcDirection direction{ ArcDirection::Forward };
    std::size_t state{ 0 }; // the state's boundary
    std::vector< std::size_t > arcs{};
};

// Where two propagations meet (section 2.2 rule 4): at `boundary`, the forward side's arc and the backward side's (a
// `match`) or the state at the boundary (a forward flight reaching the next state, multiple shooting).
struct Meeting
{
    std::size_t boundary{ 0 };
    std::size_t forward_arc{ 0 };
    std::optional< std::size_t > backward_arc{}; // none: the state at the boundary
};

struct ArcPlan
{
    std::vector< PlannedArc > arcs{};    // one per arc, in flight order
    std::vector< std::size_t > states{}; // the boundaries that hold a state, increasing
    std::vector< ArcChain > chains{};    // by state; at each the backward chain before the forward
    std::vector< Meeting > meetings{};   // by boundary
};

// NOLINTEND(readability-redundant-member-init)

namespace detail::arc_plan_impl
{

enum class Boundary : std::uint8_t
{
    Open,  // an arc continues across it
    State, // a state sits there
    Match, // an arc's `start: match`
};

// Section 2.2 rules 1 to 3: arc k's direction from the states s1 < ... < sm and the matches between them.
[[nodiscard]] inline ArcDirection direction_of(
    std::size_t k, const std::vector< std::size_t >& states, const std::vector< Boundary >& kinds )
{
    if ( k < states.front() )
    {
        return ArcDirection::Backward; // rule 1: before s1, from s1
    }
    if ( k >= states.back() )
    {
        return ArcDirection::Forward; // rule 2: after sm, from sm
    }
    // Rule 3: between s_j <= k and s_j+1 > k: backward where a match sits at a boundary b with k >= b, before s_j+1.
    for ( std::size_t b = k; b > 0 && kinds[b] != Boundary::State; --b )
    {
        if ( kinds[b] == Boundary::Match )
        {
            return ArcDirection::Backward;
        }
    }
    return ArcDirection::Forward;
}

// The chains from the state at boundary s: backward through open boundaries, forward through open boundaries.
inline void chains_from( std::size_t s, const std::vector< Boundary >& kinds, ArcPlan& plan )
{
    const std::size_t n = plan.arcs.size();
    ArcChain back{ .direction = ArcDirection::Backward, .state = s };
    for ( std::size_t k = s; k > 0 && plan.arcs[k - 1].direction == ArcDirection::Backward; --k )
    {
        if ( k != s && kinds[k] != Boundary::Open )
        {
            break;
        }
        back.arcs.push_back( k - 1 );
    }
    if ( !back.arcs.empty() )
    {
        plan.chains.push_back( std::move( back ) );
    }
    ArcChain forward{ .direction = ArcDirection::Forward, .state = s };
    for ( std::size_t k = s; k < n && plan.arcs[k].direction == ArcDirection::Forward; ++k )
    {
        if ( k != s && kinds[k] != Boundary::Open )
        {
            break;
        }
        forward.arcs.push_back( k );
    }
    if ( !forward.arcs.empty() )
    {
        plan.chains.push_back( std::move( forward ) );
    }
}

} // namespace detail::arc_plan_impl

// The plan of a trajectory's arcs (spec 0032 section 6.2): section 2.2's rules 1 to 3 give each arc its direction,
// its origin is the boundary it is flown from, the chains are the arcs flown from each state in turn, and the meetings
// are the matches and the states a forward flight reaches. The trajectory's structure is checked first (at least one
// arc and one state, an end on the last arc only, each match between two neighbouring states and at most one there):
// its errors at their addresses, as `check_trajectory` gives them.
[[nodiscard]] std::expected< ArcPlan, std::vector< Error > > arc_plan( const TrajectoryDescription& t );

} // namespace lunorbit::dynamics
