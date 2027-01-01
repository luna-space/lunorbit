// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Stored trajectories (spec 0003, "The step as a pure function" and "Events"): the dense output of every accepted step,
// owned by the caller, with state queries at any epoch of the arc. Tier H (ADR-0025): the segment buffer grows
// geometrically from a reserved estimate (ADR-0028 item 6).

#include <algorithm>
#include <cstddef>
#include <expected>
#include <string>
#include <utility>
#include <vector>

#include "lunorbit/dynamics/dop853.hpp"
#include "lunorbit/dynamics/events.hpp"
#include "lunorbit/dynamics/integration.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/epoch.hpp"

namespace lunorbit::dynamics
{

template< class T, int N, time_frames::TimeScale S, class Dt = double >
struct Trajectory
{
    time_frames::Epoch< S > start{};
    std::vector< Dop853Segment< T, N, S > > segments;
    Dop853State< T, N, S, Dt > end{}; // state at the final epoch (exact step result)

    [[nodiscard]] bool forward() const noexcept { return !( end.t < start ); }

    // State at t, for t between start and end.t. At a step boundary the following step's initial value (an
    // exact step result) is returned; at the final epoch, end.x. With an initial-epoch offset delta0 (Dt = T),
    // this is the state at t + delta0 (at_exact_epoch converts, spec 0004 (8b)). At a switch epoch, the
    // following step starts from x+ (spec 0004 (13)).
    [[nodiscard]] std::expected< Vec< T, N >, Error > state( const time_frames::Epoch< S >& t ) const
    {
        const bool fwd = forward();
        const bool before = fwd ? t < start : start < t;
        const bool after = fwd ? end.t < t : t < end.t;
        if ( before || after )
        {
            return std::unexpected{ Error{ .component = "dynamics.trajectory",
                                           .message = "epoch outside the stored trajectory" } };
        }
        if ( t == end.t )
        {
            return end.x;
        }
        // First segment that ends after t (in the direction of integration).
        const auto it = std::ranges::partition_point(
            segments, [&]( const Dop853Segment< T, N, S >& s ) { return fwd ? !( t < s.end() ) : !( s.end() < t ); } );
        return dense_state( *it, t );
    }
};

// IntegrationError -> host error; `describe( e.dynamics )` is found by argument-dependent lookup.
template< class E >
Error to_error( const IntegrationError< E >& e )
{
    std::string message = describe( e.status );
    if ( e.status == IntegrationStatus::DynamicsFailed )
    {
        message += std::string{ ": " } + describe( e.dynamics );
    }
    return Error{ .component = "dynamics.dop853", .message = std::move( message ) };
}

// Propagates x0 from t0 to t_end and stores every step (spec 0003). delta0: initial-epoch derivative carrier
// (dop853_start); `reserve`: expected number of steps.
template< class F, class T, int N, time_frames::TimeScale S, class Dt >
    requires Dynamics< F, T, Dt, N, S >
std::expected< Trajectory< T, N, S, Dt >, Error > propagate(
    const F& f, const Dop853Settings& settings, const time_frames::Epoch< S >& t0, const Vec< T, N >& x0,
    const time_frames::Epoch< S >& t_end, const Dt& delta0, std::size_t reserve = 1024 )
{
    Trajectory< T, N, S, Dt > out{};
    out.start = t0;
    out.segments.reserve( reserve );
    const auto start = dop853_start( f, settings, t0, x0, t_end, delta0 );
    if ( !start )
    {
        return std::unexpected{ to_error( start.error() ) };
    }
    Dop853Workspace< T, N > ws{};
    // Dynamics with contacts (a model with SRP and occulters, spec 0014): steps end exactly at the contacts.
    const auto end = dop853_integrate_contacts(
        f, settings, t_end, *start, ws, [&]( const Dop853Segment< T, N, S >& s ) { out.segments.push_back( s ); } );
    if ( !end )
    {
        return std::unexpected{ to_error( end.error() ) };
    }
    out.end = *end;
    return out;
}

// Same, with double stage offsets (no initial-epoch derivatives).
template< class F, class T, int N, time_frames::TimeScale S >
    requires Dynamics< F, T, double, N, S >
std::expected< Trajectory< T, N, S >, Error > propagate(
    const F& f, const Dop853Settings& settings, const time_frames::Epoch< S >& t0, const Vec< T, N >& x0,
    const time_frames::Epoch< S >& t_end )
{
    return propagate( f, settings, t0, x0, t_end, 0.0 );
}

// An arc with events (spec 0003 "Events"): the stored steps, the events in order, the final event state and the
// arc end of spec 0004 (10), (11).
template< class T, int N, time_frames::TimeScale S, class Dt, class Mode, std::size_t M >
struct EventArc
{
    Trajectory< T, N, S, Dt > trajectory;
    std::vector< EventRecord< S > > events;
    EventState< T, N, S, Dt, Mode, M > state{};
    ArcEnd< T, N, S > end{};
};

// Propagates a switched model from (t0, x0) in mode0 until the stop condition (StopCondition, or NoStop) or
// t_max, and stores every step and event.
template< class F, class C, class T, int N, time_frames::TimeScale S, class Dt >
    requires SwitchedDynamics< F, T, Dt, N, S >
std::expected< EventArc< T, N, S, Dt, typename F::Mode, F::switch_count >, Error > propagate_events(
    const F& f, const Dop853Settings& settings, const EventSettings& events, const C& stop,
    const time_frames::Epoch< S >& t0, const Vec< T, N >& x0, const time_frames::Epoch< S >& t_max, const Dt& delta0,
    const typename F::Mode& mode0, std::size_t reserve = 1024 )
{
    EventArc< T, N, S, Dt, typename F::Mode, F::switch_count > out{};
    out.trajectory.start = t0;
    out.trajectory.segments.reserve( reserve );
    const auto start = dop853_event_start( f, settings, events, stop, t0, x0, t_max, delta0, mode0 );
    if ( !start )
    {
        return std::unexpected{ to_error( start.error() ) };
    }
    Dop853Workspace< T, N > ws{};
    const auto end = dop853_integrate_events(
        f, settings, events, stop, t_max, *start, ws, [&]( const Dop853Segment< T, N, S >& s )
        { out.trajectory.segments.push_back( s ); }, [&]( const EventRecord< S >& e ) { out.events.push_back( e ); } );
    if ( !end )
    {
        return std::unexpected{ to_error( end.error() ) };
    }
    out.state = *end;
    out.trajectory.end = end->core;
    const auto arc_end = dop853_arc_end( f, events, stop, *end );
    if ( !arc_end )
    {
        return std::unexpected{ to_error( arc_end.error() ) };
    }
    out.end = *arc_end;
    return out;
}

// Ordinary dynamics until a stop condition or t_max.
template< class F, class C, class T, int N, time_frames::TimeScale S, class Dt >
    requires Dynamics< F, T, Dt, N, S >
auto propagate_to_event(
    const F& f, const Dop853Settings& settings, const EventSettings& events, const C& stop,
    const time_frames::Epoch< S >& t0, const Vec< T, N >& x0, const time_frames::Epoch< S >& t_max, const Dt& delta0,
    std::size_t reserve = 1024 )
{
    return propagate_events(
        Unswitched< F >{ .model = &f }, settings, events, stop, t0, x0, t_max, delta0, NoMode{}, reserve );
}

// Same, with double stage offsets (no initial-epoch derivatives).
template< class F, class C, class T, int N, time_frames::TimeScale S >
    requires Dynamics< F, T, double, N, S >
auto propagate_to_event(
    const F& f, const Dop853Settings& settings, const EventSettings& events, const C& stop,
    const time_frames::Epoch< S >& t0, const Vec< T, N >& x0, const time_frames::Epoch< S >& t_max )
{
    return propagate_to_event( f, settings, events, stop, t0, x0, t_max, 0.0 );
}

} // namespace lunorbit::dynamics
