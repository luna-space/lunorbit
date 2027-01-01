// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Stored Stormer-Cowell trajectories (spec 0013, increment 2). Tier H (ADR-0025).
//
// An arc is the DOP853 start (head), the multistep steps on the grid t_{k-1} + j Delta, and a DOP853 end piece
// (tail) from the last grid epoch to the arc end. The multistep part keeps only the state and the evaluation of each
// grid epoch; a step's dense output (eq. (6)) is rebuilt from them, bitwise equal to the step's own.
//
// Dynamics with shadow contacts (spec 0014, "Contacts"): the arc restarts at each contact. A piece runs until the
// contact functions change sign over a step (of the start or of the grid); the step is dropped, and DOP853 with the
// contacts as events bridges from its start to the contact. The next piece starts there.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "lunorbit/dynamics/dop853.hpp"
#include "lunorbit/dynamics/events.hpp"
#include "lunorbit/dynamics/host/trajectory.hpp"
#include "lunorbit/dynamics/integration.hpp"
#include "lunorbit/dynamics/stormer_cowell.hpp"
#include "lunorbit/dynamics/stormer_cowell_tableau.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/epoch.hpp"

namespace lunorbit::dynamics
{

// IntegrationError -> host error, for the Stormer-Cowell arc (start and end piece included).
template< class E >
Error stormer_cowell_error( const IntegrationError< E >& e )
{
    Error out = to_error( e );
    out.component = "dynamics.stormer_cowell";
    return out;
}

// The coefficients of an order (stormer_cowell::min_order .. max_order).
[[nodiscard]] inline const stormer_cowell::Tableau& stormer_cowell_tableau( int order ) noexcept
{
    return stormer_cowell::tableaux[static_cast< std::size_t >( order - stormer_cowell::min_order )];
}

// One piece of a Stormer-Cowell arc: start, grid steps and end piece. Dt: the type of the initial-epoch offset delta0
// (spec 0004 (8b)), as for Trajectory.
template< class T, int N, time_frames::TimeScale S, class Dt = double >
struct StormerCowellPiece
{
    static constexpr int half = N / 2; // M: the position (and velocity) components
    using Epoch = time_frames::Epoch< S >;

    Epoch start{};
    std::vector< Dop853Segment< T, N, S > > head; // DOP853 from start to grid (the whole arc if it is short)
    Epoch grid{};                                 // t_{k-1}: the first multistep epoch
    time_frames::Duration step;                   // Delta (signed)
    double h{ 0.0 };
    int order{ 0 };
    std::vector< Vec< T, N > > x;                 // x at grid + j Delta
    std::vector< Vec< T, half > > a;              // a at start + i Delta, i < k - 1 + x.size()
    std::vector< Dop853Segment< T, N, S > > tail; // DOP853 from the last grid epoch to the end
    Epoch end{};
    Vec< T, N > x_end{ Vec< T, N >::Zero() };
    Dt delta0{};                   // the states are at t + delta0 (at_exact_epoch converts)
    std::int64_t steps{ 0 };       // multistep steps (in an arc with restarts: of all pieces)
    std::int64_t evaluations{ 0 }; // all (in an arc with restarts: of all pieces)
    double max_estimate{ 0.0 };    // eq. (7) (in an arc with restarts: of all pieces)

    [[nodiscard]] bool forward() const noexcept { return !( end < start ); }

    // Multistep steps stored: x.size() - 1, or none.
    [[nodiscard]] std::size_t step_count() const noexcept { return x.empty() ? 0 : x.size() - 1; }

    // The dense output of multistep step n (from grid + n Delta).
    [[nodiscard]] StormerCowellSegment< T, N, S > segment( std::size_t n ) const
    {
        StormerCowellSegment< T, N, S > s{};
        s.t = grid + step * static_cast< std::int32_t >( n );
        s.step = step;
        s.h = h;
        s.order = order;
        s.x0 = x[n];
        s.x1 = x[n + 1];
        const std::size_t newest = static_cast< std::size_t >( order ) + n; // a_{n+1} in grid units
        for ( std::size_t q = 0; std::cmp_less_equal( q, order ); ++q )
        {
            s.a[q] = a[newest - q];
        }
        return s;
    }

    // Eq. (8): the largest estimate times the multistep steps, a conservative bound on the position error (spec 0013,
    // "The step"; 0.2 to 5 times the true error without a high-degree field, up to 10^4 times with one).
    [[nodiscard]] double predicted_error() const noexcept { return max_estimate * static_cast< double >( steps ); }

    // Steps of the piece: the multistep steps and the DOP853 steps of the start and the end piece.
    [[nodiscard]] std::int64_t total_steps() const noexcept
    {
        return steps + static_cast< std::int64_t >( head.size() + tail.size() );
    }

    // State at t, between start and end. At a step boundary the following step's initial value; at the end, x_end.
    [[nodiscard]] std::expected< Vec< T, N >, Error > state( const Epoch& t ) const
    {
        const bool fwd = forward();
        const auto before = [fwd]( const Epoch& p, const Epoch& q ) { return fwd ? p < q : q < p; };
        if ( before( t, start ) || before( end, t ) )
        {
            return std::unexpected{ Error{ .component = "dynamics.stormer_cowell",
                                           .message = "epoch outside the stored trajectory" } };
        }
        if ( t == end )
        {
            return x_end;
        }
        // The head ends at grid, or holds the whole piece without a tail (a short piece: DOP853 alone, grid may be
        // before its end); a piece whose first grid step met a contact has no multistep step and its tail from grid to
        // the contact.
        const std::size_t n_steps = step_count();
        if ( before( t, grid ) || ( n_steps == 0 && tail.empty() ) )
        {
            return in_segments( head, t, before );
        }
        const Epoch last = grid + step * static_cast< std::int32_t >( n_steps );
        if ( !before( t, last ) )
        {
            return in_segments( tail, t, before );
        }
        // n: the step that contains t, from the seconds and then exactly.
        const double guess = std::floor( ( t - grid ).to_seconds() / h );
        auto n = static_cast< std::int64_t >( std::clamp( guess, 0.0, static_cast< double >( n_steps - 1 ) ) );
        while ( n > 0 && before( t, grid + step * static_cast< std::int32_t >( n ) ) )
        {
            --n;
        }
        while ( n + 1 < static_cast< std::int64_t >( n_steps ) &&
                !before( t, grid + step * static_cast< std::int32_t >( n + 1 ) ) )
        {
            ++n;
        }
        const auto seg = segment( static_cast< std::size_t >( n ) );
        return dense_state( stormer_cowell_tableau( order ), seg, t );
    }

private:
    template< class Before >
    static std::expected< Vec< T, N >, Error > in_segments(
        const std::vector< Dop853Segment< T, N, S > >& segments, const Epoch& t, const Before& before )
    {
        const auto it = std::ranges::partition_point(
            segments, [&]( const Dop853Segment< T, N, S >& s ) { return !before( t, s.end() ); } );
        if ( it == segments.end() )
        {
            return std::unexpected{ Error{ .component = "dynamics.stormer_cowell",
                                           .message = "epoch outside the stored trajectory" } };
        }
        return dense_state( *it, t );
    }
};

// A Stormer-Cowell arc: its first piece and, for dynamics with shadow contacts (spec 0014), the pieces after the
// contacts, in order, each starting at a contact epoch (none without contacts). With restarts, the first piece ends
// at restarts.front().start; end, x_end, steps, evaluations and max_estimate are those of the whole arc.
template< class T, int N, time_frames::TimeScale S, class Dt = double >
struct StormerCowellTrajectory : StormerCowellPiece< T, N, S, Dt >
{
    using Piece = StormerCowellPiece< T, N, S, Dt >;
    using Epoch = Piece::Epoch;

    std::vector< Piece > restarts{}; // NOLINT(readability-redundant-member-init)

    // Steps of the arc: the multistep steps and the DOP853 steps of the starts and the end pieces.
    [[nodiscard]] std::int64_t total_steps() const noexcept
    {
        std::size_t dop853 = this->head.size() + this->tail.size();
        for ( const Piece& r : restarts )
        {
            dop853 += r.head.size() + r.tail.size();
        }
        return this->steps + static_cast< std::int64_t >( dop853 );
    }

    // State at t, between start and end, in the piece that holds it.
    [[nodiscard]] std::expected< Vec< T, N >, Error > state( const Epoch& t ) const
    {
        const bool fwd = this->forward();
        const auto before = [fwd]( const Epoch& p, const Epoch& q ) { return fwd ? p < q : q < p; };
        if ( restarts.empty() || t == this->end || before( this->end, t ) || before( t, restarts.front().start ) )
        {
            return Piece::state( t );
        }
        auto piece = restarts.begin();
        while ( piece + 1 != restarts.end() && !before( t, ( piece + 1 )->start ) )
        {
            ++piece;
        }
        return piece->state( t );
    }
};

namespace detail::stormer_cowell_impl
{

template< class F, time_frames::TimeScale S >
using ContactStates = std::array< SwitchingState< S >, F::switch_count >;

// The sides of the contact functions at ( t, x ): a function within the cooldown after its last switch keeps its
// side (at a contact epoch its value is about zero, of either sign).
template< class F, int N, time_frames::TimeScale S >
[[nodiscard]] Expected< ContactStates< F, S >, IntegrationError< typename F::Error > > contact_sides(
    const F& f, const time_frames::Epoch< S >& t, const Vec< double, N >& x, ContactStates< F, S > functions )
{
    const auto s = f.switching( t, 0.0, x );
    if ( !s )
    {
        return Unexpected{ IntegrationError< typename F::Error >{ .status = IntegrationStatus::DynamicsFailed,
                                                                  .dynamics = s.error() } };
    }
    const double cooldown = EventSettings{}.cooldown;
    for ( std::size_t j = 0; j < functions.size(); ++j )
    {
        SwitchingState< S >& fn = functions[j];
        fn.value = ( *s )[j];
        const bool recent = fn.has_switched && std::abs( ( t - fn.last_switch ).to_seconds() ) <= cooldown;
        const std::int8_t side = events_impl::side_of( fn.value );
        if ( side != 0 && !recent )
        {
            fn.side = side;
        }
    }
    return functions;
}

template< class F, time_frames::TimeScale S >
[[nodiscard]] bool crossed( const ContactStates< F, S >& a, const ContactStates< F, S >& b ) noexcept
{
    for ( std::size_t j = 0; j < a.size(); ++j )
    {
        if ( a[j].side != b[j].side )
        {
            return true;
        }
    }
    return false;
}

template< class F, class T, int N, time_frames::TimeScale S, class Dt >
struct Bridge
{
    Dop853State< T, N, S, Dt > core{};
    ContactStates< F, S > functions{};
    bool contact{ false }; // ended at a contact (else at t_end)
};

// DOP853 from ( t, x ) with the contacts as events, to the first contact or to t_end; the sides of the functions
// at t are given (functions), so that a contact at t itself does not count again.
template< class F, class T, int N, time_frames::TimeScale S, class Dt, class Sink >
[[nodiscard]] Expected< Bridge< F, T, N, S, Dt >, IntegrationError< typename F::Error > > bridge(
    const F& f, const Dop853Settings& settings, const time_frames::Epoch< S >& t, const Vec< T, N >& x,
    const time_frames::Epoch< S >& t_end, const Dt& delta0, const ContactStates< F, S >& functions,
    Dop853Workspace< T, N >& ws, Sink sink )
{
    using E = F::Error;
    auto core = dop853_start( f, settings, t, x, t_end, delta0 );
    if ( !core )
    {
        return Unexpected{ core.error() };
    }
    const auto sides = contact_sides( f, t, events_impl::primal_state( x ), functions );
    if ( !sides )
    {
        return Unexpected{ sides.error() };
    }
    EventState< T, N, S, Dt, typename F::Mode, F::switch_count > state{
        .core = std::move( *core ), .start = t, .functions = *sides, .mode = typename F::Mode{}
    };
    Dop853Segment< T, N, S > segment{};
    while ( state.pending || state.core.t != t_end )
    {
        if ( state.core.accepted + state.core.rejected + state.discarded >= settings.max_steps )
        {
            return Unexpected{ IntegrationError< E >{ .status = IntegrationStatus::TooManySteps } };
        }
        auto r = dop853_event_step( f, settings, EventSettings{}, NoStop{}, t_end, state, ws, segment );
        if ( !r )
        {
            return Unexpected{ r.error() };
        }
        if ( r->accepted )
        {
            sink( std::as_const( segment ) );
        }
        state = std::move( r->state );
        if ( r->event.kind == EventKind::Switched )
        {
            return Bridge< F, T, N, S, Dt >{ .core = state.core, .functions = state.functions, .contact = true };
        }
    }
    return Bridge< F, T, N, S, Dt >{ .core = state.core, .functions = state.functions, .contact = false };
}

// The head step of the piece in which a contact function changes sign, if any; `at` ends as the sides at the end of
// the head (or before that step).
template< class F, class T, int N, time_frames::TimeScale S, class Dt >
[[nodiscard]] Expected< std::optional< std::size_t >, IntegrationError< typename F::Error > > start_contact(
    const F& f, const StormerCowellPiece< T, N, S, Dt >& piece, ContactStates< F, S >& at )
{
    for ( std::size_t i = 0; i < piece.head.size(); ++i )
    {
        const auto next = contact_sides( f, piece.head[i].end(), dense_primal( piece.head[i], 1.0 ), at );
        if ( !next )
        {
            return Unexpected{ next.error() };
        }
        if ( crossed< F, S >( at, *next ) )
        {
            return std::optional< std::size_t >{ i };
        }
        at = *next;
    }
    return std::optional< std::size_t >{};
}

// The grid steps of the piece until t_end, or until a step in which a contact function changes sign: that step is
// not stored, and its dense output (from its start) is returned.
template< class F, class T, int N, time_frames::TimeScale S, class Dt >
[[nodiscard]] Expected< std::optional< StormerCowellSegment< T, N, S > >, IntegrationError< typename F::Error > >
grid_until_contact(
    const F& f, const StormerCowellSettings& settings, const time_frames::Epoch< S >& t_end,
    StormerCowellState< T, N, S, Dt >& state, ContactStates< F, S >& at, StormerCowellPiece< T, N, S, Dt >& piece )
{
    using E = F::Error;
    for ( int i = settings.order - 1; i >= 0; --i )
    {
        piece.a.push_back( state.a[static_cast< std::size_t >( i )] );
    }
    piece.x.push_back( state.x );
    const stormer_cowell::Tableau& tableau = stormer_cowell_tableau( settings.order );
    const double arc = arc_steps( state, t_end );
    StormerCowellSegment< T, N, S > segment{};
    while ( fits( state.t, state.step, t_end ) )
    {
        if ( state.steps >= settings.max_steps )
        {
            return Unexpected{ failure< E >( IntegrationStatus::TooManySteps ) };
        }
        const auto r = stormer_cowell_step( f, tableau, state, &segment );
        if ( r.status != IntegrationStatus::Ok )
        {
            return Unexpected{ r };
        }
        if ( too_large( settings, state, arc ) )
        {
            return Unexpected{ failure< E >( IntegrationStatus::StepTooLong ) };
        }
        const auto next = contact_sides( f, state.t, events_impl::primal_state( state.x ), at );
        if ( !next )
        {
            return Unexpected{ next.error() };
        }
        if ( crossed< F, S >( at, *next ) )
        {
            return std::optional< StormerCowellSegment< T, N, S > >{ segment };
        }
        at = *next;
        piece.x.push_back( segment.x1 );
        piece.a.push_back( segment.a[0] );
    }
    return std::optional< StormerCowellSegment< T, N, S > >{};
}

// One piece of an arc with contacts, from ( ts, xs ) (the sides of the functions there given) to the first contact
// or t_end, into `piece`. Returns the bridge that ended it.
template< class F, class T, int N, time_frames::TimeScale S, class Dt >
[[nodiscard]] Expected< Bridge< F, T, N, S, Dt >, IntegrationError< typename F::Error > > contact_piece(
    const F& f, const StormerCowellSettings& settings, const time_frames::Epoch< S >& ts, const Vec< T, N >& xs,
    const time_frames::Epoch< S >& t_end, const Dt& delta0, const ContactStates< F, S >& functions,
    Dop853Workspace< T, N >& ws, StormerCowellPiece< T, N, S, Dt >& piece )
{
    using B = Bridge< F, T, N, S, Dt >;
    piece.start = ts;
    piece.delta0 = delta0;
    piece.end = t_end;
    piece.order = settings.order;
    const QuantisedStep q = quantised_step( t_end < ts ? -settings.step : settings.step );
    piece.step = q.duration;
    piece.h = q.seconds;
    piece.grid = ts + q.duration * ( settings.order - 1 );
    const Dop853Settings ds = piece_settings( settings );
    const auto to_head = [&]( const Dop853Segment< T, N, S >& s ) { piece.head.push_back( s ); };
    const auto to_tail = [&]( const Dop853Segment< T, N, S >& s ) { piece.tail.push_back( s ); };
    // DOP853 with the contacts from ( t, x ) to the first contact or t_end ends the piece.
    const auto finish = [&]( const time_frames::Epoch< S >& t, const Vec< T, N >& x, const ContactStates< F, S >& sides,
                             std::int64_t evaluations,
                             auto sink ) -> Expected< B, IntegrationError< typename F::Error > >
    {
        const auto b = bridge( f, ds, t, x, t_end, delta0, sides, ws, sink );
        if ( !b )
        {
            return Unexpected{ b.error() };
        }
        piece.end = b->core.t;
        piece.x_end = b->core.x;
        piece.evaluations = evaluations + b->core.evaluations;
        return *b;
    };

    // Short pieces: DOP853 alone.
    if ( !fits( piece.grid, q.duration, t_end ) )
    {
        return finish( ts, xs, functions, 0, to_head );
    }

    StormerCowellState< T, N, S, Dt > state{};
    const auto started = stormer_cowell_start( f, settings, ts, xs, t_end, delta0, ws, to_head, state );
    if ( started.status != IntegrationStatus::Ok )
    {
        return Unexpected{ started };
    }
    // A contact during the start: the start is dropped from the step that crosses it on, and DOP853 bridges.
    ContactStates< F, S > at = functions;
    const auto in_start = start_contact( f, piece, at );
    if ( !in_start )
    {
        return Unexpected{ in_start.error() };
    }
    if ( *in_start )
    {
        const Dop853Segment< T, N, S > from = piece.head[**in_start];
        piece.head.resize( **in_start );
        return finish( from.t, from.r[0], at, state.evaluations, to_head );
    }

    // The grid steps; a contact in a step: the step is dropped, and DOP853 bridges from its start.
    const auto in_grid = grid_until_contact( f, settings, t_end, state, at, piece );
    if ( !in_grid )
    {
        return Unexpected{ in_grid.error() };
    }
    piece.max_estimate = state.max_estimate;
    if ( *in_grid )
    {
        piece.steps = state.steps - 1;
        return finish( ( *in_grid )->t, ( *in_grid )->x0, at, state.evaluations, to_tail );
    }
    piece.steps = state.steps;
    piece.x_end = state.x;
    piece.evaluations = state.evaluations;
    if ( state.t == t_end )
    {
        return B{ .core = {}, .functions = at, .contact = false };
    }
    return finish( state.t, state.x, at, state.evaluations, to_tail );
}

// Spec 0014: the arc as pieces between contacts (see the header).
template< class F, class T, int N, time_frames::TimeScale S, class Dt >
std::expected< StormerCowellTrajectory< T, N, S, Dt >, Error > with_contacts(
    const F& f, const StormerCowellSettings& settings, const time_frames::Epoch< S >& t0, const Vec< T, N >& x0,
    const time_frames::Epoch< S >& t_end, const Dt& delta0 )
{
    StormerCowellTrajectory< T, N, S, Dt > out{};
    Dop853Workspace< T, N > ws{};
    const auto sides = contact_sides( f, t0, events_impl::primal_state( x0 ), ContactStates< F, S >{} );
    if ( !sides )
    {
        return std::unexpected{ stormer_cowell_error( sides.error() ) };
    }
    ContactStates< F, S > functions = *sides;
    time_frames::Epoch< S > t = t0;
    Vec< T, N > x = x0;
    std::vector< StormerCowellPiece< T, N, S, Dt > > pieces;
    while ( true )
    {
        StormerCowellPiece< T, N, S, Dt > piece{};
        const auto b = contact_piece( f, settings, t, x, t_end, delta0, functions, ws, piece );
        if ( !b )
        {
            return std::unexpected{ stormer_cowell_error( b.error() ) };
        }
        const bool more = b->contact && piece.end != t_end;
        t = piece.end;
        x = piece.x_end;
        functions = b->functions;
        pieces.push_back( std::move( piece ) );
        if ( !more )
        {
            break;
        }
    }
    static_cast< StormerCowellPiece< T, N, S, Dt >& >( out ) = std::move( pieces.front() );
    std::int64_t steps = out.steps;
    std::int64_t evaluations = out.evaluations;
    double max_estimate = out.max_estimate;
    for ( std::size_t i = 1; i < pieces.size(); ++i )
    {
        steps += pieces[i].steps;
        evaluations += pieces[i].evaluations;
        max_estimate = std::max( max_estimate, pieces[i].max_estimate );
        out.restarts.push_back( std::move( pieces[i] ) );
    }
    out.steps = steps;
    out.evaluations = evaluations;
    out.max_estimate = max_estimate;
    out.end = t_end;
    out.x_end = x;
    return out;
}

} // namespace detail::stormer_cowell_impl

// Propagates x0 from t0 to t_end with Stormer-Cowell (spec 0013) and stores the arc. delta0: initial-epoch
// derivative carrier (spec 0004 (8b)). Arcs shorter than k grid steps are DOP853 only.
template< class F, class T, int N, time_frames::TimeScale S, class Dt >
    requires Dynamics< F, T, Dt, N, S > && ( N % 2 == 0 )
std::expected< StormerCowellTrajectory< T, N, S, Dt >, Error > propagate_stormer_cowell(
    const F& f, const StormerCowellSettings& settings, const time_frames::Epoch< S >& t0, const Vec< T, N >& x0,
    const time_frames::Epoch< S >& t_end, const Dt& delta0 )
{
    if ( !is_valid( settings ) )
    {
        return std::unexpected{ stormer_cowell_error(
            IntegrationError< typename F::Error >{ .status = IntegrationStatus::InvalidSettings } ) };
    }
    if constexpr ( ContactDynamics< F > && SwitchedDynamics< F, T, Dt, N, S > )
    {
        if ( f.has_contacts() )
        {
            return detail::stormer_cowell_impl::with_contacts( f, settings, t0, x0, t_end, delta0 );
        }
    }
    StormerCowellTrajectory< T, N, S, Dt > out{};
    out.start = t0;
    out.delta0 = delta0;
    out.end = t_end;
    out.order = settings.order;
    const QuantisedStep q = quantised_step( t_end < t0 ? -settings.step : settings.step );
    out.step = q.duration;
    out.h = q.seconds;
    out.grid = t0 + q.duration * ( settings.order - 1 );
    const auto to_head = [&]( const Dop853Segment< T, N, S >& s ) { out.head.push_back( s ); };
    const auto to_tail = [&]( const Dop853Segment< T, N, S >& s ) { out.tail.push_back( s ); };
    Dop853Workspace< T, N > ws{};

    // Short arcs: DOP853 alone.
    if ( !detail::stormer_cowell_impl::fits( out.grid, q.duration, t_end ) )
    {
        const Dop853Settings ds = detail::stormer_cowell_impl::piece_settings( settings );
        const auto first = dop853_start( f, ds, t0, x0, t_end, delta0 );
        if ( !first )
        {
            return std::unexpected{ stormer_cowell_error( first.error() ) };
        }
        const auto last = dop853_integrate( f, ds, t_end, *first, ws, to_head );
        if ( !last )
        {
            return std::unexpected{ stormer_cowell_error( last.error() ) };
        }
        out.x_end = last->x;
        out.evaluations = last->evaluations;
        return out;
    }

    StormerCowellState< T, N, S, Dt > state{};
    const auto started = stormer_cowell_start( f, settings, t0, x0, t_end, delta0, ws, to_head, state );
    if ( started.status != IntegrationStatus::Ok )
    {
        return std::unexpected{ stormer_cowell_error( started ) };
    }
    const auto expected_steps =
        static_cast< std::size_t >( std::abs( ( t_end - out.grid ).to_seconds() / settings.step ) ) + 1;
    out.x.reserve( expected_steps + 1 );
    out.a.reserve( expected_steps + static_cast< std::size_t >( settings.order ) );
    for ( int i = settings.order - 1; i >= 0; --i )
    {
        out.a.push_back( state.a[static_cast< std::size_t >( i )] );
    }
    out.x.push_back( state.x );
    const auto grid_end = stormer_cowell_integrate(
        f, stormer_cowell_tableau( settings.order ), settings, t_end, state,
        [&]( const StormerCowellSegment< T, N, S >& s )
        {
            out.x.push_back( s.x1 );
            out.a.push_back( s.a[0] );
        } );
    if ( grid_end.status != IntegrationStatus::Ok )
    {
        return std::unexpected{ stormer_cowell_error( grid_end ) };
    }
    out.steps = state.steps;
    out.max_estimate = state.max_estimate;
    out.evaluations = state.evaluations;
    out.x_end = state.x;
    if ( state.t != t_end )
    {
        const auto last = stormer_cowell_finish( f, settings, state, t_end, ws, to_tail );
        if ( !last )
        {
            return std::unexpected{ stormer_cowell_error( last.error() ) };
        }
        out.x_end = last->x;
        out.evaluations = last->evaluations;
    }
    return out;
}

// Same, with double offsets (no initial-epoch derivatives).
template< class F, class T, int N, time_frames::TimeScale S >
    requires Dynamics< F, T, double, N, S > && ( N % 2 == 0 )
std::expected< StormerCowellTrajectory< T, N, S >, Error > propagate_stormer_cowell(
    const F& f, const StormerCowellSettings& settings, const time_frames::Epoch< S >& t0, const Vec< T, N >& x0,
    const time_frames::Epoch< S >& t_end )
{
    return propagate_stormer_cowell( f, settings, t0, x0, t_end, 0.0 );
}

} // namespace lunorbit::dynamics
