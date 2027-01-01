// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Two-pass sensitivities with events (spec 0009 revision 3, eqs. (9), (10)), tier H: a switched model with stop
// conditions (spec 0003 "Events"). Pass 1 integrates the switched model in double with events; no accepted step
// straddles an event, so pass 2 runs the Lobatto steps on the pass-1 steps, each in its own mode, in parallel.
// The composition in step order carries L = [ Phi | Psi | chi ] (chi from chi( t0 ) = -f( t0, x0 )), applies the
// saltation of spec 0004 (13) at every switch, and the arc end of spec 0004 (10), (11) at a stop condition:
//
//   (9)   L+ = L- + ( f+ - f- ) s.d / sdot-,       s.d = s_x L- + s_p,  sdot- = s_t + s_x f-
//   (10)  t_e.d = -g.d / gdot,  L_e = L( t_e ) + f( t_e ) t_e.d,  g.d = g_x L( t_e ) + g_p
//
// s.d and g.d come from the switching function and the stop condition evaluated in duals at the pass-1 state
// with L as its derivative rows (the parameters seeded on their columns in the dual model), the rates on values,
// as the co-propagated arcs do (events.hpp). Grazing crossings are errors.
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <format>
#include <span>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#include <Eigen/Core>

#include "lunorbit/dynamics/dop853.hpp"
#include "lunorbit/dynamics/events.hpp"
#include "lunorbit/dynamics/host/lobatto.hpp"
#include "lunorbit/dynamics/host/model_boundary.hpp"
#include "lunorbit/dynamics/host/trajectory.hpp"
#include "lunorbit/dynamics/host/two_pass.hpp"
#include "lunorbit/dynamics/integration.hpp"
#include "lunorbit/dynamics/lobatto.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/epoch.hpp"

namespace lunorbit::dynamics
{

// The end of a two-pass arc with events: x_e and its derivatives (with (10) at a stop condition), and the time row
// t_e.d = d t_e / d( x0, p, t0 ) (zero when the arc ends at t_max, a fixed epoch).
// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
struct TwoPassEnd
{
    time_frames::Epoch< time_frames::TimeScale::TDB > t{};
    bool stopped{ false };
    LocalDerivatives x{};
    Eigen::RowVectorXd t_dot{};
};
// NOLINTEND(readability-redundant-member-init)

template< std::size_t C, class Mode, std::size_t M >
struct TwoPassEventArc
{
    using Tdb = time_frames::Epoch< time_frames::TimeScale::TDB >;

    EventArc< double, 6, time_frames::TimeScale::TDB, double, Mode, M > nominal; // pass 1, with its events
    std::size_t parameters{ 0 };
    LobattoTableau tableau;
    std::vector< Mode > modes;             // the mode of each pass-1 step
    std::vector< StepTangent< C > > start; // L( t_k ) after the events at t_k; the last: L( t_end ) at the fixed end
    std::vector< StepTangent< C > > k;     // K_j of step i at i * nodes + j
    TwoPassEnd end;

    // x and L at the fixed epoch t (t0 <= t <= the arc end); at an event epoch, after the event, as
    // Trajectory::state. At a stop condition's epoch this is L( t_e ), without the term of (10): see `end`.
    [[nodiscard]] std::expected< LocalDerivatives, Error > local( const Tdb& t ) const
    {
        const auto& trajectory = nominal.trajectory;
        const auto x = trajectory.state( t );
        if ( !x )
        {
            return std::unexpected{ x.error() };
        }
        if ( t == trajectory.end.t )
        {
            return derivatives( *x, start.back() );
        }
        const auto& segments = trajectory.segments;
        const bool fwd = trajectory.forward();
        const auto it = std::ranges::partition_point(
            segments, [&]( const auto& s ) { return fwd ? !( t < s.end() ) : !( s.end() < t ); } );
        const auto i = static_cast< std::size_t >( it - segments.begin() );
        if ( t == it->t )
        {
            return derivatives( *x, start[i] );
        }
        const double tau = ( t - it->t ).to_seconds() / it->h;
        const std::size_t s = tableau.nodes;
        const StepTangent< C > y = lobatto_dense< C >( tableau, it->h, std::span{ k }.subspan( i * s, s ), tau );
        return derivatives( *x, compose_step< C >( y, start[i] ) );
    }

    // L = [ Phi | Psi | chi ] (6 x ( 6 + K + 1 )) and x as LocalDerivatives.
    [[nodiscard]] LocalDerivatives derivatives( const Vec6d& x, const StepTangent< C >& l ) const
    {
        const auto n = static_cast< Eigen::Index >( 6 + parameters );
        LocalDerivatives out{ .x = x };
        out.all = l.leftCols( n + 1 );
        out.phi = out.all.leftCols< 6 >();
        out.psi = out.all.middleCols( 6, n - 6 );
        out.chi = out.all.col( n );
        return out;
    }
};

namespace detail::two_pass_events_impl
{

using Tdb = time_frames::Epoch< time_frames::TimeScale::TDB >;

template< std::size_t C >
using Local = math::Dual< double, math::Static< C > >;

// The dual state with values x and derivative rows L.
template< std::size_t C >
Vec< Local< C >, 6 > dual_state( const Vec6d& x, const StepTangent< C >& l )
{
    Vec< Local< C >, 6 > xd;
    for ( Eigen::Index i = 0; i < 6; ++i )
    {
        xd[i] = Local< C >{ x[i] };
        for ( std::size_t c = 0; c < C; ++c )
        {
            xd[i].d[c] = l( i, static_cast< Eigen::Index >( c ) );
        }
    }
    return xd;
}

inline Error event_error( IntegrationStatus status, const std::string& detail = {} )
{
    std::string message = describe( status );
    if ( !detail.empty() )
    {
        message += ": " + detail;
    }
    return Error{ .component = "dynamics.two_pass", .message = std::move( message ) };
}

// Eq. (9): the switch `event` at x from mode `before` to `after`, applied to L.
template< std::size_t C, class F, class FL >
std::expected< void, Error > apply_saltation(
    const F& f, const FL& fl, const EventSettings& settings, const EventRecord< time_frames::TimeScale::TDB >& event,
    const typename F::Mode& before, const typename F::Mode& after, const Vec6d& x, StepTangent< C >& l )
{
    using E = F::Error;
    const auto f_minus = f( event.t, 0.0, x, before );
    const auto f_plus = f( event.t, 0.0, x, after );
    if ( !f_minus )
    {
        return std::unexpected{ event_error( IntegrationStatus::DynamicsFailed, describe( f_minus.error() ) ) };
    }
    if ( !f_plus )
    {
        return std::unexpected{ event_error( IntegrationStatus::DynamicsFailed, describe( f_plus.error() ) ) };
    }
    const events_impl::SwitchingComponent< FL > s_local{ .model = &fl, .j = event.index };
    const auto s = s_local( event.t, 0.0, dual_state< C >( x, l ) );
    if ( !s )
    {
        return std::unexpected{ event_error( IntegrationStatus::DynamicsFailed, describe( s.error() ) ) };
    }
    const events_impl::SwitchingComponent< F > s_value{ .model = &f, .j = event.index };
    const auto rate = events_impl::event_rate< E >( s_value, event.t, x, *f_minus );
    if ( !rate )
    {
        return std::unexpected{ event_error( IntegrationStatus::DynamicsFailed, describe( rate.error() ) ) };
    }
    if ( events_impl::grazing( *rate, *f_minus, settings.graze ) )
    {
        return std::unexpected{ event_error( IntegrationStatus::GrazingEvent ) };
    }
    const Vec6d jump = *f_plus - *f_minus;
    for ( std::size_t c = 0; c < C; ++c )
    {
        l.col( static_cast< Eigen::Index >( c ) ) += jump * ( s->d[c] / rate->rate );
    }
    return {};
}

// Eq. (10) for the stop condition `condition` at ( t_e, x_e ) with f_e = f( t_e, x_e ): L becomes L_e, and t_dot
// the time row.
template< std::size_t C, class E, class G >
std::expected< void, Error > apply_stop(
    const StopCondition< G >& condition, const EventSettings& settings, const Tdb& t_e, const Vec6d& x_e,
    const Vec6d& f_e, StepTangent< C >& l, Eigen::Matrix< double, 1, static_cast< int >( C ) >& t_dot )
{
    const auto g = condition.g( t_e, 0.0, dual_state< C >( x_e, l ) );
    if ( !g )
    {
        return std::unexpected{ event_error( IntegrationStatus::DynamicsFailed, describe( g.error() ) ) };
    }
    const auto rate = events_impl::event_rate< E >( condition.g, t_e, x_e, f_e );
    if ( !rate )
    {
        return std::unexpected{ event_error( IntegrationStatus::DynamicsFailed, describe( rate.error() ) ) };
    }
    if ( events_impl::grazing( *rate, f_e, settings.graze ) )
    {
        return std::unexpected{ event_error( IntegrationStatus::GrazingEvent ) };
    }
    for ( std::size_t c = 0; c < C; ++c )
    {
        t_dot[static_cast< Eigen::Index >( c )] = -g->d[c] / rate->rate;
    }
    l += f_e * t_dot;
    return {};
}

// Calls body( stop_condition< I >( stop ) ) for I = index.
template< class Stop, class Body >
std::expected< void, Error > with_stop_condition( const Stop& stop, std::size_t index, const Body& body )
{
    std::expected< void, Error > result{};
    if constexpr ( has_stop_condition< Stop > )
    {
        const auto one = [&]< std::size_t I >( std::integral_constant< std::size_t, I > /*i*/ )
        {
            if ( I == index )
            {
                result = body( stop_condition< I >( stop ) );
            }
        };
        [&]< std::size_t... I >( std::index_sequence< I... > /*indices*/ )
        {
            ( one( std::integral_constant< std::size_t, I >{} ), ... );
        }( std::make_index_sequence< stop_count< Stop > >{} );
    }
    return result;
}

// The mode of every pass-1 step, and whether a switch happened at its start.
template< class F, class Segments >
void step_modes(
    const F& f, const typename F::Mode& mode0, std::span< const EventRecord< time_frames::TimeScale::TDB > > records,
    const Segments& segments, std::vector< typename F::Mode >& modes, std::vector< std::uint8_t >& switched )
{
    typename F::Mode mode = mode0;
    std::size_t e = 0;
    modes.reserve( segments.size() );
    switched.assign( segments.size(), 0 );
    for ( std::size_t i = 0; i < segments.size(); ++i )
    {
        for ( ; e < records.size() && !( segments[i].t < records[e].t ); ++e )
        {
            if ( records[e].kind == EventKind::Switched )
            {
                mode = f.next_mode( mode, records[e].index, records[e].rising );
                switched[i] = 1;
            }
        }
        modes.push_back( mode );
    }
}

// The composition state: L and the mode, and the next event record.
template< std::size_t C, class Mode >
struct Composition
{
    StepTangent< C > l;
    Mode mode;
    std::size_t next{ 0 };
};

// Eq. (9) for the switches at epochs up to t, at the state x.
template< std::size_t C, class F, class FL >
std::expected< void, Error > apply_switches(
    const F& f, const FL& fl, const EventSettings& events,
    std::span< const EventRecord< time_frames::TimeScale::TDB > > records, const Tdb& t, const Vec6d& x,
    Composition< C, typename F::Mode >& c )
{
    for ( ; c.next < records.size() && !( t < records[c.next].t ); ++c.next )
    {
        const auto& event = records[c.next];
        if ( event.kind != EventKind::Switched )
        {
            continue;
        }
        const typename F::Mode after = f.next_mode( c.mode, event.index, event.rising );
        if ( events.saltation )
        {
            const auto ok = apply_saltation< C >( f, fl, events, event, c.mode, after, x, c.l );
            if ( !ok )
            {
                return ok;
            }
        }
        c.mode = after;
    }
    return {};
}

// The time row of the arc end (10) at a stop condition, applied to c.l; zero without one.
template< std::size_t C, class F, class Stop, class Arc >
std::expected< Eigen::Matrix< double, 1, static_cast< int >( C ) >, Error > arc_end(
    const F& f, const Stop& stop, const EventSettings& events, const Arc& nominal,
    Composition< C, typename F::Mode >& c )
{
    Eigen::Matrix< double, 1, static_cast< int >( C ) > t_dot =
        Eigen::Matrix< double, 1, static_cast< int >( C ) >::Zero();
    if ( !nominal.state.stopped )
    {
        return t_dot;
    }
    const Tdb t_end = nominal.trajectory.end.t;
    const Vec6d& x_end = nominal.trajectory.end.x;
    const auto f_e = f( t_end, 0.0, x_end, c.mode );
    if ( !f_e )
    {
        return std::unexpected{ event_error( IntegrationStatus::DynamicsFailed, describe( f_e.error() ) ) };
    }
    const auto ok = with_stop_condition(
        stop, nominal.state.stopped_by, [&]( const auto& condition )
        { return apply_stop< C, typename F::Error >( condition, events, t_end, x_end, *f_e, c.l, t_dot ); } );
    if ( !ok )
    {
        return std::unexpected{ ok.error() };
    }
    return t_dot;
}

// The composition in step order (8) of the steps' tangents y with the switches (9), from chi( t0 ) = -f( t0, x0 ),
// and the arc end (10): arc.start and arc.end.
template< std::size_t C, class F, class FL, class Stop, class Arc >
std::expected< void, Error > compose_arc(
    const F& f, const FL& fl, const Stop& stop, const EventSettings& events, const Tdb& t0, const Vec6d& x0,
    const typename F::Mode& mode0, std::span< const StepTangent< C > > y, Arc& arc )
{
    const std::span< const EventRecord< time_frames::TimeScale::TDB > > records{ arc.nominal.events };
    const auto& segs = arc.nominal.trajectory.segments;
    const std::size_t steps = segs.size();
    const auto f0 = f( t0, 0.0, x0, mode0 );
    if ( !f0 )
    {
        return std::unexpected{ event_error( IntegrationStatus::DynamicsFailed, describe( f0.error() ) ) };
    }
    const auto chi = static_cast< Eigen::Index >( 6 + arc.parameters );
    Composition< C, typename F::Mode > c{ .l = StepTangent< C >::Identity(), .mode = mode0 };
    c.l.col( chi ) = -*f0;
    arc.start.reserve( steps + 1 );
    for ( std::size_t i = 0; i < steps; ++i )
    {
        if ( const auto ok = apply_switches< C >( f, fl, events, records, segs[i].t, segs[i].r[0], c ); !ok )
        {
            return ok;
        }
        arc.start.push_back( c.l );
        c.l = compose_step< C >( y[i], c.l );
    }
    const auto& end = arc.nominal.trajectory.end;
    if ( const auto ok = apply_switches< C >( f, fl, events, records, end.t, end.x, c ); !ok )
    {
        return ok;
    }
    arc.start.push_back( c.l );
    const auto t_dot = arc_end< C >( f, stop, events, arc.nominal, c );
    if ( !t_dot )
    {
        return std::unexpected{ t_dot.error() };
    }
    arc.end = TwoPassEnd{ .t = end.t,
                          .stopped = arc.nominal.state.stopped,
                          .x = arc.derivatives( end.x, c.l ),
                          .t_dot = t_dot->leftCols( chi + 1 ) };
    return {};
}

inline Error columns_error( std::size_t parameters, std::size_t columns )
{
    return Error{ .component = "dynamics.two_pass",
                  .message = std::format(
                      "{} parameters need {} local columns, more than {}", parameters, 6 + parameters + 1, columns ) };
}

} // namespace detail::two_pass_events_impl

// Spec 0030 increment 5: pass 1 of propagate_two_pass_events alone (the same calls, so the same arc bitwise), for a
// pass 2 from node Jacobians found elsewhere (two_pass_events_from): the arc with its events, the mode of every step
// and the steps that start at a switch.
// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
template< class Mode, std::size_t M >
struct EventPassOne
{
    time_frames::Epoch< time_frames::TimeScale::TDB > t0{};
    Vec6d x0{ Vec6d::Zero() };
    Mode mode0{};
    EventArc< double, 6, time_frames::TimeScale::TDB, double, Mode, M > nominal{};
    std::vector< Mode > modes{};
    std::vector< std::uint8_t > switched{};
};

// The nodes of pass 2 on pass 1's steps, in step order: a step's first node is its own where it is the arc's first or
// starts at a switch (the Jacobian in its own mode), else the step before's last; then its nodes 1 .. s - 1. So step
// i's s Jacobians are those at [ first[i], first[i] + s ).
struct EventNodes
{
    std::vector< LobattoNode< time_frames::TimeScale::TDB > > nodes{};
    std::vector< std::size_t > step{};  // the step of each node, whose mode it is evaluated in
    std::vector< std::size_t > first{}; // each step's first node
};
// NOLINTEND(readability-redundant-member-init)

template< class F, class Stop >
    requires SwitchedDynamics< F, double, double, 6, time_frames::TimeScale::TDB >
std::expected< EventPassOne< typename F::Mode, F::switch_count >, Error > two_pass_events_pass1(
    const F& f, const Stop& stop, const time_frames::Epoch< time_frames::TimeScale::TDB >& t0, const Vec6d& x0,
    const time_frames::Epoch< time_frames::TimeScale::TDB >& t_max, const typename F::Mode& mode0,
    const TwoPassOptions& options = {}, const EventSettings& events = {} )
{
    const Dop853Settings settings = detail::two_pass_impl::pass1_settings( options.state );
    auto nominal = propagate_events( f, settings, events, stop, t0, x0, t_max, 0.0, mode0, options.state.reserve );
    if ( !nominal )
    {
        return std::unexpected{ nominal.error() };
    }
    if ( nominal->trajectory.segments.empty() )
    {
        return std::unexpected{ Error{ .component = "dynamics.two_pass", .message = "the arc has no steps" } };
    }
    EventPassOne< typename F::Mode, F::switch_count > out{
        .t0 = t0, .x0 = x0, .mode0 = mode0, .nominal = std::move( *nominal ), .modes = {}, .switched = {}
    };
    detail::two_pass_events_impl::step_modes(
        f, mode0, std::span< const EventRecord< time_frames::TimeScale::TDB > >{ out.nominal.events },
        out.nominal.trajectory.segments, out.modes, out.switched );
    return out;
}

template< class Mode, std::size_t M >
[[nodiscard]] EventNodes event_nodes( const LobattoTableau& tableau, const EventPassOne< Mode, M >& one )
{
    const auto& segs = one.nominal.trajectory.segments;
    const std::size_t s = tableau.nodes;
    EventNodes out;
    out.nodes.reserve( segs.size() * s );
    out.step.reserve( segs.size() * s );
    out.first.reserve( segs.size() );
    for ( std::size_t i = 0; i < segs.size(); ++i )
    {
        const Vec6d& x_end = i + 1 < segs.size() ? segs[i + 1].r[0] : one.nominal.trajectory.end.x;
        if ( i == 0 || one.switched[i] != 0 )
        {
            out.first.push_back( out.nodes.size() );
            out.nodes.push_back( lobatto_node( tableau, segs[i], x_end, 0 ) );
            out.step.push_back( i );
        }
        else
        {
            out.first.push_back( out.nodes.size() - 1 );
        }
        for ( std::size_t j = 1; j < s; ++j )
        {
            out.nodes.push_back( lobatto_node( tableau, segs[i], x_end, j ) );
            out.step.push_back( i );
        }
    }
    return out;
}

// Pass 2 of propagate_two_pass_events from the node Jacobians jac at event_nodes( tableau, one )'s nodes (each with
// the model's parameters on columns 6 .. 6 + K - 1, as node_jacobian< C >( InMode< FL >{ fl, its step's mode } )
// gives them): every step's Lobatto solve, then the composition with the switches and the arc end, as there. With
// those Jacobians, propagate_two_pass_events's arc bitwise.
template< std::size_t C, class F, class FL, class Stop >
    requires SwitchedDynamics< F, double, double, 6, time_frames::TimeScale::TDB > &&
             SwitchedDynamics< FL, math::Dual< double, math::Static< C > >, double, 6, time_frames::TimeScale::TDB > &&
             std::same_as< typename F::Mode, typename FL::Mode >
std::expected< TwoPassEventArc< C, typename F::Mode, F::switch_count >, Error > two_pass_events_from(
    const F& f, const FL& fl, std::size_t parameters, const Stop& stop,
    EventPassOne< typename F::Mode, F::switch_count > one, const LobattoTableau& tableau, const EventNodes& nodes,
    std::span< const NodeJacobian< C > > jac, const EventSettings& events = {} )
{
    using namespace detail::two_pass_events_impl;
    if ( 6 + parameters + 1 > C )
    {
        return std::unexpected{ columns_error( parameters, C ) };
    }
    const std::size_t steps = one.nominal.trajectory.segments.size();
    if ( jac.size() != nodes.nodes.size() || nodes.first.size() != steps )
    {
        return std::unexpected{ Error{
            .component = "dynamics.two_pass",
            .message =
                std::format( "{} node Jacobians for {} nodes of {} steps", jac.size(), nodes.nodes.size(), steps ) } };
    }
    const std::size_t s = tableau.nodes;
    TwoPassEventArc< C, typename F::Mode, F::switch_count > arc{ .nominal = std::move( one.nominal ),
                                                                 .parameters = parameters,
                                                                 .tableau = tableau,
                                                                 .modes = std::move( one.modes ),
                                                                 .start = {},
                                                                 .k = {},
                                                                 .end = {} };
    const auto& segs = arc.nominal.trajectory.segments;
    std::vector< StepTangent< C > > y( steps );
    arc.k.resize( steps * s );
    for ( std::size_t i = 0; i < steps; ++i )
    {
        LobattoStep< C > step;
        if ( !lobatto_solve< C >( tableau, segs[i].h, jac.subspan( nodes.first[i], s ), step ) )
        {
            return std::unexpected{ to_error(
                IntegrationError< typename F::Error >{ .status = IntegrationStatus::SingularCollocation,
                                                       .dynamics = typename F::Error{} } ) };
        }
        y[i] = step.y;
        std::copy_n( step.k.begin(), s, arc.k.begin() + static_cast< std::ptrdiff_t >( i * s ) );
    }
    if ( const auto ok = compose_arc< C >(
             f, fl, stop, events, one.t0, one.x0, one.mode0, std::span< const StepTangent< C > >{ y }, arc );
         !ok )
    {
        return std::unexpected{ ok.error() };
    }
    return arc;
}

// (10)'s time row by the state at the stop alone, d t_e / d x( t_e ) = -g_x / gdot, for columns composed apart from
// the arc's own (spec 0042 (7): a dynamics' parameters, none of them the stop's): t_e.d = this times L( t_e ) for
// such a column, and L_e = L( t_e ) + f( t_e ) t_e.d. Zero where the arc ended at t_max. C: a capacity the arc's own
// pass 2 evaluates the stop in; `mode` the last step's.
template< std::size_t C, class F, class Stop, class Arc >
    requires SwitchedDynamics< F, double, double, 6, time_frames::TimeScale::TDB >
std::expected< Eigen::Matrix< double, 1, 6 >, Error > stop_time_by_state(
    const F& f, const Stop& stop, const EventSettings& events, const Arc& nominal, const typename F::Mode& mode )
{
    using namespace detail::two_pass_events_impl;
    Eigen::Matrix< double, 1, 6 > out = Eigen::Matrix< double, 1, 6 >::Zero();
    if ( !nominal.state.stopped )
    {
        return out;
    }
    const Tdb t_end = nominal.trajectory.end.t;
    const Vec6d& x_end = nominal.trajectory.end.x;
    const auto f_e = f( t_end, 0.0, x_end, mode );
    if ( !f_e )
    {
        return std::unexpected{ event_error( IntegrationStatus::DynamicsFailed, describe( f_e.error() ) ) };
    }
    StepTangent< C > l = StepTangent< C >::Identity();
    Eigen::Matrix< double, 1, static_cast< int >( C ) > t_dot =
        Eigen::Matrix< double, 1, static_cast< int >( C ) >::Zero();
    const auto ok = with_stop_condition(
        stop, nominal.state.stopped_by, [&]( const auto& condition )
        { return apply_stop< C, typename F::Error >( condition, events, t_end, x_end, *f_e, l, t_dot ); } );
    if ( !ok )
    {
        return std::unexpected{ ok.error() };
    }
    out = t_dot.template leftCols< 6 >();
    return out;
}

// Two-pass sensitivities of a switched model with stop conditions (spec 0009 revision 3): f the model with double
// parameters (pass 1), fl the same model with the K parameters as Dual< double, Static< C > > on columns 6 ..
// 6 + K - 1 (pass 2 and the event derivatives); C >= 6 + K + 1 (the last column is t0). Both have the form
// f = ( v, a ) (lobatto.hpp). The stop conditions are generic over the state type; their parameters, if any, are
// constants (g_p = 0).
template< std::size_t C, class F, class FL, class Stop >
    requires SwitchedDynamics< F, double, double, 6, time_frames::TimeScale::TDB > &&
             SwitchedDynamics< FL, math::Dual< double, math::Static< C > >, double, 6, time_frames::TimeScale::TDB > &&
             std::same_as< typename F::Mode, typename FL::Mode >
std::expected< TwoPassEventArc< C, typename F::Mode, F::switch_count >, Error > propagate_two_pass_events(
    const F& f, const FL& fl, std::size_t parameters, const Stop& stop,
    const time_frames::Epoch< time_frames::TimeScale::TDB >& t0, const Vec6d& x0,
    const time_frames::Epoch< time_frames::TimeScale::TDB >& t_max, const typename F::Mode& mode0,
    const TwoPassOptions& options = {}, const EventSettings& events = {} )
{
    using namespace detail::two_pass_events_impl;
    using Mode = F::Mode;
    constexpr std::size_t switch_count = F::switch_count;
    if ( 6 + parameters + 1 > C )
    {
        return std::unexpected{ columns_error( parameters, C ) };
    }
    if ( options.batch != nullptr )
    {
        return std::unexpected{ Error{ .component = "dynamics.two_pass",
                                       .message = "node-Jacobian batches are not used with events: pass 1 alone "
                                                  "(two_pass_events_pass1), then two_pass_events_from" } };
    }
    auto tableau = lobatto_tableau( options.nodes );
    if ( !tableau )
    {
        return std::unexpected{ tableau.error() };
    }

    // Pass 1, with the events; the mode of every step, and the steps that start at a switch.
    auto one = two_pass_events_pass1( f, stop, t0, x0, t_max, mode0, options, events );
    if ( !one )
    {
        return std::unexpected{ one.error() };
    }
    const std::size_t steps = one->nominal.trajectory.segments.size();
    const std::vector< std::uint8_t > switched = std::move( one->switched );
    TwoPassEventArc< C, Mode, switch_count > arc{ .nominal = std::move( one->nominal ),
                                                  .parameters = parameters,
                                                  .tableau = *tableau,
                                                  .modes = std::move( one->modes ),
                                                  .start = {},
                                                  .k = {},
                                                  .end = {} };
    const auto& segs = arc.nominal.trajectory.segments;

    // Pass 2: every step in its mode, in parallel.
    std::vector< StepTangent< C > > y( steps );
    arc.k.resize( steps * arc.tableau.nodes );
    const std::size_t threads =
        options.threads != 0 ? options.threads : std::max( 1U, std::thread::hardware_concurrency() );
    const auto done = detail::two_pass_impl::lobatto_steps< C >(
        arc.tableau, std::span{ segs }, arc.nominal.trajectory.end.x,
        [&]( std::size_t i ) { return InMode< FL >{ .model = &fl, .mode = arc.modes[i] }; },
        [&]( std::size_t i ) { return switched[i] != 0; }, threads, y, arc.k );
    if ( !done )
    {
        return std::unexpected{ done.error() };
    }

    // Composition in step order (8) with the switches (9), and the arc end (10).
    if ( const auto ok =
             compose_arc< C >( f, fl, stop, events, t0, x0, mode0, std::span< const StepTangent< C > >{ y }, arc );
         !ok )
    {
        return std::unexpected{ ok.error() };
    }
    return arc;
}

} // namespace lunorbit::dynamics
