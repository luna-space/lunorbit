// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Compiled once (ADR-0033): the definitions declared in the headers below.
#include "lunorbit/problem/host/scenario_solve.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <limits>
#include <numbers>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "lunorbit/dynamics/host/point_function.hpp"
#include "lunorbit/dynamics/host/trajectory_description.hpp"
#include "lunorbit/dynamics/host/trajectory_flight.hpp"
#include "lunorbit/dynamics/host/trajectory_variables.hpp"
#include "lunorbit/problem/host/problem_rows.hpp"
#include "lunorbit/problem/host/scenario_problem.hpp"
#include "lunorbit/time_frames/epoch.hpp"

namespace lunorbit::problem
{

std::vector< Error > check_problem(
    const ProblemDescription& p, const dynamics::TrajectoryDescription& t,
    const dynamics::UniverseDescription& universe )
{
    namespace impl = detail::problem_impl;
    std::vector< Error > out;
    if ( const auto& o = p.objective )
    {
        const auto k = o->at ? impl::check_point( o->function, *o->at, t, "objective.at", out ) : std::nullopt;
        impl::check_function( o->function, o->body, o->station, o->axes, o->mean, t, k, universe, "objective", out );
        // Spec 0036 section 4: delta_v alone without a point, the sum over the impulses.
        if ( !o->at && o->function != PointFunction::DeltaV )
        {
            out.push_back(
                impl::error(
                    "objective", "the objective's point: '@ ARC.start', '@ ARC.end' or '@ CONTROL' (delta_v alone "
                                 "has none: the sum over the impulses)" ) );
        }
        else if ( !o->at && std::ranges::none_of( t.timeline, &dynamics::TimelineEntry::impulse ) )
        {
            out.push_back(
                impl::error(
                    "objective", "delta_v without a point sums the impulses' delta v: the trajectory has no impulse "
                                 "arc" ) );
        }
        if ( o->scale && !( *o->scale > 0.0 ) )
        {
            out.push_back( impl::error( "objective.scale", "a scale is above 0" ) );
        }
    }
    for ( const ConstraintDescription& c : p.constraints )
    {
        impl::check_constraint( c, t, universe, out );
    }
    impl::check_meetings( p, t, out );
    return out;
}

} // namespace lunorbit::problem

namespace lunorbit::problem
{

std::vector< dynamics::ArcPlaces > flight_places( const RowsSetup& s )
{
    std::vector< dynamics::ArcPlaces > out;
    for ( const detail::rows_impl::ConstraintSetup& c : s.constraints )
    {
        if ( c.over.empty() )
        {
            continue;
        }
        auto at = std::ranges::find( out, c.over, &dynamics::ArcPlaces::arc );
        if ( at == out.end() )
        {
            out.push_back( dynamics::ArcPlaces{ .arc = c.over } );
            at = std::prev( out.end() );
        }
        at->shares.insert( at->shares.end(), c.shares.begin(), c.shares.end() );
    }
    for ( dynamics::ArcPlaces& a : out )
    {
        std::ranges::sort( a.shares );
        const auto [first, last] = std::ranges::unique( a.shares );
        a.shares.erase( first, last );
    }
    return out;
}

std::expected< RowsSetup, std::vector< Error > > rows_setup(
    const ProblemDescription& p, const dynamics::TrajectoryDescription& t,
    const dynamics::UniverseDescription& universe, const std::shared_ptr< dynamics::FlightModels >& models_kept )
{
    namespace impl = detail::rows_impl;
    std::vector< Error > errors = check_problem( p, t, universe );
    if ( errors.empty() )
    {
        impl::refusals( p, errors );
    }
    if ( !errors.empty() )
    {
        return std::unexpected{ std::move( errors ) };
    }
    RowsSetup out{ .goal = p.objective ? p.objective->goal : Goal::Minimise,
                   .scale = p.objective ? p.objective->scale : std::nullopt,
                   .threads = static_cast< unsigned >( std::max( 0, p.solver.threads ) ) };
    std::vector< impl::GatheredModel > models;
    impl::Gather g{ .t = &t, .universe = &universe, .models = &models, .kept = models_kept };
    if ( const auto& o = p.objective; o && o->at )
    {
        auto point = impl::point_setup( g, o->function, o->body, o->station, o->axes, o->mean, *o->at, "objective" );
        if ( point )
        {
            out.objective = std::move( *point );
        }
        else
        {
            errors.push_back( std::move( point.error() ) );
        }
    }
    else if ( o )
    {
        const dynamics::Timeline timeline = dynamics::timeline_of( t );
        for ( std::size_t k = 0; k < timeline.size(); ++k )
        {
            if ( timeline[k].impulse() )
            {
                out.impulses.push_back( k );
            }
        }
    }
    for ( const ConstraintDescription& c : p.constraints )
    {
        auto s = impl::constraint_setup( g, c );
        if ( s )
        {
            out.constraints.push_back( std::move( *s ) );
        }
        else
        {
            errors.push_back( std::move( s.error() ) );
        }
    }
    auto meetings = impl::meeting_setups( p, t, universe );
    if ( meetings )
    {
        out.meetings = std::move( *meetings );
    }
    else
    {
        errors.insert( errors.end(), meetings.error().begin(), meetings.error().end() );
    }
    if ( !errors.empty() )
    {
        return std::unexpected{ std::move( errors ) };
    }
    for ( impl::GatheredModel& m : models )
    {
        out.models.push_back( std::move( m.model ) );
        out.chains.push_back( std::move( m.chains ) );
    }
    if ( errors = impl::count_places( p, t, universe, models_kept, out ); !errors.empty() )
    {
        return std::unexpected{ std::move( errors ) };
    }
    return out;
}

namespace
{

// Spec 0036 section 4: an objective without a point, the sum of the impulses' Δv.
std::expected< ObjectiveRow, Error > impulses_objective( const RowsSetup& s, const dynamics::TrajectoryFlight& flight )
{
    namespace impl = detail::rows_impl;
    ObjectiveRow o{ .goal = s.goal, .scale = s.scale };
    impl::Chained chained;
    for ( const std::size_t k : s.impulses )
    {
        if ( k >= flight.arcs.size() )
        {
            return std::unexpected{ impl::error(
                "objective", "the flight has no such arc: a flight of another trajectory" ) };
        }
        o.value += impl::add_delta_v( flight.arcs[k], chained );
    }
    chained.into( o.columns, o.partials );
    return o;
}

// A point's side of the flight: its state and its partials.
std::expected< detail::rows_impl::ChangeSide, Error > side_of(
    const detail::rows_impl::PointSetup& p, const dynamics::TrajectoryFlight& flight )
{
    namespace impl = detail::rows_impl;
    if ( p.arc >= flight.arcs.size() )
    {
        return std::unexpected{ impl::error( p.path, "the flight has no such arc: a flight of another trajectory" ) };
    }
    const dynamics::FlownArc& a = flight.arcs[p.arc];
    // Section 12.6: the state of a control point that no arc starts at is its meeting's later side.
    if ( p.meeting )
    {
        const auto gap = std::ranges::find( flight.meetings, *p.meeting, &dynamics::MeetingGap::boundary );
        if ( gap == flight.meetings.end() )
        {
            return std::unexpected{ impl::error(
                p.path, "the flight has no such meeting: a flight of another trajectory" ) };
        }
        return impl::ChangeSide{ .point = &p, .end = &gap->later, .partials = &gap->later_partials };
    }
    // Section 12.2: the start where the propagation starts, the end where it stops; the flown arc's in time order.
    const bool start = ( p.end == ArcEnd::Start ) == ( a.direction == dynamics::ArcDirection::Forward );
    return impl::ChangeSide{ .point = &p,
                             .end = start ? &a.start : &a.end,
                             .partials = start ? &a.start_partials : &a.end_partials };
}

// The function at its point of the flight, and its partials (an impulse's Δv of its two states, spec 0036 section 4).
std::expected< void, Error > point_value(
    const detail::rows_impl::PointSetup& p, const dynamics::TrajectoryFlight& flight, std::optional< double > reference,
    unsigned threads, double& value, std::vector< std::size_t >& columns, std::vector< double >& partials )
{
    namespace impl = detail::rows_impl;
    const auto side = side_of( p, flight );
    if ( !side )
    {
        return std::unexpected{ side.error() };
    }
    if ( p.function == PointFunction::DeltaV )
    {
        impl::Chained chained;
        value = impl::add_delta_v( flight.arcs[p.arc], chained );
        chained.into( columns, partials );
        return {};
    }
    return impl::evaluate( p, *side->end, *side->partials, reference, threads, value, columns, partials );
}

// A constraint at its point, or on the change between its two (section 12.7).
std::expected< void, Error > constraint_value(
    const detail::rows_impl::ConstraintSetup& c, const dynamics::TrajectoryFlight& flight, unsigned threads,
    ProblemRow& row )
{
    if ( !c.since )
    {
        return point_value( c.point, flight, c.reference, threads, row.value, row.columns, row.partials );
    }
    const auto at = side_of( c.point, flight );
    const auto since = side_of( *c.since, flight );
    if ( !at || !since )
    {
        return std::unexpected{ at ? since.error() : at.error() };
    }
    return detail::rows_impl::evaluate_change( *at, *since, c.reference, threads, row );
}

} // namespace

std::expected< ProblemRows, Error > problem_rows( const RowsSetup& s, const dynamics::TrajectoryFlight& flight )
{
    namespace impl = detail::rows_impl;
    ProblemRows out;
    if ( s.objective )
    {
        ObjectiveRow o{ .goal = s.goal, .scale = s.scale };
        if ( auto r = point_value( *s.objective, flight, std::nullopt, s.threads, o.value, o.columns, o.partials ); !r )
        {
            return std::unexpected{ r.error() };
        }
        out.objective = std::move( o );
    }
    else if ( !s.impulses.empty() )
    {
        auto o = impulses_objective( s, flight );
        if ( !o )
        {
            return std::unexpected{ o.error() };
        }
        out.objective = std::move( *o );
    }
    const std::vector< dynamics::ArcPlaces > asked = flight_places( s );
    for ( const impl::ConstraintSetup& c : s.constraints )
    {
        if ( !c.over.empty() )
        {
            if ( c.point.arc >= flight.arcs.size() )
            {
                return std::unexpected{ impl::error(
                    c.name, "the flight has no such arc: a flight of another trajectory" ) };
            }
            if ( auto r = impl::place_rows( c, flight.arcs[c.point.arc], asked, s.threads, out.rows ); !r )
            {
                return std::unexpected{ r.error() };
            }
            continue;
        }
        ProblemRow row{ .name = c.name, .lower = c.lower, .upper = c.upper, .tolerance = c.tolerance };
        if ( auto r = constraint_value( c, flight, s.threads, row ); !r )
        {
            return std::unexpected{ r.error() };
        }
        out.rows.push_back( std::move( row ) );
    }
    for ( const impl::MeetingSetup& m : s.meetings )
    {
        // The earlier side about the later side's centre (spec 0036 section 5): the flight's meeting.
        const auto gap = std::ranges::find( flight.meetings, m.boundary, &dynamics::MeetingGap::boundary );
        if ( gap == flight.meetings.end() )
        {
            return std::unexpected{ impl::error(
                "matching", "the flight has no such meeting: a flight of another trajectory" ) };
        }
        auto rows = impl::meeting_rows( m, gap->earlier, gap->earlier_partials, gap->later, gap->later_partials );
        out.rows.insert(
            out.rows.end(), std::make_move_iterator( rows.begin() ), std::make_move_iterator( rows.end() ) );
    }
    return out;
}

std::expected< PlaceExcursions, Error > place_excursions( const RowsSetup& s, const dynamics::TrajectoryFlight& flight )
{
    namespace impl = detail::rows_impl;
    PlaceExcursions out;
    for ( std::size_t i = 0; i < s.constraints.size(); ++i )
    {
        const impl::ConstraintSetup& c = s.constraints[i];
        if ( c.over.empty() )
        {
            continue;
        }
        if ( c.point.arc >= flight.arcs.size() || flight.arcs[c.point.arc].solution.empty() )
        {
            return std::unexpected{ impl::error(
                c.name, "the flight's stored steps of the arc: a flight of the trajectory with keep_solutions" ) };
        }
        const dynamics::FlownArc& arc = flight.arcs[c.point.arc];
        for ( std::size_t k = 1; k < c.shares.size(); ++k )
        {
            auto worst = impl::worst_between( c, i, arc, c.shares[k - 1], c.shares[k] );
            if ( !worst )
            {
                return std::unexpected{ worst.error() };
            }
            if ( !out.largest || worst->excess > out.largest->excess )
            {
                out.largest = *worst;
            }
            if ( worst->excess > 1.0 )
            {
                out.proposed.push_back( std::move( *worst ) );
            }
        }
    }
    return out;
}

RowsSetup refine_places( RowsSetup s, const PlaceExcursions& e )
{
    for ( const PlaceExcursion& x : e.proposed )
    {
        if ( x.constraint >= s.constraints.size() || s.constraints[x.constraint].over.empty() )
        {
            continue;
        }
        std::vector< double >& shares = s.constraints[x.constraint].shares;
        shares.insert( std::ranges::upper_bound( shares, x.share ), x.share );
        const auto [first, last] = std::ranges::unique( shares );
        shares.erase( first, last );
    }
    return s;
}

} // namespace lunorbit::problem

namespace lunorbit::problem
{

namespace
{

// The period of the osculating orbit of x about a centre of gm; none where it is unbound.
[[nodiscard]] std::optional< double > osculating_period( const Vec6d& x, double gm )
{
    const double inverse = ( 2.0 / x.head< 3 >().norm() ) - ( x.tail< 3 >().squaredNorm() / gm );
    if ( !( inverse > 0.0 ) )
    {
        return std::nullopt;
    }
    return 2.0 * std::numbers::pi * std::sqrt( 1.0 / ( inverse * inverse * inverse * gm ) );
}

// The next stretch with the engine on among an arc's changes: the times past the end, by `past`, at which the
// engine comes on and, where it does within the changes, goes off again; none where it stays off.
struct EngineStretch
{
    double on{};
    std::optional< double > off;
};

template< typename Past >
[[nodiscard]] std::optional< EngineStretch > next_stretch(
    const std::vector< dynamics::EngineChange >& changes, const Past& past )
{
    std::optional< EngineStretch > stretch;
    for ( const dynamics::EngineChange& c : changes )
    {
        const double since = past( c.epoch );
        if ( !( since > 0.0 ) )
        {
            continue;
        }
        if ( !stretch && c.on )
        {
            stretch = EngineStretch{ .on = since, .off = std::nullopt };
        }
        else if ( stretch && !c.on )
        {
            stretch->off = since;
            break;
        }
    }
    return stretch;
}

// Spec 0041 (5) for one arc, k of the timeline, whose free end is column i of x: `arc_at( i, value, k )` flies the
// arc with the end at a value.
template< typename ArcAt >
[[nodiscard]] std::expected< void, std::vector< Error > > arrival_move(
    const dynamics::UniverseDescription& universe, const dynamics::TimelineEntry& a, std::size_t k,
    const dynamics::TrajectoryVariable& column, Eigen::Index i, const ArcAt& arc_at, double margin, Eigen::VectorXd& x )
{
    namespace tr = dynamics::detail::trajectory_impl;
    using Tdb = time_frames::Epoch< time_frames::TimeScale::TDB >;
    const auto now = arc_at( i, x[i], k );
    if ( !now )
    {
        return std::unexpected{ now.error() };
    }
    if ( now->engine.empty() || now->engine.back().on )
    {
        return {};
    }
    const bool forward = now->direction == dynamics::ArcDirection::Forward;
    const dynamics::FlightEnd& end = forward ? now->end : now->start;
    const dynamics::UniverseDynamics* d = tr::named( universe.dynamics, a.dynamics.name );
    const auto gm = dynamics::gm_of( universe, d != nullptr ? d->center.name : std::string{}, column.path );
    if ( !gm )
    {
        return std::unexpected{ std::vector< Error >{ gm.error() } };
    }
    const std::optional< double > period = osculating_period( end.x, *gm );
    if ( !period )
    {
        return {}; // unbound: no revolution to search
    }
    // A duration grows; an end's epoch moves with the flight.
    const double sign = column.epoch && !forward ? -1.0 : 1.0;
    const auto longer = arc_at( i, x[i] + ( sign * 2.0 * *period ), k );
    if ( !longer )
    {
        return std::unexpected{ longer.error() };
    }
    const auto past = [&]( const Tdb& e ) { return ( forward ? e - end.epoch : end.epoch - e ).to_seconds(); };
    const std::optional< EngineStretch > stretch = next_stretch( longer->engine, past );
    if ( !stretch )
    {
        return {}; // the engine off for two revolutions: left where it is
    }
    const double stop = stretch->off.value_or( past( forward ? longer->end.epoch : longer->start.epoch ) );
    double value = x[i] + ( sign * ( stretch->on + ( margin * ( stop - stretch->on ) ) ) );
    value = std::max( value, column.min.value_or( -std::numeric_limits< double >::infinity() ) );
    value = std::min( value, column.max.value_or( std::numeric_limits< double >::infinity() ) );
    x[i] = value;
    return {};
}

// Spec 0041 (5): the free end (its duration or its epoch) of each arc whose engine is off there at x moved on, in the
// flight's direction, into the next stretch with the engine on, `margin` of the stretch past its start, within the
// end's bounds. The arcs in the timeline's order, each flown as the moves before it left x; the switches from the
// flight (`FlownArc::engine`), the stretch searched for two revolutions about the dynamics' centre.
[[nodiscard]] std::expected< void, std::vector< Error > > arrival_moves(
    const dynamics::UniverseDescription& universe, const dynamics::TrajectoryDescription& t,
    const std::vector< dynamics::TrajectoryVariable >& variables, dynamics::FlightSettings flight, double margin,
    Eigen::VectorXd& x )
{
    flight.partials = false;
    flight.keep_solutions = false;
    flight.places.clear();
    const dynamics::Timeline timeline = dynamics::timeline_of( t );
    const auto arc_at = [&]( Eigen::Index i, double value,
                             std::size_t k ) -> std::expected< dynamics::FlownArc, std::vector< Error > >
    {
        Eigen::VectorXd y = x;
        y[i] = value;
        auto moved = dynamics::with_values( universe, t, { y.data(), static_cast< std::size_t >( y.size() ) } );
        if ( !moved )
        {
            return std::unexpected{ std::vector< Error >{ std::move( moved.error() ) } };
        }
        auto flown = dynamics::fly_trajectory( moved->universe, moved->trajectory, flight );
        if ( !flown )
        {
            return std::unexpected{ std::move( flown.error() ) };
        }
        return std::move( flown->arcs[k] );
    };
    for ( std::size_t k = 0; k < timeline.size(); ++k )
    {
        const dynamics::TimelineEntry& a = timeline[k];
        if ( a.impulse() || !a.thrust )
        {
            continue;
        }
        const std::string path = std::format( "timeline.{}.end", a.name );
        const auto column = std::ranges::find( variables, path, &dynamics::TrajectoryVariable::path );
        if ( column == variables.end() )
        {
            continue; // its end fixed, or an event's
        }
        const auto i = static_cast< Eigen::Index >( column - variables.begin() );
        if ( auto moved = arrival_move( universe, a, k, *column, i, arc_at, margin, x ); !moved )
        {
            return moved;
        }
    }
    return {};
}

} // namespace

std::expected< ScenarioSolution, std::vector< Error > > solve(
    const dynamics::UniverseDescription& universe, const dynamics::TrajectoryDescription& t,
    const ProblemDescription& p, const SolveSettings& settings )
{
    namespace impl = detail::solve_impl;
    dynamics::FlightSettings flight = impl::flight_of( settings, p );
    if ( !flight.models )
    {
        flight.models = std::make_shared< dynamics::FlightModels >(); // the files read once a solve
    }
    auto setup = rows_setup( p, t, universe, flight.models );
    if ( !setup )
    {
        return std::unexpected{ std::move( setup.error() ) };
    }
    const std::vector< dynamics::TrajectoryVariable > variables = dynamics::trajectory_variables( universe, t );
    auto resolved = impl::linear_rows( settings.linear, variables );
    if ( !resolved )
    {
        return std::unexpected{ std::move( resolved.error() ) };
    }
    const impl::Linears linears = std::make_shared< const std::vector< impl::Linear > >( std::move( *resolved ) );
    const std::size_t n = variables.size();
    Eigen::VectorXd x( static_cast< Eigen::Index >( n ) );
    for ( std::size_t i = 0; i < n; ++i )
    {
        x[static_cast< Eigen::Index >( i )] = variables[i].value;
    }
    if ( p.solver.arrival_margin > 0.0 )
    {
        if ( auto moved = arrival_moves( universe, t, variables, flight, p.solver.arrival_margin, x ); !moved )
        {
            return std::unexpected{ std::move( moved.error() ) };
        }
    }
    const SqpOptions options = impl::options_of( settings, p );
    const lunopt::QuasiNewtonOptions updates{ .update = impl::update_of( p.solver.update ),
                                              .memory = static_cast< std::size_t >( std::max( 1, p.solver.memory ) ) };

    ScenarioSolution out;
    RowsSetup current = std::move( *setup );
    std::shared_ptr< impl::Flights > flights;
    for ( int round = 0;; ++round )
    {
        flights = std::make_shared< impl::Flights >( universe, t, current, flight, n );
        const auto at = flights->rows( x, true ); // the partials for the slacks' scales
        if ( !at )
        {
            return std::unexpected{ impl::errors_of( at.error() ) };
        }
        if ( auto taken = impl::taken_names( *linears, **at ); !taken.empty() )
        {
            return std::unexpected{ std::move( taken ) };
        }
        const auto z = impl::round_answer(
            flights, variables, x, round == 0 && p.solver.feasible_first, p, linears, updates, options, out );
        if ( !z )
        {
            return std::unexpected{ impl::errors_of( z.error() ) };
        }
        x = z->head( static_cast< Eigen::Index >( n ) );
        const auto again = impl::next_round( current, *flights, x, round, p.solver.place_rounds, out );
        if ( !again )
        {
            return std::unexpected{ impl::errors_of( again.error() ) };
        }
        if ( !*again )
        {
            break;
        }
    }

    // The answer: the descriptions, the variables, the rows and their Jacobian there (the last round's flights, whose
    // setup the rounds' end left as it was).
    auto moved = dynamics::with_values( universe, t, { x.data(), static_cast< std::size_t >( x.size() ) } );
    if ( !moved )
    {
        return std::unexpected{ impl::errors_of( moved.error() ) };
    }
    const auto rows = flights->rows( x, false );
    if ( !rows )
    {
        return std::unexpected{ impl::errors_of( rows.error() ) };
    }
    const auto partials = flights->rows( x, true );
    if ( !partials )
    {
        return std::unexpected{ impl::errors_of( partials.error() ) };
    }
    out.rows = impl::solved_rows( **rows, *linears, x );
    out.jacobian = impl::jacobian_of( **partials, *linears, n );
    out.met = std::ranges::all_of( out.rows, []( const SolvedRow& r ) { return r.violation <= 1.0; } );
    if ( n == 0 && out.converged && !out.met )
    {
        // Spec 0042 section 4.10 (4): nothing may change, and the flight does not meet its rows.
        out.stop = SqpStop::Infeasible;
        out.converged = false;
    }
    if ( const auto& o = ( *rows )->objective )
    {
        out.objective = o->value;
    }
    out.universe = std::move( moved->universe );
    out.trajectory = std::move( moved->trajectory );
    out.variables = dynamics::trajectory_variables( out.universe, out.trajectory );
    return out;
}

} // namespace lunorbit::problem
