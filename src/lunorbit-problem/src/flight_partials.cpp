// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// A flight's partials by name (spec 0042 section 4.3, part 3): the names of `to` as a flight's columns, the names of
// `of` as its rows.
#include "lunorbit/problem/host/flight_partials.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <format>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "lunorbit/host/config/suggest.hpp"
#include "lunorbit/problem/host/crossings.hpp"
#include "lunorbit/problem/host/problem_rows.hpp"
#include "lunorbit/problem/host/scenario_problem.hpp"

namespace lunorbit::problem
{

namespace
{

using Tdb = time_frames::Epoch< time_frames::TimeScale::TDB >;
using Partials = Eigen::Matrix< double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor >;

constexpr std::array< std::string_view, 6 > components{ "x", "y", "z", "vx", "vy", "vz" };

[[nodiscard]] Error error( std::string path, std::string message )
{
    return Error{ .component = "problem.partials", .message = std::move( message ), .path = std::move( path ) };
}

[[nodiscard]] std::vector< std::string > control_points( const dynamics::TrajectoryDescription& t )
{
    std::vector< std::string > out;
    for ( const dynamics::TimelineEntry& e : t.timeline )
    {
        if ( e.control() )
        {
            out.push_back( e.name );
        }
    }
    return out;
}

// The dynamics the trajectory's arcs fly in (an impulse's: flight_dynamics'), each once.
[[nodiscard]] std::vector< const dynamics::UniverseDynamics* > flown_dynamics(
    const dynamics::UniverseDescription& universe, const dynamics::TrajectoryDescription& t )
{
    namespace ti = dynamics::detail::trajectory_impl;
    const dynamics::Timeline timeline = dynamics::timeline_of( t );
    std::vector< const dynamics::UniverseDynamics* > out;
    for ( std::size_t k = 0; k < timeline.size(); ++k )
    {
        const auto* by = ti::flight_dynamics( timeline, k );
        const dynamics::UniverseDynamics* d = by == nullptr ? nullptr : ti::named( universe.dynamics, by->name );
        if ( d != nullptr && std::ranges::find( out, d ) == out.end() )
        {
            out.push_back( d );
        }
    }
    return out;
}

// What a trajectory's names of `to` may be.
struct Known
{
    std::vector< std::string > points;                      // the control points
    std::vector< std::string > paths;                       // value_paths
    std::vector< const dynamics::UniverseDynamics* > flown; // flown_dynamics
};

// Every name `to` takes, for an unknown one's nearest.
[[nodiscard]] std::vector< std::string > candidates( const Known& known )
{
    std::vector< std::string > out = known.points;
    for ( const std::string& point : known.points )
    {
        out.push_back( point + ".epoch" );
        out.push_back( point + ".mass" );
    }
    for ( const dynamics::UniverseDynamics* d : known.flown )
    {
        for ( const dynamics::ParameterDescription& p : d->parameters )
        {
            out.push_back( p.name );
            out.push_back( std::format( "{}.{}", d->name, p.name ) );
        }
    }
    out.insert( out.end(), known.paths.begin(), known.paths.end() );
    return out;
}

// The parameters of the flown dynamics a name says: `NAME` (each dynamics that has one) or `DYNAMICS.NAME`.
[[nodiscard]] std::vector< dynamics::ParameterColumn > parameters_named(
    std::string_view name, const std::vector< const dynamics::UniverseDynamics* >& flown )
{
    std::vector< dynamics::ParameterColumn > out;
    for ( const dynamics::UniverseDynamics* d : flown )
    {
        for ( const dynamics::ParameterDescription& p : d->parameters )
        {
            if ( name == p.name || name == std::format( "{}.{}", d->name, p.name ) )
            {
                out.push_back( dynamics::ParameterColumn{ .dynamics = d->name, .name = p.name } );
            }
        }
    }
    return out;
}

// A control point's epoch or mass, `POINT.epoch` and `POINT.mass`, as its value's path; none: another name.
[[nodiscard]] std::optional< std::string > point_value( const std::string& name, const Known& known )
{
    for ( const std::string_view key : { ".epoch", ".mass" } )
    {
        if ( name.ends_with( key ) &&
             std::ranges::contains( known.points, std::string_view{ name }.substr( 0, name.size() - key.size() ) ) )
        {
            const std::string path = "timeline." + name;
            return std::ranges::contains( known.paths, path ) ? std::optional{ path } : std::nullopt;
        }
    }
    return std::nullopt;
}

// One name of `to` onto the setup: its columns' names, the path to free or the columns to ask. An error's message
// where it is none of the kinds, or two dynamics' parameter.
[[nodiscard]] std::expected< std::vector< std::string >, std::string > resolved(
    const std::string& name, const Known& known, PartialsSetup& setup, std::vector< std::string >& paths )
{
    if ( std::ranges::contains( known.points, name ) )
    {
        setup.columns.states.push_back( name );
        std::vector< std::string > out;
        out.reserve( components.size() );
        for ( const std::string_view component : components )
        {
            out.push_back( std::format( "{}.{}", name, component ) );
        }
        return out;
    }
    if ( std::ranges::contains( known.paths, name ) )
    {
        paths.push_back( name );
        return std::vector{ name };
    }
    if ( auto path = point_value( name, known ) )
    {
        paths.push_back( *path );
        return std::vector{ std::move( *path ) };
    }
    std::vector< dynamics::ParameterColumn > parameters = parameters_named( name, known.flown );
    if ( parameters.size() > 1 )
    {
        std::string each;
        for ( const dynamics::ParameterColumn& p : parameters )
        {
            each += std::format( "{}{}.{}", each.empty() ? "" : ", ", p.dynamics, p.name );
        }
        return std::unexpected{ std::format(
            "more than one dynamics has a parameter of this name: name one ({})", each ) };
    }
    if ( parameters.empty() )
    {
        return std::unexpected{ std::format(
            "no control point, value of the trajectory or parameter of its dynamics has this name{}",
            config::did_you_mean( name, candidates( known ) ) ) };
    }
    std::vector out{ std::format( "{}.{}", parameters.front().dynamics, parameters.front().name ) };
    setup.columns.parameters.push_back( std::move( parameters.front() ) );
    return out;
}

// A point of `of` as a problem's point with the centre its components are about: a control point's name, `ARC.start`
// or `ARC.end`, or the flight's own `start` and `end` where no control point is named so. None: no point.
struct NamedPoint
{
    std::string point;
    std::string centre;
};

[[nodiscard]] std::optional< std::size_t > point_arc(
    const dynamics::TrajectoryDescription& t, std::string_view name, std::string& point )
{
    namespace pi = detail::problem_impl;
    if ( const auto place = pi::control_place( t, name ) )
    {
        return place->arc;
    }
    for ( const std::string_view end : { ".start", ".end" } )
    {
        if ( name.ends_with( end ) )
        {
            return pi::arc_index( t, name.substr( 0, name.size() - end.size() ) );
        }
    }
    // The flight's own ends: the first arc's earlier side, the last one's later (`@ ARC.end` is where the arc's
    // propagation ends, the earlier side of one flown backward: spec 0032 section 12.1).
    const dynamics::Timeline timeline = dynamics::timeline_of( t );
    if ( timeline.size() == 0 || ( name != "start" && name != "end" ) )
    {
        return std::nullopt;
    }
    const auto plan = dynamics::arc_plan( t );
    if ( !plan )
    {
        return std::nullopt;
    }
    const std::size_t k = name == "start" ? 0 : timeline.size() - 1;
    const bool backward = plan->arcs[k].direction == dynamics::ArcDirection::Backward;
    point = std::format( "{}.{}", timeline[k].name, ( name == "start" ) != backward ? "start" : "end" );
    return k;
}

[[nodiscard]] std::optional< NamedPoint > named_point(
    const dynamics::UniverseDescription& universe, const dynamics::TrajectoryDescription& t, const std::string& name )
{
    namespace ti = dynamics::detail::trajectory_impl;
    NamedPoint out{ .point = name, .centre = {} };
    const auto k = point_arc( t, name, out.point );
    if ( !k )
    {
        return std::nullopt;
    }
    const auto* by = ti::flight_dynamics( dynamics::timeline_of( t ), *k );
    const dynamics::UniverseDynamics* d = by == nullptr ? nullptr : ti::named( universe.dynamics, by->name );
    if ( d == nullptr )
    {
        return std::nullopt;
    }
    out.centre = d->center.name;
    return out;
}

// Every point `of` takes, for an unknown one's nearest.
[[nodiscard]] std::vector< std::string > point_names( const dynamics::TrajectoryDescription& t )
{
    std::vector< std::string > out = control_points( t );
    for ( const dynamics::TimelineEntry& e : t.timeline )
    {
        if ( e.arc() )
        {
            out.push_back( e.name + ".start" );
            out.push_back( e.name + ".end" );
        }
    }
    out.emplace_back( "start" );
    out.emplace_back( "end" );
    return out;
}

// The item of `of` a line named `fI` or `fIc` belongs to (I from 1, c a component's letters): none for another name.
[[nodiscard]] std::optional< std::size_t > item_of( std::string_view name )
{
    if ( !name.starts_with( 'f' ) )
    {
        return std::nullopt;
    }
    std::size_t i = 0;
    std::size_t digits = 0;
    for ( const char ch : name.substr( 1 ) )
    {
        if ( ch < '0' || ch > '9' )
        {
            break;
        }
        i = i * 10 + static_cast< std::size_t >( ch - '0' );
        ++digits;
    }
    return digits > 0 && i > 0 ? std::optional{ i - 1 } : std::nullopt;
}

// The rows' errors, at `functions.fI...`, as their items' of `of`; an item's six components' same error once.
[[nodiscard]] std::vector< Error > as_items( std::vector< Error > errors )
{
    constexpr std::string_view functions = "functions.";
    std::vector< Error > out;
    for ( Error& e : errors )
    {
        if ( e.path.starts_with( functions ) )
        {
            const std::string_view rest = std::string_view{ e.path }.substr( functions.size() );
            const auto end = rest.find( '.' );
            if ( const auto i = item_of( rest.substr( 0, end ) ) )
            {
                e.path = std::format( "of[{}]{}", *i, end == std::string_view::npos ? "" : rest.substr( end ) );
            }
        }
        const auto same = [&]( const Error& o ) { return o.path == e.path && o.message == e.message; };
        if ( std::ranges::none_of( out, same ) )
        {
            out.push_back( std::move( e ) );
        }
    }
    return out;
}

// Where each of the setup's names is among a flight's columns, in the order asked.
[[nodiscard]] std::expected< std::vector< std::size_t >, std::vector< Error > > columns_of(
    const PartialsSetup& setup, const dynamics::TrajectoryFlight& flight )
{
    std::vector< std::size_t > out;
    for ( const std::vector< std::string >& names : setup.names )
    {
        for ( const std::string& name : names )
        {
            const auto at = std::ranges::find( flight.columns, name );
            if ( at == flight.columns.end() )
            {
                return std::unexpected{ std::vector{ error(
                    "", std::format(
                            "the flight has no column '{}': a flight of the setup's descriptions with partials and "
                            "its columns (FlightSettings::columns)",
                            name ) ) } };
            }
            out.push_back( static_cast< std::size_t >( at - flight.columns.begin() ) );
        }
    }
    return out;
}

// A sparse row's partials (its columns sorted) by the columns asked.
template< class Value >
void fill(
    Partials& out, Eigen::Index row, const std::vector< std::size_t >& asked, const std::vector< std::size_t >& columns,
    const Value& value )
{
    for ( std::size_t j = 0; j < asked.size(); ++j )
    {
        const auto at = std::ranges::lower_bound( columns, asked[j] );
        if ( at != columns.end() && *at == asked[j] )
        {
            out( row, static_cast< Eigen::Index >( j ) ) = value( static_cast< std::size_t >( at - columns.begin() ) );
        }
    }
}

} // namespace

std::expected< PartialsSetup, std::vector< Error > > partials_setup(
    const dynamics::UniverseDescription& universe, const dynamics::TrajectoryDescription& trajectory,
    std::span< const std::string > to )
{
    const Known known{ .points = control_points( trajectory ),
                       .paths = dynamics::value_paths( universe, trajectory ),
                       .flown = flown_dynamics( universe, trajectory ) };
    PartialsSetup out;
    std::vector< std::string > paths;
    std::vector< Error > errors;
    for ( std::size_t i = 0; i < to.size(); ++i )
    {
        auto names = resolved( to[i], known, out, paths );
        if ( !names )
        {
            errors.push_back( error( std::format( "to[{}]", i ), std::move( names.error() ) ) );
            continue;
        }
        const auto same = [&]( const std::vector< std::string >& o ) { return o == *names; };
        if ( const auto first = std::ranges::find_if( out.names, same ); first != out.names.end() )
        {
            errors.push_back( error(
                std::format( "to[{}]", i ),
                std::format( "asked twice (to[{}] is the same)", first - out.names.begin() ) ) );
        }
        out.names.push_back( std::move( *names ) );
    }
    if ( !errors.empty() )
    {
        return std::unexpected{ std::move( errors ) };
    }
    auto free = dynamics::freed( universe, trajectory, paths );
    if ( !free )
    {
        return std::unexpected{ std::move( free.error() ) };
    }
    out.universe = std::move( free->universe );
    out.trajectory = std::move( free->trajectory );
    return out;
}

std::vector< Error > as_asked( const PartialsSetup& setup, std::vector< Error > errors )
{
    const auto asked = [&]( const std::string& first ) -> std::optional< std::size_t >
    {
        for ( std::size_t j = 0; j < setup.names.size(); ++j )
        {
            if ( !setup.names[j].empty() && setup.names[j].front() == first )
            {
                return j;
            }
        }
        return std::nullopt;
    };
    for ( Error& e : errors )
    {
        std::optional< std::size_t > j;
        for ( std::size_t i = 0; i < setup.columns.states.size() && !j; ++i )
        {
            if ( e.path == std::format( "columns.states[{}]", i ) )
            {
                j = asked( setup.columns.states[i] + ".x" );
            }
        }
        for ( std::size_t i = 0; i < setup.columns.parameters.size() && !j; ++i )
        {
            if ( e.path == std::format( "columns.parameters[{}]", i ) )
            {
                const dynamics::ParameterColumn& p = setup.columns.parameters[i];
                j = asked( std::format( "{}.{}", p.dynamics, p.name ) );
            }
        }
        if ( j )
        {
            e.path = std::format( "to[{}]", *j );
        }
    }
    return errors;
}

std::expected< EpochPlaces, std::vector< Error > > epoch_places(
    const dynamics::TrajectoryDescription& trajectory, const dynamics::TrajectoryFlight& flight,
    std::span< const Tdb > epochs )
{
    const dynamics::Timeline timeline = dynamics::timeline_of( trajectory );
    if ( timeline.size() != flight.arcs.size() || flight.arcs.empty() )
    {
        return std::unexpected{ std::vector{ error(
            "", std::format( "the flight has {} arcs, the trajectory {}", flight.arcs.size(), timeline.size() ) ) } };
    }
    EpochPlaces out;
    std::vector< std::optional< std::size_t > > entry( timeline.size() );
    std::vector< Error > errors;
    for ( std::size_t j = 0; j < epochs.size(); ++j )
    {
        const auto place = flight_place( flight, epochs[j] );
        if ( !place )
        {
            errors.push_back( error(
                std::format( "epochs[{}]", j ), std::format(
                                                    "{} is outside the flight ({} to {})", epochs[j],
                                                    flight.arcs.front().start.epoch, flight.arcs.back().end.epoch ) ) );
            continue;
        }
        std::optional< std::size_t >& at = entry[place->arc];
        if ( !at )
        {
            at = out.places.size();
            out.places.push_back( dynamics::ArcPlaces{ .arc = timeline[place->arc].name, .shares = {}, .epochs = {} } );
        }
        std::vector< Tdb >& held = out.places[at.value_or( 0 )].epochs;
        out.at.emplace_back( place->arc, held.size() );
        held.push_back( place->epoch );
    }
    if ( !errors.empty() )
    {
        return std::unexpected{ std::move( errors ) };
    }
    return out;
}

std::expected< PartialRows, std::vector< Error > > partial_rows(
    const PartialsSetup& setup, const dynamics::TrajectoryFlight& flight, std::span< const std::string > of,
    const std::shared_ptr< dynamics::FlightModels >& models )
{
    const auto asked = columns_of( setup, flight );
    if ( !asked )
    {
        return std::unexpected{ asked.error() };
    }
    PartialRows out;
    std::vector< std::pair< std::string, std::string > > lines;
    std::vector< Error > errors;
    for ( std::size_t i = 0; i < of.size(); ++i )
    {
        if ( of[i].contains( '@' ) )
        {
            lines.emplace_back( std::format( "f{}", i + 1 ), of[i] );
            out.counts.push_back( 1 );
            continue;
        }
        const auto point = named_point( setup.universe, setup.trajectory, of[i] );
        if ( !point )
        {
            errors.push_back( error(
                std::format( "of[{}]", i ),
                std::format(
                    "no point of the trajectory (a control point's name, ARC.start, ARC.end) and no function at "
                    "one (FUNCTION @ POINT){}",
                    config::did_you_mean( of[i], point_names( setup.trajectory ) ) ) ) );
            continue;
        }
        for ( const std::string_view component : components )
        {
            lines.emplace_back(
                std::format( "f{}{}", i + 1, component ),
                std::format( "{}.{}(icrf) @ {}", point->centre, component, point->point ) );
        }
        out.counts.push_back( components.size() );
    }
    if ( !errors.empty() )
    {
        return std::unexpected{ std::move( errors ) };
    }
    const auto rows = point_rows( lines, setup.universe, setup.trajectory, flight, models );
    if ( !rows )
    {
        return std::unexpected{ as_items( rows.error() ) };
    }
    out.partials =
        Partials::Zero( static_cast< Eigen::Index >( rows->size() ), static_cast< Eigen::Index >( asked->size() ) );
    for ( std::size_t r = 0; r < rows->size(); ++r )
    {
        const ProblemRow& row = ( *rows )[r];
        fill(
            out.partials, static_cast< Eigen::Index >( r ), *asked, row.columns,
            [&]( std::size_t c ) { return row.partials[c]; } );
    }
    return out;
}

std::expected< PartialRows, std::vector< Error > > epoch_rows(
    const PartialsSetup& setup, const dynamics::TrajectoryFlight& flight, const EpochPlaces& places )
{
    const auto asked = columns_of( setup, flight );
    if ( !asked )
    {
        return std::unexpected{ asked.error() };
    }
    PartialRows out;
    out.counts.assign( places.at.size(), components.size() );
    out.partials = Partials::Zero(
        static_cast< Eigen::Index >( components.size() * places.at.size() ),
        static_cast< Eigen::Index >( asked->size() ) );
    for ( std::size_t j = 0; j < places.at.size(); ++j )
    {
        const auto& [k, m] = places.at[j];
        if ( k >= flight.arcs.size() || m >= flight.arcs[k].place_partials.size() )
        {
            return std::unexpected{ std::vector{ error(
                std::format( "epochs[{}]", j ),
                "the flight has no partials at this place: a flight with partials and the places' "
                "(FlightSettings::places)" ) } };
        }
        const dynamics::EndPartials& p = flight.arcs[k].place_partials[m];
        for ( std::size_t i = 0; i < components.size(); ++i )
        {
            const auto row = static_cast< Eigen::Index >( i );
            fill(
                out.partials, static_cast< Eigen::Index >( components.size() * j + i ), *asked, p.columns,
                [&]( std::size_t c ) { return p.rows( row, static_cast< Eigen::Index >( c ) ); } );
        }
    }
    return out;
}

} // namespace lunorbit::problem
