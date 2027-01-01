// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Problem descriptions (`kind: problem`; ADR-0032; spec 0032 sections 1.3, 7.2, 7.4 and 7.5), tier H: an objective, the
// constraints on functions at a trajectory's points (or over its arcs), the matching of its meetings and the solver's
// settings; the catalogue of the point functions; the checks against the trajectory and the universe. The problem
// holds no unknowns: they are the free values where they are written (ADR-0032 decision 4). The field tables and the
// lines are `problem_config.hpp`'s.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <format>
#include <iterator>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

#include "lunorbit/dynamics/host/arc_plan.hpp"
#include "lunorbit/dynamics/host/point_function.hpp"
#include "lunorbit/dynamics/host/trajectory_description.hpp"
#include "lunorbit/dynamics/host/universe.hpp"
#include "lunorbit/host/config/names.hpp"
#include "lunorbit/host/config/units.hpp"
#include "lunorbit/host/error.hpp"

namespace lunorbit::problem
{

// The catalogue of the point functions is the dynamics' (section 10.5): the arcs' events read it too.
using dynamics::FunctionTraits;
using dynamics::PointFunction;
using dynamics::traits;

// An arc's point (spec 0032 section 12.2): where its propagation starts or where it stops; for an arc flown backward
// its start is its later boundary. Or a control point's own state, the point its name alone (section 12.6).
enum class ArcEnd : std::uint8_t
{
    Start,
    End,
    State,
};

enum class Goal : std::uint8_t
{
    Minimise,
    Maximise,
};

// The elements in which a meeting's two sides are matched (section 7.2).
enum class MatchElements : std::uint8_t
{
    Cartesian,
    Equinoctial,
};

// LUNOPT's quasi-Newton updates (spec 0030, "The updates measured").
enum class QuasiNewton : std::uint8_t
{
    LimitedBfgs,
    DampedBfgs,
    SymmetricRankOne,
};

// NOLINTBEGIN(readability-redundant-member-init)

// A point of a trajectory: where an arc's propagation starts or stops (`raise.end`, section 12.2).
struct ArcPoint
{
    config::Ref< dynamics::TimelineEntry > arc{};
    ArcEnd end{ ArcEnd::End };
};

// A constraint (section 1.3): a function at a point or over an arc within its relation, its values in the function's
// unit (section 7.5).
struct ConstraintDescription
{
    std::string name{};
    PointFunction function{ PointFunction::SemiMajorAxis };
    std::optional< config::Ref< dynamics::UniverseBody > > body{};
    std::optional< config::Ref< dynamics::UniverseStation > > station{};
    std::optional< config::Ref< dynamics::UniverseAxes > > axes{};
    bool mean{ false };
    std::optional< double > equal{};
    std::optional< double > min{};
    std::optional< double > max{};
    std::optional< ArcPoint > at{};
    std::optional< ArcPoint > since{}; // with `at`: the function's change from there (section 12.7)
    std::optional< config::Ref< dynamics::TimelineEntry > > over{};
    std::optional< double > tolerance{}; // none: the function's default
    std::optional< double > places{};    // over an arc (section 7.6): per revolution, at least 1; none: 8
};

// The objective (section 1.3): a function at a point, minimised or maximised.
struct ObjectiveDescription
{
    Goal goal{ Goal::Minimise };
    PointFunction function{ PointFunction::Mass };
    std::optional< config::Ref< dynamics::UniverseBody > > body{};
    std::optional< config::Ref< dynamics::UniverseStation > > station{};
    std::optional< config::Ref< dynamics::UniverseAxes > > axes{};
    bool mean{ false };
    std::optional< ArcPoint > at{};  // none: delta_v's sum over the impulses (spec 0036 section 4)
    std::optional< double > scale{}; // none: the solver's objective_scale
};

// The tolerances of the rows that hold a meeting's sides together (section 7.2); in `matches`, at one meeting.
struct MatchingDescription
{
    std::optional< config::Ref< dynamics::TimelineEntry > >
        at{}; // `matches` only: the meeting's match or control point
    MatchElements elements{ MatchElements::Cartesian };
    std::optional< double > position{};  // km, Cartesian
    std::optional< double > velocity{};  // km/s, Cartesian
    std::optional< double > tolerance{}; // equinoctial: p's row relative, f, g, h, k, and L [rad]
    double mass{ 1e-3 };                 // kg
    double epoch{ 1e-3 };                // s
};

// LUNOPT's settings (section 7.5).
struct SolverDescription
{
    std::int32_t max_iterations{ 200 };
    std::optional< double > max_seconds{};
    double optimality{ 1e-6 };
    double step_tolerance{ 1e-9 };
    double objective_scale{ 0.0 }; // 0: the objective at the start
    bool fallback{ true };
    QuasiNewton update{ QuasiNewton::LimitedBfgs };
    std::int32_t memory{ 6 };
    std::int32_t threads{ 0 };      // 0: the machine's
    std::int32_t place_rounds{ 2 }; // section 7.6: the rounds of places added where an `over` constraint dips between
    bool feasible_first{ false };   // section 7.5: the constraints met without the objective first, then optimised
    // Spec 0041 (5): a thrust arc's free end where its engine is off moved on before the first round, into the next
    // stretch with the engine on, this share of the stretch past its start; 0: the start as written.
    double arrival_margin{ 0.0 };
};

struct ProblemDescription
{
    std::string name{};
    std::optional< ObjectiveDescription > objective{}; // none: a feasible trajectory
    std::vector< ConstraintDescription > constraints{};
    std::optional< MatchingDescription > matching{};
    std::vector< MatchingDescription > matches{};
    SolverDescription solver{};
};

// NOLINTEND(readability-redundant-member-init)

namespace detail::problem_impl
{

inline constexpr std::string_view component = "problem.document";

[[nodiscard]] inline Error error( std::string path, std::string message )
{
    return Error{ .component = std::string{ component }, .message = std::move( message ), .path = std::move( path ) };
}

// The index of the arc named `name` (the timeline's flight and impulse entries, section 12.1); none where the
// trajectory has no such arc.
[[nodiscard]] inline std::optional< std::size_t > arc_index(
    const dynamics::TrajectoryDescription& t, std::string_view name )
{
    const dynamics::Timeline timeline = dynamics::timeline_of( t );
    for ( std::size_t k = 0; k < timeline.size(); ++k )
    {
        if ( timeline[k].name == name )
        {
            return k;
        }
    }
    return std::nullopt;
}

// The boundary of the control point or match named `name` (section 12.1); none where the timeline has none so named.
[[nodiscard]] inline std::optional< std::size_t > boundary_index(
    const dynamics::TrajectoryDescription& t, std::string_view name )
{
    const dynamics::Timeline timeline = dynamics::timeline_of( t );
    for ( std::size_t b = 0; b < timeline.boundaries.size(); ++b )
    {
        if ( timeline.boundaries[b] != nullptr && timeline.boundaries[b]->name == name )
        {
            return b;
        }
    }
    return std::nullopt;
}

// A function's body, station, axes and mean against the catalogue (the dynamics' `check_function`, section 10.5),
// and a mean's body the centre of the dynamics of the point's arc `k` (section 9.4; none where it is unknown).
inline void check_function(
    PointFunction f, const std::optional< config::Ref< dynamics::UniverseBody > >& body,
    const std::optional< config::Ref< dynamics::UniverseStation > >& station,
    const std::optional< config::Ref< dynamics::UniverseAxes > >& axes, bool mean,
    const dynamics::TrajectoryDescription& t, std::optional< std::size_t > k,
    const dynamics::UniverseDescription& universe, const std::string& path, std::vector< Error >& out )
{
    namespace tr = dynamics::detail::trajectory_impl;
    std::optional< std::string_view > centre;
    if ( const auto* by = k && mean ? tr::flight_dynamics( dynamics::timeline_of( t ), *k ) : nullptr )
    {
        if ( const dynamics::UniverseDynamics* d = tr::named( universe.dynamics, by->name ) )
        {
            centre = d->center.name;
        }
    }
    tr::check_function( f, body, station, axes, mean, centre, universe, path, component, out );
    // Spec 0036 section 4: an impulse's Δv at an impulse arc's point.
    const dynamics::Timeline timeline = dynamics::timeline_of( t );
    if ( f == PointFunction::DeltaV && k && !timeline[*k].impulse() )
    {
        out.push_back( error(
            path, std::format(
                      "delta_v is an impulse's: {} is an arc in flight (an impulse arc has 'type: impulse')",
                      timeline[*k].name ) ) );
    }
}

// "no Arc named 'rase' (defined: coast, raise); did you mean 'raise'?"
[[nodiscard]] inline std::optional< std::size_t > check_arc(
    const config::Ref< dynamics::TimelineEntry >& arc, const dynamics::TrajectoryDescription& t,
    const std::string& path, std::vector< Error >& out )
{
    const auto k = arc_index( t, arc.name );
    if ( k )
    {
        return k;
    }
    const auto entry = std::ranges::find( t.timeline, arc.name, &dynamics::TimelineEntry::name );
    if ( entry != t.timeline.end() )
    {
        out.push_back( error(
            path,
            std::format(
                "{} is a {}, not an arc: {} (section 12.2)", arc.name, entry->control() ? "control point" : "match",
                entry->control() ? "its state is the point '" + arc.name + "'"
                                 : "a point is an arc's start or end" ) ) );
        return k;
    }
    std::vector< dynamics::TimelineEntry > arcs;
    for ( const dynamics::TimelineEntry* a : dynamics::timeline_of( t ).arcs )
    {
        arcs.push_back( *a );
    }
    out.push_back( error( path, dynamics::detail::trajectory_impl::unknown( "Arc", arc.name, arcs ) ) );
    return k;
}

// A control point's state on a flight (section 12.6): the arc whose propagation starts there, at its start; or, where
// none does (a trajectory's last control point that a flight reaches), the later side of the meeting at its boundary,
// in the last arc's dynamics.
struct ControlPlace
{
    std::size_t arc{ 0 };
    std::optional< std::size_t > meeting; // its boundary
};

[[nodiscard]] inline std::optional< ControlPlace > control_place(
    const dynamics::TrajectoryDescription& t, std::string_view name )
{
    const auto b = boundary_index( t, name );
    const auto plan = dynamics::arc_plan( t );
    if ( !b || dynamics::timeline_of( t ).control( *b ) == nullptr || !plan )
    {
        return std::nullopt;
    }
    const auto chain = std::ranges::find_if(
        plan->chains, [&]( const dynamics::ArcChain& c ) { return c.state == *b && !c.arcs.empty(); } );
    if ( chain != plan->chains.end() )
    {
        return ControlPlace{ .arc = chain->arcs.front(), .meeting = std::nullopt };
    }
    return *b > 0 ? std::optional{ ControlPlace{ .arc = *b - 1, .meeting = b } } : std::nullopt;
}

// A function's point's arc, or the errors of its names: an arc's start or end, or a control point's state, where there
// is no impulse for delta_v.
[[nodiscard]] inline std::optional< std::size_t > check_point(
    PointFunction f, const ArcPoint& at, const dynamics::TrajectoryDescription& t, const std::string& path,
    std::vector< Error >& out )
{
    if ( at.end != ArcEnd::State )
    {
        return check_arc( at.arc, t, path, out );
    }
    const std::string& name = at.arc.name;
    if ( const auto b = boundary_index( t, name ); b && dynamics::timeline_of( t ).control( *b ) != nullptr )
    {
        if ( f == PointFunction::DeltaV )
        {
            out.push_back(
                error( path, std::format( "delta_v is an impulse's: {} is a control point (@ IMPULSE.end)", name ) ) );
            return std::nullopt;
        }
        const auto place = control_place( t, name ); // none: the trajectory's own errors say why
        return place ? std::optional{ place->arc } : std::nullopt;
    }
    if ( arc_index( t, name ) )
    {
        out.push_back(
            error( path, std::format( "{0} is an arc: its points are {0}.start and {0}.end (section 12.2)", name ) ) );
    }
    else if ( boundary_index( t, name ) )
    {
        out.push_back( error(
            path,
            std::format(
                "{} is a match, where two arcs meet: name one's point, ARC.start or ARC.end (section 12.2)", name ) ) );
    }
    else
    {
        std::vector< dynamics::TimelineEntry > controls;
        std::ranges::copy_if( t.timeline, std::back_inserter( controls ), &dynamics::TimelineEntry::control );
        out.push_back( error( path, dynamics::detail::trajectory_impl::unknown( "control point", name, controls ) ) );
    }
    return std::nullopt;
}

// A constraint over an arc (section 7.6): an arc in flight, a function of the orbit.
[[nodiscard]] inline std::optional< std::size_t > check_over(
    const ConstraintDescription& c, const dynamics::TrajectoryDescription& t, const std::string& path,
    std::vector< Error >& out )
{
    const config::Ref< dynamics::TimelineEntry > over = c.over.value_or( config::Ref< dynamics::TimelineEntry >{} );
    const auto k = check_arc( over, t, path + ".over", out );
    if ( k && dynamics::timeline_of( t )[*k].impulse() )
    {
        out.push_back( error(
            path + ".over",
            std::format( "{} is an impulse, an instant: use @ {}.start or .end", over.name, over.name ) ) );
    }
    if ( c.function == PointFunction::DeltaV )
    {
        out.push_back( error( path + ".over", "delta_v is an impulse's, an instant: use @ ARC.start or .end" ) );
        return std::nullopt;
    }
    if ( !traits( c.function ).body && !traits( c.function ).station )
    {
        out.push_back(
            error( path + ".over", "the mass and the epoch are monotonic along an arc: state them at its ends" ) );
    }
    return k;
}

// A constraint's places (section 7.6): over an arc only, at least 1 a revolution.
inline void check_places( const ConstraintDescription& c, const std::string& path, std::vector< Error >& out )
{
    if ( c.places && !c.over )
    {
        out.push_back( error( path + ".places", "places are an arc's: a constraint over an arc has them" ) );
    }
    else if ( c.places && ( !std::isfinite( *c.places ) || *c.places < 1.0 ) )
    {
        out.push_back( error( path + ".places", "the places per revolution are at least 1" ) );
    }
}

// A change's earlier point (section 12.7): with `at` alone, of a function that a state has at either; the mean's body
// the centre of its own arc's dynamics too, where the point's own check found no error.
inline void check_since(
    const ConstraintDescription& c, const ArcPoint& since, const dynamics::TrajectoryDescription& t,
    const dynamics::UniverseDescription& universe, const std::string& path, std::vector< Error >& out )
{
    if ( !c.at )
    {
        out.push_back( error( path + ".since", "a change is between two points: 'since' goes with 'at'" ) );
        return;
    }
    if ( c.function == PointFunction::DeltaV )
    {
        out.push_back( error( path + ".since", "delta_v is an impulse's, a change already: it takes no 'since'" ) );
        return;
    }
    const std::size_t before = out.size();
    const auto k = check_point( c.function, since, t, path + ".since", out );
    if ( c.mean && out.size() == before )
    {
        check_function( c.function, c.body, c.station, c.axes, c.mean, t, k, universe, path + ".since", out );
    }
}

inline void check_constraint(
    const ConstraintDescription& c, const dynamics::TrajectoryDescription& t,
    const dynamics::UniverseDescription& universe, std::vector< Error >& out )
{
    const std::string path = std::format( "constraints.{}", c.name );
    std::optional< std::size_t > k;
    if ( c.at.has_value() == c.over.has_value() )
    {
        out.push_back( error(
            path, c.at ? "both 'at' and 'over': a constraint holds at a point or over an arc"
                       : "neither 'at' nor 'over': a constraint holds at a point (@ ARC.end) or over an arc" ) );
    }
    else if ( const auto& at = c.at )
    {
        k = check_point( c.function, *at, t, path + ".at", out );
    }
    else if ( c.over )
    {
        k = check_over( c, t, path, out );
    }
    check_places( c, path, out );
    check_function( c.function, c.body, c.station, c.axes, c.mean, t, k, universe, path, out );
    if ( const auto& since = c.since )
    {
        check_since( c, *since, t, universe, path, out );
    }
    if ( c.equal && ( c.min || c.max ) )
    {
        out.push_back( error( path, "both a value and bounds: a constraint is '=' or within its bounds" ) );
    }
    else if ( !c.equal && !c.min && !c.max )
    {
        out.push_back( error( path, "no relation: '=', '<=', '>=' or 'in ( MIN, MAX )'" ) );
    }
    else if ( c.min && c.max && *c.min > *c.max )
    {
        out.push_back( error( path, "its minimum is above its maximum" ) );
    }
    const auto finite = [&]( const std::optional< double >& v, std::string_view key )
    {
        if ( v && !std::isfinite( *v ) )
        {
            out.push_back(
                error( std::format( "{}.{}", path, key ), "a value is a finite number (leave a bound out for none)" ) );
        }
    };
    finite( c.equal, "equal" );
    finite( c.min, "min" );
    finite( c.max, "max" );
    if ( c.tolerance && !( *c.tolerance > 0.0 ) )
    {
        out.push_back( error( path + ".tolerance", "a tolerance is above 0" ) );
    }
}

// A matching's keys for its elements (section 7.2); `entry`: an entry of `matches`, which names its meeting.
inline void check_matching(
    const MatchingDescription& m, const std::string& path, bool entry, std::vector< Error >& out )
{
    if ( !entry && m.at )
    {
        out.push_back( error( path + ".at", "'at' names a meeting in an entry of 'matches' only" ) );
    }
    if ( entry && !m.at )
    {
        out.push_back( error( path, "an entry of 'matches' names its meeting: at: MATCH (or the control point)" ) );
    }
    const auto positive = [&]( const std::optional< double >& v, std::string_view key )
    {
        if ( v && !( *v > 0.0 ) )
        {
            out.push_back( error( std::format( "{}.{}", path, key ), "a tolerance is above 0" ) );
        }
    };
    if ( m.elements == MatchElements::Cartesian )
    {
        if ( !m.position || !m.velocity )
        {
            out.push_back( error( path, "Cartesian elements' tolerances: give 'position' and 'velocity'" ) );
        }
        if ( m.tolerance )
        {
            out.push_back( error(
                path + ".tolerance", "'tolerance' is the equinoctial elements'; Cartesian ones "
                                     "take 'position' and 'velocity'" ) );
        }
    }
    else
    {
        if ( !m.tolerance )
        {
            out.push_back( error( path, "the equinoctial elements' tolerance: give 'tolerance'" ) );
        }
        if ( m.position || m.velocity )
        {
            out.push_back( error(
                path, "'position' and 'velocity' are the Cartesian elements'; equinoctial ones take 'tolerance'" ) );
        }
    }
    positive( m.position, "position" );
    positive( m.velocity, "velocity" );
    positive( m.tolerance, "tolerance" );
    positive( std::optional< double >{ m.mass }, "mass" );
    positive( std::optional< double >{ m.epoch }, "epoch" );
}

// The matching against the trajectory's meetings: `matching` where it has one, each entry of `matches` at one.
inline void check_meetings(
    const ProblemDescription& p, const dynamics::TrajectoryDescription& t, std::vector< Error >& out )
{
    if ( const auto& m = p.matching )
    {
        check_matching( *m, "matching", false, out );
    }
    const auto plan = dynamics::arc_plan( t );
    if ( !plan )
    {
        return; // the trajectory's own errors, check_trajectory's
    }
    if ( !plan->meetings.empty() && !p.matching )
    {
        const dynamics::TimelineEntry* at = dynamics::timeline_of( t ).boundaries[plan->meetings.front().boundary];
        out.push_back( error(
            "matching", std::format(
                            "the trajectory has meetings (the first at {}): give the matching's tolerances",
                            at != nullptr ? at->name : std::string{ "?" } ) ) );
    }
    for ( std::size_t i = 0; i < p.matches.size(); ++i )
    {
        const MatchingDescription& m = p.matches[i];
        const std::string path = std::format( "matches[{}]", i );
        check_matching( m, path, true, out );
        if ( !m.at )
        {
            continue;
        }
        const auto b = boundary_index( t, m.at->name );
        if ( !b )
        {
            out.push_back( error(
                path + ".at",
                std::format(
                    "no match or control point named '{}': a meeting is at one (section 12.2)", m.at->name ) ) );
            continue;
        }
        if ( std::ranges::find( plan->meetings, *b, &dynamics::Meeting::boundary ) == plan->meetings.end() )
        {
            out.push_back( error( path + ".at", "no meeting there: a match or a state that a flight reaches" ) );
        }
    }
}

} // namespace detail::problem_impl

// The checks of a problem against its trajectory and universe (spec 0032 section 7.5), every error at its address
// (`constraints.target.body`; `load_problem` locates them in the file): each constraint's place (an arc's point, or an
// arc in flight), its function's body, axes and mean against the catalogue (section 7.4; the body the centre of the
// point's dynamics), one relation, a tolerance above 0; the objective's function and point; `matching` where the
// trajectory has meetings, its keys those of its elements, each `matches` entry at a meeting. Empty: none.
[[nodiscard]] std::vector< Error > check_problem(
    const ProblemDescription& p, const dynamics::TrajectoryDescription& t,
    const dynamics::UniverseDescription& universe );

} // namespace lunorbit::problem
