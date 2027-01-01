// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Problem documents (`kind: problem`; ADR-0032; spec 0032 sections 1.3, 7.2, 7.4 and 7.5), tier H: the field tables of
// the problem's types, from which its reader, writer and JSON Schema come, and the one-line forms of a point
// (`raise.end`), a constraint (`Earth.semi_major_axis = 7578 km @ raise.end | 100 m`) and the objective (`maximise
// mass @ raise.end`). A problem is read with its trajectory and universe, whose names its references resolve to.
#include <array>
#include <cmath>
#include <cstddef>
#include <expected>
#include <filesystem>
#include <format>
#include <limits>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>
#include <vector>

#include "lunorbit/dynamics/host/point_function.hpp"
#include "lunorbit/dynamics/host/trajectory_config.hpp"
#include "lunorbit/dynamics/host/trajectory_description.hpp"
#include "lunorbit/dynamics/host/universe.hpp"
#include "lunorbit/host/config/adjustable.hpp"
#include "lunorbit/host/config/codec.hpp"
#include "lunorbit/host/config/describe.hpp"
#include "lunorbit/host/config/emit.hpp"
#include "lunorbit/host/config/line.hpp"
#include "lunorbit/host/config/names.hpp"
#include "lunorbit/host/config/node.hpp"
#include "lunorbit/host/config/scalars.hpp"
#include "lunorbit/host/config/schema.hpp"
#include "lunorbit/host/config/suggest.hpp"
#include "lunorbit/host/config/units.hpp"
#include "lunorbit/host/config/yaml.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/problem/host/scenario_problem.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/config.hpp"

namespace lunorbit::problem
{

// NOLINTBEGIN(readability-redundant-member-init)

// The long form of a point: the arc and which of its ends.
struct ArcPointForm
{
    config::Ref< dynamics::TimelineEntry > arc{};
    ArcEnd point{ ArcEnd::End };
};

// The long form of a constraint: its values as written, read in its function's unit.
struct ConstraintForm
{
    PointFunction function{ PointFunction::SemiMajorAxis };
    std::optional< config::Ref< dynamics::UniverseBody > > body{};
    std::optional< config::Ref< dynamics::UniverseStation > > station{};
    std::optional< config::Ref< dynamics::UniverseAxes > > axes{};
    std::optional< bool > mean{};
    std::optional< config::LineText > equal{};
    std::optional< config::LineText > min{};
    std::optional< config::LineText > max{};
    std::optional< ArcPoint > at{};
    std::optional< ArcPoint > since{};
    std::optional< config::Ref< dynamics::TimelineEntry > > over{};
    std::optional< config::LineText > tolerance{};
    std::optional< double > places{};
};

// The long form of the objective: its scale as written, in its function's unit.
struct ObjectiveForm
{
    Goal goal{ Goal::Minimise };
    PointFunction function{ PointFunction::Mass };
    std::optional< config::Ref< dynamics::UniverseBody > > body{};
    std::optional< config::Ref< dynamics::UniverseStation > > station{};
    std::optional< config::Ref< dynamics::UniverseAxes > > axes{};
    std::optional< bool > mean{};
    std::optional< ArcPoint > at{};
    std::optional< config::LineText > scale{};
};

// NOLINTEND(readability-redundant-member-init)

} // namespace lunorbit::problem

template<>
struct lunorbit::config::Choices< lunorbit::problem::ArcEnd >
{
    static constexpr std::array names{
        Choice< lunorbit::problem::ArcEnd >{
            .value = lunorbit::problem::ArcEnd::Start,
            .name = "start",
            .doc = "Where the arc's propagation starts (its later boundary when it flies backward)." },
        Choice< lunorbit::problem::ArcEnd >{
            .value = lunorbit::problem::ArcEnd::End,
            .name = "end",
            .doc = "Where the arc's propagation stops (its earlier boundary when it flies backward)." },
        Choice< lunorbit::problem::ArcEnd >{
            .value = lunorbit::problem::ArcEnd::State,
            .name = "state",
            .doc = "A control point's state, the control point in the arc's place; in a line its name alone." },
    };
};

template<>
struct lunorbit::config::Choices< lunorbit::problem::Goal >
{
    static constexpr std::array names{
        Choice< lunorbit::problem::Goal >{ .value = lunorbit::problem::Goal::Minimise,
                                           .name = "minimise",
                                           .doc = "The function as small as it can be." },
        Choice< lunorbit::problem::Goal >{ .value = lunorbit::problem::Goal::Maximise,
                                           .name = "maximise",
                                           .doc = "The function as large as it can be." },
    };
};

template<>
struct lunorbit::config::Choices< lunorbit::problem::MatchElements >
{
    static constexpr std::array names{
        Choice< lunorbit::problem::MatchElements >{ .value = lunorbit::problem::MatchElements::Cartesian,
                                                    .name = "cartesian",
                                                    .doc = "The position and the velocity; tolerances 'position', "
                                                           "'velocity'." },
        Choice< lunorbit::problem::MatchElements >{
            .value = lunorbit::problem::MatchElements::Equinoctial,
            .name = "equinoctial",
            .doc = "The modified equinoctial elements (p relative to the larger, f, g, h, k, L across the wrap); one "
                   "'tolerance'." },
    };
};

template<>
struct lunorbit::config::Choices< lunorbit::problem::QuasiNewton >
{
    static constexpr std::array names{
        Choice< lunorbit::problem::QuasiNewton >{ .value = lunorbit::problem::QuasiNewton::LimitedBfgs,
                                                  .name = "limited_bfgs",
                                                  .doc = "The limited-memory BFGS update of 'memory' pairs." },
        Choice< lunorbit::problem::QuasiNewton >{ .value = lunorbit::problem::QuasiNewton::DampedBfgs,
                                                  .name = "damped_bfgs",
                                                  .doc = "Powell's damped BFGS." },
        Choice< lunorbit::problem::QuasiNewton >{ .value = lunorbit::problem::QuasiNewton::SymmetricRankOne,
                                                  .name = "symmetric_rank_one",
                                                  .doc = "The symmetric rank-one update." },
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::problem::ArcPointForm >
{
    using T = lunorbit::problem::ArcPointForm;
    static constexpr std::string_view name = "ArcPoint";
    static constexpr std::string_view doc = "A point of the trajectory: an arc's start or end, or a control point.";
    static constexpr auto fields = std::tuple{
        field( "arc", &T::arc, "An arc of the trajectory; or a control point, with the point 'state'." ),
        field( "point", &T::point, "Its start, its end or, a control point's, its state." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::problem::ConstraintForm >
{
    using T = lunorbit::problem::ConstraintForm;
    static constexpr std::string_view name = "ConstraintForm";
    static constexpr std::string_view doc =
        "A constraint: a function at a point or over an arc within its relation (spec 0032 sections 1.3, 7.4).";
    static constexpr auto fields = std::tuple{
        field( "function", &T::function, "The function (spec 0032 sections 7.4 and 9.2)." ),
        field( "body", &T::body, "The orbit's body, one of the universe's; a function of a state's orbit only." ),
        field( "station", &T::station, "The station, one of the universe's; a station's look only (section 9.3)." ),
        field(
            "axes", &T::axes,
            "The axes of a function that needs them: icrf, or the universe's named axes (the place: its body's "
            "body-fixed ones)." ),
        field( "mean", &T::mean, "The elements' mean in place of the osculating ones; none: false." ),
        field( "equal", &T::equal, "The value it equals, in the function's unit (an epoch for 'epoch')." ),
        field( "min", &T::min, "Its lower bound, in the function's unit." ),
        field( "max", &T::max, "Its upper bound, in the function's unit." ),
        field( "at", &T::at, "The point at which it holds: ARC.start, ARC.end or a control point's name." ),
        field(
            "since", &T::since,
            "With 'at': the function's change from this point to that one is what the relation holds, an epoch's a "
            "duration (section 12.7)." ),
        field( "over", &T::over, "The arc in flight over which it holds." ),
        field( "tolerance", &T::tolerance, "Its tolerance, in the function's unit (a duration for 'epoch')." ),
        field( "places", &T::places, "Over an arc: its places per revolution (section 7.6); none: 8." ).at_least( 1.0 ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::problem::ConstraintDescription >
{
    using T = lunorbit::problem::ConstraintDescription;
    static constexpr std::string_view name = "Constraint";
    static constexpr std::string_view key = "name";
    static constexpr std::string_view doc =
        "A constraint: a function at a point or over an arc within its relation, its values in the function's unit "
        "(spec 0032 sections 1.3, 7.4, 7.5).";
    static constexpr auto fields = std::tuple{
        field( "name", &T::name, "Its name, its key in the problem's constraints." ),
        field( "function", &T::function, "The function." ),
        field( "body", &T::body, "The orbit's body." ),
        field( "station", &T::station, "The station whose look it is." ),
        field( "axes", &T::axes, "The axes of a function that needs them." ),
        field( "mean", &T::mean, "The elements' mean in place of the osculating ones." ),
        field(
            "equal", &T::equal,
            "The value it equals (an epoch's seconds from 2000-01-01T00:00:00 TDB; with 'since' a duration's)." ),
        field( "min", &T::min, "Its lower bound." ),
        field( "max", &T::max, "Its upper bound." ),
        field( "at", &T::at, "The point at which it holds." ),
        field( "since", &T::since, "The point from which the function's change to 'at' is held; none: its value." ),
        field( "over", &T::over, "The arc over which it holds." ),
        field( "tolerance", &T::tolerance, "Its tolerance; none: the function's default." ),
        field( "places", &T::places, "Over an arc: its places per revolution; none: 8." ).at_least( 1.0 ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::problem::ObjectiveForm >
{
    using T = lunorbit::problem::ObjectiveForm;
    static constexpr std::string_view name = "Objective";
    static constexpr std::string_view doc = "The objective: a function at a point, minimised or maximised.";
    static constexpr auto fields = std::tuple{
        field( "goal", &T::goal, "minimise or maximise." ),
        field( "function", &T::function, "The function (spec 0032 sections 7.4 and 9.2)." ),
        field( "body", &T::body, "The orbit's body, one of the universe's; a function of a state's orbit only." ),
        field( "station", &T::station, "The station, one of the universe's; a station's look only (section 9.3)." ),
        field(
            "axes", &T::axes,
            "The axes of a function that needs them: icrf, or the universe's named axes (the place: its body's "
            "body-fixed ones)." ),
        field( "mean", &T::mean, "The elements' mean in place of the osculating ones; none: false." ),
        field(
            "at", &T::at,
            "The point: ARC.start, ARC.end or a control point's name; none: delta_v's sum over the impulses." ),
        field(
            "scale", &T::scale,
            "The objective's scale, in the function's unit (a duration for 'epoch'); none: the solver's "
            "objective_scale." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::problem::MatchingDescription >
{
    using T = lunorbit::problem::MatchingDescription;
    static constexpr std::string_view name = "Matching";
    static constexpr std::string_view doc =
        "The tolerances of the rows that hold a meeting's two sides together (spec 0032 section 7.2).";
    static constexpr auto fields = std::tuple{
        field( "at", &T::at, "In 'matches' only: the meeting, its match or control point (spec 0032 section 12.2)." ),
        field( "elements", &T::elements, "The elements matched: cartesian or equinoctial." ),
        field( "position", &T::position, "Cartesian: the position's tolerance.", units::length ).above( 0.0 ),
        field( "velocity", &T::velocity, "Cartesian: the velocity's tolerance.", units::velocity ).above( 0.0 ),
        field(
            "tolerance", &T::tolerance,
            "Equinoctial: the elements' tolerance (p relative to the larger, f, g, h, k, L in rad).", units::ratio )
            .above( 0.0 ),
        field( "mass", &T::mass, "The mass's tolerance; none: 1 g.", units::mass ).optional().above( 0.0 ),
        field( "epoch", &T::epoch, "The epoch's tolerance; none: 1 ms.", units::time ).optional().above( 0.0 ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::problem::SolverDescription >
{
    using T = lunorbit::problem::SolverDescription;
    static constexpr std::string_view name = "Solver";
    static constexpr std::string_view doc = "LUNOPT's settings (spec 0032 section 7.5).";
    static constexpr auto fields = std::tuple{
        field( "max_iterations", &T::max_iterations, "The iterations' limit; none: 200." ).optional().at_least( 1.0 ),
        field( "max_seconds", &T::max_seconds, "The time limit; none: no limit.", units::time ).above( 0.0 ),
        field( "optimality", &T::optimality, "The optimality's tolerance; none: 1e-6." ).optional().above( 0.0 ),
        field( "step_tolerance", &T::step_tolerance, "The smallest step; none: 1e-9." ).optional().above( 0.0 ),
        field(
            "objective_scale", &T::objective_scale, "The objective's scale; none, or 0: the objective at the start." )
            .optional()
            .at_least( 0.0 ),
        field(
            "fallback", &T::fallback,
            "An unconverged solve whose answer meets the constraints ends feasible; none: true." )
            .optional(),
        field( "update", &T::update, "The quasi-Newton update; none: limited_bfgs." ).optional(),
        field( "memory", &T::memory, "The limited-memory BFGS's pairs; none: 6." ).optional().at_least( 1.0 ),
        field( "threads", &T::threads, "The threads; none, or 0: the machine's." ).optional().at_least( 0.0 ),
        field(
            "place_rounds", &T::place_rounds,
            "The rounds of places added where a constraint over an arc leaves its range between them (spec 0032 "
            "section 7.6); none: 2." )
            .optional()
            .at_least( 0.0 ),
        field(
            "feasible_first", &T::feasible_first,
            "The constraints met first without the objective, on limited_bfgs, then the objective from there with "
            "these settings; none: false." )
            .optional(),
        field(
            "arrival_margin", &T::arrival_margin,
            "Where a thrust arc's free end has its engine off at the start, the end moved on into the next stretch "
            "with the engine on, this share of the stretch past its start (a target of elements does not move with "
            "an end in a coast); none: 0, the start as written.",
            units::ratio )
            .optional()
            .at_least( 0.0 )
            .at_most( 0.25 ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::problem::ProblemDescription >
{
    using T = lunorbit::problem::ProblemDescription;
    static constexpr std::string_view name = "Problem";
    static constexpr std::string_view kind = "problem";
    static constexpr bool kind_required = true;
    static constexpr std::string_view doc =
        "A lunorbit problem: the objective, the constraints at a trajectory's points and over its arcs, the matching "
        "of "
        "its meetings and the solver's settings (spec 0032 section 7.5). Its unknowns are the trajectory's free "
        "values.";
    static constexpr auto fields = std::tuple{
        field( "name", &T::name, "Its name, for messages and results." ),
        field( "objective", &T::objective, "minimise or maximise a function at a point; none: a feasible trajectory." ),
        field(
            "constraints", &T::constraints,
            "The constraints by name, each its line (FUNCTION RELATION PLACE [| TOLERANCE]) or its long form." )
            .keyed()
            .optional(),
        field( "matching", &T::matching, "The matching of the trajectory's meetings; required where it has one." ),
        field( "matches", &T::matches, "The matching at one meeting each, in place of 'matching' there." ).optional(),
        field( "solver", &T::solver, "LUNOPT's settings; none: its defaults." ).optional(),
    };
};

namespace lunorbit::problem::detail::problem_config_impl
{

using config::LineCursor;
using config::LineError;
using config::LineToken;
using Tdb = time_frames::Epoch< time_frames::TimeScale::TDB >;
using ArcRef = config::Ref< dynamics::TimelineEntry >;
using BodyRef = config::Ref< dynamics::UniverseBody >;
using AxesRef = config::Ref< dynamics::UniverseAxes >;
using StationRef = config::Ref< dynamics::UniverseStation >;

inline constexpr std::string_view name_pattern = "[A-Za-z][A-Za-z0-9_-]*";

[[nodiscard]] inline std::unexpected< LineError > fail( std::size_t offset, std::string message )
{
    return std::unexpected{ LineError{ .offset = offset, .message = std::move( message ) } };
}

// A point's token: ARC.start, ARC.end or a control point's name.
[[nodiscard]] inline std::expected< ArcPoint, LineError > point( const LineToken& t )
{
    const std::size_t dot = t.text.rfind( '.' );
    if ( dot == std::string_view::npos )
    {
        auto control = config::Scalar< ArcRef >::read( t.text );
        if ( !control )
        {
            return fail(
                t.offset,
                std::format( "expected a point, ARC.start, ARC.end or a control point's name, got '{}'", t.text ) );
        }
        return ArcPoint{ .arc = std::move( *control ), .end = ArcEnd::State };
    }
    auto arc = config::Scalar< ArcRef >::read( t.text.substr( 0, dot ) );
    if ( !arc )
    {
        return fail( t.offset, "expected the arc's name: " + arc.error() );
    }
    const std::string_view which = t.text.substr( dot + 1 );
    const auto end = config::Scalar< ArcEnd >::read( which );
    if ( !end || *end == ArcEnd::State ) // a control point's state is written as its name alone
    {
        static constexpr std::array< std::string_view, 2 > names{ "start", "end" };
        return fail(
            t.offset + dot + 1,
            std::format( "unknown choice '{}' (one of: start, end){}", which, config::did_you_mean( which, names ) ) );
    }
    return ArcPoint{ .arc = std::move( *arc ), .end = *end };
}

// `@ ARC.POINT` (or `@ARC.POINT`), or `@ CONTROL`, at the cursor.
[[nodiscard]] inline std::expected< ArcPoint, LineError > at_point( LineCursor& c )
{
    if ( c.peek().size() > 1 && c.peek().front() == '@' )
    {
        const LineToken t = c.take();
        return point( LineToken{ .text = t.text.substr( 1 ), .offset = t.offset + 1 } );
    }
    if ( c.peek() != "@" )
    {
        return fail(
            c.offset(), std::format( "expected '@ ARC.start', '@ ARC.end' or '@ CONTROL', found {}", c.found() ) );
    }
    c.take();
    if ( c.done() )
    {
        return fail(
            c.offset(), "expected a point after '@', ARC.start, ARC.end or a control point's name, found the end" );
    }
    return point( c.take() );
}

[[nodiscard]] inline std::string point_text( const ArcPoint& p )
{
    if ( p.end == ArcEnd::State )
    {
        return p.arc.name;
    }
    return std::format( "{}.{}", p.arc.name, config::Scalar< ArcEnd >::write( p.end ).scalar );
}

// The unit of a function's tolerance and scale: its own, a duration for an epoch.
[[nodiscard]] constexpr config::Unit spread_unit( const FunctionTraits& ft ) noexcept
{
    return ft.epoch ? config::units::time : ft.unit;
}

// The traits of the values a constraint holds: a change's (section 12.7) are differences, an epoch's durations.
[[nodiscard]] constexpr FunctionTraits value_traits( FunctionTraits ft, bool change ) noexcept
{
    if ( change && ft.epoch )
    {
        ft.epoch = false;
        ft.unit = config::units::time;
    }
    return ft;
}

// Whether `since` is ahead in a constraint's line, which says how its values are read.
[[nodiscard]] inline bool change_ahead( LineCursor c )
{
    while ( !c.done() )
    {
        if ( c.take().text == "since" )
        {
            return true;
        }
    }
    return false;
}

[[nodiscard]] inline double seconds_of( const Tdb& e )
{
    return e.offset().to_seconds();
}

// A value's text: an epoch's in TDB, any other in the function's internal unit, or in the units written where it was
// read (spec 0032 increment 4.7).
[[nodiscard]] inline std::string value_text(
    double v, const FunctionTraits& ft, std::span< const std::string_view > written = {} )
{
    if ( ft.epoch && std::isfinite( v ) )
    {
        const auto offset = time_frames::Duration::nearest( v );
        if ( offset )
        {
            return config::Scalar< Tdb >::write( Tdb::from_offset( offset.value() ) ).scalar;
        }
    }
    config::Unit unit = ft.unit;
    unit.written = written;
    return config::format_quantity( v, unit );
}

// A spread's text (a tolerance, a scale) in its unit, or in the units written.
[[nodiscard]] inline std::string spread_value_text(
    double v, const FunctionTraits& ft, std::span< const std::string_view > written = {} )
{
    config::Unit unit = spread_unit( ft );
    unit.written = written;
    return config::format_quantity( v, unit );
}

// A value at the cursor: an epoch's words, or a quantity in the function's unit.
[[nodiscard]] inline std::expected< double, LineError > value( LineCursor& c, const FunctionTraits& ft )
{
    if ( ft.epoch )
    {
        config::detail::adjustable_impl::Part part{};
        const auto e = config::detail::epoch_adjustable_impl::epoch< time_frames::TimeScale::TDB >( c, part );
        if ( !e )
        {
            return std::unexpected{ e.error() };
        }
        return seconds_of( *e );
    }
    std::string_view text{};
    return c.quantity( ft.unit, text );
}

// A bound at the cursor; nothing before ',' or ')', or an infinite one, is none.
[[nodiscard]] inline std::expected< std::optional< double >, LineError > bound(
    LineCursor& c, const FunctionTraits& ft, double none )
{
    if ( ft.epoch )
    {
        config::detail::adjustable_impl::Part part{};
        const auto e = config::detail::epoch_adjustable_impl::bound< time_frames::TimeScale::TDB >(
            c, part, none < 0.0 ? "-inf" : "inf", none < 0.0 ? "lower" : "upper" );
        if ( !e )
        {
            return std::unexpected{ e.error() };
        }
        return *e ? std::optional< double >{ seconds_of( **e ) } : std::nullopt;
    }
    std::string_view text{};
    const auto b = c.bound( ft.unit, text, none );
    if ( !b )
    {
        return std::unexpected{ b.error() };
    }
    return std::isfinite( *b ) ? std::optional< double >{ *b } : std::nullopt;
}

// The relation at the cursor: = V, <= V, >= V or in ( MIN, MAX ).
[[nodiscard]] inline std::expected< void, LineError > relation(
    LineCursor& c, const FunctionTraits& ft, ConstraintDescription& out )
{
    if ( c.peek() == "=" )
    {
        c.take();
        auto v = value( c, ft );
        if ( !v )
        {
            return std::unexpected{ v.error() };
        }
        out.equal = *v;
        return {};
    }
    if ( c.peek() == "<" || c.peek() == ">" )
    {
        const LineToken op = c.take();
        if ( c.peek() != "=" || c.offset() != op.offset + 1 )
        {
            return fail( op.offset, std::format( "expected '{}=' (no space inside)", op.text ) );
        }
        c.take();
        auto v = value( c, ft );
        if ( !v )
        {
            return std::unexpected{ v.error() };
        }
        ( op.text == "<" ? out.max : out.min ) = *v;
        return {};
    }
    if ( c.peek() == "in" )
    {
        c.take();
        if ( auto r = c.expect( "(", "before the bounds" ); !r )
        {
            return r;
        }
        auto lower = bound( c, ft, -std::numeric_limits< double >::infinity() );
        if ( !lower )
        {
            return std::unexpected{ lower.error() };
        }
        if ( auto r = c.expect( ",", "between the bounds" ); !r )
        {
            return r;
        }
        auto upper = bound( c, ft, std::numeric_limits< double >::infinity() );
        if ( !upper )
        {
            return std::unexpected{ upper.error() };
        }
        if ( auto r = c.expect( ")", "after the bounds" ); !r )
        {
            return r;
        }
        out.min = *lower;
        out.max = *upper;
        return {};
    }
    return fail(
        c.offset(), std::format( "expected a relation, '=', '<=', '>=' or 'in (MIN, MAX)', found {}", c.found() ) );
}

// The place at the cursor: @ ARC.POINT [since POINT] or over ARC.
[[nodiscard]] inline std::expected< void, LineError > place( LineCursor& c, ConstraintDescription& out )
{
    if ( c.peek() == "over" )
    {
        c.take();
        const std::size_t at = c.offset();
        auto arc = config::Scalar< ArcRef >::read( c.done() ? std::string_view{} : c.take().text );
        if ( !arc )
        {
            return fail( at, "expected the arc's name after 'over': " + arc.error() );
        }
        out.over = std::move( *arc );
        if ( c.peek() == "since" )
        {
            return fail( c.offset(), "a change is between two points, '@ POINT since POINT', not over an arc" );
        }
        return {};
    }
    if ( c.peek().empty() || c.peek().front() != '@' )
    {
        return fail(
            c.offset(),
            std::format(
                "expected the place, '@ ARC.start', '@ ARC.end', '@ CONTROL' or 'over ARC', found {}", c.found() ) );
    }
    auto p = at_point( c );
    if ( !p )
    {
        return std::unexpected{ p.error() };
    }
    out.at = std::move( *p );
    if ( c.peek() == "since" )
    {
        c.take();
        if ( c.done() )
        {
            return fail(
                c.offset(),
                "expected a point after 'since', ARC.start, ARC.end or a control point's name, found the end" );
        }
        auto earlier = point( c.take() );
        if ( !earlier )
        {
            return std::unexpected{ earlier.error() };
        }
        out.since = std::move( *earlier );
    }
    return {};
}

// A long form's value in the function's unit (an epoch for `epoch`), or a spread (`tolerance`, `scale`) in its
// spread's unit.
[[nodiscard]] inline std::expected< std::optional< double >, config::KeyError > converted(
    const std::optional< config::LineText >& t, std::string_view key, const FunctionTraits& ft, bool spread )
{
    if ( !t )
    {
        return std::nullopt;
    }
    if ( ft.epoch && !spread )
    {
        const auto e = config::Scalar< Tdb >::read( t->text );
        if ( !e )
        {
            return std::unexpected{ config::KeyError{ .key = std::string{ key }, .message = e.error() } };
        }
        return seconds_of( *e );
    }
    const auto v = config::parse_quantity( t->text, spread ? spread_unit( ft ) : ft.unit );
    if ( !v )
    {
        return std::unexpected{ config::KeyError{ .key = std::string{ key }, .message = v.error() } };
    }
    return *v;
}

[[nodiscard]] inline std::optional< config::LineText > text_of(
    const std::optional< double >& v, const FunctionTraits& ft, std::span< const std::string_view > written = {} )
{
    return v ? std::optional{ config::LineText{ value_text( *v, ft, written ) } } : std::nullopt;
}

[[nodiscard]] inline std::optional< config::LineText > spread_text(
    const std::optional< double >& v, const FunctionTraits& ft, std::span< const std::string_view > written = {} )
{
    return v ? std::optional{ config::LineText{ spread_value_text( *v, ft, written ) } } : std::nullopt;
}

inline constexpr std::string_view head_pattern =
    R"((mean +)?([A-Za-z][A-Za-z0-9_-]*\.)?[a-z_]+( *\( *[A-Za-z][A-Za-z0-9_-]* *\))?)";

} // namespace lunorbit::problem::detail::problem_config_impl

// A point in one line: `raise.end`; its long form names the arc and the point.
template<>
struct lunorbit::config::Line< lunorbit::problem::ArcPoint >
{
    using long_form = lunorbit::problem::ArcPointForm;
    using ArcPoint = lunorbit::problem::ArcPoint;

    static constexpr std::string_view what = "a point (ARC.start, ARC.end or a control point)";

    static std::expected< ArcPoint, LineError > read( std::string_view text, const Unit& /*unit*/ )
    {
        namespace impl = lunorbit::problem::detail::problem_config_impl;
        LineCursor c{ text };
        if ( c.done() )
        {
            return impl::fail( 0, "expected a point, ARC.start, ARC.end or a control point's name, got nothing" );
        }
        auto p = impl::point( c.take() );
        if ( p && !c.done() )
        {
            return impl::fail( c.offset(), std::format( "expected the end of the point, found {}", c.found() ) );
        }
        return p;
    }

    static std::expected< ArcPoint, KeyError > from_long( const long_form& l, const Unit& /*unit*/ )
    {
        return ArcPoint{ .arc = l.arc, .end = l.point };
    }

    static std::optional< std::string > write( const ArcPoint& p, const Unit& /*unit*/ )
    {
        return lunorbit::problem::detail::problem_config_impl::point_text( p );
    }

    static long_form to_long( const ArcPoint& p, const Unit& /*unit*/ )
    {
        return long_form{ .arc = p.arc, .point = p.end };
    }

    static Node schema( const Unit& /*unit*/ )
    {
        Node n = map();
        add( n, "type", quoted( "string" ) );
        add( n, "pattern", quoted( "^[A-Za-z][A-Za-z0-9_-]*(\\.(start|end))?$" ) );
        return n;
    }
};

// A constraint in one line (spec 0032 section 1.3): `[mean] [BODY.]FUNCTION[(AXES)] RELATION PLACE [| TOLERANCE]`,
// the place `@ POINT`, `@ POINT since POINT` (a change, section 12.7) or `over ARC`, its values in the function's unit;
// the field's unit plays no part.
template<>
struct lunorbit::config::Line< lunorbit::problem::ConstraintDescription >
{
    using long_form = lunorbit::problem::ConstraintForm;
    using C = lunorbit::problem::ConstraintDescription;

    static constexpr std::string_view what = "a constraint";
    static constexpr std::string_view nothing =
        "expected a constraint, FUNCTION RELATION PLACE [| TOLERANCE], got nothing";

    static std::expected< C, LineError > read( std::string_view text, const Unit& /*unit*/ )
    {
        namespace impl = lunorbit::problem::detail::problem_config_impl;
        LineCursor c{ text };
        auto h = dynamics::read_function_head( c );
        if ( !h )
        {
            return std::unexpected{ h.error() };
        }
        C out{ .function = h->function,
               .body = std::move( h->body ),
               .station = std::move( h->station ),
               .axes = std::move( h->axes ),
               .mean = h->mean };
        const lunorbit::dynamics::FunctionTraits ft =
            impl::value_traits( lunorbit::dynamics::traits( out.function ), impl::change_ahead( c ) );
        if ( auto r = impl::relation( c, ft, out ); !r )
        {
            return std::unexpected{ r.error() };
        }
        if ( auto r = impl::place( c, out ); !r )
        {
            return std::unexpected{ r.error() };
        }
        if ( c.peek() == "|" )
        {
            c.take();
            std::string_view tolerance{};
            auto t = c.quantity( impl::spread_unit( ft ), tolerance );
            if ( !t )
            {
                return std::unexpected{ t.error() };
            }
            out.tolerance = *t;
        }
        if ( !c.done() )
        {
            return impl::fail(
                c.offset(), std::format( "expected '| TOLERANCE' or the end of the constraint, found {}", c.found() ) );
        }
        return out;
    }

    static std::expected< C, KeyError > from_long( const long_form& l, const Unit& /*unit*/ )
    {
        namespace impl = lunorbit::problem::detail::problem_config_impl;
        const lunorbit::dynamics::FunctionTraits ft =
            impl::value_traits( lunorbit::dynamics::traits( l.function ), l.since.has_value() );
        auto equal = impl::converted( l.equal, "equal", ft, false );
        auto min = impl::converted( l.min, "min", ft, false );
        auto max = impl::converted( l.max, "max", ft, false );
        auto tolerance = impl::converted( l.tolerance, "tolerance", ft, true );
        for ( const auto* v : { &equal, &min, &max, &tolerance } )
        {
            if ( !*v )
            {
                return std::unexpected{ v->error() };
            }
        }
        return C{ .function = l.function,
                  .body = l.body,
                  .station = l.station,
                  .axes = l.axes,
                  .mean = l.mean.value_or( false ),
                  .equal = *equal,
                  .min = *min,
                  .max = *max,
                  .at = l.at,
                  .since = l.since,
                  .over = l.over,
                  .tolerance = *tolerance,
                  .places = l.places };
    }

    // The canonical line; none where the record has no line (no place or two, no relation or two, places).
    static std::optional< std::string > write( const C& v, const Unit& unit )
    {
        namespace impl = lunorbit::problem::detail::problem_config_impl;
        if ( v.at.has_value() == v.over.has_value() || v.places || ( v.since && !v.at ) )
        {
            return std::nullopt; // the places in the long form alone
        }
        const lunorbit::dynamics::FunctionTraits ft =
            impl::value_traits( lunorbit::dynamics::traits( v.function ), v.since.has_value() );
        const auto text = [&]( double x ) { return impl::value_text( x, ft, unit.written ); };
        std::string out = dynamics::function_head_text( v.function, v.body, v.station, v.axes, v.mean );
        if ( v.equal && !v.min && !v.max )
        {
            out += " = " + text( *v.equal );
        }
        else if ( !v.equal && v.min && v.max )
        {
            out += std::format( " in ({}, {})", text( *v.min ), text( *v.max ) );
        }
        else if ( !v.equal && v.min )
        {
            out += " >= " + text( *v.min );
        }
        else if ( !v.equal && v.max )
        {
            out += " <= " + text( *v.max );
        }
        else
        {
            return std::nullopt;
        }
        out += v.at ? " @ " + impl::point_text( *v.at ) : " over " + v.over.value_or( impl::ArcRef{} ).name;
        if ( v.since )
        {
            out += " since " + impl::point_text( *v.since );
        }
        if ( v.tolerance )
        {
            out += " | " + impl::spread_value_text( *v.tolerance, ft, unit.written );
        }
        return out;
    }

    static long_form to_long( const C& v, const Unit& unit )
    {
        namespace impl = lunorbit::problem::detail::problem_config_impl;
        const lunorbit::dynamics::FunctionTraits ft =
            impl::value_traits( lunorbit::dynamics::traits( v.function ), v.since.has_value() );
        return long_form{ .function = v.function,
                          .body = v.body,
                          .station = v.station,
                          .axes = v.axes,
                          .mean = v.mean ? std::optional< bool >{ true } : std::nullopt,
                          .equal = impl::text_of( v.equal, ft, unit.written ),
                          .min = impl::text_of( v.min, ft, unit.written ),
                          .max = impl::text_of( v.max, ft, unit.written ),
                          .at = v.at,
                          .since = v.since,
                          .over = v.over,
                          .tolerance = impl::spread_text( v.tolerance, ft, unit.written ),
                          .places = v.places };
    }

    static Node schema( const Unit& /*unit*/ )
    {
        namespace impl = lunorbit::problem::detail::problem_config_impl;
        return detail::adjustable_impl::line_schema(
            std::format(
                R"(^{0} *(=|<=|>=|in *\().*(@ *{1}(\.(start|end))?( +since +{1}(\.(start|end))?)?|over +{1})( *\|.*)?$)",
                impl::head_pattern, impl::name_pattern ),
            false,
            "[mean] [BODY.]FUNCTION[(AXES)] or STATION.FUNCTION then '= V', '<= V', '>= V' or 'in (MIN, MAX)', then "
            "'@ ARC.start', "
            "'@ ARC.end', '@ CONTROL' or 'over ARC', after a point 'since POINT' for the change between the two, then "
            "'| TOLERANCE' if not the function's default (spec 0032 sections 1.3 and 12.7).",
            { "Earth.semi_major_axis = 7578 km @ raise.end | 100 m", "Earth.eccentricity <= 0.002 @ raise.end",
              "Earth.perigee_radius >= 6850 km over raise",
              "Earth.inclination(icrf) in (52.9 deg, 53.1 deg) @ raise.end",
              "epoch <= 120 h @ arrival since departure" } );
    }
};

// The objective in one line (spec 0032 section 1.3): `minimise|maximise [mean] [BODY.]FUNCTION[(AXES)] @ ARC.POINT`,
// or without the point `minimise delta_v`, the sum over the impulses (spec 0036 section 4); with a scale, its long
// form.
template<>
struct lunorbit::config::Line< lunorbit::problem::ObjectiveDescription >
{
    using long_form = lunorbit::problem::ObjectiveForm;
    using O = lunorbit::problem::ObjectiveDescription;
    using Goal = lunorbit::problem::Goal;

    static constexpr std::string_view what = "an objective";
    static constexpr std::string_view nothing =
        "expected an objective, minimise|maximise FUNCTION @ ARC.POINT, got nothing (leave 'objective' out for a "
        "feasible trajectory)";

    static std::expected< O, LineError > read( std::string_view text, const Unit& /*unit*/ )
    {
        namespace impl = lunorbit::problem::detail::problem_config_impl;
        LineCursor c{ text };
        const std::size_t at = c.offset();
        auto goal = Scalar< Goal >::read( c.done() ? std::string_view{} : c.take().text );
        if ( !goal )
        {
            return impl::fail( at, goal.error() );
        }
        auto h = dynamics::read_function_head( c );
        if ( !h )
        {
            return std::unexpected{ h.error() };
        }
        std::optional< lunorbit::problem::ArcPoint > point;
        if ( !c.done() )
        {
            auto p = impl::at_point( c );
            if ( !p )
            {
                return std::unexpected{ p.error() };
            }
            point = std::move( *p );
        }
        if ( !c.done() )
        {
            return impl::fail( c.offset(), std::format( "expected the end of the objective, found {}", c.found() ) );
        }
        return O{ .goal = *goal,
                  .function = h->function,
                  .body = std::move( h->body ),
                  .station = std::move( h->station ),
                  .axes = std::move( h->axes ),
                  .mean = h->mean,
                  .at = std::move( point ) };
    }

    static std::expected< O, KeyError > from_long( const long_form& l, const Unit& /*unit*/ )
    {
        namespace impl = lunorbit::problem::detail::problem_config_impl;
        auto scale = impl::converted( l.scale, "scale", lunorbit::dynamics::traits( l.function ), true );
        if ( !scale )
        {
            return std::unexpected{ scale.error() };
        }
        return O{ .goal = l.goal,
                  .function = l.function,
                  .body = l.body,
                  .station = l.station,
                  .axes = l.axes,
                  .mean = l.mean.value_or( false ),
                  .at = l.at,
                  .scale = *scale };
    }

    static std::optional< std::string > write( const O& o, const Unit& /*unit*/ )
    {
        namespace impl = lunorbit::problem::detail::problem_config_impl;
        if ( o.scale )
        {
            return std::nullopt;
        }
        const std::string head = std::format(
            "{} {}", Scalar< Goal >::write( o.goal ).scalar,
            dynamics::function_head_text( o.function, o.body, o.station, o.axes, o.mean ) );
        return o.at ? std::format( "{} @ {}", head, impl::point_text( *o.at ) ) : head;
    }

    static long_form to_long( const O& o, const Unit& unit )
    {
        namespace impl = lunorbit::problem::detail::problem_config_impl;
        return long_form{ .goal = o.goal,
                          .function = o.function,
                          .body = o.body,
                          .station = o.station,
                          .axes = o.axes,
                          .mean = o.mean ? std::optional< bool >{ true } : std::nullopt,
                          .at = o.at,
                          .scale =
                              impl::spread_text( o.scale, lunorbit::dynamics::traits( o.function ), unit.written ) };
    }

    static Node schema( const Unit& /*unit*/ )
    {
        namespace impl = lunorbit::problem::detail::problem_config_impl;
        return detail::adjustable_impl::line_schema(
            std::format(
                "^(minimise|maximise) +{}( *@ *{}(\\.(start|end))?)?$", impl::head_pattern, impl::name_pattern ),
            false,
            "minimise or maximise [mean] [BODY.]FUNCTION[(AXES)] at '@ ARC.start', '@ ARC.end' or '@ CONTROL'; delta_v "
            "without a "
            "point: the sum over the impulses.",
            { "maximise mass @ raise.end", "minimise epoch @ arrive.end", "minimise delta_v" } );
    }
};

namespace lunorbit::problem
{

inline constexpr int problem_schema_version = 1;

namespace detail::problem_config_impl
{

// The universe's and the trajectory's names, declared in the context before a problem is read so that its references
// resolve to them.
void declare(
    config::ReadContext& c, const dynamics::UniverseDescription& universe, const dynamics::TrajectoryDescription& t );

[[nodiscard]] std::expected< ProblemDescription, std::vector< Error > > read_checked(
    const config::Node& tree, const dynamics::UniverseDescription& universe, const dynamics::TrajectoryDescription& t,
    config::ReadContext& c );

} // namespace detail::problem_config_impl

// A problem from YAML text, read with its trajectory and universe (read together: `read_trajectory`, a resolved
// universe), every error collected and located (spec 0032 section 7.5); `file` names it in errors.
[[nodiscard]] std::expected< ProblemDescription, std::vector< Error > > read_problem(
    std::string_view yaml, const dynamics::UniverseDescription& universe, const dynamics::TrajectoryDescription& t,
    std::string_view file = {} );

// A problem file read with its trajectory and universe.
[[nodiscard]] std::expected< ProblemDescription, std::vector< Error > > load_problem(
    const std::filesystem::path& file, const dynamics::UniverseDescription& universe,
    const dynamics::TrajectoryDescription& t );

// Block-style YAML that read_problem reads back to the same description, bit for bit.
[[nodiscard]] std::string write_problem( const ProblemDescription& problem );

// The JSON Schema of problem documents (draft 2020-12), generated from the field tables.
[[nodiscard]] std::string problem_schema();

} // namespace lunorbit::problem
