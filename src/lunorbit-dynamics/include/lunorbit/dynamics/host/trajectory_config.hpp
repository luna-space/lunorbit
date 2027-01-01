// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Trajectory documents (`kind: trajectory`; ADR-0032; spec 0032 section 6.1), tier H: the field tables of the
// trajectory's types, from which its reader, writer and JSON Schema come, and the one-line forms of an arc's `start`
// (`match`) and `until` (an event's name). A trajectory is read with its universe, whose names its references resolve
// to in the read.
#include <array>
#include <cstdint>
#include <expected>
#include <filesystem>
#include <format>
#include <numbers>
#include <optional>
#include <string>
#include <string_view>
#include <tuple>
#include <vector>

#include "lunorbit/dynamics/host/trajectory_description.hpp"
#include "lunorbit/dynamics/host/universe.hpp"
#include "lunorbit/dynamics/host/universe_config.hpp"
#include "lunorbit/host/config/adjustable.hpp"
#include "lunorbit/host/config/codec.hpp"
#include "lunorbit/host/config/describe.hpp"
#include "lunorbit/host/config/emit.hpp"
#include "lunorbit/host/config/line.hpp"
#include "lunorbit/host/config/names.hpp"
#include "lunorbit/host/config/node.hpp"
#include "lunorbit/host/config/scalars.hpp"
#include "lunorbit/host/config/schema.hpp"
#include "lunorbit/host/config/units.hpp"
#include "lunorbit/host/config/yaml.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/time_frames/host/config.hpp"

namespace lunorbit::dynamics
{

// The long form of an arc's `until`: the event and its occurrence; a function's (section 10.6) with its body, station,
// axes, the value as written (in the function's unit) and the direction.
// NOLINTBEGIN(readability-redundant-member-init)
struct ArcEventForm
{
    ArcEventKind event{ ArcEventKind::Apogee };
    std::optional< PointFunction > function{};
    std::optional< config::Ref< UniverseBody > > body{};
    std::optional< config::Ref< UniverseStation > > station{};
    std::optional< config::Ref< UniverseAxes > > axes{}; // a node's, a function's
    std::optional< config::LineText > value{};
    std::optional< Crossing > direction{};      // none: either
    std::optional< std::int32_t > occurrence{}; // none: 1
};

// The long form of an arc's end (section 12.1): one of a duration, an epoch and an event, the event's keys as
// ArcEventForm's.
struct EndConditionForm
{
    std::optional< config::Adjustable<> > duration{};
    std::optional< config::Adjustable< time_frames::Epoch< time_frames::TimeScale::TDB > > > epoch{};
    std::optional< ArcEventKind > event{};
    std::optional< PointFunction > function{};
    std::optional< config::Ref< UniverseBody > > body{};
    std::optional< config::Ref< UniverseStation > > station{};
    std::optional< config::Ref< UniverseAxes > > axes{};
    std::optional< config::LineText > value{};
    std::optional< Crossing > direction{};
    std::optional< std::int32_t > occurrence{};
};

// The long form of a costate node (section 7.9): its five costates, whether it is free, its scale.
struct CostateNodeForm
{
    Vec< double, 5 > costates{ Vec< double, 5 >::Zero() };
    std::optional< bool > free{};
    std::optional< double > scale{};
};
// NOLINTEND(readability-redundant-member-init)

} // namespace lunorbit::dynamics

template<>
struct lunorbit::config::Describe< lunorbit::dynamics::CostateNodeForm >
{
    using T = lunorbit::dynamics::CostateNodeForm;
    static constexpr std::string_view name = "CostateNode";
    static constexpr std::string_view doc = "A costate node's long form: what its line says, key by key.";
    static constexpr auto fields = std::tuple{
        field( "costates", &T::costates, "The costates of ( ln p, f, g, h, k ), not all zero." ),
        field(
            "free", &T::free,
            "true: it moves on its sphere (four unknowns about its direction); left out: true where a scale is "
            "given." ),
        field( "scale", &T::scale, "The scale of its four unknowns; none: 1." ).positive(),
    };
};

template<>
struct lunorbit::config::Choices< lunorbit::dynamics::EntryType >
{
    static constexpr std::array names{
        Choice< lunorbit::dynamics::EntryType >{
            .value = lunorbit::dynamics::EntryType::Flight,
            .name = "flight",
            .doc = "An arc in flight in its dynamics until its end (left out: an entry is an arc in flight)." },
        Choice< lunorbit::dynamics::EntryType >{
            .value = lunorbit::dynamics::EntryType::Impulse,
            .name = "impulse",
            .doc = "An instant: the velocity changed by delta_v along its law, the mass by its thruster or a drop." },
        Choice< lunorbit::dynamics::EntryType >{
            .value = lunorbit::dynamics::EntryType::Control,
            .name = "control",
            .doc = "A control point: a state (epoch, mass, orbit) where propagations start." },
        Choice< lunorbit::dynamics::EntryType >{ .value = lunorbit::dynamics::EntryType::Match,
                                                 .name = "match",
                                                 .doc = "Where a forward and a backward propagation meet." },
    };
};

template<>
struct lunorbit::config::Choices< lunorbit::dynamics::ThrustFrame >
{
    static constexpr std::array names{
        Choice< lunorbit::dynamics::ThrustFrame >{
            .value = lunorbit::dynamics::ThrustFrame::Rtn,
            .name = "rtn",
            .doc = "Position-based: along T (perpendicular to the radius), outward R, the orbital momentum's N." },
        Choice< lunorbit::dynamics::ThrustFrame >{
            .value = lunorbit::dynamics::ThrustFrame::Tnw,
            .name = "tnw",
            .doc = "Velocity-based: along T (the velocity), outward -N, the orbital momentum's W." },
        Choice< lunorbit::dynamics::ThrustFrame >{
            .value = lunorbit::dynamics::ThrustFrame::Icrf,
            .name = "icrf",
            .doc = "Fixed in space: along ICRF's x, outward its y, its z for the momentum's, so that the angles are a "
                   "right ascension and a declination." },
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::dynamics::AlongTrackLaw >
{
    using T = lunorbit::dynamics::AlongTrackLaw;
    static constexpr std::string_view name = "AlongTrackLaw";
    static constexpr std::string_view tag = "along_track";
    static constexpr std::string_view doc =
        "Along the RTN axes' T: in the orbit's plane, perpendicular to the radius, with the motion. No parameters.";
    static constexpr auto fields = std::tuple{};
};

template<>
struct lunorbit::config::Describe< lunorbit::dynamics::SphericalLaw >
{
    using T = lunorbit::dynamics::SphericalLaw;
    static constexpr std::string_view name = "SphericalLaw";
    static constexpr std::string_view tag = "spherical";
    static constexpr std::string_view doc =
        "A direction by two angles in a frame: along it at zero, turned in the orbit's plane towards the outward axis, "
        "then out of the plane towards the orbital momentum.";
    static constexpr auto fields = std::tuple{
        field( "frame", &T::frame, "The axes: rtn or tnw of the state, or icrf, fixed in space." ),
        field(
            "in_plane", &T::in_plane,
            "The angle in the orbit's plane, towards the outward axis; in icrf the right ascension.", units::angle ),
        field(
            "out_of_plane", &T::out_of_plane,
            "The angle out of the orbit's plane, towards the orbital momentum; in icrf the declination.",
            units::angle ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::dynamics::StereographicLaw >
{
    using T = lunorbit::dynamics::StereographicLaw;
    static constexpr std::string_view name = "StereographicLaw";
    static constexpr std::string_view tag = "stereographic";
    static constexpr std::string_view doc =
        "A direction by the stereographic projection about a frame's along axis: smooth for every ( u, w ), along "
        "the axis at zero, its opposite only at infinity.";
    static constexpr auto fields = std::tuple{
        field( "frame", &T::frame, "The axes: rtn or tnw of the state, or icrf, fixed in space." ),
        field( "u", &T::u, "Towards the outward axis (about half the in-plane angle near zero)." ),
        field( "w", &T::w, "Towards the orbital momentum (about half the out-of-plane angle near zero)." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::dynamics::CostatesLaw >
{
    using T = lunorbit::dynamics::CostatesLaw;
    static constexpr std::string_view name = "CostatesLaw";
    static constexpr std::string_view tag = "costates";
    static constexpr std::string_view doc =
        "The averaged design's law (spec 0032 section 7.9): the thrust along the primer of the osculating equinoctial "
        "elements ( p, f, g, h, k ) in fixed axes, the costates at nodes equally spaced over the arc's duration, "
        "linear between them.";
    static constexpr auto fields = std::tuple{
        field( "axes", &T::axes, "The elements' axes: icrf, or the universe's axes fixed at an epoch." ),
        field(
            "nodes", &T::nodes,
            "Two nodes or more, the first at the arc's start and the last at its end: each the costates of ( ln p, f, "
            "g, h, k ), '~' or a scale freeing it on its sphere." ),
    };
};

template<>
struct lunorbit::config::Choices< lunorbit::dynamics::ArcEventKind >
{
    static constexpr std::array names{
        Choice< lunorbit::dynamics::ArcEventKind >{ .value = lunorbit::dynamics::ArcEventKind::Apogee,
                                                    .name = "apogee",
                                                    .doc = "The radius at its largest: r . v crossing zero downward." },
        Choice< lunorbit::dynamics::ArcEventKind >{ .value = lunorbit::dynamics::ArcEventKind::Perigee,
                                                    .name = "perigee",
                                                    .doc = "The radius at its smallest: r . v crossing zero upward." },
        Choice< lunorbit::dynamics::ArcEventKind >{
            .value = lunorbit::dynamics::ArcEventKind::AscendingNode,
            .name = "ascending_node",
            .doc = "The equator of its axes crossed northward: the height above it crossing zero upward." },
        Choice< lunorbit::dynamics::ArcEventKind >{
            .value = lunorbit::dynamics::ArcEventKind::DescendingNode,
            .name = "descending_node",
            .doc = "The equator of its axes crossed southward: the height above it crossing zero downward." },
        Choice< lunorbit::dynamics::ArcEventKind >{
            .value = lunorbit::dynamics::ArcEventKind::Function,
            .name = "function",
            .doc = "A function of the state reaching a value, in a direction: its line FUNCTION = VALUE [rising | "
                   "falling]." },
    };
};

template<>
struct lunorbit::config::Choices< lunorbit::dynamics::Crossing >
{
    static constexpr std::array names{
        Choice< lunorbit::dynamics::Crossing >{ .value = lunorbit::dynamics::Crossing::Rising,
                                                .name = "rising",
                                                .doc = "The function crossing the value upward." },
        Choice< lunorbit::dynamics::Crossing >{ .value = lunorbit::dynamics::Crossing::Falling,
                                                .name = "falling",
                                                .doc = "The function crossing the value downward." },
        Choice< lunorbit::dynamics::Crossing >{ .value = lunorbit::dynamics::Crossing::Either,
                                                .name = "either",
                                                .doc = "The function crossing the value either way." },
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::dynamics::KeplerianOrbit >
{
    using T = lunorbit::dynamics::KeplerianOrbit;
    static constexpr std::string_view name = "KeplerianOrbit";
    static constexpr std::string_view tag = "keplerian";
    static constexpr std::string_view doc = "An orbit by its Keplerian elements about a body.";
    static constexpr auto fields = std::tuple{
        field( "center", &T::center, "The central body, one of the universe's: the arc's dynamics' centre." ),
        field( "frame", &T::frame, "The elements' axes: icrf, or the universe's named axes." ),
        field(
            "semi_major_axis", &T::semi_major_axis, "Semi-major axis, negative beyond e = 1; or 'periapsis_radius'.",
            units::length ),
        field(
            "periapsis_radius", &T::periapsis_radius,
            "Periapsis radius, for any eccentricity (the parabola too); or 'semi_major_axis'.", units::length )
            .positive(),
        field(
            "eccentricity", &T::eccentricity, "Eccentricity, 0 or more (not 1 with a semi-major axis).", units::ratio )
            .at_least( 0.0 ),
        field( "inclination", &T::inclination, "Inclination, 0 to 180 deg.", units::angle )
            .between( 0.0, std::numbers::pi ),
        field( "node", &T::node, "Right ascension of the ascending node.", units::angle ),
        field( "argument_of_perigee", &T::argument_of_perigee, "Argument of perigee.", units::angle ),
        field( "true_anomaly", &T::true_anomaly, "True anomaly, inside the asymptotes beyond e = 1.", units::angle ),
    };
};

template<>
struct lunorbit::config::Choices< lunorbit::dynamics::AsymptoteDirection >
{
    static constexpr std::array names{
        Choice< lunorbit::dynamics::AsymptoteDirection >{
            .value = lunorbit::dynamics::AsymptoteDirection::Incoming,
            .name = "incoming",
            .doc = "The velocity's direction at infinity before the periapsis (an arrival)." },
        Choice< lunorbit::dynamics::AsymptoteDirection >{
            .value = lunorbit::dynamics::AsymptoteDirection::Outgoing,
            .name = "outgoing",
            .doc = "The velocity's direction at infinity after the periapsis (a departure)." },
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::dynamics::AsymptoteOrbit >
{
    using T = lunorbit::dynamics::AsymptoteOrbit;
    static constexpr std::string_view name = "AsymptoteOrbit";
    static constexpr std::string_view tag = "asymptote";
    static constexpr std::string_view doc =
        "A hyperbola about a body by its asymptote (spec 0036 section 2.2): the periapsis radius, the speed at "
        "infinity, the asymptote's direction in the frame's axes, the angle of B in the B-plane from T (along S x z) "
        "towards R, and the true anomaly.";
    static constexpr auto fields = std::tuple{
        field( "center", &T::center, "The central body, one of the universe's." ),
        field( "frame", &T::frame, "The asymptote's axes, their z the B-plane's pole: icrf, or the universe's." ),
        field( "direction", &T::direction, "incoming (before the periapsis) or outgoing (after it)." ).optional(),
        field( "periapsis_radius", &T::periapsis_radius, "Periapsis radius.", units::length ).positive(),
        field( "v_infinity", &T::v_infinity, "Speed at infinity.", units::velocity ).positive(),
        field( "right_ascension", &T::right_ascension, "The asymptote's right ascension.", units::angle ),
        field( "declination", &T::declination, "The asymptote's declination, -90 to 90 deg.", units::angle )
            .between( -std::numbers::pi / 2.0, std::numbers::pi / 2.0 ),
        field( "b_plane_angle", &T::b_plane_angle, "The angle of B from T towards R.", units::angle ),
        field( "true_anomaly", &T::true_anomaly, "True anomaly, 0 at the periapsis.", units::angle ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::dynamics::CartesianOrbit >
{
    using T = lunorbit::dynamics::CartesianOrbit;
    static constexpr std::string_view name = "CartesianOrbit";
    static constexpr std::string_view tag = "cartesian";
    static constexpr std::string_view doc =
        "A Cartesian state about a body (spec 0032 section 10.1): the position in its axes and the velocity relative "
        "to them (the transport term where the axes turn; axes fixed at an epoch, and ICRF's, give inertial "
        "components).";
    static constexpr auto fields = std::tuple{
        field( "center", &T::center, "The central body, one of the universe's." ),
        field( "frame", &T::frame, "The components' axes: icrf, or the universe's named axes." ),
        field( "x", &T::x, "The position's x.", units::length ),
        field( "y", &T::y, "The position's y.", units::length ),
        field( "z", &T::z, "The position's z.", units::length ),
        field( "vx", &T::vx, "The velocity's x, relative to the axes.", units::velocity ),
        field( "vy", &T::vy, "The velocity's y, relative to the axes.", units::velocity ),
        field( "vz", &T::vz, "The velocity's z, relative to the axes.", units::velocity ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::dynamics::ArcEventForm >
{
    using T = lunorbit::dynamics::ArcEventForm;
    static constexpr std::string_view name = "ArcEvent";
    static constexpr std::string_view doc = "An event that ends an arc, and which of its occurrences.";
    static constexpr auto fields = std::tuple{
        field( "event", &T::event, "The event, of the orbit about the arc's dynamics' centre, or a function's." ),
        field( "function", &T::function, "A function's event: the function, the problem's catalogue's." ),
        field( "body", &T::body, "A function's body, where it has one: the state taken about it." ),
        field( "station", &T::station, "A station's look: the station." ),
        field(
            "axes", &T::axes,
            "A node's axes, whose equator it crosses, or a function's: icrf, or the universe's named axes." ),
        field( "value", &T::value, "A function's event: the value it reaches, in its unit." ),
        field( "direction", &T::direction, "A function's event: rising, falling or either; none: either." ),
        field(
            "occurrence", &T::occurrence,
            "Which occurrence ends the arc: 1 the first after its start (before its end, flown backward); none: 1." )
            .at_least( 1.0 ),
    };
};

template<>
struct lunorbit::config::Choices< lunorbit::dynamics::ArcEclipses >
{
    static constexpr std::array names{
        Choice< lunorbit::dynamics::ArcEclipses >{ .value = lunorbit::dynamics::ArcEclipses::Thrust,
                                                   .name = "thrust",
                                                   .doc = "The engine on through the shadow." },
        Choice< lunorbit::dynamics::ArcEclipses >{
            .value = lunorbit::dynamics::ArcEclipses::Coast,
            .name = "coast",
            .doc = "The engine off where the dynamics' shadow factor is below the light's threshold." },
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::dynamics::ArcThrust >
{
    using T = lunorbit::dynamics::ArcThrust;
    static constexpr std::string_view name = "ArcThrust";
    static constexpr std::string_view doc =
        "An arc's thrust: a thruster, its law, its share of each revolution and what it does in the shadow.";
    static constexpr auto fields = std::tuple{
        field( "thruster", &T::thruster, "A thruster of the trajectory's spacecraft." ),
        field( "law", &T::law, "The thrust's direction." ),
        field(
            "fraction", &T::fraction,
            "The share of each revolution with the engine on, the arcs centred on the nodes; none: 100 %.",
            units::ratio )
            .above( 0.0 )
            .at_most( 1.0 ),
        field(
            "axes", &T::axes,
            "With a fraction: the axes on whose equator's nodes its arcs are centred, icrf or the universe's." ),
        field(
            "eclipses", &T::eclipses,
            "In the shadow: thrust, or coast (the dynamics need the body's shadow: a radiation pressure term with "
            "occulters); none: thrust." ),
        field(
            "light_threshold", &T::light_threshold,
            "With 'eclipses: coast': the shadow factor below which the engine is off, within ( 0, 1 ); none: 1/2.",
            units::ratio )
            .above( 0.0 )
            .below( 1.0 ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::dynamics::EndConditionForm >
{
    using T = lunorbit::dynamics::EndConditionForm;
    static constexpr std::string_view name = "EndCondition";
    static constexpr std::string_view doc =
        "Where an arc's propagation stops, one of a duration, an epoch and an event (spec 0032 section 12.1).";
    static constexpr auto fields = std::tuple{
        field( "duration", &T::duration, "How long it flies, ahead or back: 0 or more.", units::time ).at_least( 0.0 ),
        field( "epoch", &T::epoch, "When it stops, in TDB." ),
        field(
            "event", &T::event,
            "The event that stops it, of the orbit about the arc's dynamics' centre, or a "
            "function's." ),
        field( "function", &T::function, "A function's event: the function, the problem's catalogue's." ),
        field( "body", &T::body, "A function's body, where it has one: the state taken about it." ),
        field( "station", &T::station, "A station's look: the station." ),
        field(
            "axes", &T::axes,
            "A node's axes, whose equator it crosses, or a function's: icrf, or the universe's named axes." ),
        field( "value", &T::value, "A function's event: the value it reaches, in its unit." ),
        field( "direction", &T::direction, "A function's event: rising, falling or either; none: either." ),
        field(
            "occurrence", &T::occurrence,
            "Which occurrence stops it, counted from where it starts in the way it flies; none: 1." )
            .at_least( 1.0 ),
    };
};

// An arc's `until` in one line: the event's name, a node's axes in parentheses (`ascending_node(icrf)`), its first
// occurrence; or a function reaching a value (section 10.6), `[BODY.]FUNCTION[(AXES)] = VALUE [rising | falling |
// either]`. The long form gives another occurrence.
template<>
struct lunorbit::config::Line< lunorbit::dynamics::ArcEvent >
{
    using long_form = lunorbit::dynamics::ArcEventForm;
    using Kind = lunorbit::dynamics::ArcEventKind;
    using AxesRef = Ref< lunorbit::dynamics::UniverseAxes >;
    using Event = lunorbit::dynamics::ArcEvent;

    static constexpr std::string_view what = "an event";

    // Section 10.6: FUNCTION = VALUE [DIRECTION], the value in the function's unit.
    static std::expected< Event, LineError > reached( LineCursor& c )
    {
        const std::size_t at = c.offset();
        auto h = lunorbit::dynamics::read_function_head( c );
        if ( !h )
        {
            return std::unexpected{ h.error() };
        }
        if ( h->mean )
        {
            return std::unexpected{ LineError{
                .offset = at, .message = "an arc's event has no mean: a mean is a flight of its own" } };
        }
        if ( auto equal = c.expect( "=", "after the function" ); !equal )
        {
            return std::unexpected{ equal.error() };
        }
        std::string_view written{};
        auto v = c.quantity( lunorbit::dynamics::traits( h->function ).unit, written );
        if ( !v )
        {
            return std::unexpected{ v.error() };
        }
        Event out{ .event = Kind::Function,
                   .axes = std::move( h->axes ),
                   .function = h->function,
                   .body = std::move( h->body ),
                   .station = std::move( h->station ),
                   .value = *v };
        if ( !c.done() )
        {
            const std::size_t direction_at = c.offset();
            auto d = Scalar< lunorbit::dynamics::Crossing >::read( c.take().text );
            if ( !d )
            {
                return std::unexpected{ LineError{ .offset = direction_at, .message = d.error() } };
            }
            out.direction = *d;
        }
        if ( !c.done() )
        {
            return std::unexpected{ LineError{
                .offset = c.offset(),
                .message = std::format( "expected the end of the event, found {}", c.found() ) } };
        }
        return out;
    }

    static std::expected< Event, LineError > read( std::string_view text, const Unit& /*unit*/ )
    {
        LineCursor c{ text };
        const std::size_t at = c.offset();
        // A function's line: its '=', its head's body or `mean` (section 10.6).
        if ( text.contains( '=' ) || c.peek() == "mean" || c.peek().contains( '.' ) )
        {
            return reached( c );
        }
        auto kind = Scalar< Kind >::read( c.done() ? std::string_view{} : c.take().text );
        if ( !kind )
        {
            return std::unexpected{ LineError{ .offset = at, .message = kind.error() } };
        }
        if ( *kind == Kind::Function )
        {
            return std::unexpected{ LineError{
                .offset = at,
                .message = "a function's event is written BODY.FUNCTION[(AXES)] = VALUE [rising | falling]" } };
        }
        lunorbit::dynamics::ArcEvent out{ .event = *kind };
        if ( c.peek() == "(" )
        {
            c.take();
            const std::size_t name_at = c.offset();
            auto axes = Scalar< AxesRef >::read( c.done() || c.peek() == ")" ? std::string_view{} : c.take().text );
            if ( !axes )
            {
                return std::unexpected{ LineError{ .offset = name_at,
                                                   .message = "expected the axes' name: " + axes.error() } };
            }
            if ( auto closed = c.expect( ")", "after the axes" ); !closed )
            {
                return std::unexpected{ closed.error() };
            }
            out.axes = std::move( *axes );
        }
        if ( !c.done() )
        {
            return std::unexpected{ LineError{
                .offset = c.offset(),
                .message = std::format( "expected the end of the event, found {}", c.found() ) } };
        }
        return out;
    }

    static std::expected< Event, KeyError > from_long( const long_form& l, const Unit& /*unit*/ )
    {
        Event out{ .event = l.event, .axes = l.axes, .occurrence = l.occurrence.value_or( 1 ) };
        if ( l.event != Kind::Function )
        {
            if ( l.function || l.body || l.station || l.value || l.direction )
            {
                return std::unexpected{ KeyError{
                    .key = "event",
                    .message = "only a function's event has a function, a body, a station, a value and a direction" } };
            }
            return out;
        }
        if ( !l.function )
        {
            return std::unexpected{ KeyError{ .key = "function", .message = "a function's event names its function" } };
        }
        if ( !l.value )
        {
            return std::unexpected{ KeyError{ .key = "value",
                                              .message = "a function's event gives the value it reaches" } };
        }
        const auto v = parse_quantity( l.value->text, lunorbit::dynamics::traits( *l.function ).unit );
        if ( !v )
        {
            return std::unexpected{ KeyError{ .key = "value", .message = v.error() } };
        }
        out.function = *l.function;
        out.body = l.body;
        out.station = l.station;
        out.value = *v;
        out.direction = l.direction.value_or( lunorbit::dynamics::Crossing::Either );
        return out;
    }

    // A function's value in its unit, in the units written where it was read (spec 0032 increment 4.7).
    static std::string value_text( const Event& e, const Unit& unit )
    {
        Unit u = lunorbit::dynamics::traits( e.function ).unit;
        u.written = unit.written;
        return format_quantity( e.value, u );
    }

    static std::optional< std::string > write( const Event& e, const Unit& unit )
    {
        if ( e.occurrence != 1 )
        {
            return std::nullopt;
        }
        if ( e.reached() )
        {
            std::string out = lunorbit::dynamics::function_head_text( e.function, e.body, e.station, e.axes, false ) +
                              " = " + value_text( e, unit );
            if ( e.direction != lunorbit::dynamics::Crossing::Either )
            {
                out += " " + Scalar< lunorbit::dynamics::Crossing >::write( e.direction ).scalar;
            }
            return out;
        }
        std::string out = Scalar< Kind >::write( e.event ).scalar;
        if ( e.axes )
        {
            out += std::format( "({})", e.axes->name );
        }
        return out;
    }

    static long_form to_long( const Event& e, const Unit& unit )
    {
        if ( !e.reached() )
        {
            return long_form{ .event = e.event, .axes = e.axes, .occurrence = e.occurrence };
        }
        return long_form{ .event = e.event,
                          .function = e.function,
                          .body = e.body,
                          .station = e.station,
                          .axes = e.axes,
                          .value = LineText{ value_text( e, unit ) },
                          .direction = e.direction == lunorbit::dynamics::Crossing::Either
                                           ? std::nullopt
                                           : std::optional{ e.direction },
                          .occurrence = e.occurrence };
    }

    static Node schema( const Unit& /*unit*/ )
    {
        Node n = map();
        add( n, "type", quoted( "string" ) );
        std::string names;
        for ( const auto& c : Choices< Kind >::names )
        {
            if ( c.value != Kind::Function )
            {
                names += std::format( "{}{}", names.empty() ? "" : "|", c.name );
            }
        }
        // An event's name, or a function's head, '=' and its value (section 10.6).
        add(
            n, "pattern",
            quoted(
                std::format(
                    "^(({})( *\\( *[A-Za-z][A-Za-z0-9_-]* *\\))?|[A-Za-z][A-Za-z0-9_.-]*( *\\( *[A-Za-z][A-Za-z0-9_-]* "
                    "*\\))? *= *[^=]+)$",
                    names ) ) );
        return n;
    }
};

// An arc's end in one line (section 12.1): a duration where it is a time with a unit of time (`60 d in (30 d, 90 d)`),
// an epoch where it names a time scale (`2030-05-20T00:00:00 TDB`, `9800.25 TDB`), else an event (`apogee`,
// `Moon.radial_velocity = 0 km/s rising`). The long form gives an event's other occurrence.
template<>
struct lunorbit::config::Line< lunorbit::dynamics::EndCondition >
{
    using long_form = lunorbit::dynamics::EndConditionForm;
    using End = lunorbit::dynamics::EndCondition;
    using Duration = Adjustable<>;
    using Epoch = Adjustable< lunorbit::time_frames::Epoch< lunorbit::time_frames::TimeScale::TDB > >;

    static constexpr std::string_view what = "an arc's end";
    static constexpr std::string_view nothing =
        "expected a duration ('60 d'), an epoch ('2030-01-01T00:00:00 TDB') or an event ('apogee'), got nothing";

    enum class Form : std::uint8_t
    {
        Duration,
        Epoch,
        Event,
    };

    // The line's form by its first words, after a sign: a calendar date, or a value followed by a time scale's name,
    // is an epoch; another number a duration; anything else an event.
    static Form form_of( std::string_view text )
    {
        LineCursor c{ text };
        if ( c.peek() == "~" || c.peek() == "=" )
        {
            c.take();
        }
        if ( c.done() )
        {
            return Form::Event;
        }
        const std::string_view first = c.take().text;
        const std::string_view second = c.done() ? std::string_view{} : c.peek();
        static constexpr std::array scales{ "TDB", "TT", "TAI", "GPS", "UTC", "TCB", "TCG", "UT1" };
        const bool calendar =
            first.size() > 4 && first[4] == '-' &&
            std::all_of( first.begin(), first.begin() + 4, []( char ch ) { return ch >= '0' && ch <= '9'; } );
        if ( calendar || std::ranges::find( scales, second ) != scales.end() )
        {
            return Form::Epoch;
        }
        const char head = first.front();
        const bool number = ( head >= '0' && head <= '9' ) || head == '.' || head == '+' || head == '-';
        return number ? Form::Duration : Form::Event;
    }

    static std::expected< End, LineError > read( std::string_view text, const Unit& unit )
    {
        switch ( form_of( text ) )
        {
        case Form::Duration:
        {
            auto d = Line< Duration >::read( text, unit );
            if ( !d )
            {
                return std::unexpected{ d.error() };
            }
            if ( !( d->value >= 0.0 ) || ( d->min && *d->min < 0.0 ) )
            {
                return std::unexpected{ LineError{
                    .offset = 0,
                    .message = "a duration is 0 or more: the arc flies it ahead or back, its direction the "
                               "timeline's" } };
            }
            return End{ .duration = *d };
        }
        case Form::Epoch:
        {
            auto e = Line< Epoch >::read( text, unit );
            if ( !e )
            {
                return std::unexpected{ e.error() };
            }
            return End{ .epoch = *e };
        }
        case Form::Event:
            break;
        }
        auto e = Line< lunorbit::dynamics::ArcEvent >::read( text, unit );
        if ( !e )
        {
            return std::unexpected{ e.error() };
        }
        return End{ .event = *e };
    }

    static std::expected< End, KeyError > from_long( const long_form& l, const Unit& unit )
    {
        const int given = ( l.duration ? 1 : 0 ) + ( l.epoch ? 1 : 0 ) + ( l.event ? 1 : 0 );
        if ( given != 1 )
        {
            std::string key = "event";
            if ( l.epoch )
            {
                key = "epoch";
            }
            if ( l.duration )
            {
                key = "duration";
            }
            return std::unexpected{ KeyError{ .key = std::move( key ),
                                              .message = "an end is one of a duration, an epoch and an event" } };
        }
        const bool event_keys = l.function || l.body || l.station || l.axes || l.value || l.direction || l.occurrence;
        if ( !l.event && event_keys )
        {
            return std::unexpected{ KeyError{ .key = l.duration ? "duration" : "epoch",
                                              .message = "only an event's end has an event's keys" } };
        }
        if ( l.duration )
        {
            return End{ .duration = l.duration };
        }
        if ( !l.event ) // one is given: the epoch
        {
            return End{ .epoch = l.epoch };
        }
        auto e = Line< lunorbit::dynamics::ArcEvent >::from_long(
            lunorbit::dynamics::ArcEventForm{ .event = *l.event,
                                              .function = l.function,
                                              .body = l.body,
                                              .station = l.station,
                                              .axes = l.axes,
                                              .value = l.value,
                                              .direction = l.direction,
                                              .occurrence = l.occurrence },
            unit );
        if ( !e )
        {
            return std::unexpected{ e.error() };
        }
        return End{ .event = *e };
    }

    static std::optional< std::string > write( const End& e, const Unit& unit )
    {
        if ( e.duration )
        {
            return Line< Duration >::write( *e.duration, unit );
        }
        if ( e.epoch )
        {
            return Line< Epoch >::write( *e.epoch, unit );
        }
        if ( e.event )
        {
            return Line< lunorbit::dynamics::ArcEvent >::write( *e.event, unit );
        }
        return std::nullopt;
    }

    static long_form to_long( const End& e, const Unit& unit )
    {
        if ( !e.event )
        {
            return long_form{ .duration = e.duration, .epoch = e.epoch };
        }
        const auto l = Line< lunorbit::dynamics::ArcEvent >::to_long( *e.event, unit );
        return long_form{ .event = l.event,
                          .function = l.function,
                          .body = l.body,
                          .station = l.station,
                          .axes = l.axes,
                          .value = l.value,
                          .direction = l.direction,
                          .occurrence = l.occurrence };
    }

    static Node schema( const Unit& unit )
    {
        Node n = map();
        Node any = seq();
        any.items.push_back( Line< Duration >::schema( unit ) );
        any.items.push_back( Line< Epoch >::schema( unit ) );
        any.items.push_back( Line< lunorbit::dynamics::ArcEvent >::schema( unit ) );
        add( n, "anyOf", std::move( any ) );
        add(
            n, "description",
            quoted( "Where the arc's propagation stops: a duration, an epoch or an event (spec 0032 section 12.1)." ) );
        return n;
    }
};

template<>
struct lunorbit::config::Describe< lunorbit::dynamics::TimelineEntry >
{
    using T = lunorbit::dynamics::TimelineEntry;
    static constexpr std::string_view name = "TimelineEntry";
    static constexpr std::string_view key = "name";
    static constexpr std::string_view doc =
        "A timeline's entry in time order (spec 0032 section 12.1): a control point (a state), an arc in flight "
        "until its end, an impulse (section 7.3) or a match.";
    static constexpr auto fields = std::tuple{
        field( "name", &T::name, "Its name, unique in the timeline; addresses and constraints name it." ),
        field( "type", &T::type, "control, flight, impulse or match; left out: flight." ).optional(),
        field( "epoch", &T::epoch, "A control point's epoch, in TDB." ),
        field( "mass", &T::mass, "A control point's mass.", units::mass ).positive(),
        field( "orbit", &T::orbit, "A control point's orbit, by its type." ),
        field( "dynamics", &T::dynamics, "An arc in flight's dynamics, one of the universe's." ).optional(),
        field( "thrust", &T::thrust, "An arc in flight's thrust; none: a coast." ),
        field(
            "end", &T::end,
            "Where an arc in flight's propagation stops, flown forward or backward: a duration, an epoch or an "
            "event.",
            units::time ),
        field( "delta_v", &T::delta_v, "An impulse's speed change, 0 or more, along its law.", units::velocity )
            .at_least( 0.0 ),
        field( "law", &T::law, "An impulse's direction: in the axes of the state before it (rtn or tnw), or in icrf." ),
        field(
            "thruster", &T::thruster,
            "An impulse's thruster: the mass after it by the rocket equation with its specific impulse." ),
        field(
            "mass_drop", &T::mass_drop, "An impulse's mass dropped (a separation), 0 or more; not with a thruster.",
            units::mass )
            .at_least( 0.0 ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::dynamics::TrajectoryDescription >
{
    using T = lunorbit::dynamics::TrajectoryDescription;
    static constexpr std::string_view name = "Trajectory";
    static constexpr std::string_view kind = "trajectory";
    static constexpr bool kind_required = true;
    static constexpr std::string_view doc =
        "A lunorbit trajectory: a spacecraft's timeline of control points, arcs and matches in time order, in a "
        "universe's dynamics (spec 0032 sections 6 and 12).";
    static constexpr auto fields = std::tuple{
        field( "name", &T::name, "Its name, for messages and results." ),
        field(
            "spacecraft", &T::spacecraft,
            "A spacecraft of the universe; none: a flight that needs no thruster, in dynamics where the mass does not "
            "act." )
            .optional(),
        field( "timeline", &T::timeline, "The entries, in time order." ),
    };
};

// A costate node in one line (section 7.9): `[~|=] λ_lnp λ_f λ_g λ_h λ_k [| SCALE]`, the adjustable value's rule
// (section 1.2) without bounds: five numbers alone fixed, `~` or a scale free, `=` fixed whatever follows.
template<>
struct lunorbit::config::Line< lunorbit::dynamics::CostateNode >
{
    using long_form = lunorbit::dynamics::CostateNodeForm;
    using Value = lunorbit::dynamics::CostateNode;

    static constexpr std::string_view what = "a costate node";
    static constexpr std::string_view nothing = "expected a node's five costates of ( ln p, f, g, h, k ), got nothing";

    static std::expected< Value, LineError > read( std::string_view text, const Unit& /*unit*/ )
    {
        LineCursor c{ text };
        std::string_view sign{};
        if ( c.peek() == "~" || c.peek() == "=" )
        {
            sign = c.take().text;
        }
        Value out{};
        for ( int j = 0; j < 5; ++j )
        {
            const std::size_t at = c.offset();
            if ( c.done() || single_token( c.peek().front() ) || reserved_word( c.peek() ) )
            {
                return std::unexpected{ LineError{ .offset = at,
                                                   .message = std::format(
                                                       "expected five costates of ( ln p, f, g, h, k ), got {}{}", j,
                                                       c.done() ? "" : std::format( " and then {}", c.found() ) ) } };
            }
            const auto v = parse_decimal( c.take().text );
            if ( !v )
            {
                return std::unexpected{ LineError{ .offset = at, .message = v.error() } };
            }
            out.value[j] = *v;
        }
        if ( c.peek() == "in" )
        {
            return std::unexpected{ LineError{
                .offset = c.offset(), .message = "a costate node has no bounds: a free node moves on its sphere" } };
        }
        if ( c.peek() == "|" )
        {
            c.take();
            const std::size_t at = c.offset();
            if ( c.done() )
            {
                return std::unexpected{ LineError{ .offset = at, .message = "expected the scale after '|'" } };
            }
            const auto s = parse_decimal( c.take().text );
            if ( !s )
            {
                return std::unexpected{ LineError{ .offset = at, .message = s.error() } };
            }
            if ( !( *s > 0.0 ) )
            {
                return std::unexpected{ LineError{
                    .offset = at, .message = std::format( "the scale must be positive, got '{}'", *s ) } };
            }
            out.scale = *s;
        }
        if ( !c.done() )
        {
            return std::unexpected{ LineError{
                .offset = c.offset(), .message = std::format( "unexpected {} after the costates", c.found() ) } };
        }
        out.free = detail::adjustable_impl::implied( sign, out.scale.has_value() );
        return out;
    }

    static std::expected< Value, KeyError > from_long( const long_form& l, const Unit& /*unit*/ )
    {
        if ( l.scale && !( *l.scale > 0.0 ) )
        {
            return std::unexpected{ KeyError{ .key = "scale", .message = "the scale must be positive" } };
        }
        return Value{ .value = l.costates, .free = l.free.value_or( l.scale.has_value() ), .scale = l.scale };
    }

    static std::optional< std::string > write( const Value& n, const Unit& /*unit*/ )
    {
        std::string out{ detail::adjustable_impl::sign_for( n.free, n.scale.has_value() ) };
        for ( int j = 0; j < 5; ++j )
        {
            out += std::format( "{}{}", j == 0 ? "" : " ", format_double( n.value[j] ) );
        }
        if ( n.scale )
        {
            out += std::format( " | {}", format_double( *n.scale ) );
        }
        return out;
    }

    static long_form to_long( const Value& n, const Unit& /*unit*/ )
    {
        return long_form{ .costates = n.value, .free = n.free, .scale = n.scale };
    }

    static Node schema( const Unit& /*unit*/ )
    {
        const std::string number = R"([-+]?([0-9]+(\.[0-9]*)?|\.[0-9]+)([eE][-+]?[0-9]+)?)";
        Node n = map();
        add( n, "type", quoted( "string" ) );
        add( n, "pattern", quoted( std::format( R"(^([~=] *)?{0}( +{0}){{4}}( +\| +{0})?$)", number ) ) );
        add( n, "description",
             quoted(
                 "The costates of ( ln p, f, g, h, k ): alone fixed; with '| SCALE' or '~' before them free on "
                 "their sphere; '=' fixes them either way." ) );
        Node e = seq();
        e.items.push_back( quoted( "1 0 0 0.2 0" ) );
        e.items.push_back( quoted( "~ 1 -0.1 0 0.2 0" ) );
        e.items.push_back( quoted( "1 0 0 0.2 0 | 0.1" ) );
        add( n, "examples", std::move( e ) );
        return n;
    }
};

namespace lunorbit::dynamics
{

inline constexpr int trajectory_schema_version = 2;

namespace detail::trajectory_impl
{

// The universe's names, declared in the context before a trajectory is read so that its references resolve to them.
void declare( config::ReadContext& c, const UniverseDescription& universe );

[[nodiscard]] std::expected< TrajectoryDescription, std::vector< Error > > read_checked(
    const config::Node& tree, const UniverseDescription& universe, config::ReadContext& c );

} // namespace detail::trajectory_impl

// A trajectory from YAML text, read with its universe (a resolved one, `load_universe`), every error collected and
// located (spec 0032 section 6.1); `file` names it in errors.
[[nodiscard]] std::expected< TrajectoryDescription, std::vector< Error > > read_trajectory(
    std::string_view yaml, const UniverseDescription& universe, std::string_view file = {} );

// A trajectory file read with its universe.
[[nodiscard]] std::expected< TrajectoryDescription, std::vector< Error > > load_trajectory(
    const std::filesystem::path& file, const UniverseDescription& universe );

// Spec 0032 section 12.9: the trajectory as the writers write it. Each Keplerian orbit whose inclination is outside
// [0, pi] (a solve's free inclination taken through 0 or 180 deg) folded into it by (1), its node and argument of
// perigee turned by pi where the fold needs it: the same orbit, which the reader takes. A value the fold would take out
// of its bounds leaves the orbit as it is.
[[nodiscard]] TrajectoryDescription as_written( TrajectoryDescription trajectory );

// Block-style YAML that read_trajectory reads back to the same description, bit for bit, but an inclination outside
// [0, pi], which as_written folds into it.
[[nodiscard]] std::string write_trajectory( const TrajectoryDescription& trajectory );

// The JSON Schema of trajectory documents (draft 2020-12), generated from the field tables.
[[nodiscard]] std::string trajectory_schema();

} // namespace lunorbit::dynamics
