// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Trajectory descriptions (`kind: trajectory`; ADR-0032 decision 6; spec 0032 sections 2, 6 and 12), tier H: a
// spacecraft's timeline of control points, arcs and matches in time order, each arc in one of a universe's dynamics,
// and the checks of section 2.2 and of the references into the universe. The field tables are
// `trajectory_config.hpp`'s.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <format>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <variant>
#include <vector>

#include "lunorbit/dynamics/conics.hpp"
#include "lunorbit/dynamics/elements.hpp"
#include "lunorbit/dynamics/events.hpp"
#include "lunorbit/dynamics/host/point_function.hpp"
#include "lunorbit/dynamics/host/universe.hpp"
#include "lunorbit/dynamics/thrust_law.hpp"
#include "lunorbit/host/config/adjustable.hpp"
#include "lunorbit/host/config/names.hpp"
#include "lunorbit/host/config/suggest.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/epoch.hpp"

namespace lunorbit::dynamics
{

// An event that ends an arc, of the orbit about the arc's dynamics' centre; a node's of the equator of its axes.
enum class ArcEventKind : std::uint8_t
{
    Apogee,
    Perigee,
    AscendingNode,
    DescendingNode,
    Function, // section 10.6: a function reaching a value
};

// A timeline's entry (section 12.1): an arc in flight (its dynamics, until its end), an impulse (section 7.3: an
// instant, the velocity changed along its law and the mass by its thruster or a drop), a control point (a state where
// propagations start) or a match (where a forward and a backward propagation meet).
enum class EntryType : std::uint8_t
{
    Flight,
    Impulse,
    Control,
    Match,
};

// NOLINTBEGIN(readability-redundant-member-init)

// Keplerian elements about a body (`type: keplerian`): the semi-major axis (negative beyond e = 1) or the periapsis
// radius (smooth across e = 1, the parabola included), one of the two (spec 0036 section 2.1).
struct KeplerianOrbit
{
    config::Ref< UniverseBody > center{};
    config::Ref< UniverseAxes > frame{}; // the elements' axes: `icrf` or the universe's (spec 0032 section 7.1)
    std::optional< config::Adjustable<> > semi_major_axis{};  // km
    std::optional< config::Adjustable<> > periapsis_radius{}; // km
    config::Adjustable<> eccentricity{};                      // 1
    config::Adjustable<> inclination{};                       // rad
    config::Adjustable<> node{};                              // rad
    config::Adjustable<> argument_of_perigee{};               // rad
    config::Adjustable<> true_anomaly{};                      // rad
};

// Which asymptote a hyperbola's asymptote form gives (spec 0036 section 2.2): the velocity's direction at infinity
// before the periapsis (an arrival) or after it (a departure).
enum class AsymptoteDirection : std::uint8_t
{
    Incoming,
    Outgoing,
};

// A hyperbola by its asymptote (`type: asymptote`, spec 0036 section 2.2 (1) to (3)): the periapsis radius, v_infinity,
// the asymptote's right ascension and declination in the frame's axes, the angle of B from T towards R about it, and
// the true anomaly.
struct AsymptoteOrbit
{
    config::Ref< UniverseBody > center{};
    config::Ref< UniverseAxes > frame{}; // `icrf` or the universe's; their z the B-plane's pole
    AsymptoteDirection direction{ AsymptoteDirection::Incoming };
    config::Adjustable<> periapsis_radius{}; // km
    config::Adjustable<> v_infinity{};       // km/s
    config::Adjustable<> right_ascension{};  // rad
    config::Adjustable<> declination{};      // rad
    config::Adjustable<> b_plane_angle{};    // rad
    config::Adjustable<> true_anomaly{};     // rad
};

// A Cartesian state about a body (`type: cartesian`, section 10.1): the position in its axes and the velocity
// relative to them, the transport term added where the axes turn (10.1 (1)).
struct CartesianOrbit
{
    config::Ref< UniverseBody > center{};
    config::Ref< UniverseAxes > frame{}; // `icrf` or the universe's
    config::Adjustable<> x{};            // km
    config::Adjustable<> y{};            // km
    config::Adjustable<> z{};            // km
    config::Adjustable<> vx{};           // km/s
    config::Adjustable<> vy{};           // km/s
    config::Adjustable<> vz{};           // km/s
};

// An orbit, a tagged record (`type`); equinoctial later.
using OrbitDescription = std::variant< KeplerianOrbit, CartesianOrbit, AsymptoteOrbit >;

// An orbit's centre and axes, whatever its form.
[[nodiscard]] inline const config::Ref< UniverseBody >& orbit_center( const OrbitDescription& o ) noexcept
{
    if ( const auto* k = std::get_if< KeplerianOrbit >( &o ) )
    {
        return k->center;
    }
    if ( const auto* c = std::get_if< CartesianOrbit >( &o ) )
    {
        return c->center;
    }
    return std::get_if< AsymptoteOrbit >( &o )->center;
}

[[nodiscard]] inline const config::Ref< UniverseAxes >& orbit_frame( const OrbitDescription& o ) noexcept
{
    if ( const auto* k = std::get_if< KeplerianOrbit >( &o ) )
    {
        return k->frame;
    }
    if ( const auto* c = std::get_if< CartesianOrbit >( &o ) )
    {
        return c->frame;
    }
    return std::get_if< AsymptoteOrbit >( &o )->frame;
}

// Section 10.1: a Cartesian state's velocity is relative to its axes (the transport term where they turn); Keplerian
// elements and an asymptote take their axes as fixed at the state's epoch (sections 7.1, 9.1).
[[nodiscard]] inline bool relative_velocity( const OrbitDescription& o ) noexcept
{
    return std::holds_alternative< CartesianOrbit >( o );
}

// A state (section 2.1): an epoch, an orbit and a mass, each adjustable.
struct StateDescription
{
    config::Adjustable< time_frames::Epoch< time_frames::TimeScale::TDB > > epoch{};
    config::Adjustable<> mass{}; // kg
    OrbitDescription orbit{};
};

// An event that ends an arc and which of its occurrences, counted from where its propagation starts in the way it
// flies (section 12.1); a node's axes named (section 7.1), an apsis' none. Section 10.6: a
// function reaching a value, its body, station and axes as a problem's function's (`axes` a function's where it has
// them), the value in its internal unit, crossed in `direction`.
struct ArcEvent
{
    ArcEventKind event{ ArcEventKind::Apogee };
    std::optional< config::Ref< UniverseAxes > > axes{};
    std::int32_t occurrence{ 1 };
    PointFunction function{ PointFunction::Radius };
    std::optional< config::Ref< UniverseBody > > body{};
    std::optional< config::Ref< UniverseStation > > station{};
    double value{ 0.0 };
    Crossing direction{ Crossing::Either };

    [[nodiscard]] bool node() const noexcept
    {
        return event == ArcEventKind::AscendingNode || event == ArcEventKind::DescendingNode;
    }

    [[nodiscard]] bool reached() const noexcept { return event == ArcEventKind::Function; }
};

// The thrust laws (section 6.1): the thrust's direction, its parameters constant over the arc. A further law is a
// further alternative of `ThrustLaw`.

// Along the RTN axes' T; no parameters (`law: along_track`).
struct AlongTrackLaw
{
};

// d = cos b ( cos a A + sin a O ) + sin b H in the frame's axes: a turns in the orbit's plane towards O, b out of it
// towards H; in ICRF the right ascension and the declination.
struct SphericalLaw
{
    ThrustFrame frame{ ThrustFrame::Rtn };
    config::Adjustable<> in_plane{};     // a [rad]
    config::Adjustable<> out_of_plane{}; // b [rad]
};

// d = ( 2u O + 2w H + ( 1 - u^2 - w^2 ) A ) / ( 1 + u^2 + w^2 ): spec 0021 (15)'s projection about A.
struct StereographicLaw
{
    ThrustFrame frame{ ThrustFrame::Rtn };
    config::Adjustable<> u{};
    config::Adjustable<> w{};
};

// The sphere a free costate node moved on (section 7.9; not in a document): with_values sets it, so that the flight's
// partials take the map's at the solver's coordinates w about the node as first written, `centre`.
struct CostateSphere
{
    Vec< double, 5 > centre{ Vec< double, 5 >::Zero() };
    Vec< double, 4 > w{ Vec< double, 4 >::Zero() };
};

// A node of a `costates` law (section 7.9): the costates of ( ln p, f, g, h, k ). A free node moves on its sphere,
// four unknowns about its direction; its size is a gauge.
struct CostateNode
{
    Vec< double, 5 > value{ Vec< double, 5 >::Zero() };
    bool free{ false };
    std::optional< double > scale{}; // the four unknowns' scale; none: 1
    std::optional< CostateSphere > sphere{};
};

// The averaged design's law (section 7.9): the thrust along the primer of the osculating equinoctial elements in fixed
// axes (spec 0028 (16)), the costates at K >= 2 nodes equally spaced over the arc's normalised time, linear between.
struct CostatesLaw
{
    config::Ref< UniverseAxes > axes{};
    std::vector< CostateNode > nodes{};
};

// A thrust law, a tagged record (`type`).
using ThrustLaw = std::variant< AlongTrackLaw, SphericalLaw, StereographicLaw, CostatesLaw >;

// What the engine does in the shadow (section 12.10, spec 0041 (2)): thrust through it, or coast where the light is
// below the threshold.
enum class ArcEclipses : std::uint8_t
{
    Thrust,
    Coast,
};

// An arc's thrust: a thruster of the trajectory's spacecraft, its law and the share of each revolution with the
// engine on, its arcs centred on the nodes of the equator of `axes` (named with a fraction, section 7.1); the engine
// off in the shadow with `eclipses: coast`, where the dynamics' shadow factor is below `light_threshold` (section
// 12.10).
struct ArcThrust
{
    config::Ref< UniverseThruster > thruster{};
    ThrustLaw law{};
    std::optional< config::Adjustable<> > fraction{}; // none: 100 %
    std::optional< config::Ref< UniverseAxes > > axes{};
    std::optional< ArcEclipses > eclipses{};   // none: thrust
    std::optional< double > light_threshold{}; // within ( 0, 1 ); none: 1/2
};

// Where an arc's propagation stops (section 12.1), one of three: a duration flown ahead or back, an epoch, an event.
struct EndCondition
{
    std::optional< config::Adjustable<> > duration{}; // s, 0 or more
    std::optional< config::Adjustable< time_frames::Epoch< time_frames::TimeScale::TDB > > > epoch{};
    std::optional< ArcEvent > event{};
};

// A timeline's entry (section 12.1), its keys by its type: a control point's state (`epoch`, `mass`, `orbit`); an arc
// in flight's `dynamics`, `thrust` and `end`; an impulse's `delta_v`, `law`, `thruster` or `mass_drop` (section 7.3);
// a match's none.
struct TimelineEntry
{
    std::string name{};
    EntryType type{ EntryType::Flight };
    std::optional< config::Adjustable< time_frames::Epoch< time_frames::TimeScale::TDB > > > epoch{};
    std::optional< config::Adjustable<> > mass{}; // kg
    std::optional< OrbitDescription > orbit{};
    config::Ref< UniverseDynamics > dynamics{}; // an arc in flight's
    std::optional< ArcThrust > thrust{};
    std::optional< EndCondition > end{};
    std::optional< config::Adjustable<> > delta_v{}; // km/s
    std::optional< ThrustLaw > law{};
    std::optional< config::Ref< UniverseThruster > > thruster{};
    std::optional< config::Adjustable<> > mass_drop{}; // kg

    [[nodiscard]] bool impulse() const noexcept { return type == EntryType::Impulse; }
    [[nodiscard]] bool control() const noexcept { return type == EntryType::Control; }
    [[nodiscard]] bool match() const noexcept { return type == EntryType::Match; }
    // An arc: arcs 0 to n - 1 are the flight and impulse entries in timeline order.
    [[nodiscard]] bool arc() const noexcept { return type == EntryType::Flight || type == EntryType::Impulse; }
};

struct TrajectoryDescription
{
    std::string name{};
    config::Ref< UniverseSpacecraft > spacecraft{}; // its name empty: none (spec 0042 section 4.8)
    std::vector< TimelineEntry > timeline{};
};

// The timeline's arcs and boundaries (section 12.1), pointers into its trajectory: arc k (from boundary k to k + 1)
// and the control point or match at each of the n + 1 boundaries (null where none; the first where two are written,
// which check_trajectory refuses).
struct Timeline
{
    std::vector< const TimelineEntry* > arcs{};
    std::vector< const TimelineEntry* > boundaries{};

    [[nodiscard]] std::size_t size() const noexcept { return arcs.size(); }
    [[nodiscard]] const TimelineEntry& operator[]( std::size_t k ) const noexcept { return *arcs[k]; }
    [[nodiscard]] const TimelineEntry* control( std::size_t b ) const noexcept
    {
        return boundaries[b] != nullptr && boundaries[b]->control() ? boundaries[b] : nullptr;
    }
    [[nodiscard]] bool match( std::size_t b ) const noexcept
    {
        return boundaries[b] != nullptr && boundaries[b]->match();
    }
};

[[nodiscard]] inline Timeline timeline_of( const TrajectoryDescription& t )
{
    Timeline out;
    out.boundaries.push_back( nullptr );
    for ( const TimelineEntry& e : t.timeline )
    {
        if ( e.arc() )
        {
            out.arcs.push_back( &e );
            out.boundaries.push_back( nullptr );
        }
        else if ( out.boundaries.back() == nullptr )
        {
            out.boundaries.back() = &e;
        }
    }
    return out;
}

// A control point's state (section 2.1); its keys' defaults where one is missing (check_trajectory refuses that).
[[nodiscard]] inline StateDescription state_of( const TimelineEntry& c )
{
    return StateDescription{ .epoch = c.epoch.value_or(
                                 config::Adjustable< time_frames::Epoch< time_frames::TimeScale::TDB > >{} ),
                             .mass = c.mass.value_or( config::Adjustable<>{} ),
                             .orbit = c.orbit.value_or( OrbitDescription{} ) };
}

// A control point at a state, and a match: the entries at a boundary, built in code (section 12.1).
[[nodiscard]] inline TimelineEntry control_point( std::string name, const StateDescription& s )
{
    return TimelineEntry{
        .name = std::move( name ), .type = EntryType::Control, .epoch = s.epoch, .mass = s.mass, .orbit = s.orbit
    };
}

[[nodiscard]] inline TimelineEntry match_point( std::string name )
{
    return TimelineEntry{ .name = std::move( name ), .type = EntryType::Match };
}

// NOLINTEND(readability-redundant-member-init)

namespace detail::trajectory_impl
{

inline constexpr std::string_view component = "dynamics.trajectory";

[[nodiscard]] inline Error error( std::string path, std::string message )
{
    return Error{ .component = std::string{ component }, .message = std::move( message ), .path = std::move( path ) };
}

// An error of another document's checks that this one shares (section 10.5: a function's).
[[nodiscard]] inline Error error_of( std::string_view of, std::string path, std::string message )
{
    return Error{ .component = std::string{ of }, .message = std::move( message ), .path = std::move( path ) };
}

// An entry's address (section 12.2): `timeline.NAME`, and a key under it.
[[nodiscard]] inline std::string entry_path( const TimelineEntry& e, std::string_view key = {} )
{
    return key.empty() ? std::format( "timeline.{}", e.name ) : std::format( "timeline.{}.{}", e.name, key );
}

// "no Thruster named 'hal' (defined: hall); did you mean 'hall'?", the universe's lists' message (section 3.1).
template< class T >
[[nodiscard]] std::string unknown(
    std::string_view what, std::string_view name, const std::vector< T >& list, std::string_view where = {} )
{
    std::vector< std::string_view > defined;
    std::string names;
    for ( const T& x : list )
    {
        defined.push_back( x.name );
        names += std::format( "{}{}", names.empty() ? "" : ", ", x.name );
    }
    return std::format(
        "no {} named '{}'{} ({}){}", what, name, where, names.empty() ? "none defined" : "defined: " + names,
        config::did_you_mean( name, defined ) );
}

template< class T >
[[nodiscard]] const T* named( const std::vector< T >& list, std::string_view name )
{
    const auto i = std::ranges::find( list, name, &T::name );
    return i == list.end() ? nullptr : &*i;
}

// The dynamics that give arc k's states their centre and axes: its own in flight; an impulse's, the nearest arc in
// flight after it, else before it (an impulse keeps its state's centre). Null where no arc is in flight.
[[nodiscard]] inline const config::Ref< UniverseDynamics >* flight_dynamics( const Timeline& t, std::size_t k )
{
    for ( std::size_t j = k; j < t.size(); ++j )
    {
        if ( !t[j].impulse() )
        {
            return &t[j].dynamics;
        }
    }
    for ( std::size_t j = std::min( k, t.size() ); j-- > 0; )
    {
        if ( !t[j].impulse() )
        {
            return &t[j].dynamics;
        }
    }
    return nullptr;
}

[[nodiscard]] inline const config::Ref< UniverseDynamics >* flight_dynamics(
    const TrajectoryDescription& t, std::size_t k )
{
    return flight_dynamics( timeline_of( t ), k );
}

// A control point's or a match's place: its boundary (before arc k boundary k, after the last boundary n) and address.
// NOLINTBEGIN(readability-redundant-member-init)
struct StateAt
{
    std::size_t boundary{ 0 };
    std::string path{};
};
// NOLINTEND(readability-redundant-member-init)

[[nodiscard]] inline std::string_view entry_kind( const TimelineEntry& e ) noexcept
{
    return e.control() ? "control point" : "match";
}

// The control points and matches at their boundaries recorded; a second entry at one boundary refused (section 12.1).
inline void record_places(
    const TrajectoryDescription& t, std::vector< StateAt >& states, std::vector< StateAt >& matches,
    std::vector< Error >& out )
{
    std::size_t b = 0;
    const TimelineEntry* at = nullptr;
    for ( const TimelineEntry& e : t.timeline )
    {
        if ( e.arc() )
        {
            ++b;
            at = nullptr;
            continue;
        }
        if ( at != nullptr )
        {
            out.push_back( error(
                entry_path( e ), std::format(
                                     "a {} beside the {} {}: one entry between two arcs", entry_kind( e ),
                                     entry_kind( *at ), entry_path( *at ) ) ) );
            continue;
        }
        at = &e;
        ( e.control() ? states : matches ).push_back( StateAt{ .boundary = b, .path = entry_path( e ) } );
    }
}

[[nodiscard]] inline Error no_state()
{
    return error( "timeline", "no state: give a control point ('type: control': epoch, mass and orbit)" );
}

// Axes named by a document: `icrf` or one of the universe's (section 7.1).
[[nodiscard]] inline std::optional< std::string > unknown_axes(
    const config::Ref< UniverseAxes >& a, const UniverseDescription& universe )
{
    if ( a.name == icrf_axes || named( universe.axes, a.name ) != nullptr )
    {
        return std::nullopt;
    }
    std::vector< std::string_view > defined{ icrf_axes };
    std::string names{ icrf_axes };
    for ( const UniverseAxes& x : universe.axes )
    {
        defined.push_back( x.name );
        names += std::format( ", {}", x.name );
    }
    return a.name.empty()
               ? std::format( "name the axes: {}", names )
               : std::format(
                     "no Axes named '{}' (defined: {}){}", a.name, names, config::did_you_mean( a.name, defined ) );
}

inline void check_axes(
    const config::Ref< UniverseAxes >& a, const UniverseDescription& universe, const std::string& path,
    std::vector< Error >& out )
{
    if ( auto message = unknown_axes( a, universe ) )
    {
        out.push_back( error( path, std::move( *message ) ) );
    }
}

// A thrust's axes: named with a fraction, not without one.
inline void check_thrust_axes( const TimelineEntry& a, const UniverseDescription& universe, std::vector< Error >& out )
{
    const auto& thrust = a.thrust;
    if ( !thrust )
    {
        return;
    }
    if ( thrust->fraction && !thrust->axes )
    {
        out.push_back( error(
            entry_path( a, "thrust" ),
            "a fraction's arcs are centred on the nodes of an equator: name its axes ('axes: icrf' or the "
            "universe's)" ) );
    }
    else if ( !thrust->fraction && thrust->axes )
    {
        out.push_back(
            error( entry_path( a, "thrust.axes" ), "axes without a fraction: they centre a fraction's arcs" ) );
    }
    else if ( thrust->axes )
    {
        check_axes( *thrust->axes, universe, entry_path( a, "thrust.axes" ), out );
    }
}

// A thrust's light threshold: with `eclipses: coast` alone (section 12.10).
inline void check_thrust_light( const TimelineEntry& a, std::vector< Error >& out )
{
    const auto& thrust = a.thrust;
    if ( thrust && thrust->light_threshold && thrust->eclipses.value_or( ArcEclipses::Thrust ) != ArcEclipses::Coast )
    {
        out.push_back( error(
            entry_path( a, "thrust.light_threshold" ),
            "a light's threshold without 'eclipses: coast': it places the engine's switch in the shadow" ) );
    }
}

// The place over a body (section 9.2): its axes the body's body-fixed ones, its ellipsoid the body's shape.
inline void check_place(
    const config::Ref< UniverseBody >& body, const config::Ref< UniverseAxes >& axes,
    const UniverseDescription& universe, const std::string& path, std::string_view of, std::vector< Error >& out )
{
    const UniverseAxes* a = named( universe.axes, axes.name );
    if ( a == nullptr || a->type != AxesType::BodyFixed || a->body.name != body.name )
    {
        out.push_back( error_of(
            of, path + ".axes",
            std::format(
                "the place over {} is in its body-fixed axes: name axes of type body_fixed and body {}", body.name,
                body.name ) ) );
    }
    const UniverseBody* b = named( universe.bodies, body.name );
    if ( b != nullptr && !b->shape )
    {
        out.push_back( error_of(
            of, path + ".body",
            std::format(
                "the place over {} is geodetic on its ellipsoid: give the body its shape (equatorial_radius and "
                "flattening), or the universe's constants a kernel with its radii",
                body.name ) ) );
    }
}

// Section 11.4: the Jacobi constant's axes turn with two bodies, of date.
inline void check_turning(
    const config::Ref< UniverseAxes >& axes, const UniverseDescription& universe, const std::string& path,
    std::string_view of, std::vector< Error >& out )
{
    const UniverseAxes* a = named( universe.axes, axes.name );
    if ( a == nullptr || a->type != AxesType::Rotating || !a->secondary || a->epoch )
    {
        out.push_back( error_of(
            of, path + ".axes",
            std::format(
                "the Jacobi constant is of axes that turn with two bodies, of date (type: rotating with a secondary, "
                "no epoch), not {}",
                axes.name ) ) );
    }
}

inline void check_station_point(
    const config::Ref< UniverseStation >& station, const UniverseDescription& universe, const std::string& path,
    std::string_view of, std::vector< Error >& out )
{
    if ( named( universe.stations, station.name ) == nullptr )
    {
        out.push_back( error_of( of, path + ".station", unknown( "Station", station.name, universe.stations ) ) );
    }
}

// Spec 0037 (8): the body a station looks at, the universe's and another than the station's own.
inline void check_station_body(
    const config::Ref< UniverseStation >& station, const config::Ref< UniverseBody >& body,
    const UniverseDescription& universe, const std::string& path, std::string_view of, std::vector< Error >& out )
{
    const UniverseStation* s = named( universe.stations, station.name );
    if ( named( universe.bodies, body.name ) == nullptr )
    {
        out.push_back( error_of( of, path + ".body", unknown( "Body", body.name, universe.bodies ) ) );
    }
    else if ( s != nullptr && s->body.name == body.name )
    {
        out.push_back( error_of(
            of, path + ".body",
            std::format(
                "{} stands on {}: a station looks at another body, or at the point without one", s->name,
                body.name ) ) );
    }
}

// A function's body: the universe's; a mean's the centre of the dynamics of its point (`centre`, where known): the mean
// is a coasting flight in that dynamics about its centre (section 9.4).
inline void check_body(
    const config::Ref< UniverseBody >& body, bool mean, std::optional< std::string_view > centre,
    const UniverseDescription& universe, const std::string& path, std::string_view of, std::vector< Error >& out )
{
    if ( named( universe.bodies, body.name ) == nullptr )
    {
        out.push_back( error_of( of, path + ".body", unknown( "Body", body.name, universe.bodies ) ) );
    }
    else if ( mean && centre && *centre != body.name )
    {
        out.push_back( error_of(
            of, path + ".mean",
            std::format(
                "a mean about {}, not the centre of the point's dynamics, {}: the mean is a coasting flight in that "
                "dynamics, about its centre",
                body.name, *centre ) ) );
    }
}

// A function's body: an orbit's about it, none, or the body a station looks at (spec 0037 (8)).
inline void check_function_body(
    const FunctionTraits& ft, const std::optional< config::Ref< UniverseBody > >& body,
    const std::optional< config::Ref< UniverseStation > >& station, bool mean, std::optional< std::string_view > centre,
    const UniverseDescription& universe, const std::string& path, std::string_view of, std::vector< Error >& out )
{
    if ( ft.body && !body )
    {
        out.push_back( error_of( of, path, "the function is of an orbit about a body: write it as BODY.FUNCTION" ) );
    }
    else if ( body && ft.station && station )
    {
        check_station_body( *station, *body, universe, path, of, out );
    }
    else if ( ft.past_body && !body )
    {
        out.push_back(
            error_of( of, path, "the function is of a line past a body: name the body, as STATION.clearance(Moon)" ) );
    }
    else if ( !ft.body && body )
    {
        out.push_back( error_of( of, path + ".body", "the function has no body" ) );
    }
    else if ( body )
    {
        check_body( *body, mean, centre, universe, path, of, out );
    }
}

// Section 10.5: a function's body, station, axes and mean against the catalogue (sections 7.4, 9.2, 9.3 and 10.2), and
// a mean's body the centre of its point's dynamics; the errors of `of` (the problem's component, the trajectory's) at
// `path`.
inline void check_function(
    PointFunction f, const std::optional< config::Ref< UniverseBody > >& body,
    const std::optional< config::Ref< UniverseStation > >& station,
    const std::optional< config::Ref< UniverseAxes > >& axes, bool mean, std::optional< std::string_view > centre,
    const UniverseDescription& universe, const std::string& path, std::string_view of, std::vector< Error >& out )
{
    const FunctionTraits ft = traits( f );
    check_function_body( ft, body, station, mean, centre, universe, path, of, out );
    if ( ft.station && !station )
    {
        out.push_back( error_of( of, path, "the function is a station's look: write it as STATION.FUNCTION" ) );
    }
    else if ( !ft.station && station )
    {
        out.push_back( error_of( of, path + ".station", "the function is not a station's" ) );
    }
    else if ( station )
    {
        check_station_point( *station, universe, path, of, out );
    }
    if ( ft.axes && !axes )
    {
        out.push_back(
            error_of( of, path, "the function depends on the axes: name them, as FUNCTION(icrf) or the universe's" ) );
    }
    else if ( !ft.axes && axes )
    {
        out.push_back( error_of( of, path + ".axes", "the function does not depend on the axes: leave them out" ) );
    }
    else if ( axes )
    {
        if ( auto message = unknown_axes( *axes, universe ) )
        {
            out.push_back( error_of( of, path + ".axes", std::move( *message ) ) );
        }
        else if ( ft.fixed && body )
        {
            check_place( *body, *axes, universe, path, of, out );
        }
        else if ( f == PointFunction::Jacobi )
        {
            check_turning( *axes, universe, path, of, out );
        }
    }
    if ( mean && !ft.mean )
    {
        out.push_back( error_of(
            of, path + ".mean",
            ft.fixed ? "the place has no mean: it is osculating only"
                     : "the function has no mean: only the elements do" ) );
    }
}

// An event's axes: a node's named, an apsis' none; section 10.6: a function's as a problem's function's, but neither
// the mass, the epoch (an epoch is an end of its own) nor a mean (the line refuses it).
inline void check_event_axes( const TimelineEntry& a, const UniverseDescription& universe, std::vector< Error >& out )
{
    const ArcEvent* until = a.end && a.end->event ? &*a.end->event : nullptr;
    if ( until == nullptr )
    {
        return;
    }
    if ( until->reached() )
    {
        if ( until->function == PointFunction::Mass || until->function == PointFunction::Epoch )
        {
            out.push_back( error(
                entry_path( a, "end" ), "an arc's event is of its flight's state: not the mass, and an epoch is an end "
                                        "of its own ('end: EPOCH')" ) );
            return;
        }
        if ( until->function == PointFunction::DeltaV )
        {
            out.push_back( error(
                entry_path( a, "end" ), "delta_v is an impulse's (spec 0036 section 4), not of a flight's state" ) );
            return;
        }
        check_function(
            until->function, until->body, until->station, until->axes, false, std::nullopt, universe,
            entry_path( a, "end" ), component, out );
        return;
    }
    if ( until->node() && !until->axes )
    {
        out.push_back( error(
            entry_path( a, "end" ),
            "a node is of an equator: name its axes, as 'ascending_node(icrf)' or the universe's" ) );
    }
    else if ( !until->node() && until->axes )
    {
        out.push_back( error( entry_path( a, "end" ), "an apsis has no axes; only a node's are named" ) );
    }
    else if ( until->axes )
    {
        check_axes( *until->axes, universe, entry_path( a, "end" ), out );
    }
}

// A costates law's rules (section 7.9): two nodes or more, none all zero or not finite; its axes `icrf` or the
// universe's fixed at an epoch (in axes of date their rotation would belong in the elements' rates); the arc's end a
// duration or an epoch, over which its nodes are spread (an event's end would move them with the flight).
inline void check_costates_law( const TimelineEntry& a, const UniverseDescription& universe, std::vector< Error >& out )
{
    const auto* law = a.thrust ? std::get_if< CostatesLaw >( &a.thrust->law ) : nullptr;
    if ( law == nullptr )
    {
        return;
    }
    const std::string at = entry_path( a, "thrust.law" );
    if ( law->nodes.size() < 2 )
    {
        out.push_back( error(
            at + ".nodes", std::format(
                               "a costates law has two nodes or more (its first at the arc's start, its last at its "
                               "end), got {}",
                               law->nodes.size() ) ) );
    }
    for ( std::size_t i = 0; i < law->nodes.size(); ++i )
    {
        const Vec< double, 5 >& v = law->nodes[i].value;
        if ( !v.allFinite() || !( v.squaredNorm() > 0.0 ) )
        {
            out.push_back( error(
                std::format( "{}.nodes[{}]", at, i ),
                "a node's costates give the thrust's direction: finite and not all zero" ) );
        }
    }
    if ( auto message = unknown_axes( law->axes, universe ) )
    {
        out.push_back( error( at + ".axes", std::move( *message ) ) );
    }
    else if ( const UniverseAxes* x = named( universe.axes, law->axes.name ); x != nullptr && !x->epoch )
    {
        out.push_back( error(
            at + ".axes",
            std::format(
                "the axes '{}' are of date; a costates law's are fixed: icrf, or axes with an epoch", x->name ) ) );
    }
    if ( a.end && a.end->event )
    {
        out.push_back( error(
            entry_path( a, "end" ),
            "a costates law's nodes are spread over the arc's propagation: end it at a duration or an epoch, not an "
            "event" ) );
    }
}

// Spec 0036 section 2: a Keplerian orbit's semi-major axis or periapsis radius, one of the two, a's sign with e's (no
// semi-major axis for the parabola) and the true anomaly inside the asymptotes; an asymptote off its axes' pole. On the
// values as written, free or fixed.
inline void check_orbit_form( const OrbitDescription& orbit, const std::string& path, std::vector< Error >& out )
{
    constexpr double pi = 3.141592653589793; // NOLINT(modernize-use-std-numbers): the tier-K headers' form
    if ( const auto* k = std::get_if< KeplerianOrbit >( &orbit ) )
    {
        if ( k->semi_major_axis.has_value() == k->periapsis_radius.has_value() )
        {
            out.push_back( error(
                path, k->semi_major_axis ? "'semi_major_axis' and 'periapsis_radius' both given: one of the two"
                                         : "give 'semi_major_axis' or 'periapsis_radius'" ) );
            return;
        }
        const double e = k->eccentricity.value;
        if ( k->semi_major_axis )
        {
            const double a = k->semi_major_axis->value;
            if ( e == 1.0 )
            {
                out.push_back(
                    error( path + ".semi_major_axis", "a parabola has no semi-major axis: give 'periapsis_radius'" ) );
            }
            else if ( e > 1.0 && a >= 0.0 )
            {
                out.push_back( error(
                    path + ".semi_major_axis",
                    std::format( "a hyperbola's semi_major_axis is negative, a = -mu / v_infinity^2 (e {})", e ) ) );
            }
            else if ( e < 1.0 && a <= 0.0 )
            {
                out.push_back( error(
                    path + ".semi_major_axis", std::format( "an ellipse's semi_major_axis is positive (e {})", e ) ) );
            }
        }
        if ( e >= 1.0 && 1.0 + e * std::cos( k->true_anomaly.value ) <= 0.0 )
        {
            out.push_back( error(
                path + ".true_anomaly", std::format(
                                            "the true anomaly is beyond the asymptotes: within +-{:.6g} deg for e {}",
                                            std::acos( -1.0 / e ) * 180.0 / pi, e ) ) );
        }
    }
    else if ( const auto* s = std::get_if< AsymptoteOrbit >( &orbit ) )
    {
        if ( std::abs( std::cos( s->declination.value ) ) < 1e-9 )
        {
            out.push_back( error(
                path + ".declination",
                "the asymptote is along its axes' pole: the B-plane's T (S x z) is not defined there" ) );
        }
    }
}

// A state's centre: one of the universe's bodies; another than its arc's dynamics' centre is taken about that at its
// epoch before the flight (section 9.4).
inline void check_centre(
    const StateDescription& s, const UniverseDescription& universe, const std::string& path, std::vector< Error >& out )
{
    const auto& center = orbit_center( s.orbit );
    if ( named( universe.bodies, center.name ) == nullptr )
    {
        out.push_back( error( path + ".orbit.center", unknown( "Body", center.name, universe.bodies ) ) );
    }
    check_axes( orbit_frame( s.orbit ), universe, path + ".orbit.frame", out );
    check_orbit_form( s.orbit, path + ".orbit", out );
}

// Whether a force term has a mass (drag, radiation pressure: spec 0026).
[[nodiscard]] inline bool has_mass( const ForceDescription& f )
{
    return std::visit( []( const auto& x ) { return requires { x.mass_parameter; }; }, f );
}

// The trajectory's spacecraft in its universe: `found` null where it has none (`given` false) or names one that is not
// the universe's, which check_trajectory refuses.
struct Craft
{
    const UniverseSpacecraft* found{ nullptr };
    bool given{ false };
};

// A thruster on the trajectory's spacecraft.
inline void check_thruster(
    const config::Ref< UniverseThruster >& thruster, const Craft& of, const std::string& path,
    std::vector< Error >& out )
{
    const UniverseSpacecraft* craft = of.found;
    if ( !of.given )
    {
        out.push_back( error(
            path,
            std::format( "thruster '{}' is a spacecraft's: give the trajectory its spacecraft", thruster.name ) ) );
    }
    else if ( craft != nullptr && named( craft->thrusters, thruster.name ) == nullptr )
    {
        out.push_back( error(
            path,
            unknown(
                "thruster", thruster.name, craft->thrusters, std::format( " on spacecraft '{}'", craft->name ) ) ) );
    }
}

// An impulse's rules (section 7.3): an instant (no dynamics, thrust or end), `delta_v` and `law` both or neither, a
// thruster or a drop, a thruster with `delta_v`.
inline void check_impulse( const TimelineEntry& a, const Craft& craft, std::vector< Error >& out )
{
    if ( !a.dynamics.name.empty() )
    {
        out.push_back( error( entry_path( a, "dynamics" ), "an impulse is an instant: no dynamics" ) );
    }
    if ( a.thrust )
    {
        out.push_back( error(
            entry_path( a, "thrust" ), "an impulse is an instant: no thrust (its delta_v and law are its burn)" ) );
    }
    if ( a.end )
    {
        out.push_back( error( entry_path( a, "end" ), "an impulse is an instant: no end" ) );
    }
    if ( a.delta_v && !a.law )
    {
        out.push_back( error( entry_path( a ), "'delta_v' without 'law': an impulse's direction is its law" ) );
    }
    else if ( a.law && !a.delta_v )
    {
        out.push_back( error( entry_path( a ), "'law' without 'delta_v'" ) );
    }
    if ( a.law && std::holds_alternative< CostatesLaw >( *a.law ) )
    {
        out.push_back( error(
            entry_path( a, "law" ),
            "an impulse is an instant: its law is a direction in the state's axes, not costates "
            "over a duration" ) );
    }
    if ( a.thruster && a.mass_drop )
    {
        out.push_back( error(
            entry_path( a ),
            "'thruster' and 'mass_drop' both given: the mass falls by the rocket equation or by the drop" ) );
    }
    else if ( a.thruster && !a.delta_v )
    {
        out.push_back( error(
            entry_path( a, "thruster" ),
            "a thruster without 'delta_v': it gives the mass after a burn by the rocket equation" ) );
    }
    else if ( const auto& thruster = a.thruster )
    {
        check_thruster( *thruster, craft, entry_path( a, "thruster" ), out );
    }
}

// An arc's end (section 12.1): one of a duration (0 or more), an epoch and an event.
inline void check_end( const TimelineEntry& a, std::vector< Error >& out )
{
    if ( !a.end )
    {
        out.push_back( error(
            entry_path( a ), "an arc in flight has an 'end': a duration, an epoch or an event where it stops" ) );
        return;
    }
    const EndCondition& e = *a.end;
    const int given = ( e.duration ? 1 : 0 ) + ( e.epoch ? 1 : 0 ) + ( e.event ? 1 : 0 );
    if ( given != 1 )
    {
        out.push_back( error( entry_path( a, "end" ), "an end is one of a duration, an epoch and an event" ) );
    }
    else if ( e.duration && !( e.duration->value >= 0.0 ) )
    {
        out.push_back( error(
            entry_path( a, "end" ),
            "a duration is 0 or more: the arc flies it ahead or back, its direction the timeline's (section 2.2)" ) );
    }
}

// The keys of other types refused on an entry (section 12.1); an impulse's own refusals are check_impulse's.
inline void refuse_keys( const TimelineEntry& a, std::vector< Error >& out )
{
    const auto refuse = [&]( bool given, std::string_view key, std::string_view whose, std::string_view hint = {} )
    {
        if ( given )
        {
            out.push_back( error( entry_path( a, key ), std::format( "only {} has '{}'{}", whose, key, hint ) ) );
        }
    };
    const bool control = a.control();
    const bool flight = a.type == EntryType::Flight;
    const bool impulse = a.impulse();
    constexpr std::string_view a_control = "a control point ('type: control')";
    constexpr std::string_view a_flight = "an arc in flight";
    constexpr std::string_view an_impulse = "an impulse ('type: impulse')";
    refuse( !control && a.epoch.has_value(), "epoch", a_control );
    refuse( !control && a.mass.has_value(), "mass", a_control );
    refuse( !control && a.orbit.has_value(), "orbit", a_control );
    refuse( !flight && !impulse && !a.dynamics.name.empty(), "dynamics", a_flight );
    refuse( !flight && !impulse && a.thrust.has_value(), "thrust", a_flight );
    refuse( !flight && !impulse && a.end.has_value(), "end", a_flight );
    refuse( !impulse && a.delta_v.has_value(), "delta_v", an_impulse );
    // An arc in flight's law and thruster are its thrust's.
    constexpr std::string_view thrusts = "; an arc in flight's is its thrust's";
    refuse( !impulse && a.law.has_value(), "law", an_impulse, flight ? thrusts : "" );
    refuse( !impulse && a.thruster.has_value(), "thruster", an_impulse, flight ? thrusts : "" );
    refuse( !impulse && a.mass_drop.has_value(), "mass_drop", an_impulse );
}

// An arc in flight's rules: its dynamics, its thruster, its end.
inline void check_flight(
    const TimelineEntry& a, const Craft& craft, const UniverseDescription& universe, std::vector< Error >& out )
{
    if ( a.dynamics.name.empty() )
    {
        out.push_back( error( entry_path( a, "dynamics" ), "an arc in flight names its dynamics" ) );
    }
    else if ( named( universe.dynamics, a.dynamics.name ) == nullptr )
    {
        out.push_back(
            error( entry_path( a, "dynamics" ), unknown( "UniverseDynamics", a.dynamics.name, universe.dynamics ) ) );
    }
    else if ( !craft.given && std::ranges::any_of( named( universe.dynamics, a.dynamics.name )->forces, has_mass ) )
    {
        out.push_back( error(
            entry_path( a, "dynamics" ),
            std::format(
                "the mass acts in '{}' (drag or radiation pressure) and is a spacecraft's: give the trajectory its "
                "spacecraft",
                a.dynamics.name ) ) );
    }
    if ( const auto& thrust = a.thrust )
    {
        check_thruster( thrust->thruster, craft, entry_path( a, "thrust.thruster" ), out );
    }
    check_thrust_axes( a, universe, out );
    check_thrust_light( a, out );
    check_end( a, out );
    check_event_axes( a, universe, out );
    check_costates_law( a, universe, out );
}

// A control point's rules: its three keys, its orbit's centre and form.
inline void check_control( const TimelineEntry& a, const UniverseDescription& universe, std::vector< Error >& out )
{
    std::string missing;
    for ( const auto& [given, key] :
          { std::pair{ a.epoch.has_value(), "epoch" }, std::pair{ a.mass.has_value(), "mass" },
            std::pair{ a.orbit.has_value(), "orbit" } } )
    {
        if ( !given )
        {
            missing += std::format( "{}'{}'", missing.empty() ? "" : ", ", key );
        }
    }
    if ( !missing.empty() )
    {
        out.push_back( error(
            entry_path( a ),
            std::format( "a control point is a state: its epoch, mass and orbit (missing {})", missing ) ) );
        return;
    }
    check_centre( state_of( a ), universe, entry_path( a ), out );
}

// An entry's own checks by its type.
inline void check_entry(
    const TimelineEntry& a, const Craft& craft, const UniverseDescription& universe, std::vector< Error >& out )
{
    refuse_keys( a, out );
    switch ( a.type )
    {
    case EntryType::Impulse:
        check_impulse( a, craft, out );
        break;
    case EntryType::Flight:
        check_flight( a, craft, universe, out );
        break;
    case EntryType::Control:
        check_control( a, universe, out );
        break;
    case EntryType::Match:
        break;
    }
}

// Each match between two neighbouring states, and at most one there (section 2.2).
inline void check_matches(
    const std::vector< StateAt >& states, const std::vector< StateAt >& matches, std::vector< Error >& out )
{
    std::vector< std::size_t > used( states.size(), 0 );
    for ( const StateAt& m : matches )
    {
        const auto after = std::ranges::find_if( states, [&]( const StateAt& s ) { return s.boundary > m.boundary; } );
        if ( after == states.begin() )
        {
            out.push_back( error(
                m.path,
                std::format(
                    "a 'match' before the first state ({}): nothing propagates to it", states.front().path ) ) );
        }
        else if ( after == states.end() )
        {
            out.push_back( error(
                m.path,
                std::format( "a 'match' after the last state ({}): nothing propagates to it", states.back().path ) ) );
        }
        else if ( const auto j = static_cast< std::size_t >( after - states.begin() ); used[j]++ > 0 )
        {
            out.push_back( error(
                m.path,
                std::format( "a second 'match' between the states at {} and {}", states[j - 1].path, after->path ) ) );
        }
    }
}

} // namespace detail::trajectory_impl

// The checks of a trajectory against its universe (spec 0032 sections 2.2, 6.1 and 12.1), every error at its address
// (`timeline.raise.thrust.thruster`; `load_trajectory` locates them in the file): at least one control point and one
// arc in flight; each entry's keys its type's, a control point with its epoch, mass and orbit, each arc in flight with
// its dynamics and its end (one of a duration, an epoch and an event), each impulse by section 7.3's rules; one entry
// at most between two arcs; at most one match between two neighbouring control points and none before the first or
// after the last; the spacecraft, each arc's dynamics, each thruster (on the trajectory's spacecraft) and each state's
// centre in the universe; the axes of each orbit, each fraction and each node event named, `icrf` or the universe's
// (section 7.1); a costates law's rules (section 7.9). Empty: none.
[[nodiscard]] std::vector< Error > check_trajectory(
    const TrajectoryDescription& t, const UniverseDescription& universe );

// A state's orbit in Cartesian form (spec 0032 sections 6.3 and 10.1): position and velocity [km, km/s] about the
// centre in the orbit's own axes (`frame`; the flight turns them into ICRF's, section 7.1, with the transport term for
// a Cartesian orbit's relative velocity), the elements or the components at their values; gm the centre's
// [km^3/s^2], unused by a Cartesian orbit. `orbit_state_of` is the same for any scalar (trajectory.cpp's partials).
template< class T, class Value >
[[nodiscard]] Vec6< T > orbit_state_of( const OrbitDescription& orbit, double gm, const Value& value )
{
    if ( const auto* c = std::get_if< CartesianOrbit >( &orbit ) )
    {
        return Vec6< T >{ value( c->x, 0 ),  value( c->y, 1 ),  value( c->z, 2 ),
                          value( c->vx, 3 ), value( c->vy, 4 ), value( c->vz, 5 ) };
    }
    if ( const auto* s = std::get_if< AsymptoteOrbit >( &orbit ) )
    {
        return asymptote_state(
            value( s->periapsis_radius, 0 ), value( s->v_infinity, 1 ), value( s->right_ascension, 2 ),
            value( s->declination, 3 ), value( s->b_plane_angle, 4 ), value( s->true_anomaly, 5 ),
            s->direction == AsymptoteDirection::Incoming, gm );
    }
    const auto& k = std::get< KeplerianOrbit >( orbit );
    if ( k.periapsis_radius )
    {
        return keplerian_periapsis_state(
            value( *k.periapsis_radius, 0 ), value( k.eccentricity, 1 ), value( k.inclination, 2 ), value( k.node, 3 ),
            value( k.argument_of_perigee, 4 ), value( k.true_anomaly, 5 ), gm );
    }
    const config::Adjustable<> a = k.semi_major_axis.value_or( config::Adjustable<>{} );
    return keplerian_state(
        value( a, 0 ), value( k.eccentricity, 1 ), value( k.inclination, 2 ), value( k.node, 3 ),
        value( k.argument_of_perigee, 4 ), value( k.true_anomaly, 5 ), gm );
}

[[nodiscard]] inline Vec6d orbit_state( const OrbitDescription& orbit, double gm )
{
    return orbit_state_of< double >( orbit, gm, []( const config::Adjustable<>& v, int ) { return v.value; } );
}

} // namespace lunorbit::dynamics
