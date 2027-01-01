// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Trajectory documents (lunorbit/dynamics/host/trajectory_config.hpp; spec 0032 increments 3.1 and 3.2).
#include <cmath>
#include <cstddef>
#include <format>
#include <fstream>
#include <iterator>
#include <numbers>
#include <optional>
#include <string>
#include <string_view>
#include <variant>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/elements.hpp"
#include "lunorbit/dynamics/host/arc_plan.hpp"
#include "lunorbit/dynamics/host/trajectory_config.hpp"
#include "lunorbit/dynamics/host/trajectory_description.hpp"
#include "lunorbit/dynamics/host/universe.hpp"
#include "lunorbit/dynamics/host/universe_config.hpp"
#include "lunorbit/host/config/adjustable.hpp"
#include "lunorbit/host/config/codec.hpp"
#include "lunorbit/host/config/yaml.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/config.hpp"

namespace lunorbit_unity_id
{
namespace
{

namespace cfg = lunorbit::config;
namespace dyn = lunorbit::dynamics;
using Tdb = lunorbit::time_frames::Epoch< lunorbit::time_frames::TimeScale::TDB >;

// The examples' universe (`reports/scenario-examples/earth.yaml`) with a second spacecraft, read alone: the
// trajectory's checks need its names and centres only.
constexpr std::string_view earth = R"(schema_version: 1
kind: universe
name: earth
bodies:
  - name: Earth
    gm: 398600.4415 km^3/s^2
    radius: 6378.1363 km
    j2: 1.0826359e-3
  - name: Moon
    gm: 4902.8 km^3/s^2
  - name: Sun
    gm: 1.32712440018e11 km^3/s^2
spacecraft:
  - name: sat
    thrusters:
      - name: hall
        thrust: 46 mN
        specific_impulse: = 1300 s in (1200 s, 1400 s)
  - name: other
    thrusters:
      - name: ion
        thrust: 20 mN
        specific_impulse: 3000 s
dynamics:
  - name: full
    center: Earth
    forces:
      - type: point_mass
        body: Earth
      - type: third_body
        body: Moon
      - type: third_body
        body: Sun
  - name: lunar
    center: Moon
    forces:
      - type: point_mass
        body: Moon
)";

// The examples' trajectories (`reports/scenario-examples/raise.yaml`, `two-ended.yaml`).
constexpr std::string_view raise = R"(schema_version: 2
kind: trajectory
name: raise
spacecraft: sat

timeline:
  - name: injection
    type: control
    epoch: 2030-03-01T00:00:00 TDB
    mass: 1042 kg
    orbit:
      type: keplerian
      center: Earth
      frame: icrf
      semi_major_axis: 6878 km
      eccentricity: 0.001
      inclination: 53 deg
      node: 0 deg in (-180 deg, 180 deg)
      argument_of_perigee: 0 deg
      true_anomaly: 0 deg
  - name: coast                 # from the injection orbit to the first apogee
    dynamics: full
    end: apogee

  - name: raise                 # it continues where coast ends
    dynamics: full
    thrust:
      thruster: hall
      law: along_track
      fraction: = 80 % in (5 %, 100 %)
      axes: icrf
    end: 150 d in (90 d, 240 d) | 10 d
)";

constexpr std::string_view two_ended = R"(schema_version: 2
kind: trajectory
name: two-ended
spacecraft: sat

timeline:
  - name: injection
    type: control
    epoch: 2030-03-01T00:00:00 TDB
    mass: 1042 kg
    orbit:
      type: keplerian
      center: Earth
      frame: icrf
      semi_major_axis: 6878 km
      eccentricity: 0.001
      inclination: 53 deg
      node: 0 deg
      argument_of_perigee: 0 deg
      true_anomaly: 0 deg
  - name: climb                 # forward from the injection state
    dynamics: full
    thrust:
      thruster: hall
      law: along_track
    end: 60 d in (30 d, 90 d)

  - name: meet
    type: match
  - name: drift                 # backward to the meeting, before approach
    dynamics: full
    end: 20 d in (0 d, 60 d)

  - name: approach              # backward from the slot's state
    dynamics: full
    thrust:
      thruster: hall
      law: along_track
    end: 40 d in (20 d, 80 d)
  - name: slot
    type: control
    epoch: 2030-07-01T00:00:00 TDB in (2030-06-01T00:00:00 TDB, 2030-08-01T00:00:00 TDB) | 1 d
    mass: 980 kg in (800 kg, 1042 kg) | 10 kg
    orbit:
      type: keplerian
      center: Earth
      frame: icrf
      semi_major_axis: 7578 km
      eccentricity: 0.001
      inclination: 53 deg
      node: 30 deg
      argument_of_perigee: 0 deg
      true_anomaly: 0 deg in (-180 deg, 180 deg)
)";

[[nodiscard]] const dyn::UniverseDescription& universe()
{
    static const dyn::UniverseDescription u = []
    {
        auto r = dyn::read_universe( earth, "earth.yaml" );
        REQUIRE( r );
        return *r;
    }();
    return u;
}

[[nodiscard]] Tdb epoch( std::string_view text )
{
    auto e = cfg::Scalar< Tdb >::read( text );
    REQUIRE( e );
    return *e;
}

constexpr double day = 86'400.0;
constexpr double deg = std::numbers::pi / 180.0;

// The errors of a trajectory read, each as "source: path: message".
[[nodiscard]] std::vector< std::string > errors_of( std::string_view yaml )
{
    const auto t = dyn::read_trajectory( yaml, universe(), "t.yaml" );
    REQUIRE_FALSE( t );
    std::vector< std::string > out;
    for ( const lunorbit::Error& e : t.error() )
    {
        out.push_back( std::format( "{}: {}: {}", e.source, e.path, e.message ) );
    }
    return out;
}

// raise with one line replaced.
[[nodiscard]] std::string raise_with( std::string_view from, std::string_view to )
{
    std::string s{ raise };
    const auto at = s.find( from );
    REQUIRE( at != std::string::npos );
    s.replace( at, from.size(), to );
    return s;
}

[[nodiscard]] std::string two_ended_with( std::string_view from, std::string_view to )
{
    std::string s{ two_ended };
    const auto at = s.find( from );
    REQUIRE( at != std::string::npos );
    s.replace( at, from.size(), to );
    return s;
}

[[nodiscard]] std::string text_of( const char* path )
{
    std::ifstream in( path );
    return { std::istreambuf_iterator< char >( in ), std::istreambuf_iterator< char >() };
}

TEST_CASE(
    "Trajectory documents: the examples read, written, read back (spec 0032 increment 3.1)", "[trajectory][config]" )
{
    const auto r = dyn::read_trajectory( raise, universe(), "raise.yaml" );
    REQUIRE( r );
    const dyn::TrajectoryDescription& t = *r;
    CHECK( t.name == "raise" );
    CHECK( t.spacecraft.name == "sat" );
    REQUIRE( t.timeline.size() == 3 );

    const dyn::TimelineEntry& injection = t.timeline[0];
    CHECK( injection.name == "injection" );
    CHECK( injection.type == dyn::EntryType::Control );
    REQUIRE( injection.epoch );
    REQUIRE( injection.mass );
    REQUIRE( injection.orbit );
    const dyn::StateDescription s = dyn::state_of( injection );
    CHECK( s.epoch.value == epoch( "2030-03-01T00:00:00 TDB" ) );
    CHECK_FALSE( s.epoch.free );
    CHECK( s.mass.value == 1042.0 );
    const auto& orbit = std::get< dyn::KeplerianOrbit >( s.orbit );
    CHECK( orbit.center.name == "Earth" );
    CHECK( orbit.frame.name == "icrf" );
    REQUIRE( orbit.semi_major_axis );
    CHECK( orbit.semi_major_axis.value_or( cfg::Adjustable<>{} ).value == 6878.0 );
    CHECK_FALSE( orbit.periapsis_radius );
    CHECK( orbit.eccentricity.value == 0.001 );
    CHECK( std::abs( orbit.inclination.value - 53.0 * deg ) < 1e-15 );
    CHECK( orbit.node.free );
    CHECK( orbit.node.min == -std::numbers::pi );
    CHECK( orbit.node.max == std::numbers::pi );

    const dyn::TimelineEntry& coast = t.timeline[1];
    CHECK( coast.name == "coast" );
    CHECK( coast.type == dyn::EntryType::Flight );
    CHECK( coast.dynamics.name == "full" );
    CHECK_FALSE( coast.thrust );
    REQUIRE( coast.end );
    const dyn::EndCondition coast_end = coast.end.value_or( dyn::EndCondition{} );
    CHECK_FALSE( coast_end.duration );
    CHECK_FALSE( coast_end.epoch );
    REQUIRE( coast_end.event );
    const dyn::ArcEvent until = coast_end.event.value_or( dyn::ArcEvent{} );
    CHECK( until.event == dyn::ArcEventKind::Apogee );
    CHECK( until.occurrence == 1 );

    const dyn::TimelineEntry& burn = t.timeline[2];
    REQUIRE( burn.thrust );
    const dyn::ArcThrust thrust = burn.thrust.value_or( dyn::ArcThrust{} );
    CHECK( thrust.thruster.name == "hall" );
    CHECK( std::holds_alternative< dyn::AlongTrackLaw >( thrust.law ) );
    REQUIRE( thrust.fraction );
    const cfg::Adjustable<> fraction = thrust.fraction.value_or( cfg::Adjustable<>{} );
    CHECK( fraction.value == 0.8 );
    CHECK_FALSE( fraction.free );
    CHECK( fraction.min == 0.05 );
    CHECK( fraction.max == 1.0 );
    REQUIRE( burn.end );
    REQUIRE( burn.end.value_or( dyn::EndCondition{} ).duration );
    const cfg::Adjustable<> duration =
        burn.end.value_or( dyn::EndCondition{} ).duration.value_or( cfg::Adjustable<>{} );
    CHECK( duration.value == 150.0 * day );
    CHECK( duration.free );
    CHECK( duration.min == 90.0 * day );
    CHECK( duration.max == 240.0 * day );
    CHECK( duration.scale == 10.0 * day );

    // The timeline's arcs and boundaries (section 12.1).
    const dyn::Timeline timeline = dyn::timeline_of( t );
    REQUIRE( timeline.size() == 2 );
    CHECK( timeline.arcs[0] == &coast );
    CHECK( timeline.arcs[1] == &burn );
    CHECK( timeline.control( 0 ) == &injection );
    CHECK( timeline.boundaries[1] == nullptr );
    CHECK( timeline.boundaries[2] == nullptr );

    const std::string written = dyn::write_trajectory( t );
    INFO( written );
    const auto back = dyn::read_trajectory( written, universe() );
    REQUIRE( back );
    CHECK( cfg::same( *back, t ) );
    CHECK( written.find( "end: apogee" ) != std::string::npos );
    CHECK( written.find( "end: 12960000 s in (7776000 s, 20736000 s) | 864000 s" ) != std::string::npos ); // internal
    CHECK( written.find( "      eccentricity: 0.001\n" ) != std::string::npos ); // a plain number, as it reads back

    const auto two = dyn::read_trajectory( two_ended, universe(), "two-ended.yaml" );
    REQUIRE( two );
    REQUIRE( two->timeline.size() == 6 );
    CHECK( two->timeline[2].match() );
    REQUIRE( two->timeline[5].control() );
    const dyn::StateDescription slot = dyn::state_of( two->timeline[5] );
    CHECK( slot.epoch.free );
    CHECK( slot.epoch.value == epoch( "2030-07-01T00:00:00 TDB" ) );
    CHECK( slot.epoch.min == epoch( "2030-06-01T00:00:00 TDB" ) );
    CHECK( slot.epoch.scale == day );
    CHECK( slot.mass.free );
    CHECK( slot.mass.scale == 10.0 );
    const dyn::Timeline two_timeline = dyn::timeline_of( *two );
    REQUIRE( two_timeline.size() == 3 );
    CHECK( two_timeline.match( 1 ) );
    CHECK( two_timeline.control( 3 ) == &two->timeline[5] );
    const std::string written_two = dyn::write_trajectory( *two );
    INFO( written_two );
    CHECK( written_two.find( "type: match" ) != std::string::npos );
    CHECK( written_two.find( "type: control" ) != std::string::npos );
    const auto back_two = dyn::read_trajectory( written_two, universe() );
    REQUIRE( back_two );
    CHECK( cfg::same( *back_two, *two ) );

    // The examples' plans (increment 3.3): raise forward from its state; two-ended forward to the match and backward
    // from the slot's state to it.
    const auto raise_plan = dyn::arc_plan( t );
    REQUIRE( raise_plan );
    REQUIRE( raise_plan->chains.size() == 1 );
    CHECK( raise_plan->chains[0].arcs == std::vector< std::size_t >{ 0, 1 } );
    CHECK( raise_plan->meetings.empty() );
    const auto two_plan = dyn::arc_plan( *two );
    REQUIRE( two_plan );
    CHECK( two_plan->arcs[0].direction == dyn::ArcDirection::Forward );
    CHECK( two_plan->arcs[1].direction == dyn::ArcDirection::Backward );
    CHECK( two_plan->arcs[2].direction == dyn::ArcDirection::Backward );
    REQUIRE( two_plan->meetings.size() == 1 );
    CHECK( two_plan->meetings[0].boundary == 1 );
    CHECK( two_plan->meetings[0].backward_arc == std::optional< std::size_t >{ 1 } );

    // An occurrence other than the first: the long form, written back as one.
    const auto third = dyn::read_trajectory(
        raise_with( "end: apogee", "end:\n      event: apogee\n      occurrence: 3" ), universe() );
    REQUIRE( third );
    CHECK( third->timeline[1].end.value_or( dyn::EndCondition{} ).event.value_or( dyn::ArcEvent{} ).occurrence == 3 );
    const std::string written_third = dyn::write_trajectory( *third );
    INFO( written_third );
    CHECK( written_third.find( "occurrence: 3" ) != std::string::npos );
}

TEST_CASE(
    "Trajectory documents: the arcs' rules and the references, each error located (spec 0032 increment 3.1)",
    "[trajectory][config]" )
{
    using V = std::vector< std::string >;
    constexpr std::string_view state = "    epoch: 2030-03-01T00:00:00 TDB\n    mass: 1 kg\n    orbit:\n"
                                       "      type: keplerian\n      center: Earth\n      frame: icrf\n"
                                       "      semi_major_axis: 7000 km\n      eccentricity: 0\n"
                                       "      inclination: 0 deg\n      node: 0 deg\n"
                                       "      argument_of_perigee: 0 deg\n      true_anomaly: 0 deg\n";
    // Section 12.1's rules: each entry's keys its type's.
    CHECK(
        errors_of( raise_with( "    end: apogee", "    end:\n      duration: 1 d\n      event: apogee" ) ) ==
        V{ "t.yaml:24:17: timeline.coast.end.duration: an end is one of a duration, an epoch and an event" } );
    CHECK(
        errors_of( raise_with( "    end: apogee\n", "" ) ) ==
        V{ "t.yaml:21:5: timeline.coast: an arc in flight has an 'end': a duration, an epoch or an event where it "
           "stops" } );
    CHECK(
        errors_of( raise_with( "    mass: 1042 kg\n", "" ) ) ==
        V{ "t.yaml:7:5: timeline.injection: a control point is a state: its epoch, mass and orbit (missing 'mass')" } );
    CHECK(
        errors_of( raise_with( "    mass: 1042 kg\n", "    mass: 1042 kg\n    end: 1 d\n" ) ) ==
        V{ "t.yaml:11:10: timeline.injection.end: only an arc in flight has 'end'" } );
    CHECK(
        errors_of( two_ended_with( "    type: match", "    type: match\n    dynamics: full" ) ) ==
        V{ "t.yaml:30:15: timeline.meet.dynamics: only an arc in flight has 'dynamics'" } );
    CHECK(
        errors_of( raise_with( "    end: apogee", "    end: -1 d" ) ) ==
        V{ "t.yaml:23:10: timeline.coast.end: a duration is 0 or more: the arc flies it ahead or back, its direction "
           "the timeline's" } );
    CHECK(
        errors_of( two_ended_with(
            "    type: match\n", std::format( "    type: match\n  - name: second\n    type: control\n{}", state ) ) ) ==
        V{ "t.yaml:30:5: timeline.second: a control point beside the match timeline.meet: one entry between two "
           "arcs" } );
    // Section 2.2's rules on the control points and matches.
    std::string none{ raise };
    none.erase(
        none.find( "  - name: injection" ), none.find( "  - name: coast" ) - none.find( "  - name: injection" ) );
    CHECK(
        errors_of( none ) ==
        V{ "t.yaml:6:1: timeline: no state: give a control point ('type: control': epoch, mass and orbit)" } );
    CHECK(
        errors_of( raise_with(
            "    end: 150 d in (90 d, 240 d) | 10 d",
            "    end: 150 d in (90 d, 240 d) | 10 d\n  - name: late\n    type: match" ) ) ==
        V{ "t.yaml:33:5: timeline.late: a 'match' after the last state (timeline.injection): nothing propagates to "
           "it" } );
    CHECK(
        errors_of( raise_with(
            "  - name: injection\n",
            "  - name: m0\n    type: match\n  - name: early\n    dynamics: full\n    end: 1 d\n"
            "  - name: injection\n" ) ) == V{ "t.yaml:7:5: timeline.m0: a 'match' before the first state "
                                              "(timeline.injection): nothing propagates to it" } );
    CHECK(
        errors_of( two_ended_with(
            "  - name: approach", "  - name: second\n    type: match\n  - name: extra\n    dynamics: full\n    end: 1 "
                                  "d\n  - name: approach" ) ) ==
        V{ "t.yaml:34:5: timeline.second: a second 'match' between the states at timeline.injection and "
           "timeline.slot" } );
    // A version-1 trajectory, refused with the way to the timeline.
    CHECK(
        errors_of( "schema_version: 1\nkind: trajectory\nname: old\nspacecraft: sat\narcs:\n  - name: coast\n" ) ==
        V{ "t.yaml:5:1: arcs: a trajectory's entries are its `timeline` since schema_version 2 (spec 0032 section 12): "
           "its states as `type: control` entries, `start: match` as a `type: match` entry, `duration` and `until` as "
           "`end`" } );
    // The references into the universe, resolved in the read; a thruster on another spacecraft after it; a centre
    // other than the dynamics' is the flight's (spec 0032 section 9.4).
    CHECK(
        errors_of( raise_with( "spacecraft: sat", "spacecraft: sta" ) ) ==
        V{ "t.yaml:4:13: spacecraft: no Spacecraft named 'sta' (defined: sat, other); did you mean 'sat'?" } );
    CHECK(
        errors_of( raise_with( "      thruster: hall", "      thruster: hal" ) ) ==
        V{ "t.yaml:28:17: timeline.raise.thrust.thruster: no Thruster named 'hal' (defined: hall, ion); did you mean "
           "'hall'?" } );
    CHECK(
        errors_of( raise_with( "      thruster: hall", "      thruster: ion" ) ) ==
        V{ "t.yaml:28:17: timeline.raise.thrust.thruster: no thruster named 'ion' on spacecraft 'sat' (defined: "
           "hall)" } );
    CHECK(
        errors_of( raise_with( "    dynamics: full\n    thrust:", "    dynamics: ful\n    thrust:" ) ) ==
        V{ "t.yaml:26:15: timeline.raise.dynamics: no UniverseDynamics named 'ful' (defined: full, lunar); did you "
           "mean 'full'?" } );
    CHECK(
        dyn::read_trajectory( raise_with( "      center: Earth", "      center: Moon" ), universe(), "t.yaml" )
            .has_value() );
    CHECK(
        errors_of( raise_with( "      center: Earth", "      center: Mars" ) ) ==
        V{ "t.yaml:13:15: timeline.injection.orbit.center: no Body named 'Mars' (defined: Earth, Moon, Sun)" } );
    // The lines and the fields.
    CHECK(
        errors_of( raise_with( "    end: apogee", "    end: apogeee" ) ) ==
        V{ "t.yaml:23:10: timeline.coast.end: unknown choice 'apogeee' (one of: apogee, perigee, ascending_node, "
           "descending_node, function); did you mean 'apogee'?" } );
    CHECK(
        errors_of( raise_with( "    end: apogee", "    end:\n      event: apogee\n      occurrence: 0" ) ) ==
        V{ "t.yaml:25:19: timeline.coast.end.occurrence: '0' must be at least 1" } );
    CHECK(
        errors_of( raise_with( "      eccentricity: 0.001", "      eccentricity: 1.2" ) ) ==
        V{ "t.yaml:15:24: timeline.injection.orbit.semi_major_axis: a hyperbola's semi_major_axis is negative, a = -mu "
           "/ v_infinity^2 (e 1.2)" } );
    CHECK(
        errors_of(
            raise_with( "    dynamics: full\n    end: apogee", "    dynamics: full\n    end: apogee\n    old: 1" ) ) ==
        V{ "t.yaml:24:5: timeline.coast.old: unknown key 'old' (expected: name, type, epoch, mass, orbit, dynamics, "
           "thrust, end, delta_v, law, thruster, mass_drop)" } );
    CHECK(
        errors_of( raise_with( "      type: keplerian", "      type: equinoctial" ) ) ==
        V{ "t.yaml:12:13: timeline.injection.orbit.type: unknown type 'equinoctial' (one of: keplerian, cartesian, "
           "asymptote)" } );
    CHECK(
        errors_of( raise_with( "      law: along_track", "      law: tangential" ) ) ==
        V{ "t.yaml:29:12: timeline.raise.thrust.law: unknown type 'tangential' (one of: along_track, spherical, "
           "stereographic, costates)" } );
    CHECK(
        errors_of( raise_with( "      fraction: = 80 % in (5 %, 100 %)", "      fraction: 0 %" ) ) ==
        V{ "t.yaml:30:17: timeline.raise.thrust.fraction: 0 must be greater than 0" } );
    CHECK(
        errors_of( raise_with( "    type: control", "    type: point" ) ) ==
        V{ "t.yaml:8:11: timeline.injection.type: unknown choice 'point' (one of: flight, impulse, control, match)" } );
}

TEST_CASE(
    "Trajectory documents: a description built in code, checked (spec 0032 increment 3.1)", "[trajectory][config]" )
{
    dyn::KeplerianOrbit orbit{ .center = { .name = "Earth" },
                               .frame = { .name = "icrf" },
                               .semi_major_axis = cfg::fixed( 6878.0 ),
                               .eccentricity = cfg::fixed( 0.001 ),
                               .inclination = cfg::fixed( 53.0 * deg ),
                               .node = cfg::fixed( 0.0 ),
                               .argument_of_perigee = cfg::fixed( 0.0 ),
                               .true_anomaly = cfg::fixed( 0.0 ) };
    dyn::TrajectoryDescription t{
        .name = "built",
        .spacecraft = { .name = "sat" },
        .timeline = { dyn::TimelineEntry{ .name = "injection",
                                          .type = dyn::EntryType::Control,
                                          .epoch =
                                              cfg::Adjustable< Tdb >{ .value = epoch( "2030-03-01T00:00:00 TDB" ) },
                                          .mass = cfg::fixed( 1000.0 ),
                                          .orbit = orbit },
                      dyn::TimelineEntry{ .name = "raise",
                                          .dynamics = { .name = "full" },
                                          .thrust = dyn::ArcThrust{ .thruster = { .name = "hall" } },
                                          .end = dyn::EndCondition{ .duration = cfg::free( 10.0 * day ) } } }
    };
    CHECK( dyn::check_trajectory( t, universe() ).empty() );
    const auto back = dyn::read_trajectory( dyn::write_trajectory( t ), universe() );
    REQUIRE( back );
    CHECK( cfg::same( *back, t ) );

    // Not from a file: the errors carry their addresses alone.
    t.timeline[1].thrust = dyn::ArcThrust{ .thruster = { .name = "ion" } };
    t.timeline[1].end = dyn::EndCondition{ .duration = cfg::free( 10.0 * day ), .event = dyn::ArcEvent{} };
    const std::vector< lunorbit::Error > errors = dyn::check_trajectory( t, universe() );
    REQUIRE( errors.size() == 2 );
    CHECK( errors[0].path == "timeline.raise.thrust.thruster" );
    CHECK( errors[0].source.empty() );
    CHECK( errors[1].path == "timeline.raise.end" );
    CHECK( errors[1].message == "an end is one of a duration, an epoch and an event" );
}

TEST_CASE( "Trajectory documents: without a spacecraft (spec 0042 section 4.8)", "[trajectory][config]" )
{
    using V = std::vector< std::string >;
    // What needs one says so at its key: a thrust's thruster, an impulse's.
    CHECK(
        errors_of( raise_with( "spacecraft: sat\n", "" ) ) ==
        V{ "t.yaml:27:17: timeline.raise.thrust.thruster: thruster 'hall' is a spacecraft's: give the trajectory its "
           "spacecraft" } );
    dyn::TrajectoryDescription t{
        .name = "ballistic",
        .timeline = { dyn::TimelineEntry{ .name = "start",
                                          .type = dyn::EntryType::Control,
                                          .epoch =
                                              cfg::Adjustable< Tdb >{ .value = epoch( "2030-03-01T00:00:00 TDB" ) },
                                          .mass = cfg::fixed( 1.0 ),
                                          .orbit = dyn::KeplerianOrbit{ .center = { .name = "Earth" },
                                                                        .frame = { .name = "icrf" },
                                                                        .semi_major_axis = cfg::fixed( 7000.0 ),
                                                                        .eccentricity = cfg::fixed( 0.001 ),
                                                                        .inclination = cfg::fixed( 53.0 * deg ),
                                                                        .node = cfg::fixed( 0.0 ),
                                                                        .argument_of_perigee = cfg::fixed( 0.0 ),
                                                                        .true_anomaly = cfg::fixed( 0.0 ) } },
                      dyn::TimelineEntry{ .name = "kick",
                                          .type = dyn::EntryType::Impulse,
                                          .delta_v = cfg::fixed( 0.01 ),
                                          .law = dyn::AlongTrackLaw{} },
                      dyn::TimelineEntry{ .name = "orbit",
                                          .dynamics = { .name = "full" },
                                          .end = dyn::EndCondition{ .duration = cfg::fixed( 10.0 * day ) } } }
    };
    CHECK( dyn::check_trajectory( t, universe() ).empty() );
    // Left out of its document, and read again the same.
    const std::string text = dyn::write_trajectory( t );
    CHECK( !text.contains( "spacecraft" ) );
    const auto back = dyn::read_trajectory( text, universe() );
    REQUIRE( back );
    CHECK( cfg::same( *back, t ) );
    t.timeline[1].thruster = { .name = "hall" };
    const std::vector< lunorbit::Error > errors = dyn::check_trajectory( t, universe() );
    REQUIRE( errors.size() == 1 );
    CHECK( errors[0].path == "timeline.kick.thruster" );
}

TEST_CASE(
    "Trajectory documents: an inclination through 0 or 180 deg written in its range (spec 0032 section 12.9)",
    "[trajectory][config]" )
{
    constexpr double pi = std::numbers::pi;
    constexpr double mu = 398600.4415;
    // A solve's answer: the inclination free and outside [0, pi], as with_values leaves it.
    const auto with = []( double inclination, const cfg::Adjustable<>& node )
    {
        const dyn::KeplerianOrbit orbit{ .center = { .name = "Earth" },
                                         .frame = { .name = "icrf" },
                                         .semi_major_axis = cfg::fixed( 7000.0 ),
                                         .eccentricity = cfg::fixed( 0.01 ),
                                         .inclination = cfg::free( inclination ),
                                         .node = node,
                                         .argument_of_perigee = cfg::free( 0.2 ),
                                         .true_anomaly = cfg::fixed( 1.1 ) };
        return dyn::TrajectoryDescription{
            .name = "folded",
            .spacecraft = { .name = "sat" },
            .timeline = { dyn::TimelineEntry{ .name = "low",
                                              .type = dyn::EntryType::Control,
                                              .epoch =
                                                  cfg::Adjustable< Tdb >{ .value = epoch( "2030-03-01T00:00:00 TDB" ) },
                                              .mass = cfg::fixed( 1000.0 ),
                                              .orbit = orbit },
                          dyn::TimelineEntry{ .name = "coast",
                                              .dynamics = { .name = "full" },
                                              .end = dyn::EndCondition{ .duration = cfg::fixed( 600.0 ) } } }
        };
    };
    const auto orbit_of = []( const dyn::TrajectoryDescription& t ) -> const dyn::KeplerianOrbit&
    { return std::get< dyn::KeplerianOrbit >( *t.timeline.front().orbit ); };
    const auto state_of = [&]( const dyn::TrajectoryDescription& t )
    {
        const dyn::KeplerianOrbit& k = orbit_of( t );
        return dyn::keplerian_state< double >(
            k.semi_major_axis->value, k.eccentricity.value, k.inclination.value, k.node.value,
            k.argument_of_perigee.value, k.true_anomaly.value, mu );
    };
    struct Fold
    {
        double inclination{};
        cfg::Adjustable<> node;
        double folded{};
        double node_turn{}; // the node's and the argument's turn
    };
    cfg::Adjustable<> below_one = cfg::free( 0.3 );
    below_one.max = 1.0;
    for ( const Fold& f :
          { Fold{ .inclination = -0.01, .node = cfg::free( 0.3 ), .folded = 0.01, .node_turn = pi },
            Fold{ .inclination = 3.3, .node = cfg::free( 0.3 ), .folded = 2.0 * pi - 3.3, .node_turn = pi },
            Fold{ .inclination = -4.0, .node = cfg::free( 0.3 ), .folded = 2.0 * pi - 4.0, .node_turn = 0.0 },
            Fold{ .inclination = -0.01, .node = below_one, .folded = 0.01, .node_turn = -pi } } )
    {
        INFO( std::format( "inclination {} rad, the node's bound {}", f.inclination, f.node.max.value_or( 0.0 ) ) );
        const dyn::TrajectoryDescription t = with( f.inclination, f.node );
        const dyn::TrajectoryDescription written = dyn::as_written( t );
        const dyn::KeplerianOrbit& k = orbit_of( written );
        CHECK( k.inclination.value == f.folded );
        CHECK( k.node.value == 0.3 + f.node_turn );
        CHECK( k.argument_of_perigee.value == 0.2 + ( f.node_turn == 0.0 ? 0.0 : pi ) );
        CHECK( k.inclination.free );
        const auto before = state_of( t );
        const auto after = state_of( written );
        CHECK( ( after.head< 3 >() - before.head< 3 >() ).norm() <= 1e-12 * before.head< 3 >().norm() );
        CHECK( ( after.tail< 3 >() - before.tail< 3 >() ).norm() <= 1e-12 * before.tail< 3 >().norm() );
        // The document reads again, to the folded description.
        const std::string text = dyn::write_trajectory( t );
        INFO( text );
        const auto back = dyn::read_trajectory( text, universe() );
        for ( const lunorbit::Error& e : back.error_or( std::vector< lunorbit::Error >{} ) )
        {
            UNSCOPED_INFO( std::format( "{}: {}", e.path, e.message ) );
        }
        REQUIRE( back );
        CHECK( cfg::same( *back, written ) );
    }

    // Bounds that take neither turn: written as it is, and refused where it is wrong.
    cfg::Adjustable<> narrow = cfg::free( 0.3 );
    narrow.min = 0.0;
    narrow.max = 1.0;
    const dyn::TrajectoryDescription kept = with( -0.01, narrow );
    CHECK( orbit_of( dyn::as_written( kept ) ).inclination.value == -0.01 );
    const auto refused = dyn::read_trajectory( dyn::write_trajectory( kept ), universe() );
    REQUIRE( !refused );
    REQUIRE( refused.error().size() == 1 );
    CHECK( refused.error().front().path == "timeline.low.orbit.inclination" );
}

TEST_CASE( "Trajectory documents: the thrust laws (spec 0032 increment 3.2)", "[trajectory][config]" )
{
    using V = std::vector< std::string >;
    const std::string_view along = "      law: along_track";

    // The law without parameters: its long form reads as its type alone, and is written so.
    const auto short_form = dyn::read_trajectory( raise, universe() );
    REQUIRE( short_form );
    const auto long_form =
        dyn::read_trajectory( raise_with( along, "      law:\n        type: along_track" ), universe() );
    REQUIRE( long_form );
    CHECK( cfg::same( *long_form, *short_form ) );
    const std::string written_along = dyn::write_trajectory( *long_form );
    INFO( written_along );
    CHECK( written_along.find( "law: along_track" ) != std::string::npos );

    // Two angles in the velocity-based frame.
    const auto spherical = dyn::read_trajectory(
        raise_with(
            along, "      law:\n        type: spherical\n        frame: tnw\n        in_plane: 10 deg\n"
                   "        out_of_plane: -5 deg in (-20 deg, 20 deg)" ),
        universe() );
    REQUIRE( spherical );
    const dyn::ArcThrust spherical_thrust = spherical->timeline[2].thrust.value_or( dyn::ArcThrust{} );
    REQUIRE( std::holds_alternative< dyn::SphericalLaw >( spherical_thrust.law ) );
    const auto& angles = std::get< dyn::SphericalLaw >( spherical_thrust.law );
    CHECK( angles.frame == dyn::ThrustFrame::Tnw );
    CHECK( std::abs( angles.in_plane.value - 10.0 * deg ) < 1e-15 );
    CHECK_FALSE( angles.in_plane.free );
    CHECK( std::abs( angles.out_of_plane.value + 5.0 * deg ) < 1e-15 );
    CHECK( angles.out_of_plane.free );
    CHECK( std::abs( angles.out_of_plane.min.value_or( 0.0 ) + 20.0 * deg ) < 1e-15 );
    const std::string written_spherical = dyn::write_trajectory( *spherical );
    INFO( written_spherical );
    CHECK( written_spherical.find( "type: spherical" ) != std::string::npos );
    const auto spherical_back = dyn::read_trajectory( written_spherical, universe() );
    REQUIRE( spherical_back );
    CHECK( cfg::same( *spherical_back, *spherical ) );

    // The stereographic projection in the position-based frame: plain numbers, one freed.
    const auto projected = dyn::read_trajectory(
        raise_with(
            along, "      law:\n        type: stereographic\n        frame: rtn\n        u: 0.1\n"
                   "        w: ~0" ),
        universe() );
    REQUIRE( projected );
    const dyn::ArcThrust projected_thrust = projected->timeline[2].thrust.value_or( dyn::ArcThrust{} );
    REQUIRE( std::holds_alternative< dyn::StereographicLaw >( projected_thrust.law ) );
    const auto& plane = std::get< dyn::StereographicLaw >( projected_thrust.law );
    CHECK( plane.frame == dyn::ThrustFrame::Rtn );
    CHECK( plane.u.value == 0.1 );
    CHECK_FALSE( plane.u.free );
    CHECK( plane.w.value == 0.0 );
    CHECK( plane.w.free );
    const auto projected_back = dyn::read_trajectory( dyn::write_trajectory( *projected ), universe() );
    REQUIRE( projected_back );
    CHECK( cfg::same( *projected_back, *projected ) );

    // A law with parameters is not complete by its type alone; an unknown type gets the nearest.
    CHECK(
        errors_of( raise_with( along, "      law: spherical" ) ) ==
        V{ "t.yaml:29:12: timeline.raise.thrust.law: type 'spherical' needs frame, in_plane, out_of_plane: give a "
           "mapping with 'type: spherical' and them" } );
    CHECK(
        errors_of( raise_with( along, "      law: spherica" ) ) ==
        V{ "t.yaml:29:12: timeline.raise.thrust.law: unknown type 'spherica' (one of: along_track, spherical, "
           "stereographic, costates); did you mean 'spherical'?" } );
    CHECK(
        errors_of( raise_with(
            along, "      law:\n        type: stereographic\n        frame: rnt\n        u: 0\n"
                   "        w: 0" ) ) ==
        V{ "t.yaml:31:16: timeline.raise.thrust.law.frame: unknown choice 'rnt' (one of: rtn, tnw, icrf); did you "
           "mean 'rtn'?" } );

    // Fixed in space: a right ascension and a declination.
    const auto fixed = dyn::read_trajectory(
        raise_with(
            along, "      law:\n        type: spherical\n        frame: icrf\n        in_plane: 200 deg\n"
                   "        out_of_plane: -35 deg" ),
        universe() );
    REQUIRE( fixed );
    const auto fixed_thrust = fixed->timeline[2].thrust.value_or( dyn::ArcThrust{} );
    REQUIRE( std::holds_alternative< dyn::SphericalLaw >( fixed_thrust.law ) );
    CHECK( std::get< dyn::SphericalLaw >( fixed_thrust.law ).frame == dyn::ThrustFrame::Icrf );
    CHECK( dyn::write_trajectory( *fixed ).find( "frame: icrf" ) != std::string::npos );

    // Built in code.
    dyn::TrajectoryDescription t = *short_form;
    t.timeline[2].thrust = dyn::ArcThrust{ .thruster = { .name = "hall" },
                                           .law = dyn::SphericalLaw{ .frame = dyn::ThrustFrame::Tnw,
                                                                     .in_plane = cfg::fixed( 0.0 ),
                                                                     .out_of_plane = cfg::free( 0.0 ) } };
    CHECK( dyn::check_trajectory( t, universe() ).empty() );
    const auto built_back = dyn::read_trajectory( dyn::write_trajectory( t ), universe() );
    REQUIRE( built_back );
    CHECK( cfg::same( *built_back, t ) );
}

TEST_CASE(
    "Trajectory documents: a hyperbola's periapsis radius and the asymptote's form (spec 0036 increment 36.1)",
    "[trajectory][config]" )
{
    using V = std::vector< std::string >;
    constexpr std::string_view elements =
        "      semi_major_axis: 6878 km\n      eccentricity: 0.001\n      inclination: 53 deg\n"
        "      node: 0 deg in (-180 deg, 180 deg)\n      argument_of_perigee: 0 deg\n      true_anomaly: 0 deg\n";
    // The periapsis radius in place of the semi-major axis, any eccentricity.
    const auto hyperbola = dyn::read_trajectory(
        raise_with(
            "      semi_major_axis: 6878 km\n      eccentricity: 0.001\n",
            "      periapsis_radius: 6878 km\n      eccentricity: 1.4 in (1.1, 2)\n" ),
        universe(), "t.yaml" );
    REQUIRE( hyperbola );
    const dyn::StateDescription h = dyn::state_of( hyperbola->timeline[0] );
    const auto& k = std::get< dyn::KeplerianOrbit >( h.orbit );
    CHECK_FALSE( k.semi_major_axis );
    CHECK( k.periapsis_radius.value_or( cfg::Adjustable<>{} ).value == 6878.0 );
    CHECK( k.eccentricity.free );
    const auto hyperbola_back = dyn::read_trajectory( dyn::write_trajectory( *hyperbola ), universe() );
    REQUIRE( hyperbola_back );
    CHECK( cfg::same( *hyperbola_back, *hyperbola ) );

    // The asymptote's form about the Moon: an outgoing direction, a free B-plane angle.
    const std::string asymptote = raise_with(
        std::format( "      type: keplerian\n      center: Earth\n      frame: icrf\n{}", elements ),
        "      type: asymptote\n      center: Moon\n      frame: icrf\n      direction: outgoing\n"
        "      periapsis_radius: 1838 km\n      v_infinity: 0.9 km/s\n      right_ascension: 30 deg\n"
        "      declination: -10 deg\n      b_plane_angle: 45 deg in (-180 deg, 180 deg)\n"
        "      true_anomaly: 0 deg\n" );
    const auto read = dyn::read_trajectory( asymptote, universe(), "t.yaml" );
    REQUIRE( read );
    const dyn::StateDescription s = dyn::state_of( read->timeline[0] );
    const auto& a = std::get< dyn::AsymptoteOrbit >( s.orbit );
    CHECK( a.center.name == "Moon" );
    CHECK( a.direction == dyn::AsymptoteDirection::Outgoing );
    CHECK( a.periapsis_radius.value == 1838.0 );
    CHECK( a.v_infinity.value == 0.9 );
    CHECK( std::abs( a.declination.value + 10.0 * deg ) < 1e-15 );
    CHECK( a.b_plane_angle.free );
    const std::string written = dyn::write_trajectory( *read );
    INFO( written );
    const auto back = dyn::read_trajectory( written, universe() );
    REQUIRE( back );
    CHECK( cfg::same( *back, *read ) );
    // `incoming` by default, and so written.
    std::string incoming = asymptote;
    incoming.erase(
        incoming.find( "      direction: outgoing\n" ), std::string_view{ "      direction: outgoing\n" }.size() );
    const auto by_default = dyn::read_trajectory( incoming, universe(), "t.yaml" );
    REQUIRE( by_default );
    CHECK(
        std::get< dyn::AsymptoteOrbit >( dyn::state_of( by_default->timeline[0] ).orbit ).direction ==
        dyn::AsymptoteDirection::Incoming );

    // The checks, located.
    CHECK(
        errors_of( raise_with(
            "      semi_major_axis: 6878 km\n",
            "      semi_major_axis: 6878 km\n      periapsis_radius: 6800 km\n" ) ) ==
        V{ "t.yaml:11:5: timeline.injection.orbit: 'semi_major_axis' and 'periapsis_radius' both given: one of the "
           "two" } );
    CHECK(
        errors_of( raise_with( "      semi_major_axis: 6878 km\n", "" ) ) ==
        V{ "t.yaml:11:5: timeline.injection.orbit: give 'semi_major_axis' or 'periapsis_radius'" } );
    CHECK(
        errors_of( raise_with(
            "      semi_major_axis: 6878 km\n      eccentricity: 0.001\n",
            "      semi_major_axis: -6878 km\n      eccentricity: 0.001\n" ) ) ==
        V{ "t.yaml:15:24: timeline.injection.orbit.semi_major_axis: an ellipse's semi_major_axis is positive (e "
           "0.001)" } );
    std::string beyond = raise_with(
        "      semi_major_axis: 6878 km\n      eccentricity: 0.001\n",
        "      periapsis_radius: 6878 km\n      eccentricity: 1.4\n" );
    beyond.replace(
        beyond.find( "      true_anomaly: 0 deg\n" ), std::string_view{ "      true_anomaly: 0 deg\n" }.size(),
        "      true_anomaly: 150 deg\n" );
    CHECK(
        errors_of( beyond ) ==
        V{ "t.yaml:20:21: timeline.injection.orbit.true_anomaly: the true anomaly is beyond the asymptotes: within "
           "+-135.585 deg for e 1.4" } );
    CHECK(
        errors_of(
            std::string{ asymptote }.replace(
                asymptote.find( "declination: -10 deg" ), std::string_view{ "declination: -10 deg" }.size(),
                "declination: 90 deg" ) ) ==
        V{ "t.yaml:19:20: timeline.injection.orbit.declination: the asymptote is along its axes' pole: the B-plane's T "
           "(S x z) is not defined there" } );
    CHECK(
        errors_of(
            std::string{ asymptote }.replace(
                asymptote.find( "direction: outgoing" ), std::string_view{ "direction: outgoing" }.size(),
                "direction: outbound" ) ) == V{ "t.yaml:15:18: timeline.injection.orbit.direction: unknown choice "
                                                "'outbound' (one of: incoming, outgoing)" } );
}

TEST_CASE(
    "Trajectory documents: a thrust arc's engine off in the shadow (spec 0032 section 12.10, spec 0041 test 7)",
    "[trajectory][config]" )
{
    using V = std::vector< std::string >;
    const std::string_view axes = "      axes: icrf";
    // Left out: thrust through the shadow, nothing written.
    const auto plain = dyn::read_trajectory( raise, universe() );
    REQUIRE( plain );
    const dyn::ArcThrust& plain_thrust =
        plain->timeline[2].thrust.value(); // NOLINT(bugprone-unchecked-optional-access)
    CHECK( !plain_thrust.eclipses );
    CHECK( !plain_thrust.light_threshold );
    CHECK( dyn::write_trajectory( *plain ).find( "eclipses" ) == std::string::npos );
    // Read, written and read again.
    const auto coast = dyn::read_trajectory(
        raise_with( axes, "      axes: icrf\n      eclipses: coast\n      light_threshold: 0.3" ), universe() );
    REQUIRE( coast );
    const dyn::ArcThrust& thrust = coast->timeline[2].thrust.value(); // NOLINT(bugprone-unchecked-optional-access)
    CHECK( thrust.eclipses == dyn::ArcEclipses::Coast );
    CHECK( thrust.light_threshold == 0.3 );
    const std::string written = dyn::write_trajectory( *coast );
    INFO( written );
    CHECK( written.find( "eclipses: coast" ) != std::string::npos );
    CHECK( written.find( "light_threshold: 0.3" ) != std::string::npos );
    const auto back = dyn::read_trajectory( written, universe() );
    REQUIRE( back );
    CHECK( cfg::same( *back, *coast ) );
    const auto through =
        dyn::read_trajectory( raise_with( axes, "      axes: icrf\n      eclipses: thrust" ), universe() );
    REQUIRE( through );
    const dyn::ArcThrust& through_thrust =
        through->timeline[2].thrust.value(); // NOLINT(bugprone-unchecked-optional-access)
    CHECK( through_thrust.eclipses == dyn::ArcEclipses::Thrust );
    // Refused at the key: a threshold outside ( 0, 1 ), one without `eclipses: coast`, an unknown choice.
    const auto refused = [&]( std::string_view keys )
    {
        const V e = errors_of( raise_with( axes, std::string{ "      axes: icrf\n" } + std::string{ keys } ) );
        REQUIRE( e.size() == 1 );
        return e[0];
    };
    CHECK( refused( "      eclipses: coast\n      light_threshold: 0" )
               .starts_with( "t.yaml:33:24: timeline.raise.thrust.light_threshold: '0' must be greater than 0" ) );
    CHECK( refused( "      eclipses: coast\n      light_threshold: 1" )
               .starts_with( "t.yaml:33:24: timeline.raise.thrust.light_threshold: '1' must be less than 1" ) );
    CHECK(
        refused( "      light_threshold: 0.4" ) ==
        "t.yaml:32:24: timeline.raise.thrust.light_threshold: a light's threshold without 'eclipses: coast': it "
        "places the engine's switch in the shadow" );
    CHECK(
        refused( "      eclipses: thrust\n      light_threshold: 0.4" ) ==
        "t.yaml:33:24: timeline.raise.thrust.light_threshold: a light's threshold without 'eclipses: coast': it "
        "places the engine's switch in the shadow" );
    CHECK( refused( "      eclipses: never" )
               .starts_with(
                   "t.yaml:32:17: timeline.raise.thrust.eclipses: unknown choice 'never' (one of: thrust, coast)" ) );
}

TEST_CASE( "Trajectory documents: the committed schema is current (spec 0032 increment 3.1)", "[trajectory][config]" )
{
    const std::string schema = dyn::trajectory_schema();
    INFO( "regenerate: lunorbit_print_model_schema trajectory > schema/trajectory.schema.json" );
    CHECK( text_of( LUNORBIT_TRAJECTORY_SCHEMA_PATH ) == schema );
    CHECK( schema.find( R"("const": "trajectory")" ) != std::string::npos );
    CHECK( schema.find( R"("enum": [ "flight", "impulse", "control", "match" ])" ) != std::string::npos );
    CHECK( schema.find( R"("const": "along_track")" ) != std::string::npos );
}

} // namespace
} // namespace lunorbit_unity_id
