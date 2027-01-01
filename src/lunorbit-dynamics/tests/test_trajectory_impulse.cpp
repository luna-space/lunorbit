// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// The impulse arc (lunorbit/dynamics/host/trajectory_description.hpp, trajectory_config.hpp, trajectory_flight.hpp;
// spec 0032 section 7.3, increment 4.2): its file form, the state and the mass after it against the formulas (a
// thruster's rocket equation, a drop), Hohmann's transfer between two circles, the rules' errors, an impulse flown
// backward (spec 0032 section 12.5).
#include <cmath>
#include <cstddef>
#include <format>
#include <limits>
#include <numbers>
#include <string>
#include <string_view>
#include <variant>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/host/trajectory_config.hpp"
#include "lunorbit/dynamics/host/trajectory_description.hpp"
#include "lunorbit/dynamics/host/trajectory_flight.hpp"
#include "lunorbit/dynamics/host/universe.hpp"
#include "lunorbit/dynamics/host/universe_config.hpp"
#include "lunorbit/dynamics/thrust_law.hpp"
#include "lunorbit/host/config/adjustable.hpp"
#include "lunorbit/host/config/scalars.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/config.hpp"
#include "lunorbit/time_frames/host/format.hpp"

namespace lunorbit_unity_id
{
namespace
{

namespace dyn = lunorbit::dynamics;
namespace cfg = lunorbit::config;
using Tdb = lunorbit::time_frames::Epoch< lunorbit::time_frames::TimeScale::TDB >;
using lunorbit::Vec3d;
using lunorbit::Vec6d;

constexpr double gm = 398600.4415;
constexpr double g0 = 9.80665e-3; // km/s^2
constexpr double isp = 320.0;

constexpr std::string_view earth = R"(schema_version: 1
kind: universe
name: earth
bodies:
  - name: Earth
    gm: 398600.4415 km^3/s^2
    radius: 6378.1363 km
spacecraft:
  - name: sat
    thrusters:
      - name: chem
        thrust: 400 N
        specific_impulse: 320 s
dynamics:
  - name: kepler
    center: Earth
    forces:
      - type: point_mass
        body: Earth
)";

[[nodiscard]] const dyn::UniverseDescription& universe()
{
    static const dyn::UniverseDescription u = []
    {
        auto r = dyn::read_universe( earth, "earth.yaml" );
        REQUIRE( r );
        auto resolved = dyn::resolve_universe( *r );
        REQUIRE( resolved );
        return *resolved;
    }();
    return u;
}

// A control point on a circle of radius r at 2030-03-01, 1000 kg: the burn's start.
[[nodiscard]] std::string circle( double r )
{
    return std::format(
        R"(  - name: injection
    type: control
    epoch: 2030-03-01T00:00:00 TDB
    mass: 1000 kg
    orbit:
      type: keplerian
      center: Earth
      frame: icrf
      semi_major_axis: {:.17g} km
      eccentricity: 0
      inclination: 10 deg
      node: 20 deg
      argument_of_perigee: 0 deg
      true_anomaly: 30 deg
)",
        r );
}

[[nodiscard]] dyn::TrajectoryDescription read( const std::string& text )
{
    auto t = dyn::read_trajectory( text, universe(), "t.yaml" );
    if ( !t )
    {
        for ( const lunorbit::Error& e : t.error() )
        {
            UNSCOPED_INFO( e.path << ": " << e.message );
        }
    }
    REQUIRE( t );
    return *t;
}

[[nodiscard]] dyn::TrajectoryFlight fly( const dyn::TrajectoryDescription& t )
{
    auto f = dyn::fly_trajectory( universe(), t, { .options = { .rtol = 1e-13, .atol = 1e-13 } } );
    if ( !f )
    {
        for ( const lunorbit::Error& e : f.error() )
        {
            UNSCOPED_INFO( e.path << ": " << e.message );
        }
    }
    REQUIRE( f );
    return *f;
}

// One impulse and a coast of no length from a circle of 7000 km; `burn` the impulse's own keys.
[[nodiscard]] std::string single( std::string_view burn )
{
    return std::format(
        R"(schema_version: 2
kind: trajectory
name: single
spacecraft: sat
timeline:
{}  - name: burn
    type: impulse
{}  - name: after
    dynamics: kepler
    end: 0 s
)",
        circle( 7000.0 ), burn );
}

TEST_CASE( "The impulse arc: its file form (spec 0032 increment 4.2)", "[trajectory][impulse]" )
{
    const dyn::TrajectoryDescription t = read( single( R"(    delta_v: ~100 m/s in (0 m/s, 500 m/s)
    law:
      type: spherical
      frame: tnw
      in_plane: 0.3 rad
      out_of_plane: ~0.2 rad
    thruster: chem
)" ) );
    const dyn::TimelineEntry& burn = t.timeline[1];
    CHECK( burn.type == dyn::EntryType::Impulse );
    CHECK( burn.dynamics.name.empty() );
    CHECK( burn.delta_v.has_value() );
    const cfg::Adjustable<> dv = burn.delta_v.value_or( cfg::Adjustable<>{} );
    CHECK( dv.value == 0.1 );
    CHECK( dv.free );
    CHECK( dv.max == 0.5 );
    const dyn::ThrustLaw law = burn.law.value_or( dyn::ThrustLaw{} );
    REQUIRE( std::holds_alternative< dyn::SphericalLaw >( law ) );
    CHECK( std::get< dyn::SphericalLaw >( law ).frame == dyn::ThrustFrame::Tnw );
    CHECK( burn.thruster.value_or( cfg::Ref< dyn::UniverseThruster >{} ).name == "chem" );
    CHECK_FALSE( burn.mass_drop );
    CHECK( t.timeline[2].type == dyn::EntryType::Flight );

    // Written: the impulse's `type`, no flight's; read back the same.
    const std::string written = dyn::write_trajectory( t );
    CHECK( written.contains( "    type: impulse\n" ) );
    CHECK_FALSE( written.contains( "type: flight" ) );
    const auto back = dyn::read_trajectory( written, universe() );
    REQUIRE( back );
    CHECK( cfg::same( *back, t ) );
}

TEST_CASE( "The impulse arc: the state and the mass after it (spec 0032 increment 4.2)", "[trajectory][impulse]" )
{
    SECTION( "a spherical law in RTN with the thruster's rocket equation" )
    {
        const dyn::TrajectoryFlight f = fly( read( single( R"(    delta_v: 100 m/s
    law:
      type: spherical
      frame: rtn
      in_plane: 0.3 rad
      out_of_plane: 0.2 rad
    thruster: chem
)" ) ) );
        const dyn::FlownArc& burn = f.arcs[0];
        const dyn::SphericalDirection<> d{ .frame = dyn::ThrustFrame::Rtn, .in_plane = 0.3, .out_of_plane = 0.2 };
        Vec6d expected = burn.start.x;
        expected.tail< 3 >() += 0.1 * d( burn.start.x );
        CHECK( ( burn.end.x - expected ).norm() < 1e-15 );
        CHECK( burn.end.x.head< 3 >() == burn.start.x.head< 3 >() );
        CHECK( std::abs( burn.end.mass - 1000.0 * std::exp( -0.1 / ( g0 * isp ) ) ) < 1e-12 );
        CHECK( burn.end.epoch == burn.start.epoch );
        CHECK( burn.on_time == 0.0 );
        CHECK( burn.solution.empty() );
        // The coast of no length continues from it.
        CHECK( f.arcs[1].start.x == burn.end.x );
        CHECK( f.arcs[1].start.mass == burn.end.mass );
    }
    SECTION( "a stereographic law in TNW, the mass unchanged without a thruster" )
    {
        const dyn::TrajectoryFlight f = fly( read( single( R"(    delta_v: 50 m/s
    law:
      type: stereographic
      frame: tnw
      u: 0.1
      w: -0.2
)" ) ) );
        const dyn::FlownArc& burn = f.arcs[0];
        const dyn::StereographicDirection<> d{ .frame = dyn::ThrustFrame::Tnw, .u = 0.1, .w = -0.2 };
        CHECK( ( burn.end.x.tail< 3 >() - burn.start.x.tail< 3 >() - 0.05 * d( burn.start.x ) ).norm() < 1e-15 );
        CHECK( burn.end.mass == 1000.0 );
    }
    SECTION( "a drop alone: the state unchanged, the mass less the drop" )
    {
        const dyn::TrajectoryFlight f = fly( read( single( "    mass_drop: 150 kg\n" ) ) );
        const dyn::FlownArc& burn = f.arcs[0];
        CHECK( burn.end.x == burn.start.x );
        CHECK( burn.end.mass == 850.0 );
    }
}

TEST_CASE(
    "The impulse arc: Hohmann's transfer between two circles (spec 0032 increment 4.2)", "[trajectory][impulse]" )
{
    // From 7000 km to 9000 km: the first burn along the velocity raises the apogee to 9000 km, the second there
    // circularises (Vallado, Fundamentals of Astrodynamics, 4th ed., algorithm 36).
    const double r1 = 7000.0;
    const double r2 = 9000.0;
    const double a = ( r1 + r2 ) / 2.0;
    const double dv1 = std::sqrt( gm / r1 ) * ( std::sqrt( r2 / a ) - 1.0 );
    const double dv2 = std::sqrt( gm / r2 ) * ( 1.0 - std::sqrt( r1 / a ) );
    const std::string text = std::format(
        R"(schema_version: 2
kind: trajectory
name: hohmann
spacecraft: sat
timeline:
{}  - name: depart
    type: impulse
    delta_v: {:.17g} km/s
    law: along_track
    thruster: chem
  - name: transfer
    dynamics: kepler
    end: apogee
  - name: arrive
    type: impulse
    delta_v: {:.17g} km/s
    law: along_track
    thruster: chem
  - name: circle
    dynamics: kepler
    end: 1 h
)",
        circle( r1 ), dv1, dv2 );
    const dyn::TrajectoryFlight f = fly( read( text ) );
    REQUIRE( f.arcs.size() == 4 );
    const dyn::FlightEnd& apogee = f.arcs[1].end;
    CHECK( std::abs( apogee.x.head< 3 >().norm() - r2 ) < 1e-6 );
    CHECK(
        std::abs(
            ( apogee.epoch - f.arcs[1].start.epoch ).to_seconds() - std::numbers::pi * std::sqrt( a * a * a / gm ) ) <
        1e-6 );
    const dyn::FlightEnd& circular = f.arcs[2].end;
    CHECK( std::abs( circular.x.tail< 3 >().norm() - std::sqrt( gm / r2 ) ) < 1e-10 );
    CHECK( std::abs( circular.x.head< 3 >().dot( circular.x.tail< 3 >() ) ) < 1e-6 );
    const dyn::FlightEnd& end = f.arcs[3].end;
    CHECK( std::abs( end.x.head< 3 >().norm() - r2 ) < 1e-6 );
    CHECK( std::abs( end.mass - 1000.0 * std::exp( -( dv1 + dv2 ) / ( g0 * isp ) ) ) < 1e-10 );
}

[[nodiscard]] std::vector< std::string > messages( const dyn::TrajectoryDescription& t )
{
    std::vector< std::string > out;
    for ( const lunorbit::Error& e : dyn::check_trajectory( t, universe() ) )
    {
        out.push_back( std::format( "{}: {}", e.path, e.message ) );
    }
    return out;
}

TEST_CASE( "The impulse arc: the rules (spec 0032 increment 4.2)", "[trajectory][impulse]" )
{
    using V = std::vector< std::string >;
    dyn::TrajectoryDescription t = read( single( "    mass_drop: 10 kg\n" ) );
    CHECK( messages( t ).empty() );
    dyn::TimelineEntry& burn = t.timeline[1];
    dyn::TimelineEntry& after = t.timeline[2];

    SECTION( "an impulse is an instant: no dynamics, thrust or end" )
    {
        burn.dynamics = { .name = "kepler" };
        burn.thrust = dyn::ArcThrust{ .thruster = { .name = "chem" } };
        burn.end = dyn::EndCondition{ .duration = cfg::fixed( 1.0 ) };
        CHECK(
            messages( t ) ==
            V{ "timeline.burn.dynamics: an impulse is an instant: no dynamics",
               "timeline.burn.thrust: an impulse is an instant: no thrust (its delta_v and law are its burn)",
               "timeline.burn.end: an impulse is an instant: no end" } );
    }
    SECTION( "delta_v and law both or neither; a thruster or a drop; a thruster with delta_v" )
    {
        burn.mass_drop.reset();
        burn.delta_v = cfg::fixed( 0.1 );
        CHECK( messages( t ) == V{ "timeline.burn: 'delta_v' without 'law': an impulse's direction is its law" } );
        burn.delta_v.reset();
        burn.law = dyn::AlongTrackLaw{};
        CHECK( messages( t ) == V{ "timeline.burn: 'law' without 'delta_v'" } );
        burn.law.reset();
        burn.thruster = cfg::Ref< dyn::UniverseThruster >{ .name = "chem" };
        CHECK(
            messages( t ) ==
            V{ "timeline.burn.thruster: a thruster without 'delta_v': it gives the mass after a burn by the rocket "
               "equation" } );
        burn.delta_v = cfg::fixed( 0.1 );
        burn.law = dyn::AlongTrackLaw{};
        burn.mass_drop = cfg::fixed( 10.0 );
        CHECK(
            messages( t ) ==
            V{ "timeline.burn: 'thruster' and 'mass_drop' both given: the mass falls by the rocket equation or by the "
               "drop" } );
        burn.mass_drop.reset();
        burn.thruster = cfg::Ref< dyn::UniverseThruster >{ .name = "chen" };
        CHECK(
            messages( t ) ==
            V{ "timeline.burn.thruster: no thruster named 'chen' on spacecraft 'sat' (defined: chem); did you mean "
               "'chem'?" } );
    }
    SECTION( "an arc in flight: its dynamics, none of an impulse's keys" )
    {
        after.dynamics = {};
        after.delta_v = cfg::fixed( 0.1 );
        after.law = dyn::AlongTrackLaw{};
        after.thruster = cfg::Ref< dyn::UniverseThruster >{ .name = "chem" };
        after.mass_drop = cfg::fixed( 1.0 );
        const std::string thruster = "timeline.after.thruster: only an impulse ('type: impulse') has 'thruster'; an "
                                     "arc in flight's is its thrust's";
        CHECK(
            messages( t ) ==
            V{ "timeline.after.delta_v: only an impulse ('type: impulse') has 'delta_v'",
               "timeline.after.law: only an impulse ('type: impulse') has 'law'; an arc in flight's is its thrust's",
               thruster, "timeline.after.mass_drop: only an impulse ('type: impulse') has 'mass_drop'",
               "timeline.after.dynamics: an arc in flight names its dynamics" } );
    }
    SECTION( "at least one arc in flight" )
    {
        t.timeline.pop_back();
        CHECK(
            messages( t ) == V{ "timeline: a trajectory has an arc in flight ('type: flight', the default): its "
                                "dynamics give the states their centre" } );
    }
}

// The impulse `burn` (its own keys) flown backward from the state `after` (section 12.5): a coast of no length before
// it, then a control point at `after` in Cartesian components.
[[nodiscard]] std::string backward( std::string_view burn, const dyn::FlightEnd& after )
{
    return std::format(
        R"(schema_version: 2
kind: trajectory
name: backward
spacecraft: sat
timeline:
  - name: before
    dynamics: kepler
    end: 0 s
  - name: burn
    type: impulse
{}  - name: after
    type: control
    epoch: 2030-03-01T00:00:00 TDB
    mass: {:.17g} kg
    orbit:
      type: cartesian
      center: Earth
      frame: icrf
      x: {:.17g} km
      y: {:.17g} km
      z: {:.17g} km
      vx: {:.17g} km/s
      vy: {:.17g} km/s
      vz: {:.17g} km/s
)",
        burn, after.mass, after.x[0], after.x[1], after.x[2], after.x[3], after.x[4], after.x[5] );
}

TEST_CASE( "The impulse arc: flown backward (spec 0032 increment 7.2)", "[trajectory][impulse]" )
{
    // Each impulse flown forward from the circle's state, then backward from the state it reaches: the state before
    // within 4 ulps of the speed, the mass within 1e-12 kg (its law in the axes of the state before it either way).
    const auto both_ways = []( std::string_view burn )
    {
        const dyn::TrajectoryFlight forward = fly( read( single( burn ) ) );
        const dyn::FlownArc& ahead = forward.arcs[0];
        const dyn::TrajectoryFlight back = fly( read( backward( burn, ahead.end ) ) );
        REQUIRE( back.arcs.size() == 2 );
        const dyn::FlownArc& behind = back.arcs[1];
        CHECK( behind.direction == dyn::ArcDirection::Backward );
        CHECK( behind.end.x == ahead.end.x );
        CHECK( behind.start.x.head< 3 >() == ahead.start.x.head< 3 >() );
        const double speed = ahead.start.x.tail< 3 >().norm();
        CHECK(
            ( behind.start.x.tail< 3 >() - ahead.start.x.tail< 3 >() ).norm() <=
            4.0 * std::numeric_limits< double >::epsilon() * speed );
        CHECK( std::abs( behind.start.mass - ahead.start.mass ) < 1e-12 );
        CHECK( behind.start.epoch == ahead.start.epoch );
        // The coast of no length before it starts there.
        CHECK( back.arcs[0].end.x == behind.start.x );
    };
    SECTION( "a spherical law in RTN with the thruster's rocket equation" )
    {
        both_ways( R"(    delta_v: 100 m/s
    law:
      type: spherical
      frame: rtn
      in_plane: 0.3 rad
      out_of_plane: 0.2 rad
    thruster: chem
)" );
    }
    SECTION( "a stereographic law in TNW, the mass unchanged without a thruster" )
    {
        both_ways( R"(    delta_v: 50 m/s
    law:
      type: stereographic
      frame: tnw
      u: 0.1
      w: -0.2
)" );
    }
    SECTION( "along-track" )
    {
        both_ways( "    delta_v: 3 km/s\n    law: along_track\n    thruster: chem\n" );
    }
    SECTION( "a large burn far out of the plane in TNW" )
    {
        both_ways( R"(    delta_v: 4 km/s
    law:
      type: spherical
      frame: tnw
      in_plane: 2 rad
      out_of_plane: -1 rad
)" );
    }
    SECTION( "a drop alone" )
    {
        both_ways( "    mass_drop: 150 kg\n" );
    }
}

TEST_CASE(
    "The impulse arc: Hohmann's transfer flown backward from the circle reached (spec 0032 increment 7.2)",
    "[trajectory][impulse]" )
{
    // Hohmann's transfer of the test above flown forward, then backward from the state after its second burn: the
    // second burn, the transfer back to its perigee, the first burn, the first circle reached with the first mass.
    const double r1 = 7000.0;
    const double r2 = 9000.0;
    const double a = ( r1 + r2 ) / 2.0;
    const double dv1 = std::sqrt( gm / r1 ) * ( std::sqrt( r2 / a ) - 1.0 );
    const double dv2 = std::sqrt( gm / r2 ) * ( 1.0 - std::sqrt( r1 / a ) );
    // The two burns about the transfer, which ends at `end`.
    const auto burns = [&]( std::string_view end )
    {
        return std::format(
            R"(  - name: depart
    type: impulse
    delta_v: {:.17g} km/s
    law: along_track
    thruster: chem
  - name: transfer
    dynamics: kepler
    end: {}
  - name: arrive
    type: impulse
    delta_v: {:.17g} km/s
    law: along_track
    thruster: chem
)",
            dv1, end, dv2 );
    };
    const dyn::TrajectoryFlight ahead = fly( read(
        std::format(
            "schema_version: 2\nkind: trajectory\nname: hohmann\nspacecraft: sat\ntimeline:\n{}{}", circle( r1 ),
            burns( "apogee" ) ) ) );
    const dyn::FlightEnd& reached = ahead.arcs[2].end;
    const double half = std::numbers::pi * std::sqrt( a * a * a / gm );
    const dyn::TrajectoryFlight back = fly( read(
        std::format(
            R"(schema_version: 2
kind: trajectory
name: back
spacecraft: sat
timeline:
  - name: first
    dynamics: kepler
    end: 0 s
{}  - name: reached
    type: control
    epoch: {:.18}
    mass: {:.17g} kg
    orbit:
      type: cartesian
      center: Earth
      frame: icrf
      x: {:.17g} km
      y: {:.17g} km
      z: {:.17g} km
      vx: {:.17g} km/s
      vy: {:.17g} km/s
      vz: {:.17g} km/s
)",
            burns( "perigee" ), reached.epoch, reached.mass, reached.x[0], reached.x[1], reached.x[2], reached.x[3],
            reached.x[4], reached.x[5] ) ) );
    REQUIRE( back.arcs.size() == 4 );
    const dyn::FlightEnd& start = back.arcs[0].start;
    const dyn::FlightEnd& injection = ahead.arcs[0].start;
    CHECK( std::abs( start.x.head< 3 >().norm() - r1 ) < 1e-6 );
    CHECK( std::abs( start.x.tail< 3 >().norm() - std::sqrt( gm / r1 ) ) < 1e-10 );
    CHECK( ( start.x - injection.x ).head< 3 >().norm() < 1e-6 );
    CHECK( ( start.x - injection.x ).tail< 3 >().norm() < 1e-9 );
    CHECK( std::abs( start.mass - 1000.0 ) < 1e-9 );
    CHECK( std::abs( ( back.arcs[2].end.epoch - back.arcs[2].start.epoch ).to_seconds() - half ) < 1e-6 );
    CHECK( std::abs( ( start.epoch - injection.epoch ).to_seconds() ) < 1e-6 );
}

} // namespace
} // namespace lunorbit_unity_id
