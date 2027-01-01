// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// A trajectory flown (lunorbit/dynamics/host/trajectory_flight.hpp, lunorbit/dynamics/thrust_law.hpp; spec 0032
// increments 3.5 and 3.6): the laws' directions by hand, a coast equal to its model's own propagation, backward and
// forward, the events, the mass and the thrust against a flight written by hand, the drag on the falling mass, a
// fraction's arcs at the nodes against the averaged model, the meetings' gaps, the threads.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <format>
#include <memory>
#include <numbers>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <thread>
#include <utility>
#include <vector>

#include <Eigen/Geometry>
#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/averaged.hpp"
#include "lunorbit/dynamics/elements.hpp"
#include "lunorbit/dynamics/equinoctial.hpp"
#include "lunorbit/dynamics/events.hpp"
#include "lunorbit/dynamics/host/arcs.hpp"
#include "lunorbit/dynamics/host/integrate.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/model_config.hpp"
#include "lunorbit/dynamics/host/trajectory.hpp"
#include "lunorbit/dynamics/host/trajectory_description.hpp"
#include "lunorbit/dynamics/host/trajectory_flight.hpp"
#include "lunorbit/dynamics/host/universe.hpp"
#include "lunorbit/dynamics/host/universe_config.hpp"
#include "lunorbit/dynamics/thrust.hpp"
#include "lunorbit/dynamics/thrust_law.hpp"
#include "lunorbit/host/config/adjustable.hpp"
#include "lunorbit/host/config/codec.hpp"
#include "lunorbit/host/config/scalars.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/config.hpp"

namespace lunorbit_unity_id
{
namespace
{

namespace dyn = lunorbit::dynamics;
namespace cfg = lunorbit::config;
using Tdb = lunorbit::time_frames::Epoch< lunorbit::time_frames::TimeScale::TDB >;
using lunorbit::Vec3d;
using lunorbit::Vec6d;

constexpr double deg = std::numbers::pi / 180.0;
constexpr double day = 86'400.0;
constexpr double gm = 398600.4415;
constexpr double thrust_kn = 46e-6;
constexpr double isp = 1300.0;

// ICRF's axes, which a node event and a fraction name (spec 0032 section 7.1).
[[nodiscard]] cfg::Ref< dyn::UniverseAxes > icrf()
{
    return { .name = "icrf" };
}

constexpr std::string_view earth = R"(schema_version: 1
kind: universe
name: earth
bodies:
  - name: Earth
    gm: 398600.4415 km^3/s^2
    radius: 6378.1363 km
    j2: 1.0826359e-3
spacecraft:
  - name: sat
    thrusters:
      - name: hall
        thrust: 46 mN
        specific_impulse: 1300 s
dynamics:
  - name: j2
    center: Earth
    forces:
      - type: point_mass
        body: Earth
      - type: zonal_j2
        body: Earth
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

[[nodiscard]] Tdb epoch0()
{
    auto e = cfg::Scalar< Tdb >::read( "2030-03-01T00:00:00 TDB" );
    REQUIRE( e );
    return *e;
}

[[nodiscard]] dyn::StateDescription state( double a, double e, double i, double nu, double mass, Tdb t = epoch0() )
{
    return dyn::StateDescription{ .epoch = { .value = t },
                                  .mass = cfg::fixed( mass ),
                                  .orbit = dyn::KeplerianOrbit{ .center = { .name = "Earth" },
                                                                .frame = { .name = "icrf" },
                                                                .semi_major_axis = cfg::fixed( a ),
                                                                .eccentricity = cfg::fixed( e ),
                                                                .inclination = cfg::fixed( i ),
                                                                .node = cfg::fixed( 10.0 * deg ),
                                                                .argument_of_perigee = cfg::fixed( 20.0 * deg ),
                                                                .true_anomaly = cfg::fixed( nu ) } };
}

[[nodiscard]] dyn::TimelineEntry arc( std::string name, std::string_view dynamics = "j2" )
{
    return dyn::TimelineEntry{ .name = std::move( name ), .dynamics = { .name = std::string{ dynamics } } };
}

[[nodiscard]] dyn::EndCondition lasting( double seconds )
{
    return dyn::EndCondition{ .duration = cfg::fixed( seconds ) };
}

[[nodiscard]] dyn::EndCondition until( const dyn::ArcEvent& e )
{
    return dyn::EndCondition{ .event = e };
}

[[nodiscard]] dyn::TrajectoryDescription trajectory( std::vector< dyn::TimelineEntry > timeline )
{
    return dyn::TrajectoryDescription{ .name = "t",
                                       .spacecraft = { .name = "sat" },
                                       .timeline = std::move( timeline ) };
}

// One arc from a control point, or to one.
[[nodiscard]] dyn::TrajectoryDescription from( const dyn::StateDescription& s, const dyn::TimelineEntry& a )
{
    return trajectory( { dyn::control_point( "start", s ), a } );
}

[[nodiscard]] dyn::TrajectoryDescription to( const dyn::TimelineEntry& a, const dyn::StateDescription& s )
{
    return trajectory( { a, dyn::control_point( "end", s ) } );
}

[[nodiscard]] dyn::TrajectoryFlight fly( const dyn::TrajectoryDescription& t, const dyn::FlightSettings& s = {} )
{
    auto f = dyn::fly_trajectory( universe(), t, s );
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

[[nodiscard]] dyn::Model j2_model( double mass )
{
    auto d = dyn::model_description( universe(), "j2", "sat", mass );
    REQUIRE( d );
    auto m = dyn::build( *d );
    REQUIRE( m );
    return std::move( *m );
}

TEST_CASE( "A trajectory flown: the thrust laws' directions by hand (spec 0032 increment 3.5)", "[trajectory][flight]" )
{
    // A state off the circle: the velocity leans outward, so T and the velocity differ.
    Vec6d x;
    x << 7000.0, 0.0, 0.0, 0.5, 8.0, 0.0;
    const Vec3d along_v = x.tail< 3 >().normalized();
    const auto rtn = dyn::law_axes( dyn::ThrustFrame::Rtn, x );
    const auto tnw = dyn::law_axes( dyn::ThrustFrame::Tnw, x );
    CHECK( ( rtn.along - Vec3d{ 0.0, 1.0, 0.0 } ).norm() < 1e-15 );
    CHECK( ( rtn.outward - Vec3d{ 1.0, 0.0, 0.0 } ).norm() < 1e-15 );
    CHECK( ( rtn.momentum - Vec3d{ 0.0, 0.0, 1.0 } ).norm() < 1e-15 );
    CHECK( ( tnw.along - along_v ).norm() < 1e-15 );
    CHECK( ( tnw.outward - Vec3d{ along_v[1], -along_v[0], 0.0 } ).norm() < 1e-15 );
    CHECK( ( tnw.momentum - Vec3d{ 0.0, 0.0, 1.0 } ).norm() < 1e-15 );
    CHECK( ( dyn::AlongTrackDirection{}(x)-rtn.along ).norm() < 1e-15 );

    const auto spherical = [&]( dyn::ThrustFrame f, double a, double b )
    { return dyn::SphericalDirection<>{ .frame = f, .in_plane = a, .out_of_plane = b }( x ); };
    const auto projected = [&]( dyn::ThrustFrame f, double u, double w )
    { return dyn::StereographicDirection<>{ .frame = f, .u = u, .w = w }( x ); };
    CHECK( ( spherical( dyn::ThrustFrame::Rtn, 0.0, 0.0 ) - rtn.along ).norm() < 1e-15 );
    CHECK( ( spherical( dyn::ThrustFrame::Tnw, 0.0, 0.0 ) - along_v ).norm() < 1e-15 );
    CHECK( ( spherical( dyn::ThrustFrame::Tnw, 90.0 * deg, 0.0 ) - tnw.outward ).norm() < 1e-15 );
    CHECK( ( spherical( dyn::ThrustFrame::Rtn, 0.0, 90.0 * deg ) - rtn.momentum ).norm() < 1e-15 );
    const Vec3d tilted =
        std::cos( 20.0 * deg ) * ( std::cos( 30.0 * deg ) * tnw.along + std::sin( 30.0 * deg ) * tnw.outward ) +
        std::sin( 20.0 * deg ) * tnw.momentum;
    CHECK( ( spherical( dyn::ThrustFrame::Tnw, 30.0 * deg, 20.0 * deg ) - tilted ).norm() < 1e-15 );
    CHECK( ( projected( dyn::ThrustFrame::Rtn, 0.0, 0.0 ) - rtn.along ).norm() < 1e-15 );
    CHECK( ( projected( dyn::ThrustFrame::Rtn, 1.0, 0.0 ) - rtn.outward ).norm() < 1e-15 );
    CHECK( ( projected( dyn::ThrustFrame::Tnw, 0.0, 1.0 ) - tnw.momentum ).norm() < 1e-15 );
    CHECK( std::abs( projected( dyn::ThrustFrame::Tnw, 0.3, -0.7 ).norm() - 1.0 ) < 1e-15 );
    // In ICRF a right ascension and a declination, whatever the state.
    const double ra = 200.0 * deg;
    const double dec = -35.0 * deg;
    const Vec3d fixed{ std::cos( dec ) * std::cos( ra ), std::cos( dec ) * std::sin( ra ), std::sin( dec ) };
    CHECK( ( spherical( dyn::ThrustFrame::Icrf, ra, dec ) - fixed ).norm() < 1e-15 );
    CHECK( ( projected( dyn::ThrustFrame::Icrf, 1.0, 0.0 ) - Vec3d{ 0.0, 1.0, 0.0 } ).norm() < 1e-15 );
    CHECK( ( projected( dyn::ThrustFrame::Icrf, 0.0, 1.0 ) - Vec3d{ 0.0, 0.0, 1.0 } ).norm() < 1e-15 );
    // In the plane the projection is the angle 2 atan u: the two laws agree there.
    for ( const double u : { 1e-4, 0.2, -1.5 } )
    {
        CHECK(
            ( projected( dyn::ThrustFrame::Tnw, u, 0.0 ) -
              spherical( dyn::ThrustFrame::Tnw, 2.0 * std::atan( u ), 0.0 ) )
                .norm() < 1e-15 );
    }
}

TEST_CASE(
    "A trajectory flown: a coast is its model's own propagation, forward and back (spec 0032 increment 3.5)",
    "[trajectory][flight]" )
{
    const dyn::StateDescription s = state( 7000.0, 0.01, 53.0 * deg, 30.0 * deg, 1000.0 );
    dyn::TimelineEntry coast = arc( "coast" );
    coast.end = lasting( 1.0 * day );
    const dyn::TrajectoryFlight flight = fly( from( s, coast ) );
    REQUIRE( flight.arcs.size() == 1 );
    const dyn::FlownArc& f = flight.arcs[0];
    CHECK( f.direction == dyn::ArcDirection::Forward );
    CHECK( f.start.epoch == epoch0() );
    CHECK( f.end.epoch == epoch0() + lunorbit::time_frames::Duration::from_days( 1 ) );
    CHECK( f.start.mass == 1000.0 );
    CHECK( f.end.mass == 1000.0 );

    // The model's own propagation: the same bits.
    const dyn::Model model = j2_model( 1000.0 );
    const Vec6d x0 = dyn::orbit_state( s.orbit, gm );
    const dyn::Options options{};
    const dyn::EventSettings events{ .tol_t = options.event_tolerance, .cooldown = 10.0 * options.event_tolerance };
    const auto own = dyn::propagate_events(
        model.dynamics(), dyn::dop853_settings( options ), events, dyn::NoStop{}, epoch0(), x0, f.end.epoch, 0.0,
        dyn::ContactMode{} );
    REQUIRE( own );
    CHECK( f.start.x == x0 );
    CHECK( f.end.x == own->trajectory.end.x );

    // Backward from that end, as the last arc's end: back to the start.
    dyn::StateDescription later = s;
    later.epoch.value = f.end.epoch;
    dyn::TimelineEntry back = arc( "back" );
    back.end = lasting( 1.0 * day );
    const dyn::TrajectoryFlight backward = fly( to( back, later ) );
    const dyn::FlownArc& b = backward.arcs[0];
    CHECK( b.direction == dyn::ArcDirection::Backward );
    CHECK( b.start.epoch == epoch0() );
    // The end state is s's elements at the later epoch: flown back a day, then forward again, it returns.
    const auto again = dyn::propagate_events(
        model.dynamics(), dyn::dop853_settings( options ), events, dyn::NoStop{}, b.start.epoch, b.start.x, b.end.epoch,
        0.0, dyn::ContactMode{} );
    REQUIRE( again );
    CHECK( ( again->trajectory.end.x.head< 3 >() - b.end.x.head< 3 >() ).norm() < 1e-6 );
}

TEST_CASE( "A trajectory flown: arcs until their events (spec 0032 increment 3.5)", "[trajectory][flight]" )
{
    const double a = 9000.0;
    const double e = 0.1;
    const double period = 2.0 * std::numbers::pi * std::sqrt( a * a * a / gm );
    const dyn::StateDescription s = state( a, e, 53.0 * deg, 30.0 * deg, 1000.0 );
    const auto flown_until = [&]( dyn::ArcEventKind kind, std::int32_t occurrence, bool backward )
    {
        dyn::ArcEvent event{ .event = kind, .occurrence = occurrence };
        if ( event.node() )
        {
            event.axes = icrf();
        }
        dyn::TimelineEntry x = arc( "x" );
        x.end = until( event );
        return fly( backward ? to( x, s ) : from( s, x ) ).arcs[0];
    };
    const auto radial = []( const Vec6d& x )
    { return x.head< 3 >().dot( x.tail< 3 >() ) / ( x.head< 3 >().norm() * x.tail< 3 >().norm() ); };

    const dyn::FlownArc apogee = flown_until( dyn::ArcEventKind::Apogee, 1, false );
    CHECK( std::abs( radial( apogee.end.x ) ) < 1e-10 );
    CHECK( std::abs( apogee.end.x.head< 3 >().norm() - a * ( 1.0 + e ) ) < 30.0 ); // J2's short-period terms
    const double to_apogee = ( apogee.end.epoch - epoch0() ).to_seconds();
    CHECK( to_apogee > 0.0 );
    CHECK( to_apogee < period );

    const dyn::FlownArc second = flown_until( dyn::ArcEventKind::Apogee, 2, false );
    CHECK( std::abs( radial( second.end.x ) ) < 1e-10 );
    CHECK( std::abs( ( second.end.epoch - apogee.end.epoch ).to_seconds() - period ) < 3e-3 * period ); // J2

    const dyn::FlownArc perigee = flown_until( dyn::ArcEventKind::Perigee, 1, true );
    CHECK( perigee.direction == dyn::ArcDirection::Backward );
    CHECK( std::abs( radial( perigee.start.x ) ) < 1e-10 );
    CHECK( std::abs( perigee.start.x.head< 3 >().norm() - a * ( 1.0 - e ) ) < 30.0 );
    CHECK( ( epoch0() - perigee.start.epoch ).to_seconds() > 0.0 );
    CHECK( ( epoch0() - perigee.start.epoch ).to_seconds() < period );

    const dyn::FlownArc node = flown_until( dyn::ArcEventKind::AscendingNode, 1, false );
    CHECK( std::abs( node.end.x[2] ) < 1e-6 );
    CHECK( node.end.x[5] > 0.0 );
    const dyn::FlownArc descending = flown_until( dyn::ArcEventKind::DescendingNode, 1, false );
    CHECK( std::abs( descending.end.x[2] ) < 1e-6 );
    CHECK( descending.end.x[5] < 0.0 );
}

TEST_CASE(
    "A trajectory flown: the thrust and the mass against a flight written by hand (spec 0032 increment 3.5)",
    "[trajectory][flight]" )
{
    const double m0 = 1000.0;
    const double duration = 2.0 * day;
    const dyn::StateDescription s = state( 7000.0, 0.02, 53.0 * deg, 30.0 * deg, m0 );
    const double flow = thrust_kn / ( dyn::standard_gravity_km_s2 * isp );
    const dyn::Options tight{ .rtol = 1e-13, .atol = 1e-13 };

    // Two-body with a thrust along T and the mass as the seventh component, by hand.
    const auto by_hand = [&]( const auto& x )
    {
        using T = lunorbit::ScalarOf< decltype( x ) >;
        const lunorbit::Vec3< T > r = x.template head< 3 >();
        const lunorbit::Vec3< T > v = x.template segment< 3 >( 3 );
        const lunorbit::Vec3< T > h = r.cross( v );
        const lunorbit::Vec3< T > t = h.cross( r ).normalized();
        const T rn = r.norm();
        lunorbit::Vec< T, 7 > dx;
        dx.template head< 3 >() = v;
        dx.template segment< 3 >( 3 ) = -gm / ( rn * rn * rn ) * r + thrust_kn / x[6] * t;
        dx[6] = -flow;
        return dx;
    };
    lunorbit::Vec< double, 7 > x0;
    x0.head< 6 >() = dyn::orbit_state( s.orbit, gm );
    x0[6] = m0;
    const auto hand =
        lunorbit::integrate( by_hand, epoch0(), x0, epoch0() + lunorbit::time_frames::Duration::from_days( 2 ), tight );
    REQUIRE( hand );

    dyn::TimelineEntry raise = arc( "raise", "kepler" );
    raise.end = lasting( duration );
    raise.thrust = dyn::ArcThrust{ .thruster = { .name = "hall" } };
    const dyn::TrajectoryFlight flight = fly( from( s, raise ), { .options = tight } );
    const dyn::FlownArc& f = flight.arcs[0];
    CHECK( f.end.mass == m0 - flow * duration );
    CHECK( std::abs( f.end.mass - hand->end.x[6] ) < 1e-9 );
    INFO( "position " << ( f.end.x.head< 3 >() - hand->end.x.head< 3 >() ).norm() << " km" );
    CHECK( ( f.end.x.head< 3 >() - hand->end.x.head< 3 >() ).norm() < 1e-6 );
    CHECK( ( f.end.x.segment< 3 >( 3 ) - hand->end.x.segment< 3 >( 3 ) ).norm() < 1e-9 );
    // The thrust raised the orbit: the semi-major axis grew by about 2 a^2 F / m v ... over the arc, by the rocket
    // equation's delta-v along the motion.
    const double dv = dyn::standard_gravity_km_s2 * isp * std::log( m0 / f.end.mass );
    const double a1 = dyn::elements( Vec6d{ f.end.x }, gm ).a;
    const double v0 = std::sqrt( gm / 7000.0 );
    CHECK( std::abs( ( a1 - 7000.0 ) - 2.0 * 7000.0 * dv / v0 ) < 0.02 * 2.0 * 7000.0 * dv / v0 );

    // Backward: the mass grows into the past.
    const dyn::FlownArc g = fly( to( raise, s ), { .options = tight } ).arcs[0];
    CHECK( g.start.mass == m0 + flow * duration );
    CHECK( g.end.mass == m0 );

    // The law in TNW at zero (along the velocity) is not along T off the circle; in RTN at zero it is.
    dyn::TimelineEntry rtn = raise;
    rtn.thrust = dyn::ArcThrust{ .thruster = { .name = "hall" },
                                 .law = dyn::SphericalLaw{ .frame = dyn::ThrustFrame::Rtn,
                                                           .in_plane = cfg::fixed( 0.0 ),
                                                           .out_of_plane = cfg::fixed( 0.0 ) } };
    CHECK( fly( from( s, rtn ), { .options = tight } ).arcs[0].end.x == f.end.x );
    dyn::TimelineEntry tnw = rtn;
    tnw.thrust = dyn::ArcThrust{ .thruster = { .name = "hall" },
                                 .law = dyn::StereographicLaw{
                                     .frame = dyn::ThrustFrame::Tnw, .u = cfg::fixed( 0.0 ), .w = cfg::fixed( 0.0 ) } };
    CHECK( fly( from( s, tnw ), { .options = tight } ).arcs[0].end.x != f.end.x );
}

TEST_CASE(
    "A trajectory flown: a burn fixed in space that turns the orbital momentum over, against a flight written by hand "
    "(spec 0032 revision 67)",
    "[trajectory][flight]" )
{
    // Near the apogee of a long ellipse, 0.2 km/s by 1 kN against a velocity of 0.17: the momentum goes through zero,
    // where the axes of rtn and tnw have no direction and turn over.
    const double m0 = 1000.0;
    const double flow = 1.0 / ( dyn::standard_gravity_km_s2 * isp );
    const double duration = 200.0;
    const dyn::StateDescription s = state( 200'000.0, 0.97, 53.0 * deg, std::numbers::pi, m0 );
    const Vec6d at = dyn::orbit_state( s.orbit, gm );
    const Vec3d v0 = at.tail< 3 >();
    const Vec3d direction = -v0.normalized();
    dyn::UniverseDescription u = universe();
    u.spacecraft[0].thrusters.push_back(
        dyn::UniverseThruster{ .name = "big", .thrust = cfg::fixed( 1.0 ), .specific_impulse = cfg::fixed( isp ) } );
    dyn::TimelineEntry burn = arc( "burn", "kepler" );
    burn.end = lasting( duration );
    burn.thrust =
        dyn::ArcThrust{ .thruster = { .name = "big" },
                        .law = dyn::SphericalLaw{ .frame = dyn::ThrustFrame::Icrf,
                                                  .in_plane = cfg::fixed( std::atan2( direction[1], direction[0] ) ),
                                                  .out_of_plane = cfg::fixed( std::asin( direction[2] ) ) } };
    const auto flight = dyn::fly_trajectory( u, from( s, burn ) );
    REQUIRE( flight );
    const Vec6d end = flight->arcs[0].end.x;

    const auto by_hand = [&]( const auto& x )
    {
        using T = lunorbit::ScalarOf< decltype( x ) >;
        const lunorbit::Vec3< T > r = x.template head< 3 >();
        const T rn = r.norm();
        lunorbit::Vec< T, 7 > dx;
        dx.template head< 3 >() = x.template segment< 3 >( 3 );
        dx.template segment< 3 >( 3 ) = -gm / ( rn * rn * rn ) * r + 1.0 / x[6] * direction;
        dx[6] = -flow;
        return dx;
    };
    lunorbit::Vec< double, 7 > x0;
    x0.head< 6 >() = at;
    x0[6] = m0;
    const auto hand = lunorbit::integrate(
        by_hand, epoch0(), x0, epoch0() + lunorbit::time_frames::Duration::from_seconds( 200 ), dyn::Options{} );
    REQUIRE( hand );
    CHECK( ( end.head< 3 >() - hand->end.x.head< 3 >() ).norm() < 1e-9 );
    CHECK( ( end.tail< 3 >() - hand->end.x.segment< 3 >( 3 ) ).norm() < 1e-12 );
    const Vec3d before = at.head< 3 >().cross( v0 );
    const Vec3d after = end.head< 3 >().cross( Vec3d{ end.tail< 3 >() } );
    CHECK( before.dot( after ) < 0.0 );
}

// The universe with a drag in a low orbit and a thruster of 0.1 N: the drag's acceleration over the mass changes by the
// fall of the mass, which a model without a thrust term learns from ModelDynamics::external_rate (section 6.4).
[[nodiscard]] const dyn::UniverseDescription& drag_universe()
{
    static const dyn::UniverseDescription u = []
    {
        dyn::UniverseDescription d = universe();
        d.bodies[0].shape = dyn::ShapeDescription{ .equatorial_radius = 6378.137, .flattening = 0.0033528106647474805 };
        const std::string tables = LUNORBIT_IERS_TABLES_DIR;
        d.earth_orientation =
            dyn::EarthOrientationDescription{ .precession_nutation = { tables + "/tab5.2a.txt", tables + "/tab5.2b.txt",
                                                                       tables + "/tab5.2d.txt" },
                                              .eop = LUNORBIT_EOP_ZERO_2026_PATH };
        d.spacecraft[0].thrusters.push_back(
            dyn::UniverseThruster{
                .name = "big", .thrust = cfg::fixed( 1e-4 ), .specific_impulse = cfg::fixed( 300.0 ) } );
        const auto start = cfg::Scalar< Tdb >::read( "2026-01-01T00:00:00 TDB" );
        const auto end = cfg::Scalar< Tdb >::read( "2026-01-08T00:00:00 TDB" );
        REQUIRE( start );
        REQUIRE( end );
        d.dynamics.push_back(
            dyn::UniverseDynamics{
                .name = "drag",
                .center = { .name = "Earth" },
                .span = dyn::SpanDescription{ .start = start.value_or( Tdb{} ), .end = end.value_or( Tdb{} ) },
                .forces = { dyn::PointMass{ .body = "Earth" },
                            dyn::Drag{ .body = "Earth",
                                       .area = 10e-6,
                                       .cd = 2.2,
                                       .atmosphere = dyn::ExponentialAtmosphere{ .reference_height = 400.0,
                                                                                 .reference_density = 3.725e-3,
                                                                                 .scale_height = 58.515 } } } } );
        return d;
    }();
    return u;
}

TEST_CASE(
    "A trajectory flown: the drag sees the falling mass, against a flight written by hand (spec 0032 increment 3.5)",
    "[trajectory][flight]" )
{
    const double m0 = 100.0;
    const auto t0 = cfg::Scalar< Tdb >::read( "2026-01-02T00:00:00 TDB" );
    REQUIRE( t0 );
    const Tdb start = t0.value_or( Tdb{} );
    const dyn::StateDescription s = state( 6678.0, 0.001, 53.0 * deg, 30.0 * deg, m0, start );
    const double thrust = 1e-4;
    const double flow = thrust / ( dyn::standard_gravity_km_s2 * 300.0 );
    const dyn::Options tight{ .rtol = 1e-13, .atol = 1e-13 };

    // The model as the flight builds it: the spacecraft's mass a parameter, here the seventh component's.
    auto d = dyn::model_description( drag_universe(), "drag", "sat", m0 );
    REQUIRE( d );
    d->parameters.push_back( dyn::ParameterDescription{ .name = "mass", .value = m0 } );
    dyn::SpacecraftDescription craft = d->spacecraft.value_or( dyn::SpacecraftDescription{} );
    craft.mass_parameter = "mass";
    d->spacecraft = craft;
    auto built = dyn::build( *d );
    REQUIRE( built );
    const dyn::Model& model = *built;
    const std::size_t k = model.parameter_index( "mass" ).value_or( 0 );
    // The dynamics read the parameters through a span: p's mass is written before each evaluation.
    std::vector< double > p( model.parameters().begin(), model.parameters().end() );
    auto dynamics = model.dynamics( std::span< const double >{ p } );
    REQUIRE( dynamics );
    const dyn::ModelDynamics< double > f_model = *dynamics;
    const auto hand = [&]( bool falling )
    {
        const auto by_hand = [&]( const Tdb& t_ref, double dt, const lunorbit::Vec< double, 7 >& x )
        {
            p[k] = falling ? x[6] : m0;
            const Vec6d x6 = x.head< 6 >();
            const Vec6d f = f_model( t_ref, dt, x6 ).value();
            const Vec3d r = x6.head< 3 >();
            const Vec3d t = r.cross( Vec3d{ x6.tail< 3 >() } ).cross( r ).normalized();
            lunorbit::Vec< double, 7 > dx;
            dx.head< 6 >() = f;
            dx.segment< 3 >( 3 ) += thrust / x[6] * t;
            dx[6] = -flow;
            return dx;
        };
        lunorbit::Vec< double, 7 > x0;
        x0.head< 6 >() = dyn::orbit_state( s.orbit, gm );
        x0[6] = m0;
        auto flown =
            lunorbit::integrate( by_hand, start, x0, start + lunorbit::time_frames::Duration::from_hours( 6 ), tight );
        REQUIRE( flown );
        return lunorbit::Vec< double, 7 >{ flown->end.x };
    };

    dyn::TimelineEntry raise = arc( "raise", "drag" );
    raise.end = lasting( 6.0 * 3600.0 );
    raise.thrust = dyn::ArcThrust{ .thruster = { .name = "big" } };
    auto flight = dyn::fly_trajectory( drag_universe(), from( s, raise ), { .options = tight } );
    REQUIRE( flight );
    const dyn::FlightEnd end = flight->arcs[0].end;
    const lunorbit::Vec< double, 7 > falling = hand( true );
    const lunorbit::Vec< double, 7 > held = hand( false );
    CHECK( std::abs( end.mass - falling[6] ) < 1e-9 );
    INFO(
        "position " << ( end.x.head< 3 >() - falling.head< 3 >() ).norm() << " km, with the mass held "
                    << ( end.x.head< 3 >() - held.head< 3 >() ).norm() << " km" );
    CHECK( ( end.x.head< 3 >() - falling.head< 3 >() ).norm() < 1e-6 );
    CHECK( ( end.x.segment< 3 >( 3 ) - falling.segment< 3 >( 3 ) ).norm() < 1e-9 );
    // The drag at the arc's first mass throughout would miss by far more.
    CHECK( ( end.x.head< 3 >() - held.head< 3 >() ).norm() > 1e-2 );
}

TEST_CASE( "A trajectory flown: an arc that leaves its dynamics' span says which (spec 0042 4.9)", "[trajectory]" )
{
    const auto failure = []( std::int64_t hours_after_start, double days )
    {
        const auto start = cfg::Scalar< Tdb >::read( "2026-01-01T00:00:00 TDB" );
        REQUIRE( start );
        const dyn::StateDescription s = state(
            6678.0, 0.001, 53.0 * deg, 30.0 * deg, 100.0,
            start.value_or( Tdb{} ) + lunorbit::time_frames::Duration::from_hours( hours_after_start ) );
        dyn::TimelineEntry coast = arc( "coast", "drag" );
        coast.end = lasting( days * 86'400.0 );
        const auto flight = dyn::fly_trajectory( drag_universe(), from( s, coast ) );
        REQUIRE( !flight );
        REQUIRE( flight.error().size() == 1 );
        CHECK( flight.error().front().path == "timeline.coast" );
        return flight.error().front().message;
    };
    const std::string span = " the span of its dynamics 'drag', 2026-01-01T00:00:00.000000000 TDB to "
                             "2026-01-08T00:00:00.000000000 TDB";
    CHECK( failure( -24, 2.0 ) == "the arc starts at 2025-12-31T00:00:00.000000000 TDB, outside" + span );
    CHECK( failure( 144, 2.0 ) == "the arc starts at 2026-01-07T00:00:00.000000000 TDB and leaves" + span );
}

TEST_CASE(
    "A trajectory flown: the models kept between flights change no bit of them (spec 0036 test 9)",
    "[trajectory][flight]" )
{
    // A thrust arc through a drag, so that the mass reaches the forces and the partials need a model of their own.
    const auto t0 = cfg::Scalar< Tdb >::read( "2026-01-02T00:00:00 TDB" );
    REQUIRE( t0 );
    const auto flown = []( const dyn::UniverseDescription& u, double mass, bool partials,
                           const std::shared_ptr< dyn::FlightModels >& models, Tdb start )
    {
        // The semi-major axis and the duration free.
        dyn::StateDescription s = state( 6678.0, 0.001, 53.0 * deg, 30.0 * deg, mass, start );
        std::get< dyn::KeplerianOrbit >( s.orbit ).semi_major_axis = cfg::free( 6678.0 );
        dyn::TimelineEntry raise = arc( "raise", "drag" );
        raise.end = dyn::EndCondition{ .duration = cfg::free( 3600.0 ) };
        raise.thrust = dyn::ArcThrust{ .thruster = { .name = "big" } };
        auto flight = dyn::fly_trajectory( u, from( s, raise ), { .partials = partials, .models = models } );
        REQUIRE( flight );
        return std::move( *flight );
    };
    const Tdb start = t0.value_or( Tdb{} );
    dyn::UniverseDescription denser = drag_universe();
    std::get< dyn::Drag >( denser.dynamics.back().forces[1] ).cd = 2.3;
    // Without the drag no term has a mass: the models are used again at another mass (spec 0041 section 4.3).
    dyn::UniverseDescription massless = drag_universe();
    massless.dynamics.back().forces.pop_back();

    const auto kept = std::make_shared< dyn::FlightModels >();
    // In turn: built, used again, used again with partials, built anew for another mass and another universe, and back;
    // without a term with a mass, used again at other masses.
    struct Case
    {
        const dyn::UniverseDescription* universe;
        double mass;
        bool partials;
    };
    const std::array cases{ Case{ .universe = &drag_universe(), .mass = 100.0, .partials = false },
                            Case{ .universe = &drag_universe(), .mass = 100.0, .partials = false },
                            Case{ .universe = &drag_universe(), .mass = 100.0, .partials = true },
                            Case{ .universe = &drag_universe(), .mass = 90.0, .partials = true },
                            Case{ .universe = &denser, .mass = 90.0, .partials = false },
                            Case{ .universe = &drag_universe(), .mass = 100.0, .partials = true },
                            Case{ .universe = &massless, .mass = 100.0, .partials = false },
                            Case{ .universe = &massless, .mass = 90.0, .partials = true },
                            Case{ .universe = &massless, .mass = 80.0, .partials = false } };
    for ( const Case& c : cases )
    {
        CAPTURE( c.mass, c.partials );
        const dyn::TrajectoryFlight a = flown( *c.universe, c.mass, c.partials, kept, start );
        const dyn::TrajectoryFlight b = flown( *c.universe, c.mass, c.partials, {}, start );
        CHECK( a.arcs[0].end.x == b.arcs[0].end.x );
        CHECK( a.arcs[0].end.mass == b.arcs[0].end.mass );
        CHECK( a.arcs[0].end_partials.columns == b.arcs[0].end_partials.columns );
        CHECK( a.arcs[0].end_partials.columns.size() == ( c.partials ? 2 : 0 ) );
        CHECK( a.arcs[0].end_partials.rows == b.arcs[0].end_partials.rows );
    }
    CHECK(
        flown( denser, 90.0, false, kept, start ).arcs[0].end.x !=
        flown( drag_universe(), 90.0, false, kept, start ).arcs[0].end.x );
    // More universes than are kept at once (four; spec 0042 section 4.5): the one used longest ago is forgotten and
    // built anew when it comes again, the same bits either way; so is the first of all, forgotten meanwhile.
    for ( const double cd : { 2.05, 2.1, 2.15, 2.2, 2.25, 2.05 } )
    {
        CAPTURE( cd );
        dyn::UniverseDescription other = drag_universe();
        std::get< dyn::Drag >( other.dynamics.back().forces[1] ).cd = cd;
        CHECK(
            flown( other, 100.0, true, kept, start ).arcs[0].end.x ==
            flown( other, 100.0, true, {}, start ).arcs[0].end.x );
    }
    CHECK(
        flown( drag_universe(), 100.0, true, kept, start ).arcs[0].end.x ==
        flown( drag_universe(), 100.0, true, {}, start ).arcs[0].end.x );
}

TEST_CASE(
    "A trajectory flown: one store of kept models on several threads, each flight to a flight alone's bits (spec 0042 "
    "section 4.5)",
    "[trajectory][flight]" )
{
    const auto t0 = cfg::Scalar< Tdb >::read( "2026-01-02T00:00:00 TDB" );
    REQUIRE( t0 );
    const Tdb start = t0.value_or( Tdb{} );
    // Without assertions, which are the main thread's: the end's state, none where the flight failed.
    const auto end_of = [start](
                            const dyn::UniverseDescription& u, double mass,
                            const std::shared_ptr< dyn::FlightModels >& models ) -> std::optional< lunorbit::Vec6d >
    {
        dyn::TimelineEntry raise = arc( "raise", "drag" );
        raise.end = dyn::EndCondition{ .duration = cfg::fixed( 600.0 ) };
        raise.thrust = dyn::ArcThrust{ .thruster = { .name = "big" } };
        const auto flight = dyn::fly_trajectory(
            u, from( state( 6678.0, 0.001, 53.0 * deg, 30.0 * deg, mass, start ), raise ), { .models = models } );
        return flight ? std::optional{ flight->arcs[0].end.x } : std::nullopt;
    };
    dyn::UniverseDescription denser = drag_universe();
    std::get< dyn::Drag >( denser.dynamics.back().forces[1] ).cd = 2.3;
    // Masses that repeat (one thread builds the model, the others wait for it) and masses that differ (models built
    // side by side, outside the store's lock), in two universes.
    struct Case
    {
        const dyn::UniverseDescription* universe;
        double mass;
    };
    std::vector< Case > cases;
    cases.reserve( 16 );
    for ( std::size_t k = 0; k < 16; ++k )
    {
        cases.push_back(
            { .universe = k % 4 == 3 ? &denser : &drag_universe(),
              .mass = 100.0 - 5.0 * static_cast< double >( k % 3 ) } );
    }
    const auto kept = std::make_shared< dyn::FlightModels >();
    std::vector< std::optional< lunorbit::Vec6d > > ends( cases.size() );
    {
        std::vector< std::jthread > threads;
        threads.reserve( cases.size() );
        for ( std::size_t k = 0; k < cases.size(); ++k )
        {
            threads.emplace_back( [&, k] { ends[k] = end_of( *cases[k].universe, cases[k].mass, kept ); } );
        }
    }
    for ( std::size_t k = 0; k < cases.size(); ++k )
    {
        CAPTURE( k );
        const std::optional< lunorbit::Vec6d > alone = end_of( *cases[k].universe, cases[k].mass, {} );
        REQUIRE( alone.has_value() );
        CHECK( ends[k] == alone );
    }
    // And again from the store, now filled.
    for ( std::size_t k = 0; k < 4; ++k )
    {
        CHECK( end_of( *cases[k].universe, cases[k].mass, kept ) == ends[k] );
    }
}

TEST_CASE(
    "A dynamics' model: the flight's own, kept as a flight's (spec 0042 section 4.5 part 3, test 4)",
    "[trajectory][flight]" )
{
    // The model as the flight builds it (flown_model): the spacecraft's mass a parameter where a term has one.
    auto d = dyn::model_description( drag_universe(), "drag", "sat", 100.0 );
    REQUIRE( d );
    d->parameters.push_back( dyn::ParameterDescription{ .name = "mass", .value = 100.0 } );
    dyn::SpacecraftDescription craft = d->spacecraft.value_or( dyn::SpacecraftDescription{} );
    craft.mass_parameter = "mass";
    d->spacecraft = craft;
    const auto built = dyn::build( *d );
    REQUIRE( built );

    const auto alone = dyn::dynamics_model( drag_universe(), "drag", "sat", 100.0 );
    REQUIRE( alone );
    CHECK( cfg::same( ( *alone )->description(), built->description() ) );
    const auto mass = ( *alone )->parameter_index( "mass" );
    REQUIRE( mass );
    CHECK( ( *alone )->parameters()[mass.value_or( 0 )] == 100.0 );

    // From the store: the same model at the second call, another at another mass, the first again; a flight of the
    // spacecraft in the dynamics finds the one the call left.
    const auto kept = std::make_shared< dyn::FlightModels >();
    const auto first = dyn::dynamics_model( drag_universe(), "drag", "sat", 100.0, kept );
    const auto second = dyn::dynamics_model( drag_universe(), "drag", "sat", 100.0, kept );
    const auto lighter = dyn::dynamics_model( drag_universe(), "drag", "sat", 90.0, kept );
    const auto third = dyn::dynamics_model( drag_universe(), "drag", "sat", 100.0, kept );
    REQUIRE( first );
    REQUIRE( second );
    REQUIRE( lighter );
    REQUIRE( third );
    CHECK( first->get() == second->get() );
    CHECK( first->get() == third->get() );
    CHECK( first->get() != lighter->get() );
    CHECK( cfg::same( ( *first )->description(), built->description() ) );
    const auto light_mass = ( *lighter )->parameter_index( "mass" );
    REQUIRE( light_mass );
    CHECK( ( *lighter )->parameters()[light_mass.value_or( 0 )] == 90.0 );
    dyn::TrajectoryDescription t{ .name = "one", .spacecraft = { .name = "sat" }, .timeline = {} };
    t.timeline.push_back( arc( "coast", "drag" ) );
    const auto flown = dyn::kept_model( drag_universe(), t, "drag", 100.0, kept );
    REQUIRE( flown );
    CHECK( &( *flown )->model == first->get() );

    // The names' errors say what there is.
    const auto nowhere = dyn::dynamics_model( drag_universe(), "dragg", "sat", 100.0, kept );
    REQUIRE( !nowhere );
    CHECK( nowhere.error().message.contains( "did you mean 'drag'" ) );
    const auto nobody = dyn::dynamics_model( drag_universe(), "drag", "sta", 100.0, kept );
    REQUIRE( !nobody );
    CHECK( nobody.error().message.contains( "did you mean 'sat'" ) );
}

TEST_CASE( "A trajectory without a spacecraft (spec 0042 section 4.8)", "[trajectory][flight]" )
{
    // The same flight to the bit as with one, where the mass does not act: states, partials, in a universe that has
    // spacecraft and in one that has none.
    dyn::TimelineEntry coast = arc( "coast" );
    coast.end = lasting( 0.5 * day );
    dyn::StateDescription start = state( 7000.0, 0.01, 0.9, 0.3, 500.0 );
    start.orbit = []( dyn::OrbitDescription o )
    {
        std::get< dyn::KeplerianOrbit >( o ).inclination.free = true;
        return o;
    }( start.orbit );
    const dyn::TrajectoryDescription with = from( start, coast );
    dyn::TrajectoryDescription without = with;
    without.spacecraft = {};
    dyn::UniverseDescription empty = universe();
    empty.spacecraft.clear();
    const dyn::FlightSettings settings{ .partials = true };
    const dyn::TrajectoryFlight a = fly( with, settings );
    const dyn::TrajectoryFlight b = fly( without, settings );
    const auto c = dyn::fly_trajectory( empty, without, settings );
    REQUIRE( c );
    for ( const dyn::TrajectoryFlight* f : { &b, &*c } )
    {
        CHECK( f->arcs[0].end.x == a.arcs[0].end.x );
        CHECK( f->arcs[0].end.epoch == a.arcs[0].end.epoch );
        CHECK( f->arcs[0].end_partials.columns == a.arcs[0].end_partials.columns );
        CHECK( f->arcs[0].end_partials.rows == a.arcs[0].end_partials.rows );
        CHECK( f->columns == a.columns );
    }

    // A dynamics with drag has the mass: refused at the arc's dynamics, and by the model of such a flight.
    dyn::TrajectoryDescription dragged = without;
    dragged.timeline[1].dynamics.name = "drag";
    const std::vector< lunorbit::Error > errors = dyn::check_trajectory( dragged, drag_universe() );
    REQUIRE( errors.size() == 1 );
    CHECK( errors[0].path == "timeline.coast.dynamics" );
    CHECK( errors[0].message.contains( "the mass acts in 'drag'" ) );
    const auto model = dyn::dynamics_model( drag_universe(), "drag", "", 100.0 );
    REQUIRE( !model );
    CHECK( model.error().path == "spacecraft" );
}

TEST_CASE(
    "A universe's axes model: its Earth orientation, kept as the axes' (spec 0042 section 4.5 part 4, test 2)",
    "[trajectory][flight]" )
{
    // The Earth orientation is the universe's in any model built from it: the flight's model has the same table.
    const auto flown = dyn::dynamics_model( drag_universe(), "drag", "sat", 100.0 );
    const auto alone = dyn::axes_model( drag_universe(), "drag" );
    REQUIRE( flown );
    REQUIRE( alone );
    const auto a = ( *alone )->earth_orientation();
    const auto b = ( *flown )->earth_orientation();
    REQUIRE( a.count > 0 );
    CHECK( a.count == b.count );
    CHECK( a.start == b.start );
    CHECK( a.interval == b.interval );
    CHECK( std::ranges::equal( a.coefficients, b.coefficients ) );
    // The terms that need a mass are left out: the axes need no force.
    CHECK( ( *alone )->description().dynamics.forces.size() == 1 );
    CHECK( ( *flown )->description().dynamics.forces.size() == 2 );

    // From the store: the same model at the second call.
    const auto kept = std::make_shared< dyn::FlightModels >();
    const auto first = dyn::axes_model( drag_universe(), "drag", kept );
    const auto second = dyn::axes_model( drag_universe(), "drag", kept );
    REQUIRE( first );
    REQUIRE( second );
    CHECK( first->get() == second->get() );
    CHECK( first->get() != alone->get() );
    // An unknown dynamics says the names.
    const auto nowhere = dyn::axes_model( drag_universe(), "dragg", kept );
    REQUIRE( !nowhere );
    CHECK( nowhere.error().message.contains( "did you mean 'drag'" ) );
}

// A state description of a flight's end (its Keplerian elements about the Earth).
[[nodiscard]] dyn::StateDescription described( const dyn::FlightEnd& end )
{
    const dyn::Elements< double > el = dyn::elements( end.x, gm );
    const double e = std::hypot( el.ex, el.ey );
    const double argp = std::atan2( el.ey, el.ex );
    dyn::StateDescription s = state( el.a, e, el.i, el.u - argp, end.mass, end.epoch );
    std::get< dyn::KeplerianOrbit >( s.orbit ).node = cfg::fixed( el.raan );
    std::get< dyn::KeplerianOrbit >( s.orbit ).argument_of_perigee = cfg::fixed( argp );
    return s;
}

TEST_CASE(
    "A trajectory flown with a fraction: the arcs at the nodes, the share of the time, the averaged rates (spec 0032 "
    "increment 3.6)",
    "[trajectory][flight]" )
{
    const double m0 = 1000.0;
    const double flow = thrust_kn / ( dyn::standard_gravity_km_s2 * isp );
    const dyn::Options tight{ .rtol = 1e-13, .atol = 1e-13 };
    // A circle from its ascending node (u = omega + nu = 0) until the fifteenth ascending node after it, the engine on
    // for 80 % of each revolution in two arcs centred on the nodes.
    const dyn::StateDescription s = state( 7000.0, 0.0, 53.0 * deg, -20.0 * deg, m0 );
    dyn::TimelineEntry raise = arc( "raise", "kepler" );
    raise.end = until( dyn::ArcEvent{ .event = dyn::ArcEventKind::AscendingNode, .axes = icrf(), .occurrence = 15 } );
    raise.thrust = dyn::ArcThrust{ .thruster = { .name = "hall" },
                                   .fraction = cfg::fixed( 0.8 ),
                                   .axes = cfg::Ref< dyn::UniverseAxes >{ .name = "icrf" } };
    const dyn::TrajectoryFlight flight = fly( from( s, raise ), { .options = tight, .keep_solutions = true } );
    const dyn::FlownArc& f = flight.arcs[0];
    const double span = ( f.end.epoch - f.start.epoch ).to_seconds();
    const double period = 2.0 * std::numbers::pi * std::sqrt( 7000.0 * 7000.0 * 7000.0 / gm );
    INFO(
        std::format(
            "on {:.3e} off 0.8 over {:.4f} revolutions, {} switches", f.on_time / span - 0.8, span / period,
            f.switches ) );
    // Four switches a revolution; the share of the angle is the share of the time on a circle (1.8e-12 off; the thrust
    // along T on arcs symmetric about the nodes leaves the orbit circular).
    CHECK( f.switches == 60 );
    CHECK( std::abs( span / period - 15.0 ) < 0.02 );
    CHECK( std::abs( f.on_time / span - 0.8 ) < 1e-9 );
    CHECK( std::abs( f.end.mass - ( m0 - flow * f.on_time ) ) < 1e-12 * m0 );
    CHECK( std::abs( f.end.x[2] ) < 1e-6 );
    // Each piece ends at an edge (cos^2 u at cos^2 of 72 deg) or at an ascending node (cos^2 u = 1).
    const double threshold = std::pow( std::cos( 0.4 * std::numbers::pi ), 2 );
    REQUIRE( f.solution.size() == 75 );
    double worst = 0.0;
    for ( const auto& piece : f.solution )
    {
        const double score = dyn::node_score( Vec6d{ piece.end.x } );
        worst = std::max( worst, std::min( std::abs( score - threshold ), std::abs( score - 1.0 ) ) );
    }
    INFO( "the pieces' ends within " << worst << " of an edge or a node" );
    CHECK( worst < 1e-9 );

    // The averaged model's rates (spec 0028 (31), the arcs at the nodes, the switch nearly sharp) at the flight's two
    // ends, against its change over the whole revolutions: lambda = ( 1, 0, 0, 0, 0 ) steers along T, as along_track.
    const auto mean = [&]( const dyn::FlightEnd& end )
    {
        const auto el = dyn::equinoctial( Vec6d{ end.x }, gm );
        dyn::AveragedState< double > y;
        y << el.p, el.f, el.g, el.h, el.k, end.mass;
        return y;
    };
    const dyn::AveragedModel averaged{ .mu = gm,
                                       .thrust = thrust_kn,
                                       .exhaust = dyn::standard_gravity_km_s2 * isp,
                                       .samples = 4096,
                                       .fraction = 0.8,
                                       .switch_width = 0.01 };
    dyn::Costates< double > lambda;
    lambda << 1.0, 0.0, 0.0, 0.0, 0.0;
    const dyn::AveragedState< double > rates = 0.5 * ( dyn::averaged_rates( mean( f.start ), lambda, averaged ) +
                                                       dyn::averaged_rates( mean( f.end ), lambda, averaged ) );
    const double flown_p = mean( f.end )[0] - mean( f.start )[0];
    INFO(
        std::format(
            "p by {:.6f} km flown, {:.3e} of it off the averaged; the mass {:.3e} off", flown_p,
            flown_p / ( rates[0] * span ) - 1.0, ( f.end.mass - m0 ) / ( rates[5] * span ) - 1.0 ) );
    CHECK( std::abs( flown_p / ( rates[0] * span ) - 1.0 ) < 1e-5 ); // 2.7e-7
    CHECK( std::abs( ( f.end.mass - m0 ) / ( rates[5] * span ) - 1.0 ) < 1e-5 );

    // Backward from the end over the same time: the engine's arcs found from the other side, back to the start.
    dyn::TimelineEntry back = arc( "back", "kepler" );
    back.end = lasting( span );
    back.thrust = raise.thrust;
    const dyn::FlownArc b = fly( to( back, described( f.end ) ), { .options = tight } ).arcs[0];
    const Vec6d x0 = dyn::orbit_state( s.orbit, gm );
    INFO( "back to the start within " << ( b.start.x.head< 3 >() - x0.head< 3 >() ).norm() << " km" );
    CHECK( b.direction == dyn::ArcDirection::Backward );
    CHECK( b.switches == 60 );
    CHECK( std::abs( b.on_time - f.on_time ) < 1e-6 );
    CHECK( ( b.start.x.head< 3 >() - x0.head< 3 >() ).norm() < 1e-6 );
    CHECK( std::abs( b.start.mass - m0 ) < 1e-9 );

    // A fraction of 100 % is the arc without one, to the bit.
    dyn::TimelineEntry full = raise;
    full.thrust = dyn::ArcThrust{ .thruster = { .name = "hall" },
                                  .fraction = cfg::fixed( 1.0 ),
                                  .axes = cfg::Ref< dyn::UniverseAxes >{ .name = "icrf" } };
    dyn::TimelineEntry plain = raise;
    plain.thrust = dyn::ArcThrust{ .thruster = { .name = "hall" } };
    const dyn::FlownArc g = fly( from( s, full ) ).arcs[0];
    CHECK( g.end.x == fly( from( s, plain ) ).arcs[0].end.x );
    CHECK( g.switches == 0 );
    CHECK( std::abs( g.on_time - ( g.end.epoch - g.start.epoch ).to_seconds() ) < 1e-9 );
}

TEST_CASE( "A trajectory flown: the meetings' gaps and the threads (spec 0032 increment 3.5)", "[trajectory][flight]" )
{
    const dyn::StateDescription s = state( 7000.0, 0.01, 53.0 * deg, 30.0 * deg, 1000.0 );
    // Two days flown forward from s: its end as the slot's state of a two-ended trajectory.
    dyn::TimelineEntry whole = arc( "whole" );
    whole.end = lasting( 2.0 * day );
    const dyn::FlownArc w = fly( from( s, whole ) ).arcs[0];
    const dyn::Elements< double > el = dyn::elements( w.end.x, gm );
    const double e = std::hypot( el.ex, el.ey );
    const double argp = std::atan2( el.ey, el.ex );
    dyn::StateDescription slot = state( el.a, e, el.i, el.u - argp, 1000.0, w.end.epoch );
    std::get< dyn::KeplerianOrbit >( slot.orbit ).node = cfg::fixed( el.raan );
    std::get< dyn::KeplerianOrbit >( slot.orbit ).argument_of_perigee = cfg::fixed( argp );

    dyn::TimelineEntry first = arc( "first" );
    first.end = lasting( 1.0 * day );
    dyn::TimelineEntry second = arc( "second" );
    second.end = lasting( 1.0 * day );
    const dyn::TrajectoryFlight two = fly( trajectory(
        { dyn::control_point( "start", s ), first, dyn::match_point( "meet" ), second,
          dyn::control_point( "slot", slot ) } ) );
    REQUIRE( two.meetings.size() == 1 );
    const dyn::MeetingGap& gap = two.meetings[0];
    CHECK( gap.boundary == 1 );
    CHECK( gap.epoch == 0.0 );
    CHECK( gap.mass == 0.0 );
    INFO( "gap " << gap.position.norm() << " km, " << gap.velocity.norm() << " km/s" );
    CHECK( gap.position.norm() < 1e-6 );
    CHECK( gap.velocity.norm() < 1e-9 );

    // Multiple shooting: four arcs from states, the same bits on one thread and on four.
    std::vector< dyn::TimelineEntry > legs;
    for ( int k = 0; k < 4; ++k )
    {
        legs.push_back(
            dyn::control_point(
                std::format( "at{}", k ), state(
                                              7000.0 + 100.0 * k, 0.01, 53.0 * deg, 30.0 * k * deg, 1000.0,
                                              epoch0() + lunorbit::time_frames::Duration::from_hours( 6 * k ) ) ) );
        dyn::TimelineEntry x = arc( std::format( "leg{}", k ) );
        x.end = lasting( 6.0 * 3600.0 );
        if ( k % 2 == 1 )
        {
            x.thrust = dyn::ArcThrust{ .thruster = { .name = "hall" } };
        }
        legs.push_back( x );
    }
    const dyn::TrajectoryFlight one = fly( trajectory( legs ), { .threads = 1 } );
    const dyn::TrajectoryFlight four = fly( trajectory( legs ), { .threads = 4 } );
    REQUIRE( one.meetings.size() == 3 );
    REQUIRE( four.meetings.size() == 3 );
    for ( std::size_t k = 0; k < 4; ++k )
    {
        CHECK( one.arcs[k].end.x == four.arcs[k].end.x );
        CHECK( one.arcs[k].end.mass == four.arcs[k].end.mass );
    }
    for ( std::size_t m = 0; m < 3; ++m )
    {
        CHECK( one.meetings[m].position == four.meetings[m].position );
        CHECK( one.meetings[m].epoch == 0.0 );
        CHECK( one.meetings[m].position.norm() > 1.0 ); // the legs' states are not on one orbit
    }
}

TEST_CASE(
    "A trajectory flown: the equator's plane with a fraction, and the event not found (spec 0032 increments 3.5, 3.6)",
    "[trajectory][flight]" )
{
    // An orbit in the equator's plane has no nodes for the thrust's arcs.
    const dyn::StateDescription flat_state = state( 7000.0, 0.01, 0.0, 30.0 * deg, 1000.0 );
    dyn::TimelineEntry raise = arc( "raise" );
    raise.end = lasting( day );
    raise.thrust = dyn::ArcThrust{ .thruster = { .name = "hall" },
                                   .fraction = cfg::fixed( 0.8 ),
                                   .axes = cfg::Ref< dyn::UniverseAxes >{ .name = "icrf" } };
    const auto refused = dyn::fly_trajectory( universe(), from( flat_state, raise ) );
    REQUIRE_FALSE( refused );
    REQUIRE( refused.error().size() == 1 );
    CHECK( refused.error()[0].path == "timeline.raise.thrust.fraction" );
    CHECK( refused.error()[0].message.starts_with( "the orbit lies in the equator's plane" ) );

    // An equatorial orbit never crosses the equator: its node is not found.
    dyn::TimelineEntry flat = arc( "flat" );
    flat.end = until( dyn::ArcEvent{ .event = dyn::ArcEventKind::AscendingNode, .axes = icrf() } );
    const auto lost = dyn::fly_trajectory( universe(), from( flat_state, flat ), { .event_search = day } );
    REQUIRE_FALSE( lost );
    REQUIRE( lost.error().size() == 1 );
    CHECK( lost.error()[0].path == "timeline.flat.end" );
    CHECK( lost.error()[0].message.starts_with( "occurrence 1 of the event not found within 86400 s after " ) );
}

} // namespace
} // namespace lunorbit_unity_id
