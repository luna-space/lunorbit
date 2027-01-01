// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// The averaged design's law in a trajectory (lunorbit/dynamics/costate_law.hpp, the `costates` law of
// trajectory_description.hpp and trajectory_config.hpp, its variables and its flight; spec 0032 increment 4.9 parts
// (a) and (b)): the document and its errors, the variables on the nodes' spheres and with_values, the direction against
// the elements' gradient by central differences, the flight against spec 0030's fly_arcs in the law's axes, with
// partials the same bits.
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <format>
#include <numbers>
#include <optional>
#include <string>
#include <string_view>
#include <variant>
#include <vector>

#include <Eigen/Geometry>
#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/costate_law.hpp"
#include "lunorbit/dynamics/equinoctial.hpp"
#include "lunorbit/dynamics/events.hpp"
#include "lunorbit/dynamics/host/arcs.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/trajectory_config.hpp"
#include "lunorbit/dynamics/host/trajectory_description.hpp"
#include "lunorbit/dynamics/host/trajectory_flight.hpp"
#include "lunorbit/dynamics/host/trajectory_variables.hpp"
#include "lunorbit/dynamics/host/universe.hpp"
#include "lunorbit/dynamics/host/universe_config.hpp"
#include "lunorbit/dynamics/orbit_axes.hpp"
#include "lunorbit/dynamics/steered_flight.hpp"
#include "lunorbit/dynamics/thrust.hpp"
#include "lunorbit/host/config/scalars.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/epoch.hpp"

namespace lunorbit_unity_id
{
namespace
{

namespace dyn = lunorbit::dynamics;
namespace cfg = lunorbit::config;
using Tdb = lunorbit::time_frames::Epoch< lunorbit::time_frames::TimeScale::TDB >;
using lunorbit::Mat3d;
using lunorbit::Vec3d;
using lunorbit::Vec6d;
using Costates = dyn::Costates< double >;
using V = std::vector< std::string >;

constexpr double gm = 398600.4415;

// A universe with the Earth's orientation (the IERS tables, a 2026 EOP of zeros), point-mass dynamics over a week of
// 2026, and the equator fixed at 2026-01-02 (geo) and of date.
[[nodiscard]] std::string universe_text()
{
    return std::format(
        R"(schema_version: 1
kind: universe
name: earth
earth_orientation:
  precession_nutation:
    - {0}/tab5.2a.txt
    - {0}/tab5.2b.txt
    - {0}/tab5.2d.txt
  eop: {1}
bodies:
  - name: Earth
    gm: 398600.4415 km^3/s^2
    radius: 6378.1363 km
spacecraft:
  - name: sat
    thrusters:
      - name: hall
        thrust: 0.2 N
        specific_impulse: 1500 s
dynamics:
  - name: kepler
    center: Earth
    span:
      start: 2026-01-01T00:00:00 TDB
      end: 2026-01-08T00:00:00 TDB
    forces:
      - type: point_mass
        body: Earth
axes:
  - name: geo
    type: equator
    body: Earth
    epoch: 2026-01-02T00:00:00 TDB
  - name: date
    type: equator
    body: Earth
)",
        LUNORBIT_IERS_TABLES_DIR, LUNORBIT_EOP_ZERO_2026_PATH );
}

[[nodiscard]] const dyn::UniverseDescription& universe()
{
    static const dyn::UniverseDescription u = []
    {
        auto r = dyn::read_universe( universe_text(), "earth.yaml" );
        REQUIRE( r );
        auto resolved = dyn::resolve_universe( *r );
        REQUIRE( resolved );
        return *resolved;
    }();
    return u;
}

// Three hours' raise with a costates law of three nodes in the fixed equator's axes, the middle one free, the last
// free by its scale; 80 % of each revolution about the nodes of the same equator.
constexpr std::string_view raise = R"(schema_version: 2
kind: trajectory
name: raise
spacecraft: sat
timeline:
  - name: injection
    type: control
    epoch: 2026-01-03T00:00:00 TDB
    mass: 1000 kg
    orbit:
      type: keplerian
      center: Earth
      frame: geo
      semi_major_axis: 6878 km
      eccentricity: 0.001
      inclination: 53 deg
      node: 10 deg
      argument_of_perigee: 20 deg
      true_anomaly: 0 deg
  - name: raise
    dynamics: kepler
    end: 3 h
    thrust:
      thruster: hall
      law:
        type: costates
        axes: geo
        nodes:
          - 1 0 0 0.2 0
          - ~ 1 -0.1 0.05 0.2 0
          - 1 0.02 0 0.1 0.1 | 0.5
      fraction: 80 %
      axes: geo
)";

[[nodiscard]] std::string replaced( std::string_view text, std::string_view from, std::string_view to )
{
    std::string out{ text };
    const auto at = out.find( from );
    REQUIRE( at != std::string::npos );
    out.replace( at, from.size(), to );
    return out;
}

[[nodiscard]] dyn::TrajectoryDescription read( std::string_view text )
{
    auto t = dyn::read_trajectory( text, universe(), "t.yaml" );
    if ( !t )
    {
        for ( const lunorbit::Error& e : t.error() )
        {
            UNSCOPED_INFO( std::format( "{}: {}", e.path, e.message ) );
        }
    }
    REQUIRE( t );
    return *t;
}

[[nodiscard]] V errors_of( std::string_view text )
{
    const auto t = dyn::read_trajectory( text, universe(), "t.yaml" );
    REQUIRE( !t );
    V out;
    for ( const lunorbit::Error& e : t.error() )
    {
        out.push_back( std::format( "{}: {}: {}", e.source, e.path, e.message ) );
    }
    return out;
}

[[nodiscard]] const dyn::CostatesLaw& law_of( const dyn::TrajectoryDescription& t )
{
    const auto& thrust = t.timeline[1].thrust;
    const auto* law = thrust ? std::get_if< dyn::CostatesLaw >( &thrust->law ) : nullptr;
    REQUIRE( law != nullptr );
    return *law;
}

[[nodiscard]] bool same_bits( const Costates& a, const Costates& b )
{
    for ( int j = 0; j < 5; ++j )
    {
        if ( std::bit_cast< std::uint64_t >( a[j] ) != std::bit_cast< std::uint64_t >( b[j] ) )
        {
            return false;
        }
    }
    return true;
}

} // namespace

TEST_CASE( "The costates law: its document (spec 0032 increment 4.9 (a))", "[trajectory][config][costates]" )
{
    const dyn::TrajectoryDescription t = read( raise );
    const dyn::CostatesLaw& law = law_of( t );
    CHECK( law.axes.name == "geo" );
    REQUIRE( law.nodes.size() == 3 );
    CHECK( same_bits( law.nodes[1].value, Costates{ 1.0, -0.1, 0.05, 0.2, 0.0 } ) );
    CHECK( !law.nodes[0].free );
    CHECK( law.nodes[1].free );
    CHECK( !law.nodes[1].scale );
    CHECK( law.nodes[2].free );
    CHECK( law.nodes[2].scale == 0.5 );

    // Written in its lines and read back to the same bits; the sign only where the rule needs it.
    const std::string written = dyn::write_trajectory( t );
    {
        INFO( written );
        CHECK( written.contains( "          - 1 0 0 0.2 0\n" ) );
        CHECK( written.contains( "          - ~ 1 -0.1 0.05 0.2 0\n" ) );
        CHECK( written.contains( "          - 1 0.02 0 0.1 0.1 | 0.5\n" ) );
        CHECK( dyn::write_trajectory( read( written ) ) == written );
    }

    // `=` fixes a node with a scale; the long form says the same as the line.
    const dyn::TrajectoryDescription fixed =
        read( replaced( raise, "- 1 0.02 0 0.1 0.1 | 0.5", "- = 1 0.02 0 0.1 0.1 | 0.5" ) );
    CHECK( !law_of( fixed ).nodes[2].free );
    const dyn::TrajectoryDescription long_form = read( replaced(
        raise, "          - ~ 1 -0.1 0.05 0.2 0\n",
        "          - costates:\n              - 1\n              - -0.1\n              - 0.05\n              - 0.2\n"
        "              - 0\n            free: true\n" ) );
    CHECK( dyn::write_trajectory( long_form ) == written );

    // The line's errors, the law's rules.
    CHECK(
        errors_of( replaced( raise, "- ~ 1 -0.1 0.05 0.2 0", "- ~ 1 -0.1 0.05 0.2" ) ) ==
        V{ "t.yaml:30:30: timeline.raise.thrust.law.nodes[1]: expected five costates of ( ln p, f, g, h, k ), got "
           "4" } );
    CHECK(
        errors_of( replaced( raise, "- ~ 1 -0.1 0.05 0.2 0", "- 1 -0.1 0.05 0.2 0 in (0, 1)" ) ) ==
        V{ "t.yaml:30:31: timeline.raise.thrust.law.nodes[1]: a costate node has no bounds: a free node moves on its "
           "sphere" } );
    CHECK(
        errors_of( replaced( raise, "| 0.5", "| 0" ) ) ==
        V{ "t.yaml:31:32: timeline.raise.thrust.law.nodes[2]: the scale must be positive, got '0'" } );
    CHECK(
        errors_of( replaced( raise, "| 0.5", "| 0.5 m" ) ) ==
        V{ "t.yaml:31:36: timeline.raise.thrust.law.nodes[2]: unexpected 'm' after the costates" } );
    CHECK(
        errors_of( replaced( raise, "- 1 0 0 0.2 0", "- 0 0 0 0 0" ) ) ==
        V{ "t.yaml:29:13: timeline.raise.thrust.law.nodes[0]: a node's costates give the thrust's direction: finite "
           "and "
           "not all zero" } );
    CHECK(
        errors_of( replaced( raise, "        axes: geo\n        nodes", "        axes: date\n        nodes" ) ) ==
        V{ "t.yaml:27:15: timeline.raise.thrust.law.axes: the axes 'date' are of date; a costates law's are fixed: "
           "icrf, "
           "or axes with an epoch" } );
    CHECK(
        errors_of( replaced( raise, "        axes: geo\n        nodes", "        axes: gel\n        nodes" ) ) ==
        V{ "t.yaml:27:15: timeline.raise.thrust.law.axes: no Axes named 'gel' (defined: icrf, geo, date); did you mean "
           "'geo'?" } );
    const std::string one_node = replaced(
        replaced( raise, "          - ~ 1 -0.1 0.05 0.2 0\n", "" ), "          - 1 0.02 0 0.1 0.1 | 0.5\n", "" );
    CHECK(
        errors_of( one_node ) ==
        V{ "t.yaml:28:9: timeline.raise.thrust.law.nodes: a costates law has two nodes or more "
           "(its first at the arc's start, its last at its end), got 1" } );
    CHECK(
        errors_of( replaced( raise, "    end: 3 h", "    end: apogee" ) ) ==
        V{ "t.yaml:22:10: timeline.raise.end: a costates law's nodes are spread over the arc's propagation: end it at "
           "a duration or an epoch, not an event" } );
}

TEST_CASE(
    "The costates law: its variables on the nodes' spheres (spec 0032 increment 4.9 (a))", "[trajectory][costates]" )
{
    const dyn::TrajectoryDescription t = read( raise );
    const auto variables = dyn::trajectory_variables( universe(), t );
    REQUIRE( variables.size() == 8 );
    for ( std::size_t k = 0; k < 4; ++k )
    {
        CHECK( variables[k].path == std::format( "timeline.raise.thrust.law.nodes[1][{}]", k ) );
        CHECK( variables[k].value == 0.0 );
        CHECK( !variables[k].scale );
        CHECK( variables[4 + k].path == std::format( "timeline.raise.thrust.law.nodes[2][{}]", k ) );
        CHECK( variables[4 + k].scale == 0.5 );
    }
    const auto columns = dyn::trajectory_columns( universe(), t );
    REQUIRE( columns.arcs.front().nodes.size() == 3 );
    CHECK( !columns.arcs.front().nodes[0] );
    CHECK( columns.arcs.front().nodes[1] == 0 );
    CHECK( columns.arcs.front().nodes[2] == 4 );

    // At w = 0 the nodes are the same bits.
    const std::vector< double > zero( 8, 0.0 );
    const auto same = dyn::with_values( universe(), t, zero );
    REQUIRE( same );
    for ( std::size_t i = 0; i < 3; ++i )
    {
        CHECK( same_bits( law_of( same->trajectory ).nodes[i].value, law_of( t ).nodes[i].value ) );
        CHECK( !law_of( same->trajectory ).nodes[i].sphere );
    }

    // At w: the node on its sphere about its direction as written, its size kept, w its stereographic coordinates
    // (w_k = b_k . u / ( 1 + c . u ), c the centre and u the node's direction).
    const std::vector< double > x{ 0.1, -0.2, 0.05, 0.3, 0.0, 0.0, 0.0, -0.4 };
    const auto moved = dyn::with_values( universe(), t, x );
    REQUIRE( moved );
    const Costates before = law_of( t ).nodes[1].value;
    const Costates after = law_of( moved->trajectory ).nodes[1].value;
    CHECK( std::abs( after.norm() - before.norm() ) < 1e-15 );
    const Costates c = before / before.norm();
    const Costates u = after / after.norm();
    const dyn::CostateBasis b = dyn::costate_complement( c );
    for ( int k = 0; k < 4; ++k )
    {
        CHECK( std::abs( b.col( k ).dot( u ) / ( 1.0 + c.dot( u ) ) - x[static_cast< std::size_t >( k )] ) < 1e-15 );
    }
    CHECK( !same_bits( law_of( moved->trajectory ).nodes[2].value, law_of( t ).nodes[2].value ) );

    // The moved trajectory's variables are the coordinates it was moved by, about the node as first written, and give
    // back the same bits; written and read again, its nodes are its values with their variables 0 there.
    const auto again = dyn::trajectory_variables( universe(), moved->trajectory );
    for ( std::size_t k = 0; k < 8; ++k )
    {
        CHECK( again[k].value == x[k] );
    }
    const auto twice = dyn::with_values( universe(), moved->trajectory, x );
    REQUIRE( twice );
    CHECK( same_bits( law_of( twice->trajectory ).nodes[1].value, after ) );
    const dyn::TrajectoryDescription reread = read( dyn::write_trajectory( moved->trajectory ) );
    CHECK( same_bits( law_of( reread ).nodes[1].value, after ) );
    CHECK( dyn::trajectory_variables( universe(), reread )[1].value == 0.0 );
}

TEST_CASE( "The costates law: its direction in fixed axes (spec 0032 increment 4.9 (a))", "[trajectory][costates]" )
{
    // The axes turned about x by 0.4 rad and about z by 1.1 rad; sigma = 0.25 + ( 300 + 200 ) / 1000 = 0.75.
    const Mat3d rows = ( Eigen::AngleAxisd( 1.1, Vec3d::UnitZ() ) * Eigen::AngleAxisd( 0.4, Vec3d::UnitX() ) )
                           .toRotationMatrix()
                           .transpose();
    const Tdb t0 = cfg::Scalar< Tdb >::read( "2026-01-03T00:00:00 TDB" ).value();
    const Costates from{ 1.0, -0.3, 0.1, 0.4, -0.2 };
    const Costates to{ 0.8, 0.2, -0.1, 0.1, 0.3 };
    const dyn::CostateDirection<> d{
        .rows = rows, .mu = gm, .from = from, .to = to, .offset = 0.25, .span = 1000.0, .epoch = t0
    };
    const Vec6d x{ 5200.0, -3100.0, 2700.0, 2.9, 5.4, 3.6 };
    const Tdb t_ref = t0 + lunorbit::time_frames::Duration::nearest( 300.0 ).value();
    const Vec3d u = d( t_ref, 200.0, x );
    CHECK( std::abs( u.norm() - 1.0 ) < 1e-15 );

    // The primer of ( ln p, f, g, h, k ) in the axes: the gradient of lambda . q by the velocity there, by central
    // differences, turned back into ICRF.
    const Costates lambda = from + 0.75 * ( to - from );
    const Vec6d y{ ( Vec6d{} << rows * x.head< 3 >(), rows * x.tail< 3 >() ).finished() };
    const auto weighted = [&]( const Vec6d& z )
    {
        const auto el = dyn::equinoctial( z, gm );
        return lambda[0] * std::log( el.p ) + lambda[1] * el.f + lambda[2] * el.g + lambda[3] * el.h + lambda[4] * el.k;
    };
    Vec3d g;
    for ( int c = 0; c < 3; ++c )
    {
        const double h = 1e-6;
        Vec6d up = y;
        Vec6d down = y;
        up[3 + c] += h;
        down[3 + c] -= h;
        g[c] = ( weighted( up ) - weighted( down ) ) / ( 2.0 * h );
    }
    const Vec3d expected = rows.transpose() * g.normalized();
    INFO( std::format( "u {} {} {}, expected {} {} {}", u[0], u[1], u[2], expected[0], expected[1], expected[2] ) );
    CHECK( ( u - expected ).norm() < 1e-8 );
}

TEST_CASE( "The costates law: its flight against spec 0030's (spec 0032 increment 4.9 (a))", "[trajectory][costates]" )
{
    const dyn::TrajectoryDescription t = read( raise );
    const auto flight = dyn::fly_trajectory( universe(), t, {} );
    if ( !flight )
    {
        for ( const lunorbit::Error& e : flight.error() )
        {
            UNSCOPED_INFO( std::format( "{}: {}", e.path, e.message ) );
        }
    }
    REQUIRE( flight );
    const dyn::FlownArc& arc = flight->arcs.front();

    // Spec 0030's segments in the law's axes, one between two node epochs, the law over the whole arc, the arcs about
    // the nodes of the same equator.
    auto d = dyn::model_description( universe(), "kepler" );
    REQUIRE( d );
    const auto model = dyn::build( std::move( *d ) );
    REQUIRE( model );
    const Tdb t0 = arc.start.epoch;
    const dyn::OrbitAxesView geo{ .source = dyn::PoleSource::Earth,
                                  .earth = model->earth_orientation(),
                                  .fixed = true,
                                  .epoch = cfg::Scalar< Tdb >::read( "2026-01-02T00:00:00 TDB" ).value() };
    const auto rows = dyn::axes_rows( geo, t0, 0.0 );
    REQUIRE( rows );
    const auto native = model->dynamics();
    const dyn::Rotated< decltype( native ) > f{ .f = &native, .q = *rows };
    const double duration = 3.0 * 3600.0;
    const double thrust = 0.2e-3;
    const double half = std::numbers::pi * 0.8 / 2.0;
    std::vector< Costates > nodes;
    for ( const dyn::CostateNode& n : law_of( t ).nodes )
    {
        nodes.push_back( n.value );
    }
    const std::array< Tdb, 3 > epochs{ t0, t0 + lunorbit::time_frames::Duration::nearest( duration / 2.0 ).value(),
                                       t0 + lunorbit::time_frames::Duration::nearest( duration ).value() };
    const dyn::Options options{};
    Vec6d y = ( Vec6d{} << *rows * arc.start.x.head< 3 >(), *rows * arc.start.x.tail< 3 >() ).finished();
    double mass = arc.start.mass;
    double on_time = 0.0;
    std::size_t switches = 0;
    for ( std::size_t i = 0; i < 2; ++i )
    {
        const dyn::ArcSegment s{ .start = epochs[i],
                                 .end = epochs[i + 1],
                                 .x = y,
                                 .mass = mass,
                                 .thrust = thrust,
                                 .flow = thrust / ( dyn::standard_gravity_km_s2 * 1500.0 ),
                                 .mu = gm,
                                 .threshold = std::cos( half ) * std::cos( half ),
                                 .law = { .start = t0, .duration = duration, .values = nodes } };
        const auto end = dyn::fly_arcs_values(
            f, s, {}, dyn::TwoPassOptions{ .state = options },
            dyn::EventSettings{ .tol_t = options.event_tolerance, .cooldown = 10.0 * options.event_tolerance } );
        REQUIRE( end );
        y = end->x;
        mass = end->mass;
        on_time += end->on_time;
        switches += end->switches;
    }
    const Vec6d expected =
        ( Vec6d{} << rows->transpose() * y.head< 3 >(), rows->transpose() * y.tail< 3 >() ).finished();
    INFO(
        std::format(
            "position {:.3e} km, velocity {:.3e} km/s, mass {:.3e} kg, on {} s / {} s, switches {} / {}",
            ( arc.end.x.head< 3 >() - expected.head< 3 >() ).norm(),
            ( arc.end.x.tail< 3 >() - expected.tail< 3 >() ).norm(), arc.end.mass - mass, arc.on_time, on_time,
            arc.switches, switches ) );
    CHECK( arc.end.epoch == epochs[2] );
    CHECK( arc.switches == switches );
    CHECK( ( arc.end.x.head< 3 >() - expected.head< 3 >() ).norm() < 1e-9 );
    CHECK( std::abs( arc.end.mass - mass ) < 1e-12 );
    CHECK( std::abs( arc.on_time - on_time ) < 1e-6 );
    CHECK( arc.end.mass < arc.start.mass - 0.1 ); // it thrusts: 0.12 kg in 2.4 h at 0.2 N and 1500 s

    // With partials (part (b); against central differences in test_trajectory_partials.cpp): the same bits, the end's
    // rows touching the free nodes' columns.
    const auto with = dyn::fly_trajectory( universe(), t, { .partials = true } );
    REQUIRE( with );
    const dyn::FlownArc& again = with->arcs.front();
    CHECK( again.end.x == arc.end.x );
    CHECK( again.end.mass == arc.end.mass );
    std::size_t node_columns = 0;
    for ( const std::size_t c : again.end_partials.columns )
    {
        if ( with->variables[c].path.contains( ".nodes[" ) )
        {
            ++node_columns;
        }
    }
    CHECK( node_columns == 8 );
}

} // namespace lunorbit_unity_id
