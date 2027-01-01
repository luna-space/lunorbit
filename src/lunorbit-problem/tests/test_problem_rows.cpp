// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// A problem's rows (lunorbit/problem/host/problem_rows.hpp; spec 0032 increments 4.3 part (b), 4.4 and 4.5; the lunar
// functions of sections 10 and 11).
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <format>
#include <functional>
#include <limits>
#include <map>
#include <numbers>
#include <optional>
#include <print>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/drag.hpp"
#include "lunorbit/dynamics/elements.hpp"
#include "lunorbit/dynamics/equinoctial.hpp"
#include "lunorbit/dynamics/host/equinoctial_means.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/trajectory_description.hpp"
#include "lunorbit/dynamics/host/trajectory_flight.hpp"
#include "lunorbit/dynamics/host/universe.hpp"
#include "lunorbit/dynamics/host/universe_config.hpp"
#include "lunorbit/dynamics/orbit_axes.hpp"
#include "lunorbit/dynamics/steered_flight.hpp"
#include "lunorbit/host/config/adjustable.hpp"
#include "lunorbit/host/config/scalars.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/problem/host/problem_config.hpp"
#include "lunorbit/problem/host/problem_rows.hpp"
#include "lunorbit/problem/host/scenario_problem.hpp"
#include "lunorbit/problem/host/scenario_solve.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/earth_orientation.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/config.hpp"
#include "lunorbit/time_frames/host/spk_kernels.hpp"
#include "lunorbit/time_frames/station.hpp"

namespace lunorbit_unity_id
{
namespace
{

namespace cfg = lunorbit::config;
namespace dyn = lunorbit::dynamics;
namespace pr = lunorbit::problem;
using Tdb = lunorbit::time_frames::Epoch< lunorbit::time_frames::TimeScale::TDB >;
using lunorbit::Vec6d;

constexpr double deg = std::numbers::pi / 180.0;
constexpr double gm = 398600.4415;

// The Earth (WGS84's ellipsoid) with its orientation for the equator of date (`date`) and ITRF (`itrf`), a J2 dynamics
// and a Kepler one, two stations: Kiruna with a mask of 5 deg, and one with a horizon (spec 0032 section 9.3); the Moon
// and Mars from DE432s (Mars itself not in it, its barycentre is), the dynamics `lunar` about the Earth with the Moon's
// pull and `selene` about the Moon with the Earth's (section 9.4), the axes that turn with the Earth and the Moon
// (section 10.3), the Earth-Moon barycentre (section 10.4).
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
ephemerides:
  - {2}
bodies:
  - name: Earth
    gm: 398600.4415 km^3/s^2
    radius: 6378.1363 km
    j2: 1.0826359e-3
    shape:
      equatorial_radius: 6378.137 km
      flattening: 0.0033528106647474805
  - name: Moon
    gm: 4902.800066 km^3/s^2
  - name: Mars
    gm: 42828.375214 km^3/s^2
  - name: EMB
    naif_id: 3
spacecraft:
  - name: sat
    thrusters:
      - name: hall
        thrust: 1 N
        specific_impulse: 1500 s
axes:
  - name: date
    type: equator
    body: Earth
  - name: itrf
    type: body_fixed
    body: Earth
  - name: earth_moon
    type: rotating
    body: Earth
    secondary: Moon
dynamics:
  - name: j2
    center: Earth
    span:
      start: 2026-01-01T00:00:00 TDB
      end: 2026-01-08T00:00:00 TDB
    forces:
      - type: point_mass
        body: Earth
      - type: zonal_j2
        body: Earth
  - name: kepler
    center: Earth
    span:
      start: 2026-01-01T00:00:00 TDB
      end: 2026-01-08T00:00:00 TDB
    forces:
      - type: point_mass
        body: Earth
  - name: lunar
    center: Earth
    span:
      start: 2026-01-01T00:00:00 TDB
      end: 2026-01-08T00:00:00 TDB
    forces:
      - type: point_mass
        body: Earth
      - type: third_body
        body: Moon
  - name: selene
    center: Moon
    span:
      start: 2026-01-01T00:00:00 TDB
      end: 2026-01-08T00:00:00 TDB
    forces:
      - type: point_mass
        body: Moon
      - type: third_body
        body: Earth
stations:
  - name: kiruna
    body: Earth
    axes: itrf
    latitude: 67.857 deg
    longitude: 20.964 deg
    height: 402 m
    mask: 5 deg
  - name: hills
    body: Earth
    axes: itrf
    latitude: -50 deg
    longitude: -170 deg
    height: 0.1 km
    horizon:
      - azimuth: 0 deg
        elevation: 3 deg
      - azimuth: 120 deg
        elevation: 10 deg
      - azimuth: 250 deg
        elevation: 1 deg
)",
        LUNORBIT_IERS_TABLES_DIR, LUNORBIT_EOP_2026_PATH, LUNORBIT_DE432S_PATH );
}

[[nodiscard]] const dyn::UniverseDescription& universe()
{
    static const dyn::UniverseDescription u = []
    {
        auto r = dyn::read_universe( universe_text(), "earth.yaml" );
        REQUIRE( r );
        auto resolved = dyn::resolve_universe( *r );
        REQUIRE( resolved );
        // A drag in the low orbit (the dynamics `drag`): its mass parameter the flight's, a mean's mass column.
        dyn::UniverseDescription d = resolved.value_or( dyn::UniverseDescription{} );
        d.dynamics.push_back(
            dyn::UniverseDynamics{
                .name = "drag",
                .center = { .name = "Earth" },
                .span = d.dynamics[0].span,
                .forces = { dyn::PointMass{ .body = "Earth" }, dyn::ZonalJ2{ .body = "Earth" },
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

[[nodiscard]] Tdb epoch( std::string_view text )
{
    const auto e = cfg::Scalar< Tdb >::read( text );
    REQUIRE( e );
    return e.value_or( Tdb{} );
}

[[nodiscard]] Tdb moved( const Tdb& t, double seconds )
{
    const auto d = lunorbit::time_frames::Duration::nearest( seconds );
    REQUIRE( d );
    return t + d.value();
}

// Each free value's move by its path (none: 0).
using Moves = std::map< std::string, double >;

[[nodiscard]] double move( const Moves& m, const std::string& path )
{
    const auto at = m.find( path );
    return at == m.end() ? 0.0 : at->second;
}

// A free value at v moved by its path's move.
[[nodiscard]] cfg::Adjustable<> free_at( const Moves& m, const std::string& path, double v )
{
    return cfg::free( v + move( m, path ) );
}

// A state at an epoch in the given axes about the given centre, every value free and moved.
[[nodiscard]] dyn::StateDescription state(
    const Moves& m, const std::string& at, const Tdb& t, double mass, const std::array< double, 6 >& el,
    std::string_view axes, std::string_view center = "Earth" )
{
    const std::string o = at + ".orbit.";
    return dyn::StateDescription{ .epoch = { .value = moved( t, move( m, at + ".epoch" ) ), .free = true },
                                  .mass = free_at( m, at + ".mass", mass ),
                                  .orbit = dyn::KeplerianOrbit{
                                      .center = { .name = std::string{ center } },
                                      .frame = { .name = std::string{ axes } },
                                      .semi_major_axis = free_at( m, o + "semi_major_axis", el[0] ),
                                      .eccentricity = free_at( m, o + "eccentricity", el[1] ),
                                      .inclination = free_at( m, o + "inclination", el[2] ),
                                      .node = free_at( m, o + "node", el[3] ),
                                      .argument_of_perigee = free_at( m, o + "argument_of_perigee", el[4] ),
                                      .true_anomaly = free_at( m, o + "true_anomaly", el[5] ) } };
}

const std::array< double, 6 > start_elements{ 7000.0, 0.02, 53.0 * deg, 30.0 * deg, 40.0 * deg, 10.0 * deg };

// A duration's end, free at v moved by its path's move.
[[nodiscard]] dyn::EndCondition lasting( const Moves& m, const std::string& path, double v )
{
    return dyn::EndCondition{ .duration = free_at( m, path, v ) };
}

// A coast from the control point `injection` in the equator of date for an hour in `dynamics`, then (`burn`) half an
// hour along-track.
[[nodiscard]] dyn::TrajectoryDescription raise( const Moves& m, std::string_view dynamics, bool burn )
{
    dyn::TrajectoryDescription t{ .name = "raise", .spacecraft = { .name = "sat" } };
    t.timeline.push_back(
        dyn::control_point(
            "injection",
            state( m, "timeline.injection", epoch( "2026-01-02T00:00:00 TDB" ), 500.0, start_elements, "date" ) ) );
    t.timeline.push_back(
        dyn::TimelineEntry{ .name = "coast",
                            .dynamics = { .name = std::string{ dynamics } },
                            .end = lasting( m, "timeline.coast.end", 3600.0 ) } );
    if ( burn )
    {
        t.timeline.push_back(
            dyn::TimelineEntry{ .name = "burn",
                                .dynamics = { .name = std::string{ dynamics } },
                                .thrust = dyn::ArcThrust{ .thruster = { .name = "hall" }, .law = dyn::AlongTrackLaw{} },
                                .end = lasting( m, "timeline.burn.end", 1800.0 ) } );
    }
    return t;
}

// Two propagations meeting at the match `meet`: climb forward with thrust from `injection`, drift backward from the
// control point `slot`.
[[nodiscard]] dyn::TrajectoryDescription two_ended( const Moves& m )
{
    dyn::TrajectoryDescription t{ .name = "two-ended", .spacecraft = { .name = "sat" } };
    t.timeline.push_back(
        dyn::control_point(
            "injection",
            state( m, "timeline.injection", epoch( "2026-01-02T00:00:00 TDB" ), 500.0, start_elements, "icrf" ) ) );
    t.timeline.push_back(
        dyn::TimelineEntry{ .name = "climb",
                            .dynamics = { .name = "j2" },
                            .thrust = dyn::ArcThrust{ .thruster = { .name = "hall" }, .law = dyn::AlongTrackLaw{} },
                            .end = lasting( m, "timeline.climb.end", 1800.0 ) } );
    t.timeline.push_back( dyn::match_point( "meet" ) );
    t.timeline.push_back(
        dyn::TimelineEntry{
            .name = "drift", .dynamics = { .name = "j2" }, .end = lasting( m, "timeline.drift.end", 5400.0 ) } );
    t.timeline.push_back(
        dyn::control_point(
            "slot", state(
                        m, "timeline.slot", epoch( "2026-01-02T02:00:00 TDB" ), 499.0,
                        { 7010.0, 0.021, 53.01 * deg, 30.0 * deg, 41.0 * deg, 190.0 * deg }, "icrf" ) ) );
    return t;
}

const dyn::Options tight{ .rtol = 1e-13, .atol = 1e-13 };

[[nodiscard]] dyn::TrajectoryFlight fly(
    const dyn::TrajectoryDescription& t, bool partials, const std::vector< dyn::ArcPlaces >& places = {},
    bool keep = false )
{
    auto f = dyn::fly_trajectory(
        universe(), t, { .options = tight, .keep_solutions = keep, .partials = partials, .places = places } );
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

[[nodiscard]] std::string name_of( pr::PointFunction f )
{
    return cfg::Scalar< pr::PointFunction >::write( f ).scalar;
}

constexpr std::array functions{
    pr::PointFunction::SemiMajorAxis,
    pr::PointFunction::Eccentricity,
    pr::PointFunction::PerigeeRadius,
    pr::PointFunction::ApogeeRadius,
    pr::PointFunction::Inclination,
    pr::PointFunction::Node,
    pr::PointFunction::ArgumentOfPerigee,
    pr::PointFunction::ArgumentOfLatitude,
    pr::PointFunction::TrueAnomaly,
    pr::PointFunction::Radius,
    pr::PointFunction::Speed,
    pr::PointFunction::Mass,
    pr::PointFunction::Epoch,
};

// Every function at a point (an angle's axes `axes`, its body `body`), each equal to `equal`; those with axes again in
// ICRF's.
[[nodiscard]] std::vector< pr::ConstraintDescription > every_function(
    const std::string& arc, pr::ArcEnd end, std::string_view axes, double equal, std::string_view body = "Earth" )
{
    std::vector< pr::ConstraintDescription > out;
    const auto add = [&]( pr::PointFunction f, std::string_view a, std::string name )
    {
        const pr::FunctionTraits ft = pr::traits( f );
        out.push_back(
            pr::ConstraintDescription{
                .name = std::move( name ),
                .function = f,
                .body = ft.body ? std::optional{ cfg::Ref< dyn::UniverseBody >{ std::string{ body } } } : std::nullopt,
                .axes = ft.axes ? std::optional{ cfg::Ref< dyn::UniverseAxes >{ std::string{ a } } } : std::nullopt,
                .equal = equal,
                .at = pr::ArcPoint{ .arc = { arc }, .end = end } } );
    };
    for ( const pr::PointFunction f : functions )
    {
        add( f, axes, name_of( f ) );
        if ( pr::traits( f ).axes )
        {
            add( f, "icrf", name_of( f ) + "_icrf" );
        }
    }
    return out;
}

[[nodiscard]] const pr::ProblemRow& row( const pr::ProblemRows& r, std::string_view name )
{
    const auto at = std::ranges::find( r.rows, name, &pr::ProblemRow::name );
    REQUIRE( at != r.rows.end() );
    return *at;
}

[[nodiscard]] pr::RowsSetup setup_of( const pr::ProblemDescription& p, const dyn::TrajectoryDescription& t )
{
    auto s = pr::rows_setup( p, t, universe() );
    if ( !s )
    {
        for ( const lunorbit::Error& e : s.error() )
        {
            UNSCOPED_INFO( e.path << ": " << e.message );
        }
    }
    REQUIRE( s );
    return std::move( *s );
}

[[nodiscard]] pr::ProblemRows rows_of( const pr::RowsSetup& s, const dyn::TrajectoryFlight& f )
{
    auto r = pr::problem_rows( s, f );
    if ( !r )
    {
        UNSCOPED_INFO( r.error().path << ": " << r.error().message );
    }
    REQUIRE( r );
    return std::move( *r );
}

// The true anomaly after dt on a Kepler orbit from nu0 (Kepler's equation by Newton's method).
[[nodiscard]] double kepler_anomaly( double a, double e, double nu0, double dt )
{
    const double root = std::sqrt( ( 1.0 - e ) / ( 1.0 + e ) );
    const double e0 = 2.0 * std::atan( root * std::tan( nu0 / 2.0 ) );
    const double m = e0 - e * std::sin( e0 ) + std::sqrt( gm / ( a * a * a ) ) * dt;
    double ea = m;
    for ( int i = 0; i < 20; ++i )
    {
        ea -= ( ea - e * std::sin( ea ) - m ) / ( 1.0 - e * std::cos( ea ) );
    }
    return 2.0 * std::atan( std::tan( ea / 2.0 ) / root );
}

TEST_CASE( "Problem rows: each function at a point, by hand (spec 0032 increment 4.3)", "[problem][rows]" )
{
    // A Kepler coast of an hour: the elements in the equator of date stay the start's (the axes move by 3e-8 rad an
    // hour), the true anomaly by Kepler's equation.
    const dyn::TrajectoryDescription t = raise( {}, "kepler", false );
    pr::ProblemDescription p{ .name = "every", .constraints = every_function( "coast", pr::ArcEnd::End, "date", 0.0 ) };
    p.objective = pr::ObjectiveDescription{ .goal = pr::Goal::Maximise,
                                            .function = pr::PointFunction::Mass,
                                            .at = pr::ArcPoint{ .arc = { "coast" }, .end = pr::ArcEnd::End } };
    const pr::RowsSetup s = setup_of( p, t );
    const dyn::TrajectoryFlight flight = fly( t, false );
    const pr::ProblemRows r = rows_of( s, flight );
    REQUIRE( r.rows.size() == 17 );
    CHECK( r.rows.front().name == "constraints.semi_major_axis" );
    CHECK( r.rows.front().columns.empty() ); // a flight without partials

    const auto [a, e, i, node, argp, nu0] = start_elements;
    const double nu = kepler_anomaly( a, e, nu0, 3600.0 );
    const double radius = a * ( 1.0 - e * e ) / ( 1.0 + e * std::cos( nu ) );
    CHECK( std::abs( row( r, "constraints.semi_major_axis" ).value - a ) < 1e-8 );
    CHECK( std::abs( row( r, "constraints.eccentricity" ).value - e ) < 1e-12 );
    CHECK( std::abs( row( r, "constraints.perigee_radius" ).value - a * ( 1.0 - e ) ) < 1e-8 );
    CHECK( std::abs( row( r, "constraints.apogee_radius" ).value - a * ( 1.0 + e ) ) < 1e-8 );
    // The equator of date's pole is the CIP's, which moves 3e-8 rad in the hour; ITRF's z circles it daily by the polar
    // motion (1.9e-6 rad), which moved the inclination by 4.6e-7 rad before spec 0032 revision 27.
    const auto& view = s.constraints[4].point.axes;
    const auto p0 = dyn::axes_pole( view, epoch( "2026-01-02T00:00:00 TDB" ), 0.0 );
    const auto p1 = dyn::axes_pole( view, epoch( "2026-01-02T01:00:00 TDB" ), 0.0 );
    REQUIRE( p0 );
    REQUIRE( p1 );
    CHECK( std::acos( std::min( 1.0, p0.value().dot( p1.value() ) ) ) < 5e-8 );
    CHECK( std::abs( row( r, "constraints.inclination" ).value - i ) < 1e-7 );
    CHECK( std::abs( row( r, "constraints.node" ).value - node ) < 1e-7 );
    CHECK( std::abs( row( r, "constraints.argument_of_perigee" ).value - argp ) < 1e-7 );
    CHECK( std::abs( row( r, "constraints.argument_of_latitude" ).value - ( argp + nu ) ) < 1e-7 );
    CHECK( std::abs( row( r, "constraints.true_anomaly" ).value - nu ) < 1e-10 );
    CHECK( std::abs( row( r, "constraints.radius" ).value - radius ) < 1e-8 );
    CHECK( std::abs( row( r, "constraints.speed" ).value - std::sqrt( gm * ( 2.0 / radius - 1.0 / a ) ) ) < 1e-12 );
    CHECK( row( r, "constraints.mass" ).value == 500.0 );
    CHECK( row( r, "constraints.epoch" ).value == epoch( "2026-01-02T01:00:00 TDB" ).offset().to_seconds() );
    REQUIRE( r.objective );
    CHECK( r.objective.value_or( pr::ObjectiveRow{} ).value == 500.0 );
    CHECK( r.objective.value_or( pr::ObjectiveRow{} ).goal == pr::Goal::Maximise );

    // In ICRF's axes: the elements of the flight's end state (the pole of date 0.14 deg from ICRF's z).
    const Vec6d x = flight.arcs[0].end.x;
    const auto el = dyn::elements( x, gm );
    CHECK( row( r, "constraints.inclination_icrf" ).value == el.i );
    CHECK( row( r, "constraints.node_icrf" ).value == el.raan );
    CHECK( row( r, "constraints.argument_of_perigee_icrf" ).value == std::atan2( el.ey, el.ex ) );
    CHECK( row( r, "constraints.argument_of_latitude_icrf" ).value == el.u );
    CHECK( std::abs( row( r, "constraints.inclination_icrf" ).value - i ) > 1e-3 * deg );

    // The bounds: '=' both; an angle taken across the wrap from the value it equals.
    CHECK( row( r, "constraints.radius" ).lower == 0.0 );
    CHECK( row( r, "constraints.radius" ).upper == 0.0 );
    CHECK( row( r, "constraints.radius" ).tolerance == 1e-3 );
    CHECK( row( r, "constraints.epoch" ).tolerance == 1e-3 );
    pr::ProblemDescription turned = p;
    for ( pr::ConstraintDescription& c : turned.constraints )
    {
        c.equal = 4.0 * std::numbers::pi;
    }
    const pr::ProblemRows w = rows_of( setup_of( turned, t ), flight );
    CHECK( std::abs( row( w, "constraints.node" ).value - ( node + 4.0 * std::numbers::pi ) ) < 1e-7 );
    CHECK( row( w, "constraints.semi_major_axis" ).value == row( r, "constraints.semi_major_axis" ).value );
    pr::ProblemDescription ranged = p;
    ranged.constraints = { pr::ConstraintDescription{ .name = "node",
                                                      .function = pr::PointFunction::Node,
                                                      .body = cfg::Ref< dyn::UniverseBody >{ "Earth" },
                                                      .axes = cfg::Ref< dyn::UniverseAxes >{ "date" },
                                                      .min = 170.0 * deg,
                                                      .max = 400.0 * deg,
                                                      .at = pr::ArcPoint{ .arc = { "coast" } } } };
    const pr::ProblemRow ranged_node = row( rows_of( setup_of( ranged, t ), flight ), "constraints.node" );
    CHECK( std::abs( ranged_node.value - ( node + 2.0 * std::numbers::pi ) ) < 1e-7 ); // from the middle, 285 deg
    CHECK( ranged_node.lower == 170.0 * deg );
    CHECK( ranged_node.upper == 400.0 * deg );
    CHECK( ranged_node.tolerance == 1e-6 );
}

// Each row's partials (the objective's first) by each variable against central differences with the given steps:
// each column's error, as the change it makes, within 1e-6 of the row's largest change plus the flights' noise.
void check_partials(
    const std::function< dyn::TrajectoryDescription( const Moves& ) >& build, const pr::ProblemDescription& p,
    const std::map< std::string, double >& steps )
{
    const dyn::TrajectoryDescription t = build( {} );
    const pr::RowsSetup s = setup_of( p, t );
    const std::vector< dyn::ArcPlaces > places = pr::flight_places( s );
    const pr::ProblemRows nominal = rows_of( s, fly( t, true, places ) );
    const std::size_t n = fly( t, false ).variables.size();
    const auto all = [&]( const pr::ProblemRows& r )
    {
        std::vector< const pr::ProblemRow* > out;
        out.reserve( r.rows.size() );
        for ( const pr::ProblemRow& x : r.rows )
        {
            out.push_back( &x );
        }
        return out;
    };
    const auto values = [&]( const pr::ProblemRows& r )
    {
        std::vector< double > out;
        if ( r.objective )
        {
            out.push_back( r.objective->value );
        }
        for ( const pr::ProblemRow& x : r.rows )
        {
            out.push_back( x.value );
        }
        return out;
    };
    // Dense partials, objective first.
    std::vector< std::vector< double > > an;
    const auto dense = [&]( const std::vector< std::size_t >& c, const std::vector< double >& v )
    {
        std::vector< double > d( n, 0.0 );
        for ( std::size_t k = 0; k < c.size(); ++k )
        {
            d[c[k]] = v[k];
        }
        an.push_back( d );
    };
    if ( nominal.objective )
    {
        dense( nominal.objective->columns, nominal.objective->partials );
    }
    for ( const pr::ProblemRow* x : all( nominal ) )
    {
        dense( x->columns, x->partials );
    }
    const std::vector< double > v0 = values( nominal );
    const dyn::TrajectoryFlight reference = fly( t, true, places );
    std::vector< std::vector< double > > fd( v0.size(), std::vector< double >( n, 0.0 ) );
    std::vector< double > h( n, 0.0 );
    for ( std::size_t j = 0; j < n; ++j )
    {
        const std::string& path = reference.variables[j].path;
        const auto step = steps.find( path );
        INFO( path );
        REQUIRE( step != steps.end() );
        h[j] = step->second;
        const std::vector< double > plus = values( rows_of( s, fly( build( { { path, h[j] } } ), false, places ) ) );
        const std::vector< double > minus = values( rows_of( s, fly( build( { { path, -h[j] } } ), false, places ) ) );
        for ( std::size_t r = 0; r < v0.size(); ++r )
        {
            fd[r][j] = ( plus[r] - minus[r] ) / ( 2.0 * h[j] );
        }
    }
    double worst = 0.0;
    for ( std::size_t r = 0; r < v0.size(); ++r )
    {
        double largest = 0.0;
        for ( std::size_t j = 0; j < n; ++j )
        {
            largest = std::max( largest, std::abs( an[r][j] ) * h[j] );
        }
        const double allowed = 1e-6 * largest + 1e-11 * std::max( 1.0, std::abs( v0[r] ) );
        for ( std::size_t j = 0; j < n; ++j )
        {
            const double error = std::abs( fd[r][j] - an[r][j] ) * h[j];
            INFO(
                std::format(
                    "row {} column {}: {:.6e} against {:.6e}", r, reference.variables[j].path, an[r][j], fd[r][j] ) );
            CHECK( error <= allowed );
            worst = std::max( worst, error / allowed );
        }
    }
    std::println(
        "  rows' partials: the worst error {:.3g} of its allowance ({} rows, {} columns)", worst, v0.size(), n );
}

[[nodiscard]] std::map< std::string, double > raise_steps()
{
    return {
        { "timeline.injection.epoch", 1.0 },
        { "timeline.injection.mass", 0.1 },
        { "timeline.injection.orbit.semi_major_axis", 0.1 },
        { "timeline.injection.orbit.eccentricity", 1e-5 },
        { "timeline.injection.orbit.inclination", 1e-5 },
        { "timeline.injection.orbit.node", 1e-5 },
        { "timeline.injection.orbit.argument_of_perigee", 1e-5 },
        { "timeline.injection.orbit.true_anomaly", 1e-5 },
        { "timeline.coast.end", 0.1 },
        { "timeline.burn.end", 0.1 },
    };
}

TEST_CASE( "Problem rows: the partials against central differences (spec 0032 increment 4.3)", "[problem][rows]" )
{
    // Every function at the burn's end (in the equator of date, and in ICRF's) and at the coast's start; the objective.
    pr::ProblemDescription p{ .name = "every", .constraints = every_function( "burn", pr::ArcEnd::End, "date", 0.0 ) };
    for ( pr::ConstraintDescription c : every_function( "coast", pr::ArcEnd::Start, "date", 0.0 ) )
    {
        c.name += "_start";
        p.constraints.push_back( std::move( c ) );
    }
    p.objective = pr::ObjectiveDescription{ .goal = pr::Goal::Maximise,
                                            .function = pr::PointFunction::Mass,
                                            .at = pr::ArcPoint{ .arc = { "burn" }, .end = pr::ArcEnd::End } };
    check_partials( []( const Moves& m ) { return raise( m, "j2", true ); }, p, raise_steps() );
}

[[nodiscard]] std::map< std::string, double > meeting_steps()
{
    return {
        { "timeline.injection.epoch", 1.0 },
        { "timeline.injection.mass", 1.0 },
        { "timeline.injection.orbit.semi_major_axis", 0.1 },
        { "timeline.injection.orbit.eccentricity", 1e-5 },
        { "timeline.injection.orbit.inclination", 1e-5 },
        { "timeline.injection.orbit.node", 1e-5 },
        { "timeline.injection.orbit.argument_of_perigee", 1e-5 },
        { "timeline.injection.orbit.true_anomaly", 1e-5 },
        { "timeline.climb.end", 1.0 },
        { "timeline.drift.end", 1.0 },
        { "timeline.slot.epoch", 1.0 },
        { "timeline.slot.mass", 1.0 },
        { "timeline.slot.orbit.semi_major_axis", 0.1 },
        { "timeline.slot.orbit.eccentricity", 1e-5 },
        { "timeline.slot.orbit.inclination", 1e-5 },
        { "timeline.slot.orbit.node", 1e-5 },
        { "timeline.slot.orbit.argument_of_perigee", 1e-5 },
        { "timeline.slot.orbit.true_anomaly", 1e-5 },
    };
}

TEST_CASE( "Problem rows: a meeting's rows in both elements (spec 0032 increment 4.3)", "[problem][rows]" )
{
    const dyn::TrajectoryDescription t = two_ended( {} );
    const dyn::TrajectoryFlight flight = fly( t, false );
    REQUIRE( flight.meetings.size() == 1 );
    const dyn::MeetingGap& gap = flight.meetings.front();
    const dyn::FlightEnd& before = flight.arcs[0].end;
    const dyn::FlightEnd& after = flight.arcs[1].start;

    // Cartesian: the flight's gaps, the later side less the earlier.
    const pr::ProblemDescription cartesian{ .name = "c",
                                            .matching = pr::MatchingDescription{ .position = 1e-3, .velocity = 1e-6 } };
    const pr::ProblemRows c = rows_of( setup_of( cartesian, t ), flight );
    REQUIRE( c.rows.size() == 8 );
    CHECK( row( c, "meet.x" ).value == gap.position[0] );
    CHECK( row( c, "meet.vz" ).value == gap.velocity[2] );
    CHECK( row( c, "meet.mass" ).value == gap.mass );
    CHECK( row( c, "meet.epoch" ).value == gap.epoch );
    CHECK( row( c, "meet.y" ).tolerance == 1e-3 );
    CHECK( row( c, "meet.vy" ).tolerance == 1e-6 );
    CHECK( row( c, "meet.mass" ).tolerance == 1e-3 );
    CHECK( row( c, "meet.epoch" ).lower == 0.0 );
    CHECK( row( c, "meet.epoch" ).upper == 0.0 );

    // Equinoctial, by a `matches` entry: p relative to the larger, the rest differences, L across the wrap.
    const pr::ProblemDescription equinoctial{ .name = "e",
                                              .matching = pr::MatchingDescription{ .position = 1e-3, .velocity = 1e-6 },
                                              .matches = { pr::MatchingDescription{
                                                  .at = cfg::Ref< dyn::TimelineEntry >{ "meet" },
                                                  .elements = pr::MatchElements::Equinoctial,
                                                  .tolerance = 1e-7,
                                                  .mass = 0.01 } } };
    const pr::ProblemRows q = rows_of( setup_of( equinoctial, t ), flight );
    REQUIRE( q.rows.size() == 8 );
    const auto ea = dyn::equinoctial( before.x, gm );
    const auto eb = dyn::equinoctial( after.x, gm );
    CHECK( row( q, "meet.p" ).value == ( eb.p - ea.p ) / std::max( ea.p, eb.p ) );
    CHECK( row( q, "meet.f" ).value == eb.f - ea.f );
    CHECK( row( q, "meet.k" ).value == eb.k - ea.k );
    CHECK( std::abs( row( q, "meet.L" ).value - std::remainder( eb.L - ea.L, 2.0 * std::numbers::pi ) ) < 1e-15 );
    CHECK( row( q, "meet.p" ).tolerance == 1e-7 );
    CHECK( row( q, "meet.mass" ).tolerance == 0.01 );
    CHECK( row( q, "meet.epoch" ).tolerance == 1e-3 );

    check_partials( two_ended, cartesian, meeting_steps() );
    check_partials( two_ended, equinoctial, meeting_steps() );
}

// The climb of two_ended flown to the control point `slot` itself: a meeting there, and no arc that starts from it.
[[nodiscard]] dyn::TrajectoryDescription reaching( const Moves& m )
{
    dyn::TrajectoryDescription t = two_ended( m );
    std::erase_if( t.timeline, []( const dyn::TimelineEntry& e ) { return e.name == "meet" || e.name == "drift"; } );
    return t;
}

TEST_CASE( "Problem rows: a control point's state (spec 0032 increment 7.3)", "[problem][rows]" )
{
    const auto same = []( const dyn::TrajectoryDescription& t, const std::string& control, const std::string& arc )
    {
        // Every function at the control point and at the start of the arc that starts there: the same rows to the bit.
        const dyn::TrajectoryFlight flight = fly( t, true );
        const pr::MatchingDescription matching{ .position = 1e-3, .velocity = 1e-6 };
        const pr::ProblemRows at = rows_of(
            setup_of(
                pr::ProblemDescription{ .name = "at",
                                        .constraints = every_function( control, pr::ArcEnd::State, "date", 0.0 ),
                                        .matching = matching },
                t ),
            flight );
        const pr::ProblemRows start = rows_of(
            setup_of(
                pr::ProblemDescription{ .name = "start",
                                        .constraints = every_function( arc, pr::ArcEnd::Start, "date", 0.0 ),
                                        .matching = matching },
                t ),
            flight );
        REQUIRE( at.rows.size() == start.rows.size() );
        for ( std::size_t i = 0; i < at.rows.size(); ++i )
        {
            INFO( at.rows[i].name );
            CHECK( at.rows[i].value == start.rows[i].value );
            CHECK( at.rows[i].columns == start.rows[i].columns );
            CHECK( at.rows[i].partials == start.rows[i].partials );
        }
    };
    same( raise( {}, "j2", true ), "injection", "coast" );
    same( two_ended( {} ), "slot", "drift" ); // flown backward

    // One that a flight reaches: the meeting's later side, as the backward arc's start from the same state gives it.
    const dyn::TrajectoryDescription t = reaching( {} );
    const dyn::TrajectoryFlight flight = fly( t, false );
    REQUIRE( flight.arcs.size() == 1 );
    REQUIRE( flight.meetings.size() == 1 );
    const pr::ProblemDescription p{
        .name = "reached",
        .objective = pr::ObjectiveDescription{ .goal = pr::Goal::Maximise,
                                               .function = pr::PointFunction::Mass,
                                               .at = pr::ArcPoint{ .arc = { "slot" }, .end = pr::ArcEnd::State } },
        .constraints = every_function( "slot", pr::ArcEnd::State, "date", 0.0 ),
        .matching = pr::MatchingDescription{ .position = 1e-3, .velocity = 1e-6 }
    };
    const pr::ProblemRows reached = rows_of( setup_of( p, t ), flight );
    const pr::ProblemRows before = rows_of( setup_of( p, two_ended( {} ) ), fly( two_ended( {} ), false ) );
    for ( const pr::ConstraintDescription& c : p.constraints )
    {
        const std::string name = "constraints." + c.name;
        INFO( name );
        CHECK( row( reached, name ).value == row( before, name ).value );
    }
    CHECK( reached.objective.value_or( pr::ObjectiveRow{} ).value == 499.0 );
    std::map< std::string, double > steps = meeting_steps();
    steps.erase( "timeline.drift.end" );
    check_partials( reaching, p, steps );
}

TEST_CASE( "Problem rows: a change between two points (spec 0032 increment 7.4)", "[problem][rows]" )
{
    // Every function's change over two arcs: each side the same point's row to the bit, the epoch's the flight's time.
    const dyn::TrajectoryDescription t = raise( {}, "j2", true );
    const dyn::TrajectoryFlight flight = fly( t, true );
    const auto values = [&]( const std::string& arc, pr::ArcEnd end )
    {
        return rows_of(
            setup_of(
                pr::ProblemDescription{ .name = "v", .constraints = every_function( arc, end, "date", 0.0 ) }, t ),
            flight );
    };
    pr::ProblemDescription change{ .name = "change",
                                   .constraints = every_function( "burn", pr::ArcEnd::End, "date", 0.0 ) };
    for ( pr::ConstraintDescription& c : change.constraints )
    {
        c.since = pr::ArcPoint{ .arc = { "injection" }, .end = pr::ArcEnd::State };
    }
    const pr::ProblemRows after = values( "burn", pr::ArcEnd::End );
    const pr::ProblemRows before = values( "injection", pr::ArcEnd::State );
    const pr::ProblemRows changed = rows_of( setup_of( change, t ), flight );
    REQUIRE( changed.rows.size() == after.rows.size() );
    for ( std::size_t i = 0; i < changed.rows.size(); ++i )
    {
        const pr::ProblemRow& r = changed.rows[i];
        INFO( r.name );
        const double difference = after.rows[i].value - before.rows[i].value;
        if ( pr::traits( change.constraints[i].function ).wraps )
        {
            CHECK( std::abs( r.value ) <= std::numbers::pi );
            CHECK( std::abs( std::remainder( r.value - difference, 2.0 * std::numbers::pi ) ) < 1e-14 );
        }
        else if ( change.constraints[i].function != pr::PointFunction::Epoch )
        {
            CHECK( r.value == difference );
        }
    }
    CHECK( row( changed, "constraints.epoch" ).value == 5400.0 );

    // An angle's change from the relation's reference: a turn and a half stays one.
    pr::ProblemDescription turns{ .name = "turns", .constraints = { change.constraints[6] } };
    REQUIRE( turns.constraints[0].function == pr::PointFunction::Node );
    turns.constraints[0].equal = 4.0 * std::numbers::pi;
    const double node = row( changed, "constraints.node" ).value;
    CHECK( std::abs( rows_of( setup_of( turns, t ), flight ).rows[0].value - node - 4.0 * std::numbers::pi ) < 1e-14 );

    // The partials with both sides free: along one chain, and from one end of a two-ended trajectory to the other.
    check_partials( []( const Moves& m ) { return raise( m, "j2", true ); }, change, raise_steps() );
    pr::ProblemDescription ends{ .name = "ends",
                                 .constraints = every_function( "slot", pr::ArcEnd::State, "date", 0.0 ),
                                 .matching = pr::MatchingDescription{ .position = 1e-3, .velocity = 1e-6 } };
    for ( pr::ConstraintDescription& c : ends.constraints )
    {
        c.since = pr::ArcPoint{ .arc = { "climb" }, .end = pr::ArcEnd::End };
    }
    std::map< std::string, double > steps = meeting_steps();
    steps["timeline.injection.mass"] = 0.1; // the acceleration's second order in the mass: 3e-10 rad at a kilogram
    check_partials( two_ended, ends, steps );

    // delta_v is a change already.
    const pr::ProblemDescription burn{ .name = "burn",
                                       .constraints = { pr::ConstraintDescription{
                                           .name = "dv",
                                           .function = pr::PointFunction::DeltaV,
                                           .max = 1.0,
                                           .at = pr::ArcPoint{ .arc = { "coast" }, .end = pr::ArcEnd::End },
                                           .since =
                                               pr::ArcPoint{ .arc = { "injection" }, .end = pr::ArcEnd::State } } } };
    const std::vector< lunorbit::Error > errors = pr::check_problem( burn, t, universe() );
    REQUIRE(
        std::ranges::any_of( errors, []( const lunorbit::Error& e ) { return e.path == "constraints.dv.since"; } ) );
}

TEST_CASE( "Problem rows: p's scaling and L across the wrap (spec 0032 increment 4.3)", "[problem][rows]" )
{
    namespace impl = pr::detail::rows_impl;
    const impl::MeetingSetup s{ .name = "m",
                                .matching = { .elements = pr::MatchElements::Equinoctial, .tolerance = 1e-6 },
                                .gm = gm };
    // L on either side of pi: the row the short way round; p the larger's either way.
    const double nu = std::numbers::pi - 0.001 - 70.0 * deg; // L = node + argp + nu
    const dyn::FlightEnd a{ .x = dyn::keplerian_state( 7000.0, 0.01, 0.5, 30.0 * deg, 40.0 * deg, nu, gm ),
                            .mass = 1.0 };
    const dyn::FlightEnd b{ .x = dyn::keplerian_state( 7007.0, 0.01, 0.5, 30.0 * deg, 40.0 * deg, nu + 0.002, gm ),
                            .mass = 1.0 };
    const double pa = 7000.0 * ( 1.0 - 0.01 * 0.01 );
    const double pb = 7007.0 * ( 1.0 - 0.01 * 0.01 );
    for ( const auto& [from, to, sign] : { std::tuple{ &a, &b, 1.0 }, std::tuple{ &b, &a, -1.0 } } )
    {
        const auto v = impl::meeting_values( s, *from, *to );
        REQUIRE( v.size() == 8 );
        CHECK( v[0].component == "p" );
        CHECK( std::abs( v[0].value.v - sign * ( pb - pa ) / pb ) < 1e-14 );
        CHECK( v[5].component == "L" );
        CHECK( std::abs( v[5].value.v - sign * 0.002 ) < 1e-12 );
        // The partials by each side's p continuous where they are equal: 1 / p and -1 / p.
        const auto same = impl::meeting_values( s, *from, *from );
        CHECK( same[0].value.v == 0.0 );
    }
}

// The mean's functions (section 7.4) at a point, each in the equator of date where it has axes.
[[nodiscard]] std::vector< pr::ConstraintDescription > every_mean( const std::string& arc, pr::ArcEnd end )
{
    std::vector< pr::ConstraintDescription > out;
    for ( pr::ConstraintDescription c : every_function( arc, end, "date", 0.0 ) )
    {
        if ( pr::traits( c.function ).mean && !c.name.ends_with( "_icrf" ) )
        {
            c.name = "mean_" + c.name;
            c.mean = true;
            out.push_back( std::move( c ) );
        }
    }
    return out;
}

// The coasting mean ( p, f, g, h, k ) and longitude of a flight's end, computed here as section 7.4 says: the
// dynamics' model alone in the axes fixed at the end's epoch, a fixed step of a 256th of the period.
[[nodiscard]] dyn::EquinoctialMean< lunorbit::time_frames::TimeScale::TDB > mean_by_hand(
    const dyn::FlightEnd& e, std::string_view dynamics, std::string_view axes )
{
    auto d = dyn::model_description( universe(), dynamics, "sat", e.mass );
    REQUIRE( d );
    const auto m = dyn::build( std::move( d.value() ) );
    REQUIRE( m );
    const auto view = dyn::detail::flight_impl::axes_view(
        universe(), cfg::Ref< dyn::UniverseAxes >{ std::string{ axes } }, m.value(),
        dyn::detail::flight_impl::RotatingChains{}, "axes" );
    REQUIRE( view );
    const auto rows = dyn::axes_rows( view.value(), e.epoch, 0.0 );
    REQUIRE( rows );
    const auto base = m.value().dynamics();
    const dyn::Rotated< dyn::ModelDynamics< double > > f{ .f = &base, .q = rows.value() };
    Vec6d y;
    y.head< 3 >() = rows.value() * e.x.head< 3 >();
    y.tail< 3 >() = rows.value() * e.x.tail< 3 >();
    const double step = dyn::keplerian_period( y, gm ) / 256.0;
    const auto mean = dyn::coasting_mean(
        f, e.epoch, y, gm,
        { .integration = { .rtol = 1.0, .atol = 1.0, .h_max = step, .h_initial = step, .max_steps = 10'000'000 } } );
    REQUIRE( mean );
    return mean.value_or( dyn::EquinoctialMean< lunorbit::time_frames::TimeScale::TDB >{} );
}

TEST_CASE( "Problem rows: the mean against coasting_mean (spec 0032 increment 4.4)", "[problem][rows][mean]" )
{
    // At the burn's end of the raise in J2: the mean's functions in the equator of date, a and e in ICRF's axes.
    const dyn::TrajectoryDescription t = raise( {}, "j2", true );
    pr::ProblemDescription p{ .name = "means", .constraints = every_mean( "burn", pr::ArcEnd::End ) };
    p.objective = pr::ObjectiveDescription{ .goal = pr::Goal::Maximise,
                                            .function = pr::PointFunction::SemiMajorAxis,
                                            .body = cfg::Ref< dyn::UniverseBody >{ "Earth" },
                                            .mean = true,
                                            .at = pr::ArcPoint{ .arc = { "burn" }, .end = pr::ArcEnd::End } };
    const pr::RowsSetup s = setup_of( p, t );
    const dyn::TrajectoryFlight flight = fly( t, false );
    const pr::ProblemRows r = rows_of( s, flight );
    REQUIRE( r.rows.size() == 8 );
    const dyn::FlightEnd& end = flight.arcs[1].end;
    const auto date = mean_by_hand( end, "j2", "date" );
    const auto icrf = mean_by_hand( end, "j2", "icrf" );
    // a, e and the radii have no axes: their mean is ICRF's (the equator of date's e is 2e-11 off it here).
    const double fi = icrf.elements[1];
    const double gi = icrf.elements[2];
    const double e = std::sqrt( fi * fi + gi * gi );
    const double a = icrf.elements[0] / ( 1.0 - fi * fi - gi * gi );
    const auto [f, g, h, k] = std::array{ date.elements[1], date.elements[2], date.elements[3], date.elements[4] };
    const double node = std::atan2( k, h );
    const std::map< std::string, double > expected{
        { "constraints.mean_semi_major_axis", a },
        { "constraints.mean_eccentricity", e },
        { "constraints.mean_perigee_radius", a * ( 1.0 - e ) },
        { "constraints.mean_apogee_radius", a * ( 1.0 + e ) },
        { "constraints.mean_inclination", 2.0 * std::atan( std::hypot( h, k ) ) },
        { "constraints.mean_node", node },
        { "constraints.mean_argument_of_perigee", std::atan2( g, f ) - node },
        { "constraints.mean_argument_of_latitude", date.longitude - node },
    };
    for ( const auto& [name, value] : expected )
    {
        INFO( name );
        const double got = row( r, name ).value;
        CHECK(
            std::abs( std::remainder( got - value, 2.0 * std::numbers::pi ) ) <=
            1e-12 * std::max( 1.0, std::abs( value ) ) );
    }
    REQUIRE( r.objective );
    CHECK( std::abs( r.objective.value_or( pr::ObjectiveRow{} ).value - a ) <= 1e-12 * a );
    const double date_a = date.elements[0] / ( 1.0 - f * f - g * g );
    const double date_e = std::sqrt( f * f + g * g );
    std::println(
        "  the means of a and e in the equator of date less ICRF's: {:.1e} km, {:.1e}", date_a - a, date_e - e );
    // Not the osculating: J2's short-period terms, kilometres in a.
    const double osculating = dyn::elements( end.x, gm ).a;
    std::println(
        "  mean a {:.6f} km, osculating {:.6f} km; the mean argument of latitude {:.6f} deg", a, osculating,
        row( r, "constraints.mean_argument_of_latitude" ).value / deg );
    CHECK( std::abs( osculating - a ) > 0.1 );

    // On a Kepler coast the mean is the osculating, its argument of latitude omega + M.
    const dyn::TrajectoryDescription kt = raise( {}, "kepler", false );
    const pr::ProblemDescription kp{ .name = "kepler", .constraints = every_mean( "coast", pr::ArcEnd::End ) };
    const dyn::TrajectoryFlight kf = fly( kt, false );
    const pr::ProblemRows kr = rows_of( setup_of( kp, kt ), kf );
    const pr::ProblemDescription op{ .name = "osculating",
                                     .constraints = every_function( "coast", pr::ArcEnd::End, "date", 0.0 ) };
    const pr::ProblemRows osc = rows_of( setup_of( op, kt ), kf );
    for ( const pr::PointFunction fn :
          { pr::PointFunction::SemiMajorAxis, pr::PointFunction::Eccentricity, pr::PointFunction::PerigeeRadius,
            pr::PointFunction::ApogeeRadius, pr::PointFunction::Inclination, pr::PointFunction::Node,
            pr::PointFunction::ArgumentOfPerigee } )
    {
        const std::string name = name_of( fn );
        INFO( name );
        const double mean = row( kr, "constraints.mean_" + name ).value;
        const double osc_value = row( osc, "constraints." + name ).value;
        CHECK(
            std::abs( std::remainder( mean - osc_value, 2.0 * std::numbers::pi ) ) <=
            1e-9 * std::max( 1.0, std::abs( osc_value ) ) );
    }
    const double argp = row( osc, "constraints.argument_of_perigee" ).value;
    const double nu = row( osc, "constraints.true_anomaly" ).value;
    const double ecc = row( osc, "constraints.eccentricity" ).value;
    const double big_e = std::atan2( std::sqrt( 1.0 - ecc * ecc ) * std::sin( nu ), ecc + std::cos( nu ) );
    const double omega_m = argp + big_e - ecc * std::sin( big_e );
    const double mean_u = row( kr, "constraints.mean_argument_of_latitude" ).value;
    std::println(
        "  Kepler: the mean argument of latitude {:.9f} deg, omega + M {:.9f} deg, omega + nu {:.9f} deg", mean_u / deg,
        omega_m / deg, ( argp + nu ) / deg );
    CHECK( std::abs( std::remainder( mean_u - omega_m, 2.0 * std::numbers::pi ) ) < 1e-9 );
}

TEST_CASE(
    "Problem rows: the mean's partials against central differences (spec 0032 increment 4.4)", "[problem][rows][mean]" )
{
    // The mean's functions at the burn's end and a at the coast's start in J2, the objective a mean too.
    pr::ProblemDescription p{ .name = "means", .constraints = every_mean( "burn", pr::ArcEnd::End ) };
    for ( pr::ConstraintDescription c : every_mean( "coast", pr::ArcEnd::Start ) )
    {
        if ( c.function == pr::PointFunction::SemiMajorAxis || c.function == pr::PointFunction::ArgumentOfLatitude )
        {
            c.name += "_start";
            p.constraints.push_back( std::move( c ) );
        }
    }
    p.objective = pr::ObjectiveDescription{ .goal = pr::Goal::Maximise,
                                            .function = pr::PointFunction::SemiMajorAxis,
                                            .body = cfg::Ref< dyn::UniverseBody >{ "Earth" },
                                            .mean = true,
                                            .at = pr::ArcPoint{ .arc = { "burn" }, .end = pr::ArcEnd::End } };
    check_partials( []( const Moves& m ) { return raise( m, "j2", true ); }, p, raise_steps() );
    // With a drag on the falling mass: the mean's mass column.
    const pr::ProblemDescription drag{ .name = "drag",
                                       .constraints = { every_mean( "burn", pr::ArcEnd::End )[0],
                                                        every_mean( "burn", pr::ArcEnd::End )[1] } };
    check_partials( []( const Moves& m ) { return raise( m, "drag", true ); }, drag, raise_steps() );
}

TEST_CASE( "Problem rows: the mean's errors (spec 0032 increment 4.4)", "[problem][rows][mean]" )
{
    // A point within a revolution of the dynamics' span's start: the mean's flight leaves it, located.
    const dyn::TrajectoryDescription t = raise( { { "timeline.injection.epoch", -86400.0 + 1800.0 } }, "j2", false );
    const pr::ProblemDescription p{ .name = "early", .constraints = { every_mean( "coast", pr::ArcEnd::Start )[0] } };
    const auto r = pr::problem_rows( setup_of( p, t ), fly( t, false ) );
    REQUIRE_FALSE( r );
    CHECK( r.error().path == "constraints.mean_semi_major_axis.mean" );
    CHECK( r.error().message.starts_with( "the mean: " ) );
    std::println( "  {}: {}", r.error().path, r.error().message );
}

TEST_CASE( "Problem rows: what waits for a use, and errors (spec 0032 increments 4.3 and 4.5)", "[problem][rows]" )
{
    const dyn::TrajectoryDescription t = raise( {}, "kepler", false );
    pr::ProblemDescription p{ .name = "later",
                              .constraints = {
                                  pr::ConstraintDescription{ .name = "a",
                                                             .function = pr::PointFunction::SemiMajorAxis,
                                                             .body = cfg::Ref< dyn::UniverseBody >{ "Earth" },
                                                             .equal = 7000.0,
                                                             .at = pr::ArcPoint{ .arc = { "coast" } } },
                                  pr::ConstraintDescription{ .name = "floor",
                                                             .function = pr::PointFunction::PerigeeRadius,
                                                             .body = cfg::Ref< dyn::UniverseBody >{ "Earth" },
                                                             .mean = true,
                                                             .min = 6800.0,
                                                             .over = cfg::Ref< dyn::TimelineEntry >{ "coast" } } } };
    const auto s = pr::rows_setup( p, t, universe() );
    REQUIRE_FALSE( s );
    std::vector< std::string > errors;
    for ( const lunorbit::Error& e : s.error() )
    {
        errors.push_back( std::format( "{}: {}", e.path, e.message ) );
    }
    CHECK(
        errors ==
        std::vector< std::string >{
            "constraints.floor.mean: a mean over an arc comes with a use: state it at the arc's ends (spec 0032 "
            "section 7.6)" } );

    // The checks come first.
    p.constraints[0].body = std::nullopt;
    const auto checked = pr::rows_setup( p, t, universe() );
    REQUIRE_FALSE( checked );
    CHECK( checked.error().front().message == "the function is of an orbit about a body: write it as BODY.FUNCTION" );

    // A flight of another trajectory.
    const pr::ProblemDescription at_burn{
        .name = "b",
        .constraints = { pr::ConstraintDescription{
            .name = "m", .function = pr::PointFunction::Mass, .min = 1.0, .at = pr::ArcPoint{ .arc = { "burn" } } } }
    };
    const dyn::TrajectoryDescription longer = raise( {}, "kepler", true );
    const pr::RowsSetup burn_setup = setup_of( at_burn, longer );
    const auto other = pr::problem_rows( burn_setup, fly( t, false ) );
    REQUIRE_FALSE( other );
    CHECK( other.error().path == "constraints.m" );
}

// A constraint over an arc (section 7.6), within [ min, max ], at `places` per revolution (none: 8).
[[nodiscard]] pr::ConstraintDescription over(
    std::string name, pr::PointFunction f, const std::string& arc, std::optional< double > min,
    std::optional< double > max, std::optional< double > places, std::optional< std::string > axes = std::nullopt )
{
    return pr::ConstraintDescription{
        .name = std::move( name ),
        .function = f,
        .body = cfg::Ref< dyn::UniverseBody >{ "Earth" },
        .axes = axes ? std::optional{ cfg::Ref< dyn::UniverseAxes >{ *axes } } : std::nullopt,
        .min = min,
        .max = max,
        .over = cfg::Ref< dyn::TimelineEntry >{ arc },
        .places = places,
    };
}

// The elements of a state in the named axes at its epoch.
[[nodiscard]] lunorbit::dynamics::Elements< double > elements_in(
    const dyn::OrbitAxesView& axes, const dyn::FlightEnd& at )
{
    const auto rows = dyn::axes_rows( axes, at.epoch, 0.0 );
    REQUIRE( rows );
    const lunorbit::Mat3d r = rows.value();
    Vec6d local;
    local.head< 3 >() = r * at.x.head< 3 >();
    local.tail< 3 >() = r * at.x.tail< 3 >();
    return dyn::elements( local, gm );
}

TEST_CASE( "Problem rows: over an arc, at its places (spec 0032 increment 4.5)", "[problem][rows][places]" )
{
    // The coast of an hour is 0.62 revolutions of its 7000 km orbit, the burn of half an hour 0.31: at 8 places a
    // revolution 6 and 4 places, at 2 a revolution 3 on the coast, at 4 a revolution 4.
    const dyn::TrajectoryDescription t = raise( {}, "j2", true );
    const double node = start_elements[3] + 2.0 * std::numbers::pi;
    pr::ProblemDescription p{
        .name = "over",
        .constraints = { over( "floor", pr::PointFunction::PerigeeRadius, "burn", 6000.0, std::nullopt, std::nullopt ),
                         over( "band", pr::PointFunction::Radius, "coast", 6000.0, 8000.0, 2.0 ),
                         over( "node", pr::PointFunction::Node, "coast", node - deg, node + deg, 4.0, "date" ) }
    };
    for ( const pr::ArcEnd end : { pr::ArcEnd::Start, pr::ArcEnd::End } )
    {
        p.constraints.push_back(
            pr::ConstraintDescription{ .name = end == pr::ArcEnd::Start ? "first" : "last",
                                       .function = pr::PointFunction::Radius,
                                       .body = cfg::Ref< dyn::UniverseBody >{ "Earth" },
                                       .equal = 0.0,
                                       .at = pr::ArcPoint{ .arc = { "coast" }, .end = end } } );
    }
    const pr::RowsSetup s = setup_of( p, t );
    using V = std::vector< double >;
    CHECK( s.constraints[0].shares == V{ 0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0 } );
    CHECK( s.constraints[1].shares == V{ 0.0, 0.5, 1.0 } );
    CHECK( s.constraints[2].shares == V{ 0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0 } );
    CHECK( s.constraints[3].shares.empty() );

    // The flight's places: each arc's shares from every constraint over it, once each.
    const std::vector< dyn::ArcPlaces > places = pr::flight_places( s );
    REQUIRE( places.size() == 2 );
    CHECK( places[0].arc == "burn" );
    CHECK( places[0].shares == V{ 0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0 } );
    CHECK( places[1].arc == "coast" );
    CHECK( places[1].shares == V{ 0.0, 1.0 / 3.0, 0.5, 2.0 / 3.0, 1.0 } );

    const dyn::TrajectoryFlight flight = fly( t, false, places );
    const pr::ProblemRows r = rows_of( s, flight );
    REQUIRE( r.rows.size() == 4 + 3 + 4 + 2 );
    const dyn::FlownArc& coast = flight.arcs[0];
    const dyn::FlownArc& burn = flight.arcs[1];
    REQUIRE( coast.places.size() == 5 );
    REQUIRE( burn.places.size() == 4 );
    CHECK( std::abs( ( coast.places[1].epoch - coast.start.epoch ).to_seconds() - 1200.0 ) < 1e-6 );
    CHECK( std::abs( ( burn.places[2].epoch - burn.start.epoch ).to_seconds() - 1200.0 ) < 1e-6 );

    // Each row the function at its place's state, by hand.
    for ( std::size_t k = 0; k < 4; ++k )
    {
        const pr::ProblemRow& floor = row( r, std::format( "constraints.floor[{}]", k ) );
        const auto el = dyn::elements( burn.places[k].x, gm );
        const double e = std::hypot( el.ex, el.ey );
        CHECK( std::abs( floor.value - el.a * ( 1.0 - e ) ) < 1e-9 );
        CHECK( floor.lower == 6000.0 );
        CHECK( floor.upper == std::numeric_limits< double >::infinity() );
        CHECK( floor.tolerance == 1e-3 );
        const pr::ProblemRow& n = row( r, std::format( "constraints.node[{}]", k ) );
        const std::size_t at = k < 2 ? k : k + 1; // the coast's places: 0, 1/3, 1/2, 2/3, 1
        const auto local = elements_in( s.constraints[2].point.axes, coast.places[at] );
        CHECK( std::abs( n.value - ( local.raan + 2.0 * std::numbers::pi ) ) < 1e-12 ); // across the wrap
        CHECK( std::abs( n.value - node ) < 5e-3 ); // J2's regression in the hour, 3e-3 rad
    }
    for ( std::size_t k = 0; k < 3; ++k )
    {
        const pr::ProblemRow& band = row( r, std::format( "constraints.band[{}]", k ) );
        CHECK( std::abs( band.value - coast.places[2 * k].x.head< 3 >().norm() ) < 1e-9 );
        CHECK( band.upper == 8000.0 );
    }
    // The shares 0 and 1 are the arc's ends.
    CHECK( row( r, "constraints.band[0]" ).value == row( r, "constraints.first" ).value );
    CHECK( row( r, "constraints.band[2]" ).value == row( r, "constraints.last" ).value );
    CHECK( row( r, "constraints.floor[0]" ).value != row( r, "constraints.floor[3]" ).value ); // the burn raises it
    std::println(
        "  the perigee radius over the burn: {:.3f} to {:.3f} km", row( r, "constraints.floor[0]" ).value,
        row( r, "constraints.floor[3]" ).value );
}

TEST_CASE(
    "Problem rows: the places' partials against central differences (spec 0032 increment 4.5)",
    "[problem][rows][places]" )
{
    const double node = start_elements[3];
    const pr::ProblemDescription p{
        .name = "over",
        .constraints = { over( "floor", pr::PointFunction::PerigeeRadius, "burn", 6000.0, std::nullopt, std::nullopt ),
                         over( "band", pr::PointFunction::Radius, "coast", 6000.0, 8000.0, 4.0 ),
                         over( "node", pr::PointFunction::Node, "coast", node - deg, node + deg, 2.0, "date" ),
                         over( "slope", pr::PointFunction::Inclination, "burn", 0.0, deg, 2.0, "date" ) }
    };
    check_partials( []( const Moves& m ) { return raise( m, "j2", true ); }, p, raise_steps() );
}

// A Kepler coast of 0.9 revolutions from the apogee of an orbit of 7000 km and e 0.1: its perigee, 6300 km, at the
// share 5 / 9 of its time.
[[nodiscard]] dyn::TrajectoryDescription eccentric_coast()
{
    const double period = 2.0 * std::numbers::pi * std::sqrt( 7000.0 * 7000.0 * 7000.0 / gm );
    dyn::TrajectoryDescription t{ .name = "eccentric", .spacecraft = { .name = "sat" } };
    t.timeline.push_back(
        dyn::control_point(
            "injection", state(
                             {}, "timeline.injection", epoch( "2026-01-02T00:00:00 TDB" ), 500.0,
                             { 7000.0, 0.1, 53.0 * deg, 30.0 * deg, 40.0 * deg, 180.0 * deg }, "icrf" ) ) );
    t.timeline.push_back(
        dyn::TimelineEntry{ .name = "coast",
                            .dynamics = { .name = "kepler" },
                            .end = lasting( {}, "timeline.coast.end", 0.9 * period ) } );
    return t;
}

TEST_CASE(
    "Problem rows: a round adds a place where the flight dips between them (spec 0032 increment 4.5)",
    "[problem][rows][places]" )
{
    const double period = 2.0 * std::numbers::pi * std::sqrt( 7000.0 * 7000.0 * 7000.0 / gm );
    const dyn::TrajectoryDescription t = eccentric_coast();
    // At one place a revolution its two ends, both near the apogee: met there, the perigee between them below the
    // floor.
    const pr::ProblemDescription p{
        .name = "floor",
        .constraints = { over( "floor", pr::PointFunction::Radius, "coast", 6500.0, std::nullopt, 1.0 ),
                         over( "low", pr::PointFunction::Radius, "coast", 6200.0, std::nullopt, 1.0 ) }
    };
    const pr::RowsSetup s = setup_of( p, t );
    CHECK( s.constraints[0].shares == std::vector< double >{ 0.0, 1.0 } );
    const dyn::TrajectoryFlight flight = fly( t, false, pr::flight_places( s ), true );
    const pr::ProblemRows r = rows_of( s, flight );
    REQUIRE( r.rows.size() == 4 );
    CHECK( r.rows[0].value > 7600.0 );
    CHECK( r.rows[1].value > 7500.0 );

    const auto e = pr::place_excursions( s, flight );
    REQUIRE( e );
    const pr::PlaceExcursions& found = *e;
    REQUIRE( found.proposed.size() == 1 );
    const pr::PlaceExcursion& dip = found.proposed.front();
    CHECK( dip.constraint == 0 );
    CHECK( dip.name == "constraints.floor" );
    // The sample nearest the perigee, 9 / 16, refined to the perigee itself at 5 / 9 (to a millisecond of the arc).
    CHECK( std::abs( dip.share - 5.0 / 9.0 ) < 1e-6 );
    CHECK( std::abs( dip.value - 6300.0 ) < 1e-9 );
    const double nu = kepler_anomaly( 7000.0, 0.1, std::numbers::pi, dip.share * 0.9 * period );
    const double radius = 7000.0 * ( 1.0 - 0.01 ) / ( 1.0 + 0.1 * std::cos( nu ) );
    CHECK( std::abs( dip.value - radius ) < 1e-7 ); // the stored steps' dense output
    CHECK( std::abs( dip.excess - ( 6500.0 - radius ) / 1e-3 ) < 1e-3 );
    REQUIRE( found.largest );
    CHECK( found.largest.value_or( pr::PlaceExcursion{} ).share == dip.share );
    std::println(
        "  the dip between the places: {:.6f} km at the share {}, {:.0f} tolerances", dip.value, dip.share,
        dip.excess );

    // The round: a place there, a row more, which sees the dip.
    const pr::RowsSetup refined = pr::refine_places( s, found );
    CHECK( refined.constraints[0].shares == std::vector< double >{ 0.0, dip.share, 1.0 } );
    CHECK( refined.constraints[1].shares == std::vector< double >{ 0.0, 1.0 } );
    const dyn::TrajectoryFlight again = fly( t, false, pr::flight_places( refined ), true );
    const pr::ProblemRows more = rows_of( refined, again );
    REQUIRE( more.rows.size() == 5 );
    CHECK( more.rows[1].name == "constraints.floor[1]" );
    CHECK( std::abs( more.rows[1].value - radius ) < 1e-7 );
    CHECK( more.rows[1].value < more.rows[1].lower ); // violated: the solve's to fix
    CHECK( more.rows[0].value == r.rows[0].value );
    CHECK( more.rows[2].value == r.rows[1].value );

    // A floor below the perigee: nothing proposed, its largest excess inside the range.
    const pr::ProblemDescription low{ .name = "low", .constraints = { p.constraints[1] } };
    const pr::RowsSetup ls = setup_of( low, t );
    const auto inside = pr::place_excursions( ls, fly( t, false, pr::flight_places( ls ), true ) );
    REQUIRE( inside );
    CHECK( inside->proposed.empty() );
    REQUIRE( inside->largest );
    CHECK( inside->largest.value_or( pr::PlaceExcursion{} ).excess < -9e4 ); // 100 km and more inside
}

TEST_CASE( "Problem rows: the places' errors (spec 0032 increment 4.5)", "[problem][rows][places]" )
{
    const dyn::TrajectoryDescription t = eccentric_coast();
    const pr::ProblemDescription p{ .name = "floor",
                                    .constraints = { over(
                                        "floor", pr::PointFunction::Radius, "coast", 6500.0, std::nullopt, 1.0 ) } };
    const pr::RowsSetup s = setup_of( p, t );
    // A flight without the setup's places, a flight without its stored steps.
    const auto r = pr::problem_rows( s, fly( t, false ) );
    REQUIRE_FALSE( r );
    CHECK( r.error().path == "constraints.floor" );
    CHECK( r.error().message == "the flight has 0 places on coast, the setup 2: fly it with flight_places( setup )" );
    const auto e = pr::place_excursions( s, fly( t, false, pr::flight_places( s ) ) );
    REQUIRE_FALSE( e );
    CHECK(
        e.error().message == "the flight's stored steps of the arc: a flight of the trajectory with keep_solutions" );

    // The checks: the mass over an arc, places at a point, too few places.
    pr::ProblemDescription bad = p;
    bad.constraints.push_back(
        pr::ConstraintDescription{ .name = "m",
                                   .function = pr::PointFunction::Mass,
                                   .min = 1.0,
                                   .over = cfg::Ref< dyn::TimelineEntry >{ "coast" } } );
    bad.constraints.push_back(
        pr::ConstraintDescription{ .name = "r",
                                   .function = pr::PointFunction::Radius,
                                   .body = cfg::Ref< dyn::UniverseBody >{ "Earth" },
                                   .min = 1.0,
                                   .at = pr::ArcPoint{ .arc = { "coast" } },
                                   .places = 4.0 } );
    bad.constraints[0].places = 0.5;
    const auto checked = pr::rows_setup( bad, t, universe() );
    REQUIRE_FALSE( checked );
    std::vector< std::string > errors;
    for ( const lunorbit::Error& x : checked.error() )
    {
        errors.push_back( std::format( "{}: {}", x.path, x.message ) );
    }
    CHECK(
        errors == std::vector< std::string >{
                      "constraints.floor.places: the places per revolution are at least 1",
                      "constraints.m.over: the mass and the epoch are monotonic along an arc: state them at its ends",
                      "constraints.r.places: places are an arc's: a constraint over an arc has them" } );
}

// The place over the Earth (section 9.2) at a point, in `axes`: its longitude, latitude and height, each equal to 0.
[[nodiscard]] std::vector< pr::ConstraintDescription > the_place(
    const std::string& arc, pr::ArcEnd end, std::string_view axes = "itrf" )
{
    std::vector< pr::ConstraintDescription > out;
    for ( const pr::PointFunction f :
          { pr::PointFunction::Longitude, pr::PointFunction::Latitude, pr::PointFunction::Height } )
    {
        out.push_back(
            pr::ConstraintDescription{ .name = name_of( f ),
                                       .function = f,
                                       .body = cfg::Ref< dyn::UniverseBody >{ "Earth" },
                                       .axes = cfg::Ref< dyn::UniverseAxes >{ std::string{ axes } },
                                       .equal = 0.0,
                                       .at = pr::ArcPoint{ .arc = { arc }, .end = end } } );
    }
    return out;
}

// A point's position in the axes of the setup's constraint `k` [km].
[[nodiscard]] lunorbit::Vec3d position_in( const pr::RowsSetup& s, std::size_t k, const dyn::FlightEnd& at )
{
    const auto rows = dyn::axes_rows( s.constraints[k].point.axes, at.epoch, 0.0 );
    REQUIRE( rows );
    return rows.value() * at.x.head< 3 >();
}

TEST_CASE( "Problem rows: the place over a body (spec 0032 increment 6.2)", "[problem][rows][place]" )
{
    // At the coast's end of the Kepler raise: the place of the end state in ITRF gives the position back by spec 0022
    // (1), whose oracle is ERFA's gd2gc on WGS84 (the universe's Earth's shape here).
    const dyn::TrajectoryDescription t = raise( {}, "kepler", false );
    const pr::ProblemDescription p{ .name = "place", .constraints = the_place( "coast", pr::ArcEnd::End ) };
    const pr::RowsSetup s = setup_of( p, t );
    const dyn::TrajectoryFlight flight = fly( t, false );
    const pr::ProblemRows r = rows_of( s, flight );
    REQUIRE( r.rows.size() == 3 );
    const double longitude = row( r, "constraints.longitude" ).value;
    const double latitude = row( r, "constraints.latitude" ).value;
    const double height = row( r, "constraints.height" ).value;
    const lunorbit::Vec3d fixed = position_in( s, 0, flight.arcs[0].end );
    const lunorbit::Vec3d back = lunorbit::time_frames::station_position(
        lunorbit::time_frames::Geodetic< double >{ .latitude = latitude, .longitude = longitude, .height = height } );
    CHECK( ( back - fixed ).norm() < 1e-9 );
    CHECK( std::abs( longitude ) <= std::numbers::pi ); // taken across the wrap from the value it equals, 0
    // The geodetic latitude lies poleward of the geocentric one, by at most 0.2 deg.
    const double geocentric = std::asin( fixed[2] / fixed.norm() );
    CHECK( ( latitude - geocentric ) * fixed[2] > 0.0 );
    CHECK( std::abs( latitude - geocentric ) < 0.2 * deg );
    std::println(
        "  the place: {:.6f} deg east, {:.6f} deg (geocentric {:.6f}), {:.6f} km; given back to {:.1e} km",
        longitude / deg, latitude / deg, geocentric / deg, height, ( back - fixed ).norm() );
    CHECK( row( r, "constraints.longitude" ).tolerance == 1e-6 );
    CHECK( row( r, "constraints.latitude" ).tolerance == 1e-6 );
    CHECK( row( r, "constraints.height" ).tolerance == 1e-3 );
    pr::ProblemDescription turned = p;
    turned.constraints[0].equal = 2.0 * std::numbers::pi;
    const pr::ProblemRows w = rows_of( setup_of( turned, t ), flight );
    CHECK( std::abs( row( w, "constraints.longitude" ).value - ( longitude + 2.0 * std::numbers::pi ) ) < 1e-12 );

    // The ground track's node: a coast until the ascending node in ITRF ends on the equator, its longitude the node's,
    // ITRF's elements' (spec 0032 increment 6.1).
    dyn::TrajectoryDescription to_node = t;
    to_node.timeline[1].end =
        dyn::EndCondition{ .event = dyn::ArcEvent{ .event = dyn::ArcEventKind::AscendingNode,
                                                   .axes = cfg::Ref< dyn::UniverseAxes >{ "itrf" } } };
    const pr::RowsSetup ns = setup_of( p, to_node );
    const dyn::TrajectoryFlight nf = fly( to_node, false );
    const pr::ProblemRows nr = rows_of( ns, nf );
    const double node_longitude = row( nr, "constraints.longitude" ).value;
    const double node = elements_in( ns.constraints[0].point.axes, nf.arcs[0].end ).raan;
    CHECK( std::abs( row( nr, "constraints.latitude" ).value ) < 1e-9 );
    CHECK( std::abs( std::remainder( node_longitude - node, 2.0 * std::numbers::pi ) ) < 1e-9 );
    std::println(
        "  the ascending node in ITRF: {:.6f} deg east, latitude {:.1e} rad, after {:.1f} s", node_longitude / deg,
        row( nr, "constraints.latitude" ).value, ( nf.arcs[0].end.epoch - nf.arcs[0].start.epoch ).to_seconds() );
}

TEST_CASE(
    "Problem rows: the place's partials against central differences (spec 0032 increment 6.2)",
    "[problem][rows][place]" )
{
    // At the burn's end and the coast's start: the epoch's column carries the Earth's turn.
    pr::ProblemDescription p{ .name = "place", .constraints = the_place( "burn", pr::ArcEnd::End ) };
    for ( pr::ConstraintDescription c : the_place( "coast", pr::ArcEnd::Start ) )
    {
        c.name += "_start";
        p.constraints.push_back( std::move( c ) );
    }
    check_partials( []( const Moves& m ) { return raise( m, "j2", true ); }, p, raise_steps() );
}

TEST_CASE( "Problem rows: the height over an arc (spec 0032 increment 6.2)", "[problem][rows][place]" )
{
    // The height over the coast at 4 places a revolution (0.62 revolutions: 4 places), each by hand.
    const dyn::TrajectoryDescription t = raise( {}, "j2", false );
    const pr::ProblemDescription p{
        .name = "over",
        .constraints = { over( "floor", pr::PointFunction::Height, "coast", 300.0, std::nullopt, 4.0, "itrf" ) }
    };
    const pr::RowsSetup s = setup_of( p, t );
    const std::vector< dyn::ArcPlaces > places = pr::flight_places( s );
    const dyn::TrajectoryFlight flight = fly( t, false, places );
    const pr::ProblemRows r = rows_of( s, flight );
    const dyn::FlownArc& coast = flight.arcs[0];
    REQUIRE( r.rows.size() == coast.places.size() );
    REQUIRE( coast.places.size() == 4 );
    const dyn::Ellipsoid wgs84{ .equatorial_radius = 6378.137, .flattening = 0.0033528106647474805 };
    for ( std::size_t k = 0; k < coast.places.size(); ++k )
    {
        const pr::ProblemRow& floor = row( r, std::format( "constraints.floor[{}]", k ) );
        const lunorbit::Vec3d at = position_in( s, 0, coast.places[k] );
        CHECK( std::abs( floor.value - dyn::geodetic_point( at, wgs84 ).height ) < 1e-12 );
        CHECK( floor.lower == 300.0 );
        CHECK( floor.upper == std::numeric_limits< double >::infinity() );
        std::println( "  the height at place {}: {:.3f} km", k, floor.value );
    }
}

TEST_CASE( "Problem rows: the place's errors (spec 0032 increment 6.2)", "[problem][rows][place]" )
{
    // Axes that are not the body's body-fixed ones, a mean, a body without its shape.
    const dyn::TrajectoryDescription t = raise( {}, "kepler", false );
    pr::ProblemDescription p{ .name = "place", .constraints = the_place( "coast", pr::ArcEnd::End, "date" ) };
    p.constraints[1].axes = cfg::Ref< dyn::UniverseAxes >{ "icrf" };
    p.constraints[2].axes = cfg::Ref< dyn::UniverseAxes >{ "itrf" };
    p.constraints[2].mean = true;
    dyn::UniverseDescription bare = universe();
    bare.bodies[0].shape = std::nullopt;
    const auto checked = pr::rows_setup( p, t, bare );
    REQUIRE_FALSE( checked );
    std::vector< std::string > errors;
    for ( const lunorbit::Error& e : checked.error() )
    {
        errors.push_back( std::format( "{}: {}", e.path, e.message ) );
    }
    const std::string axes =
        "the place over Earth is in its body-fixed axes: name axes of type body_fixed and body Earth";
    const std::string shape =
        "the place over Earth is geodetic on its ellipsoid: give the body its shape (equatorial_radius and "
        "flattening), or the universe's constants a kernel with its radii";
    CHECK(
        errors == std::vector< std::string >{
                      "constraints.longitude.axes: " + axes,
                      "constraints.longitude.body: " + shape,
                      "constraints.latitude.axes: " + axes,
                      "constraints.latitude.body: " + shape,
                      "constraints.height.body: " + shape,
                      "constraints.height.mean: the place has no mean: it is osculating only",
                  } );
}

// A station's look (section 9.3) at a point from `station`: each function, each equal to 0.
[[nodiscard]] std::vector< pr::ConstraintDescription > the_look(
    const std::string& station, const std::string& arc, pr::ArcEnd end )
{
    std::vector< pr::ConstraintDescription > out;
    for ( const pr::PointFunction f :
          { pr::PointFunction::Elevation, pr::PointFunction::Azimuth, pr::PointFunction::Range,
            pr::PointFunction::RangeRate, pr::PointFunction::AboveMask } )
    {
        out.push_back(
            pr::ConstraintDescription{ .name = station + "_" + name_of( f ),
                                       .function = f,
                                       .station = cfg::Ref< dyn::UniverseStation >{ station },
                                       .equal = 0.0,
                                       .at = pr::ArcPoint{ .arc = { arc }, .end = end } } );
    }
    return out;
}

// Spec 0022's look from a universe's station at a flight's point: the state turned into ITRF with the velocity relative
// to the turning Earth, its look angles, and the mask at the azimuth.
struct Look
{
    lunorbit::time_frames::LookAngles< double > angles{};
    double mask{ 0.0 };
};

[[nodiscard]] Look look_of( const dyn::UniverseStation& st, const dyn::OrbitAxesView& axes, const dyn::FlightEnd& at )
{
    const auto turn = lunorbit::time_frames::itrf_to_icrf( axes.earth, at.epoch );
    REQUIRE( turn );
    const lunorbit::Mat3d q = turn->r.transpose();
    const lunorbit::Vec3d r = q * at.x.head< 3 >();
    const lunorbit::Vec3d v = q * at.x.tail< 3 >() + turn->r_dot.transpose() * at.x.head< 3 >();
    const lunorbit::time_frames::Geodetic< double > g{ .latitude = st.latitude,
                                                       .longitude = st.longitude,
                                                       .height = st.height };
    std::vector< lunorbit::time_frames::HorizonPoint > horizon;
    horizon.reserve( st.horizon.size() );
    for ( const dyn::HorizonPointDescription& h : st.horizon )
    {
        horizon.push_back( { .azimuth = h.azimuth, .elevation = h.elevation } );
    }
    Look out{ .angles = lunorbit::time_frames::look_angles(
                  r, v, lunorbit::time_frames::station_position( g ), lunorbit::time_frames::topocentric_axes( g ) ) };
    out.mask = lunorbit::time_frames::mask_elevation( out.angles.azimuth, st.mask, horizon );
    return out;
}

TEST_CASE( "Problem rows: a station's look (spec 0032 increment 6.3)", "[problem][rows][stations]" )
{
    // At the coast's end of the Kepler raise, from Kiruna (a mask of 5 deg) and from a station with a horizon: spec
    // 0022's look angles (whose oracle is PyERFA's) and mask (NumPy's), the same state in ITRF.
    const dyn::TrajectoryDescription t = raise( {}, "kepler", false );
    pr::ProblemDescription p{ .name = "look", .constraints = the_look( "kiruna", "coast", pr::ArcEnd::End ) };
    for ( pr::ConstraintDescription c : the_look( "hills", "coast", pr::ArcEnd::End ) )
    {
        p.constraints.push_back( std::move( c ) );
    }
    const pr::RowsSetup s = setup_of( p, t );
    const dyn::TrajectoryFlight flight = fly( t, false );
    const pr::ProblemRows r = rows_of( s, flight );
    REQUIRE( r.rows.size() == 10 );
    for ( const dyn::UniverseStation& st : universe().stations )
    {
        const Look look = look_of( st, s.constraints[0].point.axes, flight.arcs[0].end );
        const auto at = [&]( std::string_view f )
        { return row( r, std::format( "constraints.{}_{}", st.name, f ) ).value; };
        CHECK( std::abs( at( "elevation" ) - look.angles.elevation ) < 1e-12 );
        CHECK( std::abs( std::remainder( at( "azimuth" ) - look.angles.azimuth, 2.0 * std::numbers::pi ) ) < 1e-12 );
        CHECK( std::abs( at( "range" ) - look.angles.range ) < 1e-9 );
        CHECK( std::abs( at( "range_rate" ) - look.angles.range_rate ) < 1e-12 );
        CHECK( std::abs( at( "above_mask" ) - ( look.angles.elevation - look.mask ) ) < 1e-12 );
        std::println(
            "  from {}: elevation {:.4f} deg, azimuth {:.4f} deg, range {:.3f} km, range rate {:.6f} km/s, mask "
            "{:.4f} deg",
            st.name, at( "elevation" ) / deg, look.angles.azimuth / deg, at( "range" ), at( "range_rate" ),
            look.mask / deg );
    }
    CHECK( row( r, "constraints.hills_elevation" ).value > 0.0 ); // hills sees the point
    CHECK( row( r, "constraints.kiruna_elevation" ).value < 0.0 );
    CHECK( row( r, "constraints.hills_elevation" ).tolerance == 1e-6 );
    CHECK( row( r, "constraints.hills_range" ).tolerance == 1e-3 );
    CHECK( row( r, "constraints.hills_range_rate" ).tolerance == 1e-6 );

    // Over the coast at 4 places a revolution: hills' look at each place, by hand.
    const pr::ProblemDescription over_coast{ .name = "pass",
                                             .constraints = { pr::ConstraintDescription{
                                                 .name = "pass",
                                                 .function = pr::PointFunction::AboveMask,
                                                 .station = cfg::Ref< dyn::UniverseStation >{ "hills" },
                                                 .min = 0.0,
                                                 .over = cfg::Ref< dyn::TimelineEntry >{ "coast" },
                                                 .places = 4.0 } } };
    const pr::RowsSetup os = setup_of( over_coast, t );
    const dyn::TrajectoryFlight of = fly( t, false, pr::flight_places( os ) );
    const pr::ProblemRows orow = rows_of( os, of );
    REQUIRE( of.arcs[0].places.size() == 4 );
    REQUIRE( orow.rows.size() == 4 );
    for ( std::size_t k = 0; k < 4; ++k )
    {
        const Look look = look_of( universe().stations[1], os.constraints[0].point.axes, of.arcs[0].places[k] );
        CHECK(
            std::abs(
                row( orow, std::format( "constraints.pass[{}]", k ) ).value - ( look.angles.elevation - look.mask ) ) <
            1e-12 );
    }
}

TEST_CASE(
    "Problem rows: a station's look, the partials against central differences (spec 0032 increment 6.3)",
    "[problem][rows][stations]" )
{
    // At the burn's end from the station with a horizon, at the coast's start from Kiruna: the epoch's column carries
    // the Earth's turn, the range rate's the turn's rate too.
    pr::ProblemDescription p{ .name = "look", .constraints = the_look( "hills", "burn", pr::ArcEnd::End ) };
    for ( pr::ConstraintDescription c : the_look( "kiruna", "coast", pr::ArcEnd::Start ) )
    {
        c.name += "_start";
        p.constraints.push_back( std::move( c ) );
    }
    check_partials( []( const Moves& m ) { return raise( m, "j2", true ); }, p, raise_steps() );
}

TEST_CASE( "Problem rows: a station's look, the errors (spec 0032 increment 6.3)", "[problem][rows][stations]" )
{
    using C = pr::ConstraintDescription;
    using F = pr::PointFunction;
    const dyn::TrajectoryDescription t = raise( {}, "kepler", false );
    const pr::ArcPoint end{ .arc = { "coast" } };
    const cfg::Ref< dyn::UniverseStation > kiruna{ "kiruna" };
    const pr::ProblemDescription
        p{ .name = "look",
           .constraints = {
               C{ .name = "bare", .function = F::Elevation, .equal = 0.0, .at = end },
               C{ .name = "body",
                  .function = F::Range,
                  .body = cfg::Ref< dyn::UniverseBody >{ "Earth" },
                  .station = kiruna,
                  .equal = 0.0,
                  .at = end },
               C{ .name = "typo",
                  .function = F::Range,
                  .station = cfg::Ref< dyn::UniverseStation >{ "kirna" },
                  .equal = 0.0,
                  .at = end },
               C{ .name = "radius",
                  .function = F::Radius,
                  .body = cfg::Ref< dyn::UniverseBody >{ "Earth" },
                  .station = kiruna,
                  .equal = 0.0,
                  .at = end },
               C{ .name = "axes",
                  .function = F::Azimuth,
                  .station = kiruna,
                  .axes = cfg::Ref< dyn::UniverseAxes >{ "itrf" },
                  .equal = 0.0,
                  .at = end },
               C{ .name = "mean", .function = F::Elevation, .station = kiruna, .mean = true, .equal = 0.0, .at = end },
           } };
    const auto checked = pr::rows_setup( p, t, universe() );
    REQUIRE_FALSE( checked );
    std::vector< std::string > errors;
    for ( const lunorbit::Error& e : checked.error() )
    {
        errors.push_back( std::format( "{}: {}", e.path, e.message ) );
    }
    // A station's function with a body looks at that body (spec 0037 (8)), here its own.
    const std::string own_body =
        "constraints.body.body: kiruna stands on Earth: a station looks at another body, or at the point without one";
    CHECK(
        errors ==
        std::vector< std::string >{
            "constraints.bare: the function is a station's look: write it as STATION.FUNCTION",
            own_body,
            "constraints.typo.station: no Station named 'kirna' (defined: kiruna, hills); did you mean 'kiruna'?",
            "constraints.radius.station: the function is not a station's",
            "constraints.axes.axes: the function does not depend on the axes: leave them out",
            "constraints.mean.mean: the function has no mean: only the elements do",
        } );
}

TEST_CASE( "Problem rows: a station's look in a document (spec 0032 increment 6.3)", "[problem][rows][stations]" )
{
    // The prefix names a station for a station's look, a body otherwise; written back as read.
    const dyn::TrajectoryDescription t = raise( {}, "kepler", false );
    const std::string text = "schema_version: 1\n"
                             "kind: problem\n"
                             "name: look\n"
                             "objective: maximise hills.elevation @ coast.end\n"
                             "constraints:\n"
                             "  seen: kiruna.above_mask >= 0 deg @ coast.end\n"
                             "  near: hills.range <= 3000 km over coast\n"
                             "  high: Earth.radius >= 6600 km @ coast.end\n";
    const auto p = pr::read_problem( text, universe(), t, "p.yaml" );
    if ( !p )
    {
        for ( const lunorbit::Error& e : p.error() )
        {
            UNSCOPED_INFO( e.path << ": " << e.message );
        }
    }
    REQUIRE( p );
    REQUIRE( p->constraints.size() == 3 );
    CHECK( p->constraints[0].station == cfg::Ref< dyn::UniverseStation >{ "kiruna" } );
    CHECK( !p->constraints[0].body );
    CHECK( p->constraints[0].function == pr::PointFunction::AboveMask );
    CHECK( p->constraints[2].body == cfg::Ref< dyn::UniverseBody >{ "Earth" } );
    CHECK( !p->constraints[2].station );
    REQUIRE( p->objective );
    CHECK( p->objective.value_or( pr::ObjectiveDescription{} ).station == cfg::Ref< dyn::UniverseStation >{ "hills" } );
    const std::string written = pr::write_problem( *p );
    std::println( "{}", written );
    CHECK( written.find( "maximise hills.elevation @ coast.end" ) != std::string::npos );
    CHECK( written.find( "  seen: kiruna.above_mask >= 0" ) != std::string::npos );
    const auto back = pr::read_problem( written, universe(), t, "written.yaml" );
    REQUIRE( back );
    CHECK( cfg::same( *back, *p ) );

    // A station misspelt, located.
    std::string typo = text;
    typo.replace( typo.find( "kiruna" ), 6, "kirna" );
    const auto bad = pr::read_problem( typo, universe(), t, "p.yaml" );
    REQUIRE_FALSE( bad );
    CHECK(
        std::format( "{}: {}", bad.error().front().path, bad.error().front().message ) ==
        "constraints.seen.station: no Station named 'kirna' (defined: kiruna, hills); did you mean 'kiruna'?" );
}

// Spec 0032 section 9.4 (increment 6.4): another centre.

constexpr double gm_moon = 4902.800066;

// The Moon's state about the Earth from DE432s, read here apart from the universe's models.
[[nodiscard]] lunorbit::Vec6d moon_at( const Tdb& t )
{
    static const lunorbit::time_frames::SpkKernels kernels = []
    {
        lunorbit::time_frames::SpkKernels k;
        REQUIRE( k.load_file( LUNORBIT_DE432S_PATH ) );
        return k;
    }();
    const auto s = kernels.state( 301, 399, t, 0.0 );
    REQUIRE( s );
    lunorbit::Vec6d out;
    for ( int i = 0; i < 6; ++i )
    {
        out[i] = ( *s )[static_cast< std::size_t >( i )];
    }
    return out;
}

// The elements of x about a body of gm in the given axes.
[[nodiscard]] lunorbit::dynamics::Elements< double > elements_about(
    const dyn::OrbitAxesView& axes, const Tdb& t, const lunorbit::Vec6d& x, double mu )
{
    const auto rows = dyn::axes_rows( axes, t, 0.0 );
    REQUIRE( rows );
    lunorbit::Vec6d local;
    local.head< 3 >() = *rows * x.head< 3 >();
    local.tail< 3 >() = *rows * x.tail< 3 >();
    return lunorbit::dynamics::elements( local, mu );
}

// A coast in `lunar` (the Earth's point mass and the Moon's pull, or in `selene` about the Moon) from a low orbit about
// the Moon, its elements in ICRF's axes, every value free and moved.
const std::array< double, 6 > lunar_elements{ 2000.0, 0.05, 80.0 * deg, 30.0 * deg, 40.0 * deg, 10.0 * deg };

[[nodiscard]] dyn::TrajectoryDescription lunar_orbit( const Moves& m, std::string_view dynamics = "lunar" )
{
    dyn::TrajectoryDescription t{ .name = "lunar", .spacecraft = { .name = "sat" } };
    t.timeline.push_back(
        dyn::control_point(
            "injection", state(
                             m, "timeline.injection", epoch( "2026-01-02T00:00:00 TDB" ), 500.0, lunar_elements, "icrf",
                             "Moon" ) ) );
    t.timeline.push_back(
        dyn::TimelineEntry{ .name = "coast",
                            .dynamics = { .name = std::string{ dynamics } },
                            .end = lasting( m, "timeline.coast.end", 3600.0 ) } );
    return t;
}

TEST_CASE( "Problem rows: elements about another body (spec 0032 increment 6.4)", "[problem][rows][centre]" )
{
    // The low orbit about the Earth in `lunar`: every function about the Moon at the coast's end, by hand from the
    // state less DE432s's Moon at the end's epoch, the elements with the Moon's gm.
    const dyn::TrajectoryDescription t = raise( {}, "lunar", false );
    const pr::ProblemDescription p{ .name = "moon",
                                    .constraints = every_function( "coast", pr::ArcEnd::End, "date", 0.0, "Moon" ) };
    const pr::RowsSetup s = setup_of( p, t );
    const dyn::TrajectoryFlight flight = fly( t, false );
    const pr::ProblemRows r = rows_of( s, flight );
    const dyn::FlightEnd& end = flight.arcs[0].end;
    const lunorbit::Vec6d about = end.x - moon_at( end.epoch );
    const auto inclined =
        std::ranges::find_if( s.constraints, []( const auto& c ) { return c.name == "constraints.inclination"; } );
    REQUIRE( inclined != s.constraints.end() );
    const dyn::OrbitAxesView date = inclined->point.axes;
    CHECK( !date.icrf() );
    const lunorbit::dynamics::Elements< double > in_icrf =
        elements_about( dyn::OrbitAxesView{}, end.epoch, about, gm_moon );
    const double e = std::hypot( in_icrf.ex, in_icrf.ey );
    CHECK( std::abs( row( r, "constraints.semi_major_axis" ).value / in_icrf.a - 1.0 ) < 1e-12 );
    CHECK( std::abs( row( r, "constraints.eccentricity" ).value - e ) < 1e-12 );
    CHECK( std::abs( row( r, "constraints.perigee_radius" ).value / ( in_icrf.a * ( 1.0 - e ) ) - 1.0 ) < 1e-12 );
    for ( const auto& [suffix, axes] :
          { std::pair{ std::string{}, date }, std::pair{ std::string{ "_icrf" }, dyn::OrbitAxesView{} } } )
    {
        const lunorbit::dynamics::Elements< double > el = elements_about( axes, end.epoch, about, gm_moon );
        const auto at = [&]( std::string_view f )
        { return row( r, std::format( "constraints.{}{}", f, suffix ) ).value; };
        CHECK( std::abs( at( "inclination" ) - el.i ) < 1e-12 );
        CHECK( std::abs( std::remainder( at( "node" ) - el.raan, 2.0 * std::numbers::pi ) ) < 1e-12 );
        CHECK( std::abs( std::remainder( at( "argument_of_latitude" ) - el.u, 2.0 * std::numbers::pi ) ) < 1e-12 );
    }
    CHECK( std::abs( row( r, "constraints.radius" ).value - about.head< 3 >().norm() ) < 1e-9 );
    CHECK( std::abs( row( r, "constraints.speed" ).value - about.tail< 3 >().norm() ) < 1e-12 );
    CHECK( row( r, "constraints.semi_major_axis" ).value < 0.0 ); // open about the Moon
    std::println(
        "  the low orbit about the Moon: radius {:.3f} km, speed {:.6f} km/s, a {:.3f} km",
        row( r, "constraints.radius" ).value, row( r, "constraints.speed" ).value,
        row( r, "constraints.semi_major_axis" ).value );

    // Over the coast, the Moon's radius at the places of the low orbit's revolutions about the Earth (about the Moon
    // it is open): as many as the Earth's radius gets.
    const auto over_coast = [&]( std::string_view body )
    {
        return pr::ProblemDescription{ .name = "over",
                                       .constraints = { pr::ConstraintDescription{
                                           .name = "far",
                                           .function = pr::PointFunction::Radius,
                                           .body = cfg::Ref< dyn::UniverseBody >{ std::string{ body } },
                                           .min = 0.0,
                                           .over = cfg::Ref< dyn::TimelineEntry >{ "coast" } } } };
    };
    const pr::RowsSetup moon_over = setup_of( over_coast( "Moon" ), t );
    CHECK(
        moon_over.constraints[0].shares.size() == setup_of( over_coast( "Earth" ), t ).constraints[0].shares.size() );
    CHECK( moon_over.constraints[0].shares.size() == 6 );
}

TEST_CASE( "Problem rows: a state about another body (spec 0032 increment 6.4)", "[problem][rows][centre]" )
{
    // The low orbit about the Moon flown about the Earth: its start the state about the Moon (its elements with the
    // Moon's gm) plus DE432s's Moon at its epoch; the functions about the Moon at the start give the elements back.
    const dyn::TrajectoryDescription t = lunar_orbit( {} );
    const pr::ProblemDescription p{ .name = "back",
                                    .constraints = every_function( "coast", pr::ArcEnd::Start, "icrf", 0.0, "Moon" ) };
    const pr::RowsSetup s = setup_of( p, t );
    const dyn::TrajectoryFlight flight = fly( t, false );
    const dyn::FlightEnd& start = flight.arcs[0].start;
    const dyn::StateDescription written = dyn::detail::flight_impl::state_at( t, 0 );
    const auto& orbit = std::get< dyn::KeplerianOrbit >( written.orbit );
    const lunorbit::Vec6d by_hand = dyn::orbit_state( orbit, gm_moon ) + moon_at( start.epoch );
    CHECK( ( start.x - by_hand ).head< 3 >().norm() < 1e-9 );
    CHECK( ( start.x - by_hand ).tail< 3 >().norm() < 1e-12 );
    const pr::ProblemRows r = rows_of( s, flight );
    CHECK( std::abs( row( r, "constraints.semi_major_axis" ).value - lunar_elements[0] ) < 1e-8 );
    CHECK( std::abs( row( r, "constraints.eccentricity" ).value - lunar_elements[1] ) < 1e-12 );
    CHECK( std::abs( row( r, "constraints.inclination" ).value - lunar_elements[2] ) < 1e-12 );
    CHECK( std::abs( row( r, "constraints.node" ).value - lunar_elements[3] ) < 1e-12 );
    CHECK( std::abs( row( r, "constraints.argument_of_perigee" ).value - lunar_elements[4] ) < 1e-11 );
    CHECK( std::abs( row( r, "constraints.true_anomaly" ).value - lunar_elements[5] ) < 1e-11 );

    // At the end, by hand as above; over the coast the places of the revolutions about the Moon (about the Earth the
    // state is far from a revolution in an hour).
    const pr::ProblemDescription at_end{ .name = "end",
                                         .constraints =
                                             every_function( "coast", pr::ArcEnd::End, "icrf", 0.0, "Moon" ) };
    const pr::ProblemRows e = rows_of( setup_of( at_end, t ), flight );
    const dyn::FlightEnd& end = flight.arcs[0].end;
    const lunorbit::dynamics::Elements< double > el =
        elements_about( dyn::OrbitAxesView{}, end.epoch, end.x - moon_at( end.epoch ), gm_moon );
    CHECK( std::abs( row( e, "constraints.semi_major_axis" ).value / el.a - 1.0 ) < 1e-12 );
    CHECK( std::abs( row( e, "constraints.inclination" ).value - el.i ) < 1e-12 );
    std::println(
        "  about the Moon after an hour: a {:.3f} km (from {:.3f}), i {:.4f} deg", el.a, lunar_elements[0],
        el.i / deg );
    const pr::ProblemDescription low{ .name = "low",
                                      .constraints = { pr::ConstraintDescription{
                                          .name = "low",
                                          .function = pr::PointFunction::Radius,
                                          .body = cfg::Ref< dyn::UniverseBody >{ "Moon" },
                                          .min = 0.0,
                                          .over = cfg::Ref< dyn::TimelineEntry >{ "coast" } } } };
    // 3600 s of a 2000 km orbit's 8027 s: ceil( 8 x 0.4485 ) + 1 places.
    CHECK( setup_of( low, t ).constraints[0].shares.size() == 5 );
}

[[nodiscard]] std::map< std::string, double > lunar_steps()
{
    return {
        { "timeline.injection.epoch", 1.0 },
        { "timeline.injection.mass", 0.1 },
        { "timeline.injection.orbit.semi_major_axis", 0.01 },
        { "timeline.injection.orbit.eccentricity", 1e-5 },
        { "timeline.injection.orbit.inclination", 1e-5 },
        { "timeline.injection.orbit.node", 1e-5 },
        { "timeline.injection.orbit.argument_of_perigee", 1e-5 },
        { "timeline.injection.orbit.true_anomaly", 1e-5 },
        { "timeline.coast.end", 0.1 },
    };
}

TEST_CASE(
    "Problem rows: another centre, the partials against central differences (spec 0032 increment 6.4)",
    "[problem][rows][centre]" )
{
    // About the Moon at the burn's end of the low orbit about the Earth: the epoch's column carries the Moon's motion.
    const pr::ProblemDescription p{ .name = "moon",
                                    .constraints = every_function( "burn", pr::ArcEnd::End, "date", 0.0, "Moon" ) };
    check_partials( []( const Moves& m ) { return raise( m, "lunar", true ); }, p, raise_steps() );
    // About the Earth and about the Moon at the end of the low orbit about the Moon: the start's epoch column carries
    // the Moon's motion too.
    pr::ProblemDescription q{ .name = "lunar",
                              .constraints = every_function( "coast", pr::ArcEnd::End, "icrf", 0.0, "Moon" ) };
    for ( pr::ConstraintDescription c : every_function( "coast", pr::ArcEnd::End, "icrf", 0.0, "Earth" ) )
    {
        c.name += "_earth";
        q.constraints.push_back( std::move( c ) );
    }
    check_partials( []( const Moves& m ) { return lunar_orbit( m ); }, q, lunar_steps() );
}

TEST_CASE(
    "Problem rows: a station's look at an arc about another body (spec 0032 increment 6.4)", "[problem][rows][centre]" )
{
    // The low orbit about the Moon in `selene`, seen from Kiruna at the coast's end: spec 0022's look at the state
    // taken about the Earth by hand (plus DE432s's Moon about the Earth); the partials, the epoch's column the Moon's
    // motion and the Earth's turn.
    const dyn::TrajectoryDescription t = lunar_orbit( {}, "selene" );
    const pr::ProblemDescription p{ .name = "look", .constraints = the_look( "kiruna", "coast", pr::ArcEnd::End ) };
    const pr::RowsSetup s = setup_of( p, t );
    const dyn::TrajectoryFlight flight = fly( t, false );
    const pr::ProblemRows r = rows_of( s, flight );
    dyn::FlightEnd about_earth = flight.arcs[0].end;
    about_earth.x += moon_at( about_earth.epoch );
    const Look look = look_of( universe().stations[0], s.constraints[0].point.axes, about_earth );
    const auto at = [&]( std::string_view f ) { return row( r, std::format( "constraints.kiruna_{}", f ) ).value; };
    CHECK( std::abs( at( "elevation" ) - look.angles.elevation ) < 1e-12 );
    CHECK( std::abs( std::remainder( at( "azimuth" ) - look.angles.azimuth, 2.0 * std::numbers::pi ) ) < 1e-12 );
    CHECK( std::abs( at( "range" ) / look.angles.range - 1.0 ) < 1e-14 );
    CHECK( std::abs( at( "range_rate" ) - look.angles.range_rate ) < 1e-12 );
    CHECK( std::abs( at( "above_mask" ) - ( look.angles.elevation - look.mask ) ) < 1e-12 );
    std::println(
        "  the orbit about the Moon from Kiruna: elevation {:.4f} deg, range {:.3f} km, range rate {:.6f} km/s",
        at( "elevation" ) / deg, at( "range" ), at( "range_rate" ) );
    check_partials( []( const Moves& m ) { return lunar_orbit( m, "selene" ); }, p, lunar_steps() );
}

TEST_CASE( "Problem rows: another centre, the errors (spec 0032 increment 6.4)", "[problem][rows][centre]" )
{
    using V = std::vector< std::string >;
    const auto errors = [&]( const pr::ProblemDescription& p, const dyn::TrajectoryDescription& t )
    {
        V out;
        const auto s = pr::rows_setup( p, t, universe() );
        if ( !s )
        {
            for ( const lunorbit::Error& e : s.error() )
            {
                out.push_back( e.path + ": " + e.message );
            }
        }
        return out;
    };
    const dyn::TrajectoryDescription t = raise( {}, "lunar", false );
    const auto one = [&]( std::string_view body, bool mean )
    {
        return pr::ProblemDescription{ .name = "one",
                                       .constraints = { pr::ConstraintDescription{
                                           .name = "x",
                                           .function = pr::PointFunction::SemiMajorAxis,
                                           .body = cfg::Ref< dyn::UniverseBody >{ std::string{ body } },
                                           .mean = mean,
                                           .min = 0.0,
                                           .at = pr::ArcPoint{ .arc = { "coast" } } } } };
    };
    CHECK(
        errors( one( "Moon", true ), t ) ==
        V{ "constraints.x.mean: a mean about Moon, not the centre of the point's dynamics, Earth: the mean is a "
           "coasting flight in that dynamics, about its centre" } );
    CHECK(
        errors( one( "Mars", false ), t ) ==
        V{ "constraints.x.body: the universe's ephemerides hold no chain of Mars about Earth" } );

    // A state about Mars: its flight's error at its centre.
    dyn::TrajectoryDescription about_mars = lunar_orbit( {} );
    about_mars.timeline[0] = dyn::control_point(
        "injection",
        state( {}, "timeline.injection", epoch( "2026-01-02T00:00:00 TDB" ), 500.0, lunar_elements, "icrf", "Mars" ) );
    const auto f = dyn::fly_trajectory( universe(), about_mars, { .options = tight } );
    REQUIRE( !f );
    REQUIRE( f.error().size() == 1 );
    CHECK( f.error()[0].path == "timeline.injection.orbit.center" );
    CHECK( f.error()[0].message == "the universe's ephemerides hold no chain of Mars about Earth" );
}

constexpr std::array components{
    pr::PointFunction::X,  pr::PointFunction::Y,  pr::PointFunction::Z,
    pr::PointFunction::Vx, pr::PointFunction::Vy, pr::PointFunction::Vz,
};

// Spec 0032 section 10.2: the components about `body` at a point in each of `axes` (named FUNCTION_AXES), and the
// radial velocity (named `radial_velocity`), each equal to 0.
[[nodiscard]] std::vector< pr::ConstraintDescription > every_component(
    const std::string& arc, pr::ArcEnd end, const std::vector< std::string_view >& axes, std::string_view suffix = "",
    std::string_view body = "Earth" )
{
    std::vector< pr::ConstraintDescription > out;
    const pr::ArcPoint point{ .arc = { arc }, .end = end };
    for ( const std::string_view a : axes )
    {
        for ( const pr::PointFunction f : components )
        {
            out.push_back(
                pr::ConstraintDescription{ .name = std::format( "{}_{}{}", name_of( f ), a, suffix ),
                                           .function = f,
                                           .body = cfg::Ref< dyn::UniverseBody >{ std::string{ body } },
                                           .axes = cfg::Ref< dyn::UniverseAxes >{ std::string{ a } },
                                           .equal = 0.0,
                                           .at = point } );
        }
    }
    out.push_back(
        pr::ConstraintDescription{ .name = std::format( "radial_velocity{}", suffix ),
                                   .function = pr::PointFunction::RadialVelocity,
                                   .body = cfg::Ref< dyn::UniverseBody >{ std::string{ body } },
                                   .equal = 0.0,
                                   .at = point } );
    return out;
}

TEST_CASE( "Problem rows: a state's components, by hand (spec 0032 increment 6.7)", "[problem][rows][components]" )
{
    // The Kepler coast's end in ICRF's axes, the equator of date and ITRF: r_A = Q r and v_A = Q v + Q̇ r (section
    // 10.2), Q the axes' rows and Q̇ by a central difference over 1/8 s; the radial velocity Kepler's sqrt( mu / p ) e
    // sin nu, and r_A . v_A / |r_A| in every axes.
    const std::vector< std::string_view > axes{ "icrf", "date", "itrf" };
    const dyn::TrajectoryDescription t = raise( {}, "kepler", false );
    const pr::ProblemDescription p{ .name = "components",
                                    .constraints = every_component( "coast", pr::ArcEnd::End, axes ) };
    const pr::RowsSetup s = setup_of( p, t );
    const dyn::TrajectoryFlight flight = fly( t, false );
    const pr::ProblemRows r = rows_of( s, flight );
    REQUIRE( r.rows.size() == 19 );
    const dyn::FlightEnd& end = flight.arcs[0].end;
    const lunorbit::Vec3d r0 = end.x.head< 3 >();
    const lunorbit::Vec3d v0 = end.x.tail< 3 >();
    const double radial = row( r, "constraints.radial_velocity" ).value;
    const auto [a, e, i, node, argp, nu0] = start_elements;
    const double nu = kepler_anomaly( a, e, nu0, 3600.0 );
    CHECK( std::abs( radial - std::sqrt( gm / ( a * ( 1.0 - e * e ) ) ) * e * std::sin( nu ) ) < 1e-12 );
    CHECK( std::abs( row( r, "constraints.radial_velocity" ).tolerance - 1e-6 ) == 0.0 );
    CHECK( row( r, "constraints.x_icrf" ).tolerance == 1e-3 );
    for ( const std::string_view name : axes )
    {
        const auto setup = std::ranges::find(
            s.constraints, std::format( "constraints.x_{}", name ), &pr::detail::rows_impl::ConstraintSetup::name );
        REQUIRE( setup != s.constraints.end() );
        const dyn::OrbitAxesView view = setup->point.axes;
        CHECK( view.icrf() == ( name == "icrf" ) );
        const auto q = dyn::axes_rows( view, end.epoch, 0.0 );
        const auto ahead = dyn::axes_rows( view, end.epoch, 0.125 );
        const auto behind = dyn::axes_rows( view, end.epoch, -0.125 );
        REQUIRE( q );
        REQUIRE( ahead );
        REQUIRE( behind );
        const lunorbit::Mat3d rate = ( ahead.value() - behind.value() ) / 0.25;
        const lunorbit::Vec3d position = q.value() * r0;
        const lunorbit::Vec3d velocity = q.value() * v0 + rate * r0;
        double position_error = 0.0;
        double velocity_error = 0.0;
        lunorbit::Vec3d rows_v;
        for ( int k = 0; k < 3; ++k )
        {
            const auto at = [&]( pr::PointFunction f )
            { return row( r, std::format( "constraints.{}_{}", name_of( f ), name ) ).value; };
            const pr::PointFunction fx = components[static_cast< std::size_t >( k )];
            const pr::PointFunction fv = components[static_cast< std::size_t >( k ) + 3];
            position_error = std::max( position_error, std::abs( at( fx ) - position[k] ) );
            velocity_error = std::max( velocity_error, std::abs( at( fv ) - velocity[k] ) );
            rows_v[k] = at( fv );
            if ( name == "icrf" )
            {
                CHECK( at( fx ) == r0[k] );
                CHECK( at( fv ) == v0[k] );
            }
        }
        CHECK( position_error < 1e-9 );
        CHECK( velocity_error < 5e-11 );
        CHECK( std::abs( position.dot( rows_v ) / position.norm() - radial ) < 1e-12 );
        std::println(
            "  in {}: position {:.2e} km, velocity {:.2e} km/s from by hand; speed {:.6f} km/s", name, position_error,
            velocity_error, rows_v.norm() );
    }
    // ITRF's velocity is relative to the turning Earth: slower than ICRF's for a prograde orbit. The equator of date
    // turns too, by the precession and the nutation (about 5e-12 rad/s): 4e-8 km/s at 7000 km.
    const auto speed_in = [&]( std::string_view name )
    {
        return std::hypot(
            row( r, std::format( "constraints.vx_{}", name ) ).value,
            row( r, std::format( "constraints.vy_{}", name ) ).value,
            row( r, std::format( "constraints.vz_{}", name ) ).value );
    };
    CHECK( speed_in( "itrf" ) < speed_in( "icrf" ) - 0.2 );
    const double turning = std::abs( speed_in( "date" ) - speed_in( "icrf" ) );
    CHECK( turning > 1e-9 );
    CHECK( turning < 1e-7 );
}

TEST_CASE(
    "Problem rows: a state's components, the partials against central differences (spec 0032 increment 6.7)",
    "[problem][rows][components]" )
{
    // In ITRF of date the epoch's column of a velocity's component carries the axes' second derivative.
    const std::vector< std::string_view > axes{ "icrf", "date", "itrf" };
    pr::ProblemDescription p{ .name = "components", .constraints = every_component( "burn", pr::ArcEnd::End, axes ) };
    for ( pr::ConstraintDescription c : every_component( "coast", pr::ArcEnd::Start, axes, "_start" ) )
    {
        p.constraints.push_back( std::move( c ) );
    }
    p.objective = pr::ObjectiveDescription{ .goal = pr::Goal::Maximise,
                                            .function = pr::PointFunction::Vx,
                                            .body = cfg::Ref< dyn::UniverseBody >{ "Earth" },
                                            .axes = cfg::Ref< dyn::UniverseAxes >{ "itrf" },
                                            .at = pr::ArcPoint{ .arc = { "burn" }, .end = pr::ArcEnd::End } };
    check_partials( []( const Moves& m ) { return raise( m, "j2", true ); }, p, raise_steps() );
}

TEST_CASE(
    "Problem rows: the radial velocity's zeros at the apsides (spec 0032 increment 6.7)",
    "[problem][rows][components]" )
{
    // A Kepler coast of 6000 s from a true anomaly of 10 deg passes the apogee and then the perigee (Kepler's equation:
    // M = pi, then 2 pi). The radial velocity over the coast on its stored steps: positive, falling through zero at
    // the apogee, rising through zero at the perigee; each zero by bisection to the epochs' resolution.
    dyn::TrajectoryDescription t = raise( {}, "kepler", false );
    t.timeline[1].end = dyn::EndCondition{ .duration = cfg::free( 6000.0 ) };
    const pr::ProblemDescription p{ .name = "apsides",
                                    .constraints = { pr::ConstraintDescription{
                                        .name = "rising",
                                        .function = pr::PointFunction::RadialVelocity,
                                        .body = cfg::Ref< dyn::UniverseBody >{ "Earth" },
                                        .min = 0.0,
                                        .over = cfg::Ref< dyn::TimelineEntry >{ "coast" } } } };
    const pr::RowsSetup s = setup_of( p, t );
    const dyn::TrajectoryFlight flight = fly( t, false, {}, true );
    const auto radial = [&]( double seconds )
    {
        const auto v = pr::detail::rows_impl::sampled( s.constraints[0], flight.arcs[0], seconds / 6000.0 );
        REQUIRE( v );
        return v.value_or( 0.0 );
    };
    const auto zero = [&]( double lo, double hi )
    {
        const bool falling = radial( lo ) > 0.0;
        CHECK( ( radial( hi ) > 0.0 ) != falling );
        for ( int k = 0; k < 60; ++k )
        {
            const double mid = 0.5 * ( lo + hi );
            ( ( radial( mid ) > 0.0 ) == falling ? lo : hi ) = mid;
        }
        return 0.5 * ( lo + hi );
    };
    const auto [a, e, i, node, argp, nu0] = start_elements;
    const double n = std::sqrt( gm / ( a * a * a ) );
    const double e0 = 2.0 * std::atan( std::sqrt( ( 1.0 - e ) / ( 1.0 + e ) ) * std::tan( nu0 / 2.0 ) );
    const double m0 = e0 - e * std::sin( e0 );
    const double apogee = ( std::numbers::pi - m0 ) / n;
    const double perigee = ( 2.0 * std::numbers::pi - m0 ) / n;
    CHECK( radial( 0.0 ) > 0.0 );
    CHECK( radial( 4000.0 ) < 0.0 );
    CHECK( radial( 6000.0 ) > 0.0 );
    const double at_apogee = zero( 0.0, 4000.0 );
    const double at_perigee = zero( 4000.0, 6000.0 );
    CHECK( std::abs( at_apogee - apogee ) < 1e-5 );
    CHECK( std::abs( at_perigee - perigee ) < 1e-5 );
    std::println(
        "  the apogee at {:.6f} s ({:+.2e} s from Kepler's), the perigee at {:.6f} s ({:+.2e} s)", at_apogee,
        at_apogee - apogee, at_perigee, at_perigee - perigee );
}

TEST_CASE(
    "Problem rows: a state's components in the Earth and the Moon's axes (spec 0032 increment 6.8)",
    "[problem][rows][components]" )
{
    // Section 10.3: a state written in the axes that turn with the Earth and the Moon is given back by its components
    // there at its point (the rows' own chain, resolved with their model); the Moon's own state, its distance on x and
    // its rate on vx, leaves y, z, vy and vz zero.
    const Tdb t0 = epoch( "2026-01-02T00:00:00 TDB" );
    const auto written = [&]( const std::array< double, 6 >& x )
    {
        dyn::TrajectoryDescription t{ .name = "rotating", .spacecraft = { .name = "sat" } };
        t.timeline.push_back(
            dyn::control_point(
                "injection", dyn::StateDescription{ .epoch = { .value = t0 },
                                                    .mass = cfg::fixed( 500.0 ),
                                                    .orbit = dyn::CartesianOrbit{ .center = { .name = "Earth" },
                                                                                  .frame = { .name = "earth_moon" },
                                                                                  .x = cfg::fixed( x[0] ),
                                                                                  .y = cfg::fixed( x[1] ),
                                                                                  .z = cfg::fixed( x[2] ),
                                                                                  .vx = cfg::fixed( x[3] ),
                                                                                  .vy = cfg::fixed( x[4] ),
                                                                                  .vz = cfg::fixed( x[5] ) } } ) );
        t.timeline.push_back(
            dyn::TimelineEntry{ .name = "coast",
                                .dynamics = { .name = "lunar" },
                                .end = dyn::EndCondition{ .duration = cfg::fixed( 0.0 ) } } );
        return t;
    };
    const pr::ProblemDescription p{ .name = "rotating",
                                    .constraints = every_component( "coast", pr::ArcEnd::Start, { "earth_moon" } ) };
    const auto at = [&]( const pr::ProblemRows& r, pr::PointFunction f )
    { return row( r, std::format( "constraints.{}_earth_moon", name_of( f ) ) ).value; };

    const std::array< double, 6 > local{ 60000.0, 2000.0, -1500.0, 0.05, 2.4, 0.3 };
    const dyn::TrajectoryDescription t = written( local );
    const pr::ProblemRows r = rows_of( setup_of( p, t ), fly( t, false ) );
    double position = 0.0;
    double velocity = 0.0;
    for ( std::size_t k = 0; k < 3; ++k )
    {
        position = std::max( position, std::abs( at( r, components[k] ) - local[k] ) );
        velocity = std::max( velocity, std::abs( at( r, components[k + 3] ) - local[k + 3] ) );
    }
    std::println( "  given back in the Earth and the Moon's axes: {:.2e} km, {:.2e} km/s", position, velocity );
    CHECK( position < 1e-9 );
    CHECK( velocity < 1e-12 );

    const lunorbit::Vec6d moon = moon_at( t0 );
    const double d = moon.head< 3 >().norm();
    const double d_dot = moon.head< 3 >().dot( moon.tail< 3 >() ) / d;
    const dyn::TrajectoryDescription m = written( { d, 0.0, 0.0, d_dot, 0.0, 0.0 } );
    const dyn::TrajectoryFlight flown = fly( m, false );
    CHECK( ( flown.arcs[0].start.x - moon ).head< 3 >().norm() < 1e-9 );
    const pr::ProblemRows mr = rows_of( setup_of( p, m ), flown );
    CHECK( std::abs( at( mr, pr::PointFunction::X ) - d ) < 1e-9 );
    CHECK( std::abs( at( mr, pr::PointFunction::Vx ) - d_dot ) < 1e-12 );
    for ( const pr::PointFunction f :
          { pr::PointFunction::Y, pr::PointFunction::Z, pr::PointFunction::Vy, pr::PointFunction::Vz } )
    {
        INFO( name_of( f ) );
        const bool position_of = f == pr::PointFunction::Y || f == pr::PointFunction::Z;
        CHECK( std::abs( at( mr, f ) ) < ( position_of ? 1e-9 : 1e-12 ) );
    }
    CHECK( std::abs( row( mr, "constraints.radial_velocity" ).value - d_dot ) < 1e-12 );
}

TEST_CASE(
    "Problem rows: a state about the Earth-Moon barycentre given back (spec 0032 increment 6.9)",
    "[problem][rows][components]" )
{
    // Section 10.4: a state written about the barycentre (NAIF 3, through the chain as any body) in the axes that turn
    // with the Earth and the Moon, flown about the Earth, is given back by the barycentre's components there; its
    // radial velocity r_A . v_A / |r_A| (Q^T Q-dot is skew: the axes' turn adds nothing to it).
    const Tdb t0 = epoch( "2026-01-03T00:00:00 TDB" );
    const std::array< double, 6 > local{ 440000.0, 0.0, 20000.0, 0.0, 0.15, 0.0 };
    dyn::TrajectoryDescription t{ .name = "barycentre", .spacecraft = { .name = "sat" } };
    t.timeline.push_back(
        dyn::control_point(
            "injection", dyn::StateDescription{ .epoch = { .value = t0 },
                                                .mass = cfg::fixed( 500.0 ),
                                                .orbit = dyn::CartesianOrbit{ .center = { .name = "EMB" },
                                                                              .frame = { .name = "earth_moon" },
                                                                              .x = cfg::fixed( local[0] ),
                                                                              .y = cfg::fixed( local[1] ),
                                                                              .z = cfg::fixed( local[2] ),
                                                                              .vx = cfg::fixed( local[3] ),
                                                                              .vy = cfg::fixed( local[4] ),
                                                                              .vz = cfg::fixed( local[5] ) } } ) );
    t.timeline.push_back(
        dyn::TimelineEntry{ .name = "coast",
                            .dynamics = { .name = "lunar" },
                            .end = dyn::EndCondition{ .duration = cfg::fixed( 0.0 ) } } );
    const pr::ProblemDescription p{ .name = "barycentre",
                                    .constraints =
                                        every_component( "coast", pr::ArcEnd::Start, { "earth_moon" }, "", "EMB" ) };
    const pr::ProblemRows r = rows_of( setup_of( p, t ), fly( t, false ) );
    double position = 0.0;
    double velocity = 0.0;
    for ( std::size_t k = 0; k < 3; ++k )
    {
        position = std::max(
            position,
            std::abs(
                row( r, std::format( "constraints.{}_earth_moon", name_of( components[k] ) ) ).value - local[k] ) );
        velocity = std::max(
            velocity, std::abs(
                          row( r, std::format( "constraints.{}_earth_moon", name_of( components[k + 3] ) ) ).value -
                          local[k + 3] ) );
    }
    std::println( "  given back about the barycentre: {:.2e} km, {:.2e} km/s", position, velocity );
    CHECK( position < 1e-9 );
    CHECK( velocity < 1e-12 );
    const double radial = ( local[0] * local[3] + local[1] * local[4] + local[2] * local[5] ) /
                          std::hypot( local[0], local[1], local[2] );
    CHECK( std::abs( row( r, "constraints.radial_velocity" ).value - radial ) < 1e-12 );

    // Its elements need its gm, which this universe does not give (no kernel of constants).
    pr::ProblemDescription elements = p;
    elements.constraints.push_back(
        pr::ConstraintDescription{ .name = "a",
                                   .function = pr::PointFunction::SemiMajorAxis,
                                   .body = cfg::Ref< dyn::UniverseBody >{ "EMB" },
                                   .equal = 400000.0,
                                   .at = pr::ArcPoint{ .arc = { "coast" }, .end = pr::ArcEnd::Start } } );
    const auto refused = pr::rows_setup( elements, t, universe() );
    REQUIRE( !refused );
    REQUIRE( refused.error().size() == 1 );
    CHECK( refused.error()[0].path == "constraints.a.body" );
    CHECK( refused.error()[0].message == "EMB's gm: give gm on the body or add a kernel that has BODY3_GM" );
}

TEST_CASE( "Problem rows: an arc until a function, solved (spec 0032 increment 6.11)", "[problem][rows][lunar]" )
{
    // A symmetric orbit in the Earth and the Moon's turning axes (section 10.6): from their x axis at 60 000 km, its
    // velocity along y and free, half a synodic revolution until y crosses zero downward, where vx must be zero. The
    // end's epoch moves with vy through the event's partials; one unknown, one row: a periodic orbit's correction.
    const Tdb t0 = epoch( "2026-01-02T00:00:00 TDB" );
    dyn::TrajectoryDescription t{ .name = "symmetric", .spacecraft = { .name = "sat" } };
    t.timeline.push_back(
        dyn::control_point(
            "injection",
            dyn::StateDescription{
                .epoch = { .value = t0 },
                .mass = cfg::fixed( 500.0 ),
                .orbit = dyn::CartesianOrbit{ .center = { .name = "Earth" },
                                              .frame = { .name = "earth_moon" },
                                              .x = cfg::fixed( 60000.0 ),
                                              .y = cfg::fixed( 0.0 ),
                                              .z = cfg::fixed( 0.0 ),
                                              .vx = cfg::fixed( 0.0 ),
                                              .vy = cfg::Adjustable<>{ .value = 2.35, .free = true, .scale = 0.1 },
                                              .vz = cfg::fixed( 0.0 ) } } ) );
    t.timeline.push_back(
        dyn::TimelineEntry{
            .name = "half",
            .dynamics = { .name = "lunar" },
            .end = dyn::EndCondition{ .event = dyn::ArcEvent{ .event = dyn::ArcEventKind::Function,
                                                              .axes = cfg::Ref< dyn::UniverseAxes >{ "earth_moon" },
                                                              .function = dyn::PointFunction::Y,
                                                              .body = cfg::Ref< dyn::UniverseBody >{ "Earth" },
                                                              .value = 0.0,
                                                              .direction = dyn::Crossing::Falling } } } );
    const pr::ProblemDescription p{ .name = "symmetric",
                                    .constraints = { pr::ConstraintDescription{
                                        .name = "vx",
                                        .function = pr::PointFunction::Vx,
                                        .body = cfg::Ref< dyn::UniverseBody >{ "Earth" },
                                        .axes = cfg::Ref< dyn::UniverseAxes >{ "earth_moon" },
                                        .equal = 0.0,
                                        .at = pr::ArcPoint{ .arc = { "half" }, .end = pr::ArcEnd::End },
                                        .tolerance = 1e-9 } } };
    auto s = pr::solve( universe(), t, p, { .flight = { .options = tight } } );
    if ( !s )
    {
        for ( const lunorbit::Error& e : s.error() )
        {
            UNSCOPED_INFO( e.path << ": " << e.message );
        }
    }
    REQUIRE( s );
    const auto vy = std::ranges::find(
        s->variables, std::string_view{ "timeline.injection.orbit.vy" }, &dyn::TrajectoryVariable::path );
    REQUIRE( vy != s->variables.end() );
    const dyn::TrajectoryFlight f = fly( s->trajectory, false );
    const dyn::FlightEnd& end = f.arcs[0].end;
    const double half = ( end.epoch - t0 ).to_seconds();
    std::println(
        "  a symmetric orbit in the Earth and the Moon's axes: {} after {} iterations, vy {:.12f} km/s, half a "
        "revolution in {:.3f} h",
        pr::stop_name( s->stop ), s->iterations, vy->value, half / 3600.0 );
    CHECK( s->converged );
    CHECK( s->met );
    CHECK( vy->value > 2.3 );
    CHECK( vy->value < 2.5 );
    CHECK( half > 18.0 * 3600.0 );
    CHECK( half < 26.0 * 3600.0 );
}

// Spec 0032 section 11.4 (increment 6.16): the Jacobi constant.

// A coast of half a day in `lunar` from a state about the Earth-Moon barycentre in the Earth and the Moon's axes, near
// their L1 point (330 000 km from the barycentre), every value free and moved.
[[nodiscard]] dyn::TrajectoryDescription libration_coast( const Moves& m )
{
    const std::string at = "timeline.injection";
    const std::string o = at + ".orbit.";
    dyn::TrajectoryDescription t{ .name = "jacobi", .spacecraft = { .name = "sat" } };
    t.timeline.push_back(
        dyn::control_point(
            "injection", dyn::StateDescription{
                             .epoch = { .value = moved( epoch( "2026-01-03T00:00:00 TDB" ), move( m, at + ".epoch" ) ),
                                        .free = true },
                             .mass = free_at( m, at + ".mass", 500.0 ),
                             .orbit = dyn::CartesianOrbit{ .center = { .name = "EMB" },
                                                           .frame = { .name = "earth_moon" },
                                                           .x = free_at( m, o + "x", 330000.0 ),
                                                           .y = free_at( m, o + "y", 0.0 ),
                                                           .z = free_at( m, o + "z", 20000.0 ),
                                                           .vx = free_at( m, o + "vx", 0.0 ),
                                                           .vy = free_at( m, o + "vy", 0.25 ),
                                                           .vz = free_at( m, o + "vz", 0.0 ) } } ) );
    t.timeline.push_back(
        dyn::TimelineEntry{
            .name = "coast", .dynamics = { .name = "lunar" }, .end = lasting( m, "timeline.coast.end", 43200.0 ) } );
    return t;
}

[[nodiscard]] pr::ConstraintDescription jacobi_at( std::string name, pr::ArcEnd end, std::string_view axes )
{
    return pr::ConstraintDescription{ .name = std::move( name ),
                                      .function = pr::PointFunction::Jacobi,
                                      .axes = cfg::Ref< dyn::UniverseAxes >{ std::string{ axes } },
                                      .equal = 3.0,
                                      .at = pr::ArcPoint{ .arc = { "coast" }, .end = end } };
}

// (5) by hand from DE432s's Moon about the Earth at t and a state x about the Earth in ICRF: the axes' rows x along r,
// z along h = r x v, y = z x x, and their rate from the Moon's acceleration a (central differences of its velocity over
// 1 s): ẋ = ( v - ( x . v ) x ) / |r|, ż = ( ḣ - ( z . ḣ ) z ) / |h| with ḣ = r x a, ẏ = ż x x + z x ẋ; the state
// about the barycentre by the universe's gm, ω = |h| / |r|^2.
[[nodiscard]] double jacobi_by_hand( const Tdb& t, const lunorbit::Vec6d& x )
{
    using lunorbit::Vec3d;
    const lunorbit::Vec6d moon = moon_at( t );
    const Vec3d r = moon.head< 3 >();
    const Vec3d v = moon.tail< 3 >();
    const Vec3d a = ( moon_at( moved( t, 1.0 ) ).tail< 3 >() - moon_at( moved( t, -1.0 ) ).tail< 3 >() ) / 2.0;
    const Vec3d h = r.cross( v );
    const Vec3d h_dot = r.cross( a );
    const Vec3d ex = r.normalized();
    const Vec3d ez = h.normalized();
    const Vec3d ey = ez.cross( ex );
    const Vec3d ex_dot = ( v - ex.dot( v ) * ex ) / r.norm();
    const Vec3d ez_dot = ( h_dot - ez.dot( h_dot ) * ez ) / h.norm();
    const Vec3d ey_dot = ez_dot.cross( ex ) + ez.cross( ex_dot );
    lunorbit::Mat3d q;
    q.row( 0 ) = ex.transpose();
    q.row( 1 ) = ey.transpose();
    q.row( 2 ) = ez.transpose();
    lunorbit::Mat3d q_dot;
    q_dot.row( 0 ) = ex_dot.transpose();
    q_dot.row( 1 ) = ey_dot.transpose();
    q_dot.row( 2 ) = ez_dot.transpose();
    const double k = gm_moon / ( gm + gm_moon );
    const Vec3d r_b = x.head< 3 >() - k * r;
    const Vec3d v_b = x.tail< 3 >() - k * v;
    const Vec3d r_a = q * r_b;
    const Vec3d v_a = q * v_b + q_dot * r_b;
    const double omega = h.norm() / r.squaredNorm();
    const double r1 = x.head< 3 >().norm();
    const double r2 = ( x.head< 3 >() - r ).norm();
    return ( omega * omega * ( r_a[0] * r_a[0] + r_a[1] * r_a[1] ) + 2.0 * ( gm / r1 + gm_moon / r2 ) -
             v_a.squaredNorm() ) /
           ( omega * omega * r.squaredNorm() );
}

TEST_CASE(
    "Problem rows: the Jacobi constant in the Earth and the Moon's axes, by hand (spec 0032 increment 6.16)",
    "[problem][rows][lunar]" )
{
    // Section 11.4 (5) in the ephemerides: d and ω the Moon's of the moment, so that along a coast near L1 it moves
    // with the Moon's distance and the Sun's pull on it (this universe's `lunar` has the Moon's pull alone).
    const dyn::TrajectoryDescription t = libration_coast( {} );
    const pr::ProblemDescription p{ .name = "jacobi",
                                    .constraints = { jacobi_at( "start", pr::ArcEnd::Start, "earth_moon" ),
                                                     jacobi_at( "end", pr::ArcEnd::End, "earth_moon" ) } };
    const dyn::TrajectoryFlight flight = fly( t, false );
    const pr::ProblemRows r = rows_of( setup_of( p, t ), flight );
    const double start = row( r, "constraints.start" ).value;
    const double end = row( r, "constraints.end" ).value;
    const double start_by_hand = jacobi_by_hand( flight.arcs[0].start.epoch, flight.arcs[0].start.x );
    const double end_by_hand = jacobi_by_hand( flight.arcs[0].end.epoch, flight.arcs[0].end.x );
    std::println(
        "  the Jacobi constant near L1 in DE432s: {:.12f} at the start, {:.12f} after half a day; {:.1e} and {:.1e} "
        "from (5) by hand",
        start, end, start - start_by_hand, end - end_by_hand );
    CHECK( std::abs( start - start_by_hand ) < 1e-12 );
    CHECK( std::abs( end - end_by_hand ) < 1e-12 );
    CHECK( start > 3.0 );
    CHECK( start < 3.3 );
    CHECK( std::abs( end - start ) > 1e-6 ); // the ephemerides' C is no constant
}

TEST_CASE(
    "Problem rows: the Jacobi constant, the partials against central differences (spec 0032 increment 6.16)",
    "[problem][rows][lunar]" )
{
    // The epoch's column carries the Moon's motion through d, ω, the axes and the barycentre.
    const pr::ProblemDescription p{ .name = "jacobi",
                                    .constraints = { jacobi_at( "start", pr::ArcEnd::Start, "earth_moon" ),
                                                     jacobi_at( "end", pr::ArcEnd::End, "earth_moon" ) } };
    const std::map< std::string, double > steps{
        { "timeline.injection.epoch", 1.0 },     { "timeline.injection.mass", 0.1 },
        { "timeline.injection.orbit.x", 1.0 },   { "timeline.injection.orbit.y", 1.0 },
        { "timeline.injection.orbit.z", 1.0 },   { "timeline.injection.orbit.vx", 1e-5 },
        { "timeline.injection.orbit.vy", 1e-5 }, { "timeline.injection.orbit.vz", 1e-5 },
        { "timeline.coast.end", 1.0 },
    };
    check_partials( libration_coast, p, steps );
}

TEST_CASE( "Problem rows: the Jacobi constant's errors (spec 0032 increment 6.16)", "[problem][rows][lunar]" )
{
    const dyn::TrajectoryDescription t = libration_coast( {} );
    const auto refused = [&]( pr::ConstraintDescription c, std::string_view path, std::string_view message )
    {
        const pr::ProblemDescription p{ .name = "bad", .constraints = { std::move( c ) } };
        const auto s = pr::rows_setup( p, t, universe() );
        REQUIRE( !s );
        REQUIRE( s.error().size() == 1 );
        INFO( s.error()[0].path << ": " << s.error()[0].message );
        CHECK( s.error()[0].path == path );
        CHECK( s.error()[0].message.find( message ) != std::string::npos );
    };
    // Axes that do not turn with two bodies.
    const std::string_view turning = "the Jacobi constant is of axes that turn with two bodies, of date (type: "
                                     "rotating with a secondary, no epoch)";
    for ( const std::string_view axes : { "icrf", "date" } )
    {
        refused(
            jacobi_at( "c", pr::ArcEnd::Start, axes ), "constraints.c.axes",
            std::format( "{}, not {}", turning, axes ) );
    }
    // No body, and axes required.
    pr::ConstraintDescription with_body = jacobi_at( "c", pr::ArcEnd::Start, "earth_moon" );
    with_body.body = cfg::Ref< dyn::UniverseBody >{ "Earth" };
    refused( with_body, "constraints.c.body", "the function has no body" );
    pr::ConstraintDescription without_axes = jacobi_at( "c", pr::ArcEnd::Start, "earth_moon" );
    without_axes.axes.reset();
    refused( without_axes, "constraints.c", "the function depends on the axes" );
}

TEST_CASE(
    "Problem rows: an asymptote's function where the orbit is bound is an error (spec 0036 section 3)",
    "[problem][rows]" )
{
    namespace ri = pr::detail::rows_impl;
    const Tdb t = epoch( "2030-03-01T00:00:00 TDB" );
    const double nan = std::numeric_limits< double >::quiet_NaN();
    const auto bound = ri::hyperbola_at( "constraints.arrival", dyn::PointFunction::VInfinity, t, nan );
    REQUIRE_FALSE( bound );
    CHECK( bound.error().path == "constraints.arrival" );
    CHECK( bound.error().message.starts_with( "v_infinity at 2030-03-01T00:00:00" ) );
    CHECK( bound.error().message.ends_with( ": the orbit is bound about its body (C3 <= 0), it has no asymptote" ) );
    CHECK_FALSE( ri::hyperbola_at( "c", dyn::PointFunction::BDotR, t, std::numeric_limits< double >::infinity() ) );
    // A finite value, or a function that is defined where the orbit is bound, passes.
    CHECK( ri::hyperbola_at( "c", dyn::PointFunction::BDotR, t, 3000.0 ) );
    CHECK( ri::hyperbola_at( "c", dyn::PointFunction::C3, t, nan ) );
}

} // namespace
} // namespace lunorbit_unity_id
