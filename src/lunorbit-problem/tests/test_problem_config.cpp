// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Problem documents (lunorbit/problem/host/problem_config.hpp, scenario_problem.hpp; spec 0032 increment 4.3 part (a)).
#include <cmath>
#include <format>
#include <fstream>
#include <iterator>
#include <numbers>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/host/trajectory_config.hpp"
#include "lunorbit/dynamics/host/trajectory_description.hpp"
#include "lunorbit/dynamics/host/universe.hpp"
#include "lunorbit/dynamics/host/universe_config.hpp"
#include "lunorbit/host/config/codec.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/problem/host/problem_config.hpp"
#include "lunorbit/problem/host/scenario_problem.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/config.hpp"

namespace lunorbit_unity_id
{
namespace
{

namespace cfg = lunorbit::config;
namespace dyn = lunorbit::dynamics;
namespace pr = lunorbit::problem;
using Tdb = lunorbit::time_frames::Epoch< lunorbit::time_frames::TimeScale::TDB >;

constexpr double deg = std::numbers::pi / 180.0;

// The examples' universe (`reports/scenario-examples/earth.yaml`), read alone.
constexpr std::string_view earth = R"(schema_version: 1
kind: universe
name: earth
bodies:
  - name: Earth
    gm: 398600.4415 km^3/s^2
    radius: 6378.1363 km
  - name: Moon
    gm: 4902.8 km^3/s^2
  - name: Sun
    gm: 1.32712440018e11 km^3/s^2
spacecraft:
  - name: sat
    thrusters:
      - name: hall
        thrust: 46 mN
        specific_impulse: 1300 s
dynamics:
  - name: full
    center: Earth
    forces:
      - type: point_mass
        body: Earth
      - type: third_body
        body: Moon
)";

// The examples' raise (`reports/scenario-examples/raise.yaml`) and a kick after it.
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
      node: 0 deg
      argument_of_perigee: 0 deg
      true_anomaly: 0 deg
  - name: coast
    dynamics: full
    end: apogee
  - name: raise
    dynamics: full
    thrust:
      thruster: hall
      law: along_track
    end: 150 d in (90 d, 240 d) | 10 d
  - name: kick
    type: impulse
    delta_v: 10 m/s
    law: along_track
    thruster: hall
)";

// The examples' two-ended transfer (`reports/scenario-examples/two-ended.yaml`): a meeting at the match `meet`.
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
  - name: climb
    dynamics: full
    end: 60 d in (30 d, 90 d)
  - name: meet
    type: match
  - name: drift
    dynamics: full
    end: 20 d in (0 d, 60 d)
  - name: slot
    type: control
    epoch: 2030-07-01T00:00:00 TDB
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

// The example problem (`reports/scenario-examples/max-mass.yaml`, its node's axes named) with every relation, `mean`,
// an epoch and a long form.
constexpr std::string_view max_mass = R"(schema_version: 1
kind: problem
name: max-mass

objective: maximise mass @ raise.end

constraints:
  target_sma:    Earth.semi_major_axis = 7578 km @ raise.end | 100 m
  target_node:   Earth.node(icrf) = 30 deg @ raise.end | 0.01 deg
  stay_circular: Earth.eccentricity <= 0.002 @ raise.end
  perigee_floor: Earth.perigee_radius >= 6850 km over raise
  inclined:      mean Earth.inclination(icrf) in (52.9 deg, 53.1 deg) @ raise.end
  arrival:       epoch <= 2030-09-01T00:00:00 TDB @raise.end | 1 min
  dry:
    function: mass
    min: 520 kg
    at:
      arc: kick
      point: end

solver:
  max_iterations: 300
  update: damped_bfgs
)";

constexpr std::string_view slot = R"(schema_version: 1
kind: problem
name: slot
objective:
  goal: minimise
  function: epoch
  at: drift.start
  scale: 1 d
matching:
  elements: equinoctial
  tolerance: 1e-6
matches:
  - at: meet
    elements: cartesian
    position: 10 m
    velocity: 1 cm/s
    mass: 1 kg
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

[[nodiscard]] const dyn::TrajectoryDescription& trajectory( std::string_view text )
{
    static const dyn::TrajectoryDescription r = []
    {
        auto t = dyn::read_trajectory( raise, universe(), "raise.yaml" );
        REQUIRE( t );
        return *t;
    }();
    static const dyn::TrajectoryDescription two = []
    {
        auto t = dyn::read_trajectory( two_ended, universe(), "two-ended.yaml" );
        REQUIRE( t );
        return *t;
    }();
    return text == "raise" ? r : two;
}

[[nodiscard]] double tdb_seconds( std::string_view text )
{
    const auto e = cfg::Scalar< Tdb >::read( text );
    REQUIRE( e );
    return e.value_or( Tdb{} ).offset().to_seconds();
}

// The errors of a problem read, each as "source: path: message".
[[nodiscard]] std::vector< std::string > errors_of( std::string_view yaml, std::string_view t = "raise" )
{
    const auto p = pr::read_problem( yaml, universe(), trajectory( t ), "p.yaml" );
    REQUIRE_FALSE( p );
    std::vector< std::string > out;
    for ( const lunorbit::Error& e : p.error() )
    {
        out.push_back( std::format( "{}: {}: {}", e.source, e.path, e.message ) );
    }
    return out;
}

// A problem of the raise with one constraint, `c`, whose key starts at column 3 of line 4.
[[nodiscard]] std::string one( std::string_view c )
{
    return std::format( "schema_version: 1\nkind: problem\nname: p\nconstraints:\n  c: {}\n", c );
}

[[nodiscard]] std::string text_of( const char* path )
{
    std::ifstream in( path );
    return { std::istreambuf_iterator< char >( in ), std::istreambuf_iterator< char >() };
}

[[nodiscard]] const pr::ConstraintDescription& named( const pr::ProblemDescription& p, std::string_view name )
{
    for ( const pr::ConstraintDescription& c : p.constraints )
    {
        if ( c.name == name )
        {
            return c;
        }
    }
    FAIL( std::format( "no constraint {}", name ) );
    return p.constraints.front();
}

TEST_CASE( "Problem documents: the example read, written, read back (spec 0032 increment 4.3)", "[problem][config]" )
{
    const auto r = pr::read_problem( max_mass, universe(), trajectory( "raise" ), "max-mass.yaml" );
    if ( !r )
    {
        for ( const lunorbit::Error& e : r.error() )
        {
            UNSCOPED_INFO( std::format( "{}: {}: {}", e.source, e.path, e.message ) );
        }
    }
    REQUIRE( r );
    const pr::ProblemDescription& p = *r;
    CHECK( p.name == "max-mass" );
    REQUIRE( p.objective );
    const pr::ObjectiveDescription o = p.objective.value_or( pr::ObjectiveDescription{} );
    CHECK( o.goal == pr::Goal::Maximise );
    CHECK( o.function == pr::PointFunction::Mass );
    REQUIRE( o.at );
    CHECK( o.at.value_or( pr::ArcPoint{} ).arc.name == "raise" );
    CHECK( o.at.value_or( pr::ArcPoint{} ).end == pr::ArcEnd::End );
    CHECK_FALSE( o.body );
    CHECK_FALSE( o.scale );

    REQUIRE( p.constraints.size() == 7 );
    CHECK( p.constraints[0].name == "target_sma" ); // the file's order
    CHECK( p.constraints[6].name == "dry" );

    const pr::ConstraintDescription& sma = named( p, "target_sma" );
    CHECK( sma.function == pr::PointFunction::SemiMajorAxis );
    CHECK( sma.body.value_or( cfg::Ref< dyn::UniverseBody >{} ).name == "Earth" );
    CHECK( sma.equal == 7578.0 );
    CHECK( sma.tolerance == 0.1 );
    CHECK( sma.at.value_or( pr::ArcPoint{} ).arc.name == "raise" );

    const pr::ConstraintDescription& node = named( p, "target_node" );
    CHECK( node.axes.value_or( cfg::Ref< dyn::UniverseAxes >{} ).name == "icrf" );
    CHECK( std::abs( node.equal.value_or( 0.0 ) - 30.0 * deg ) < 1e-15 );
    CHECK( std::abs( node.tolerance.value_or( 0.0 ) - 0.01 * deg ) < 1e-18 );

    const pr::ConstraintDescription& circular = named( p, "stay_circular" );
    CHECK( circular.max == 0.002 );
    CHECK_FALSE( circular.min );
    CHECK_FALSE( circular.tolerance );

    const pr::ConstraintDescription& floor = named( p, "perigee_floor" );
    CHECK( floor.min == 6850.0 );
    CHECK_FALSE( floor.at );
    CHECK( floor.over.value_or( cfg::Ref< dyn::TimelineEntry >{} ).name == "raise" );

    const pr::ConstraintDescription& inclined = named( p, "inclined" );
    CHECK( inclined.mean );
    CHECK( std::abs( inclined.min.value_or( 0.0 ) - 52.9 * deg ) < 1e-15 );
    CHECK( std::abs( inclined.max.value_or( 0.0 ) - 53.1 * deg ) < 1e-15 );

    const pr::ConstraintDescription& arrival = named( p, "arrival" );
    CHECK( arrival.function == pr::PointFunction::Epoch );
    CHECK( arrival.max == tdb_seconds( "2030-09-01T00:00:00 TDB" ) );
    CHECK( arrival.tolerance == 60.0 );

    const pr::ConstraintDescription& dry = named( p, "dry" );
    CHECK( dry.function == pr::PointFunction::Mass );
    CHECK( dry.min == 520.0 );
    CHECK( dry.at.value_or( pr::ArcPoint{} ).arc.name == "kick" );

    CHECK( p.solver.max_iterations == 300 );
    CHECK( p.solver.update == pr::QuasiNewton::DampedBfgs );
    CHECK( p.solver.memory == 6 );
    CHECK_FALSE( p.matching );

    // Each constraint written as its canonical line, the long form too.
    const std::string written = pr::write_problem( p );
    INFO( written );
    CHECK( written.find( "objective: maximise mass @ raise.end" ) != std::string::npos );
    CHECK( written.find( "target_sma: Earth.semi_major_axis = 7578 km @ raise.end | 0.1 km" ) != std::string::npos );
    CHECK( written.find( "stay_circular: Earth.eccentricity <= 0.002 @ raise.end" ) != std::string::npos );
    CHECK( written.find( "perigee_floor: Earth.perigee_radius >= 6850 km over raise" ) != std::string::npos );
    CHECK( written.find( "inclined: mean Earth.inclination(icrf) in (" ) != std::string::npos );
    CHECK( written.find( "arrival: epoch <= 2030-09-01T00:00:00 TDB @ raise.end | 60 s" ) != std::string::npos );
    CHECK( written.find( "dry: mass >= 520 kg @ kick.end" ) != std::string::npos );
    const auto back = pr::read_problem( written, universe(), trajectory( "raise" ) );
    REQUIRE( back );
    CHECK( cfg::same( *back, p ) );
    CHECK( pr::write_problem( *back ) == written );
}

TEST_CASE(
    "Problem documents: the matching and the objective's long form (spec 0032 increment 4.3)", "[problem][config]" )
{
    const auto r = pr::read_problem( slot, universe(), trajectory( "two-ended" ), "slot.yaml" );
    REQUIRE( r );
    const pr::ProblemDescription& p = *r;
    const pr::ObjectiveDescription o = p.objective.value_or( pr::ObjectiveDescription{} );
    CHECK( o.goal == pr::Goal::Minimise );
    CHECK( o.function == pr::PointFunction::Epoch );
    CHECK( o.scale == 86'400.0 );
    REQUIRE( p.matching );
    const pr::MatchingDescription m = p.matching.value_or( pr::MatchingDescription{} );
    CHECK( m.elements == pr::MatchElements::Equinoctial );
    CHECK( m.tolerance == 1e-6 );
    CHECK( m.mass == 1e-3 );
    CHECK( m.epoch == 1e-3 );
    REQUIRE( p.matches.size() == 1 );
    const pr::MatchingDescription& at = p.matches.front();
    CHECK( at.at.value_or( cfg::Ref< dyn::TimelineEntry >{} ).name == "meet" );
    CHECK( at.elements == pr::MatchElements::Cartesian );
    CHECK( at.position == 0.01 );
    CHECK( at.velocity == 1e-5 );
    CHECK( at.mass == 1.0 );

    const std::string written = pr::write_problem( p );
    INFO( written );
    CHECK( written.find( "scale: 86400 s" ) != std::string::npos ); // a scale: the long form
    const auto back = pr::read_problem( written, universe(), trajectory( "two-ended" ) );
    REQUIRE( back );
    CHECK( cfg::same( *back, p ) );

    // A problem made in code, written and read back.
    const pr::ProblemDescription made{
        .name = "made",
        .objective = pr::ObjectiveDescription{ .goal = pr::Goal::Maximise,
                                               .function = pr::PointFunction::Mass,
                                               .at = pr::ArcPoint{ .arc = { "drift" }, .end = pr::ArcEnd::Start } },
        .constraints = { pr::ConstraintDescription{ .name = "high",
                                                    .function = pr::PointFunction::ApogeeRadius,
                                                    .body = cfg::Ref< dyn::UniverseBody >{ "Earth" },
                                                    .min = 7000.0,
                                                    .max = 7100.5,
                                                    .at = pr::ArcPoint{ .arc = { "climb" }, .end = pr::ArcEnd::End },
                                                    .tolerance = 1e-3 } },
        .matching = pr::MatchingDescription{ .position = 1e-3, .velocity = 1e-6 },
    };
    CHECK( pr::check_problem( made, trajectory( "two-ended" ), universe() ).empty() );
    const auto made_back = pr::read_problem( pr::write_problem( made ), universe(), trajectory( "two-ended" ) );
    REQUIRE( made_back );
    CHECK( cfg::same( *made_back, made ) );
}

TEST_CASE( "Problem documents: the lines' errors located (spec 0032 increment 4.3)", "[problem][config]" )
{
    using V = std::vector< std::string >;
    // The constraint's value starts at line 5, column 6.
    CHECK(
        errors_of( one( "Earth.semi_major_axs = 7578 km @ raise.end" ) ) ==
        V{ "p.yaml:5:12: constraints.c: unknown choice 'semi_major_axs' (one of: semi_major_axis, eccentricity, "
           "perigee_radius, apogee_radius, inclination, node, argument_of_perigee, argument_of_latitude, true_anomaly, "
           "radius, speed, x, y, z, vx, vy, vz, radial_velocity, mass, epoch, longitude, latitude, height, elevation, "
           "azimuth, range, range_rate, "
           "above_mask, clearance, jacobi, c3, v_infinity, b_dot_r, b_dot_t, incoming_right_ascension, "
           "incoming_declination, "
           "outgoing_right_ascension, outgoing_declination, flight_path_angle, delta_v, light, penumbra, umbra, beta, "
           "right_ascension, declination); did you mean "
           "'semi_major_axis'?" } );
    CHECK(
        errors_of( one( "Earth.eccentricity < = 0.002 @ raise.end" ) ) ==
        V{ "p.yaml:5:25: constraints.c: expected '<=' (no space inside)" } );
    CHECK(
        errors_of( one( "Earth.semi_major_axis = 7578 km" ) ) ==
        V{ "p.yaml:5:37: constraints.c: expected the place, '@ ARC.start', '@ ARC.end', '@ CONTROL' or 'over ARC', "
           "found the end" } );
    CHECK(
        errors_of( one( "Earth.semi_major_axis = 7578 km @ raise.middle" ) ) ==
        V{ "p.yaml:5:46: constraints.c: unknown choice 'middle' (one of: start, end)" } );
    CHECK(
        errors_of( one( "Earth.semi_major_axis in (7000 km 7100 km) @ raise.end" ) ) ==
        V{ "p.yaml:5:40: constraints.c: expected ',' between the bounds, found '7100 km) @ raise.end'" } );
    CHECK(
        errors_of( one( "Earth.semi_major_axis = 7578 km @ raise.end | 100 m extra" ) ) ==
        V{ "p.yaml:5:58: constraints.c: expected '| TOLERANCE' or the end of the constraint, found 'extra'" } );
    CHECK( errors_of( one( "Earth.semi_major_axis = 7578 @ raise.end" ) )
               .front()
               .starts_with( "p.yaml:5:30: constraints.c: " ) );
    CHECK( errors_of( one( "mass >= 2030-01-01T00:00:00 TDB @ raise.end" ) )
               .front()
               .starts_with( "p.yaml:5:14: constraints.c: " ) );
    CHECK( errors_of( one( "epoch <= 9800.5 @ raise.end" ) )
               .front()
               .starts_with(
                   "p.yaml:5:15: constraints.c: '9800.5' "
                   "is not an epoch in TDB" ) );
    CHECK(
        errors_of( "schema_version: 1\nkind: problem\nname: p\nobjective: maximize mass @ raise.end\n" ) ==
        V{ "p.yaml:4:12: objective: unknown choice 'maximize' (one of: minimise, maximise); did you mean "
           "'maximise'?" } );
    CHECK(
        errors_of( "schema_version: 1\nkind: problem\nname: p\nobjective: maximise mass @ raise\n" ) ==
        V{ "p.yaml:4:12: objective.at: raise is an arc: its points are raise.start and raise.end (section 12.2)" } );
    // Spec 0036 section 4: delta_v without a point, the impulses' sum, read and written back; another function needs
    // its point.
    const auto sum = pr::read_problem(
        "schema_version: 1\nkind: problem\nname: p\nobjective: minimise delta_v\n", universe(), trajectory( "raise" ),
        "p.yaml" );
    REQUIRE( sum );
    CHECK_FALSE( sum->objective.value_or( pr::ObjectiveDescription{} ).at );
    CHECK( sum->objective.value_or( pr::ObjectiveDescription{} ).function == pr::PointFunction::DeltaV );
    CHECK( pr::write_problem( *sum ).find( "objective: minimise delta_v\n" ) != std::string::npos );
    CHECK(
        errors_of( "schema_version: 1\nkind: problem\nname: p\nobjective: maximise mass\n" ) ==
        V{ "p.yaml:4:12: objective: the objective's point: '@ ARC.start', '@ ARC.end' or '@ CONTROL' (delta_v "
           "alone has none: the sum over the impulses)" } );
    // An impulse's delta_v at its point, in its unit.
    const auto kick =
        pr::read_problem( one( "delta_v <= 100 m/s @ kick.end" ), universe(), trajectory( "raise" ), "p.yaml" );
    REQUIRE( kick );
    CHECK( std::abs( kick->constraints[0].max.value_or( 0.0 ) - 0.1 ) < 1e-15 );
    // A long form's value in its function's unit, its error at its key.
    CHECK( errors_of( one( "\n    function: radius\n    min: 7000 s\n    at: raise.end" ) )
               .front()
               .starts_with( "p.yaml:7:10: constraints.c.min: " ) );
}

TEST_CASE( "Problem documents: the keyed list's errors (spec 0032 increment 4.3)", "[problem][config]" )
{
    using V = std::vector< std::string >;
    CHECK(
        errors_of(
            "schema_version: 1\nkind: problem\nname: p\nconstraints:\n  - Earth.radius >= 7000 km @ raise.end\n" ) ==
        V{ "p.yaml:4:1: constraints: expected a mapping from names to Constraints, got a sequence" } );
    CHECK( errors_of(
               "schema_version: 1\nkind: problem\nname: p\nconstraints:\n  1st: Earth.radius >= 7000 km @ raise.end\n" )
               .front()
               .starts_with( "p.yaml:5:3: constraints.1st: '1st' is not a name" ) );
    CHECK(
        errors_of(
            "schema_version: 1\nkind: problem\nname: p\nconstraints:\n  c: Earth.radius >= 7000 km @ raise.end\n"
            "  c: Earth.radius <= 8000 km @ raise.end\n" ) ==
        V{ "p.yaml:6:3: constraints.c: duplicate name 'c' (the first at line 5)" } );
}

TEST_CASE( "Problem documents: the checks' errors located (spec 0032 increment 4.3)", "[problem][config]" )
{
    using V = std::vector< std::string >;
    const std::string at = "p.yaml:5:6: constraints.c";
    CHECK(
        errors_of( one( "Earth.semi_major_axis = 7578 km @ rase.end" ) ) ==
        V{ at + ".at: no Arc named 'rase' (defined: coast, raise, kick); did you mean 'raise'?" } );
    CHECK( errors_of( one( "\n    function: radius\n    min: 7000 km\n    at:\n      arc: rase\n      point: end" ) )
               .front()
               .starts_with( "p.yaml:9:12: constraints.c.at.arc: no TimelineEntry named 'rase'" ) );
    CHECK(
        errors_of( one( "semi_major_axis = 7578 km @ raise.end" ) ) ==
        V{ at + ": the function is of an orbit about a body: write it as BODY.FUNCTION" } );
    CHECK( errors_of( one( "Earth.mass >= 500 kg @ raise.end" ) ) == V{ at + ".body: the function has no body" } );
    CHECK(
        pr::read_problem( one( "Moon.radius >= 7000 km @ raise.end" ), universe(), trajectory( "raise" ), "p.yaml" )
            .has_value() ); // about the Moon (section 9.4)
    CHECK(
        errors_of( one( "mean Moon.semi_major_axis >= 7000 km @ raise.end" ) ) ==
        V{ at + ".mean: a mean about Moon, not the centre of the point's dynamics, Earth: the mean is a coasting "
                "flight in that dynamics, about its centre" } );
    CHECK( errors_of( one( "Mars.radius >= 7000 km @ raise.end" ) )
               .front()
               .starts_with( at + ".body: no Body named 'Mars'" ) );
    CHECK(
        errors_of( one( "Earth.node = 30 deg @ raise.end" ) ) ==
        V{ at + ": the function depends on the axes: name them, as FUNCTION(icrf) or the universe's" } );
    CHECK(
        errors_of( one( "Earth.radius(icrf) >= 7000 km @ raise.end" ) ) ==
        V{ at + ".axes: the function does not depend on the axes: leave them out" } );
    CHECK( errors_of( one( "Earth.node(geo) = 30 deg @ raise.end" ) )
               .front()
               .starts_with( at + ".axes: no Axes named 'geo'" ) );
    CHECK(
        errors_of( one( "mean Earth.radius >= 7000 km @ raise.end" ) ) ==
        V{ at + ".mean: the function has no mean: only the elements do" } );
    CHECK(
        errors_of( one( "Earth.height(icrf) >= 300 km @ raise.end" ) ) ==
        V{ at + ".axes: the place over Earth is in its body-fixed axes: name axes of type body_fixed and body Earth",
           at + ".body: the place over Earth is geodetic on its ellipsoid: give the body its shape (equatorial_radius "
                "and flattening), or the universe's constants a kernel with its radii" } );
    CHECK(
        errors_of( one( "Earth.radius >= 7000 km over kick" ) ) ==
        V{ at + ".over: kick is an impulse, an instant: use @ kick.start or .end" } );
    CHECK(
        errors_of( one( "Earth.radius in (7100 km, 7000 km) @ raise.end" ) ) ==
        V{ at + ": its minimum is above its maximum" } );
    CHECK(
        errors_of( one( "Earth.radius in ( , ) @ raise.end" ) ) ==
        V{ at + ": no relation: '=', '<=', '>=' or 'in ( MIN, MAX )'" } );
    CHECK(
        errors_of( one( "Earth.radius = 7000 km @ raise.end | 0 m" ) ) ==
        V{ at + ".tolerance: a tolerance is above 0" } );
    CHECK(
        errors_of(
            one( "\n    function: radius\n    body: Earth\n    equal: 7000 km\n    max: 7100 km\n    at: "
                 "raise.end" ) ) ==
        V{ "p.yaml:5:3: constraints.c: both a value and bounds: a constraint is '=' or within its bounds" } );
    CHECK(
        errors_of(
            one( "\n    function: radius\n    body: Earth\n    min: 7000 km\n    at: raise.end\n    over: raise" ) ) ==
        V{ "p.yaml:5:3: constraints.c: both 'at' and 'over': a constraint holds at a point or over an arc" } );
    CHECK(
        errors_of( "schema_version: 1\nkind: problem\nname: p\nobjective: maximise Earth.mass @ raise.end\n" ) ==
        V{ "p.yaml:4:12: objective.body: the function has no body" } );

    // The meetings: the matching required, its keys those of its elements, a `matches` entry at a meeting.
    const std::string head = "schema_version: 1\nkind: problem\nname: p\n";
    CHECK(
        errors_of( head, "two-ended" ) ==
        V{ "p.yaml: matching: the trajectory has meetings (the first at meet): give the matching's tolerances" } );
    CHECK(
        errors_of( head + "matching:\n  elements: cartesian\n  position: 1 m\n", "two-ended" ) ==
        V{ "p.yaml:4:1: matching: Cartesian elements' tolerances: give 'position' and 'velocity'" } );
    CHECK(
        errors_of( head + "matching:\n  elements: equinoctial\n  position: 1 m\n  tolerance: 1e-6\n", "two-ended" ) ==
        V{ "p.yaml:4:1: matching: 'position' and 'velocity' are the Cartesian elements'; equinoctial ones take "
           "'tolerance'" } );
    CHECK(
        errors_of( head + "matching:\n  at: meet\n  elements: equinoctial\n  tolerance: 1e-6\n", "two-ended" ) ==
        V{ "p.yaml:5:7: matching.at: 'at' names a meeting in an entry of 'matches' only" } );
    CHECK(
        errors_of(
            head + "matching:\n  elements: equinoctial\n  tolerance: 1e-6\nmatches:\n  - at: injection\n"
                   "    elements: equinoctial\n    tolerance: 1e-7\n",
            "two-ended" ) ==
        V{ "p.yaml:8:9: matches[0].at: no meeting there: a match or a state that a flight reaches" } );
}

TEST_CASE( "Problem documents: a control point's name as a point (spec 0032 increment 7.3)", "[problem][config]" )
{
    using V = std::vector< std::string >;
    const std::string head = "schema_version: 1\nkind: problem\nname: p\n";
    const std::string matching = "matching:\n  elements: equinoctial\n  tolerance: 1e-6\n";

    // In a line its name alone, in the long form `point: state`; written back as the name.
    const auto p = pr::read_problem(
        head + "objective: maximise mass @ slot\n" + matching +
            "constraints:\n  low: Earth.radius >= 7000 km @slot\n  from:\n    function: mass\n    min: 900 kg\n"
            "    at:\n      arc: injection\n      point: state\n",
        universe(), trajectory( "two-ended" ), "p.yaml" );
    REQUIRE( p );
    const pr::ArcPoint objective = p->objective.value_or( pr::ObjectiveDescription{} ).at.value_or( pr::ArcPoint{} );
    CHECK( objective.arc.name == "slot" );
    CHECK( objective.end == pr::ArcEnd::State );
    const pr::ArcPoint from = named( *p, "from" ).at.value_or( pr::ArcPoint{} );
    CHECK( from.arc.name == "injection" );
    CHECK( from.end == pr::ArcEnd::State );
    const std::string written = pr::write_problem( *p );
    INFO( written );
    CHECK( written.find( "objective: maximise mass @ slot\n" ) != std::string::npos );
    CHECK( written.find( "low: Earth.radius >= 7000 km @ slot\n" ) != std::string::npos );
    CHECK( written.find( "from: mass >= 900 kg @ injection\n" ) != std::string::npos );
    const auto back = pr::read_problem( written, universe(), trajectory( "two-ended" ) );
    REQUIRE( back );
    CHECK( cfg::same( *back, *p ) );

    // What is no such point: a match, an arc, an unknown name; an impulse's delta_v.
    const auto errors = [&]( std::string_view c )
    { return errors_of( head + matching + std::format( "constraints:\n  c: {}\n", c ), "two-ended" ); };
    const std::string at = "p.yaml:8:6: constraints.c";
    CHECK(
        errors( "mass >= 900 kg @ meet" ) ==
        V{ at + ".at: meet is a match, where two arcs meet: name one's point, ARC.start or ARC.end (section 12.2)" } );
    CHECK(
        errors( "mass >= 900 kg @ drift" ) ==
        V{ at + ".at: drift is an arc: its points are drift.start and drift.end (section 12.2)" } );
    CHECK(
        errors( "mass >= 900 kg @ slit" ) ==
        V{ at + ".at: no control point named 'slit' (defined: injection, slot); did you mean 'slot'?" } );
    CHECK(
        errors( "mass >= 900 kg @ slot.start" ) ==
        V{ at + ".at: slot is a control point, not an arc: its state is the point 'slot' (section 12.2)" } );
    CHECK(
        errors( "mass >= 900 kg @ slot.state" ) ==
        V{ "p.yaml:8:28: constraints.c: unknown choice 'state' (one of: start, end); did you mean 'start'?" } );
    CHECK(
        errors( "delta_v <= 1 m/s @ slot" ) ==
        V{ at + ".at: delta_v is an impulse's: slot is a control point (@ IMPULSE.end)" } );
}

TEST_CASE( "Problem documents: a change between two points (spec 0032 increment 7.4)", "[problem][config]" )
{
    using V = std::vector< std::string >;
    const std::string head = "schema_version: 1\nkind: problem\nname: p\n";
    const std::string matching = "matching:\n  elements: equinoctial\n  tolerance: 1e-6\n";

    // The line and the long form, an epoch's values durations, an epoch without `since` an epoch still.
    const auto p = pr::read_problem(
        head + matching +
            "constraints:\n  time: epoch <= 2.5 h @ slot since injection | 1 s\n"
            "  lift: Earth.radius in (-1 km, 1 km) @ climb.end since climb.start\n"
            "  used:\n    function: epoch\n    equal: 30 min\n    at: climb.end\n    since:\n      arc: injection\n"
            "      point: state\n"
            "  late: epoch <= 2026-01-03T00:00:00 TDB @ slot\n",
        universe(), trajectory( "two-ended" ), "p.yaml" );
    REQUIRE( p );
    const pr::ConstraintDescription time = named( *p, "time" );
    CHECK( time.max == std::optional{ 9000.0 } );
    CHECK( time.tolerance == std::optional{ 1.0 } );
    const pr::ArcPoint from = time.since.value_or( pr::ArcPoint{} );
    CHECK( from.arc.name == "injection" );
    CHECK( from.end == pr::ArcEnd::State );
    const pr::ArcPoint lift = named( *p, "lift" ).since.value_or( pr::ArcPoint{} );
    CHECK( lift.arc.name == "climb" );
    CHECK( lift.end == pr::ArcEnd::Start );
    CHECK( named( *p, "used" ).equal == std::optional{ 1800.0 } );
    CHECK( !named( *p, "late" ).since );
    const std::string written = pr::write_problem( *p );
    INFO( written );
    CHECK( written.find( "time: epoch <= 9000 s @ slot since injection | 1 s\n" ) != std::string::npos );
    CHECK( written.find( "lift: Earth.radius in (-1 km, 1 km) @ climb.end since climb.start\n" ) != std::string::npos );
    CHECK( written.find( "used: epoch = 1800 s @ climb.end since injection\n" ) != std::string::npos );
    CHECK( written.find( "late: epoch <= 2026-01-03T00:00:00" ) != std::string::npos );
    const auto back = pr::read_problem( written, universe(), trajectory( "two-ended" ) );
    REQUIRE( back );
    CHECK( cfg::same( *back, *p ) );

    const auto errors = [&]( std::string_view c )
    { return errors_of( head + matching + std::format( "constraints:\n  c: {}\n", c ), "two-ended" ); };
    const std::string at = "p.yaml:8:6: constraints.c";
    CHECK(
        errors( "mass >= 0 kg @ slot since slit" ) ==
        V{ at + ".since: no control point named 'slit' (defined: injection, slot); did you mean 'slot'?" } );
    CHECK(
        errors( "mass >= 0 kg @ slot since meet" ) ==
        V{ at +
           ".since: meet is a match, where two arcs meet: name one's point, ARC.start or ARC.end (section 12.2)" } );
    CHECK(
        errors( "mass >= 0 kg @ slot since" ) ==
        V{ "p.yaml:8:31: constraints.c: expected a point after 'since', ARC.start, ARC.end or a control point's name, "
           "found the end" } );
    CHECK(
        errors( "Earth.radius >= 0 km over climb since injection" ) ==
        V{ "p.yaml:8:38: constraints.c: a change is between two points, '@ POINT since POINT', not over an arc" } );
    CHECK(
        errors_of(
            head + matching +
                "constraints:\n  c:\n    function: radius\n    body: Earth\n    min: 0 km\n    over: climb\n"
                "    since: injection\n",
            "two-ended" ) ==
        V{ "p.yaml:13:12: constraints.c.since: a change is between two points: 'since' goes with 'at'" } );
}

TEST_CASE( "Problem documents: places over an arc and the place rounds (spec 0032 increment 4.5)", "[problem][config]" )
{
    constexpr std::string_view text = R"(schema_version: 1
kind: problem
name: places
constraints:
  floor: Earth.perigee_radius >= 6850 km over raise
  coarse:
    function: radius
    body: Earth
    min: 6800 km
    over: raise
    places: 2
solver:
  place_rounds: 3
  feasible_first: true
  arrival_margin: 5 %
)";
    const auto r = pr::read_problem( text, universe(), trajectory( "raise" ), "places.yaml" );
    REQUIRE( r );
    const pr::ProblemDescription& p = *r;
    CHECK_FALSE( named( p, "floor" ).places );
    CHECK( named( p, "coarse" ).places == 2.0 );
    CHECK( p.solver.place_rounds == 3 );
    CHECK( pr::ProblemDescription{}.solver.place_rounds == 2 );
    CHECK( p.solver.feasible_first );
    CHECK_FALSE( pr::ProblemDescription{}.solver.feasible_first );
    // Spec 0041 (5): the arrival out of a coast, a ratio within [ 0, 0.25 ].
    CHECK( p.solver.arrival_margin == 0.05 );
    CHECK( pr::ProblemDescription{}.solver.arrival_margin == 0.0 );
    std::string wide{ text };
    wide.replace( wide.find( "5 %" ), 3, "0.3" );
    const auto refused = pr::read_problem( wide, universe(), trajectory( "raise" ), "places.yaml" );
    REQUIRE_FALSE( refused );
    CHECK( refused.error().front().message.starts_with( "'0.3' must be at most 0.25" ) );

    // The places in the long form alone.
    const std::string written = pr::write_problem( p );
    INFO( written );
    CHECK( written.find( "floor: Earth.perigee_radius >= 6850 km over raise" ) != std::string::npos );
    CHECK( written.find( "    places: 2\n" ) != std::string::npos );
    CHECK( written.find( "  place_rounds: 3\n" ) != std::string::npos );
    CHECK( written.find( "  feasible_first: true\n" ) != std::string::npos );
    CHECK( written.find( "  arrival_margin: 0.05\n" ) != std::string::npos );
    const auto back = pr::read_problem( written, universe(), trajectory( "raise" ) );
    REQUIRE( back );
    CHECK( cfg::same( *back, p ) );

    // The checks.
    using V = std::vector< std::string >;
    CHECK(
        errors_of( one( "mass >= 500 kg over raise" ) ) ==
        V{ "p.yaml:5:6: constraints.c.over: the mass and the epoch are monotonic along an arc: state them at its "
           "ends" } );
    CHECK(
        errors_of(
            one( "\n    function: radius\n    body: Earth\n    min: 7000 km\n    at: raise.end\n    places: 4" ) ) ==
        V{ "p.yaml:10:13: constraints.c.places: places are an arc's: a constraint over an arc has them" } );
    CHECK( errors_of(
               one( "\n    function: radius\n    body: Earth\n    min: 7000 km\n    over: raise\n    places: 0.5" ) )
               .front()
               .starts_with( "p.yaml:10:13: constraints.c.places: " ) );
    CHECK( errors_of( "schema_version: 1\nkind: problem\nname: p\nsolver:\n  place_rounds: -1\n" )
               .front()
               .starts_with( "p.yaml:5:17: solver.place_rounds: " ) );
}

TEST_CASE(
    "Problem documents: the lines written in their units as read (spec 0032 increment 4.7)", "[problem][config]" )
{
    const auto tree = cfg::parse_yaml( max_mass, "p.yaml" );
    REQUIRE( tree );
    cfg::ReadContext c{ .file = "p.yaml" };
    auto p = pr::detail::problem_config_impl::read_checked( *tree, universe(), trajectory( "raise" ), c );
    REQUIRE( p );
    CHECK( c.texts.at( "constraints.target_node" ) == "Earth.node(icrf) = 30 deg @ raise.end | 0.01 deg" );

    // Unchanged: as read (`@raise.end` keeps its spelling).
    const std::string same_text = cfg::emit_yaml( cfg::write_document( *p, 1, &c.texts ) );
    CHECK( same_text.find( "  arrival: epoch <= 2030-09-01T00:00:00 TDB @raise.end | 1 min\n" ) != std::string::npos );
    CHECK(
        same_text.find( "  target_sma: Earth.semi_major_axis = 7578 km @ raise.end | 100 m\n" ) != std::string::npos );

    // Changed: in their units, the tolerance in the shorter of the line's.
    for ( pr::ConstraintDescription& k : p->constraints )
    {
        if ( k.name == "target_sma" )
        {
            k.equal = 7600.0;
        }
        else if ( k.name == "target_node" )
        {
            k.equal = 31.0 * deg;
        }
        else if ( k.name == "arrival" )
        {
            k.tolerance = 120.0;
        }
    }
    const std::string out = cfg::emit_yaml( cfg::write_document( *p, 1, &c.texts ) );
    CHECK( out.find( "  target_sma: Earth.semi_major_axis = 7600 km @ raise.end | 100 m\n" ) != std::string::npos );
    CHECK( out.find( "  target_node: Earth.node(icrf) = 31 deg @ raise.end | 0.01 deg\n" ) != std::string::npos );
    CHECK( out.find( "  arrival: epoch <= 2030-09-01T00:00:00 TDB @ raise.end | 2 min\n" ) != std::string::npos );
    const auto back = pr::read_problem( out, universe(), trajectory( "raise" ), "p.yaml" );
    REQUIRE( back );
    CHECK( cfg::same( *back, *p ) );
}

TEST_CASE( "Problem documents: the committed schema is current (spec 0032 increment 4.3)", "[problem][config]" )
{
    const std::string schema = pr::problem_schema();
    INFO( "regenerate: lunorbit_print_problem_schema > schema/problem.schema.json" );
    CHECK( text_of( LUNORBIT_PROBLEM_SCHEMA_PATH ) == schema );
    CHECK( schema.find( R"("const": "problem")" ) != std::string::npos );
    CHECK( schema.find( R"("propertyNames")" ) != std::string::npos );
    CHECK( schema.find( R"("limited_bfgs")" ) != std::string::npos );
}

} // namespace
} // namespace lunorbit_unity_id
