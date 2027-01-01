// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// A law from a design (lunorbit/problem/host/design_law.hpp; spec 0032 increment 4.9 part (c)): an averaged design's
// law, duration and fraction for a trajectory's arc, the designs the flight cannot fly refused; a small raise solved as
// a scenario from the design's law against spec 0030's full_shooting from the same start (seconds); the three days'
// raise the same, a regression test; the small raise with the engine off in the shadow, flown and solved as a scenario
// against flown_transfer's engine and full_shooting (spec 0041 test 5).
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <format>
#include <limits>
#include <numbers>
#include <print>
#include <span>
#include <string>
#include <string_view>
#include <utility>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/averaged.hpp"
#include "lunorbit/dynamics/elements.hpp"
#include "lunorbit/dynamics/host/equinoctial_means.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/trajectory_description.hpp"
#include "lunorbit/dynamics/host/trajectory_flight.hpp"
#include "lunorbit/dynamics/host/universe.hpp"
#include "lunorbit/dynamics/host/universe_config.hpp"
#include "lunorbit/host/config/adjustable.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/problem/host/collocation.hpp"
#include "lunorbit/problem/host/design_law.hpp"
#include "lunorbit/problem/host/full_shooting.hpp"
#include "lunorbit/problem/host/scenario_problem.hpp"
#include "lunorbit/problem/host/scenario_solve.hpp"
#include "lunorbit/problem/host/transfer.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/epoch_text.hpp"

namespace lunorbit_unity_id
{
namespace
{

namespace cfg = lunorbit::config;
namespace dyn = lunorbit::dynamics;
namespace pr = lunorbit::problem;
namespace tf = lunorbit::time_frames;
using Tdb = tf::Epoch< tf::TimeScale::TDB >;

constexpr double mu = 398600.4415;
constexpr double deg = std::numbers::pi / 180.0;
constexpr double radius = 6378.137;
constexpr double earth_j2 = 1.0826359e-3;
constexpr double mass = 150.0;
constexpr double hour = 3600.0;

// Spec 0030's raises: the Earth with J2 about ICRF's pole, a thruster of 15 mN and 1500 s.
constexpr std::string_view universe_text = R"(schema_version: 1
kind: universe
name: earth
bodies:
  - name: Earth
    gm: 398600.4415 km^3/s^2
    radius: 6378.137 km
    j2: 1.0826359e-3
spacecraft:
  - name: sat
    thrusters:
      - name: hall
        thrust: 15 mN
        specific_impulse: 1500 s
dynamics:
  - name: j2
    center: Earth
    forces:
      - type: point_mass
        body: Earth
      - type: zonal_j2
        body: Earth
)";

[[nodiscard]] const dyn::UniverseDescription& universe()
{
    static const dyn::UniverseDescription u = []
    {
        auto r = dyn::read_universe( universe_text, "earth.yaml" );
        REQUIRE( r );
        auto resolved = dyn::resolve_universe( *r );
        REQUIRE( resolved );
        return *resolved;
    }();
    return u;
}

[[nodiscard]] const dyn::Model& j2_model()
{
    static const dyn::Model m = []
    {
        auto d = dyn::model_description( universe(), "j2" );
        REQUIRE( d );
        auto built = dyn::build( std::move( *d ) );
        REQUIRE( built );
        return std::move( *built );
    }();
    return m;
}

[[nodiscard]] Tdb epoch0()
{
    return tf::parse_epoch< tf::TimeScale::TDB >( "2026-01-02T00:00:00 TDB" ).value();
}

// Spec 0030's design: 500 km and 53 deg to the target at 15 mN, 1500 s and 150 kg, the engine on for 80 % of each
// revolution about the nodes, the eccentricity free (the problem's catalogue has e, whose row is not smooth at 0).
[[nodiscard]] pr::TransferSetup raise_setup( double da, double di, std::size_t nodes )
{
    const double t = std::tan( 26.5 * deg );
    pr::TransferSetup s{ .model = { .mu = mu,
                                    .j2 = earth_j2,
                                    .radius = radius,
                                    .thrust = 1.5e-5,
                                    .exhaust = 9.80665e-3 * 1500.0,
                                    .samples = 32,
                                    .fraction = 0.8 },
                         .target = { .a = radius + 500.0 + da,
                                     .e = std::numeric_limits< double >::quiet_NaN(),
                                     .i = ( 53.0 + di ) * deg },
                         .nodes = nodes };
    s.x0 << radius + 500.0, 0.0, 0.0, t * std::cos( 30.0 * deg ), t * std::sin( 30.0 * deg ), mass;
    return s;
}

// The arc `raise` from the design's start at the true longitude given (its osculating state, as Keplerian elements in
// ICRF), with the design's law and fraction, its duration free.
[[nodiscard]] dyn::TrajectoryDescription raise_trajectory( const pr::DesignLaw& d, const lunorbit::Vec6d& x )
{
    const dyn::Elements< double > el = dyn::elements( x, mu );
    const double e = std::hypot( el.ex, el.ey );
    const double omega = std::atan2( el.ey, el.ex );
    const dyn::TimelineEntry start = dyn::control_point(
        "start", dyn::StateDescription{ .epoch = { .value = epoch0(), .free = false },
                                        .mass = cfg::fixed( mass ),
                                        .orbit = dyn::KeplerianOrbit{ .center = { .name = "Earth" },
                                                                      .frame = { .name = "icrf" },
                                                                      .semi_major_axis = cfg::fixed( el.a ),
                                                                      .eccentricity = cfg::fixed( e ),
                                                                      .inclination = cfg::fixed( el.i ),
                                                                      .node = cfg::fixed( el.raan ),
                                                                      .argument_of_perigee = cfg::fixed( omega ),
                                                                      .true_anomaly = cfg::fixed( el.u - omega ) } } );
    dyn::TimelineEntry a{ .name = "raise", .dynamics = { .name = "j2" } };
    a.end = dyn::EndCondition{ .duration = cfg::Adjustable<>{ .value = d.duration, .free = true, .scale = hour } };
    a.thrust = dyn::ArcThrust{ .thruster = { .name = "hall" },
                               .law = d.law,
                               .fraction = cfg::fixed( d.fraction ),
                               .axes = cfg::Ref< dyn::UniverseAxes >{ .name = "icrf" } };
    if ( d.eclipses )
    {
        a.thrust->eclipses = dyn::ArcEclipses::Coast; // spec 0041 2.6
    }
    return dyn::TrajectoryDescription{ .name = "raise", .spacecraft = { .name = "sat" }, .timeline = { start, a } };
}

// The target's mean a and i at the arc's end, the least time.
[[nodiscard]] pr::ProblemDescription raise_problem( const pr::TransferTarget& target )
{
    const pr::ArcPoint end{ .arc = { "raise" }, .end = pr::ArcEnd::End };
    pr::ProblemDescription p{
        .name = "raise",
        .objective =
            pr::ObjectiveDescription{
                .goal = pr::Goal::Minimise, .function = pr::PointFunction::Epoch, .at = end, .scale = hour },
        .constraints = { pr::ConstraintDescription{ .name = "a",
                                                    .function = pr::PointFunction::SemiMajorAxis,
                                                    .body = cfg::Ref< dyn::UniverseBody >{ "Earth" },
                                                    .mean = true,
                                                    .equal = target.a,
                                                    .at = end },
                         pr::ConstraintDescription{ .name = "i",
                                                    .function = pr::PointFunction::Inclination,
                                                    .body = cfg::Ref< dyn::UniverseBody >{ "Earth" },
                                                    .axes = cfg::Ref< dyn::UniverseAxes >{ "icrf" },
                                                    .mean = true,
                                                    .equal = target.i,
                                                    .at = end } }
    };
    p.solver.optimality = 1e-5;
    p.solver.threads = 12;
    return p;
}

[[nodiscard]] double variable( const pr::ScenarioSolution& s, std::string_view path )
{
    const auto at = std::ranges::find( s.variables, path, &dyn::TrajectoryVariable::path );
    REQUIRE( at != s.variables.end() );
    return at->value;
}

// The design solved, its law as a scenario's arc solved for the target, and full_shooting from the same start: the
// durations and the arrivals' mean a compared.
void compare( double da, double di, std::size_t nodes, std::size_t intervals, double longitude )
{
    const pr::TransferSetup s = raise_setup( da, di, nodes );
    const auto design = pr::collocated_transfer( pr::CollocationSetup{ .transfer = s, .intervals = intervals } );
    REQUIRE( design );
    REQUIRE( design->sqp.met );
    const auto law = pr::design_law( s, *design, cfg::Ref< dyn::UniverseAxes >{ "icrf" }, true );
    REQUIRE( law );
    const auto f = j2_model().dynamics();
    const auto start =
        dyn::coasting_state( f, epoch0(), lunorbit::Vec< double, 5 >{ s.x0.head< 5 >() }, longitude, mu );
    REQUIRE( start );

    const dyn::TrajectoryDescription t = raise_trajectory( *law, start->x );
    const auto solved = pr::solve(
        universe(), t, raise_problem( s.target ),
        pr::SolveSettings{ .flight = { .options = { .rtol = 1e-11, .atol = 1e-11 } } } );
    if ( !solved )
    {
        for ( const lunorbit::Error& e : solved.error() )
        {
            UNSCOPED_INFO( e.path << ": " << e.message );
        }
    }
    REQUIRE( solved );

    const pr::FullShootingSetup setup{ .epoch = epoch0(),
                                       .x0 = start->x,
                                       .mass = mass,
                                       .mu = mu,
                                       .thrust = s.model.thrust,
                                       .exhaust = s.model.exhaust,
                                       .fraction = s.model.fraction,
                                       .target = s.target,
                                       .nodes = design->nodes,
                                       .duration = design->outcome.duration,
                                       .segment = 21600.0,
                                       .threads = 4 };
    const auto shot = pr::full_shooting( f, setup, { .max_iterations = 300, .optimality = 1e-5 } );
    REQUIRE( shot );
    const double a =
        shot->arrival[0] / ( 1.0 - shot->arrival[1] * shot->arrival[1] - shot->arrival[2] * shot->arrival[2] );
    const double duration = variable( *solved, "timeline.raise.end" );
    const auto& rows = solved->rows;
    const auto row_a = std::ranges::find( rows, std::string_view{ "constraints.a" }, &pr::SolvedRow::name );
    REQUIRE( row_a != rows.end() );
    std::println(
        "  the design's law as a scenario: {} after {} iterations, {:.4f} s (full_shooting {} after {}, {:.4f} s; the "
        "design {:.4f} s); mean a {:.6f} km (full_shooting {:.6f}, the target {:.6f})",
        pr::stop_name( solved->stop ), solved->iterations, duration, pr::stop_name( shot->sqp.stop ),
        shot->sqp.iterations, shot->duration, law->duration, row_a->value, a, s.target.a );
    CHECK( solved->converged );
    CHECK( solved->met );
    CHECK( shot->sqp.met );
    CHECK( std::abs( duration - shot->duration ) < 1.0 );
    CHECK( std::abs( row_a->value - a ) < 1e-3 );
}

// Spec 0041 test 4's world as a universe (its dynamics named as the raise's arc names it): J2 and the Earth's shadow,
// the Sun's radiation pressure on a negligible area (1e-6 m^2 on 150 kg), the Earth its occulter, DE432s's Sun.
[[nodiscard]] const dyn::UniverseDescription& shadow_universe()
{
    static const dyn::UniverseDescription u = []
    {
        const std::string text = std::format(
            R"(schema_version: 1
kind: universe
name: earth-shadow
ephemerides:
  - {}
bodies:
  - name: Earth
    gm: 398600.4415 km^3/s^2
    radius: 6378.137 km
    j2: 1.0826359e-3
    shape:
      equatorial_radius: 6378.137 km
      flattening: 0
  - name: Sun
    gm: 132712440041.93938 km^3/s^2
    shape:
      equatorial_radius: 695700 km
      flattening: 0
spacecraft:
  - name: sat
    thrusters:
      - name: hall
        thrust: 15 mN
        specific_impulse: 1500 s
dynamics:
  - name: j2
    center: Earth
    span:
      start: 2026-01-01T00:00:00 TDB
      end: 2026-01-04T00:00:00 TDB
    parameters:
      - name: Cr
        value: 1
    forces:
      - type: point_mass
        body: Earth
      - type: zonal_j2
        body: Earth
      - type: solar_radiation_pressure
        body: Sun
        scale: Cr
        area: 1e-6 m^2
        cr: 1
        occulters:
          - Earth
)",
            LUNORBIT_DE432S_PATH );
        auto r = dyn::read_universe( text, "earth-shadow.yaml" );
        REQUIRE( r );
        auto resolved = dyn::resolve_universe( *r );
        REQUIRE( resolved );
        return resolved.value_or( dyn::UniverseDescription{} );
    }();
    return u;
}

[[nodiscard]] const dyn::Model& shadow_model()
{
    static const dyn::Model m = []
    {
        auto d = dyn::model_description( shadow_universe(), "j2", "sat", mass );
        REQUIRE( d );
        auto built = dyn::build( std::move( *d ) );
        REQUIRE( built );
        return std::move( *built );
    }();
    return m;
}

// Spec 0041 test 5: the small raise designed with eclipses at the fraction given (the Sun's place at the start's epoch,
// no pull; on 2026-01-02 the Sun 27.7 deg from the plane), its law as a scenario's arc with `eclipses: coast` flown
// against flown_transfer's engine from the same start, then solved for the target against full_shooting.
void compare_in_the_shadow( double fraction )
{
    pr::TransferSetup s = raise_setup( 1.2, 0.0005, 2 );
    s.model.fraction = fraction;
    s.model.samples = 64;
    s.model.eclipses = true;
    s.model.bodies = dyn::AveragedBodies{ .epoch = ( epoch0() - dyn::j2000() ).to_seconds() };
    const auto design = pr::collocated_transfer( pr::CollocationSetup{ .transfer = s, .intervals = 4 } );
    REQUIRE( design );
    REQUIRE( design->sqp.met );
    const auto law = pr::design_law( s, *design, cfg::Ref< dyn::UniverseAxes >{ "icrf" }, true );
    REQUIRE( law );
    CHECK( law->eclipses );
    const auto f = shadow_model().dynamics();
    const auto start = dyn::coasting_state( f, epoch0(), lunorbit::Vec< double, 5 >{ s.x0.head< 5 >() }, 0.3, mu );
    REQUIRE( start );
    const dyn::TrajectoryDescription t = raise_trajectory( *law, start->x );

    // The law flown: the scenario's pieces against flown_transfer's engine (spec 0041 2.3 item 2).
    const auto flight = dyn::fly_trajectory( shadow_universe(), t, { .options = { .rtol = 1e-12, .atol = 1e-12 } } );
    if ( !flight )
    {
        for ( const lunorbit::Error& e : flight.error() )
        {
            UNSCOPED_INFO( e.path << ": " << e.message );
        }
    }
    REQUIRE( flight );
    REQUIRE( flight->arcs.size() == 1 );
    const dyn::FlownArc& arc = flight->arcs[0];
    const auto own = pr::flown_transfer(
        f, s, design->nodes, law->duration, epoch0(), start->x, {}, {}, 0.0, pr::FlightSwitch::Engine );
    INFO( ( own ? std::string{} : own.error().message ) );
    REQUIRE( own );
    const double miss = ( arc.end.x.head< 3 >() - own->end.head< 3 >() ).norm();
    std::println(
        "41 test 5 at {}: the scenario's flight {:.4f} m from flown_transfer's, the mass {:.3e} g, the time on {:.4f} "
        "s apart, {} and {} switches",
        fraction, miss * 1e3, ( arc.end.mass - own->end_mass ) * 1e3, arc.on_time - own->on_time, arc.switches,
        own->switches );
    CHECK( miss < 1e-3 );
    CHECK( std::abs( arc.end.mass - own->end_mass ) < 1e-3 );
    CHECK( std::abs( arc.on_time - own->on_time ) < 0.01 );
    CHECK( arc.switches == own->switches );
    CHECK( arc.switches >= 2 );

    // Solved for the target, against full_shooting with eclipses from the same start; the arrival moved out of a coast
    // first (spec 0041 (5): at 80 % the design's arrives at u = 95.5 deg, in the fraction's coast, where the solve
    // stalls with the duration unmoved).
    pr::ProblemDescription problem = raise_problem( s.target );
    problem.solver.arrival_margin = 0.05;
    const auto solved = pr::solve(
        shadow_universe(), t, problem, pr::SolveSettings{ .flight = { .options = { .rtol = 1e-11, .atol = 1e-11 } } } );
    if ( !solved )
    {
        for ( const lunorbit::Error& e : solved.error() )
        {
            UNSCOPED_INFO( e.path << ": " << e.message );
        }
    }
    REQUIRE( solved );
    const pr::FullShootingSetup setup{ .epoch = epoch0(),
                                       .x0 = start->x,
                                       .mass = mass,
                                       .mu = mu,
                                       .thrust = s.model.thrust,
                                       .exhaust = s.model.exhaust,
                                       .fraction = fraction,
                                       .eclipses = true,
                                       .target = s.target,
                                       .nodes = design->nodes,
                                       .duration = design->outcome.duration,
                                       .segments = 3,
                                       .threads = 4 };
    const auto shot = pr::full_shooting( f, setup, { .max_iterations = 100, .optimality = 1e-5 } );
    REQUIRE( shot );
    const double a =
        shot->arrival[0] / ( 1.0 - shot->arrival[1] * shot->arrival[1] - shot->arrival[2] * shot->arrival[2] );
    const double duration = variable( *solved, "timeline.raise.end" );
    const auto row_a = std::ranges::find( solved->rows, std::string_view{ "constraints.a" }, &pr::SolvedRow::name );
    REQUIRE( row_a != solved->rows.end() );
    std::println(
        "41 test 5 at {}: the scenario {} after {} iterations, {:.4f} s (full_shooting {} after {}, {:.4f} s; the "
        "design {:.4f} s); mean a {:.6f} km (full_shooting {:.6f}, the target {:.6f})",
        fraction, pr::stop_name( solved->stop ), solved->iterations, duration, pr::stop_name( shot->sqp.stop ),
        shot->sqp.iterations, shot->duration, law->duration, row_a->value, a, s.target.a );
    CHECK( solved->converged );
    CHECK( solved->met );
    CHECK( shot->sqp.met );
    CHECK( std::abs( duration - shot->duration ) < 1.0 );
    CHECK( std::abs( row_a->value - a ) < 1e-3 );
}

} // namespace

TEST_CASE(
    "A law from a design: its nodes, duration and fraction (spec 0032 increment 4.9 part (c))", "[problem][design]" )
{
    const pr::TransferSetup s = raise_setup( 1.2, 0.0005, 2 );
    const auto design = pr::collocated_transfer( pr::CollocationSetup{ .transfer = s, .intervals = 4 } );
    REQUIRE( design );
    const cfg::Ref< dyn::UniverseAxes > icrf{ "icrf" };
    const auto law = pr::design_law( s, *design, icrf, true );
    REQUIRE( law );
    CHECK( law->duration == design->outcome.duration );
    CHECK( law->fraction == 0.8 );
    CHECK( law->law.axes.name == "icrf" );
    REQUIRE( law->law.nodes.size() == 2 );
    for ( std::size_t i = 0; i < 2; ++i )
    {
        CHECK( law->law.nodes[i].value == design->nodes[i] );
        CHECK( law->law.nodes[i].free );
        CHECK( !law->law.nodes[i].sphere );
    }
    CHECK( !pr::design_law( s, *design, icrf, false )->law.nodes[0].free );
    // One free fraction: the design's.
    pr::TransferSetup one = s;
    one.fraction = pr::FractionForm::One;
    const std::vector< double > fraction{ 0.7 };
    CHECK( pr::design_law( one, design->nodes, fraction, 1000.0, icrf, true )->fraction == 0.7 );
    // Refused: what the flight cannot fly as designed.
    const auto refused = [&]( const pr::TransferSetup& x ) -> std::string
    {
        const auto r = pr::design_law( x, *design, icrf, true );
        REQUIRE( !r );
        return r.error().message;
    };
    pr::TransferSetup per_node = s;
    per_node.fraction = pr::FractionForm::PerNode;
    CHECK( refused( per_node ) == "a design with a fraction per node: the flight's fraction is one over its arc" );
    // The shadow is taken (spec 0041 2.6): the arc's `eclipses: coast`.
    pr::TransferSetup shadow = s;
    shadow.model.eclipses = true;
    const auto shadowed = pr::design_law( shadow, *design, icrf, true );
    REQUIRE( shadowed );
    CHECK( shadowed->eclipses );
    CHECK( !pr::design_law( s, *design, icrf, true )->eclipses );
    pr::TransferSetup zone = s;
    zone.model.sun_exclusion = 10.0 * deg;
    CHECK( refused( zone ) == "a design with a zone about the Sun's line: the flight has none" );
    pr::TransferSetup effective = s;
    effective.model.placement = dyn::Placement::Effectivity;
    CHECK(
        refused( effective ) ==
        "a design whose thrust arcs are placed by effectivity: the flight centres them on the nodes" );
    pr::TransferSetup pointing = s;
    pointing.model.pointing_t = 1e-3;
    CHECK( refused( pointing ) == "a design with a pointing error: the flight's law has none" );
    const std::vector< dyn::Costates< double > > lone{ design->nodes.front() };
    const auto one_node = pr::design_law( s, lone, {}, 1000.0, icrf, true );
    REQUIRE( !one_node );
    CHECK( one_node.error().message == "a costates law has two nodes or more; the design has 1" );
}

TEST_CASE(
    "A law from a design: a small raise solved as a scenario against full_shooting (spec 0032 increment 4.9 part (c))",
    "[problem][design][solve]" )
{
    // 1.2 km and 0.0005 deg in about two and a half hours (spec 0030 test 4's raise), two nodes.
    compare( 1.2, 0.0005, 2, 4, 0.3 );
}

TEST_CASE(
    "A law from a design: the raise of three days solved as a scenario against full_shooting (spec 0032 increment 4.9 "
    "part (c))",
    "[problem][design][solve][regression]" )
{
    // 500 km to 540 km and 53 to 53.05 deg, 80 % of each revolution (spec 0030's three days' raise), three nodes.
    compare( 40.0, 0.05, 3, 8, 0.3 );
}

TEST_CASE(
    "A law from a design: the small raise with the engine off in the shadow, flown and solved as a scenario (spec 0041 "
    "test 5)",
    "[problem][design][solve][shadow]" )
{
    // Continuous thrust (the light's edges alone), then 80 % of each revolution about the nodes (both edges).
    compare_in_the_shadow( 1.0 );
    compare_in_the_shadow( 0.8 );
}

} // namespace lunorbit_unity_id
