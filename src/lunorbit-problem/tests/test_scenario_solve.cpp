// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// A problem solved on its trajectory and universe (lunorbit/problem/host/scenario_solve.hpp; spec 0032 increment 4.6
// part (a)), and the descriptions with their free values set (dynamics::with_values).
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <format>
#include <numbers>
#include <optional>
#include <print>
#include <string>
#include <string_view>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/host/trajectory_config.hpp"
#include "lunorbit/dynamics/host/trajectory_description.hpp"
#include "lunorbit/dynamics/host/trajectory_flight.hpp"
#include "lunorbit/dynamics/host/trajectory_variables.hpp"
#include "lunorbit/dynamics/host/universe.hpp"
#include "lunorbit/dynamics/host/universe_config.hpp"
#include "lunorbit/host/config/adjustable.hpp"
#include "lunorbit/host/config/codec.hpp"
#include "lunorbit/host/config/scalars.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/problem/host/problem_rows.hpp"
#include "lunorbit/problem/host/scenario_problem.hpp"
#include "lunorbit/problem/host/scenario_solve.hpp"
#include "lunorbit/time_frames/duration.hpp"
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
constexpr double gm = 398600.4415;

// The Earth, a spacecraft with a thruster of 1 N and 1500 s, and a Kepler dynamics.
constexpr std::string_view universe_text = R"(schema_version: 1
kind: universe
name: earth
bodies:
  - name: Earth
    gm: 398600.4415 km^3/s^2
    radius: 6378.1363 km
spacecraft:
  - name: sat
    thrusters:
      - name: hall
        thrust: 1 N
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
)";

[[nodiscard]] const dyn::UniverseDescription& universe()
{
    static const dyn::UniverseDescription u = []
    {
        auto r = dyn::read_universe( universe_text, "earth.yaml" );
        REQUIRE( r );
        auto resolved = dyn::resolve_universe( *r );
        REQUIRE( resolved );
        return resolved.value_or( dyn::UniverseDescription{} );
    }();
    return u;
}

[[nodiscard]] Tdb epoch( std::string_view text )
{
    const auto e = cfg::Scalar< Tdb >::read( text );
    REQUIRE( e );
    return e.value_or( Tdb{} );
}

[[nodiscard]] cfg::Adjustable<> free(
    double v, double scale, std::optional< double > min = std::nullopt, std::optional< double > max = std::nullopt )
{
    return cfg::Adjustable<>{ .value = v, .free = true, .min = min, .max = max, .scale = scale };
}

[[nodiscard]] cfg::Adjustable<> fixed( double v )
{
    return cfg::Adjustable<>{ .value = v };
}

// A state about the Earth in ICRF's axes.
[[nodiscard]] dyn::StateDescription state(
    const Tdb& t, cfg::Adjustable<> mass, const std::array< cfg::Adjustable<>, 6 >& el, bool free_epoch = false )
{
    return dyn::StateDescription{ .epoch = { .value = t, .free = free_epoch },
                                  .mass = mass,
                                  .orbit = dyn::KeplerianOrbit{ .center = { .name = "Earth" },
                                                                .frame = { .name = "icrf" },
                                                                .semi_major_axis = el[0],
                                                                .eccentricity = el[1],
                                                                .inclination = el[2],
                                                                .node = el[3],
                                                                .argument_of_perigee = el[4],
                                                                .true_anomaly = el[5] } };
}

[[nodiscard]] dyn::TimelineEntry coast( std::string name, cfg::Adjustable<> duration )
{
    return dyn::TimelineEntry{ .name = std::move( name ),
                               .dynamics = { .name = "kepler" },
                               .end = dyn::EndCondition{ .duration = duration } };
}

[[nodiscard]] dyn::TimelineEntry kick( std::string name, cfg::Adjustable<> delta_v, dyn::ThrustLaw law )
{
    return dyn::TimelineEntry{ .name = std::move( name ),
                               .type = dyn::EntryType::Impulse,
                               .delta_v = delta_v,
                               .law = law,
                               .thruster = cfg::Ref< dyn::UniverseThruster >{ "hall" } };
}

[[nodiscard]] pr::ConstraintDescription at_point(
    std::string name, pr::PointFunction f, std::string arc, pr::ArcEnd end, double equal,
    std::optional< double > tolerance = std::nullopt )
{
    return pr::ConstraintDescription{ .name = std::move( name ),
                                      .function = f,
                                      .body = cfg::Ref< dyn::UniverseBody >{ "Earth" },
                                      .equal = equal,
                                      .at = pr::ArcPoint{ .arc = { std::move( arc ) }, .end = end },
                                      .tolerance = tolerance };
}

const pr::SolveSettings settings{ .flight = { .options = { .rtol = 1e-12, .atol = 1e-12 } } };

[[nodiscard]] pr::ScenarioSolution solved(
    const dyn::UniverseDescription& u, const dyn::TrajectoryDescription& t, const pr::ProblemDescription& p )
{
    auto s = pr::solve( u, t, p, settings );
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

[[nodiscard]] const pr::SolvedRow& row( const pr::ScenarioSolution& s, std::string_view name )
{
    const auto at = std::ranges::find( s.rows, name, &pr::SolvedRow::name );
    REQUIRE( at != s.rows.end() );
    return *at;
}

[[nodiscard]] double variable( const pr::ScenarioSolution& s, std::string_view path )
{
    const auto at = std::ranges::find( s.variables, path, &dyn::TrajectoryVariable::path );
    REQUIRE( at != s.variables.end() );
    return at->value;
}

TEST_CASE( "with_values: the descriptions with their free values set (spec 0032 increment 4.6)", "[problem][solve]" )
{
    // Every kind of free value: the start's epoch and elements, a law's angle, a duration, an impulse's speed, the
    // thruster's thrust in the universe.
    dyn::UniverseDescription u = universe();
    u.spacecraft[0].thrusters[0].thrust = free( 1e-3, 1e-4 );
    dyn::TrajectoryDescription t{ .name = "every", .spacecraft = { .name = "sat" } };
    dyn::TimelineEntry burn = coast( "burn", free( 1800.0, 60.0 ) );
    burn.thrust = dyn::ArcThrust{ .thruster = { .name = "hall" },
                                  .law = dyn::SphericalLaw{ .frame = dyn::ThrustFrame::Tnw,
                                                            .in_plane = free( 0.1, 0.01 ),
                                                            .out_of_plane = fixed( 0.0 ) } };
    const dyn::TimelineEntry start = dyn::control_point(
        "start",
        state(
            epoch( "2026-01-02T00:00:00 TDB" ), fixed( 500.0 ),
            { free( 7000.0, 1.0 ), free( 0.01, 1e-4 ), fixed( 30.0 * deg ), fixed( 0.0 ), fixed( 0.0 ), fixed( 0.0 ) },
            true ) );
    t.timeline = { start, burn, kick( "kick", free( 0.05, 0.01 ), dyn::AlongTrackLaw{} ),
                   coast( "drift", fixed( 600.0 ) ) };
    const std::vector< dyn::TrajectoryVariable > variables = dyn::trajectory_variables( u, t );
    std::vector< std::string > paths;
    std::vector< double > x;
    for ( const dyn::TrajectoryVariable& v : variables )
    {
        paths.push_back( v.path );
        x.push_back( v.value );
    }
    CHECK(
        paths == std::vector< std::string >{ "timeline.start.epoch", "timeline.start.orbit.semi_major_axis",
                                             "timeline.start.orbit.eccentricity", "timeline.burn.thrust.law.in_plane",
                                             "timeline.burn.end", "timeline.kick.delta_v",
                                             "spacecraft.sat.thrusters.hall.thrust" } );

    // At the variables' own values: the same descriptions, to the bit.
    const auto same = dyn::with_values( u, t, x );
    REQUIRE( same );
    CHECK( cfg::same( same->trajectory, t ) );
    CHECK( cfg::same( same->universe, u ) );

    // Moved: each read back, the epoch by its seconds.
    std::vector< double > moved = x;
    for ( std::size_t i = 0; i < moved.size(); ++i )
    {
        moved[i] += 0.5 * variables[i].scale.value_or( 1.0 ) * static_cast< double >( i + 1 );
    }
    moved[0] = 12.5;
    const auto m = dyn::with_values( u, t, moved );
    REQUIRE( m );
    const std::vector< dyn::TrajectoryVariable > back = dyn::trajectory_variables( m->universe, m->trajectory );
    REQUIRE( back.size() == moved.size() );
    for ( std::size_t i = 0; i < back.size(); ++i )
    {
        CHECK( back[i].value == ( i == 0 ? 0.0 : moved[i] ) );
    }
    const dyn::StateDescription moved_start = dyn::state_of( m->trajectory.timeline[0] );
    CHECK( ( moved_start.epoch.value - epoch( "2026-01-02T00:00:00 TDB" ) ).to_seconds() == 12.5 );
    CHECK( m->universe.spacecraft[0].thrusters[0].thrust.value == moved[6] );

    // The count.
    x.pop_back();
    const auto short_of = dyn::with_values( u, t, x );
    REQUIRE( !short_of.has_value() );
    CHECK( short_of.error().message == "6 values for the trajectory's 7 variables" );
}

// From a circle of 7000 km: a coast, an impulse along a pitched direction, the transfer, an impulse along-track, a
// quarter revolution of the circle reached.
[[nodiscard]] dyn::TrajectoryDescription hohmann( double dv1, double pitch, double transfer, double dv2 )
{
    dyn::TrajectoryDescription t{ .name = "hohmann", .spacecraft = { .name = "sat" } };
    const dyn::TimelineEntry start = dyn::control_point(
        "start",
        state(
            epoch( "2026-01-02T00:00:00 TDB" ), fixed( 500.0 ),
            { fixed( 7000.0 ), fixed( 0.0 ), fixed( 30.0 * deg ), fixed( 20.0 * deg ), fixed( 0.0 ), fixed( 0.0 ) } ) );
    const double quarter = 0.5 * std::numbers::pi * std::sqrt( 8000.0 * 8000.0 * 8000.0 / gm );
    t.timeline = {
        start,
        coast( "first", fixed( 600.0 ) ),
        kick(
            "kick1", free( dv1, 0.01, 0.0, 1.0 ),
            dyn::SphericalLaw{ .frame = dyn::ThrustFrame::Tnw,
                               .in_plane = free( pitch, 0.01, -0.5, 0.5 ),
                               .out_of_plane = fixed( 0.0 ) } ),
        coast( "transfer", free( transfer, 60.0, 1000.0, 6000.0 ) ),
        kick( "kick2", free( dv2, 0.01, 0.0, 1.0 ), dyn::AlongTrackLaw{} ),
        coast( "circle", fixed( quarter ) ),
    };
    return t;
}

TEST_CASE( "Solve: a Hohmann transfer by two impulses (spec 0032 increment 4.6)", "[problem][solve]" )
{
    // To the circle of 8000 km (a and the radius where the second impulse ends, the radius a quarter revolution
    // later), the most final mass: Hohmann's transfer, the first impulse along-track.
    const pr::ProblemDescription p{
        .name = "hohmann",
        .objective = pr::ObjectiveDescription{ .goal = pr::Goal::Maximise,
                                               .function = pr::PointFunction::Mass,
                                               .at = pr::ArcPoint{ .arc = { "circle" }, .end = pr::ArcEnd::End } },
        .constraints = { at_point( "a", pr::PointFunction::SemiMajorAxis, "kick2", pr::ArcEnd::End, 8000.0, 1e-6 ),
                         at_point( "r", pr::PointFunction::Radius, "kick2", pr::ArcEnd::End, 8000.0, 1e-6 ),
                         at_point( "later", pr::PointFunction::Radius, "circle", pr::ArcEnd::End, 8000.0, 1e-6 ) }
    };
    const pr::ScenarioSolution s = solved( universe(), hohmann( 0.2, 0.1, 3000.0, 0.2 ), p );
    const double r1 = 7000.0;
    const double r2 = 8000.0;
    const double dv1 = std::sqrt( gm / r1 ) * ( std::sqrt( 2.0 * r2 / ( r1 + r2 ) ) - 1.0 );
    const double dv2 = std::sqrt( gm / r2 ) * ( 1.0 - std::sqrt( 2.0 * r1 / ( r1 + r2 ) ) );
    const double half = std::numbers::pi * std::sqrt( std::pow( 0.5 * ( r1 + r2 ), 3 ) / gm );
    std::println(
        "  Hohmann: {} after {} iterations; dv {:.9f} + {:.9f} km/s (analytical {:.9f} + {:.9f}), pitch {:.2e} rad, "
        "transfer {:.6f} s ({:.6f})",
        pr::stop_name( s.stop ), s.iterations, variable( s, "timeline.kick1.delta_v" ),
        variable( s, "timeline.kick2.delta_v" ), dv1, dv2, variable( s, "timeline.kick1.law.in_plane" ),
        variable( s, "timeline.transfer.end" ), half );
    CHECK( s.converged );
    CHECK( s.met );
    CHECK( std::abs( variable( s, "timeline.kick1.delta_v" ) - dv1 ) < 1e-7 );
    CHECK( std::abs( variable( s, "timeline.kick2.delta_v" ) - dv2 ) < 1e-7 );
    CHECK( std::abs( variable( s, "timeline.kick1.law.in_plane" ) ) < 1e-4 );
    CHECK( std::abs( variable( s, "timeline.transfer.end" ) - half ) < 1e-2 );
    const double mass = 500.0 * std::exp( -( dv1 + dv2 ) / ( 9.80665e-3 * 1500.0 ) );
    REQUIRE( s.objective );
    CHECK( std::abs( s.objective.value_or( 0.0 ) - mass ) < 1e-6 );
    CHECK( row( s, "constraints.later" ).violation <= 1.0 );
    // The solved trajectory holds the answer.
    CHECK(
        s.trajectory.timeline[2].delta_v.value_or( cfg::Adjustable<>{} ).value ==
        variable( s, "timeline.kick1.delta_v" ) );

    // The constraints first, without the objective (section 7.5): the same optimum, the first solve's iterations at the
    // head of the history with an objective of 0.
    pr::ProblemDescription first = p;
    first.solver.feasible_first = true;
    const pr::ScenarioSolution f = solved( universe(), hohmann( 0.2, 0.1, 3000.0, 0.2 ), first );
    const auto optimised =
        std::ranges::find_if( f.history, []( const pr::SqpIteration& i ) { return i.objective != 0.0; } );
    std::println(
        "  the constraints first: {} after {} iterations, {} of them without the objective", pr::stop_name( f.stop ),
        f.iterations, optimised - f.history.begin() );
    CHECK( f.converged );
    CHECK( f.met );
    CHECK( optimised - f.history.begin() >= 2 );
    CHECK( optimised != f.history.end() );
    CHECK( static_cast< int >( f.history.size() ) >= f.iterations );
    CHECK( std::abs( f.objective.value_or( 0.0 ) - mass ) < 1e-6 );

    // Constraints that no trajectory meets (an orbit of a = 8000 km stays within 16 000 km): the solve for them alone
    // ends without, and the problem starts over from the trajectory as written, not from where that one ended.
    pr::ProblemDescription never = first;
    never.constraints.back() = at_point( "later", pr::PointFunction::Radius, "circle", pr::ArcEnd::End, 17000.0, 1e-6 );
    const pr::ScenarioSolution n = solved( universe(), hohmann( 0.2, 0.1, 3000.0, 0.2 ), never );
    REQUIRE( n.history.size() > 1 );
    const auto again = std::find_if(
        n.history.begin() + 1, n.history.end(), []( const pr::SqpIteration& i ) { return i.iteration == 0; } );
    std::println(
        "  constraints that cannot be met: {} after {} iterations, {} of them for the constraints alone",
        pr::stop_name( n.stop ), n.iterations, again - n.history.begin() );
    CHECK_FALSE( n.met );
    REQUIRE( again != n.history.end() );
    CHECK( n.history.front().objective == 0.0 );
    CHECK( again->objective != 0.0 );
    CHECK( again->infeasibility == n.history.front().infeasibility );
}

// Spec 0036 test 5: an impulse's delta_v at its point and the objective's sum, their values and partials against
// central differences of the flight (each value moved through the description), then Hohmann's transfer as the least
// delta v.
[[nodiscard]] pr::ConstraintDescription delta_v_at( std::string name, std::string arc, double max )
{
    return pr::ConstraintDescription{ .name = std::move( name ),
                                      .function = pr::PointFunction::DeltaV,
                                      .max = max,
                                      .at = pr::ArcPoint{ .arc = { std::move( arc ) }, .end = pr::ArcEnd::End } };
}

[[nodiscard]] pr::ProblemRows rows_of(
    const pr::RowsSetup& s, const dyn::UniverseDescription& u, const dyn::TrajectoryDescription& t, bool partials )
{
    auto f = dyn::fly_trajectory( u, t, { .options = settings.flight.options, .partials = partials } );
    REQUIRE( f );
    auto r = pr::problem_rows( s, *f );
    REQUIRE( r );
    return std::move( *r );
}

TEST_CASE( "Delta v: an impulse's and the sum, values and partials (spec 0036 test 5)", "[problem][solve]" )
{
    const dyn::UniverseDescription& u = universe();
    const dyn::TrajectoryDescription t = hohmann( 0.2, 0.1, 3000.0, 0.15 );
    const pr::ProblemDescription p{
        .name = "dv",
        .objective = pr::ObjectiveDescription{ .goal = pr::Goal::Minimise, .function = pr::PointFunction::DeltaV },
        .constraints = { delta_v_at( "first", "kick1", 1.0 ), delta_v_at( "second", "kick2", 1.0 ) }
    };
    const auto s = pr::rows_setup( p, t, u );
    REQUIRE( s );
    CHECK( s->impulses == std::vector< std::size_t >{ 1, 3 } );
    const pr::ProblemRows r = rows_of( *s, u, t, true );
    REQUIRE( r.objective );
    const pr::ObjectiveRow o = r.objective.value_or( pr::ObjectiveRow{} );
    REQUIRE( r.rows.size() == 2 );
    // The values: each impulse's delta_v as written, the sum theirs.
    CHECK( std::abs( r.rows[0].value - 0.2 ) < 1e-14 );
    CHECK( std::abs( r.rows[1].value - 0.15 ) < 1e-14 );
    CHECK( std::abs( o.value - 0.35 ) < 1e-14 );
    // The partials: 1 by each impulse's own delta_v, nothing by the law's angle (a unit direction) and the rest.
    const std::vector< dyn::TrajectoryVariable > variables = dyn::trajectory_variables( u, t );
    const auto column = [&]( std::string_view path )
    {
        const auto at = std::ranges::find( variables, path, &dyn::TrajectoryVariable::path );
        REQUIRE( at != variables.end() );
        return static_cast< std::size_t >( at - variables.begin() );
    };
    const auto partial =
        []( const std::vector< std::size_t >& columns, const std::vector< double >& partials, std::size_t c )
    {
        const auto at = std::ranges::find( columns, c );
        return at == columns.end() ? 0.0 : partials[static_cast< std::size_t >( at - columns.begin() )];
    };
    std::vector< double > x;
    x.reserve( variables.size() );
    for ( const dyn::TrajectoryVariable& v : variables )
    {
        x.push_back( v.value );
    }
    for ( std::size_t j = 0; j < variables.size(); ++j )
    {
        const double h = 1e-6 * variables[j].scale.value_or( 1.0 ) * 100.0;
        std::array< pr::ProblemRows, 2 > moved;
        for ( std::size_t side = 0; side < 2; ++side )
        {
            std::vector< double > y = x;
            y[j] += side == 0 ? h : -h;
            const auto w = dyn::with_values( u, t, y );
            REQUIRE( w );
            moved[side] = rows_of( *s, w->universe, w->trajectory, false );
        }
        INFO( variables[j].path );
        const double objective = ( moved[0].objective.value_or( pr::ObjectiveRow{} ).value -
                                   moved[1].objective.value_or( pr::ObjectiveRow{} ).value ) /
                                 ( 2.0 * h );
        CHECK( std::abs( partial( o.columns, o.partials, j ) - objective ) < 1e-8 );
        for ( std::size_t i = 0; i < 2; ++i )
        {
            const double row = ( moved[0].rows[i].value - moved[1].rows[i].value ) / ( 2.0 * h );
            CHECK( std::abs( partial( r.rows[i].columns, r.rows[i].partials, j ) - row ) < 1e-8 );
        }
    }
    CHECK( std::abs( partial( o.columns, o.partials, column( "timeline.kick1.delta_v" ) ) - 1.0 ) < 1e-12 );
    CHECK( std::abs( partial( o.columns, o.partials, column( "timeline.kick2.delta_v" ) ) - 1.0 ) < 1e-12 );
    CHECK( std::abs( partial( o.columns, o.partials, column( "timeline.kick1.law.in_plane" ) ) ) < 1e-12 );
    CHECK( std::abs( partial( r.rows[0].columns, r.rows[0].partials, column( "timeline.kick2.delta_v" ) ) ) < 1e-12 );

    // Hohmann's transfer to the circle of 8000 km as the least delta v (the mass's objective's above, its answer).
    pr::ProblemDescription hohmann_dv = p;
    hohmann_dv.constraints = {
        at_point( "a", pr::PointFunction::SemiMajorAxis, "kick2", pr::ArcEnd::End, 8000.0, 1e-6 ),
        at_point( "r", pr::PointFunction::Radius, "kick2", pr::ArcEnd::End, 8000.0, 1e-6 ),
        at_point( "later", pr::PointFunction::Radius, "circle", pr::ArcEnd::End, 8000.0, 1e-6 ),
    };
    const pr::ScenarioSolution solution = solved( u, hohmann( 0.2, 0.1, 3000.0, 0.2 ), hohmann_dv );
    const double r1 = 7000.0;
    const double r2 = 8000.0;
    const double dv1 = std::sqrt( gm / r1 ) * ( std::sqrt( 2.0 * r2 / ( r1 + r2 ) ) - 1.0 );
    const double dv2 = std::sqrt( gm / r2 ) * ( 1.0 - std::sqrt( 2.0 * r1 / ( r1 + r2 ) ) );
    const double half = std::numbers::pi * std::sqrt( std::pow( 0.5 * ( r1 + r2 ), 3 ) / gm );
    std::println(
        "  Hohmann by delta v: {} after {} iterations; {:.9f} km/s (analytical {:.9f}), transfer {:.6f} s ({:.6f})",
        pr::stop_name( solution.stop ), solution.iterations, solution.objective.value_or( 0.0 ), dv1 + dv2,
        variable( solution, "timeline.transfer.end" ), half );
    CHECK( solution.converged );
    CHECK( solution.met );
    CHECK( std::abs( solution.objective.value_or( 0.0 ) - ( dv1 + dv2 ) ) < 1e-7 );
    CHECK( std::abs( variable( solution, "timeline.kick1.delta_v" ) - dv1 ) < 1e-7 );
    CHECK( std::abs( variable( solution, "timeline.kick2.delta_v" ) - dv2 ) < 1e-7 );
    CHECK( std::abs( variable( solution, "timeline.transfer.end" ) - half ) < 1e-2 );
}

TEST_CASE( "Delta v: the checks (spec 0036 section 4)", "[problem][solve]" )
{
    const dyn::UniverseDescription& u = universe();
    const dyn::TrajectoryDescription t = hohmann( 0.2, 0.1, 3000.0, 0.15 );
    const auto errors = [&]( const pr::ProblemDescription& p )
    {
        std::vector< std::string > out;
        for ( const lunorbit::Error& e : pr::check_problem( p, t, u ) )
        {
            out.push_back( e.path + ": " + e.message );
        }
        return out;
    };
    using V = std::vector< std::string >;
    // delta_v at an arc in flight, or over one.
    CHECK(
        errors( pr::ProblemDescription{ .constraints = { delta_v_at( "c", "transfer", 1.0 ) } } ) ==
        V{ "constraints.c: delta_v is an impulse's: transfer is an arc in flight (an impulse arc has 'type: "
           "impulse')" } );
    pr::ConstraintDescription over = delta_v_at( "c", "transfer", 1.0 );
    over.at.reset();
    over.over = cfg::Ref< dyn::TimelineEntry >{ "transfer" };
    CHECK(
        errors( pr::ProblemDescription{ .constraints = { over } } ) ==
        V{ "constraints.c.over: delta_v is an impulse's, an instant: use @ ARC.start or .end" } );
    // With a body.
    pr::ConstraintDescription body = delta_v_at( "c", "kick1", 1.0 );
    body.body = cfg::Ref< dyn::UniverseBody >{ "Earth" };
    CHECK(
        errors( pr::ProblemDescription{ .constraints = { body } } ) ==
        V{ "constraints.c.body: the function has no body" } );
    // An objective without a point: delta_v's alone, with an impulse.
    CHECK(
        errors(
            pr::ProblemDescription{ .objective = pr::ObjectiveDescription{ .goal = pr::Goal::Maximise,
                                                                           .function = pr::PointFunction::Mass } } ) ==
        V{ "objective: the objective's point: '@ ARC.start', '@ ARC.end' or '@ CONTROL' (delta_v alone has none: the "
           "sum over the impulses)" } );
    dyn::TrajectoryDescription none = t;
    none.timeline = { t.timeline[0], t.timeline[1] };
    std::vector< std::string > no_impulse;
    for ( const lunorbit::Error& e : pr::check_problem(
              pr::ProblemDescription{ .objective = pr::ObjectiveDescription{ .function = pr::PointFunction::DeltaV } },
              none, u ) )
    {
        no_impulse.push_back( e.path + ": " + e.message );
    }
    CHECK(
        no_impulse ==
        V{ "objective: delta_v without a point sums the impulses' delta v: the trajectory has no impulse arc" } );
}

// A coast of ten minutes from a circle of 7000 km, then a burn along-track.
[[nodiscard]] dyn::TrajectoryDescription raise( cfg::Adjustable<> burn )
{
    dyn::TrajectoryDescription t{ .name = "raise", .spacecraft = { .name = "sat" } };
    const dyn::TimelineEntry start = dyn::control_point(
        "start",
        state(
            epoch( "2026-01-02T00:00:00 TDB" ), fixed( 500.0 ),
            { fixed( 7000.0 ), fixed( 0.0 ), fixed( 30.0 * deg ), fixed( 20.0 * deg ), fixed( 0.0 ), fixed( 0.0 ) } ) );
    dyn::TimelineEntry b = coast( "burn", burn );
    b.thrust = dyn::ArcThrust{ .thruster = { .name = "hall" }, .law = dyn::AlongTrackLaw{} };
    t.timeline = { start, coast( "first", fixed( 600.0 ) ), b };
    return t;
}

TEST_CASE(
    "Solve: a burn's duration to a target, and a target out of reach (spec 0032 increment 4.6)", "[problem][solve]" )
{
    // 1 N on 500 kg raises a by about 10 km in 2700 s.
    const pr::ProblemDescription p{
        .name = "raise",
        .constraints = { at_point( "target", pr::PointFunction::SemiMajorAxis, "burn", pr::ArcEnd::End, 7010.0 ) }
    };
    const pr::ScenarioSolution s = solved( universe(), raise( free( 2000.0, 60.0, 0.0, 8000.0 ) ), p );
    std::println(
        "  the burn: {} after {} iterations, {:.6f} s, a {:.9f} km", pr::stop_name( s.stop ), s.iterations,
        variable( s, "timeline.burn.end" ), row( s, "constraints.target" ).value );
    CHECK( s.converged );
    CHECK( s.met );
    CHECK( std::abs( row( s, "constraints.target" ).value - 7010.0 ) <= 1e-3 );
    CHECK( variable( s, "timeline.burn.end" ) > 2500.0 );
    CHECK( variable( s, "timeline.burn.end" ) < 2900.0 );

    // At most 1000 s: the target out of reach, its row named with its violation.
    const pr::ScenarioSolution short_of = solved( universe(), raise( free( 500.0, 60.0, 0.0, 1000.0 ) ), p );
    std::println(
        "  out of reach: {}, {:.3f} km short ({:.0f} tolerances)", pr::stop_name( short_of.stop ),
        7010.0 - row( short_of, "constraints.target" ).value, row( short_of, "constraints.target" ).violation );
    CHECK( !short_of.met );
    CHECK( !short_of.converged );
    CHECK( row( short_of, "constraints.target" ).violation > 1e3 );
    CHECK( std::abs( variable( short_of, "timeline.burn.end" ) - 1000.0 ) < 1e-6 ); // at its bound
}

TEST_CASE( "Solve: a two-ended transfer met by its match (spec 0032 increment 4.6)", "[problem][solve]" )
{
    // A burn of half an hour forward from a circle; a drift backward from a free state two hours after the start,
    // its duration free: the match `meet` holds them together.
    dyn::TrajectoryDescription t = raise( fixed( 1800.0 ) );
    t.timeline.push_back( dyn::match_point( "meet" ) );
    t.timeline.push_back( coast( "drift", free( 4000.0, 60.0, 100.0, 6000.0 ) ) );
    t.timeline.push_back(
        dyn::control_point(
            "slot", state(
                        epoch( "2026-01-02T02:00:00 TDB" ), free( 498.0, 0.1 ),
                        { free( 7003.0, 1.0 ), free( 0.002, 1e-4 ), free( 30.0 * deg, 1e-4 ), free( 20.0 * deg, 1e-4 ),
                          free( 10.0 * deg, 1e-2 ), free( 150.0 * deg, 1e-2 ) } ) ) );
    const pr::ProblemDescription p{ .name = "match",
                                    .matching = pr::MatchingDescription{ .elements = pr::MatchElements::Cartesian,
                                                                         .position = 1e-6,
                                                                         .velocity = 1e-9,
                                                                         .mass = 1e-6 } };
    const pr::ScenarioSolution s = solved( universe(), t, p );
    std::println(
        "  the match: {} after {} iterations, the drift {:.6f} s", pr::stop_name( s.stop ), s.iterations,
        variable( s, "timeline.drift.end" ) );
    CHECK( s.converged );
    CHECK( s.met );
    REQUIRE( s.rows.size() == 8 );
    CHECK( s.rows[0].name == "meet.x" );
    CHECK( std::abs( variable( s, "timeline.drift.end" ) - ( 7200.0 - 2400.0 ) ) < 1e-3 );
    // The solved trajectory flown again: its meeting's gaps within the tolerances.
    const auto again = dyn::fly_trajectory( s.universe, s.trajectory, settings.flight );
    REQUIRE( again );
    REQUIRE( again->meetings.size() == 1 );
    const dyn::MeetingGap& gap = again->meetings.front();
    CHECK( gap.position.norm() < 2e-6 );
    CHECK( gap.velocity.norm() < 2e-9 );
    CHECK( std::abs( gap.mass ) < 1e-6 );
    CHECK( std::abs( gap.epoch ) < 1e-3 );
}

TEST_CASE(
    "Solve: Hohmann's transfer met by its match, the second impulse flown backward from the circle reached (spec 0032 "
    "increment 7.2)",
    "[problem][solve]" )
{
    // From the circle of 7000 km: an impulse (its size and pitch free), the transfer forward (its duration free) to the
    // match; from the circle of 8000 km reached (a control point, its place, plane, epoch and mass free), an impulse
    // along-track flown backward (its size free; section 12.5: its law in the axes of the state before it), the
    // transfer's last 1000 s backward. The least delta v is Hohmann's.
    const double r1 = 7000.0;
    const double r2 = 8000.0;
    const double half = std::numbers::pi * std::sqrt( std::pow( 0.5 * ( r1 + r2 ), 3 ) / gm );
    dyn::TrajectoryDescription t{ .name = "two-ended", .spacecraft = { .name = "sat" } };
    t.timeline = {
        dyn::control_point(
            "start",
            state(
                epoch( "2026-01-02T00:00:00 TDB" ), fixed( 500.0 ),
                { fixed( r1 ), fixed( 0.0 ), fixed( 30.0 * deg ), fixed( 20.0 * deg ), fixed( 0.0 ), fixed( 0.0 ) } ) ),
        kick(
            "kick1", free( 0.2, 0.01, 0.0, 1.0 ),
            dyn::SphericalLaw{ .frame = dyn::ThrustFrame::Tnw,
                               .in_plane = free( 0.05, 0.01, -0.5, 0.5 ),
                               .out_of_plane = fixed( 0.0 ) } ),
        coast( "out", free( 2000.0, 60.0, 100.0, 6000.0 ) ),
        dyn::match_point( "meet" ),
        coast( "in", fixed( 1000.0 ) ),
        kick( "kick2", free( 0.2, 0.01, 0.0, 1.0 ), dyn::AlongTrackLaw{} ),
        dyn::control_point(
            "finish", state(
                          epoch( "2026-01-02T00:55:00 TDB" ), free( 495.0, 1.0 ),
                          { fixed( r2 ), fixed( 0.0 ), free( 30.5 * deg, 1e-3 ), free( 20.5 * deg, 1e-3 ), fixed( 0.0 ),
                            free( 190.0 * deg, 1e-2 ) },
                          true ) ),
    };
    const pr::ProblemDescription p{
        .name = "two-ended",
        .objective = pr::ObjectiveDescription{ .goal = pr::Goal::Minimise, .function = pr::PointFunction::DeltaV },
        .matching =
            pr::MatchingDescription{
                .elements = pr::MatchElements::Cartesian, .position = 1e-6, .velocity = 1e-9, .mass = 1e-6 }
    };
    const pr::ScenarioSolution s = solved( universe(), t, p );
    const double dv1 = std::sqrt( gm / r1 ) * ( std::sqrt( 2.0 * r2 / ( r1 + r2 ) ) - 1.0 );
    const double dv2 = std::sqrt( gm / r2 ) * ( 1.0 - std::sqrt( 2.0 * r1 / ( r1 + r2 ) ) );
    std::println(
        "  Hohmann two-ended: {} after {} iterations; dv {:.9f} + {:.9f} km/s (analytical {:.9f} + {:.9f}), pitch "
        "{:.2e} rad, transfer {:.6f} s ({:.6f})",
        pr::stop_name( s.stop ), s.iterations, variable( s, "timeline.kick1.delta_v" ),
        variable( s, "timeline.kick2.delta_v" ), dv1, dv2, variable( s, "timeline.kick1.law.in_plane" ),
        variable( s, "timeline.out.end" ) + 1000.0, half );
    CHECK( s.converged );
    CHECK( s.met );
    CHECK( std::abs( variable( s, "timeline.kick1.delta_v" ) - dv1 ) < 1e-7 );
    CHECK( std::abs( variable( s, "timeline.kick2.delta_v" ) - dv2 ) < 1e-7 );
    CHECK( std::abs( variable( s, "timeline.kick1.law.in_plane" ) ) < 1e-4 );
    CHECK( std::abs( variable( s, "timeline.out.end" ) + 1000.0 - half ) < 1e-2 );
    CHECK( std::abs( variable( s, "timeline.finish.orbit.inclination" ) - 30.0 * deg ) < 1e-9 );
    CHECK(
        std::abs(
            variable( s, "timeline.finish.mass" ) - 500.0 * std::exp( -( dv1 + dv2 ) / ( 9.80665e-3 * 1500.0 ) ) ) <
        1e-6 );
    // The solved trajectory flown again: its meeting's gaps within the tolerances.
    const auto again = dyn::fly_trajectory( s.universe, s.trajectory, settings.flight );
    REQUIRE( again );
    REQUIRE( again->meetings.size() == 1 );
    CHECK( again->meetings.front().position.norm() < 2e-6 );
    CHECK( again->meetings.front().velocity.norm() < 2e-9 );

    // The same wish as the mass in the circle reached, the control point's own (section 12.6).
    pr::ProblemDescription mass = p;
    mass.objective = pr::ObjectiveDescription{ .goal = pr::Goal::Maximise,
                                               .function = pr::PointFunction::Mass,
                                               .at = pr::ArcPoint{ .arc = { "finish" }, .end = pr::ArcEnd::State } };
    const pr::ScenarioSolution m = solved( universe(), t, mass );
    std::println(
        "  by the mass in the circle reached: {} after {} iterations, {:.9f} kg", pr::stop_name( m.stop ), m.iterations,
        m.objective.value_or( 0.0 ) );
    CHECK( m.converged );
    CHECK( m.met );
    CHECK( m.objective.value_or( 0.0 ) == variable( m, "timeline.finish.mass" ) );
    CHECK( std::abs( variable( m, "timeline.kick1.delta_v" ) - dv1 ) < 1e-6 );
    CHECK( std::abs( variable( m, "timeline.kick2.delta_v" ) - dv2 ) < 1e-6 );
}

TEST_CASE( "Solve: rounds of places on a floor over an arc (spec 0032 increment 4.6)", "[problem][solve][places]" )
{
    // 0.9 revolutions of a 7000 km orbit from its apogee, the eccentricity free and maximised under a floor of 6500 km
    // over the arc at one place a revolution: its two places near the apogee hold nothing, the first answer is the
    // bound 0.5 and its perigee far below; the round adds a place at the perigee (the worst sample refined), where the
    // floor holds: e = 1 / 14.
    dyn::TrajectoryDescription t{ .name = "floor", .spacecraft = { .name = "sat" } };
    t.timeline = { dyn::control_point(
                       "start", state(
                                    epoch( "2026-01-02T00:00:00 TDB" ), fixed( 500.0 ),
                                    { fixed( 7000.0 ), free( 0.01, 1e-3, 0.0, 0.5 ), fixed( 53.0 * deg ),
                                      fixed( 30.0 * deg ), fixed( 40.0 * deg ), fixed( 180.0 * deg ) } ) ),
                   coast(
                       "coast", fixed( 0.9 * 2.0 * std::numbers::pi * std::sqrt( 7000.0 * 7000.0 * 7000.0 / gm ) ) ) };
    const pr::ProblemDescription p{
        .name = "floor",
        .objective = pr::ObjectiveDescription{ .goal = pr::Goal::Maximise,
                                               .function = pr::PointFunction::Eccentricity,
                                               .body = cfg::Ref< dyn::UniverseBody >{ "Earth" },
                                               .at = pr::ArcPoint{ .arc = { "coast" }, .end = pr::ArcEnd::Start } },
        .constraints = { pr::ConstraintDescription{ .name = "floor",
                                                    .function = pr::PointFunction::Radius,
                                                    .body = cfg::Ref< dyn::UniverseBody >{ "Earth" },
                                                    .min = 6500.0,
                                                    .over = cfg::Ref< dyn::TimelineEntry >{ "coast" },
                                                    .places = 1.0 } }
    };
    const pr::ScenarioSolution s = solved( universe(), t, p );
    const double e = variable( s, "timeline.start.orbit.eccentricity" );
    REQUIRE( s.excursion );
    const pr::PlaceExcursion left = s.excursion.value_or( pr::PlaceExcursion{} );
    std::println(
        "  the floor: {} after {} round of places, {} iterations, {} rows; e {:.9f} (1 / 14 {:.9f}), the largest "
        "excursion left {:.3e} km beyond at the share {}",
        pr::stop_name( s.stop ), s.place_rounds, s.iterations, s.rows.size(), e, 1.0 / 14.0, left.excess * 1e-3,
        left.share );
    CHECK( s.converged );
    CHECK( s.met ); // at its places
    CHECK( s.place_rounds == 1 );
    CHECK( s.rows.size() == 3 );
    CHECK( std::abs( e - 1.0 / 14.0 ) < 2e-7 );         // 1 m at the perigee is 1.4e-7 in e
    CHECK( std::abs( left.share - 5.0 / 9.0 ) < 1e-3 ); // beside the perigee's place
    CHECK( left.excess <= 1.0 );                        // within the tolerance between the places
}

// The universe with the Earth's orientation and shape, ITRF and a station at Kiruna (spec 0032 section 9.3).
[[nodiscard]] const dyn::UniverseDescription& station_universe()
{
    static const dyn::UniverseDescription u = []
    {
        std::string text{ universe_text };
        text.insert(
            text.find( "bodies:" ),
            std::format(
                "earth_orientation:\n  precession_nutation:\n    - {0}/tab5.2a.txt\n    - {0}/tab5.2b.txt\n"
                "    - {0}/tab5.2d.txt\n  eop: {1}\n",
                LUNORBIT_IERS_TABLES_DIR, LUNORBIT_EOP_2026_PATH ) );
        text.insert(
            text.find( "spacecraft:" ),
            "    shape:\n      equatorial_radius: 6378.137 km\n      flattening: 0.0033528106647474805\n" );
        text += "axes:\n  - name: itrf\n    type: body_fixed\n    body: Earth\n"
                "stations:\n  - name: kiruna\n    body: Earth\n    axes: itrf\n    latitude: 67.857 deg\n"
                "    longitude: 20.964 deg\n    height: 402 m\n    mask: 5 deg\n";
        auto r = dyn::read_universe( text, "earth.yaml" );
        REQUIRE( r );
        auto resolved = dyn::resolve_universe( *r );
        REQUIRE( resolved );
        return resolved.value_or( dyn::UniverseDescription{} );
    }();
    return u;
}

// A polar orbit's coast of `duration` (free), then a kick along-track.
[[nodiscard]] dyn::TrajectoryDescription seen( double duration )
{
    dyn::TrajectoryDescription t{ .name = "seen", .spacecraft = { .name = "sat" } };
    t.timeline = { dyn::control_point(
                       "start", state(
                                    epoch( "2026-01-02T00:00:00 TDB" ), fixed( 500.0 ),
                                    { fixed( 7000.0 ), fixed( 0.001 ), fixed( 98.0 * deg ), fixed( 0.0 ), fixed( 0.0 ),
                                      fixed( 0.0 ) } ) ),
                   coast( "coast", free( duration, 60.0, 1.0, 10800.0 ) ),
                   kick( "kick", fixed( 0.01 ), dyn::AlongTrackLaw{} ) };
    return t;
}

TEST_CASE( "Solve: a kick moved into a station's view (spec 0032 increment 6.3)", "[problem][solve][stations]" )
{
    // The kick seen from Kiruna, at the earliest epoch: from two minutes before the first pass, the solve moves the
    // coast's end to the pass's start, which bisection on the rows finds to 1 ms.
    const pr::ProblemDescription p{
        .name = "seen",
        .objective = pr::ObjectiveDescription{ .goal = pr::Goal::Minimise,
                                               .function = pr::PointFunction::Epoch,
                                               .at = pr::ArcPoint{ .arc = { "kick" }, .end = pr::ArcEnd::Start },
                                               .scale = 60.0 },
        .constraints = { pr::ConstraintDescription{ .name = "seen",
                                                    .function = pr::PointFunction::AboveMask,
                                                    .station = cfg::Ref< dyn::UniverseStation >{ "kiruna" },
                                                    .min = 0.0,
                                                    .at =
                                                        pr::ArcPoint{ .arc = { "kick" }, .end = pr::ArcEnd::Start } } }
    };
    const auto above = [&]( double duration )
    {
        const dyn::TrajectoryDescription t = seen( duration );
        const auto s = pr::rows_setup( p, t, station_universe() );
        REQUIRE( s );
        const auto f = dyn::fly_trajectory( station_universe(), t, settings.flight );
        REQUIRE( f );
        const auto r = pr::problem_rows( *s, *f );
        REQUIRE( r );
        return r->rows.front().value;
    };
    double before = 60.0;
    while ( above( before + 60.0 ) < 0.0 && before < 10000.0 )
    {
        before += 60.0;
    }
    REQUIRE( before < 10000.0 );
    double lo = before;
    double hi = before + 60.0;
    while ( hi - lo > 1e-3 )
    {
        const double mid = 0.5 * ( lo + hi );
        ( above( mid ) < 0.0 ? lo : hi ) = mid;
    }
    const double start = std::max( 1.0, hi - 120.0 );
    CHECK( above( start ) < 0.0 );

    const pr::ScenarioSolution s = solved( station_universe(), seen( start ), p );
    const double duration = variable( s, "timeline.coast.end" );
    std::println(
        "  Kiruna's first pass from {:.3f} s; the solve from {:.3f} s: {} after {} iterations, {:.3f} s, above the "
        "mask {:.2e} rad",
        hi, start, pr::stop_name( s.stop ), s.iterations, duration, row( s, "constraints.seen" ).value );
    CHECK( s.converged );
    CHECK( s.met );
    CHECK( std::abs( duration - hi ) < 0.01 );
    CHECK( row( s, "constraints.seen" ).value > -1e-6 );
}

} // namespace
} // namespace lunorbit_unity_id
