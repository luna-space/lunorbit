// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// The three-body models in a scenario (spec 0032 sections 11.3 to 11.5, increments 6.15 to 6.17): JPL's L1 Lyapunov
// orbit's half revolution solved in the CR3BP, in the Earth and the Moon's turning axes, which the model's circles
// give; its Jacobi constant by hand and kept along it, and the orbit at a given constant solved; what Python's drivers
// need: the solve's Jacobian against central differences, a pseudo-arclength step along the family, the monodromy
// matrix and JPL's stability index. The lunar work runs on the host and the GPU alone (spec 0032 section 10).
#include <algorithm>
#include <cmath>
#include <complex>
#include <format>
#include <limits>
#include <print>
#include <string>
#include <string_view>
#include <vector>

#include <Eigen/Core>
#include <Eigen/Eigenvalues>
#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/host/integrate.hpp"
#include "lunorbit/dynamics/host/trajectory_config.hpp"
#include "lunorbit/dynamics/host/trajectory_description.hpp"
#include "lunorbit/dynamics/host/trajectory_flight.hpp"
#include "lunorbit/dynamics/host/trajectory_variables.hpp"
#include "lunorbit/dynamics/host/universe.hpp"
#include "lunorbit/dynamics/host/universe_config.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/problem/host/crossings.hpp"
#include "lunorbit/problem/host/problem_config.hpp"
#include "lunorbit/problem/host/problem_rows.hpp"
#include "lunorbit/problem/host/scenario_problem.hpp"
#include "lunorbit/problem/host/scenario_solve.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/epoch_text.hpp"

namespace lunorbit_unity_id
{
namespace
{

namespace dyn = lunorbit::dynamics;
namespace pr = lunorbit::problem;

// JPL's Three-Body Periodic Orbits catalogue (ssd-api.jpl.nasa.gov/periodic_orbits.api: the Earth-Moon system, the
// family lyapunov about L1, its member at a Jacobi constant of 3.15001683280912): the system's units and mass ratio,
// the orbit's x, vy, period and Jacobi constant, nondimensional; its stability index, ½ ( |λ| + 1 / |λ| ) of the
// monodromy matrix's largest eigenvalue.
constexpr double length_unit = 389703.264829278; // km
constexpr double time_unit = 382981.289129055;   // s
constexpr double mass_ratio = 1.215058560962404e-02;
constexpr double jpl_x = 8.1596252146384562e-01;
constexpr double jpl_vy = 2.0722124749217649e-01;
constexpr double jpl_period = 2.8447547942812985;
constexpr double jpl_jacobi = 3.15001683280912;
constexpr double jpl_stability = 939.039374736312;

const dyn::Options tight{ .rtol = 1e-13, .atol = 1e-13 };

void report( const std::vector< lunorbit::Error >& errors )
{
    for ( const lunorbit::Error& e : errors )
    {
        UNSCOPED_INFO( e.path << ": " << e.message );
    }
}

// The Earth and the Moon with the gm of JPL's units (l^3 / t^2 split by the mass ratio), so that the catalogue's
// states are the model's: DE440's gm give a mass ratio 1.2e-9 off and a unit of time 1 ms off, which the orbit's
// instability would show. No files: a universe of a three-body dynamics needs none (section 11.2).
[[nodiscard]] const dyn::UniverseDescription& universe()
{
    static const dyn::UniverseDescription u = []
    {
        const double gm = length_unit * length_unit * length_unit / ( time_unit * time_unit );
        const std::string text = std::format(
            R"(schema_version: 1
kind: universe
name: jpl-earth-moon
bodies:
  - name: Earth
    gm: {:.17g} km^3/s^2
  - name: Moon
    gm: {:.17g} km^3/s^2
  - name: EMB
    naif_id: 3
spacecraft:
  - name: probe
axes:
  - name: earth_moon
    type: rotating
    body: Earth
    secondary: Moon
dynamics:
  - name: cr3bp
    center: EMB
    forces:
      - type: cr3bp
        body: Earth
        secondary: Moon
        distance: {:.17g} km
        epoch: 2026-01-01T00:00:00 TDB
)",
            ( 1.0 - mass_ratio ) * gm, mass_ratio * gm, length_unit );
        auto read = dyn::read_universe( text, "jpl-earth-moon.yaml" );
        if ( !read )
        {
            report( read.error() );
        }
        REQUIRE( read );
        auto resolved = dyn::resolve_universe( *read );
        if ( !resolved )
        {
            report( resolved.error() );
        }
        REQUIRE( resolved );
        return *resolved;
    }();
    return u;
}

// The half revolution from the turning axes' x axis, two days after the bodies' epoch (their phase 0.45 rad), until y
// crosses zero downward; x and vy as written (`| SCALE` frees them).
[[nodiscard]] dyn::TrajectoryDescription half_revolution( std::string_view x, std::string_view vy )
{
    const std::string text = std::format(
        R"(schema_version: 2
kind: trajectory
name: lyapunov
spacecraft: probe
timeline:
  - name: start
    type: control
    epoch: 2026-01-03T00:00:00 TDB
    mass: 500 kg
    orbit:
      type: cartesian
      center: EMB
      frame: earth_moon
      x: {}
      y: 0 km
      z: 0 km
      vx: 0 km/s
      vy: {}
      vz: 0 km/s
  - name: half
    dynamics: cr3bp
    end: EMB.y(earth_moon) = 0 km falling
)",
        x, vy );
    auto t = dyn::read_trajectory( text, universe() );
    if ( !t )
    {
        report( t.error() );
    }
    REQUIRE( t );
    return *t;
}

[[nodiscard]] pr::ProblemDescription problem( const dyn::TrajectoryDescription& t, std::string_view constraints )
{
    auto p = pr::read_problem(
        std::format( "schema_version: 1\nkind: problem\nname: lyapunov\nconstraints:\n{}", constraints ), universe(),
        t );
    if ( !p )
    {
        report( p.error() );
    }
    REQUIRE( p );
    return *p;
}

[[nodiscard]] pr::ScenarioSolution solved( const dyn::TrajectoryDescription& t, const pr::ProblemDescription& p )
{
    auto s = pr::solve( universe(), t, p, { .flight = { .options = tight } } );
    if ( !s )
    {
        report( s.error() );
    }
    REQUIRE( s );
    return *s;
}

[[nodiscard]] double variable( const pr::ScenarioSolution& s, std::string_view path )
{
    const auto v = std::ranges::find( s.variables, path, &dyn::TrajectoryVariable::path );
    REQUIRE( v != s.variables.end() );
    return v->value;
}

[[nodiscard]] double row( const pr::ProblemRows& r, std::string_view name )
{
    const auto at = std::ranges::find( r.rows, name, &pr::ProblemRow::name );
    REQUIRE( at != r.rows.end() );
    return at->value;
}

[[nodiscard]] std::string km( double v )
{
    return std::format( "{:.17g} km", v );
}

[[nodiscard]] std::string km_s( double v )
{
    return std::format( "{:.17g} km/s", v );
}

// A revolution from the turning axes' x axis for a given duration, its six components free (the epoch fixed).
[[nodiscard]] dyn::TrajectoryDescription revolution( double x, double vy, double duration )
{
    const std::string text = std::format(
        R"(schema_version: 2
kind: trajectory
name: lyapunov
spacecraft: probe
timeline:
  - name: start
    type: control
    epoch: 2026-01-03T00:00:00 TDB
    mass: 500 kg
    orbit:
      type: cartesian
      center: EMB
      frame: earth_moon
      x: {:.17g} km | 1000 km
      y: 0 km | 1000 km
      z: 0 km | 1000 km
      vx: 0 km/s | 0.01 km/s
      vy: {:.17g} km/s | 0.01 km/s
      vz: 0 km/s | 0.01 km/s
  - name: orbit
    dynamics: cr3bp
    end: {:.17g} s
)",
        x, vy, duration );
    auto t = dyn::read_trajectory( text, universe() );
    if ( !t )
    {
        report( t.error() );
    }
    REQUIRE( t );
    return *t;
}

// The end's components in the turning axes, each a row equal to the start's (x and vy given, the rest zero).
[[nodiscard]] std::string closing_rows( double x, double vy )
{
    return std::format(
        "  end_x: EMB.x(earth_moon) = {:.17g} km @ orbit.end | 1e-5 km\n"
        "  end_y: EMB.y(earth_moon) = 0 km @ orbit.end | 1e-5 km\n"
        "  end_z: EMB.z(earth_moon) = 0 km @ orbit.end | 1e-5 km\n"
        "  end_vx: EMB.vx(earth_moon) = 0 km/s @ orbit.end | 1e-10 km/s\n"
        "  end_vy: EMB.vy(earth_moon) = {:.17g} km/s @ orbit.end | 1e-10 km/s\n"
        "  end_vz: EMB.vz(earth_moon) = 0 km/s @ orbit.end | 1e-10 km/s\n",
        x, vy );
}

// The problem's rows on a flight of the trajectory with its free values set to `values` (trajectory_variables' order).
[[nodiscard]] Eigen::VectorXd rows_at(
    const dyn::TrajectoryDescription& t, const pr::ProblemDescription& p, const std::vector< double >& values )
{
    auto setup = pr::rows_setup( p, t, universe() );
    if ( !setup )
    {
        report( setup.error() );
    }
    REQUIRE( setup );
    auto moved = dyn::with_values( universe(), t, values );
    REQUIRE( moved );
    auto f = dyn::fly_trajectory( moved->universe, moved->trajectory, { .options = tight } );
    if ( !f )
    {
        report( f.error() );
    }
    REQUIRE( f );
    auto r = pr::problem_rows( *setup, *f );
    REQUIRE( r );
    Eigen::VectorXd out( static_cast< Eigen::Index >( r->rows.size() ) );
    for ( std::size_t i = 0; i < r->rows.size(); ++i )
    {
        out[static_cast< Eigen::Index >( i )] = r->rows[i].value;
    }
    return out;
}

[[nodiscard]] std::vector< double > values_of( const pr::ScenarioSolution& s )
{
    std::vector< double > out;
    out.reserve( s.variables.size() );
    for ( const dyn::TrajectoryVariable& v : s.variables )
    {
        out.push_back( v.value );
    }
    return out;
}

} // namespace

TEST_CASE(
    "Three-body: JPL's L1 Lyapunov orbit's half revolution solved in the scenario (spec 0032 increment 6.15)",
    "[problem][three_body]" )
{
    // From the x axis, vy free from 0.1 % off JPL's, until y crosses zero downward, where vx must be zero: the
    // symmetric orbit's single shooting.
    const double x = jpl_x * length_unit;
    const double vy = jpl_vy * length_unit / time_unit;
    const dyn::TrajectoryDescription t = half_revolution( km( x ), km_s( 1.001 * vy ) + " | 0.01 km/s" );
    const pr::ScenarioSolution s =
        solved( t, problem( t, "  perpendicular: EMB.vx(earth_moon) = 0 km/s @ half.end | 1e-12 km/s\n" ) );
    const double solved_vy = variable( s, "timeline.start.orbit.vy" );
    auto f = dyn::fly_trajectory( s.universe, s.trajectory, { .options = tight } );
    if ( !f )
    {
        report( f.error() );
    }
    REQUIRE( f );
    const double half = ( f->arcs[0].end.epoch - f->arcs[0].start.epoch ).to_seconds();
    const double jpl_half = 0.5 * jpl_period * time_unit;
    std::println(
        "  JPL's L1 Lyapunov orbit at C = 3.15: {} after {} iterations, vy {:.2e} km/s from JPL's {:.12f} km/s, half "
        "a revolution {:.2e} s from JPL's {:.3f} s",
        pr::stop_name( s.stop ), s.iterations, solved_vy - vy, vy, half - jpl_half, jpl_half );
    CHECK( s.converged );
    CHECK( s.met );
    CHECK( std::fabs( solved_vy - vy ) < 1e-9 );
    CHECK( std::fabs( half - jpl_half ) < 1e-3 );
}

TEST_CASE(
    "Three-body: the Jacobi constant along JPL's L1 Lyapunov orbit, and the orbit at a given one solved (spec 0032 "
    "increment 6.16)",
    "[problem][three_body]" )
{
    // (5) at the catalogue's state: JPL's C and by hand, C = x^2 + 2 ( ( 1 - mu ) / r_1 + mu / r_2 ) - vy^2 in JPL's
    // units on the x axis; at the half revolution's end the same (a coast in the CR3BP keeps it).
    const double x = jpl_x * length_unit;
    const double vy = jpl_vy * length_unit / time_unit;
    {
        const dyn::TrajectoryDescription t = half_revolution( km( x ), km_s( vy ) );
        const pr::ProblemDescription p =
            problem( t, "  start: jacobi(earth_moon) = 3 @ half.start\n  end: jacobi(earth_moon) = 3 @ half.end\n" );
        auto setup = pr::rows_setup( p, t, universe() );
        if ( !setup )
        {
            report( setup.error() );
        }
        REQUIRE( setup );
        auto f = dyn::fly_trajectory( universe(), t, { .options = tight } );
        REQUIRE( f );
        auto r = pr::problem_rows( *setup, *f );
        REQUIRE( r );
        const double start = row( *r, "constraints.start" );
        const double end = row( *r, "constraints.end" );
        const double by_hand = jpl_x * jpl_x +
                               2.0 * ( ( 1.0 - mass_ratio ) / std::fabs( jpl_x + mass_ratio ) +
                                       mass_ratio / std::fabs( jpl_x - 1.0 + mass_ratio ) ) -
                               jpl_vy * jpl_vy;
        std::println(
            "  the Jacobi constant of JPL's L1 Lyapunov orbit: {:.2e} from JPL's, {:.2e} from (5) by hand, {:.2e} "
            "changed after half a revolution",
            start - jpl_jacobi, start - by_hand, end - start );
        CHECK( std::fabs( start - jpl_jacobi ) < 1e-12 );
        CHECK( std::fabs( start - by_hand ) < 1e-13 );
        CHECK( std::fabs( end - start ) < 1e-12 );
    }

    // At a given C: x and vy free from 0.1 % off, the half revolution perpendicular at its end and C at its start, two
    // rows on two unknowns: the family's member at that C, JPL's.
    const dyn::TrajectoryDescription t =
        half_revolution( km( 0.999 * x ) + " | 1000 km", km_s( 1.001 * vy ) + " | 0.01 km/s" );
    const pr::ScenarioSolution s = solved(
        t, problem(
               t, std::format(
                      "  perpendicular: EMB.vx(earth_moon) = 0 km/s @ half.end | 1e-12 km/s\n  energy: "
                      "jacobi(earth_moon) = {:.15g} @ half.start | 1e-13\n",
                      jpl_jacobi ) ) );
    const double solved_x = variable( s, "timeline.start.orbit.x" );
    const double solved_vy = variable( s, "timeline.start.orbit.vy" );
    std::println(
        "  JPL's L1 Lyapunov orbit from its Jacobi constant: {} after {} iterations, x {:.2e} km and vy {:.2e} km/s "
        "from JPL's",
        pr::stop_name( s.stop ), s.iterations, solved_x - x, solved_vy - vy );
    CHECK( s.converged );
    CHECK( s.met );
    CHECK( std::fabs( solved_x - x ) < 1e-5 );
    CHECK( std::fabs( solved_vy - vy ) < 1e-10 );
}

TEST_CASE(
    "Three-body: the solve's Jacobian against the rows' central differences at the answer (spec 0032 increment 6.17)",
    "[problem][three_body]" )
{
    // 6.16's orbit at JPL's C: two rows on x and vy, each column against the rows' central differences at the answer.
    const double x = jpl_x * length_unit;
    const double vy = jpl_vy * length_unit / time_unit;
    const dyn::TrajectoryDescription t =
        half_revolution( km( 0.999 * x ) + " | 1000 km", km_s( 1.001 * vy ) + " | 0.01 km/s" );
    const pr::ProblemDescription p = problem(
        t, std::format(
               "  perpendicular: EMB.vx(earth_moon) = 0 km/s @ half.end | 1e-12 km/s\n  energy: "
               "jacobi(earth_moon) = {:.15g} @ half.start | 1e-13\n",
               jpl_jacobi ) );
    const pr::ScenarioSolution s = solved( t, p );
    REQUIRE( s.met );
    REQUIRE( s.jacobian.rows() == 2 );
    REQUIRE( s.jacobian.cols() == 2 );
    const std::vector< double > answer = values_of( s );
    const std::vector< double > steps{ 1e-2, 1e-8 }; // km, km/s
    double worst = 0.0;
    for ( std::size_t k = 0; k < steps.size(); ++k )
    {
        std::vector< double > plus = answer;
        std::vector< double > minus = answer;
        plus[k] += steps[k];
        minus[k] -= steps[k];
        const Eigen::VectorXd column = ( rows_at( t, p, plus ) - rows_at( t, p, minus ) ) / ( 2.0 * steps[k] );
        for ( Eigen::Index i = 0; i < column.size(); ++i )
        {
            const double exact = s.jacobian( i, static_cast< Eigen::Index >( k ) );
            const double error = std::fabs( column[i] - exact ) / std::fabs( exact );
            INFO(
                std::format(
                    "row {} column {}: {:.12e} by differences, {:.12e} the solve's",
                    s.rows[static_cast< std::size_t >( i )].name, s.variables[k].path, column[i], exact ) );
            CHECK( error < 5e-7 );
            worst = std::max( worst, error );
        }
    }
    std::println(
        "  the solve's Jacobian at JPL's orbit: {:.1e} of each partial from central differences at worst", worst );
}

TEST_CASE(
    "Three-body: a pseudo-arclength step along the L1 Lyapunov family, solved (spec 0032 increment 6.17)",
    "[problem][three_body]" )
{
    // At JPL's member, x and vy free and the half revolution perpendicular at its end: one row on two unknowns, the
    // family. Its tangent from the solve's Jacobian in the unknowns' scales (towards L1), the next member a step of 0.2
    // along it: the predictor's start, a linear row sum_k t_k ( u_k - u0_k ) / scale_k = 0.2 beside the perpendicular
    // row (section 11.5 (2)).
    const double x = jpl_x * length_unit;
    const double vy = jpl_vy * length_unit / time_unit;
    const std::string perpendicular = "  perpendicular: EMB.vx(earth_moon) = 0 km/s @ half.end | 1e-12 km/s\n";
    const std::string px = "timeline.start.orbit.x";
    const std::string pvy = "timeline.start.orbit.vy";
    const dyn::TrajectoryDescription member = half_revolution( km( x ) + " | 1000 km", km_s( vy ) + " | 0.01 km/s" );
    const pr::ScenarioSolution at = solved( member, problem( member, perpendicular ) );
    REQUIRE( at.met );
    REQUIRE( at.jacobian.rows() == 1 );
    REQUIRE( at.jacobian.cols() == 2 );
    const Eigen::Vector2d scales{ 1000.0, 0.01 };
    const Eigen::Vector2d u0{ variable( at, px ), variable( at, pvy ) };
    Eigen::Vector2d tangent{ -at.jacobian( 0, 1 ) * scales[1], at.jacobian( 0, 0 ) * scales[0] };
    tangent.normalize();
    if ( tangent[0] < 0.0 )
    {
        tangent = -tangent;
    }
    const double ds = 0.2;
    const Eigen::Vector2d predicted = u0 + ds * scales.cwiseProduct( tangent );
    const pr::LinearRow arclength{
        .name = "arclength",
        .terms = { { .path = px, .coefficient = tangent[0] / scales[0], .reference = u0[0] },
                   { .path = pvy, .coefficient = tangent[1] / scales[1], .reference = u0[1] } },
        .value = ds,
        .tolerance = 1e-9
    };
    const dyn::TrajectoryDescription next =
        half_revolution( km( predicted[0] ) + " | 1000 km", km_s( predicted[1] ) + " | 0.01 km/s" );
    auto solved_next = pr::solve(
        universe(), next, problem( next, perpendicular ), { .flight = { .options = tight }, .linear = { arclength } } );
    if ( !solved_next )
    {
        report( solved_next.error() );
    }
    REQUIRE( solved_next );
    const pr::ScenarioSolution& s = *solved_next;
    CHECK( s.converged );
    CHECK( s.met );
    REQUIRE( s.rows.size() == 2 );
    CHECK( s.rows[1].name == "arclength" );
    CHECK( std::fabs( s.rows[1].value - ds ) < 1e-9 );
    REQUIRE( s.jacobian.rows() == 2 );
    CHECK( s.jacobian( 1, 0 ) == arclength.terms[0].coefficient );
    CHECK( s.jacobian( 1, 1 ) == arclength.terms[1].coefficient );
    const Eigen::Vector2d u1{ variable( s, px ), variable( s, pvy ) };

    // The new member: periodic (a revolution of twice the half's time closes), at a Jacobi constant above JPL's (a
    // smaller orbit, nearer L1).
    auto f = dyn::fly_trajectory( s.universe, s.trajectory, { .options = tight } );
    REQUIRE( f );
    const double half = ( f->arcs[0].end.epoch - f->arcs[0].start.epoch ).to_seconds();
    const dyn::TrajectoryDescription whole = revolution( u1[0], u1[1], 2.0 * half );
    const pr::ProblemDescription closing =
        problem( whole, closing_rows( u1[0], u1[1] ) + "  energy: jacobi(earth_moon) = 3 @ orbit.start\n" );
    const std::vector< double > start{ u1[0], 0.0, 0.0, 0.0, u1[1], 0.0 };
    const Eigen::VectorXd end = rows_at( whole, closing, start );
    const double position_gap = std::hypot( end[0] - u1[0], end[1], end[2] );
    const double velocity_gap = std::hypot( end[3], end[4] - u1[1], end[5] );
    std::println(
        "  a pseudo-arclength step of {} from JPL's L1 Lyapunov orbit: {} after {} iterations, x {:+.3f} km, vy "
        "{:+.6f} "
        "km/s, C {:.12f} (JPL's {:.12f}), half a revolution {:.3f} s; a revolution closes to {:.1e} km and {:.1e} km/s",
        ds, pr::stop_name( s.stop ), s.iterations, u1[0] - u0[0], u1[1] - u0[1], end[6], jpl_jacobi, half, position_gap,
        velocity_gap );
    CHECK( position_gap < 2e-5 );
    CHECK( velocity_gap < 2e-10 );
    CHECK( end[6] > jpl_jacobi + 1e-4 );
    // The step's length along the tangent in the scales, and the predictor's start corrected but little.
    CHECK( std::fabs( tangent.dot( ( u1 - u0 ).cwiseQuotient( scales ) ) - ds ) < 1e-9 );
    CHECK( ( u1 - predicted ).cwiseQuotient( scales ).norm() < 0.05 * ds );
}

TEST_CASE(
    "Three-body: the monodromy matrix of JPL's L1 Lyapunov orbit from the solve's Jacobian (spec 0032 increment 6.17)",
    "[problem][three_body]" )
{
    // A revolution of JPL's period from its state, the six components free; the end's components in the turning axes
    // rows that the start already meets (the orbit closes to 7.4e-7 km): the solve ends at its start, and its Jacobian
    // is the monodromy matrix (section 11.5 (3); the arc's own end partials are ICRF's, whose eigenvalues are not the
    // orbit's). Its eigenvalues in reciprocal pairs: the plane's real pair, JPL's stability index ½ ( |λ| + 1 / |λ| );
    // a pair at 1 (the orbit's phase and the family); the pair out of the plane, real at this orbit (0.79 and 1.27:
    // past the halo family's bifurcation).
    const double x = jpl_x * length_unit;
    const double vy = jpl_vy * length_unit / time_unit;
    const dyn::TrajectoryDescription t = revolution( x, vy, jpl_period * time_unit );
    const pr::ScenarioSolution s = solved( t, problem( t, closing_rows( x, vy ) ) );
    CHECK( s.met );
    REQUIRE( s.variables.size() == 6 );
    REQUIRE( s.jacobian.rows() == 6 );
    REQUIRE( s.jacobian.cols() == 6 );
    const std::vector< std::string > paths{ "x", "y", "z", "vx", "vy", "vz" };
    for ( std::size_t k = 0; k < 6; ++k )
    {
        CHECK( s.variables[k].path == "timeline.start.orbit." + paths[k] );
    }
    const Eigen::EigenSolver< Eigen::MatrixXd > e( s.jacobian, false );
    REQUIRE( e.info() == Eigen::Success );
    std::vector< std::complex< double > > l( e.eigenvalues().begin(), e.eigenvalues().end() );
    std::ranges::sort( l, {}, []( std::complex< double > v ) { return std::abs( v ); } );
    const std::complex< double > largest = l.back();
    // A symplectic matrix's eigenvalues come in reciprocal pairs: each has another whose product with it is 1.
    double unpaired = 0.0;
    for ( std::size_t i = 0; i < l.size(); ++i )
    {
        double nearest = std::numeric_limits< double >::infinity();
        for ( std::size_t j = 0; j < l.size(); ++j )
        {
            if ( j != i )
            {
                nearest = std::min( nearest, std::abs( l[i] * l[j] - 1.0 ) );
            }
        }
        unpaired = std::max( unpaired, nearest );
    }
    std::vector< std::complex< double > > rest( l.begin() + 1, l.end() - 1 );
    std::ranges::sort( rest, {}, []( std::complex< double > v ) { return std::abs( v - 1.0 ); } );
    const double stability = 0.5 * ( std::abs( largest ) + 1.0 / std::abs( largest ) );
    const double determinant = s.jacobian.determinant();
    std::println(
        "  the monodromy matrix of JPL's L1 Lyapunov orbit after {} iterations: λ {:.9f} and {:.6e}, stability index "
        "{:.9f} ({:.1e} from JPL's {}), the pair at 1 {:.1e} and {:.1e} from it, the out-of-plane pair {:.6f}{:+.6f}i "
        "and {:.6f}{:+.6f}i; each eigenvalue's reciprocal within {:.1e}, the determinant {:.1e} from 1",
        s.iterations, largest.real(), l.front().real(), stability, stability / jpl_stability - 1.0, jpl_stability,
        std::abs( rest[0] - 1.0 ), std::abs( rest[1] - 1.0 ), rest[2].real(), rest[2].imag(), rest[3].real(),
        rest[3].imag(), unpaired, determinant - 1.0 );
    CHECK( largest.imag() == 0.0 );
    CHECK( std::fabs( stability / jpl_stability - 1.0 ) < 1e-10 );
    CHECK( unpaired < 1e-6 );
    CHECK( std::abs( rest[0] - 1.0 ) < 1e-4 );
    CHECK( std::abs( rest[1] - 1.0 ) < 1e-4 );
    // Past the halo family's bifurcation the pair out of the plane is real too.
    CHECK( rest[2].imag() == 0.0 );
    CHECK( rest[3].imag() == 0.0 );
    CHECK( std::abs( rest[2] * rest[3] - 1.0 ) < 1e-6 );
    CHECK( std::fabs( determinant - 1.0 ) < 1e-9 );
}

TEST_CASE( "Three-body: the linear rows' errors (spec 0032 increment 6.17)", "[problem][three_body]" )
{
    const double x = jpl_x * length_unit;
    const double vy = jpl_vy * length_unit / time_unit;
    const dyn::TrajectoryDescription t = half_revolution( km( x ) + " | 1000 km", km_s( vy ) + " | 0.01 km/s" );
    const pr::ProblemDescription p =
        problem( t, "  perpendicular: EMB.vx(earth_moon) = 0 km/s @ half.end | 1e-12 km/s\n" );
    const auto refused = [&]( std::vector< pr::LinearRow > linear, std::string_view path, std::string_view message )
    {
        const auto s = pr::solve( universe(), t, p, { .flight = { .options = tight }, .linear = std::move( linear ) } );
        REQUIRE( !s );
        REQUIRE( s.error().size() == 1 );
        INFO( s.error()[0].path << ": " << s.error()[0].message );
        CHECK( s.error()[0].path == path );
        CHECK( s.error()[0].message.find( message ) != std::string::npos );
    };
    const pr::LinearTerm on_x{ .path = "timeline.start.orbit.x", .coefficient = 1.0, .reference = x };
    refused(
        { { .name = "step", .terms = { { .path = "timeline.start.orbit.y", .coefficient = 1.0, .reference = 0.0 } } } },
        "linear[0].terms[0].path", "timeline.start.orbit.y: not one of the trajectory's free values" );
    refused( { { .name = "", .terms = { on_x } } }, "linear[0].name", "a linear row has a name" );
    refused(
        { { .name = "step", .terms = { on_x } }, { .name = "step", .terms = { on_x } } }, "linear[1].name",
        "step: another linear row has that name" );
    refused(
        { { .name = "step", .terms = { on_x }, .tolerance = 0.0 } }, "linear[0].tolerance", "a tolerance is above 0" );
    refused(
        { { .name = "constraints.perpendicular", .terms = { on_x } } }, "linear[0].name",
        "constraints.perpendicular: a row of the problem has that name" );
}

TEST_CASE(
    "Three-body: JPL's L1 vertical orbit's whole revolution closed in two arcs (spec 0032 increment 7.4)",
    "[problem][three_body]" )
{
    // The catalogue's member 32 of the seed's L1 vertical family: on the x axis at the start, and there again half a
    // period later with vz turned round. Both control points 0.1 % off and the period too, the two arcs met by
    // Cartesian components (the barycentre has no gm), the end where it started; C held, z held at the start.
    constexpr double x0 = 8.809134889605299e-01;
    constexpr double vy0 = -1.4219836137301695e-01;
    constexpr double vz0 = -8.346289429992804e-01;
    constexpr double period = 6.030710530185258;
    constexpr double c = 2.49870252654756;
    const double x = x0 * length_unit;
    const double vy = vy0 * length_unit / time_unit;
    const double vz = vz0 * length_unit / time_unit;
    const double half = 0.5 * period * time_unit;
    namespace tf = lunorbit::time_frames;
    const auto start = tf::parse_epoch< tf::TimeScale::TDB >( "2026-01-03T00:00:00 TDB" ).value();
    const std::string text = std::format(
        R"(schema_version: 2
kind: trajectory
name: vertical
spacecraft: probe
timeline:
  - name: start
    type: control
    epoch: 2026-01-03T00:00:00 TDB
    mass: 500 kg
    orbit:
      type: cartesian
      center: EMB
      frame: earth_moon
      x: {:.17g} km | 400 km
      y: 0 km | 400 km
      z: 0 km
      vx: 0 km/s | 0.01 km/s
      vy: {:.17g} km/s | 0.01 km/s
      vz: {:.17g} km/s | 0.01 km/s
  - name: first
    dynamics: cr3bp
    end: {:.17g} s
  - name: middle
    type: control
    epoch: {}
    mass: 500 kg
    orbit:
      type: cartesian
      center: EMB
      frame: earth_moon
      x: {:.17g} km | 400 km
      y: 0 km | 400 km
      z: 0 km | 400 km
      vx: 0 km/s | 0.01 km/s
      vy: {:.17g} km/s | 0.01 km/s
      vz: {:.17g} km/s | 0.01 km/s
  - name: second
    dynamics: cr3bp
    end: {:.17g} s | 4000 s
)",
        1.001 * x, 0.999 * vy, 1.001 * vz, half, tf::format_epoch( start + tf::Duration::nearest( half ).value(), 12 ),
        1.001 * x, 0.999 * vy, -1.001 * vz, 1.001 * half );
    auto t = dyn::read_trajectory( text, universe() );
    if ( !t )
    {
        report( t.error() );
    }
    REQUIRE( t );
    constexpr std::string_view matching = "matching:\n"
                                          "  elements: cartesian\n"
                                          "  position: 4e-8 km\n"
                                          "  velocity: 1e-13 km/s\n";
    const std::string rows = std::format(
        "  closes_x: EMB.x(earth_moon) = 0 km @ second.end since start | 4e-8 km\n"
        "  closes_y: EMB.y(earth_moon) = 0 km @ second.end since start | 4e-8 km\n"
        "  closes_z: EMB.z(earth_moon) = 0 km @ second.end since start | 4e-8 km\n"
        "  closes_vx: EMB.vx(earth_moon) = 0 km/s @ second.end since start | 1e-13 km/s\n"
        "  closes_vy: EMB.vy(earth_moon) = 0 km/s @ second.end since start | 1e-13 km/s\n"
        "  jacobi: jacobi(earth_moon) = {:.17g} @ start | 1e-13\n"
        "{}",
        c, matching );
    const pr::ScenarioSolution s = solved( *t, problem( *t, rows ) );
    const double seconds = half + variable( s, "timeline.second.end" );
    std::println(
        "  JPL's L1 vertical orbit at C = 2.4987 in two arcs: {} after {} iterations, x {:.2e} km and the period "
        "{:.2e} s from JPL's",
        pr::stop_name( s.stop ), s.iterations, variable( s, "timeline.start.orbit.x" ) - x,
        seconds - period * time_unit );
    CHECK( s.iterations <= 10 );
    CHECK( std::fabs( variable( s, "timeline.start.orbit.x" ) - x ) < 1e-5 );
    CHECK( std::fabs( variable( s, "timeline.start.orbit.vy" ) - vy ) < 1e-10 );
    CHECK( std::fabs( variable( s, "timeline.start.orbit.vz" ) - vz ) < 1e-10 );
    CHECK( std::fabs( seconds - period * time_unit ) < 1e-4 );
    // vz, which no row asks, is the start's again, as C gives it.
    auto f = dyn::fly_trajectory( s.universe, s.trajectory, { .options = tight } );
    REQUIRE( f );
    const std::string vz_row =
        std::format( "  vz: EMB.vz(earth_moon) = 0 km/s @ second.end since start | 1e-9 km/s\n{}", matching );
    const pr::ProblemDescription asked = problem( s.trajectory, vz_row );
    auto setup = pr::rows_setup( asked, s.trajectory, universe() );
    REQUIRE( setup );
    auto r = pr::problem_rows( *setup, *f );
    REQUIRE( r );
    CHECK( std::fabs( row( *r, "constraints.vz" ) ) < 1e-11 );
}

TEST_CASE(
    "Three-body: crossings along arcs that end at an event (spec 0037 section 3)", "[problem][three_body][crossings]" )
{
    // An event's epoch is not a whole number of seconds: the arc's length in a double is beyond its last stored step as
    // often as not, and the crossings' last sample was refused there. Thirty arcs that end where y falls through zero.
    const double x = jpl_x * length_unit;
    const double vy = jpl_vy * length_unit / time_unit;
    const std::vector< std::pair< std::string, std::string > > lines{ { "apsis", "Moon.radial_velocity = 0 km/s" } };
    std::size_t beyond = 0;
    for ( int i = 0; i < 30; ++i )
    {
        const dyn::TrajectoryDescription t = half_revolution( km( x ), km_s( vy * ( 1.0 + 1e-5 * i ) ) );
        auto f = dyn::fly_trajectory( universe(), t, { .options = tight, .keep_solutions = true } );
        REQUIRE( f );
        const auto functions = pr::flight_functions( lines, universe(), t, pr::FunctionForm::Crossing );
        REQUIRE( functions );
        auto crossings = pr::function_crossings( universe(), t, *f, *functions );
        if ( !crossings )
        {
            report( crossings.error() );
        }
        REQUIRE( crossings );
        const auto& start = f->arcs[0].start.epoch;
        const auto& end = f->arcs[0].end.epoch;
        CHECK(
            std::ranges::all_of(
                *crossings, [&]( const pr::Crossing& c ) { return start <= c.epoch && c.epoch <= end; } ) );
        const auto length = lunorbit::time_frames::Duration::nearest( ( end - start ).to_seconds() );
        REQUIRE( length );
        beyond += end < start + *length ? 1U : 0U;
    }
    CHECK( beyond > 0 );
}

} // namespace lunorbit_unity_id
