// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Scenario documents (lunorbit/problem/host/scenario.hpp; spec 0032 increment 4.6 part (b)): a universe, a trajectory
// and a problem bound by their paths or in place, read together, solved, written and read back.
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <format>
#include <fstream>
#include <iterator>
#include <numbers>
#include <print>
#include <string>
#include <string_view>
#include <variant>
#include <vector>

#include <catch2/catch_test_macros.hpp>
#include <unistd.h>

#include "lunorbit/dynamics/host/trajectory_config.hpp"
#include "lunorbit/dynamics/host/trajectory_variables.hpp"
#include "lunorbit/dynamics/host/universe_config.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/problem/host/problem_config.hpp"
#include "lunorbit/problem/host/scenario.hpp"
#include "lunorbit/problem/host/scenario_solve.hpp"

namespace lunorbit_unity_id
{
namespace
{

namespace dyn = lunorbit::dynamics;
namespace fs = std::filesystem;
namespace pr = lunorbit::problem;

// The Earth, a thruster of 1 N and 1500 s, a Kepler dynamics.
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

// Ten minutes' coast on a circle of 7000 km, then a burn along-track of a free duration.
constexpr std::string_view trajectory_text = R"(schema_version: 2
kind: trajectory
name: raise
spacecraft: sat
timeline:
  - name: injection
    type: control
    epoch: 2026-01-02T00:00:00 TDB
    mass: 500 kg
    orbit:
      type: keplerian
      center: Earth
      frame: icrf
      semi_major_axis: 7000 km
      eccentricity: 0
      inclination: 30 deg
      node: 20 deg
      argument_of_perigee: 0 deg
      true_anomaly: 0 deg
  - name: first
    dynamics: kepler
    end: 600 s
  - name: burn
    dynamics: kepler
    thrust:
      thruster: hall
      law: along_track
    end: 2000 s in (0 s, 8000 s) | 60 s
)";

// 1 N on 500 kg raises a by about 10 km in 2700 s.
constexpr std::string_view problem_text = R"(schema_version: 1
kind: problem
name: raise
constraints:
  target: Earth.semi_major_axis = 7010 km @ burn.end | 1 m
)";

// A document indented under a scenario's key, its first two lines (schema_version and kind) left out.
[[nodiscard]] std::string indented( std::string_view text )
{
    std::string out;
    std::size_t line = 0;
    std::size_t at = 0;
    while ( at < text.size() )
    {
        const std::size_t end = text.find( '\n', at );
        const std::string_view l = text.substr( at, end - at );
        if ( line++ >= 2 )
        {
            out += l.empty() ? "\n" : std::format( "  {}\n", l );
        }
        at = end == std::string_view::npos ? text.size() : end + 1;
    }
    return out;
}

[[nodiscard]] std::string in_place_text()
{
    return std::format(
        "schema_version: 1\nkind: scenario\nuniverse:\n{}trajectory:\n{}problem:\n{}", indented( universe_text ),
        indented( trajectory_text ), indented( problem_text ) );
}

void write_file( const fs::path& path, std::string_view text )
{
    std::ofstream out( path );
    out << text;
}

// A directory of the scenario's files of its own (each test case's, each process's: ctest runs the cases and the
// presets side by side), removed at the end.
class Files
{
public:
    explicit Files( std::string_view name )
        : dir_( fs::temp_directory_path() / std::format( "lunorbit_scenario_{}_{}", name, ::getpid() ) )
    {
        fs::remove_all( dir_ );
        fs::create_directories( dir_ / "universe" );
        write_file( dir_ / "earth.yaml", universe_text );
        write_file( dir_ / "raise.yaml", trajectory_text );
        write_file( dir_ / "problem.yaml", problem_text );
        write_file(
            dir_ / "scenario.yaml", "schema_version: 1\nkind: scenario\nuniverse: earth.yaml\ntrajectory: "
                                    "raise.yaml\nproblem: problem.yaml\n" );
    }
    Files( const Files& ) = delete;
    Files& operator=( const Files& ) = delete;
    Files( Files&& ) = delete;
    Files& operator=( Files&& ) = delete;
    ~Files()
    {
        std::error_code ec;
        fs::remove_all( dir_, ec );
    }

    [[nodiscard]] const fs::path& dir() const { return dir_; }

private:
    fs::path dir_;
};

[[nodiscard]] pr::Scenario read( std::string_view text, const fs::path& file )
{
    auto s = pr::read_scenario( text, file.string() );
    if ( !s )
    {
        for ( const lunorbit::Error& e : s.error() )
        {
            UNSCOPED_INFO( std::format( "{}: {}: {}", e.source, e.path, e.message ) );
        }
    }
    REQUIRE( s );
    return std::move( *s );
}

// The errors of a scenario read, each as "source: path: message".
[[nodiscard]] std::vector< std::string > errors_of( std::string_view text, const fs::path& file )
{
    const auto s = pr::read_scenario( text, file.string() );
    REQUIRE( !s.has_value() );
    std::vector< std::string > out;
    for ( const lunorbit::Error& e : s.error() )
    {
        out.push_back( std::format( "{}: {}: {}", e.source, e.path, e.message ) );
    }
    return out;
}

[[nodiscard]] std::string text_of( const char* path )
{
    std::ifstream in( path );
    return { std::istreambuf_iterator< char >( in ), std::istreambuf_iterator< char >() };
}

void same( const pr::Scenario& a, const pr::Scenario& b )
{
    CHECK( dyn::write_universe( a.universe ) == dyn::write_universe( b.universe ) );
    CHECK( dyn::write_trajectory( a.trajectory ) == dyn::write_trajectory( b.trajectory ) );
    REQUIRE( a.problem.has_value() == b.problem.has_value() );
    if ( a.problem && b.problem )
    {
        CHECK( pr::write_problem( *a.problem ) == pr::write_problem( *b.problem ) );
    }
}

TEST_CASE(
    "Scenario documents: by paths and in place, the same descriptions (spec 0032 increment 4.6)",
    "[problem][scenario]" )
{
    const Files files( "paths" );
    const pr::Scenario by_paths =
        read( text_of( ( files.dir() / "scenario.yaml" ).string().c_str() ), files.dir() / "scenario.yaml" );
    const auto loaded = pr::load_scenario( files.dir() / "scenario.yaml" );
    REQUIRE( loaded );
    same( by_paths, *loaded );
    const pr::Scenario in_place = read( in_place_text(), files.dir() / "in-place.yaml" );
    same( by_paths, in_place );
    REQUIRE( in_place.problem );
    CHECK( in_place.problem.value_or( pr::ProblemDescription{} ).constraints.size() == 1 );
    CHECK( in_place.trajectory.timeline.size() == 3 );

    // Without a problem; the header of a document in place may be written.
    const pr::Scenario no_problem = read(
        std::format(
            "schema_version: 1\nkind: scenario\nuniverse: earth.yaml\ntrajectory:\n  schema_version: 2\n  kind: "
            "trajectory\n{}",
            indented( trajectory_text ) ),
        files.dir() / "no-problem.yaml" );
    CHECK( !no_problem.problem.has_value() );
    CHECK( dyn::write_trajectory( no_problem.trajectory ) == dyn::write_trajectory( by_paths.trajectory ) );

    // The variables before anything runs.
    const std::vector< dyn::TrajectoryVariable > v = pr::variables( in_place );
    REQUIRE( v.size() == 1 );
    CHECK( v[0].path == "timeline.burn.end" );
    CHECK( v[0].value == 2000.0 );
    CHECK( v[0].scale == 60.0 );
}

TEST_CASE(
    "Scenario documents: the universe's data files from its own directory (spec 0032 increment 4.6)",
    "[problem][scenario]" )
{
    const Files files( "data" );
    const std::string with_files = std::string{ universe_text } + "ephemerides:\n  - de.bsp\n  - /data/abs.bsp\n";
    write_file( files.dir() / "universe" / "earth.yaml", with_files );
    const pr::Scenario s = read(
        "schema_version: 1\nkind: scenario\nuniverse: universe/earth.yaml\ntrajectory: raise.yaml\n",
        files.dir() / "s.yaml" );
    REQUIRE( s.universe.ephemerides.size() == 2 );
    const fs::path dir = fs::absolute( files.dir() ).lexically_normal();
    CHECK( s.universe.ephemerides[0] == dir / "universe" / "de.bsp" );
    CHECK( s.universe.ephemerides[1] == fs::path{ "/data/abs.bsp" } );

    // In place: from the scenario's directory.
    const pr::Scenario here = read(
        std::format(
            "schema_version: 1\nkind: scenario\nuniverse:\n{}  ephemerides:\n    - de.bsp\ntrajectory: raise.yaml\n",
            indented( universe_text ) ),
        files.dir() / "s.yaml" );
    REQUIRE( here.universe.ephemerides.size() == 1 );
    CHECK( here.universe.ephemerides[0] == dir / "de.bsp" );
}

TEST_CASE( "Scenario documents: the errors located in each file (spec 0032 increment 4.6)", "[problem][scenario]" )
{
    const Files files( "errors" );
    const fs::path s = files.dir() / "s.yaml";
    const std::string at = s.string();
    using V = std::vector< std::string >;
    // The scenario's own: an unknown key, a part missing, a part neither a path nor a mapping, its kind.
    CHECK(
        errors_of( "schema_version: 1\nkind: scenario\nunivers: earth.yaml\ntrajectory: raise.yaml\n", s ) ==
        V{ at + ":3:1: univers: unknown key 'univers' (expected universe, trajectory or problem); did you mean "
                "'universe'?",
           at + ":1:1: : missing key 'universe'" } );
    CHECK(
        errors_of( "schema_version: 1\nkind: scenario\nuniverse:\n  - earth.yaml\ntrajectory: raise.yaml\n", s ) ==
        V{ at + ":3:1: universe: expected the path of a universe file or a universe in place (a mapping), got a "
                "sequence" } );
    CHECK(
        errors_of( "schema_version: 1\nkind: trajectory\nuniverse: earth.yaml\ntrajectory: raise.yaml\n", s ) ==
        V{ at + ":2:7: kind: expected kind 'scenario', got 'trajectory'" } );
    // A document in place: located in the scenario, its path from the scenario's top.
    std::string text = in_place_text();
    text.replace( text.rfind( "dynamics: kepler" ), 16, "dynamics: keplr" );
    CHECK(
        errors_of( text, s ) ==
        V{ at + ":46:17: trajectory.timeline.burn.dynamics: no UniverseDynamics named 'keplr' (defined: kepler); did "
                "you mean 'kepler'?" } );
    const V kind = errors_of(
        "schema_version: 1\nkind: scenario\nuniverse: earth.yaml\ntrajectory:\n  kind: problem\n  name: x\n", s );
    REQUIRE( kind.size() == 2 ); // and its timeline missing
    CHECK( kind[1] == at + ":5:9: trajectory.kind: expected kind 'trajectory', got 'problem'" );
    // A file's: located in its own, or at its path where it cannot be read.
    const fs::path bad = files.dir() / "bad.yaml";
    write_file(
        bad, "schema_version: 1\nkind: problem\nname: p\nconstraints:\n  c: Earth.semi_major_axis = 7 km @ brn.end\n" );
    CHECK(
        errors_of(
            "schema_version: 1\nkind: scenario\nuniverse: earth.yaml\ntrajectory: raise.yaml\nproblem: bad.yaml\n",
            s ) == V{ bad.string() + ":5:6: constraints.c.at: no Arc named 'brn' (defined: first, burn); did you mean "
                                     "'burn'?" } );
    const V missing =
        errors_of( "schema_version: 1\nkind: scenario\nuniverse: earth.yaml\ntrajectory: missing.yaml\n", s );
    REQUIRE( missing.size() == 1 );
    CHECK( missing[0].starts_with( at + ":4:13: trajectory: cannot open" ) );
}

TEST_CASE( "Scenario documents: solved, written and read back (spec 0032 increment 4.6)", "[problem][scenario]" )
{
    const Files files( "solved" );
    const pr::Scenario s = read( in_place_text(), files.dir() / "s.yaml" );
    const pr::SolveSettings settings{ .flight = { .options = { .rtol = 1e-12, .atol = 1e-12 } } };
    const auto solution = pr::solve( s, settings );
    REQUIRE( solution );
    std::println(
        "  the scenario solved: {} after {} iterations, {:.6f} s", pr::stop_name( solution->stop ),
        solution->iterations, solution->variables.front().value );
    CHECK( solution->converged );
    CHECK( solution->met );
    REQUIRE( solution->rows.size() == 1 );
    CHECK( std::abs( solution->rows.front().value - 7010.0 ) <= 1e-3 );

    // The solved scenario written and read back: the same descriptions, and the same text again.
    const pr::Scenario answer = pr::solved_scenario( s, *solution );
    const std::string written = pr::write_scenario( answer );
    const pr::Scenario back = read( written, files.dir() / "written.yaml" );
    same( answer, back );
    CHECK( pr::write_scenario( back ) == written );
    CHECK( written.find( "schema_version: 1\nkind: scenario\nuniverse:\n  name: earth\n" ) == 0 );

    // In the units as read (increment 4.7): the values unchanged as written, the solved duration in seconds with its
    // bounds and scale as read; without the texts, in the internal units.
    INFO( written );
    CHECK( written.find( "        semi_major_axis: 7000 km\n" ) != std::string::npos );
    CHECK( written.find( "        inclination: 30 deg\n" ) != std::string::npos );
    CHECK( written.find( "        thrust: 1 N\n" ) != std::string::npos );
    CHECK( written.find( "    gm: 398600.4415 km^3/s^2\n" ) != std::string::npos );
    const std::size_t duration = written.rfind( "    end: " );
    REQUIRE( duration != std::string::npos );
    const std::string line = written.substr( duration, written.find( '\n', duration ) - duration );
    CHECK( line.starts_with( std::format( "    end: {:.2f}", solution->variables.front().value ).substr( 0, 13 ) ) );
    CHECK( line.ends_with( " s in (0 s, 8000 s) | 60 s" ) );
    CHECK( written.find( "  target: Earth.semi_major_axis = 7010 km @ burn.end | 1 m\n" ) != std::string::npos );
    // A solve with nothing to move (no problem, no meetings) keeps the values' bits: written as read.
    const auto alone = pr::solve( s.universe, s.trajectory, pr::ProblemDescription{}, settings );
    REQUIRE( alone );
    CHECK( alone->variables.front().value == 2000.0 );
    CHECK(
        pr::write_scenario( pr::solved_scenario( s, *alone ) )
            .contains( "    end: 2000 s in (0 s, 8000 s) | 60 s\n" ) );
    const pr::Scenario bare{ .universe = solution->universe, .trajectory = solution->trajectory, .problem = s.problem };
    const std::string internal = pr::write_scenario( bare );
    CHECK( internal.find( "        inclination: 0.5235987755982989 rad\n" ) != std::string::npos );
}

TEST_CASE(
    "Scenario documents: an inclination through 0 written in its range (spec 0032 section 12.9)",
    "[problem][scenario]" )
{
    const Files files( "folded" );
    pr::Scenario s = read( in_place_text(), files.dir() / "s.yaml" );
    const auto orbit_of = []( pr::Scenario& of ) -> dyn::KeplerianOrbit&
    { return std::get< dyn::KeplerianOrbit >( *of.trajectory.timeline.front().orbit ); };
    orbit_of( s ).inclination.value = -0.01;
    const double node = orbit_of( s ).node.value;
    const std::string written = pr::write_scenario( s );
    INFO( written );
    pr::Scenario back = read( written, files.dir() / "written.yaml" );
    const dyn::KeplerianOrbit& k = orbit_of( back );
    CHECK( std::abs( k.inclination.value - 0.01 ) < 1e-15 );
    CHECK( std::abs( k.node.value - ( node + std::numbers::pi ) ) < 1e-15 );
    CHECK( std::abs( k.argument_of_perigee.value - std::numbers::pi ) < 1e-15 );
}

TEST_CASE( "Scenario documents: the committed schema is current (spec 0032 increment 4.6)", "[problem][scenario]" )
{
    const std::string schema = pr::scenario_schema();
    INFO( "regenerate: lunorbit_print_problem_schema scenario > schema/scenario.schema.json" );
    CHECK( text_of( LUNORBIT_SCENARIO_SCHEMA_PATH ) == schema );
    CHECK( schema.find( R"("const": "scenario")" ) != std::string::npos );
    CHECK( schema.find( R"("oneOf")" ) != std::string::npos );
}

} // namespace
} // namespace lunorbit_unity_id
