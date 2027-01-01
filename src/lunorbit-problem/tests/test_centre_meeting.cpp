// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// A meeting across centres in a problem (spec 0036 section 5, test 4): an arc about the Earth forward from a fixed
// start and one about the Moon backward from a free end, held together by the meeting's rows in the later arc's
// centre: Cartesian and equinoctial (the Moon's gm), their values against DE432s read apart, and each matching solved
// back to the flight's own end. The lunar work runs on the host and the GPU alone (spec 0032 section 10).
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <format>
#include <print>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/equinoctial.hpp"
#include "lunorbit/dynamics/host/trajectory_config.hpp"
#include "lunorbit/dynamics/host/trajectory_description.hpp"
#include "lunorbit/dynamics/host/trajectory_flight.hpp"
#include "lunorbit/dynamics/host/trajectory_variables.hpp"
#include "lunorbit/dynamics/host/universe.hpp"
#include "lunorbit/dynamics/host/universe_config.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/problem/host/problem_config.hpp"
#include "lunorbit/problem/host/problem_rows.hpp"
#include "lunorbit/problem/host/scenario_problem.hpp"
#include "lunorbit/problem/host/scenario_solve.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/config.hpp"
#include "lunorbit/time_frames/host/spk_kernels.hpp"

namespace lunorbit_unity_id
{
namespace
{

namespace dyn = lunorbit::dynamics;
namespace pr = lunorbit::problem;
using Tdb = lunorbit::time_frames::Epoch< lunorbit::time_frames::TimeScale::TDB >;
using lunorbit::Vec3d;
using lunorbit::Vec6d;

constexpr double moon_gm = 4902.800066;

void report( const std::vector< lunorbit::Error >& errors )
{
    for ( const lunorbit::Error& e : errors )
    {
        UNSCOPED_INFO( e.path << ": " << e.message );
    }
}

// The Earth, the Moon and the Sun from DE432s; a dynamics about the Earth and one about the Moon, each with the other
// two bodies' pull.
[[nodiscard]] const dyn::UniverseDescription& universe()
{
    static const dyn::UniverseDescription u = []
    {
        const std::string text = std::format(
            R"(schema_version: 1
kind: universe
name: earth-moon
ephemerides:
  - {}
bodies:
  - name: Earth
    gm: 398600.4415 km^3/s^2
  - name: Moon
    gm: {} km^3/s^2
  - name: Sun
    gm: 132712440041.9394 km^3/s^2
spacecraft:
  - name: sat
dynamics:
  - name: geo
    center: Earth
    span:
      start: 2026-01-01T00:00:00 TDB
      end: 2026-01-15T00:00:00 TDB
    forces:
      - type: point_mass
        body: Earth
      - type: third_body
        body: Moon
      - type: third_body
        body: Sun
  - name: seleno
    center: Moon
    span:
      start: 2026-01-01T00:00:00 TDB
      end: 2026-01-15T00:00:00 TDB
    forces:
      - type: point_mass
        body: Moon
      - type: third_body
        body: Earth
      - type: third_body
        body: Sun
)",
            LUNORBIT_DE432S_PATH, moon_gm );
        auto r = dyn::read_universe( text, "earth-moon.yaml" );
        if ( !r )
        {
            report( r.error() );
        }
        REQUIRE( r );
        auto resolved = dyn::resolve_universe( *r );
        REQUIRE( resolved );
        return resolved.value_or( dyn::UniverseDescription{} );
    }();
    return u;
}

[[nodiscard]] Tdb epoch_of( std::string_view text )
{
    auto e = lunorbit::config::Scalar< Tdb >::read( text );
    REQUIRE( e );
    return e.value_or( Tdb{} );
}

// The Moon about the Earth from DE432s, read apart from the flight's chains.
[[nodiscard]] Vec6d moon_at( const Tdb& t )
{
    static const lunorbit::time_frames::SpkKernels kernels = []
    {
        lunorbit::time_frames::SpkKernels k;
        REQUIRE( k.load_file( LUNORBIT_DE432S_PATH ) );
        return k;
    }();
    const auto s = kernels.state( 301, 399, t, 0.0 );
    REQUIRE( s );
    Vec6d out;
    for ( int i = 0; i < 6; ++i )
    {
        out[i] = ( *s )[static_cast< std::size_t >( i )];
    }
    return out;
}

// A Cartesian orbit's lines: each component's value, `~` before each where free.
[[nodiscard]] std::string orbit_lines( std::string_view center, const Vec6d& x, bool free )
{
    const char* mark = free ? "~" : "";
    return std::format(
        R"(    orbit:
      type: cartesian
      center: {}
      frame: icrf
      x: {}{:.17g} km
      y: {}{:.17g} km
      z: {}{:.17g} km
      vx: {}{:.17g} km/s
      vy: {}{:.17g} km/s
      vz: {}{:.17g} km/s
)",
        center, mark, x[0], mark, x[1], mark, x[2], mark, x[3], mark, x[4], mark, x[5] );
}

// The flyby's start about the Earth: 21 000 km from the Moon, moving away from it at 0.36 km/s.
[[nodiscard]] Vec6d start_state()
{
    Vec6d x = moon_at( epoch_of( "2026-01-05T00:00:00 TDB" ) );
    x.head< 3 >() += Vec3d{ 20000.0, 5000.0, 3000.0 };
    x.tail< 3 >() += Vec3d{ 0.2, 0.3, 0.0 };
    return x;
}

// `out` about the Earth for 6 hours from the control point `depart`; `in` about the Moon for 12 hours, either
// continued from `out` or flown backward from the control point `arrive` at `end`, its components free, to the match
// `meet`.
[[nodiscard]] dyn::TrajectoryDescription trajectory( const Vec6d* end )
{
    std::string text = std::format(
        R"(schema_version: 2
kind: trajectory
name: flyby
spacecraft: sat
timeline:
  - name: depart
    type: control
    epoch: 2026-01-05T00:00:00 TDB
    mass: 1000 kg
{}  - name: out
    dynamics: geo
    end: 6 h
)",
        orbit_lines( "Earth", start_state(), false ) );
    if ( end != nullptr )
    {
        text += "  - name: meet\n    type: match\n";
    }
    text += "  - name: in\n    dynamics: seleno\n    end: 12 h\n";
    if ( end != nullptr )
    {
        text += std::format(
            R"(  - name: arrive
    type: control
    epoch: 2026-01-05T18:00:00 TDB
    mass: 1000 kg
{})",
            orbit_lines( "Moon", *end, true ) );
    }
    auto t = dyn::read_trajectory( text, universe() );
    if ( !t )
    {
        report( t.error() );
    }
    REQUIRE( t );
    return t.value_or( dyn::TrajectoryDescription{} );
}

[[nodiscard]] pr::ProblemDescription problem( const dyn::TrajectoryDescription& t, std::string_view matching )
{
    auto p = pr::read_problem(
        std::format( "schema_version: 1\nkind: problem\nname: meeting\nmatching:\n{}", matching ), universe(), t );
    if ( !p )
    {
        report( p.error() );
    }
    REQUIRE( p );
    return p.value_or( pr::ProblemDescription{} );
}

const dyn::Options tight{ .rtol = 1e-13, .atol = 1e-13 };

[[nodiscard]] dyn::TrajectoryFlight fly( const dyn::TrajectoryDescription& t )
{
    auto f = dyn::fly_trajectory( universe(), t, { .options = tight } );
    if ( !f )
    {
        report( f.error() );
    }
    REQUIRE( f );
    return f.value_or( dyn::TrajectoryFlight{} );
}

[[nodiscard]] double row( const pr::ProblemRows& r, std::string_view name )
{
    const auto at = std::ranges::find( r.rows, name, &pr::ProblemRow::name );
    REQUIRE( at != r.rows.end() );
    return at->value;
}

} // namespace

TEST_CASE( "Across centres: a meeting's rows in the later centre, solved (spec 0036 test 4)", "[problem][lunar]" )
{
    // The flight's own end about the Moon, and a first guess 100 km and 10 m/s off it.
    const Vec6d end = fly( trajectory( nullptr ) ).arcs[1].end.x;
    Vec6d guess = end;
    guess.head< 3 >() += Vec3d{ 60.0, -70.0, 40.0 };
    guess.tail< 3 >() += Vec3d{ 0.006, 0.005, -0.006 };
    const dyn::TrajectoryDescription t = trajectory( &guess );

    SECTION( "the rows' values: the earlier side about the Moon, the elements with its gm" )
    {
        const pr::ProblemDescription p = problem( t, "  elements: equinoctial\n  tolerance: 1e-11\n" );
        auto setup = pr::rows_setup( p, t, universe() );
        REQUIRE( setup );
        const dyn::TrajectoryFlight f = fly( t );
        auto r = pr::problem_rows( *setup, f );
        REQUIRE( r );
        const Vec6d earlier = f.arcs[0].end.x - moon_at( f.arcs[0].end.epoch );
        const auto ea = dyn::equinoctial( earlier, moon_gm );
        const auto eb = dyn::equinoctial( Vec6d{ f.arcs[1].start.x }, moon_gm );
        const double larger = std::max( ea.p, eb.p );
        CHECK( std::abs( row( *r, "meet.p" ) - ( eb.p - ea.p ) / larger ) < 1e-12 );
        CHECK( std::abs( row( *r, "meet.f" ) - ( eb.f - ea.f ) ) < 1e-12 );
        CHECK( std::abs( row( *r, "meet.h" ) - ( eb.h - ea.h ) ) < 1e-12 );
        CHECK( std::abs( row( *r, "meet.p" ) ) > 1e-4 );
    }
    SECTION( "solved, Cartesian and equinoctial" )
    {
        for ( const auto& [name, matching] : std::array< std::pair< std::string_view, std::string_view >, 2 >{
                  { { "Cartesian", "  elements: cartesian\n  position: 1 mm\n  velocity: 0.001 mm/s\n" },
                    { "equinoctial", "  elements: equinoctial\n  tolerance: 1e-11\n" } } } )
        {
            auto s = pr::solve( universe(), t, problem( t, matching ), { .flight = { .options = tight } } );
            if ( !s )
            {
                report( s.error() );
            }
            REQUIRE( s );
            CHECK( s->converged );
            const dyn::StateDescription at = dyn::state_of( s->trajectory.timeline[4] );
            const auto* o = std::get_if< dyn::CartesianOrbit >( &at.orbit );
            REQUIRE( o != nullptr );
            const Vec6d solved{ o->x.value, o->y.value, o->z.value, o->vx.value, o->vy.value, o->vz.value };
            std::println(
                "  {}: {} iterations, the end {:.3e} km, {:.3e} km/s from the flight's", name, s->iterations,
                ( solved - end ).head< 3 >().norm(), ( solved - end ).tail< 3 >().norm() );
            CHECK( ( solved - end ).head< 3 >().norm() < 1e-6 );
            CHECK( ( solved - end ).tail< 3 >().norm() < 1e-11 );
        }
    }
}

} // namespace lunorbit_unity_id
