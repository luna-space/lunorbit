// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// The shadow's functions (spec 0037 section 2, increment 37.1): the light a body leaves at a point and its two
// contacts, about the Moon with the Moon and the Earth as occulters; test 1 against mpmath's quadrature of the Sun's
// disc on SpiceyPy's states (oracle/independent/gen_shadow_reference.py), test 2 the partials against central
// differences, an arc until the shadow's contacts, the errors. The lunar work runs on the host and the GPU alone (spec
// 0032 section 10).
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <format>
#include <fstream>
#include <map>
#include <print>
#include <sstream>
#include <string>
#include <string_view>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/host/trajectory_config.hpp"
#include "lunorbit/dynamics/host/trajectory_description.hpp"
#include "lunorbit/dynamics/host/trajectory_flight.hpp"
#include "lunorbit/dynamics/host/universe.hpp"
#include "lunorbit/dynamics/host/universe_config.hpp"
#include "lunorbit/host/config/adjustable.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/problem/host/problem_config.hpp"
#include "lunorbit/problem/host/problem_rows.hpp"
#include "lunorbit/problem/host/scenario_problem.hpp"
#include "lunorbit/time_frames/host/config.hpp"

namespace lunorbit_unity_id
{
namespace
{

namespace dyn = lunorbit::dynamics;
namespace pr = lunorbit::problem;
namespace cfg = lunorbit::config;
using Tdb = lunorbit::time_frames::Epoch< lunorbit::time_frames::TimeScale::TDB >;

void report( const std::vector< lunorbit::Error >& errors )
{
    for ( const lunorbit::Error& e : errors )
    {
        UNSCOPED_INFO( e.path << ": " << e.message );
    }
}

// The Moon, the Earth and the Sun from DE440s about the Moon, DE440's gm; the Moon's radius by its shape, the Earth's
// and the Sun's from pck00011's BODYnnn_RADII (both of spec 0037 section 2's sources). `bodies` and `forces` replace
// the bodies and the third bodies' forces.
constexpr std::string_view third_bodies = R"(      - type: third_body
        body: Earth
      - type: third_body
        body: Sun
)";

[[nodiscard]] std::string universe_text( std::string_view bodies = {}, std::string_view forces = third_bodies )
{
    const std::string listed = bodies.empty() ? std::string{ R"(  - name: Moon
    gm: 4902.800118 km^3/s^2
    shape:
      equatorial_radius: 1737.4 km
  - name: Earth
    gm: 398600.435507 km^3/s^2
  - name: Sun
    gm: 132712440041.279419 km^3/s^2
)" }
                                              : std::string{ bodies };
    return std::format(
        R"(schema_version: 1
kind: universe
name: shadow
constants:
  - {}
ephemerides:
  - {}
bodies:
{}spacecraft:
  - name: probe
dynamics:
  - name: selene
    center: Moon
    forces:
      - type: point_mass
        body: Moon
{})",
        LUNORBIT_PCK_PATH, LUNORBIT_DE440S_PATH, listed, forces );
}

[[nodiscard]] dyn::UniverseDescription read_universe(
    std::string_view bodies = {}, std::string_view forces = third_bodies )
{
    auto read = dyn::read_universe( universe_text( bodies, forces ), "shadow.yaml" );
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
    return resolved.value_or( dyn::UniverseDescription{} );
}

[[nodiscard]] const dyn::UniverseDescription& universe()
{
    static const dyn::UniverseDescription u = read_universe();
    return u;
}

// One case of oracle/independent/data/shadow_reference.txt.
struct Case
{
    std::string name;
    std::string occulter;
    double seconds{ 0.0 }; // TDB from 2000-01-01T00:00:00
    std::array< double, 6 > x{};
    double light{ 0.0 };
    double penumbra{ 0.0 };
    double umbra{ 0.0 };
};

[[nodiscard]] std::vector< Case > cases()
{
    std::ifstream in{ LUNORBIT_SHADOW_REFERENCE_PATH };
    REQUIRE( in );
    std::vector< Case > out;
    std::string line;
    while ( std::getline( in, line ) )
    {
        if ( line.starts_with( '#' ) )
        {
            continue;
        }
        std::istringstream s{ line };
        Case c;
        s >> c.name >> c.occulter >> c.seconds;
        for ( double& v : c.x )
        {
            s >> v;
        }
        s >> c.light >> c.penumbra >> c.umbra;
        REQUIRE( s );
        out.push_back( std::move( c ) );
    }
    return out;
}

[[nodiscard]] Tdb at_seconds( double seconds )
{
    const auto d = lunorbit::time_frames::Duration::nearest( seconds );
    REQUIRE( d );
    return Tdb{} + d.value();
}

// Each free value's move by its path (none: 0).
using Moves = std::map< std::string, double >;

[[nodiscard]] double move( const Moves& m, const std::string& path )
{
    const auto at = m.find( path );
    return at == m.end() ? 0.0 : at->second;
}

// A coast of a minute in `selene` from the control point `start` at the case's epoch and state, the epoch and the
// state free and moved by their paths.
[[nodiscard]] dyn::TrajectoryDescription coast( const Case& c, const Moves& m = {} )
{
    const std::string o = "timeline.start.orbit.";
    const auto value = [&]( std::string_view name, std::size_t k )
    { return cfg::free( c.x[k] + move( m, o + std::string{ name } ) ); };
    dyn::TrajectoryDescription t{ .name = "shadow", .spacecraft = { .name = "probe" } };
    t.timeline.push_back(
        dyn::control_point(
            "start",
            dyn::StateDescription{
                .epoch = { .value = at_seconds( c.seconds + move( m, "timeline.start.epoch" ) ), .free = true },
                .mass = cfg::fixed( 500.0 ),
                .orbit = dyn::CartesianOrbit{ .center = { .name = "Moon" },
                                              .frame = { .name = "icrf" },
                                              .x = value( "x", 0 ),
                                              .y = value( "y", 1 ),
                                              .z = value( "z", 2 ),
                                              .vx = value( "vx", 3 ),
                                              .vy = value( "vy", 4 ),
                                              .vz = value( "vz", 5 ) } } ) );
    t.timeline.push_back(
        dyn::TimelineEntry{ .name = "coast",
                            .dynamics = { .name = "selene" },
                            .end = dyn::EndCondition{ .duration = cfg::fixed( 60.0 ) } } );
    return t;
}

[[nodiscard]] pr::ProblemDescription problem(
    const dyn::TrajectoryDescription& t, std::string_view constraints, const dyn::UniverseDescription& u = universe() )
{
    auto p = pr::read_problem(
        std::format( "schema_version: 1\nkind: problem\nname: shadow\nconstraints:\n{}", constraints ), u, t );
    if ( !p )
    {
        report( p.error() );
    }
    REQUIRE( p );
    return p.value_or( pr::ProblemDescription{} );
}

// The three functions of the occulter at a point, named NAME-light, NAME-penumbra and NAME-umbra.
[[nodiscard]] std::string the_three( std::string_view name, std::string_view occulter, std::string_view at )
{
    return std::format(
        "  {0}-light: {1}.light = 0 @ {2}\n  {0}-penumbra: {1}.penumbra = 0 rad @ {2}\n  {0}-umbra: {1}.umbra = 0 rad "
        "@ {2}\n",
        name, occulter, at );
}

const dyn::Options tight{ .rtol = 1e-13, .atol = 1e-13 };

[[nodiscard]] dyn::TrajectoryFlight fly( const dyn::TrajectoryDescription& t, bool partials )
{
    auto f = dyn::fly_trajectory( universe(), t, { .options = tight, .partials = partials } );
    if ( !f )
    {
        report( f.error() );
    }
    REQUIRE( f );
    return f.value_or( dyn::TrajectoryFlight{} );
}

[[nodiscard]] pr::ProblemRows rows_of(
    const pr::ProblemDescription& p, const dyn::TrajectoryDescription& t, const dyn::TrajectoryFlight& f )
{
    auto setup = pr::rows_setup( p, t, universe() );
    if ( !setup )
    {
        report( setup.error() );
    }
    REQUIRE( setup );
    auto r = pr::problem_rows( *setup, f );
    if ( !r )
    {
        report( { r.error() } );
    }
    REQUIRE( r );
    return r.value_or( pr::ProblemRows{} );
}

TEST_CASE( "Shadow: the light and the contacts against mpmath (spec 0037 test 1)", "[problem][lunar][shadow]" )
{
    const std::vector< Case > all = cases();
    REQUIRE( all.size() == 30 );
    double worst_light = 0.0;
    double worst_angle = 0.0;
    for ( const Case& c : all )
    {
        const dyn::TrajectoryDescription t = coast( c );
        const pr::ProblemRows r =
            rows_of( problem( t, the_three( "at", c.occulter, "coast.start" ) ), t, fly( t, false ) );
        REQUIRE( r.rows.size() == 3 );
        INFO(
            c.name << ": light " << r.rows[0].value << " against " << c.light << ", penumbra " << r.rows[1].value
                   << " against " << c.penumbra << ", umbra " << r.rows[2].value << " against " << c.umbra );
        const double light = std::abs( r.rows[0].value - c.light );
        const double angle =
            std::max( std::abs( r.rows[1].value - c.penumbra ), std::abs( r.rows[2].value - c.umbra ) );
        // The quadrature's light and the lens formula's to 1.3e-14, the angles to 1.4e-16 rad (measured).
        CHECK( light <= 1e-13 );
        CHECK( angle <= 1e-15 );
        worst_light = std::max( worst_light, light );
        worst_angle = std::max( worst_angle, angle );
    }
    std::println(
        "  the shadow's functions against mpmath ({} points about the Moon): light {:.2e}, contacts {:.2e} rad",
        all.size(), worst_light, worst_angle );
}

TEST_CASE( "Shadow: the partials against central differences (spec 0037 test 2)", "[problem][lunar][shadow]" )
{
    // The points in a penumbra or the annulus, where the three functions all move: each row's partials by the epoch
    // and the state against central differences over 1 s and 1 m (the velocity's are zero), each column's error, as
    // the change it makes, within 1e-6 of the row's largest change plus the flights' noise.
    const std::map< std::string, double > steps{
        { "timeline.start.epoch", 1.0 },     { "timeline.start.orbit.x", 1e-3 },  { "timeline.start.orbit.y", 1e-3 },
        { "timeline.start.orbit.z", 1e-3 },  { "timeline.start.orbit.vx", 1e-6 }, { "timeline.start.orbit.vy", 1e-6 },
        { "timeline.start.orbit.vz", 1e-6 },
    };
    double worst = 0.0;
    std::size_t cases_checked = 0;
    for ( const Case& c : cases() )
    {
        if ( !c.name.contains( "penumbra" ) && !c.name.contains( "annulus-partial" ) )
        {
            continue;
        }
        ++cases_checked;
        const dyn::TrajectoryDescription t = coast( c );
        const pr::ProblemDescription p = problem( t, the_three( "at", c.occulter, "coast.start" ) );
        const dyn::TrajectoryFlight reference = fly( t, true );
        const pr::ProblemRows nominal = rows_of( p, t, reference );
        const std::size_t n = reference.variables.size();
        REQUIRE( n == 7 );
        std::vector< std::array< double, 3 > > difference( n );
        std::vector< double > h( n, 0.0 );
        for ( std::size_t j = 0; j < n; ++j )
        {
            const std::string& path = reference.variables[j].path;
            const auto step = steps.find( path );
            INFO( path );
            REQUIRE( step != steps.end() );
            h[j] = step->second;
            const dyn::TrajectoryDescription up = coast( c, { { path, h[j] } } );
            const dyn::TrajectoryDescription down = coast( c, { { path, -h[j] } } );
            const pr::ProblemRows a = rows_of( p, up, fly( up, false ) );
            const pr::ProblemRows b = rows_of( p, down, fly( down, false ) );
            for ( std::size_t i = 0; i < 3; ++i )
            {
                difference[j][i] = ( a.rows[i].value - b.rows[i].value ) / ( 2.0 * h[j] );
            }
        }
        for ( std::size_t i = 0; i < 3; ++i )
        {
            const pr::ProblemRow& row = nominal.rows[i];
            std::vector< double > analytic( n, 0.0 );
            for ( std::size_t k = 0; k < row.columns.size(); ++k )
            {
                analytic[row.columns[k]] = row.partials[k];
            }
            double largest = 0.0;
            for ( std::size_t j = 0; j < n; ++j )
            {
                largest = std::max( largest, std::abs( analytic[j] ) * h[j] );
            }
            const double allowed = 1e-6 * largest + 1e-14;
            for ( std::size_t j = 0; j < n; ++j )
            {
                const double error = std::abs( analytic[j] - difference[j][i] ) * h[j];
                INFO(
                    std::format(
                        "{} {} by {}: {:.9e} against {:.9e}", c.name, row.name, reference.variables[j].path,
                        analytic[j], difference[j][i] ) );
                CHECK( error <= allowed );
                worst = std::max( worst, error / allowed );
            }
        }
    }
    CHECK( cases_checked == 10 );
    std::println(
        "  the shadow's partials against central differences ({} points): at most {:.3g} of their allowance",
        cases_checked, worst );
}

TEST_CASE( "Shadow: an arc until the Moon's penumbra and umbra (spec 0037 section 2)", "[problem][lunar][shadow]" )
{
    // A circle 100 km above the Moon through the Sun's line: from the sunward side a coast `day` until the penumbra's
    // outer contact (falling), then `dusk` until the inner contact (falling); the light 1 and 0 there, the contacts 0.
    const Tdb t0 = at_seconds( 9506.0 * 86400.0 );
    const std::array< Tdb, 1 > epochs{ t0 };
    const auto sun = dyn::body_states( universe(), "Sun", "Moon", epochs );
    REQUIRE( sun );
    // From kept ephemerides the same bits (spec 0040 test 2).
    dyn::FlightModels kept;
    for ( int k = 0; k < 2; ++k )
    {
        const auto kernels = dyn::kept_ephemerides( universe(), kept );
        REQUIRE( kernels );
        const auto again = dyn::body_states( universe(), "Sun", "Moon", epochs, {}, *kernels );
        REQUIRE( again );
        CHECK( *again == *sun );
    }
    const lunorbit::Vec3d s = ( *sun )[0].head< 3 >().normalized();
    const lunorbit::Vec3d n = s.cross( lunorbit::Vec3d::UnitZ() ).normalized();
    const double radius = 1837.4;
    const lunorbit::Vec3d r = radius * s;
    const lunorbit::Vec3d v = std::sqrt( 4902.800118 / radius ) * n;
    const std::string text = std::format(
        R"(schema_version: 2
kind: trajectory
name: eclipse
spacecraft: probe
timeline:
  - name: start
    type: control
    epoch: 9506 TDB
    mass: 500 kg
    orbit:
      type: cartesian
      center: Moon
      frame: icrf
      x: {:.17g} km
      y: {:.17g} km
      z: {:.17g} km
      vx: {:.17g} km/s
      vy: {:.17g} km/s
      vz: {:.17g} km/s
  - name: day
    dynamics: selene
    end: Moon.penumbra = 0 rad falling
  - name: dusk
    dynamics: selene
    end: Moon.umbra = 0 rad falling
)",
        r[0], r[1], r[2], v[0], v[1], v[2] );
    auto t = dyn::read_trajectory( text, universe() );
    if ( !t )
    {
        report( t.error() );
    }
    REQUIRE( t );
    const dyn::TrajectoryFlight f = fly( *t, false );
    REQUIRE( f.arcs.size() == 2 );
    const pr::ProblemRows rows = rows_of(
        problem( *t, the_three( "day", "Moon", "day.end" ) + the_three( "dusk", "Moon", "dusk.end" ) ), *t, f );
    REQUIRE( rows.rows.size() == 6 );
    const double entry = ( f.arcs[0].end.epoch - t0 ).to_seconds();
    const double penumbra = ( f.arcs[1].end.epoch - f.arcs[0].end.epoch ).to_seconds();
    std::println(
        "  a circle 100 km above the Moon: the penumbra from {:.3f} s, the umbra {:.3f} s later; the contacts there "
        "{:.1e} and {:.1e} rad, the light 1 - {:.1e} and {:.1e}",
        entry, penumbra, rows.rows[1].value, rows.rows[5].value, 1.0 - rows.rows[0].value, rows.rows[3].value );
    CHECK( std::abs( rows.rows[1].value ) <= 1e-12 );
    CHECK( std::abs( rows.rows[5].value ) <= 1e-12 );
    CHECK( rows.rows[0].value >= 1.0 - 1e-12 );
    CHECK( rows.rows[3].value <= 1e-12 );
    CHECK( rows.rows[2].value > 0.0 ); // the umbra's contact still ahead at the penumbra's
    CHECK( penumbra > 5.0 );
    CHECK( penumbra < 20.0 );
    // Over the arcs (rows at their places, spec 0032 section 7.5): the outer contact positive over the day and negative
    // over the dusk, the inner positive over both; the rows' range met at every place.
    const pr::ProblemDescription over = problem(
        *t, "  lit: Moon.penumbra >= 0 rad over day\n"
            "  dim: Moon.penumbra <= 0 rad over dusk\n"
            "  short: Moon.umbra >= 0 rad over dusk\n" );
    auto setup = pr::rows_setup( over, *t, universe() );
    if ( !setup )
    {
        report( setup.error() );
    }
    REQUIRE( setup );
    auto flown = dyn::fly_trajectory( universe(), *t, { .options = tight, .places = pr::flight_places( *setup ) } );
    REQUIRE( flown );
    auto at_places = pr::problem_rows( *setup, *flown );
    REQUIRE( at_places );
    std::map< std::string, std::size_t > counted;
    for ( const pr::ProblemRow& row : at_places->rows )
    {
        INFO( row.name << " " << row.value << " in [" << row.lower << ", " << row.upper << "]" );
        CHECK( row.value >= row.lower - 1e-12 );
        CHECK( row.value <= row.upper + 1e-12 );
        ++counted[row.name.substr( 0, row.name.find( '[' ) )];
    }
    std::println(
        "  over the arcs: {} places over the day, {} and {} over the dusk", counted["constraints.lit"],
        counted["constraints.dim"], counted["constraints.short"] );
    CHECK( counted["constraints.lit"] > 2 );
    CHECK( counted["constraints.dim"] >= 2 );
    CHECK( counted["constraints.short"] >= 2 );
}

TEST_CASE( "Shadow: the errors (spec 0037 section 2)", "[problem][lunar][shadow]" )
{
    const Case c{ .name = "errors", .occulter = "Moon", .seconds = 9506.0 * 86400.0, .x = { 0.0, 0.0, 3000.0, 1.0 } };
    const dyn::TrajectoryDescription t = coast( c );
    const auto error_of = [&]( const dyn::UniverseDescription& u, std::string_view constraints ) -> std::string
    {
        const pr::ProblemDescription p = problem( t, constraints, u );
        auto setup = pr::rows_setup( p, t, u );
        REQUIRE( !setup );
        std::string out;
        for ( const lunorbit::Error& e : setup.error() )
        {
            out += e.path + ": " + e.message + "\n";
        }
        INFO( out );
        return out;
    };
    // The Sun as the occulter; a universe without the Sun; a body without a radius (Mars's barycentre).
    CHECK( error_of( universe(), "  sun: Sun.light = 1 @ coast.start\n" )
               .contains( "constraints.sun.body: the Sun casts no shadow of its own" ) );
    const dyn::UniverseDescription no_sun = read_universe(
        R"(  - name: Moon
    gm: 4902.800118 km^3/s^2
  - name: Earth
    gm: 398600.435507 km^3/s^2
)",
        R"(      - type: third_body
        body: Earth
)" );
    CHECK( error_of( no_sun, "  dark: Earth.light = 1 @ coast.start\n" )
               .contains( "the shadow's light is the Sun: add it to the universe's bodies (NAIF id 10)" ) );
    const dyn::UniverseDescription mars = read_universe(
        R"(  - name: Moon
    gm: 4902.800118 km^3/s^2
  - name: Sun
    gm: 132712440041.279419 km^3/s^2
  - name: Mars
    naif_id: 4
    gm: 42828.375214 km^3/s^2
)",
        R"(      - type: third_body
        body: Sun
)" );
    CHECK( error_of( mars, "  far: Mars.penumbra = 1 rad @ coast.start\n" )
               .contains( "constraints.far.body: the shadow needs Mars's radius" ) );
}

} // namespace
} // namespace lunorbit_unity_id
