// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// The functions in the Moon's axes (spec 0034 section 2.4, increment 34.3, test 4's second part): the place over the
// Moon in its mean Earth frame, its principal axes and the IAU model; a state's components in the mean Earth frame;
// two stations on the Moon and their look; osculating elements in the Moon's equator of date and in its mean Earth
// frame; each at an orbit's point against SpiceyPy's (oracle/independent/gen_moon_place_reference.py), two orbits at
// three epochs. The lunar work runs on the host and the GPU alone (spec 0032 section 10).
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <format>
#include <fstream>
#include <functional>
#include <map>
#include <numbers>
#include <print>
#include <sstream>
#include <string>
#include <string_view>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/host/integrate.hpp"
#include "lunorbit/dynamics/host/trajectory_config.hpp"
#include "lunorbit/dynamics/host/trajectory_description.hpp"
#include "lunorbit/dynamics/host/trajectory_flight.hpp"
#include "lunorbit/dynamics/host/universe.hpp"
#include "lunorbit/dynamics/host/universe_config.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/problem/host/problem_config.hpp"
#include "lunorbit/problem/host/problem_rows.hpp"
#include "lunorbit/problem/host/scenario_problem.hpp"
#include "lunorbit/time_frames/host/pck_kernels.hpp"

namespace lunorbit_unity_id
{
namespace
{

namespace dyn = lunorbit::dynamics;
namespace pr = lunorbit::problem;

void report( const std::vector< lunorbit::Error >& errors )
{
    for ( const lunorbit::Error& e : errors )
    {
        UNSCOPED_INFO( e.path << ": " << e.message );
    }
}

// The Moon on the sphere of 1737.4 km with its three models' files, a point-mass dynamics about it, its axes and two
// stations in its mean Earth frame (the oracle's).
[[nodiscard]] const dyn::UniverseDescription& universe()
{
    static const dyn::UniverseDescription u = []
    {
        const std::string text = std::format(
            R"(schema_version: 1
kind: universe
name: moon
constants:
  - {}
  - {}
orientations:
  - {}
bodies:
  - name: Moon
    gm: 4902.800066 km^3/s^2
    shape:
      equatorial_radius: 1737.4 km
spacecraft:
  - name: probe
axes:
  - name: me
    type: body_fixed
    body: Moon
    model: me
  - name: pa
    type: body_fixed
    body: Moon
    model: pa
  - name: iau
    type: body_fixed
    body: Moon
    model: iau
  - name: equator
    type: equator
    body: Moon
    model: me
dynamics:
  - name: selene
    center: Moon
    forces:
      - type: point_mass
        body: Moon
stations:
  - name: north
    body: Moon
    axes: me
    latitude: 38 deg
    longitude: 105 deg
    height: 0.2 km
  - name: south
    body: Moon
    axes: me
    latitude: -89.45 deg
    longitude: -137.31 deg
    height: 1.5 km
)",
            LUNORBIT_PCK_PATH, LUNORBIT_MOON_FK_PATH, LUNORBIT_MOON_PA_BPC_PATH );
        auto read = dyn::read_universe( text, "moon.yaml" );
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

// One case of oracle/independent/data/moon_place_reference.txt: an orbit's state in J2000 at an ET epoch and SPICE's
// values by name.
struct Case
{
    std::string orbit;
    double et{ 0.0 };
    std::array< double, 6 > x{};
    std::map< std::string, double, std::less<> > values;
};

[[nodiscard]] std::vector< Case > cases()
{
    std::ifstream in{ LUNORBIT_MOON_PLACE_REFERENCE_PATH };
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
        s >> c.orbit >> c.et;
        for ( double& v : c.x )
        {
            s >> v;
        }
        std::string name;
        double value = 0.0;
        while ( s >> name >> value )
        {
            c.values[name] = value;
        }
        out.push_back( std::move( c ) );
    }
    return out;
}

// A coast of an hour about the Moon from the case's state in ICRF at its epoch (ET seconds from 2000-01-01T12:00:00
// TDB, the trajectory's day count from 2000-01-01T00:00:00 TDB).
[[nodiscard]] dyn::TrajectoryDescription coast( const Case& c )
{
    const std::string text = std::format(
        R"(schema_version: 2
kind: trajectory
name: lunar
spacecraft: probe
timeline:
  - name: start
    type: control
    epoch: {:.17g} TDB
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
  - name: coast
    dynamics: selene
    end: 1 h
)",
        ( c.et + 43200.0 ) / 86400.0, c.x[0], c.x[1], c.x[2], c.x[3], c.x[4], c.x[5] );
    auto t = dyn::read_trajectory( text, universe() );
    if ( !t )
    {
        report( t.error() );
    }
    REQUIRE( t );
    return *t;
}

// Each function at the coast's start, named as its reference with a dash: `me-longitude` is Moon.longitude(me).
constexpr std::string_view constraints = R"(  me-longitude: Moon.longitude(me) = 0 deg @ coast.start
  me-latitude: Moon.latitude(me) = 0 deg @ coast.start
  me-height: Moon.height(me) = 0 km @ coast.start
  pa-longitude: Moon.longitude(pa) = 0 deg @ coast.start
  pa-latitude: Moon.latitude(pa) = 0 deg @ coast.start
  pa-height: Moon.height(pa) = 0 km @ coast.start
  iau-longitude: Moon.longitude(iau) = 0 deg @ coast.start
  iau-latitude: Moon.latitude(iau) = 0 deg @ coast.start
  iau-height: Moon.height(iau) = 0 km @ coast.start
  me-x: Moon.x(me) = 0 km @ coast.start
  me-y: Moon.y(me) = 0 km @ coast.start
  me-z: Moon.z(me) = 0 km @ coast.start
  me-vx: Moon.vx(me) = 0 km/s @ coast.start
  me-vy: Moon.vy(me) = 0 km/s @ coast.start
  me-vz: Moon.vz(me) = 0 km/s @ coast.start
  north-elevation: north.elevation = 0 deg @ coast.start
  north-azimuth: north.azimuth = 0 deg @ coast.start
  north-range: north.range = 0 km @ coast.start
  north-range_rate: north.range_rate = 0 km/s @ coast.start
  south-elevation: south.elevation = 0 deg @ coast.start
  south-azimuth: south.azimuth = 0 deg @ coast.start
  south-range: south.range = 0 km @ coast.start
  south-range_rate: south.range_rate = 0 km/s @ coast.start
  equator-inclination: Moon.inclination(equator) = 0 deg @ coast.start
  equator-node: Moon.node(equator) = 0 deg @ coast.start
  equator-argument_of_latitude: Moon.argument_of_latitude(equator) = 0 deg @ coast.start
  me-inclination: Moon.inclination(me) = 0 deg @ coast.start
  me-node: Moon.node(me) = 0 deg @ coast.start
  me-argument_of_latitude: Moon.argument_of_latitude(me) = 0 deg @ coast.start
)";

TEST_CASE( "Moon problem: the functions in the Moon's axes against SPICE (spec 0034 test 4)", "[problem][lunar]" )
{
    const std::vector< Case > all = cases();
    REQUIRE( all.size() == 6 );
    // Test 1's bound on the rows, b = 8 eps |w| + 1e-14 (the rounding of the angle w, 2e3 to 3e3 rad here), carried to
    // each function: an angle by the rows' turn, a station's look by |r| / range more (the point's position's error
    // seen from the station); a length by |r|; a speed by |v| + omega |r| (the rate's relative error as test 1's).
    // Each value within its allowance of SPICE's.
    lunorbit::time_frames::PckKernels orientation;
    REQUIRE( orientation.load_file( LUNORBIT_MOON_PA_BPC_PATH ) );
    constexpr double omega = 2.66e-6; // rad/s, the Moon's rotation
    double worst = 0.0;
    for ( const Case& c : all )
    {
        const dyn::TrajectoryDescription t = coast( c );
        auto p = pr::read_problem(
            std::format( "schema_version: 1\nkind: problem\nname: lunar\nconstraints:\n{}", constraints ), universe(),
            t );
        if ( !p )
        {
            report( p.error() );
        }
        REQUIRE( p );
        auto setup = pr::rows_setup( *p, t, universe() );
        if ( !setup )
        {
            report( setup.error() );
        }
        REQUIRE( setup );
        auto f = dyn::fly_trajectory( universe(), t, {} );
        REQUIRE( f );
        auto r = pr::problem_rows( *setup, *f );
        if ( !r )
        {
            report( { r.error() } );
        }
        REQUIRE( r );
        REQUIRE( r->rows.size() == c.values.size() );
        const auto w = orientation.angles( 31008, f->arcs[0].start.epoch );
        REQUIRE( w );
        const double b = 8.0 * 2.220446049250313e-16 * std::abs( ( *w )[2] ) + 1e-14;
        const double radius = std::hypot( c.x[0], c.x[1], c.x[2] );
        const double speed = std::hypot( c.x[3], c.x[4], c.x[5] );
        for ( const pr::ProblemRow& row : r->rows )
        {
            std::string name = row.name.substr( std::string_view{ "constraints." }.size() );
            std::ranges::replace( name, '-', '.' ); // the oracle's name
            REQUIRE( c.values.contains( name ) );
            const double expected = c.values.at( name );
            const bool station = name.starts_with( "north" ) || name.starts_with( "south" );
            const bool angle = name.ends_with( "longitude" ) || name.ends_with( "latitude" ) ||
                               name.ends_with( "elevation" ) || name.ends_with( "azimuth" ) ||
                               name.ends_with( "inclination" ) || name.ends_with( "node" );
            const bool rate = name.ends_with( "range_rate" ) || name.contains( ".v" );
            const double apart = angle ? std::abs( std::remainder( row.value - expected, 2.0 * std::numbers::pi ) )
                                       : std::abs( row.value - expected );
            double allowance = b * radius;
            if ( angle )
            {
                const double range = station ? c.values.at( name.substr( 0, 6 ) + "range" ) : radius;
                allowance = b * ( 1.0 + radius / range );
            }
            else if ( rate )
            {
                allowance = b * ( speed + omega * radius );
            }
            INFO( c.orbit << " at " << c.et << ": " << name << " " << row.value << " against " << expected );
            CHECK( apart <= allowance );
            worst = std::max( worst, apart / allowance );
        }
    }
    std::println(
        "  the functions in the Moon's axes against SPICE ({} cases, 29 functions): at most {:.2f} of their allowance",
        all.size(), worst );
}

} // namespace
} // namespace lunorbit_unity_id
