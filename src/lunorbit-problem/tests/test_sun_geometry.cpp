// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// The Sun's geometry (spec 0037 section 4, increment 37.3, test 5): the beta angle about the Moon and the Earth, the
// point's right ascension and declination about a body in ICRF, the Moon's mean Earth axes and the axes that turn with
// the Earth and the Moon, and the Earth's and the Sun's look from two lunar stations; each at an orbit's point against
// SpiceyPy's and NumPy's (oracle/independent/gen_sun_geometry_reference.py), spec 0034 test 4's two orbits at its three
// epochs; a station's line past a body (section 4.1, test 6a) against mpmath's least distance
// (gen_station_view_reference.py). The lunar work runs on the host and the GPU alone (spec 0032 section 10).
#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstddef>
#include <format>
#include <fstream>
#include <functional>
#include <map>
#include <memory>
#include <numbers>
#include <print>
#include <span>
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
#include "lunorbit/host/config/scalars.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/problem/host/problem_config.hpp"
#include "lunorbit/problem/host/problem_rows.hpp"
#include "lunorbit/problem/host/scenario_problem.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/config.hpp"
#include "lunorbit/time_frames/host/pck_kernels.hpp"
#include "lunorbit/time_frames/station.hpp"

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

// The Moon on the sphere of 1737.4 km, the Earth and the Sun from DE440s, the Moon's mean Earth axes and the axes that
// turn with the Earth and the Moon, a dynamics about the Moon and the oracle's two lunar stations.
[[nodiscard]] const dyn::UniverseDescription& universe()
{
    static const dyn::UniverseDescription u = []
    {
        const std::string text = std::format(
            R"(schema_version: 1
kind: universe
name: sun
constants:
  - {}
  - {}
ephemerides:
  - {}
orientations:
  - {}
bodies:
  - name: Moon
    gm: 4902.800066 km^3/s^2
    shape:
      equatorial_radius: 1737.4 km
  - name: Earth
  - name: Sun
spacecraft:
  - name: probe
axes:
  - name: me
    type: body_fixed
    body: Moon
    model: me
  - name: turning
    type: rotating
    body: Earth
    secondary: Moon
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
            LUNORBIT_PCK_PATH, LUNORBIT_MOON_FK_PATH, LUNORBIT_DE440S_PATH, LUNORBIT_MOON_PA_BPC_PATH );
        auto read = dyn::read_universe( text, "sun.yaml" );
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

// One case of oracle/independent/data/sun_geometry_reference.txt: an orbit's state about the Moon in J2000 at an ET
// epoch and the oracle's values by name.
struct Case
{
    std::string orbit;
    double et{ 0.0 };
    std::array< double, 6 > x{};
    std::map< std::string, double, std::less<> > values;
};

[[nodiscard]] std::vector< Case > cases()
{
    std::ifstream in{ LUNORBIT_SUN_GEOMETRY_REFERENCE_PATH };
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
name: sun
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

// Each function at the coast's start, named as its reference with dashes: `north-earth-elevation` is
// north.elevation(Earth).
constexpr std::string_view constraints = R"(  moon-beta: Moon.beta = 0 deg @ coast.start
  earth-beta: Earth.beta = 0 deg @ coast.start
  icrf-right_ascension: Moon.right_ascension(icrf) = 0 deg @ coast.start
  icrf-declination: Moon.declination(icrf) = 0 deg @ coast.start
  me-right_ascension: Moon.right_ascension(me) = 0 deg @ coast.start
  me-declination: Moon.declination(me) = 0 deg @ coast.start
  turning-right_ascension: Moon.right_ascension(turning) = 0 deg @ coast.start
  turning-declination: Moon.declination(turning) = 0 deg @ coast.start
  sun-turning-right_ascension: Sun.right_ascension(turning) = 0 deg @ coast.start
  sun-turning-declination: Sun.declination(turning) = 0 deg @ coast.start
  north-earth-elevation: north.elevation(Earth) = 0 deg @ coast.start
  north-earth-azimuth: north.azimuth(Earth) = 0 deg @ coast.start
  north-earth-range: north.range(Earth) = 0 km @ coast.start
  north-earth-range_rate: north.range_rate(Earth) = 0 km/s @ coast.start
  north-sun-elevation: north.elevation(Sun) = 0 deg @ coast.start
  north-sun-azimuth: north.azimuth(Sun) = 0 deg @ coast.start
  north-sun-range: north.range(Sun) = 0 km @ coast.start
  north-sun-range_rate: north.range_rate(Sun) = 0 km/s @ coast.start
  south-earth-elevation: south.elevation(Earth) = 0 deg @ coast.start
  south-earth-azimuth: south.azimuth(Earth) = 0 deg @ coast.start
  south-earth-range: south.range(Earth) = 0 km @ coast.start
  south-earth-range_rate: south.range_rate(Earth) = 0 km/s @ coast.start
  south-sun-elevation: south.elevation(Sun) = 0 deg @ coast.start
  south-sun-azimuth: south.azimuth(Sun) = 0 deg @ coast.start
  south-sun-range: south.range(Sun) = 0 km @ coast.start
  south-sun-range_rate: south.range_rate(Sun) = 0 km/s @ coast.start
)";

[[nodiscard]] std::expected< pr::ProblemDescription, std::vector< lunorbit::Error > > problem_of(
    std::string_view lines, const dyn::TrajectoryDescription& t )
{
    return pr::read_problem(
        std::format( "schema_version: 1\nkind: problem\nname: sun\nconstraints:\n{}", lines ), universe(), t );
}

TEST_CASE(
    "Sun geometry: the beta angle, directions and a body's look from a station (spec 0037 test 5)", "[problem][lunar]" )
{
    const std::vector< Case > all = cases();
    REQUIRE( all.size() == 6 );
    // Test 4's bound on the Moon's rotation, b = 8 eps |w| + 1e-14 (the rounding of the angle w), carried to each
    // function in the Moon's axes or a station's look: an angle by b, a length by b times itself, a rate by b times
    // the speed of the Moon's turn there; the others (the ephemerides' and the state's rounding) within 4e-15 of an
    // angle.
    lunorbit::time_frames::PckKernels orientation;
    REQUIRE( orientation.load_file( LUNORBIT_MOON_PA_BPC_PATH ) );
    constexpr double omega = 2.66e-6; // rad/s, the Moon's rotation
    std::map< std::string, double, std::less<> > worst;
    for ( const Case& c : all )
    {
        const dyn::TrajectoryDescription t = coast( c );
        auto p = problem_of( constraints, t );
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
        for ( const pr::ProblemRow& row : r->rows )
        {
            std::string name = row.name.substr( std::string_view{ "constraints." }.size() );
            std::ranges::replace( name, '-', '.' ); // the oracle's name
            REQUIRE( c.values.contains( name ) );
            const double expected = c.values.at( name );
            const bool station = name.starts_with( "north" ) || name.starts_with( "south" );
            const bool length = name.ends_with( ".range" );
            const bool rate = name.ends_with( "range_rate" );
            const bool angle = !length && !rate;
            const double apart = angle ? std::abs( std::remainder( row.value - expected, 2.0 * std::numbers::pi ) )
                                       : std::abs( row.value - expected );
            double allowance = 4e-15;
            if ( length )
            {
                allowance = b * expected;
            }
            else if ( rate )
            {
                const std::string range = name.substr( 0, name.size() - std::string_view{ "_rate" }.size() );
                allowance = b * ( omega * c.values.at( range ) + 1.0 );
            }
            else if ( station || name.starts_with( "me." ) )
            {
                allowance = b;
            }
            INFO( c.orbit << " at " << c.et << ": " << name << " " << row.value << " against " << expected );
            CHECK( apart <= allowance );
            worst[name.substr( name.find( '.' ) + 1 )] =
                std::max( worst[name.substr( name.find( '.' ) + 1 )], apart / allowance );
        }
    }
    std::string text;
    for ( const auto& [name, w] : worst )
    {
        text += std::format( " {} {:.2f};", name, w );
    }
    std::println( "  the Sun's geometry against SPICE (6 cases, 26 functions), the worst of the allowance:{}", text );
}

TEST_CASE( "Sun geometry: the errors (spec 0037 test 5)", "[problem][lunar]" )
{
    const Case c = cases().front();
    const dyn::TrajectoryDescription t = coast( c );
    const auto message = [&]( std::string_view line ) -> std::string
    {
        auto p = problem_of( std::format( "  c: {}\n", line ), t );
        if ( p )
        {
            auto s = pr::rows_setup( *p, t, universe() );
            return s ? std::string{} : s.error().front().path + ": " + s.error().front().message;
        }
        return p.error().front().path + ": " + p.error().front().message;
    };
    CHECK( message( "north.elevation(Moon) = 0 deg @ coast.start" )
               .contains( "constraints.c.body: north stands on Moon: a station looks at another body" ) );
    CHECK( message( "north.elevation(Mars) = 0 deg @ coast.start" ).contains( "constraints.c.body" ) );
    CHECK( message( "Sun.beta = 0 deg @ coast.start" ).contains( "the Sun's own beta angle is not defined" ) );
    CHECK( message( "Moon.right_ascension = 0 deg @ coast.start" ).contains( "the function depends on the axes" ) );
    CHECK( message( "Moon.beta(icrf) = 0 deg @ coast.start" ).contains( "does not depend on the axes" ) );
    CHECK( message( "beta = 0 deg @ coast.start" ).contains( "write it as BODY.FUNCTION" ) );
    // A station's look at a body: its body in the head's `body`, written back in its form (in the internal unit
    // without the texts as read).
    auto p = problem_of( "  c: south.elevation(Earth) = 0 deg @ coast.start\n", t );
    REQUIRE( p );
    REQUIRE( p->constraints.size() == 1 );
    CHECK( p->constraints.front().station.has_value() );
    CHECK( p->constraints.front().body.has_value() );
    CHECK( pr::write_problem( *p ).contains( "c: south.elevation(Earth) = 0 rad @ coast.start" ) );
}

// One `past` line of oracle/independent/data/station_view_reference.txt: a lunar station, an epoch (TDB seconds from
// 2000-01-01T00:00:00), a point about the Moon in J2000 and how far the line to it clears the Earth.
struct Past
{
    std::string station;
    double seconds{ 0.0 };
    std::array< double, 3 > r{};
    double clearance{ 0.0 };
};

[[nodiscard]] std::vector< Past > past_the_earth()
{
    std::ifstream in{ LUNORBIT_STATION_VIEW_REFERENCE_PATH };
    REQUIRE( in );
    std::vector< Past > out;
    std::string line;
    while ( std::getline( in, line ) )
    {
        std::istringstream s{ line };
        std::string kind;
        Past p;
        if ( s >> kind && kind == "past" )
        {
            s >> p.station >> p.seconds >> p.r[0] >> p.r[1] >> p.r[2] >> p.clearance;
            REQUIRE( s );
            out.push_back( std::move( p ) );
        }
    }
    return out;
}

// A coast of a minute from the point at 1 km/s across, the epoch and the place free and moved by `moves` [s, km].
[[nodiscard]] dyn::TrajectoryDescription coast( const Past& p, const std::array< double, 4 >& moves )
{
    namespace cfg = lunorbit::config;
    const auto since = lunorbit::time_frames::Duration::nearest( p.seconds + moves[0] );
    REQUIRE( since );
    dyn::TrajectoryDescription t{ .name = "past", .spacecraft = { .name = "probe" } };
    t.timeline.push_back(
        dyn::control_point(
            "start", dyn::StateDescription{
                         .epoch = { .value = lunorbit::time_frames::Epoch< lunorbit::time_frames::TimeScale::TDB >{} +
                                             since.value(),
                                    .free = true },
                         .mass = cfg::fixed( 500.0 ),
                         .orbit = dyn::CartesianOrbit{ .center = { .name = "Moon" },
                                                       .frame = { .name = "icrf" },
                                                       .x = cfg::free( p.r[0] + moves[1] ),
                                                       .y = cfg::free( p.r[1] + moves[2] ),
                                                       .z = cfg::free( p.r[2] + moves[3] ),
                                                       .vx = cfg::fixed( 0.6 ),
                                                       .vy = cfg::fixed( 0.0 ),
                                                       .vz = cfg::fixed( 0.8 ) } } ) );
    t.timeline.push_back(
        dyn::TimelineEntry{ .name = "coast",
                            .dynamics = { .name = "selene" },
                            .end = dyn::EndCondition{ .duration = cfg::fixed( 60.0 ) } } );
    return t;
}

// The one row `STATION.clearance(Earth)` at the coast's start, the universe's files read once for every call.
[[nodiscard]] pr::ProblemRow clearance_row( const Past& at, const std::array< double, 4 >& moves, bool partials )
{
    static const auto models = std::make_shared< dyn::FlightModels >();
    const dyn::TrajectoryDescription t = coast( at, moves );
    auto p = problem_of( std::format( "  clear: {}.clearance(Earth) = 0 km @ coast.start\n", at.station ), t );
    if ( !p )
    {
        report( p.error() );
    }
    REQUIRE( p );
    auto setup = pr::rows_setup( *p, t, universe(), models );
    if ( !setup )
    {
        report( setup.error() );
    }
    REQUIRE( setup );
    auto f = dyn::fly_trajectory( universe(), t, { .partials = partials, .models = models } );
    REQUIRE( f );
    auto r = pr::problem_rows( *setup, *f );
    REQUIRE( r );
    REQUIRE( r->rows.size() == 1 );
    return r->rows.front();
}

TEST_CASE( "A station's line past a body (spec 0037 test 6)", "[problem][lunar]" )
{
    const std::vector< Past > all = past_the_earth();
    REQUIRE( all.size() == 66 );
    const std::array< double, 4 > steps{ 1.0, 0.1, 0.1, 0.1 };
    double worst = 0.0;
    double worst_partial = 0.0;
    std::size_t hidden = 0;
    for ( const Past& at : all )
    {
        const pr::ProblemRow row = clearance_row( at, {}, true );
        INFO( at.station << " at " << at.seconds << ": " << row.value << " against " << at.clearance );
        // The Moon's rotation's rounding at the station (test 5's bound, 1e-10 rad on the angle) is below the
        // ephemerides' at the Earth's distance: 4e5 km in a double, 6e-11 km, a few times.
        const double apart = std::abs( row.value - at.clearance );
        CHECK( apart <= 1e-9 );
        worst = std::max( worst, apart );
        hidden += row.value < 0.0 ? 1 : 0;
        CHECK( row.tolerance == 1e-3 );
        if ( at.clearance < -6000.0 )
        {
            continue; // through the Earth's centre, where the distance has no derivative
        }
        // The partials by the epoch and the place against central differences.
        std::array< double, 4 > analytic{};
        for ( std::size_t k = 0; k < row.columns.size(); ++k )
        {
            REQUIRE( row.columns[k] < 4 );
            analytic[row.columns[k]] = row.partials[k];
        }
        for ( std::size_t j = 0; j < 4; ++j )
        {
            std::array< double, 4 > up{};
            std::array< double, 4 > down{};
            up[j] = steps[j];
            down[j] = -steps[j];
            const double difference =
                ( clearance_row( at, up, false ).value - clearance_row( at, down, false ).value ) / ( 2.0 * steps[j] );
            INFO( "column " << j << ": " << analytic[j] << " against " << difference );
            const double error = std::abs( analytic[j] - difference );
            CHECK( error <= 1e-7 );
            worst_partial = std::max( worst_partial, error );
        }
    }
    CHECK( hidden == 24 ); // four of the eleven places, from two stations at three epochs
    std::println(
        "  a station's line past the Earth against mpmath ({} points, {} hidden): {:.1e} km, its partials against "
        "differences {:.1e}",
        all.size(), hidden, worst, worst_partial );
}

TEST_CASE( "A station's line past a body: the errors and the form (spec 0037 test 6)", "[problem][lunar]" )
{
    const dyn::TrajectoryDescription t = coast( past_the_earth().front(), {} );
    const auto message = [&]( std::string_view line ) -> std::string
    {
        auto p = problem_of( std::format( "  c: {}\n", line ), t );
        if ( p )
        {
            auto s = pr::rows_setup( *p, t, universe() );
            return s ? std::string{} : s.error().front().path + ": " + s.error().front().message;
        }
        return p.error().front().path + ": " + p.error().front().message;
    };
    CHECK( message( "north.clearance = 0 km @ coast.start" ).contains( "name the body, as STATION.clearance(Moon)" ) );
    CHECK( message( "north.clearance(Moon) = 0 km @ coast.start" ).contains( "north stands on Moon" ) );
    CHECK( message( "north.clearance(Mars) = 0 km @ coast.start" ).contains( "constraints.c.body" ) );
    CHECK( message( "Earth.clearance = 0 km @ coast.start" ).contains( "constraints.c" ) );
    auto p = problem_of( "  c: south.clearance(Earth) >= 10 km over coast\n", t );
    if ( !p )
    {
        report( p.error() );
    }
    REQUIRE( p );
    CHECK( pr::write_problem( *p ).contains( "c: south.clearance(Earth) >= 10 km over coast" ) );
}

TEST_CASE( "Body states in named axes (spec 0034 section 3.1)", "[problem][lunar]" )
{
    using Tdb = lunorbit::time_frames::Epoch< lunorbit::time_frames::TimeScale::TDB >;
    std::vector< Tdb > epochs;
    for ( const std::string_view text : { "2026-01-02T00:00:00 TDB", "2026-02-11T07:00:00 TDB" } )
    {
        const auto e = lunorbit::config::Scalar< Tdb >::read( text );
        REQUIRE( e );
        epochs.push_back( *e );
    }
    const auto moon = dyn::body_states( universe(), "Moon", "Earth", epochs );
    const auto earth = dyn::body_states( universe(), "Earth", "Moon", epochs );
    const auto to_me = dyn::axes_transforms( universe(), "me", "selene", epochs );
    REQUIRE( moon );
    REQUIRE( earth );
    REQUIRE( to_me );
    // Without kept models, then with them, twice: the same bits.
    const auto kept = std::make_shared< dyn::FlightModels >();
    for ( const auto& models : { std::shared_ptr< dyn::FlightModels >{}, kept, kept } )
    {
        const auto icrf = dyn::body_states( universe(), "Moon", "Earth", "icrf", "", epochs, models );
        const auto turning = dyn::body_states( universe(), "Moon", "Earth", "turning", "selene", epochs, models );
        const auto me = dyn::body_states( universe(), "Earth", "Moon", "me", "selene", epochs, models );
        REQUIRE( icrf );
        REQUIRE( turning );
        REQUIRE( me );
        CHECK( *icrf == *moon );
        for ( std::size_t k = 0; k < epochs.size(); ++k )
        {
            // In the axes that turn with the two, the Moon is on x and moves along it alone, at the distance's rate.
            const lunorbit::Vec3d r = ( *moon )[k].head< 3 >();
            const lunorbit::Vec3d v = ( *moon )[k].tail< 3 >();
            lunorbit::Vec6d on_x = lunorbit::Vec6d::Zero();
            on_x[0] = r.norm();
            on_x[3] = r.dot( v ) / r.norm();
            CHECK( ( ( *turning )[k] - on_x ).head< 3 >().norm() < 1e-9 );
            CHECK( ( ( *turning )[k] - on_x ).tail< 3 >().norm() < 1e-14 );
            // In the Moon's the transform times ICRF's state; the Earth stands within the librations of the x axis.
            CHECK( ( *me )[k] == lunorbit::Vec6d{ ( *to_me )[k] * ( *earth )[k] } );
            CHECK( ( *me )[k][0] > std::cos( 11.0 * std::numbers::pi / 180.0 ) * r.norm() );
            CHECK( ( *me )[k].tail< 3 >().norm() < 0.2 * v.norm() );
        }
    }
    const auto unknown = dyn::body_states( universe(), "Earth", "Moon", "mee", "selene", epochs );
    REQUIRE( !unknown );
    CHECK( unknown.error().path == "axes" );
}

TEST_CASE(
    "Point states: a body about a station against SPICE's azlcpo (spec 0042 section 4.2 test 5)", "[problem][lunar]" )
{
    using Tdb = lunorbit::time_frames::Epoch< lunorbit::time_frames::TimeScale::TDB >;
    namespace tf = lunorbit::time_frames;
    // The Earth's and the Sun's states about the oracle's two lunar stations in the Moon's axes, read as test 5's look:
    // the azimuth, the elevation, the range and its rate, within that test's allowances (the Moon's rotation's
    // rounding b on an angle, b times a length, b times the speed of the Moon's turn there on a rate).
    tf::PckKernels orientation;
    REQUIRE( orientation.load_file( LUNORBIT_MOON_PA_BPC_PATH ) );
    constexpr double omega = 2.66e-6; // rad/s, the Moon's rotation
    double worst = 0.0;
    std::size_t looks = 0;
    for ( const Case& c : cases() )
    {
        const auto t =
            lunorbit::config::Scalar< Tdb >::read( std::format( "{:.17g} TDB", ( c.et + 43200.0 ) / 86400.0 ) );
        REQUIRE( t );
        const auto w = orientation.angles( 31008, *t );
        REQUIRE( w );
        const double b = 8.0 * 2.220446049250313e-16 * std::abs( ( *w )[2] ) + 1e-14;
        for ( const dyn::UniverseStation& station : universe().stations )
        {
            const tf::Topocentric< double > horizontal = tf::topocentric_axes(
                tf::Geodetic< double >{
                    .latitude = station.latitude, .longitude = station.longitude, .height = station.height } );
            for ( const std::string_view body : { "Earth", "Sun" } )
            {
                const auto x = dyn::point_states( universe(), body, station.name, "me", "selene", std::span{ &*t, 1 } );
                REQUIRE( x );
                const lunorbit::Vec6d state = x->front();
                const tf::LookAngles< double > look = tf::look_angles(
                    lunorbit::Vec3d{ state.head< 3 >() }, lunorbit::Vec3d{ state.tail< 3 >() },
                    lunorbit::Vec3d{ lunorbit::Vec3d::Zero() }, horizontal );
                std::string lower{ body };
                std::ranges::transform( lower, lower.begin(), []( unsigned char ch ) { return std::tolower( ch ); } );
                const auto expected = [&]( std::string_view what )
                { return c.values.at( std::format( "{}.{}.{}", station.name, lower, what ) ); };
                const double range = expected( "range" );
                const std::array apart{
                    std::abs( std::remainder( look.azimuth - expected( "azimuth" ), 2.0 * std::numbers::pi ) ) / b,
                    std::abs( look.elevation - expected( "elevation" ) ) / b,
                    std::abs( look.range - range ) / ( b * range ),
                    std::abs( look.range_rate - expected( "range_rate" ) ) / ( b * ( omega * range + 1.0 ) )
                };
                INFO( station.name << " to " << body << " at " << c.et );
                for ( const double a : apart )
                {
                    CHECK( a <= 1.0 );
                    worst = std::max( worst, a );
                }
                ++looks;
            }
        }
    }
    std::println( "  a body about a station against SPICE's azlcpo ({} looks): {:.2f} of the allowance", looks, worst );
}

TEST_CASE( "Point states: bodies, stations and the errors (spec 0042 section 4.2 tests 3 and 5)", "[problem][lunar]" )
{
    using Tdb = lunorbit::time_frames::Epoch< lunorbit::time_frames::TimeScale::TDB >;
    namespace tf = lunorbit::time_frames;
    std::vector< Tdb > epochs;
    for ( const std::string_view text : { "2026-01-02T00:00:00 TDB", "2026-02-11T07:00:00 TDB" } )
    {
        const auto e = lunorbit::config::Scalar< Tdb >::read( text );
        REQUIRE( e );
        epochs.push_back( *e );
    }
    // Two bodies: body_states', to the bit, in ICRF and in axes that turn.
    for ( const std::string_view axes : { "icrf", "me", "turning" } )
    {
        const auto bodies = dyn::body_states( universe(), "Earth", "Moon", axes, "selene", epochs );
        const auto points = dyn::point_states( universe(), "Earth", "Moon", axes, "selene", epochs );
        REQUIRE( bodies );
        REQUIRE( points );
        CHECK( *points == *bodies );
    }
    const dyn::UniverseStation& north = universe().stations.front();
    const dyn::ShapeDescription shape = universe().bodies.front().shape.value_or( dyn::ShapeDescription{} );
    const lunorbit::Vec3d site = tf::station_position(
        tf::Geodetic< double >{ .latitude = north.latitude, .longitude = north.longitude, .height = north.height },
        tf::StationEllipsoid{ .equatorial_radius = shape.equatorial_radius, .flattening = shape.flattening } );
    // A station about its body in its own axes: its place, at rest, to the bit; about itself nothing.
    const auto own = dyn::point_states( universe(), "north", "Moon", "me", "selene", epochs );
    const auto self = dyn::point_states( universe(), "north", "north", "icrf", "selene", epochs );
    REQUIRE( own );
    REQUIRE( self );
    const auto to_me = dyn::axes_transforms( universe(), "me", "selene", epochs );
    const auto earth = dyn::body_states( universe(), "Earth", "Moon", epochs );
    const auto in_icrf = dyn::point_states( universe(), "north", "Moon", "icrf", "selene", epochs );
    const auto from_earth = dyn::point_states( universe(), "north", "Earth", "icrf", "selene", epochs );
    const auto to_earth = dyn::point_states( universe(), "Earth", "north", "icrf", "selene", epochs );
    const auto between = dyn::point_states( universe(), "south", "north", "me", "selene", epochs );
    REQUIRE( to_me );
    REQUIRE( earth );
    REQUIRE( in_icrf );
    REQUIRE( from_earth );
    REQUIRE( to_earth );
    REQUIRE( between );
    for ( std::size_t k = 0; k < epochs.size(); ++k )
    {
        CHECK( lunorbit::Vec3d{ ( *own )[k].head< 3 >() } == site );
        CHECK( ( *own )[k].tail< 3 >().norm() == 0.0 );
        CHECK( ( *self )[k].norm() == 0.0 );
        // (1): in ICRF the place turned by the axes' transpose, moving with the Moon's turn; back in the Moon's axes
        // it is at rest again.
        const lunorbit::Vec6d back = ( *to_me )[k] * ( *in_icrf )[k];
        CHECK( ( back.head< 3 >() - site ).norm() < 1e-12 );
        CHECK( back.tail< 3 >().norm() < 1e-15 );
        CHECK( ( *in_icrf )[k].tail< 3 >().norm() > 1e-3 ); // 1737 km at 2.66e-6 rad/s
        // (2): about another body the bodies' state is added; the other way round the opposite.
        CHECK( ( ( *from_earth )[k] - ( ( *in_icrf )[k] - ( *earth )[k] ) ).head< 3 >().norm() < 1e-9 );
        CHECK( ( ( *from_earth )[k] - ( ( *in_icrf )[k] - ( *earth )[k] ) ).tail< 3 >().norm() < 1e-14 );
        CHECK( ( ( *to_earth )[k] + ( *from_earth )[k] ).head< 3 >().norm() < 1e-9 );
        CHECK( ( ( *to_earth )[k] + ( *from_earth )[k] ).tail< 3 >().norm() < 1e-14 );
        // Two stations of one body in its axes: the difference of their places, at rest, without the ephemerides.
        CHECK( ( *between )[k].tail< 3 >().norm() == 0.0 );
        CHECK( ( *between )[k].head< 3 >().norm() > 1737.4 );
    }
    // The errors: a name that is neither, the axes, the dynamics.
    const auto unknown = dyn::point_states( universe(), "nort", "Moon", "me", "selene", epochs );
    REQUIRE( !unknown );
    CHECK( unknown.error().path == "point" );
    CHECK(
        unknown.error().message ==
        "no body or station named 'nort' (bodies: Moon, Earth, Sun; stations: north, south); did you mean 'north'?" );
    const auto center = dyn::point_states( universe(), "north", "Mars", "me", "selene", epochs );
    REQUIRE( !center );
    CHECK( center.error().path == "center" );
    const auto axes = dyn::point_states( universe(), "north", "Moon", "mee", "selene", epochs );
    REQUIRE( !axes );
    CHECK( axes.error().path == "axes" );
    const auto dynamics = dyn::point_states( universe(), "north", "Earth", "icrf", "selen", epochs );
    REQUIRE( !dynamics );
    CHECK( dynamics.error().path == "dynamics" );
}

} // namespace
} // namespace lunorbit_unity_id
