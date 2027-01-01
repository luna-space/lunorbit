// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Columns asked of a flight beyond its free values, and places at epochs (lunorbit/dynamics/host/trajectory_flight.hpp;
// spec 0042 section 4.3, part 3, tests 13 to 15): a control point's state as a whole against central differences of
// flights from moved Cartesian states, through a finite burn, an impulse and a change of centre, and of an arc flown
// backward; a dynamics' parameters (a drag's coefficient, a third body's scale) against central differences of flights
// in universes with the parameter moved, with an arc that ends at an event, through a fraction's edges and backward;
// the states at epochs held, where an arc's duration is free. The lunar work's ephemerides: the on-board cross build
// leaves this file out.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <format>
#include <functional>
#include <numbers>
#include <print>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <Eigen/Core>
#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/host/trajectory_description.hpp"
#include "lunorbit/dynamics/host/trajectory_flight.hpp"
#include "lunorbit/dynamics/host/trajectory_variables.hpp"
#include "lunorbit/dynamics/host/universe.hpp"
#include "lunorbit/dynamics/host/universe_config.hpp"
#include "lunorbit/host/config/adjustable.hpp"
#include "lunorbit/host/config/scalars.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/config.hpp"

namespace lunorbit_unity_id
{
namespace
{

namespace dyn = lunorbit::dynamics;
namespace cfg = lunorbit::config;
using Tdb = lunorbit::time_frames::Epoch< lunorbit::time_frames::TimeScale::TDB >;
using lunorbit::Vec6d;
using Rows = Eigen::Matrix< double, 8, 1 >;
using Columns = Eigen::Matrix< double, 8, Eigen::Dynamic >;

constexpr double deg = std::numbers::pi / 180.0;
constexpr double hour = 3600.0;

// The Earth with an atmosphere, the Moon and the Sun from DE432s. `leo`: J2, the Sun's pull scaled by the parameter
// `sun`, a drag scaled by `Cd`; `high`, about the Earth, and `seleno`, about the Moon: point masses with the other
// two bodies' pull, the Sun's in `seleno` scaled by its own `sun`.
[[nodiscard]] const dyn::UniverseDescription& universe()
{
    static const dyn::UniverseDescription u = []
    {
        const std::string tables = LUNORBIT_IERS_TABLES_DIR;
        const std::string text = std::format(
            R"(schema_version: 1
kind: universe
name: columns
ephemerides:
  - {0}
earth_orientation:
  precession_nutation:
    - {1}/tab5.2a.txt
    - {1}/tab5.2b.txt
    - {1}/tab5.2d.txt
  eop: {2}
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
  - name: Sun
    gm: 132712440041.9394 km^3/s^2
spacecraft:
  - name: sat
    thrusters:
      - name: hall
        thrust: 100 mN
        specific_impulse: 1500 s
      - name: chem
        thrust: 400 N
        specific_impulse: 320 s
dynamics:
  - name: leo
    center: Earth
    span:
      start: 2026-01-01T00:00:00 TDB
      end: 2026-01-08T00:00:00 TDB
    parameters:
      - name: Cd
        value: 2.2
      - name: sun
        value: 1
    forces:
      - type: point_mass
        body: Earth
      - type: zonal_j2
        body: Earth
      - type: third_body
        body: Sun
        scale: sun
      - type: drag
        body: Earth
        scale: Cd
        area: 10 m^2
        cd: 1
        atmosphere:
          type: exponential
          reference_height: 400 km
          reference_density: 3.725e-12 kg/m^3
          scale_height: 58.515 km
  - name: high
    center: Earth
    span:
      start: 2026-01-01T00:00:00 TDB
      end: 2026-01-08T00:00:00 TDB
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
      end: 2026-01-08T00:00:00 TDB
    parameters:
      - name: sun
        value: 1
    forces:
      - type: point_mass
        body: Moon
      - type: third_body
        body: Earth
      - type: third_body
        body: Sun
        scale: sun
)",
            LUNORBIT_DE432S_PATH, tables, LUNORBIT_EOP_ZERO_2026_PATH );
        auto r = dyn::read_universe( text, "columns.yaml" );
        if ( !r )
        {
            for ( const lunorbit::Error& e : r.error() )
            {
                UNSCOPED_INFO( e.path << ": " << e.message );
            }
        }
        REQUIRE( r );
        auto resolved = dyn::resolve_universe( *r );
        REQUIRE( resolved );
        return resolved.value_or( dyn::UniverseDescription{} );
    }();
    return u;
}

[[nodiscard]] Tdb epoch0()
{
    auto e = cfg::Scalar< Tdb >::read( "2026-01-02T00:00:00 TDB" );
    REQUIRE( e );
    return e.value_or( Tdb{} );
}

[[nodiscard]] Tdb after( double seconds )
{
    const auto d = lunorbit::time_frames::Duration::nearest( seconds );
    REQUIRE( d );
    return epoch0() + *d;
}

// A control point at epoch0 on a Keplerian orbit about the Earth in ICRF, every value fixed.
[[nodiscard]] dyn::TimelineEntry keplerian( std::string name, const std::array< double, 6 >& el, double mass )
{
    return dyn::control_point(
        std::move( name ),
        dyn::StateDescription{ .epoch = cfg::fixed( epoch0() ),
                               .mass = cfg::fixed( mass ),
                               .orbit = dyn::KeplerianOrbit{ .center = { .name = "Earth" },
                                                             .frame = { .name = "icrf" },
                                                             .semi_major_axis = cfg::fixed( el[0] ),
                                                             .eccentricity = cfg::fixed( el[1] ),
                                                             .inclination = cfg::fixed( el[2] ),
                                                             .node = cfg::fixed( el[3] ),
                                                             .argument_of_perigee = cfg::fixed( el[4] ),
                                                             .true_anomaly = cfg::fixed( el[5] ) } } );
}

// The control point with its orbit the Cartesian state x about the Earth in ICRF.
void set_cartesian( dyn::TimelineEntry& control, const Vec6d& x )
{
    control.orbit = dyn::CartesianOrbit{ .center = { .name = "Earth" },
                                         .frame = { .name = "icrf" },
                                         .x = cfg::fixed( x[0] ),
                                         .y = cfg::fixed( x[1] ),
                                         .z = cfg::fixed( x[2] ),
                                         .vx = cfg::fixed( x[3] ),
                                         .vy = cfg::fixed( x[4] ),
                                         .vz = cfg::fixed( x[5] ) };
}

[[nodiscard]] dyn::TimelineEntry arc( std::string name, std::string_view dynamics, double seconds )
{
    return dyn::TimelineEntry{ .name = std::move( name ),
                               .dynamics = { .name = std::string{ dynamics } },
                               .end = dyn::EndCondition{ .duration = cfg::fixed( seconds ) } };
}

[[nodiscard]] dyn::ArcThrust along_track( std::string_view thruster )
{
    return dyn::ArcThrust{ .thruster = { .name = std::string{ thruster } }, .law = dyn::AlongTrackLaw{} };
}

[[nodiscard]] dyn::TrajectoryDescription trajectory( std::vector< dyn::TimelineEntry > timeline )
{
    return dyn::TrajectoryDescription{ .name = "t",
                                       .spacecraft = { .name = "sat" },
                                       .timeline = std::move( timeline ) };
}

[[nodiscard]] dyn::TimelineEntry& entry( dyn::TrajectoryDescription& t, std::string_view name )
{
    const auto at = std::ranges::find( t.timeline, name, &dyn::TimelineEntry::name );
    REQUIRE( at != t.timeline.end() );
    return *at;
}

[[nodiscard]] double& parameter( dyn::UniverseDescription& u, std::string_view dynamics, std::string_view name )
{
    const auto d = std::ranges::find( u.dynamics, dynamics, &dyn::UniverseDynamics::name );
    REQUIRE( d != u.dynamics.end() );
    const auto p = std::ranges::find( d->parameters, name, &dyn::ParameterDescription::name );
    REQUIRE( p != d->parameters.end() );
    return p->value;
}

struct Case
{
    dyn::UniverseDescription universe;
    dyn::TrajectoryDescription trajectory;
};

// A case with what each of the flight's columns is of moved by delta (in the columns' order).
using Build = std::function< Case( std::span< const double > ) >;

const dyn::Options tight{ .rtol = 1e-13, .atol = 1e-13 };

[[nodiscard]] dyn::TrajectoryFlight fly(
    const Case& c, bool partials, const dyn::FlightColumns& columns = {},
    const std::vector< dyn::ArcPlaces >& places = {} )
{
    auto f = dyn::fly_trajectory(
        c.universe, c.trajectory, { .options = tight, .partials = partials, .places = places, .columns = columns } );
    if ( !f )
    {
        for ( const lunorbit::Error& e : f.error() )
        {
            UNSCOPED_INFO( e.path << ": " << e.message );
        }
    }
    REQUIRE( f );
    return f.value_or( dyn::TrajectoryFlight{} );
}

[[nodiscard]] Rows rows( const dyn::FlightEnd& e )
{
    Rows r;
    r << e.x, e.mass, ( e.epoch - epoch0() ).to_seconds();
    return r;
}

// Every arc's start and end, then every arc's places.
[[nodiscard]] std::vector< Rows > ends( const dyn::TrajectoryFlight& f )
{
    std::vector< Rows > out;
    for ( const dyn::FlownArc& a : f.arcs )
    {
        out.push_back( rows( a.start ) );
        out.push_back( rows( a.end ) );
    }
    for ( const dyn::FlownArc& a : f.arcs )
    {
        for ( const dyn::FlightEnd& p : a.places )
        {
            out.push_back( rows( p ) );
        }
    }
    return out;
}

[[nodiscard]] std::vector< Columns > partials( const dyn::TrajectoryFlight& f )
{
    const std::size_t n = f.columns.size();
    std::vector< Columns > out;
    for ( const dyn::FlownArc& a : f.arcs )
    {
        out.push_back( dyn::dense( a.start_partials, n ) );
        out.push_back( dyn::dense( a.end_partials, n ) );
    }
    for ( const dyn::FlownArc& a : f.arcs )
    {
        for ( const dyn::EndPartials& p : a.place_partials )
        {
            out.push_back( dyn::dense( p, n ) );
        }
    }
    return out;
}

// The rows weighed: positions in km, velocities times 1000 s, the mass in kg, the epoch in s.
[[nodiscard]] double weighed( const Rows& r )
{
    Rows w;
    w << 1.0, 1.0, 1.0, 1e3, 1e3, 1e3, 1.0, 1.0;
    return r.cwiseProduct( w ).norm();
}

// The flights' own noise in the weighed rows (rtol 1e-13 of the states).
constexpr double noise = 1e-9;

// What a flight's partials are checked on: every end's and place's rows by every column against central differences
// with steps h, each column's error within 1e-6 of its largest partial plus the differences' noise, noise / h; the
// columns' names; the values with partials and the columns the same bits as without. The worst error over its
// allowance, and the analytic rows for a test's own checks.
struct Checked
{
    double worst{ 0.0 };
    std::vector< Columns > analytic{}; // NOLINT(readability-redundant-member-init)
};

[[nodiscard]] Checked check_columns(
    const Build& build, const dyn::FlightColumns& asked, const std::vector< dyn::ArcPlaces >& places,
    std::span< const double > h, std::span< const std::string_view > names )
{
    const std::size_t n = h.size();
    std::vector< double > delta( n, 0.0 );
    const Case nominal = build( delta );
    const dyn::TrajectoryFlight flight = fly( nominal, true, asked, places );
    REQUIRE( flight.columns.size() == n );
    for ( std::size_t j = 0; j < n; ++j )
    {
        CHECK( flight.columns[j] == names[j] );
    }
    const std::vector< Rows > values = ends( flight );
    const std::vector< Rows > plain = ends( fly( nominal, false, {}, places ) );
    REQUIRE( values.size() == plain.size() );
    for ( std::size_t e = 0; e < values.size(); ++e )
    {
        CHECK( values[e] == plain[e] );
    }
    Checked out{ .worst = 0.0, .analytic = partials( flight ) };
    REQUIRE( out.analytic.size() == values.size() );
    for ( std::size_t j = 0; j < n; ++j )
    {
        delta[j] = h[j];
        const std::vector< Rows > plus = ends( fly( build( delta ), false, {}, places ) );
        delta[j] = -h[j];
        const std::vector< Rows > minus = ends( fly( build( delta ), false, {}, places ) );
        delta[j] = 0.0;
        double error = 0.0;
        double size = 0.0;
        for ( std::size_t e = 0; e < values.size(); ++e )
        {
            const Rows fd = ( plus[e] - minus[e] ) / ( 2.0 * h[j] );
            const Rows an = out.analytic[e].col( static_cast< Eigen::Index >( j ) );
            error = std::max( error, weighed( fd - an ) );
            size = std::max( size, weighed( an ) );
        }
        const double allowed = 1e-6 * size + noise / h[j];
        std::println(
            "  {:<44} {:.3e} of {:.3e}, {:.3f} of its allowance", names[j], error / size, size, error / allowed );
        out.worst = std::max( out.worst, error / allowed );
    }
    return out;
}

// A state's six columns' steps: km and km/s.
constexpr std::array< double, 6 > state_steps{ 1e-2, 1e-2, 1e-2, 1e-5, 1e-5, 1e-5 };

[[nodiscard]] std::array< std::string, 6 > state_names( std::string_view point )
{
    std::array< std::string, 6 > out;
    constexpr std::array< std::string_view, 6 > components{ "x", "y", "z", "vx", "vy", "vz" };
    for ( std::size_t j = 0; j < 6; ++j )
    {
        out[j] = std::format( "{}.{}", point, components[j] );
    }
    return out;
}

// A build that moves the control point `point`'s Cartesian state, x its state as flown: the nominal case as written.
[[nodiscard]] Build moving_state( const dyn::TrajectoryDescription& t, std::string point, const Vec6d& x )
{
    return [t, point = std::move( point ), x]( std::span< const double > delta )
    {
        Case c{ .universe = universe(), .trajectory = t };
        if ( std::ranges::any_of( delta, []( double d ) { return d != 0.0; } ) )
        {
            Vec6d moved = x;
            for ( std::size_t j = 0; j < 6; ++j )
            {
                moved[static_cast< Eigen::Index >( j )] += delta[j];
            }
            set_cartesian( entry( c.trajectory, point ), moved );
        }
        return c;
    };
}

TEST_CASE(
    "A flight's columns: a control point's state as a whole, through an impulse and a finite burn (spec 0042 test 13)",
    "[trajectory][flight][partials][columns]" )
{
    dyn::TimelineEntry kick{ .name = "kick", .type = dyn::EntryType::Impulse };
    kick.delta_v = cfg::fixed( 0.01 );
    kick.law = dyn::AlongTrackLaw{};
    kick.thruster = cfg::Ref< dyn::UniverseThruster >{ .name = "chem" };
    dyn::TimelineEntry raise = arc( "raise", "leo", 0.5 * hour );
    raise.thrust = along_track( "hall" );
    const dyn::TrajectoryDescription t = trajectory(
        { keplerian( "start", { 6900.0, 0.01, 53.0 * deg, 10.0 * deg, 20.0 * deg, 30.0 * deg }, 500.0 ),
          arc( "coast", "leo", 40.0 * 60.0 ), kick, raise } );
    const Vec6d x0 = fly( Case{ .universe = universe(), .trajectory = t }, false ).arcs[0].start.x;
    const auto names = state_names( "start" );
    const std::vector< std::string_view > views( names.begin(), names.end() );
    const Checked c = check_columns(
        moving_state( t, "start", x0 ), { .states = { "start" }, .parameters = {} }, {}, state_steps, views );
    CHECK( c.worst < 1.0 );
    // The state's own rows: the identity on the position and the velocity, nothing on the mass and the epoch.
    Columns own = Columns::Zero( 8, 6 );
    own.topRows< 6 >().setIdentity();
    CHECK( c.analytic.front() == own );
}

TEST_CASE(
    "A flight's columns: a control point's state through a change of centre (spec 0042 test 13)",
    "[trajectory][flight][partials][columns]" )
{
    const dyn::TrajectoryDescription t = trajectory(
        { keplerian( "start", { 200'000.0, 0.6, 28.0 * deg, 40.0 * deg, 10.0 * deg, 100.0 * deg }, 500.0 ),
          arc( "out", "high", 2.0 * hour ), arc( "near", "seleno", 2.0 * hour ) } );
    const Vec6d x0 = fly( Case{ .universe = universe(), .trajectory = t }, false ).arcs[0].start.x;
    const auto names = state_names( "start" );
    const std::vector< std::string_view > views( names.begin(), names.end() );
    const std::array< double, 6 > steps{ 1.0, 1.0, 1.0, 1e-5, 1e-5, 1e-5 };
    const Checked c =
        check_columns( moving_state( t, "start", x0 ), { .states = { "start" }, .parameters = {} }, {}, steps, views );
    CHECK( c.worst < 1.0 );
}

TEST_CASE(
    "A flight's columns: the state of a control point after its arc, flown backward (spec 0042 test 13)",
    "[trajectory][flight][partials][columns]" )
{
    dyn::TimelineEntry back = arc( "back", "leo", 0.5 * hour );
    back.thrust = along_track( "hall" );
    const dyn::TrajectoryDescription t = trajectory(
        { arc( "before", "leo", 0.5 * hour ), back,
          keplerian( "end", { 6900.0, 0.01, 53.0 * deg, 10.0 * deg, 20.0 * deg, 30.0 * deg }, 500.0 ) } );
    const dyn::TrajectoryFlight nominal = fly( Case{ .universe = universe(), .trajectory = t }, false );
    REQUIRE( nominal.arcs.size() == 2 );
    CHECK( nominal.arcs[1].direction == dyn::ArcDirection::Backward );
    const auto names = state_names( "end" );
    const std::vector< std::string_view > views( names.begin(), names.end() );
    const Checked c = check_columns(
        moving_state( t, "end", nominal.arcs[1].end.x ), { .states = { "end" }, .parameters = {} }, {}, state_steps,
        views );
    CHECK( c.worst < 1.0 );
}

// A build that moves the parameters `moved`, each a dynamics' by name, one a column.
[[nodiscard]] Build moving_parameters( const dyn::TrajectoryDescription& t, std::vector< dyn::ParameterColumn > moved )
{
    return [t, moved = std::move( moved )]( std::span< const double > delta )
    {
        Case c{ .universe = universe(), .trajectory = t };
        for ( std::size_t j = 0; j < moved.size(); ++j )
        {
            parameter( c.universe, moved[j].dynamics, moved[j].name ) += delta[j];
        }
        return c;
    };
}

TEST_CASE(
    "A flight's columns: a dynamics' parameters, an arc until its event, a fraction's edges (spec 0042 test 14)",
    "[trajectory][flight][partials][columns]" )
{
    const dyn::TimelineEntry to_apogee{
        .name = "to_apogee",
        .dynamics = { .name = "leo" },
        .end = dyn::EndCondition{ .event = dyn::ArcEvent{ .event = dyn::ArcEventKind::Apogee, .occurrence = 1 } }
    };
    dyn::TimelineEntry raise = arc( "raise", "leo", 2.0 * hour );
    raise.thrust = along_track( "hall" );
    raise.thrust->fraction = cfg::fixed( 0.6 );
    raise.thrust->axes = cfg::Ref< dyn::UniverseAxes >{ .name = "icrf" };
    const dyn::TrajectoryDescription t = trajectory(
        { keplerian( "start", { 6800.0, 0.005, 53.0 * deg, 10.0 * deg, 20.0 * deg, 30.0 * deg }, 500.0 ),
          arc( "coast", "leo", 1.5 * hour ), to_apogee, raise } );
    const std::vector< dyn::ParameterColumn > asked{ { .dynamics = "leo", .name = "Cd" },
                                                     { .dynamics = "leo", .name = "sun" } };
    const std::array< double, 2 > h{ 0.05, 0.05 };
    const std::array< std::string_view, 2 > names{ "leo.Cd", "leo.sun" };
    const Checked c =
        check_columns( moving_parameters( t, asked ), { .states = {}, .parameters = asked }, {}, h, names );
    CHECK( c.worst < 1.0 );
    // The apogee's epoch moves with the drag: the end's epoch row is not zero, the start's rows are.
    REQUIRE( c.analytic.size() == 6 );
    CHECK( c.analytic[0].isZero() );
    CHECK( std::abs( c.analytic[3]( 7, 0 ) ) > 1e-6 );
    CHECK( c.analytic[2].row( 7 ).isZero() );
}

TEST_CASE(
    "A flight's columns: two dynamics' parameters and a state together, an arc flown backward (spec 0042 test 14)",
    "[trajectory][flight][partials][columns]" )
{
    const dyn::TrajectoryDescription t = trajectory(
        { arc( "before", "leo", 1.0 * hour ),
          keplerian( "mid", { 6800.0, 0.005, 53.0 * deg, 10.0 * deg, 20.0 * deg, 30.0 * deg }, 500.0 ),
          arc( "after", "leo", 1.0 * hour ), arc( "far", "seleno", 1.0 * hour ) } );
    const dyn::TrajectoryFlight nominal = fly( Case{ .universe = universe(), .trajectory = t }, false );
    REQUIRE( nominal.arcs.size() == 3 );
    CHECK( nominal.arcs[0].direction == dyn::ArcDirection::Backward );
    const Vec6d x0 = nominal.arcs[1].start.x;
    const std::vector< dyn::ParameterColumn > asked{ { .dynamics = "seleno", .name = "sun" },
                                                     { .dynamics = "leo", .name = "Cd" } };
    const Build build = [t, x0, asked]( std::span< const double > delta )
    {
        Case c = moving_state( t, "mid", x0 )( delta.first( 6 ) );
        for ( std::size_t j = 0; j < asked.size(); ++j )
        {
            parameter( c.universe, asked[j].dynamics, asked[j].name ) += delta[6 + j];
        }
        return c;
    };
    const auto state = state_names( "mid" );
    std::vector< std::string_view > names( state.begin(), state.end() );
    names.emplace_back( "seleno.sun" );
    names.emplace_back( "leo.Cd" );
    std::vector< double > h( state_steps.begin(), state_steps.end() );
    h.push_back( 0.2 );
    h.push_back( 0.05 );
    const Checked c = check_columns( build, { .states = { "mid" }, .parameters = asked }, {}, h, names );
    CHECK( c.worst < 1.0 );
}

TEST_CASE(
    "A flight's places at epochs: the states there, the epochs held, an arc's duration free (spec 0042 test 15)",
    "[trajectory][flight][partials][columns]" )
{
    // Free: the start's true anomaly and the burn's duration; asked beside them: the start's state and the drag's
    // coefficient.
    const Build build = []( std::span< const double > delta )
    {
        Case c{ .universe = universe(), .trajectory = {} };
        dyn::TimelineEntry start =
            keplerian( "start", { 6900.0, 0.01, 53.0 * deg, 10.0 * deg, 20.0 * deg, 30.0 * deg }, 500.0 );
        std::get< dyn::KeplerianOrbit >( *start.orbit ).true_anomaly = cfg::free( 30.0 * deg + delta[0] );
        dyn::TimelineEntry raise = arc( "raise", "leo", 1.0 * hour );
        raise.thrust = along_track( "hall" );
        raise.end = dyn::EndCondition{ .duration = cfg::free( 1.0 * hour + delta[1] ) };
        c.trajectory = trajectory( { start, raise, arc( "coast", "leo", 1.0 * hour ) } );
        parameter( c.universe, "leo", "Cd" ) += delta[2];
        return c;
    };
    const std::vector< dyn::ArcPlaces > places{
        { .arc = "raise", .shares = {}, .epochs = { after( 3000.0 ), epoch0(), after( 1000.0 ) } },
        { .arc = "coast", .shares = {}, .epochs = { after( 5000.0 ) } }
    };
    const std::array< double, 3 > h{ 1e-5, 1.0, 0.05 };
    const std::array< std::string_view, 3 > names{ "timeline.start.orbit.true_anomaly", "timeline.raise.end",
                                                   "leo.Cd" };
    const Checked c = check_columns(
        build, { .states = {}, .parameters = { { .dynamics = "leo", .name = "Cd" } } }, places, h, names );
    CHECK( c.worst < 1.0 );
    // The places in the order asked, after the two arcs' starts and ends: before the burn's end its duration moves
    // nothing, after it the coast's state; no column moves a place's epoch.
    REQUIRE( c.analytic.size() == 8 );
    const dyn::TrajectoryFlight flight = fly( build( std::array{ 0.0, 0.0, 0.0 } ), true, {}, places );
    REQUIRE( flight.arcs[0].places.size() == 3 );
    CHECK( flight.arcs[0].places[0].epoch == after( 3000.0 ) );
    CHECK( flight.arcs[0].places[1].epoch == epoch0() );
    CHECK( flight.arcs[0].places[2].epoch == after( 1000.0 ) );
    CHECK( flight.arcs[0].places[1].x == flight.arcs[0].start.x );
    for ( std::size_t e = 4; e < 7; ++e )
    {
        CHECK( c.analytic[e].col( 1 ).isZero() );
    }
    CHECK( c.analytic[7].col( 1 ).norm() > 1e-9 );
    for ( std::size_t e = 4; e < 8; ++e )
    {
        CHECK( c.analytic[e].row( 7 ).isZero() );
    }
}

TEST_CASE(
    "A flight's columns and places at epochs: what is refused (spec 0042 section 4.3, part 3)",
    "[trajectory][flight][partials][columns]" )
{
    const dyn::TrajectoryDescription t = trajectory(
        { keplerian( "start", { 6900.0, 0.01, 53.0 * deg, 10.0 * deg, 20.0 * deg, 30.0 * deg }, 500.0 ),
          arc( "coast", "leo", 1.0 * hour ) } );
    const auto refused = [&]( const dyn::FlightSettings& settings, std::string_view path, std::string_view part )
    {
        const auto f = dyn::fly_trajectory( universe(), t, settings );
        REQUIRE( !f );
        INFO( f.error().front().path << ": " << f.error().front().message );
        CHECK( f.error().front().path == path );
        CHECK( f.error().front().message.contains( part ) );
    };
    refused(
        { .partials = true, .columns = { .states = { "strat" }, .parameters = {} } }, "columns.states[0]",
        "did you mean 'start'?" );
    refused(
        { .partials = true, .columns = { .states = { "start", "start" }, .parameters = {} } }, "columns.states[1]",
        "asked twice" );
    refused(
        { .partials = true, .columns = { .states = {}, .parameters = { { .dynamics = "high", .name = "Cd" } } } },
        "columns.parameters[0]", "no arc flies in a dynamics named 'high'" );
    refused(
        { .partials = true, .columns = { .states = {}, .parameters = { { .dynamics = "leo", .name = "sum" } } } },
        "columns.parameters[0]", "did you mean 'sun'?" );
    refused(
        { .partials = true, .columns = { .states = {}, .parameters = { { .dynamics = "leo", .name = "mass" } } } },
        "columns.parameters[0]", "the flight's own" );
    const auto none = dyn::fly_trajectory( universe(), t, { .columns = { .states = { "start" }, .parameters = {} } } );
    REQUIRE_FALSE( none );
    CHECK( none.error().front().message.contains( "with partials" ) );
    const auto outside = dyn::fly_trajectory(
        universe(), t, { .places = { { .arc = "coast", .shares = {}, .epochs = { after( 2.0 * hour ) } } } } );
    REQUIRE_FALSE( outside );
    CHECK( outside.error().front().message.contains( "outside" ) );
    const auto both = dyn::fly_trajectory(
        universe(), t, { .places = { { .arc = "coast", .shares = { 0.5 }, .epochs = { after( 0.5 * hour ) } } } } );
    REQUIRE_FALSE( both );
}

} // namespace
} // namespace lunorbit_unity_id
