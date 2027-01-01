// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// An arc until a function reaches a value (spec 0032 section 10.6, increment 6.11): the perilune about the Moon on an
// arc about the Earth, the crossings of the Earth and the Moon's x axis in their turning axes (rising, falling, either,
// the second), an angle's crossing and its far side, the event's epoch and the end's partials against central
// differences, the line and the long form written back, and the errors. The lunar work runs on the host and the GPU
// alone (spec 0032 section 10): the on-board cross build leaves this file out.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <format>
#include <numbers>
#include <print>
#include <string>
#include <string_view>
#include <variant>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/elements.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/trajectory_config.hpp"
#include "lunorbit/dynamics/host/trajectory_description.hpp"
#include "lunorbit/dynamics/host/trajectory_flight.hpp"
#include "lunorbit/dynamics/host/trajectory_variables.hpp"
#include "lunorbit/dynamics/host/universe.hpp"
#include "lunorbit/dynamics/host/universe_config.hpp"
#include "lunorbit/dynamics/orbit_axes.hpp"
#include "lunorbit/host/config/adjustable.hpp"
#include "lunorbit/host/config/scalars.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/config.hpp"
#include "lunorbit/time_frames/host/spk_kernels.hpp"

namespace lunorbit_unity_id
{
namespace
{

namespace dyn = lunorbit::dynamics;
namespace cfg = lunorbit::config;
using Tdb = lunorbit::time_frames::Epoch< lunorbit::time_frames::TimeScale::TDB >;
using lunorbit::Mat3d;
using lunorbit::Vec3d;
using lunorbit::Vec6d;

constexpr double deg = std::numbers::pi / 180.0;
constexpr double gm = 398600.4415;

// The Earth and the Moon from DE432s, the axes that turn with them, and a dynamics about the Earth with the Moon's
// pull.
[[nodiscard]] std::string universe_text()
{
    return std::format(
        R"(schema_version: 1
kind: universe
name: earth-moon
ephemerides:
  - {}
bodies:
  - name: Earth
    gm: 398600.4415 km^3/s^2
  - name: Moon
    gm: 4902.800066 km^3/s^2
spacecraft:
  - name: sat
    thrusters:
      - name: hall
        thrust: 1 N
        specific_impulse: 1500 s
axes:
  - name: earth_moon
    type: rotating
    body: Earth
    secondary: Moon
dynamics:
  - name: lunar
    center: Earth
    span:
      start: 2026-01-01T00:00:00 TDB
      end: 2026-01-15T00:00:00 TDB
    forces:
      - type: point_mass
        body: Earth
      - type: third_body
        body: Moon
)",
        LUNORBIT_DE432S_PATH );
}

[[nodiscard]] const dyn::UniverseDescription& universe()
{
    static const dyn::UniverseDescription u = []
    {
        auto r = dyn::read_universe( universe_text(), "earth-moon.yaml" );
        REQUIRE( r );
        auto resolved = dyn::resolve_universe( *r );
        REQUIRE( resolved );
        return resolved.value_or( dyn::UniverseDescription{} );
    }();
    return u;
}

// The Earth and the Moon's axes, resolved with the dynamics' model.
struct Built
{
    dyn::Model model;
    dyn::detail::flight_impl::RotatingChains chains;
};

[[nodiscard]] const Built& built()
{
    static const Built b = []
    {
        auto d = dyn::model_description( universe(), "lunar" );
        REQUIRE( d );
        auto m = dyn::build( std::move( *d ) );
        REQUIRE( m );
        dyn::detail::flight_impl::RotatingChains chains( universe(), *m );
        return Built{ .model = std::move( *m ), .chains = std::move( chains ) };
    }();
    return b;
}

[[nodiscard]] dyn::OrbitAxesView earth_moon()
{
    auto v = dyn::detail::flight_impl::axes_view(
        universe(), cfg::Ref< dyn::UniverseAxes >{ "earth_moon" }, built().model, built().chains, "axes" );
    REQUIRE( v );
    return *v;
}

[[nodiscard]] Tdb moved( const Tdb& t, double seconds )
{
    const auto d = lunorbit::time_frames::Duration::nearest( seconds );
    REQUIRE( d );
    return t + *d;
}

// The Moon about the Earth from DE432s, read apart from the model's chain.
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

// A state's position and velocity in the Earth and the Moon's axes at its epoch: r_A = Q r, v_A = Q v + Q̇ r.
[[nodiscard]] Vec6d in_earth_moon( const Tdb& t, const Vec6d& x )
{
    using D = lunorbit::math::Dual< double, lunorbit::math::Static< 1 > >;
    const auto q = dyn::axes_rows( earth_moon(), t, D::variable( 0.0, 0 ) );
    REQUIRE( q );
    Mat3d rows;
    Mat3d rate;
    for ( int i = 0; i < 3; ++i )
    {
        for ( int j = 0; j < 3; ++j )
        {
            rows( i, j ) = ( *q )( i, j ).v;
            rate( i, j ) = ( *q )( i, j ).d[0];
        }
    }
    Vec6d out;
    out << rows * x.head< 3 >(), rows * x.tail< 3 >() + rate * x.head< 3 >();
    return out;
}

// A trajectory of one coast in `lunar` from the control point `start` at 2026-01-03 whose orbit is `orbit` (its lines
// indented by six), until its end `end` (its lines indented by four).
[[nodiscard]] std::string trajectory_text( std::string_view orbit, std::string_view end )
{
    return std::format(
        R"(schema_version: 2
kind: trajectory
name: coast
spacecraft: sat
timeline:
  - name: start
    type: control
    epoch: 2026-01-03T00:00:00 TDB
    mass: 1000 kg
    orbit:
{}  - name: coast
    dynamics: lunar
    {}
)",
        orbit, end );
}

[[nodiscard]] dyn::TrajectoryDescription trajectory( std::string_view orbit, std::string_view end )
{
    auto t = dyn::read_trajectory( trajectory_text( orbit, end ), universe() );
    if ( !t )
    {
        for ( const lunorbit::Error& e : t.error() )
        {
            UNSCOPED_INFO( e.path << ": " << e.message );
        }
    }
    REQUIRE( t );
    return *t;
}

[[nodiscard]] std::string cartesian( std::string_view frame, const Vec6d& x, std::string_view center = "Earth" )
{
    return std::format(
        "      type: cartesian\n      center: {}\n      frame: {}\n      x: {:.17g} km\n      y: {:.17g} km\n      "
        "z: {:.17g} km\n      vx: {:.17g} km/s\n      vy: {:.17g} km/s\n      vz: {:.17g} km/s\n",
        center, frame, x[0], x[1], x[2], x[3], x[4], x[5] );
}

[[nodiscard]] std::string elements( double true_anomaly )
{
    return std::format(
        "      type: keplerian\n      center: Earth\n      frame: icrf\n      semi_major_axis: 7000 km\n      "
        "eccentricity: 0.1\n      inclination: 30 deg\n      node: 20 deg\n      argument_of_perigee: 40 deg\n      "
        "true_anomaly: {} deg\n",
        true_anomaly );
}

const dyn::Options tight{ .rtol = 1e-12, .atol = 1e-12 };

[[nodiscard]] dyn::FlownArc fly( const dyn::TrajectoryDescription& t, bool partials = false )
{
    auto f = dyn::fly_trajectory( universe(), t, { .options = tight, .partials = partials } );
    if ( !f )
    {
        for ( const lunorbit::Error& e : f.error() )
        {
            UNSCOPED_INFO( e.path << ": " << e.message );
        }
    }
    REQUIRE( f );
    return f->arcs[0];
}

[[nodiscard]] double seconds( const dyn::FlownArc& a )
{
    return ( a.end.epoch - a.start.epoch ).to_seconds();
}

// About the Moon: 5000 km from it, falling inward at 0.1 km/s (a = 5210 km, e = 0.107): its perilune at 4650 km about
// 1.6 h on, its apolune half a revolution (4.7 h) after it.
[[nodiscard]] Vec6d about_moon()
{
    return Vec6d{ 5000.0, 0.0, 0.0, -0.1, 1.0, 0.1 };
}

// About the Earth at 60 000 km, nearly circular, its y in the Earth and the Moon's axes 2000 km and rising.
[[nodiscard]] Vec6d far_out()
{
    return Vec6d{ 60000.0, 2000.0, -1500.0, 0.05, 2.4, 0.3 };
}

TEST_CASE(
    "Function events: the perilune about the Moon on an arc about the Earth (spec 0032 increment 6.11)",
    "[trajectory][lunar][events]" )
{
    // Section 10.6: the radial velocity about the Moon (the state less DE432s's Moon) crossing zero upward. At the end
    // it is zero by hand from DE432s; a second earlier it was falling, a second later rising. Falling ends at the
    // apolune.
    const dyn::FlownArc perilune =
        fly( trajectory( cartesian( "icrf", about_moon(), "Moon" ), "end: Moon.radial_velocity = 0 km/s rising" ) );
    const auto radial_velocity = [&]( const Tdb& t, const Vec6d& x )
    {
        const Vec6d y = x - moon_at( t );
        return y.head< 3 >().dot( y.tail< 3 >() ) / y.head< 3 >().norm();
    };
    const double at_end = radial_velocity( perilune.end.epoch, perilune.end.x );
    const double distance = ( perilune.end.x - moon_at( perilune.end.epoch ) ).head< 3 >().norm();
    std::println(
        "  the perilune after {:.6f} s at {:.6f} km from the Moon: the radial velocity {:.2e} km/s",
        seconds( perilune ), distance, at_end );
    CHECK( std::abs( at_end ) < 1e-10 );
    CHECK( distance < 5000.0 );
    CHECK( seconds( perilune ) > 600.0 );
    CHECK( seconds( perilune ) < 7200.0 );
    const auto around = [&]( double offset )
    {
        const std::string end = std::format( "end: {:.17g} s", seconds( perilune ) + offset );
        const dyn::FlownArc a = fly( trajectory( cartesian( "icrf", about_moon(), "Moon" ), end ) );
        return radial_velocity( a.end.epoch, a.end.x );
    };
    CHECK( around( -1.0 ) < 0.0 );
    CHECK( around( 1.0 ) > 0.0 );

    const dyn::FlownArc apolune =
        fly( trajectory( cartesian( "icrf", about_moon(), "Moon" ), "end: Moon.radial_velocity = 0 km/s falling" ) );
    const double far = ( apolune.end.x - moon_at( apolune.end.epoch ) ).head< 3 >().norm();
    std::println(
        "  the apolune after {:.6f} s at {:.6f} km: the radial velocity {:.2e} km/s", seconds( apolune ), far,
        radial_velocity( apolune.end.epoch, apolune.end.x ) );
    CHECK( std::abs( radial_velocity( apolune.end.epoch, apolune.end.x ) ) < 1e-10 );
    CHECK( far > distance );
    CHECK( seconds( apolune ) - seconds( perilune ) > 4.0 * 3600.0 );
}

TEST_CASE(
    "Function events: the x axis of the Earth and the Moon's axes crossed (spec 0032 increment 6.11)",
    "[trajectory][lunar][events]" )
{
    // y in the turning axes crossing zero: falling first (y starts at 2000 km rising, about half a synodic revolution
    // of 43 h on), then rising; `either` takes the first, the long form's occurrence 2 the second rising one.
    const std::string orbit = cartesian( "earth_moon", far_out() );
    const dyn::FlownArc falling = fly( trajectory( orbit, "end: Earth.y(earth_moon) = 0 km falling" ) );
    const dyn::FlownArc rising = fly( trajectory( orbit, "end: Earth.y(earth_moon) = 0 km rising" ) );
    const dyn::FlownArc either = fly( trajectory( orbit, "end: Earth.y(earth_moon) = 0 km" ) );
    const dyn::FlownArc second = fly( trajectory(
        orbit, "end:\n      event: function\n      function: \"y\"\n      body: Earth\n      axes: earth_moon\n      "
               "value: 0 km\n      direction: rising\n      occurrence: 2" ) );
    for ( const dyn::FlownArc* a : { &falling, &rising, &either, &second } )
    {
        const Vec6d local = in_earth_moon( a->end.epoch, a->end.x );
        std::println( "  after {:.6f} s: y {:.2e} km, vy {:.6f} km/s in the axes", seconds( *a ), local[1], local[4] );
        CHECK( std::abs( local[1] ) < 1e-6 );
    }
    CHECK( in_earth_moon( falling.end.epoch, falling.end.x )[4] < 0.0 );
    CHECK( in_earth_moon( rising.end.epoch, rising.end.x )[4] > 0.0 );
    CHECK( in_earth_moon( second.end.epoch, second.end.x )[4] > 0.0 );
    CHECK( either.end.epoch == falling.end.epoch );
    CHECK( seconds( falling ) > 0.3 * 43.0 * 3600.0 );
    CHECK( seconds( falling ) < seconds( rising ) );
    CHECK( seconds( second ) - seconds( rising ) > 0.8 * 43.0 * 3600.0 );
    CHECK( seconds( second ) - seconds( rising ) < 1.2 * 43.0 * 3600.0 );
}

TEST_CASE(
    "Function events: an angle's crossing and its far side (spec 0032 increment 6.11)", "[trajectory][lunar][events]" )
{
    // The true anomaly from 90 deg: 0 deg is reached at the perigee, through the wrap at 180 deg, where the event's
    // function jumps from pi to -pi (its far side, no event, section 10.6); either way or rising the same. 180 deg is
    // reached at the apogee. Each against the apsis' own event: the osculating r . v is zero where the anomaly is 0 or
    // 180 deg.
    const auto apart = []( const dyn::FlownArc& a, const dyn::FlownArc& b )
    { return std::abs( ( a.end.epoch - b.end.epoch ).to_seconds() ); };
    const dyn::FlownArc perigee = fly( trajectory( elements( 90.0 ), "end: perigee" ) );
    const dyn::FlownArc apogee = fly( trajectory( elements( 90.0 ), "end: apogee" ) );
    const dyn::FlownArc zero = fly( trajectory( elements( 90.0 ), "end: Earth.true_anomaly = 0 deg" ) );
    const dyn::FlownArc rising = fly( trajectory( elements( 90.0 ), "end: Earth.true_anomaly = 0 deg rising" ) );
    const dyn::FlownArc half = fly( trajectory( elements( 90.0 ), "end: Earth.true_anomaly = 180 deg" ) );
    const dyn::FlownArc before = fly( trajectory( elements( -90.0 ), "end: Earth.true_anomaly = 180 deg" ) );
    const dyn::FlownArc apogee_before = fly( trajectory( elements( -90.0 ), "end: apogee" ) );
    std::println(
        "  0 deg from 90 deg after {:.6f} s, the perigee's {:.2e} s apart; 180 deg {:.2e} s from the apogee's, from "
        "-90 "
        "deg {:.2e} s",
        seconds( zero ), apart( zero, perigee ), apart( half, apogee ), apart( before, apogee_before ) );
    CHECK( seconds( zero ) > seconds( apogee ) );
    CHECK( apart( zero, perigee ) < 1e-6 );
    CHECK( apart( rising, perigee ) < 1e-6 );
    CHECK( apart( half, apogee ) < 1e-6 );
    CHECK( apart( before, apogee_before ) < 1e-6 );
    const dyn::Elements< double > el = dyn::elements( zero.end.x, gm );
    CHECK( std::abs( std::remainder( el.u - 40.0 * deg, 2.0 * std::numbers::pi ) ) < 1e-3 );
}

TEST_CASE(
    "Function events: the end's partials against central differences (spec 0032 increment 6.11)",
    "[trajectory][lunar][events]" )
{
    // The perilune about the Moon (its rate through the Moon's motion) and y in the turning axes (through their turn):
    // the end's rows ( position, velocity, mass, epoch ) by the start's vy and its epoch, against central differences
    // of flights with those moved. The event's epoch partial carries the function's time dependence (dt in g).
    const auto end_at = [&]( std::string_view orbit, std::string_view until, std::size_t free, double step )
    {
        dyn::TrajectoryDescription t = trajectory( orbit, until );
        dyn::TimelineEntry& start = t.timeline[0];
        auto& o = std::get< dyn::CartesianOrbit >( start.orbit.value() ); // NOLINT(bugprone-unchecked-optional-access)
        if ( free == 0 )
        {
            o.vy.value += step;
            o.vy.free = true;
        }
        else
        {
            const Tdb t0 = start.epoch.value_or( cfg::Adjustable< Tdb >{} ).value;
            start.epoch = cfg::Adjustable< Tdb >{ .value = moved( t0, step ), .free = true };
        }
        return fly( t, true );
    };
    struct Case
    {
        std::string orbit;
        std::string until;
    };
    const std::array< Case, 2 > cases{
        Case{ .orbit = cartesian( "icrf", about_moon(), "Moon" ),
              .until = "end: Moon.radial_velocity = 0 km/s rising" },
        Case{ .orbit = cartesian( "earth_moon", far_out() ), .until = "end: Earth.y(earth_moon) = 0 km falling" },
    };
    // The steps: vy's where the differences' truncation is below 1e-7 of the partials; the flights' own noise (about
    // 4e-11 km/s in the end's velocity at rtol 1e-12 around the Moon, 1e-9 s in the event's epoch) over twice the step.
    const std::array< double, 2 > steps{ 2.5e-5, 2.0 }; // km/s, s
    for ( const Case& c : cases )
    {
        double worst = 0.0;
        for ( std::size_t j = 0; j < 2; ++j )
        {
            const double h = steps[j];
            const dyn::FlownArc nominal = end_at( c.orbit, c.until, j, 0.0 );
            const Eigen::Matrix< double, 8, 1 > analytic = dyn::dense( nominal.end_partials, 1 ).col( 0 );
            const dyn::FlownArc plus = end_at( c.orbit, c.until, j, h );
            const dyn::FlownArc minus = end_at( c.orbit, c.until, j, -h );
            Eigen::Matrix< double, 8, 1 > differences = Eigen::Matrix< double, 8, 1 >::Zero();
            differences.head< 6 >() = ( plus.end.x - minus.end.x ) / ( 2.0 * h );
            differences[7] = ( plus.end.epoch - minus.end.epoch ).to_seconds() / ( 2.0 * h );
            const double epoch_allowed = 1e-6 * std::abs( analytic[7] ) + 1e-8 / ( 2.0 * h );
            const double position_allowed = 1e-6 * analytic.head< 3 >().norm() + 1e-9 / ( 2.0 * h );
            const double velocity_allowed = 1e-6 * analytic.segment< 3 >( 3 ).norm() + 1e-10 / ( 2.0 * h );
            INFO(
                std::format(
                    "{}, column {}: the epoch's {:.9e} against {:.9e}; the position apart {:.3e} of {:.3e}, the "
                    "velocity {:.3e} of {:.3e}",
                    c.until, j, analytic[7], differences[7], ( analytic - differences ).head< 3 >().norm(),
                    analytic.head< 3 >().norm(), ( analytic - differences ).segment< 3 >( 3 ).norm(),
                    analytic.segment< 3 >( 3 ).norm() ) );
            CHECK( std::abs( analytic[7] - differences[7] ) < epoch_allowed );
            CHECK( ( analytic - differences ).head< 3 >().norm() < position_allowed );
            CHECK( ( analytic - differences ).segment< 3 >( 3 ).norm() < velocity_allowed );
            worst = std::max(
                { worst, std::abs( analytic[7] - differences[7] ) / epoch_allowed,
                  ( analytic - differences ).head< 3 >().norm() / position_allowed,
                  ( analytic - differences ).segment< 3 >( 3 ).norm() / velocity_allowed } );
        }
        std::println( "  {}: the end's partials the worst {:.3g} of their allowance", c.until, worst );
    }
}

TEST_CASE(
    "Function events: the line and the long form written back (spec 0032 increment 6.11)",
    "[trajectory][lunar][events]" )
{
    // The line; its value in the function's unit (a scenario keeps the units as read, spec 0032 increment 4.7); the
    // long form where the occurrence is not the first.
    const auto round_trip = [&]( std::string_view orbit, std::string_view until )
    {
        const dyn::TrajectoryDescription t = trajectory( orbit, until );
        const std::string written = dyn::write_trajectory( t );
        auto back = dyn::read_trajectory( written, universe() );
        REQUIRE( back );
        CHECK( dyn::write_trajectory( *back ) == written );
        return written;
    };
    const std::string moon = cartesian( "icrf", about_moon(), "Moon" );
    CHECK( round_trip( moon, "end: Moon.radial_velocity = 0 km/s rising" )
               .contains( "end: Moon.radial_velocity = 0 km/s rising\n" ) );
    CHECK( round_trip( moon, "end: Moon.radius = 4900 km" ).contains( "end: Moon.radius = 4900 km\n" ) );
    CHECK( round_trip( moon, "end: Earth.y(earth_moon) = 1000 m falling" )
               .contains( "end: Earth.y(earth_moon) = 1 km falling\n" ) );
    CHECK( round_trip( elements( 90.0 ), "end: Earth.true_anomaly = 180 deg" )
               .contains( "end: Earth.true_anomaly = 3.141592653589793 rad\n" ) );
    const std::string second = round_trip(
        moon, "end:\n      event: function\n      function: \"y\"\n      body: Earth\n      axes: earth_moon\n      "
              "value: 0 km\n      direction: rising\n      occurrence: 2" );
    CHECK( second.contains( "event: function\n" ) );
    CHECK( second.contains( "function: \"y\"\n" ) );
    CHECK( second.contains( "value: 0 km\n" ) );
    CHECK( second.contains( "occurrence: 2\n" ) );

    const dyn::TrajectoryDescription t = trajectory( moon, "end: Moon.radial_velocity = 0 km/s rising" );
    REQUIRE( t.timeline[1].end );
    REQUIRE( t.timeline[1].end.value_or( dyn::EndCondition{} ).event );
    const dyn::ArcEvent e = t.timeline[1].end.value_or( dyn::EndCondition{} ).event.value_or( dyn::ArcEvent{} );
    CHECK( e.event == dyn::ArcEventKind::Function );
    CHECK( e.function == dyn::PointFunction::RadialVelocity );
    CHECK( e.body.value_or( cfg::Ref< dyn::UniverseBody >{} ).name == "Moon" );
    CHECK( e.direction == dyn::Crossing::Rising );
    CHECK( e.value == 0.0 );
    CHECK( e.occurrence == 1 );
}

TEST_CASE( "Function events: the errors (spec 0032 increment 6.11)", "[trajectory][lunar][events]" )
{
    using V = std::vector< std::string >;
    const auto errors_of = []( std::string_view until )
    {
        V out;
        const auto t = dyn::read_trajectory(
            trajectory_text( cartesian( "icrf", about_moon(), "Moon" ), until ), universe(), "t.yaml" );
        if ( t )
        {
            out.emplace_back( "read" );
            return out;
        }
        for ( const lunorbit::Error& e : t.error() )
        {
            out.push_back( std::format( "{}: {}: {}", e.source, e.path, e.message ) );
        }
        return out;
    };
    CHECK(
        errors_of( "end: mass = 900 kg" ) ==
        V{ "t.yaml:22:10: timeline.coast.end: an arc's event is of its flight's "
           "state: not the mass, and an epoch is an end of its own ('end: EPOCH')" } );
    CHECK(
        errors_of( "end: epoch = 1000 s" ) ==
        V{ "t.yaml:22:10: timeline.coast.end: an arc's event is of its flight's "
           "state: not the mass, and an epoch is an end of its own ('end: EPOCH')" } );
    CHECK(
        errors_of( "end: mean Earth.semi_major_axis = 7000 km" ) ==
        V{ "t.yaml:22:10: timeline.coast.end: an arc's event has no mean: a mean is a flight of its own" } );
    CHECK(
        errors_of( "end: Earth.y = 0 km" ) == V{ "t.yaml:22:10: timeline.coast.end: the function depends on the axes: "
                                                 "name them, as FUNCTION(icrf) or the universe's" } );
    CHECK(
        errors_of( "end: Earth.radius(earth_moon) = 0 km" ) ==
        V{ "t.yaml:22:10: timeline.coast.end.axes: the function does not depend on the axes: leave them out" } );
    CHECK(
        errors_of( "end: radius = 7000 km" ) ==
        V{ "t.yaml:22:10: timeline.coast.end: the function is of an orbit about a body: write it as BODY.FUNCTION" } );
    CHECK(
        errors_of( "end: Earth.radius = 7000" ) ==
        V{ "t.yaml:22:25: timeline.coast.end: '7000' needs a unit of length (km)" } );
    CHECK(
        errors_of( "end: Earth.radius = 7000 km upward" ) ==
        V{ "t.yaml:22:33: timeline.coast.end: unknown choice 'upward' (one of: rising, falling, either)" } );
    CHECK(
        errors_of( "end: Earth.radius 7000 km" ) ==
        V{ "t.yaml:22:23: timeline.coast.end: expected '=' after the function, found '7000 km'" } );
    CHECK(
        errors_of( "end: Phobos.radius = 7000 km" ) ==
        V{ "t.yaml:22:10: timeline.coast.end.body: no Body named 'Phobos' (defined: Earth, Moon)" } );
    CHECK(
        errors_of( "end: function" ) == V{ "t.yaml:22:10: timeline.coast.end: a function's event is written "
                                           "BODY.FUNCTION[(AXES)] = VALUE [rising | falling]" } );
    CHECK(
        errors_of( "end:\n      event: function\n      function: \"y\"\n      body: Earth\n      axes: earth_moon" ) ==
        V{ "t.yaml:22:5: timeline.coast.end.value: a function's event gives the value it reaches" } );
    CHECK(
        errors_of( "end:\n      event: function\n      body: Earth\n      value: 1 km" ) ==
        V{ "t.yaml:22:5: timeline.coast.end.function: a function's event names its function" } );
    CHECK(
        errors_of( "end:\n      event: apogee\n      value: 1 km" ) ==
        V{ "t.yaml:23:14: timeline.coast.end.event: only a function's event has a function, a body, a station, a value "
           "and a direction" } );
}

} // namespace
} // namespace lunorbit_unity_id
