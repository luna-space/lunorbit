// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// A trajectory's thrust arc with the engine off in the shadow (lunorbit/dynamics/host/trajectory_flight.hpp; spec 0041
// section 2.6, spec 0032 section 12.10): spec 0041 test 8, the pieces' ends at the light's crossing of its threshold
// and at the fraction's edges, the mass the line's over the time on, the arc flown back to its start; the dynamics
// without a shadow refused (test 7's flight part).
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <format>
#include <numbers>
#include <print>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/elements.hpp"
#include "lunorbit/dynamics/host/arcs.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/trajectory.hpp"
#include "lunorbit/dynamics/host/trajectory_description.hpp"
#include "lunorbit/dynamics/host/trajectory_flight.hpp"
#include "lunorbit/dynamics/host/universe.hpp"
#include "lunorbit/dynamics/host/universe_config.hpp"
#include "lunorbit/dynamics/thrust.hpp"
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

constexpr double deg = std::numbers::pi / 180.0;
constexpr double gm = 398600.4415;
constexpr double radius = 6378.137;
constexpr double mass = 150.0;
constexpr double thrust_kn = 15e-6;
constexpr double isp = 1500.0;

// Spec 0041 test 4's world as a universe: J2 and the Earth's shadow, the Sun's radiation pressure on a negligible area
// (1e-6 m^2 on 150 kg), the Earth its occulter, DE432s's Sun; and the same J2 without the shadow.
[[nodiscard]] std::string universe_text()
{
    return std::format(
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
  - name: shadow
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
  - name: j2
    center: Earth
    forces:
      - type: point_mass
        body: Earth
      - type: zonal_j2
        body: Earth
)",
        LUNORBIT_DE432S_PATH );
}

[[nodiscard]] const dyn::UniverseDescription& universe()
{
    static const dyn::UniverseDescription u = []
    {
        auto r = dyn::read_universe( universe_text(), "earth-shadow.yaml" );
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
    return *e;
}

// Spec 0041 test 4's circle: 500 km, 53 deg, its node at 30 deg; the Sun 27.7 deg from its plane, a third of each
// revolution in the shadow.
[[nodiscard]] dyn::StateDescription circle()
{
    return dyn::StateDescription{ .epoch = { .value = epoch0() },
                                  .mass = cfg::fixed( mass ),
                                  .orbit = dyn::KeplerianOrbit{ .center = { .name = "Earth" },
                                                                .frame = { .name = "icrf" },
                                                                .semi_major_axis = cfg::fixed( radius + 500.0 ),
                                                                .eccentricity = cfg::fixed( 0.0 ),
                                                                .inclination = cfg::fixed( 53.0 * deg ),
                                                                .node = cfg::fixed( 30.0 * deg ),
                                                                .argument_of_perigee = cfg::fixed( 0.0 ),
                                                                .true_anomaly = cfg::fixed( 0.3 ) } };
}

// A state description of a flight's end, Cartesian in ICRF.
[[nodiscard]] dyn::StateDescription cartesian( const dyn::FlightEnd& end )
{
    return dyn::StateDescription{ .epoch = { .value = end.epoch },
                                  .mass = cfg::fixed( end.mass ),
                                  .orbit = dyn::CartesianOrbit{ .center = { .name = "Earth" },
                                                                .frame = { .name = "icrf" },
                                                                .x = cfg::fixed( end.x[0] ),
                                                                .y = cfg::fixed( end.x[1] ),
                                                                .z = cfg::fixed( end.x[2] ),
                                                                .vx = cfg::fixed( end.x[3] ),
                                                                .vy = cfg::fixed( end.x[4] ),
                                                                .vz = cfg::fixed( end.x[5] ) } };
}

// The raise along track for `seconds`, the engine off in the shadow, at the fraction given (1: none).
[[nodiscard]] dyn::TimelineEntry raise( double seconds, double fraction, std::string_view dynamics = "shadow" )
{
    dyn::TimelineEntry a{ .name = "raise", .dynamics = { .name = std::string{ dynamics } } };
    a.end = dyn::EndCondition{ .duration = cfg::fixed( seconds ) };
    a.thrust = dyn::ArcThrust{ .thruster = { .name = "hall" }, .eclipses = dyn::ArcEclipses::Coast };
    if ( fraction < 1.0 )
    {
        a.thrust->fraction = cfg::fixed( fraction );
        a.thrust->axes = cfg::Ref< dyn::UniverseAxes >{ .name = "icrf" };
    }
    return a;
}

[[nodiscard]] dyn::TrajectoryDescription trajectory( std::vector< dyn::TimelineEntry > timeline )
{
    return dyn::TrajectoryDescription{ .name = "t",
                                       .spacecraft = { .name = "sat" },
                                       .timeline = std::move( timeline ) };
}

const dyn::Options tight{ .rtol = 1e-13, .atol = 1e-13 };

[[nodiscard]] dyn::FlownArc fly( const dyn::TrajectoryDescription& t, bool keep )
{
    auto f = dyn::fly_trajectory( universe(), t, { .options = tight, .keep_solutions = keep } );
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

// The model's shadow factor at a state (the flight's model but its mass parameter, which the shadow does not read).
[[nodiscard]] double light( const Tdb& t, const Vec6d& x )
{
    static const dyn::Model m = []
    {
        auto d = dyn::model_description( universe(), "shadow", "sat", mass );
        REQUIRE( d );
        auto built = dyn::build( std::move( *d ) );
        REQUIRE( built );
        return std::move( *built );
    }();
    const auto nu = m.dynamics().shadow( t, 0.0, x );
    REQUIRE( nu );
    return *nu;
}

} // namespace

TEST_CASE(
    "A thrust arc with the engine off in the shadow: the pieces' edges, the mass, flown back (spec 0041 test 8)",
    "[trajectory][flight][shadow]" )
{
    const double period = 2.0 * std::numbers::pi * std::sqrt( std::pow( radius + 500.0, 3 ) / gm );
    const double duration = 3.0 * period;
    const double flow = thrust_kn / ( dyn::standard_gravity_km_s2 * isp );
    for ( const double fraction : { 1.0, 0.8 } )
    {
        const dyn::FlownArc f =
            fly( trajectory( { dyn::control_point( "start", circle() ), raise( duration, fraction ) } ), true );
        const double threshold = std::pow( std::cos( std::numbers::pi * fraction / 2.0 ), 2 );
        // Every piece but the last ends at the light's crossing of 1/2 or at the fraction's edge.
        std::size_t at_light = 0;
        std::size_t at_edge = 0;
        double worst_light = 0.0;
        double worst_edge = 0.0;
        REQUIRE( f.solution.size() >= 2 );
        for ( std::size_t i = 0; i + 1 < f.solution.size(); ++i )
        {
            const auto& end = f.solution[i].end;
            const Vec6d x{ end.x };
            const double by_light = std::abs( light( end.t, x ) - 0.5 );
            const double by_edge = fraction < 1.0 ? std::abs( dyn::node_score( x ) - threshold ) : 1.0;
            if ( by_light < by_edge )
            {
                ++at_light;
                worst_light = std::max( worst_light, by_light );
            }
            else
            {
                ++at_edge;
                worst_edge = std::max( worst_edge, by_edge );
            }
        }
        const double span = ( f.end.epoch - f.start.epoch ).to_seconds();
        std::println(
            "41 test 8 at {}: {} pieces, {} at the light ({:.2e} from 1/2), {} at the fraction's edge ({:.2e}); {} "
            "switches, the engine on {:.4f} of the time",
            fraction, f.solution.size(), at_light, worst_light, at_edge, worst_edge, f.switches, f.on_time / span );
        // Into and out of the shadow once a revolution, three revolutions; at 80 % four edges a revolution, of which
        // the two in the shadow are not watched (the engine off whatever the arc does): each piece's end switches it.
        CHECK( ( at_light == 6 || at_light == 7 ) );
        CHECK( worst_light < 1e-6 );
        CHECK( worst_edge < 1e-9 );
        if ( fraction == 1.0 )
        {
            CHECK( at_edge == 0 );
            CHECK( f.switches == at_light );
            // A third of each revolution in the shadow (spec 0041 test 4).
            CHECK( f.on_time / span > 0.6 );
            CHECK( f.on_time / span < 0.75 );
        }
        else
        {
            CHECK( at_edge == 6 );
            CHECK( f.switches == at_light + at_edge );
            CHECK( f.on_time / span < 0.6 );
        }
        // The mass is the line's over the time on (spec 0041 (4)).
        CHECK( std::abs( f.end.mass - ( mass - flow * f.on_time ) ) < 1e-12 * mass );

        // Flown back from its end over the same time: the same switches, the same time on, back to the start.
        dyn::TimelineEntry back = raise( duration, fraction );
        back.name = "back";
        const dyn::FlownArc b = fly( trajectory( { back, dyn::control_point( "end", cartesian( f.end ) ) } ), false );
        const Vec6d x0 = dyn::orbit_state( circle().orbit, gm );
        INFO( "back to the start within " << ( b.start.x.head< 3 >() - x0.head< 3 >() ).norm() << " km" );
        CHECK( b.direction == dyn::ArcDirection::Backward );
        CHECK( b.switches == f.switches );
        CHECK( std::abs( b.on_time - f.on_time ) < 1e-6 );
        CHECK( ( b.start.x.head< 3 >() - x0.head< 3 >() ).norm() < 1e-8 );
        CHECK( std::abs( b.start.mass - mass ) < 1e-9 );
    }
}

TEST_CASE(
    "A thrust arc with the engine off in the shadow: thrust through it as before, a dynamics without a shadow refused "
    "(spec 0041 tests 7 and 8)",
    "[trajectory][flight][shadow]" )
{
    const double duration = 7200.0;
    // `eclipses: thrust` is the arc without the key, to the bit; and the engine on throughout.
    dyn::TimelineEntry through = raise( duration, 1.0 );
    through.thrust.value().eclipses = dyn::ArcEclipses::Thrust; // NOLINT(bugprone-unchecked-optional-access)
    dyn::TimelineEntry plain = raise( duration, 1.0 );
    plain.thrust.value().eclipses.reset(); // NOLINT(bugprone-unchecked-optional-access)
    const dyn::FlownArc a = fly( trajectory( { dyn::control_point( "start", circle() ), through } ), false );
    const dyn::FlownArc b = fly( trajectory( { dyn::control_point( "start", circle() ), plain } ), false );
    CHECK( a.end.x == b.end.x );
    CHECK( a.switches == 0 );
    CHECK( a.on_time == duration );
    // The engine off in the shadow needs the dynamics' shadow.
    const auto refused = dyn::fly_trajectory(
        universe(), trajectory( { dyn::control_point( "start", circle() ), raise( duration, 1.0, "j2" ) } ) );
    REQUIRE( !refused );
    REQUIRE( refused.error().size() == 1 );
    CHECK( refused.error()[0].path == "timeline.raise.thrust.eclipses" );
    CHECK(
        refused.error()[0].message ==
        "the engine off in the shadow needs the dynamics' shadow: 'j2' has no radiation pressure term with "
        "occulters" );
}

} // namespace lunorbit_unity_id
