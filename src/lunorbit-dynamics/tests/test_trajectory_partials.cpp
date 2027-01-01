// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// A trajectory's partials (lunorbit/dynamics/host/trajectory_flight.hpp, trajectory_variables.hpp; spec 0032
// section 6.5, increment 3.7): every end's and every meeting's rows by the trajectory's variables against central
// differences of the flight itself: a state's elements, epoch and mass, the laws' parameters, a fraction, the
// durations, the thruster's thrust and specific impulse, an arc until its event, a backward arc with a meeting, a drag
// on the falling mass; the values with partials the same bits as without; each dynamics' nodes in one batch (part (b));
// impulses (increment 4.2); a costates law's nodes on their spheres, forward and backward (increment 4.9); the engine
// off in the shadow beside a fraction's edges, forward and backward (spec 0041 test 9).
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

#include "lunorbit/dynamics/averaged.hpp"
#include "lunorbit/dynamics/costate_law.hpp"
#include "lunorbit/dynamics/host/model.hpp"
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
using Rows = Eigen::Matrix< double, 8, 1 >;
using Columns = Eigen::Matrix< double, 8, Eigen::Dynamic >;

constexpr double deg = std::numbers::pi / 180.0;
constexpr double hour = 3600.0;
constexpr double epoch_step = 1.0 / 64.0; // s, a whole number of the epochs' quanta

constexpr std::string_view earth = R"(schema_version: 1
kind: universe
name: earth
bodies:
  - name: Earth
    gm: 398600.4415 km^3/s^2
    radius: 6378.1363 km
    j2: 1.0826359e-3
spacecraft:
  - name: sat
    thrusters:
      - name: hall
        thrust: 1 N
        specific_impulse: 1500 s
dynamics:
  - name: j2
    center: Earth
    forces:
      - type: point_mass
        body: Earth
      - type: zonal_j2
        body: Earth
)";

[[nodiscard]] const dyn::UniverseDescription& universe()
{
    static const dyn::UniverseDescription u = []
    {
        auto r = dyn::read_universe( earth, "earth.yaml" );
        REQUIRE( r );
        auto resolved = dyn::resolve_universe( *r );
        REQUIRE( resolved );
        return *resolved;
    }();
    return u;
}

// The universe with a drag in a low orbit (the dynamics `drag`) and a thruster of 0.1 N, `big`.
[[nodiscard]] const dyn::UniverseDescription& drag_universe()
{
    static const dyn::UniverseDescription u = []
    {
        dyn::UniverseDescription d = universe();
        d.bodies[0].shape = dyn::ShapeDescription{ .equatorial_radius = 6378.137, .flattening = 0.0033528106647474805 };
        const std::string tables = LUNORBIT_IERS_TABLES_DIR;
        d.earth_orientation =
            dyn::EarthOrientationDescription{ .precession_nutation = { tables + "/tab5.2a.txt", tables + "/tab5.2b.txt",
                                                                       tables + "/tab5.2d.txt" },
                                              .eop = LUNORBIT_EOP_ZERO_2026_PATH };
        d.spacecraft[0].thrusters.push_back(
            dyn::UniverseThruster{
                .name = "big", .thrust = cfg::fixed( 1e-4 ), .specific_impulse = cfg::fixed( 300.0 ) } );
        const auto start = cfg::Scalar< Tdb >::read( "2026-01-01T00:00:00 TDB" );
        const auto end = cfg::Scalar< Tdb >::read( "2026-01-08T00:00:00 TDB" );
        REQUIRE( start );
        REQUIRE( end );
        d.dynamics.push_back(
            dyn::UniverseDynamics{
                .name = "drag",
                .center = { .name = "Earth" },
                .span = dyn::SpanDescription{ .start = start.value_or( Tdb{} ), .end = end.value_or( Tdb{} ) },
                .forces = { dyn::PointMass{ .body = "Earth" },
                            dyn::Drag{ .body = "Earth",
                                       .area = 10e-6,
                                       .cd = 2.2,
                                       .atmosphere = dyn::ExponentialAtmosphere{ .reference_height = 400.0,
                                                                                 .reference_density = 3.725e-3,
                                                                                 .scale_height = 58.515 } } } } );
        return d;
    }();
    return u;
}

// The universe with the Earth's shadow (spec 0041 2.6): the dynamics `shadow`, J2 and the Sun's radiation pressure on a
// negligible area with the Earth its occulter, DE432s's Sun.
[[nodiscard]] const dyn::UniverseDescription& shadow_universe()
{
    static const dyn::UniverseDescription u = []
    {
        const std::string text = std::format(
            R"(schema_version: 1
kind: universe
name: earth-shadow
ephemerides:
  - {}
bodies:
  - name: Earth
    gm: 398600.4415 km^3/s^2
    radius: 6378.1363 km
    j2: 1.0826359e-3
    shape:
      equatorial_radius: 6378.1363 km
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
        thrust: 1 N
        specific_impulse: 1500 s
dynamics:
  - name: shadow
    center: Earth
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
)",
            LUNORBIT_DE432S_PATH );
        auto r = dyn::read_universe( text, "earth-shadow.yaml" );
        REQUIRE( r );
        auto resolved = dyn::resolve_universe( *r );
        REQUIRE( resolved );
        return resolved.value_or( dyn::UniverseDescription{} );
    }();
    return u;
}

[[nodiscard]] Tdb epoch0()
{
    auto e = cfg::Scalar< Tdb >::read( "2030-03-01T00:00:00 TDB" );
    REQUIRE( e );
    return *e;
}

[[nodiscard]] Tdb moved( const Tdb& t, double seconds )
{
    const auto d = lunorbit::time_frames::Duration::nearest( seconds );
    REQUIRE( d );
    return t + *d;
}

// A value fixed, or free and moved by delta.
[[nodiscard]] cfg::Adjustable<> value( double v, const double* delta )
{
    return delta != nullptr ? cfg::free( v + *delta ) : cfg::fixed( v );
}

// The values a case moves, in its variables' order: each a pointer into delta, or none where fixed.
class Moves
{
public:
    explicit Moves( std::span< const double > delta )
        : delta_{ delta }
    {
    }

    [[nodiscard]] const double* next() { return &delta_[next_++]; }

private:
    std::span< const double > delta_;
    std::size_t next_{ 0 };
};

struct OrbitMoves
{
    const double* epoch{ nullptr };
    const double* mass{ nullptr };
    std::array< const double*, 6 > elements{};
};

[[nodiscard]] dyn::StateDescription state(
    const std::array< double, 6 >& el, double mass, const Tdb& t, const OrbitMoves& m )
{
    dyn::StateDescription s{ .epoch = { .value = m.epoch != nullptr ? moved( t, *m.epoch ) : t,
                                        .free = m.epoch != nullptr },
                             .mass = value( mass, m.mass ),
                             .orbit = dyn::KeplerianOrbit{ .center = { .name = "Earth" },
                                                           .frame = { .name = "icrf" },
                                                           .semi_major_axis = value( el[0], m.elements[0] ),
                                                           .eccentricity = value( el[1], m.elements[1] ),
                                                           .inclination = value( el[2], m.elements[2] ),
                                                           .node = value( el[3], m.elements[3] ),
                                                           .argument_of_perigee = value( el[4], m.elements[4] ),
                                                           .true_anomaly = value( el[5], m.elements[5] ) } };
    return s;
}

[[nodiscard]] dyn::TimelineEntry arc( std::string name, std::string_view dynamics = "j2" )
{
    return dyn::TimelineEntry{ .name = std::move( name ), .dynamics = { .name = std::string{ dynamics } } };
}

// An arc's end: a duration, fixed or free and moved by delta; the first apogee.
[[nodiscard]] dyn::EndCondition lasting( double seconds, const double* delta )
{
    return dyn::EndCondition{ .duration = value( seconds, delta ) };
}

[[nodiscard]] dyn::EndCondition at_apogee()
{
    return dyn::EndCondition{ .event = dyn::ArcEvent{ .event = dyn::ArcEventKind::Apogee, .occurrence = 1 } };
}

[[nodiscard]] dyn::TrajectoryDescription trajectory( std::vector< dyn::TimelineEntry > timeline )
{
    return dyn::TrajectoryDescription{ .name = "t",
                                       .spacecraft = { .name = "sat" },
                                       .timeline = std::move( timeline ) };
}

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit it
struct Case
{
    dyn::UniverseDescription universe;
    dyn::TrajectoryDescription trajectory;
    std::vector< dyn::ArcPlaces > places{}; // section 7.6: asked of the flight (increment 4.5)
};
// NOLINTEND(readability-redundant-member-init)

// A case with its free values moved by delta (in its variables' order).
using Build = std::function< Case( std::span< const double > ) >;

const dyn::Options tight{ .rtol = 1e-13, .atol = 1e-13 };

[[nodiscard]] dyn::TrajectoryFlight fly( const Case& c, bool partials )
{
    auto f =
        dyn::fly_trajectory( c.universe, c.trajectory, { .options = tight, .partials = partials, .places = c.places } );
    if ( !f )
    {
        for ( const lunorbit::Error& e : f.error() )
        {
            UNSCOPED_INFO( e.path << ": " << e.message );
        }
    }
    REQUIRE( f );
    return *f;
}

[[nodiscard]] Rows rows( const dyn::FlightEnd& e )
{
    Rows r;
    r << e.x, e.mass, ( e.epoch - epoch0() ).to_seconds();
    return r;
}

// Every arc's start and end, then every meeting's gaps, then every arc's places.
[[nodiscard]] std::vector< Rows > ends( const dyn::TrajectoryFlight& f )
{
    std::vector< Rows > out;
    for ( const dyn::FlownArc& a : f.arcs )
    {
        out.push_back( rows( a.start ) );
        out.push_back( rows( a.end ) );
    }
    for ( const dyn::MeetingGap& m : f.meetings )
    {
        Rows r;
        r << m.position, m.velocity, m.mass, m.epoch;
        out.push_back( r );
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

[[nodiscard]] std::vector< Columns > partials( const dyn::TrajectoryFlight& f, std::size_t n )
{
    std::vector< Columns > out;
    for ( const dyn::FlownArc& a : f.arcs )
    {
        out.push_back( dyn::dense( a.start_partials, n ) );
        out.push_back( dyn::dense( a.end_partials, n ) );
    }
    for ( const dyn::MeetingGap& m : f.meetings )
    {
        out.push_back( dyn::dense( m.partials, n ) );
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

// The flights' own noise in the weighed rows: rtol 1e-13 of 7000 km, and of 7.5 km/s times 1000 s.
constexpr double noise = 1e-9;

// The partials of every end by each variable against central differences with steps h: each column's error within
// 1e-6 of its largest partial plus the differences' noise, noise / h; the worst error over its allowance returned.
// Also: the variables' paths, and the values with partials the same bits as without.
double check_partials( const Build& build, std::span< const double > h, std::span< const std::string_view > paths )
{
    const std::size_t n = h.size();
    std::vector< double > delta( n, 0.0 );
    const Case nominal = build( delta );
    const dyn::TrajectoryFlight flight = fly( nominal, true );
    REQUIRE( flight.variables.size() == n );
    for ( std::size_t j = 0; j < n; ++j )
    {
        CHECK( flight.variables[j].path == paths[j] );
    }
    const dyn::TrajectoryFlight plain = fly( nominal, false );
    const std::vector< Rows > values = ends( flight );
    const std::vector< Rows > plain_values = ends( plain );
    REQUIRE( values.size() == plain_values.size() );
    for ( std::size_t e = 0; e < values.size(); ++e )
    {
        CHECK( values[e] == plain_values[e] );
    }
    if ( !nominal.places.empty() )
    {
        // The arcs' ends and the meetings the same bits without the places (they are flown apart).
        Case bare = nominal;
        bare.places.clear();
        const std::vector< Rows > without = ends( fly( bare, false ) );
        REQUIRE( without.size() < values.size() );
        for ( std::size_t e = 0; e < without.size(); ++e )
        {
            CHECK( without[e] == plain_values[e] );
        }
    }
    const std::vector< Columns > analytic = partials( flight, n );
    double worst = 0.0;
    for ( std::size_t j = 0; j < n; ++j )
    {
        delta[j] = h[j];
        const std::vector< Rows > plus = ends( fly( build( delta ), false ) );
        delta[j] = -h[j];
        const std::vector< Rows > minus = ends( fly( build( delta ), false ) );
        delta[j] = 0.0;
        double error = 0.0;
        double size = 0.0;
        for ( std::size_t e = 0; e < values.size(); ++e )
        {
            const Rows fd = ( plus[e] - minus[e] ) / ( 2.0 * h[j] );
            const Rows an = analytic[e].col( static_cast< Eigen::Index >( j ) );
            error = std::max( error, weighed( fd - an ) );
            size = std::max( size, weighed( an ) );
        }
        const double allowed = 1e-6 * size + noise / h[j];
        std::println(
            "  {:<50} {:.3e} of {:.3e}, {:.3f} of its allowance", paths[j], error / size, size, error / allowed );
        worst = std::max( worst, error / allowed );
    }
    return worst;
}

TEST_CASE(
    "A trajectory's partials: a state, a spherical law, a duration, the thruster, an arc until apogee, places along "
    "both (spec 0032 increments 3.7 and 4.5)",
    "[trajectory][flight][partials]" )
{
    const Build build = []( std::span< const double > delta )
    {
        Moves m{ delta };
        Case c{ .universe = universe(), .trajectory = {} };
        OrbitMoves om{ .epoch = m.next(), .mass = m.next(), .elements = {} };
        for ( auto& e : om.elements )
        {
            e = m.next();
        }
        const dyn::TimelineEntry start = dyn::control_point(
            "start", state( { 7000.0, 0.01, 53.0 * deg, 10.0 * deg, 20.0 * deg, 30.0 * deg }, 1000.0, epoch0(), om ) );
        dyn::TimelineEntry raise = arc( "raise" );
        const double* in_plane = m.next();
        const double* out_of_plane = m.next();
        raise.thrust = dyn::ArcThrust{ .thruster = { .name = "hall" },
                                       .law = dyn::SphericalLaw{ .frame = dyn::ThrustFrame::Rtn,
                                                                 .in_plane = value( 0.3, in_plane ),
                                                                 .out_of_plane = value( 0.1, out_of_plane ) } };
        raise.end = lasting( 3.0 * hour, m.next() );
        dyn::TimelineEntry coast = arc( "coast" );
        coast.end = at_apogee();
        dyn::UniverseThruster& hall = c.universe.spacecraft[0].thrusters[0];
        hall.thrust = value( 1e-3, m.next() );
        hall.specific_impulse = value( 1500.0, m.next() );
        c.trajectory = trajectory( { start, raise, coast } );
        c.places = { { .arc = "raise", .shares = { 0.3, 0.0, 0.75, 1.0 } }, { .arc = "coast", .shares = { 0.5 } } };
        return c;
    };
    const std::array< double, 13 > h{ epoch_step, 1e-2, 1e-2, 1e-6,       1e-5, 1e-5, 1e-5,
                                      1e-5,       1e-4, 1e-4, epoch_step, 1e-7, 0.15 };
    const std::array< std::string_view, 13 > paths{
        "timeline.start.epoch",
        "timeline.start.mass",
        "timeline.start.orbit.semi_major_axis",
        "timeline.start.orbit.eccentricity",
        "timeline.start.orbit.inclination",
        "timeline.start.orbit.node",
        "timeline.start.orbit.argument_of_perigee",
        "timeline.start.orbit.true_anomaly",
        "timeline.raise.thrust.law.in_plane",
        "timeline.raise.thrust.law.out_of_plane",
        "timeline.raise.end",
        "spacecraft.sat.thrusters.hall.thrust",
        "spacecraft.sat.thrusters.hall.specific_impulse",
    };
    CHECK( check_partials( build, h, paths ) < 1.0 );
}

TEST_CASE(
    "A trajectory's partials: a stereographic law in TNW and a free fraction, through the thrust's edges, places "
    "between them (spec 0032 increments 3.7 and 4.5)",
    "[trajectory][flight][partials]" )
{
    const Build build = []( std::span< const double > delta )
    {
        Moves m{ delta };
        Case c{ .universe = universe(), .trajectory = {} };
        OrbitMoves om{ .epoch = nullptr, .mass = m.next(), .elements = {} };
        om.elements[0] = m.next();
        om.elements[5] = m.next();
        const dyn::TimelineEntry start = dyn::control_point(
            "start",
            state( { 7000.0, 0.001, 53.0 * deg, 10.0 * deg, 20.0 * deg, -20.0 * deg }, 1000.0, epoch0(), om ) );
        dyn::TimelineEntry raise = arc( "raise" );
        const double* u = m.next();
        const double* w = m.next();
        const double* fraction = m.next();
        raise.thrust = dyn::ArcThrust{
            .thruster = { .name = "hall" },
            .law = dyn::StereographicLaw{ .frame = dyn::ThrustFrame::Tnw, .u = value( 0.2, u ), .w = value( -0.1, w ) },
            .fraction = value( 0.6, fraction ),
            .axes = cfg::Ref< dyn::UniverseAxes >{ .name = "icrf" }
        };
        raise.end = lasting( 2.5 * hour, m.next() );
        c.trajectory = trajectory( { start, raise } );
        c.places = { { .arc = "raise", .shares = { 0.1, 0.2, 0.4, 0.6, 0.8, 0.9 } } };
        return c;
    };
    const std::array< double, 7 > h{ 1e-2, 1e-2, 1e-5, 1e-4, 1e-4, 1e-5, epoch_step };
    const std::array< std::string_view, 7 > paths{
        "timeline.start.mass",         "timeline.start.orbit.semi_major_axis", "timeline.start.orbit.true_anomaly",
        "timeline.raise.thrust.law.u", "timeline.raise.thrust.law.w",          "timeline.raise.thrust.fraction",
        "timeline.raise.end",
    };
    CHECK( check_partials( build, h, paths ) < 1.0 );
}

TEST_CASE(
    "A trajectory's partials: a backward arc with a fraction, its meeting's gaps, places along both (spec 0032 "
    "increments 3.7 and 4.5)",
    "[trajectory][flight][partials]" )
{
    const Build build = []( std::span< const double > delta )
    {
        Moves m{ delta };
        Case c{ .universe = universe(), .trajectory = {} };
        OrbitMoves om{ .epoch = m.next(), .mass = nullptr, .elements = {} };
        om.elements[0] = m.next();
        om.elements[5] = m.next();
        const dyn::TimelineEntry start = dyn::control_point(
            "start", state( { 7000.0, 0.01, 53.0 * deg, 10.0 * deg, 20.0 * deg, 30.0 * deg }, 1000.0, epoch0(), om ) );
        dyn::TimelineEntry first = arc( "first" );
        first.thrust = dyn::ArcThrust{ .thruster = { .name = "hall" } };
        first.end = lasting( 2.0 * hour, m.next() );
        dyn::TimelineEntry second = arc( "second" );
        second.thrust = dyn::ArcThrust{ .thruster = { .name = "hall" },
                                        .fraction = cfg::fixed( 0.7 ),
                                        .axes = cfg::Ref< dyn::UniverseAxes >{ .name = "icrf" } };
        second.end = lasting( 1.5 * hour, m.next() );
        OrbitMoves end{ .epoch = m.next(), .mass = m.next(), .elements = {} };
        end.elements[0] = m.next();
        end.elements[5] = m.next();
        const dyn::TimelineEntry arrival = dyn::control_point(
            "arrival", state(
                           { 7040.0, 0.01, 53.0 * deg, 10.0 * deg, 20.0 * deg, 250.0 * deg }, 990.0,
                           moved( epoch0(), 3.5 * hour ), end ) );
        c.trajectory = trajectory( { start, first, dyn::match_point( "meet" ), second, arrival } );
        c.places = { { .arc = "second", .shares = { 0.25, 0.5, 0.75 } }, { .arc = "first", .shares = { 0.5 } } };
        return c;
    };
    const std::array< double, 9 > h{ epoch_step, 1e-2, 1e-5, epoch_step, epoch_step, epoch_step, 1e-2, 1e-2, 1e-5 };
    const std::array< std::string_view, 9 > paths{
        "timeline.start.epoch",
        "timeline.start.orbit.semi_major_axis",
        "timeline.start.orbit.true_anomaly",
        "timeline.first.end",
        "timeline.second.end",
        "timeline.arrival.epoch",
        "timeline.arrival.mass",
        "timeline.arrival.orbit.semi_major_axis",
        "timeline.arrival.orbit.true_anomaly",
    };
    CHECK( check_partials( build, h, paths ) < 1.0 );
}

// Spec 0041 test 9: a spherical law at 80 % of each revolution with the engine off in the shadow, three hours; its
// state's epoch, mass, a and anomaly, the law, the fraction and the duration free; places along it. On 2030-03-01 the
// Sun is about 32 deg from the plane: both edges, and pieces between them that watch both.
[[nodiscard]] dyn::TimelineEntry shadowed_raise( Moves& m )
{
    dyn::TimelineEntry raise = arc( "raise", "shadow" );
    const double* in_plane = m.next();
    const double* out_of_plane = m.next();
    const double* fraction = m.next();
    raise.thrust = dyn::ArcThrust{ .thruster = { .name = "hall" },
                                   .law = dyn::SphericalLaw{ .frame = dyn::ThrustFrame::Rtn,
                                                             .in_plane = value( 0.3, in_plane ),
                                                             .out_of_plane = value( 0.1, out_of_plane ) },
                                   .fraction = value( 0.8, fraction ),
                                   .axes = cfg::Ref< dyn::UniverseAxes >{ .name = "icrf" },
                                   .eclipses = dyn::ArcEclipses::Coast };
    raise.end = lasting( 3.0 * hour, m.next() );
    return raise;
}

[[nodiscard]] dyn::TimelineEntry shadowed_point( Moves& m, std::string name )
{
    OrbitMoves om{ .epoch = m.next(), .mass = m.next(), .elements = {} };
    om.elements[0] = m.next();
    om.elements[5] = m.next();
    return dyn::control_point(
        std::move( name ),
        state( { 7000.0, 0.001, 53.0 * deg, 30.0 * deg, 20.0 * deg, 30.0 * deg }, 1000.0, epoch0(), om ) );
}

TEST_CASE(
    "A trajectory's partials: the engine off in the shadow beside a fraction's edges, places along it (spec 0041 test "
    "9)",
    "[trajectory][flight][partials][shadow]" )
{
    const Build build = []( std::span< const double > delta )
    {
        Moves m{ delta };
        Case c{ .universe = shadow_universe(), .trajectory = {} };
        const dyn::TimelineEntry start = shadowed_point( m, "start" );
        c.trajectory = trajectory( { start, shadowed_raise( m ) } );
        c.places = { { .arc = "raise", .shares = { 0.2, 0.45, 0.7, 0.9 } } };
        return c;
    };
    const Case nominal = build( std::vector< double >( 8, 0.0 ) );
    const dyn::FlownArc flown = fly( nominal, false ).arcs[0];
    std::println(
        "41 test 9: {} switches, the engine on {:.4f} of the time", flown.switches, flown.on_time / ( 3.0 * hour ) );
    CHECK( flown.on_time < 0.7 * 3.0 * hour );
    const std::array< double, 8 > h{ epoch_step, 1e-2, 1e-2, 1e-5, 1e-4, 1e-4, 1e-5, epoch_step };
    const std::array< std::string_view, 8 > paths{
        "timeline.start.epoch",
        "timeline.start.mass",
        "timeline.start.orbit.semi_major_axis",
        "timeline.start.orbit.true_anomaly",
        "timeline.raise.thrust.law.in_plane",
        "timeline.raise.thrust.law.out_of_plane",
        "timeline.raise.thrust.fraction",
        "timeline.raise.end",
    };
    CHECK( check_partials( build, h, paths ) < 1.0 );
}

TEST_CASE(
    "A trajectory's partials: the engine off in the shadow flown backward, places along it (spec 0041 test 9)",
    "[trajectory][flight][partials][shadow]" )
{
    const Build build = []( std::span< const double > delta )
    {
        Moves m{ delta };
        Case c{ .universe = shadow_universe(), .trajectory = {} };
        const dyn::TimelineEntry raise = shadowed_raise( m );
        c.trajectory = trajectory( { raise, shadowed_point( m, "end" ) } );
        c.places = { { .arc = "raise", .shares = { 0.2, 0.45, 0.7, 0.9 } } };
        return c;
    };
    const std::array< double, 8 > h{ 1e-4, 1e-4, 1e-5, epoch_step, epoch_step, 1e-2, 1e-2, 1e-5 };
    const std::array< std::string_view, 8 > paths{
        "timeline.raise.thrust.law.in_plane",
        "timeline.raise.thrust.law.out_of_plane",
        "timeline.raise.thrust.fraction",
        "timeline.raise.end",
        "timeline.end.epoch",
        "timeline.end.mass",
        "timeline.end.orbit.semi_major_axis",
        "timeline.end.orbit.true_anomaly",
    };
    CHECK( check_partials( build, h, paths ) < 1.0 );
}

// A raise with a fraction for three hours, then a coast until apogee; the raise's duration `raise_time`.
[[nodiscard]] Case raise_and_coast( double raise_time, bool coast )
{
    Case c{ .universe = universe(), .trajectory = {} };
    dyn::TimelineEntry raise = arc( "raise" );
    raise.thrust = dyn::ArcThrust{ .thruster = { .name = "hall" },
                                   .law = dyn::SphericalLaw{ .frame = dyn::ThrustFrame::Rtn,
                                                             .in_plane = cfg::fixed( 0.3 ),
                                                             .out_of_plane = cfg::fixed( 0.1 ) },
                                   .fraction = cfg::fixed( 0.6 ),
                                   .axes = cfg::Ref< dyn::UniverseAxes >{ .name = "icrf" } };
    raise.end = lasting( raise_time, nullptr );
    c.trajectory = trajectory(
        { dyn::control_point(
              "start",
              state( { 7000.0, 0.01, 53.0 * deg, 10.0 * deg, 20.0 * deg, 30.0 * deg }, 1000.0, epoch0(), {} ) ),
          raise } );
    if ( coast )
    {
        dyn::TimelineEntry after = arc( "coast" );
        after.end = at_apogee();
        c.trajectory.timeline.push_back( after );
    }
    return c;
}

TEST_CASE(
    "A trajectory's places: each the flight to its epoch (spec 0032 increment 4.5)", "[trajectory][flight][places]" )
{
    // Places along a raise with a fraction (the engine's edges between them) and along a coast until apogee, at shares
    // of each arc's time: each the end of the raise flown for its share, the ends themselves at 0 and 1.
    constexpr double raise_time = 3.0 * hour;
    Case c = raise_and_coast( raise_time, true );
    const std::vector< double > shares{ 0.9, 0.0, 0.2, 0.5, 1.0, 0.5 };
    c.places = { { .arc = "raise", .shares = shares }, { .arc = "coast", .shares = { 0.5 } } };
    const dyn::TrajectoryFlight f = fly( c, false );
    const dyn::FlownArc& raise = f.arcs[0];
    REQUIRE( raise.places.size() == shares.size() );
    CHECK( rows( raise.places[1] ) == rows( raise.start ) );
    CHECK( rows( raise.places[4] ) == rows( raise.end ) );
    CHECK( raise.switches > 2 );
    double worst = 0.0;
    for ( std::size_t i = 0; i < shares.size(); ++i )
    {
        if ( shares[i] == 0.0 || shares[i] == 1.0 )
        {
            continue;
        }
        const dyn::TrajectoryFlight cut = fly( raise_and_coast( shares[i] * raise_time, false ), false );
        const Rows d = rows( raise.places[i] ) - rows( cut.arcs[0].end );
        INFO( std::format( "share {}: {}", shares[i], weighed( d ) ) );
        CHECK( d[7] == 0.0 );
        CHECK( std::abs( d[6] ) < 1e-12 );
        CHECK( weighed( d ) < 1e-8 );
        worst = std::max( worst, weighed( d ) );
    }
    CHECK( rows( raise.places[3] ) == rows( raise.places[5] ) );
    // The coast's place halfway to its apogee: its epoch half the event's time, its state the coast flown that long.
    const dyn::FlownArc& coast = f.arcs[1];
    REQUIRE( coast.places.size() == 1 );
    const double half = 0.5 * ( coast.end.epoch - coast.start.epoch ).to_seconds();
    CHECK( std::abs( ( coast.places[0].epoch - coast.start.epoch ).to_seconds() - half ) < 1e-5 );
    Case to_half = raise_and_coast( raise_time, true );
    to_half.trajectory.timeline[2].end = lasting( ( coast.places[0].epoch - coast.start.epoch ).to_seconds(), nullptr );
    const Rows d = rows( coast.places[0] ) - rows( fly( to_half, false ).arcs[1].end );
    CHECK( weighed( d ) < 1e-8 );
    worst = std::max( worst, weighed( d ) );
    std::println( "  places against flights to their epochs: {:.1e} (weighed: km, km/s x 1000 s, kg, s)", worst );

    // The places' errors, located.
    Case wrong = raise_and_coast( raise_time, true );
    wrong.places = { { .arc = "rase", .shares = { 0.5 } },
                     { .arc = "raise", .shares = { 1.5 } },
                     { .arc = "coast", .shares = { 0.5 } },
                     { .arc = "coast", .shares = { 0.2 } } };
    const auto failed =
        dyn::fly_trajectory( wrong.universe, wrong.trajectory, { .options = tight, .places = wrong.places } );
    REQUIRE_FALSE( failed );
    std::vector< std::string > errors;
    for ( const lunorbit::Error& e : failed.error() )
    {
        errors.push_back( std::format( "{}: {}", e.path, e.message ) );
    }
    CHECK(
        errors == std::vector< std::string >{ "places[0].arc: no arc named 'rase'",
                                              "places[1].shares[0]: a share of the arc's time is in [ 0, 1 ]",
                                              "places[3].arc: coast's places are asked twice" } );
}

TEST_CASE(
    "A trajectory's partials: a drag on the falling mass, the engine on and off (spec 0032 increment 3.7)",
    "[trajectory][flight][partials]" )
{
    const auto t0 = cfg::Scalar< Tdb >::read( "2026-01-02T00:00:00 TDB" );
    REQUIRE( t0 );
    const Tdb start = t0.value_or( Tdb{} );
    const Build build = [start]( std::span< const double > delta )
    {
        Moves m{ delta };
        Case c{ .universe = drag_universe(), .trajectory = {} };
        OrbitMoves om{ .epoch = nullptr, .mass = m.next(), .elements = {} };
        om.elements[0] = m.next();
        const dyn::TimelineEntry from = dyn::control_point(
            "start", state( { 6678.0, 0.001, 53.0 * deg, 10.0 * deg, 20.0 * deg, 30.0 * deg }, 100.0, start, om ) );
        dyn::TimelineEntry raise = arc( "raise", "drag" );
        raise.thrust = dyn::ArcThrust{ .thruster = { .name = "big" },
                                       .fraction = cfg::fixed( 0.7 ),
                                       .axes = cfg::Ref< dyn::UniverseAxes >{ .name = "icrf" } };
        raise.end = lasting( 3.0 * hour, m.next() );
        c.universe.spacecraft[0].thrusters[1].thrust = value( 1e-4, m.next() );
        c.trajectory = trajectory( { from, raise } );
        return c;
    };
    const std::array< double, 4 > h{ 1e-3, 1e-2, epoch_step, 1e-8 };
    const std::array< std::string_view, 4 > paths{
        "timeline.start.mass",
        "timeline.start.orbit.semi_major_axis",
        "timeline.raise.end",
        "spacecraft.sat.thrusters.big.thrust",
    };
    CHECK( check_partials( build, h, paths ) < 1.0 );
}

// Multiple shooting in J2: four legs from control points, each with its state's semi-major axis and its duration free
// (the variables in that order, the timeline's), two thrusting with a fraction.
[[nodiscard]] Case legs_case()
{
    std::vector< dyn::TimelineEntry > timeline;
    const std::vector< double > delta( 8, 0.0 );
    Moves m{ delta };
    for ( int k = 0; k < 4; ++k )
    {
        OrbitMoves om{ .epoch = nullptr, .mass = nullptr, .elements = {} };
        om.elements[0] = m.next();
        timeline.push_back(
            dyn::control_point(
                std::format( "at{}", k ),
                state(
                    { 7000.0 + 100.0 * k, 0.01, 53.0 * deg, 10.0 * deg, 20.0 * deg, 30.0 * k * deg }, 1000.0,
                    moved( epoch0(), 1.5 * hour * k ), om ) ) );
        dyn::TimelineEntry x = arc( std::format( "leg{}", k ) );
        x.end = lasting( 1.5 * hour, m.next() );
        if ( k % 2 == 1 )
        {
            x.thrust = dyn::ArcThrust{ .thruster = { .name = "hall" },
                                       .fraction = cfg::fixed( 0.7 ),
                                       .axes = cfg::Ref< dyn::UniverseAxes >{ .name = "icrf" } };
        }
        timeline.push_back( x );
    }
    return Case{ .universe = universe(), .trajectory = trajectory( timeline ) };
}

TEST_CASE(
    "A trajectory's partials: the same bits on one thread and on four (spec 0032 increment 3.7)",
    "[trajectory][flight][partials]" )
{
    const Case c = legs_case();
    const auto flown = [&]( std::size_t threads )
    {
        auto f =
            dyn::fly_trajectory( c.universe, c.trajectory, { .options = tight, .threads = threads, .partials = true } );
        REQUIRE( f );
        return *f;
    };
    const dyn::TrajectoryFlight one = flown( 1 );
    const dyn::TrajectoryFlight four = flown( 4 );
    REQUIRE( one.variables.size() == 8 );
    const std::vector< Columns > a = partials( one, 8 );
    const std::vector< Columns > b = partials( four, 8 );
    REQUIRE( a.size() == b.size() );
    REQUIRE( one.meetings.size() == 3 );
    for ( std::size_t e = 0; e < a.size(); ++e )
    {
        CHECK( a[e] == b[e] );
    }
    // Each meeting's gap moves with the leg before it (its state and its duration, columns 2 k and 2 k + 1) and the
    // state after it (2 k + 2) alone.
    for ( std::size_t k = 0; k < 3; ++k )
    {
        const Columns gap = dyn::dense( one.meetings[k].partials, 8 );
        for ( std::size_t j = 0; j < 8; ++j )
        {
            const bool near = j / 2 == k || j == 2 * k + 2;
            CHECK( ( gap.col( static_cast< Eigen::Index >( j ) ).norm() > 0.0 ) == near );
        }
    }
}

// The largest difference of two flights' partials over the largest partial, end by end.
[[nodiscard]] double partials_apart( const std::vector< Columns >& a, const std::vector< Columns >& b )
{
    REQUIRE( a.size() == b.size() );
    double worst = 0.0;
    for ( std::size_t e = 0; e < a.size(); ++e )
    {
        const double size = a[e].cwiseAbs().maxCoeff();
        if ( size > 0.0 )
        {
            worst = std::max( worst, ( a[e] - b[e] ).cwiseAbs().maxCoeff() / size );
        }
    }
    return worst;
}

TEST_CASE(
    "A trajectory's partials: each dynamics' nodes in one batch (spec 0032 increment 3.7 (b))",
    "[trajectory][flight][partials]" )
{
    // A raise in the drag's dynamics with a fraction, then a coast in J2 until apogee: two dynamics, two batches.
    const auto t0 = cfg::Scalar< Tdb >::read( "2026-01-02T00:00:00 TDB" );
    REQUIRE( t0 );
    dyn::TimelineEntry raise = arc( "raise", "drag" );
    raise.thrust = dyn::ArcThrust{ .thruster = { .name = "big" },
                                   .fraction = cfg::fixed( 0.7 ),
                                   .axes = cfg::Ref< dyn::UniverseAxes >{ .name = "icrf" } };
    raise.end = dyn::EndCondition{ .duration = cfg::free( 3.0 * hour ) };
    OrbitMoves om{ .epoch = nullptr, .mass = nullptr, .elements = {} };
    const double zero = 0.0;
    om.mass = &zero;
    om.elements[0] = &zero;
    const dyn::TimelineEntry start = dyn::control_point(
        "start",
        state( { 6678.0, 0.001, 53.0 * deg, 10.0 * deg, 20.0 * deg, 30.0 * deg }, 100.0, t0.value_or( Tdb{} ), om ) );
    dyn::TimelineEntry coast = arc( "coast" );
    coast.end = at_apogee();
    Case c{ .universe = drag_universe(), .trajectory = trajectory( { start, raise, coast } ) };
    c.universe.spacecraft[0].thrusters[1].thrust = cfg::free( 1e-4 );
    c.universe.dynamics[0].span = c.universe.dynamics[1].span; // the Earth's orientation needs a span

    std::size_t made = 0;
    const auto counted = [&]( std::size_t threads ) -> dyn::StateJacobianFactory
    {
        return [&made, threads]( const dyn::Model& model, std::span< const double > p )
        {
            ++made;
            return dyn::host_state_jacobians( threads )( model, p );
        };
    };
    const auto flown = [&]( const dyn::StateJacobianFactory& batch, std::size_t threads )
    {
        auto f = dyn::fly_trajectory(
            c.universe, c.trajectory, { .options = tight, .threads = threads, .partials = true, .batch = batch } );
        for ( const lunorbit::Error& e : f ? std::vector< lunorbit::Error >{} : f.error() )
        {
            UNSCOPED_INFO( e.path << ": " << e.message );
        }
        REQUIRE( f );
        return *f;
    };
    const dyn::TrajectoryFlight own = flown( {}, 1 );
    const dyn::TrajectoryFlight one = flown( counted( 1 ), 1 );
    CHECK( made == 2 ); // a batch a dynamics
    const dyn::TrajectoryFlight four = flown( counted( 4 ), 4 );
    const std::size_t n = own.variables.size();
    REQUIRE( n == 4 );
    const std::vector< Columns > a = partials( own, n );
    const std::vector< Columns > b = partials( one, n );
    const std::vector< Columns > d = partials( four, n );
    for ( std::size_t e = 0; e < b.size(); ++e )
    {
        CHECK( b[e] == d[e] );
    }
    // The drag's nodes at the reference mass with the correction, against each node at its own mass: the rounding.
    const double apart = partials_apart( a, b );
    std::println( "  the batch's partials {:.3e} of the largest from each arc's own", apart );
    CHECK( apart < 1e-12 );

    // Without terms that have a mass, the batch's Jacobians are each arc's own: the same bits.
    const Case legs = legs_case();
    const auto legs_flown = [&]( const dyn::StateJacobianFactory& batch )
    {
        auto f = dyn::fly_trajectory(
            legs.universe, legs.trajectory, { .options = tight, .partials = true, .batch = batch } );
        REQUIRE( f );
        return partials( *f, 8 );
    };
    const std::vector< Columns > x = legs_flown( {} );
    const std::vector< Columns > y = legs_flown( dyn::host_state_jacobians( 2 ) );
    for ( std::size_t e = 0; e < x.size(); ++e )
    {
        CHECK( x[e] == y[e] );
    }
}

TEST_CASE(
    "A trajectory's partials: impulses, by their delta_v, laws, drop and the thruster's specific impulse, then a "
    "meeting (spec 0032 increment 4.2)",
    "[trajectory][flight][partials][impulse]" )
{
    const Build build = []( std::span< const double > delta )
    {
        Moves m{ delta };
        Case c{ .universe = universe(), .trajectory = {} };
        OrbitMoves om{ .epoch = m.next(), .mass = m.next(), .elements = {} };
        om.elements[0] = m.next();
        om.elements[5] = m.next();
        const dyn::TimelineEntry start = dyn::control_point(
            "start", state( { 7000.0, 0.01, 53.0 * deg, 10.0 * deg, 20.0 * deg, 30.0 * deg }, 1000.0, epoch0(), om ) );
        dyn::TimelineEntry coast = arc( "coast" );
        coast.end = lasting( 1.0 * hour, nullptr );
        dyn::TimelineEntry burn{ .name = "burn", .type = dyn::EntryType::Impulse };
        burn.delta_v = value( 0.05, m.next() );
        const double* in_plane = m.next();
        const double* out_of_plane = m.next();
        burn.law = dyn::SphericalLaw{ .frame = dyn::ThrustFrame::Rtn,
                                      .in_plane = value( 0.3, in_plane ),
                                      .out_of_plane = value( 0.1, out_of_plane ) };
        burn.thruster = cfg::Ref< dyn::UniverseThruster >{ .name = "hall" };
        dyn::TimelineEntry drift = arc( "drift" );
        drift.end = lasting( 2.0 * hour, m.next() );
        dyn::TimelineEntry drop{ .name = "drop", .type = dyn::EntryType::Impulse };
        drop.delta_v = value( 0.02, m.next() );
        const double* u = m.next();
        const double* w = m.next();
        drop.law = dyn::StereographicLaw{ .frame = dyn::ThrustFrame::Tnw, .u = value( 0.2, u ), .w = value( -0.1, w ) };
        drop.mass_drop = value( 100.0, m.next() );
        // A control point at the end: the flight reaches it, a meeting.
        dyn::TimelineEntry last = arc( "last" );
        last.end = lasting( 0.5 * hour, nullptr );
        const dyn::TimelineEntry arrival = dyn::control_point(
            "arrival", state(
                           { 7100.0, 0.02, 53.0 * deg, 10.0 * deg, 20.0 * deg, 200.0 * deg }, 800.0,
                           moved( epoch0(), 3.5 * hour ), OrbitMoves{} ) );
        c.universe.spacecraft[0].thrusters[0].specific_impulse = value( 1500.0, m.next() );
        c.trajectory = trajectory( { start, coast, burn, drift, drop, last, arrival } );
        return c;
    };
    const std::array< double, 13 > h{ epoch_step, 1e-2, 1e-2, 1e-5, 1e-5, 1e-4, 1e-4,
                                      epoch_step, 1e-5, 1e-4, 1e-4, 1e-2, 0.15 };
    const std::array< std::string_view, 13 > paths{
        "timeline.start.epoch",
        "timeline.start.mass",
        "timeline.start.orbit.semi_major_axis",
        "timeline.start.orbit.true_anomaly",
        "timeline.burn.delta_v",
        "timeline.burn.law.in_plane",
        "timeline.burn.law.out_of_plane",
        "timeline.drift.end",
        "timeline.drop.delta_v",
        "timeline.drop.law.u",
        "timeline.drop.law.w",
        "timeline.drop.mass_drop",
        "spacecraft.sat.thrusters.hall.specific_impulse",
    };
    CHECK( check_partials( build, h, paths ) < 1.0 );
}

TEST_CASE(
    "A trajectory's partials: laws fixed in space, an arc's and an impulse's (spec 0032 revision 67)",
    "[trajectory][flight][partials]" )
{
    const Build build = []( std::span< const double > delta )
    {
        Moves m{ delta };
        Case c{ .universe = universe(), .trajectory = {} };
        OrbitMoves om{ .epoch = nullptr, .mass = m.next(), .elements = {} };
        om.elements[0] = m.next();
        const dyn::TimelineEntry start = dyn::control_point(
            "start", state( { 7000.0, 0.01, 53.0 * deg, 10.0 * deg, 20.0 * deg, 30.0 * deg }, 1000.0, epoch0(), om ) );
        dyn::TimelineEntry raise = arc( "raise" );
        const double* right_ascension = m.next();
        const double* declination = m.next();
        raise.thrust = dyn::ArcThrust{ .thruster = { .name = "hall" },
                                       .law = dyn::SphericalLaw{ .frame = dyn::ThrustFrame::Icrf,
                                                                 .in_plane = value( 2.3, right_ascension ),
                                                                 .out_of_plane = value( -0.6, declination ) } };
        raise.end = lasting( 1.0 * hour, m.next() );
        dyn::TimelineEntry burn{ .name = "burn", .type = dyn::EntryType::Impulse };
        burn.delta_v = value( 0.05, m.next() );
        const double* u = m.next();
        const double* w = m.next();
        burn.law =
            dyn::StereographicLaw{ .frame = dyn::ThrustFrame::Icrf, .u = value( 0.2, u ), .w = value( -0.1, w ) };
        burn.thruster = cfg::Ref< dyn::UniverseThruster >{ .name = "hall" };
        dyn::TimelineEntry drift = arc( "drift" );
        drift.end = lasting( 1.0 * hour, nullptr );
        c.trajectory = trajectory( { start, raise, burn, drift } );
        return c;
    };
    const std::array< double, 8 > h{ 1e-2, 1e-2, 1e-4, 1e-4, epoch_step, 1e-5, 1e-4, 1e-4 };
    const std::array< std::string_view, 8 > paths{
        "timeline.start.mass",
        "timeline.start.orbit.semi_major_axis",
        "timeline.raise.thrust.law.in_plane",
        "timeline.raise.thrust.law.out_of_plane",
        "timeline.raise.end",
        "timeline.burn.delta_v",
        "timeline.burn.law.u",
        "timeline.burn.law.w",
    };
    CHECK( check_partials( build, h, paths ) < 1.0 );
}

TEST_CASE(
    "A trajectory's partials: impulses flown backward, by their delta_v, laws, drop and the thruster's specific "
    "impulse, the control point after them, a meeting (spec 0032 increment 7.2)",
    "[trajectory][flight][partials][impulse]" )
{
    // A coast forward from `start` to the match; from `arrival` backward a coast, an impulse with a drop, a drift, an
    // impulse with the thruster (section 12.5: each law in the axes of the state before it).
    const Build build = []( std::span< const double > delta )
    {
        Moves m{ delta };
        Case c{ .universe = universe(), .trajectory = {} };
        const dyn::TimelineEntry start = dyn::control_point(
            "start",
            state( { 7000.0, 0.01, 53.0 * deg, 10.0 * deg, 20.0 * deg, 30.0 * deg }, 1000.0, epoch0(), OrbitMoves{} ) );
        dyn::TimelineEntry coast = arc( "coast" );
        coast.end = lasting( 2.0 * hour, m.next() );
        dyn::TimelineEntry burn{ .name = "burn", .type = dyn::EntryType::Impulse };
        burn.delta_v = value( 0.05, m.next() );
        const double* in_plane = m.next();
        const double* out_of_plane = m.next();
        burn.law = dyn::SphericalLaw{ .frame = dyn::ThrustFrame::Rtn,
                                      .in_plane = value( 0.3, in_plane ),
                                      .out_of_plane = value( 0.1, out_of_plane ) };
        burn.thruster = cfg::Ref< dyn::UniverseThruster >{ .name = "hall" };
        dyn::TimelineEntry drift = arc( "drift" );
        drift.end = lasting( 2.0 * hour, nullptr );
        dyn::TimelineEntry drop{ .name = "drop", .type = dyn::EntryType::Impulse };
        drop.delta_v = value( 0.02, m.next() );
        const double* u = m.next();
        const double* w = m.next();
        drop.law = dyn::StereographicLaw{ .frame = dyn::ThrustFrame::Tnw, .u = value( 0.2, u ), .w = value( -0.1, w ) };
        drop.mass_drop = value( 100.0, m.next() );
        dyn::TimelineEntry last = arc( "last" );
        last.end = lasting( 0.5 * hour, m.next() );
        OrbitMoves om{ .epoch = m.next(), .mass = m.next(), .elements = {} };
        om.elements[0] = m.next();
        om.elements[5] = m.next();
        const dyn::TimelineEntry arrival = dyn::control_point(
            "arrival", state(
                           { 7100.0, 0.02, 53.0 * deg, 10.0 * deg, 20.0 * deg, 200.0 * deg }, 800.0,
                           moved( epoch0(), 4.5 * hour ), om ) );
        c.universe.spacecraft[0].thrusters[0].specific_impulse = value( 1500.0, m.next() );
        c.trajectory = trajectory( { start, coast, dyn::match_point( "meet" ), burn, drift, drop, last, arrival } );
        return c;
    };
    const std::array< double, 14 > h{ epoch_step, 1e-5,       1e-4,       1e-4, 1e-5, 1e-4, 1e-4,
                                      1e-2,       epoch_step, epoch_step, 1e-2, 1e-2, 1e-5, 0.15 };
    const std::array< std::string_view, 14 > paths{
        "timeline.coast.end",
        "timeline.burn.delta_v",
        "timeline.burn.law.in_plane",
        "timeline.burn.law.out_of_plane",
        "timeline.drop.delta_v",
        "timeline.drop.law.u",
        "timeline.drop.law.w",
        "timeline.drop.mass_drop",
        "timeline.last.end",
        "timeline.arrival.epoch",
        "timeline.arrival.mass",
        "timeline.arrival.orbit.semi_major_axis",
        "timeline.arrival.orbit.true_anomaly",
        "spacecraft.sat.thrusters.hall.specific_impulse",
    };
    CHECK( check_partials( build, h, paths ) < 1.0 );
}

// A costates law's node (section 7.9): fixed, or free and moved by w on its sphere about lambda, as the solver moves
// it.
[[nodiscard]] dyn::CostateNode node( const dyn::Costates< double >& lambda, const std::array< const double*, 4 >& w )
{
    dyn::CostateNode n{ .value = lambda, .free = w[0] != nullptr };
    if ( !n.free )
    {
        return n;
    }
    const lunorbit::Vec< double, 4 > moved{ *w[0], *w[1], *w[2], *w[3] };
    if ( ( moved.array() == 0.0 ).all() )
    {
        return n;
    }
    const double size = lambda.norm();
    const dyn::Costates< double > unit = lambda / size;
    n.value = size * dyn::on_sphere( unit, dyn::costate_complement( unit ), moved );
    n.sphere = dyn::CostateSphere{ .centre = lambda, .w = moved };
    return n;
}

// A node's four moves, or none (fixed).
[[nodiscard]] std::array< const double*, 4 > four( Moves* m )
{
    std::array< const double*, 4 > out{};
    if ( m != nullptr )
    {
        for ( auto& w : out )
        {
            w = m->next();
        }
    }
    return out;
}

[[nodiscard]] dyn::Costates< double > costates( double lnp, double f, double g, double h, double k )
{
    dyn::Costates< double > out;
    out << lnp, f, g, h, k;
    return out;
}

// The paths of a node's four unknowns.
void node_paths( std::vector< std::string >& paths, std::string_view arc, std::size_t i )
{
    for ( std::size_t k = 0; k < 4; ++k )
    {
        paths.push_back( std::format( "timeline.{}.thrust.law.nodes[{}][{}]", arc, i, k ) );
    }
}

TEST_CASE(
    "A trajectory's partials: a costates law's free nodes, its duration, the start's epoch through the fraction's "
    "edges, places at and between the nodes (spec 0032 increment 4.9)",
    "[trajectory][flight][partials][costates]" )
{
    const Build build = []( std::span< const double > delta )
    {
        Moves m{ delta };
        Case c{ .universe = universe(), .trajectory = {} };
        OrbitMoves om{ .epoch = m.next(), .mass = m.next(), .elements = {} };
        om.elements[0] = m.next();
        om.elements[5] = m.next();
        const dyn::TimelineEntry start = dyn::control_point(
            "start", state( { 7000.0, 0.01, 53.0 * deg, 10.0 * deg, 20.0 * deg, 30.0 * deg }, 1000.0, epoch0(), om ) );
        dyn::TimelineEntry raise = arc( "raise" );
        dyn::CostatesLaw law{ .axes = { .name = "icrf" }, .nodes = {} };
        law.nodes.push_back( node( costates( 1.0, 0.0, 0.0, 0.2, 0.0 ), four( nullptr ) ) );
        law.nodes.push_back( node( costates( 1.0, -0.1, 0.05, 0.2, 0.0 ), four( &m ) ) );
        law.nodes.push_back( node( costates( 1.0, 0.02, 0.0, 0.1, 0.1 ), four( &m ) ) );
        raise.thrust = dyn::ArcThrust{ .thruster = { .name = "hall" },
                                       .law = law,
                                       .fraction = value( 0.7, m.next() ),
                                       .axes = cfg::Ref< dyn::UniverseAxes >{ .name = "icrf" } };
        raise.end = lasting( 3.0 * hour, m.next() );
        c.trajectory = trajectory( { start, raise } );
        c.places = { { .arc = "raise", .shares = { 0.2, 0.5, 0.8 } } };
        return c;
    };
    std::vector< std::string > paths{ "timeline.start.epoch", "timeline.start.mass",
                                      "timeline.start.orbit.semi_major_axis", "timeline.start.orbit.true_anomaly" };
    node_paths( paths, "raise", 1 );
    node_paths( paths, "raise", 2 );
    for ( const std::string_view p : { "timeline.raise.thrust.fraction", "timeline.raise.end" } )
    {
        paths.emplace_back( p );
    }
    // The start's four, the two nodes' eight, the fraction and the end (one list: GCC 16 at -O3 misreads inserts).
    const std::vector< double > h{ epoch_step, 1e-2, 1e-2, 1e-5, 1e-4, 1e-4, 1e-4,
                                   1e-4,       1e-4, 1e-4, 1e-4, 1e-4, 1e-5, epoch_step };
    const std::vector< std::string_view > names( paths.begin(), paths.end() );
    CHECK( check_partials( build, h, names ) < 1.0 );
}

TEST_CASE(
    "A trajectory's partials: a costates law flown backward from its end, its first and last nodes free, its meeting's "
    "gaps, places along it (spec 0032 increment 4.9)",
    "[trajectory][flight][partials][costates]" )
{
    const Build build = []( std::span< const double > delta )
    {
        Moves m{ delta };
        Case c{ .universe = universe(), .trajectory = {} };
        const dyn::TimelineEntry start = dyn::control_point(
            "start", state( { 7000.0, 0.01, 53.0 * deg, 10.0 * deg, 20.0 * deg, 30.0 * deg }, 1000.0, epoch0(), {} ) );
        dyn::TimelineEntry first = arc( "first" );
        first.end = lasting( 1.0 * hour, nullptr );
        dyn::TimelineEntry second = arc( "second" );
        dyn::CostatesLaw law{ .axes = { .name = "icrf" }, .nodes = {} };
        law.nodes.push_back( node( costates( 1.0, 0.0, 0.0, 0.2, 0.0 ), four( &m ) ) );
        law.nodes.push_back( node( costates( 1.0, -0.1, 0.05, 0.2, 0.0 ), four( nullptr ) ) );
        law.nodes.push_back( node( costates( 1.0, 0.02, 0.0, 0.1, 0.1 ), four( &m ) ) );
        second.thrust = dyn::ArcThrust{ .thruster = { .name = "hall" },
                                        .law = law,
                                        .fraction = cfg::fixed( 0.8 ),
                                        .axes = cfg::Ref< dyn::UniverseAxes >{ .name = "icrf" } };
        second.end = lasting( 2.0 * hour, m.next() );
        OrbitMoves end{ .epoch = m.next(), .mass = m.next(), .elements = {} };
        end.elements[0] = m.next();
        const dyn::TimelineEntry arrival = dyn::control_point(
            "arrival", state(
                           { 7030.0, 0.01, 53.0 * deg, 10.0 * deg, 20.0 * deg, 120.0 * deg }, 995.0,
                           moved( epoch0(), 3.0 * hour ), end ) );
        c.trajectory = trajectory( { start, first, dyn::match_point( "meet" ), second, arrival } );
        c.places = { { .arc = "second", .shares = { 0.25, 0.5, 0.75 } } };
        return c;
    };
    std::vector< std::string > paths;
    node_paths( paths, "second", 0 );
    node_paths( paths, "second", 2 );
    for ( const std::string_view p : { "timeline.second.end", "timeline.arrival.epoch", "timeline.arrival.mass",
                                       "timeline.arrival.orbit.semi_major_axis" } )
    {
        paths.emplace_back( p );
    }
    std::vector< double > h( 8, 1e-4 );
    h.insert( h.end(), { epoch_step, epoch_step, 1e-2, 1e-2 } );
    const std::vector< std::string_view > names( paths.begin(), paths.end() );
    CHECK( check_partials( build, h, names ) < 1.0 );
}

// An arc's end at an epoch, fixed or free and moved by delta (spec 0032 section 12.1).
[[nodiscard]] dyn::EndCondition until_epoch( const Tdb& t, const double* delta )
{
    return dyn::EndCondition{ .epoch = cfg::Adjustable< Tdb >{ .value = delta != nullptr ? moved( t, *delta ) : t,
                                                               .free = delta != nullptr } };
}

TEST_CASE(
    "A trajectory's partials: arcs until an epoch, forward and backward, and a meeting between (spec 0032 section "
    "12.1)",
    "[trajectory][flight][partials]" )
{
    // A raise forward from a free start until a free epoch two hours later; a coast backward from a free arrival four
    // hours after the start until a free epoch half an hour after the raise's; a match between them (its epoch's gap
    // half an hour).
    const Build build = []( std::span< const double > delta )
    {
        Moves m{ delta };
        Case c{ .universe = universe(), .trajectory = {} };
        OrbitMoves om{ .epoch = m.next(), .mass = nullptr, .elements = {} };
        om.elements[0] = m.next();
        const dyn::TimelineEntry start = dyn::control_point(
            "start", state( { 7000.0, 0.01, 53.0 * deg, 10.0 * deg, 20.0 * deg, 30.0 * deg }, 1000.0, epoch0(), om ) );
        dyn::TimelineEntry raise = arc( "raise" );
        raise.thrust = dyn::ArcThrust{ .thruster = { .name = "hall" } };
        raise.end = until_epoch( moved( epoch0(), 2.0 * hour ), m.next() );
        dyn::TimelineEntry coast = arc( "coast" );
        coast.end = until_epoch( moved( epoch0(), 2.5 * hour ), m.next() );
        OrbitMoves end{ .epoch = m.next(), .mass = nullptr, .elements = {} };
        end.elements[5] = m.next();
        const dyn::TimelineEntry arrival = dyn::control_point(
            "arrival", state(
                           { 7030.0, 0.01, 53.0 * deg, 10.0 * deg, 20.0 * deg, 200.0 * deg }, 995.0,
                           moved( epoch0(), 4.0 * hour ), end ) );
        c.trajectory = trajectory( { start, raise, dyn::match_point( "meet" ), coast, arrival } );
        return c;
    };
    const std::array< double, 6 > h{ epoch_step, 1e-2, epoch_step, epoch_step, epoch_step, 1e-5 };
    const std::array< std::string_view, 6 > paths{
        "timeline.start.epoch",   "timeline.start.orbit.semi_major_axis", "timeline.raise.end", "timeline.coast.end",
        "timeline.arrival.epoch", "timeline.arrival.orbit.true_anomaly",
    };
    CHECK( check_partials( build, h, paths ) < 1.0 );

    // Each arc stops at its epoch, in time order; the raise until its epoch flies the bits of the raise for the
    // duration between.
    const std::vector< double > none( 6, 0.0 );
    const Case nominal = build( none );
    const dyn::TrajectoryFlight f = fly( nominal, false );
    REQUIRE( f.arcs.size() == 2 );
    CHECK( f.arcs[0].direction == dyn::ArcDirection::Forward );
    CHECK( f.arcs[0].end.epoch == moved( epoch0(), 2.0 * hour ) );
    CHECK( f.arcs[1].direction == dyn::ArcDirection::Backward );
    CHECK( f.arcs[1].start.epoch == moved( epoch0(), 2.5 * hour ) );
    CHECK( f.arcs[1].end.epoch == moved( epoch0(), 4.0 * hour ) );
    REQUIRE( f.meetings.size() == 1 );
    CHECK( f.meetings[0].epoch == 0.5 * hour ); // the later side's less the earlier's
    Case by_duration = nominal;
    by_duration.trajectory.timeline[1].end = lasting( 2.0 * hour, nullptr );
    CHECK( fly( by_duration, false ).arcs[0].end.x == f.arcs[0].end.x );

    // An epoch on the wrong side of the arc's origin: the flight's error at the arc's end.
    Case wrong = nominal;
    wrong.trajectory.timeline[3].end = until_epoch( moved( epoch0(), 5.0 * hour ), nullptr );
    const auto refused = dyn::fly_trajectory( wrong.universe, wrong.trajectory, { .options = tight } );
    REQUIRE_FALSE( refused );
    CHECK( refused.error()[0].path == "timeline.coast.end" );
}

} // namespace
} // namespace lunorbit_unity_id
