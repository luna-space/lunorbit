// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// The axes of orbital elements (lunorbit/dynamics/orbit_axes.hpp, the universe's `axes`, the trajectory's `frame`,
// `thrust.axes` and a node event's axes; spec 0032 increments 4.1 and 6.1): the Earth's equator fixed and of date, a
// state, a node event and a fraction's arcs in it, the state's epoch partial with the axes' rate, ITRF (the Earth's
// body-fixed axes), the Earth by the IAU model and the axes from kept models (spec 0040), and the errors.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <format>
#include <memory>
#include <numbers>
#include <print>
#include <span>
#include <string>
#include <string_view>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/host/arcs.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/trajectory_config.hpp"
#include "lunorbit/dynamics/host/trajectory_description.hpp"
#include "lunorbit/dynamics/host/trajectory_flight.hpp"
#include "lunorbit/dynamics/host/universe.hpp"
#include "lunorbit/dynamics/host/universe_config.hpp"
#include "lunorbit/dynamics/orbit_axes.hpp"
#include "lunorbit/host/config/codec.hpp"
#include "lunorbit/host/config/scalars.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/axes.hpp"
#include "lunorbit/time_frames/earth_orientation.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/config.hpp"
#include "lunorbit/time_frames/host/text_kernel.hpp"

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

// A universe with the Earth's orientation (the IERS tables, a 2026 EOP of zeros), a J2 dynamics over a week of 2026,
// and three named axes: the equator fixed at 2026-01-02 and of date, and ITRF.
[[nodiscard]] std::string universe_text( std::string_view axes_entries )
{
    return std::format(
        R"(schema_version: 1
kind: universe
name: earth
earth_orientation:
  precession_nutation:
    - {0}/tab5.2a.txt
    - {0}/tab5.2b.txt
    - {0}/tab5.2d.txt
  eop: {1}
bodies:
  - name: Earth
    gm: 398600.4415 km^3/s^2
    radius: 6378.1363 km
    j2: 1.0826359e-3
  - name: Moon
    gm: 4902.8 km^3/s^2
spacecraft:
  - name: sat
    thrusters:
      - name: hall
        thrust: 1 N
        specific_impulse: 1500 s
dynamics:
  - name: j2
    center: Earth
    span:
      start: 2026-01-01T00:00:00 TDB
      end: 2026-01-08T00:00:00 TDB
    forces:
      - type: point_mass
        body: Earth
      - type: zonal_j2
        body: Earth
{2})",
        LUNORBIT_IERS_TABLES_DIR, LUNORBIT_EOP_ZERO_2026_PATH, axes_entries );
}

constexpr std::string_view two_axes = R"(axes:
  - name: geo
    type: equator
    body: Earth
    epoch: 2026-01-02T00:00:00 TDB
  - name: date
    type: equator
    body: Earth
  - name: itrf
    type: body_fixed
    body: Earth
)";

[[nodiscard]] const dyn::UniverseDescription& universe()
{
    static const dyn::UniverseDescription u = []
    {
        auto r = dyn::read_universe( universe_text( two_axes ), "earth.yaml" );
        REQUIRE( r );
        auto resolved = dyn::resolve_universe( *r );
        REQUIRE( resolved );
        return *resolved;
    }();
    return u;
}

// The J2 dynamics' model, whose Earth orientation table the axes read.
[[nodiscard]] const dyn::Model& model()
{
    static const dyn::Model m = []
    {
        auto d = dyn::model_description( universe(), "j2" );
        REQUIRE( d );
        auto built = dyn::build( std::move( *d ) );
        REQUIRE( built );
        return std::move( *built );
    }();
    return m;
}

[[nodiscard]] Tdb epoch( std::string_view text )
{
    auto e = cfg::Scalar< Tdb >::read( text );
    REQUIRE( e );
    return *e;
}

[[nodiscard]] Tdb moved( const Tdb& t, double seconds )
{
    const auto d = lunorbit::time_frames::Duration::nearest( seconds );
    REQUIRE( d );
    return t + *d;
}

[[nodiscard]] dyn::OrbitAxesView view( bool fixed )
{
    return dyn::OrbitAxesView{ .source = dyn::PoleSource::Earth,
                               .earth = model().earth_orientation(),
                               .fixed = fixed,
                               .epoch = epoch( "2026-01-02T00:00:00 TDB" ) };
}

[[nodiscard]] Vec3d pole( const dyn::OrbitAxesView& a, const Tdb& t )
{
    const auto p = dyn::axes_pole( a, t, 0.0 );
    REQUIRE( p );
    return *p;
}

[[nodiscard]] Mat3d rows( const dyn::OrbitAxesView& a, const Tdb& t )
{
    const auto q = dyn::axes_rows( a, t, 0.0 );
    REQUIRE( q );
    return *q;
}

// The pole's rate from a dual offset.
[[nodiscard]] Vec3d pole_rate( const dyn::OrbitAxesView& a, const Tdb& t )
{
    using D = lunorbit::math::Dual< double, lunorbit::math::Static< 1 > >;
    const auto p = dyn::axes_pole( a, t, D::variable( 0.0, 0 ) );
    REQUIRE( p );
    return Vec3d{ ( *p )[0].d[0], ( *p )[1].d[0], ( *p )[2].d[0] };
}

TEST_CASE( "Axes: the Earth's equator, fixed and of date (spec 0032 increment 4.1)", "[trajectory][axes]" )
{
    const Tdb t = epoch( "2026-01-04T00:00:00 TDB" );
    const dyn::OrbitAxesView date = view( false );
    const dyn::OrbitAxesView geo = view( true );

    // The pole 0.145 deg from ICRF's z in 2026 (the precession since J2000.0), the axes orthonormal, x in the plane of
    // ICRF's x and the pole.
    const Vec3d p = pole( date, t );
    const double tilt = std::acos( p[2] ) / deg;
    INFO( std::format( "the pole {:.6f} deg from ICRF's z", tilt ) );
    CHECK( tilt > 0.14 );
    CHECK( tilt < 0.15 );
    const Mat3d q = rows( date, t );
    CHECK( ( q * q.transpose() - Mat3d::Identity() ).cwiseAbs().maxCoeff() < 1e-15 );
    CHECK( Vec3d{ q.row( 2 ).transpose() } == p );
    CHECK( std::abs( q.row( 0 ).dot( Vec3d::UnitX().cross( p ) ) ) < 1e-16 );
    CHECK( q( 0, 0 ) > 0.0 );

    // Fixed axes are the same at every epoch, their rate zero; of date the rate is the pole's motion.
    CHECK( pole( geo, t ) == pole( geo, moved( t, 3.0 * 86400.0 ) ) );
    CHECK( pole( geo, t ) == pole( date, epoch( "2026-01-02T00:00:00 TDB" ) ) );
    CHECK( pole_rate( geo, t ) == Vec3d::Zero() );
    const Vec3d rate = pole_rate( date, t );
    const Vec3d differences = ( pole( date, moved( t, 600.0 ) ) - pole( date, moved( t, -600.0 ) ) ) / 1200.0;
    INFO(
        std::format(
            "the pole's rate {:.3e} rad/s, against the differences {:.3e}", rate.norm(), differences.norm() ) );
    CHECK( rate.norm() > 1e-13 );
    CHECK( rate.norm() < 1e-10 );
    CHECK( ( rate - differences ).norm() < 1e-4 * rate.norm() );

    // ICRF's axes: the identity, and the score of the nodes (spec 0030 (4)) the same bits as node_score's.
    CHECK( rows( dyn::OrbitAxesView{}, t ) == Mat3d::Identity() );
    for ( const double u : { 0.0, 0.4, 1.3, 2.9, -2.2 } )
    {
        const Vec6d x = dyn::keplerian_state( 7000.0, 0.02, 53.0 * deg, 0.3, 0.5, u - 0.5, gm );
        CHECK( dyn::pole_node_score( x, Vec3d{ Vec3d::UnitZ() } ) == dyn::node_score( x ) );
        // In the equator's axes: the state's elements written there, turned into ICRF, score cos^2 u about the pole.
        const Vec6d local = dyn::keplerian_state( 7000.0, 0.02, 1.0 * deg, 0.3, 0.5, u - 0.5, gm );
        Vec6d icrf;
        icrf << q.transpose() * Vec3d{ local.head< 3 >() }, q.transpose() * Vec3d{ local.tail< 3 >() };
        CHECK( std::abs( dyn::pole_node_score( icrf, p ) - std::cos( u ) * std::cos( u ) ) < 1e-14 );
    }
}

// The elements of x about the pole of axes q (rows in ICRF): inclination and node.
struct PlaneAngles
{
    double inclination{ 0.0 };
    double node{ 0.0 };
};

[[nodiscard]] PlaneAngles plane_angles( const Vec6d& x, const Mat3d& q )
{
    const Vec3d h = Vec3d{ x.head< 3 >() }.cross( Vec3d{ x.tail< 3 >() } );
    const Vec3d local = q * h;
    return PlaneAngles{ .inclination = std::atan2( std::hypot( local[0], local[1] ), local[2] ),
                        .node = std::atan2( local[0], -local[1] ) };
}

constexpr std::string_view raise_text = R"(schema_version: 2
kind: trajectory
name: raise
spacecraft: sat
timeline:
  - name: injection
    type: control
    epoch: 2026-01-03T00:00:00 TDB
    mass: 1000 kg
    orbit:
      type: keplerian
      center: Earth
      frame: date
      semi_major_axis: 7000 km
      eccentricity: 0.01
      inclination: 0.5 deg
      node: 40 deg
      argument_of_perigee: 10 deg
      true_anomaly: 20 deg
  - name: raise
    dynamics: j2
    thrust:
      thruster: hall
      law: along_track
      fraction: 70 %
      axes: date
    end: 6 h
  - name: coast
    dynamics: j2
    end: ascending_node(geo)
)";

[[nodiscard]] dyn::TrajectoryDescription trajectory( std::string_view text )
{
    auto t = dyn::read_trajectory( text, universe(), "t.yaml" );
    if ( !t )
    {
        for ( const lunorbit::Error& e : t.error() )
        {
            UNSCOPED_INFO( e.source << ": " << e.path << ": " << e.message );
        }
    }
    REQUIRE( t );
    return *t;
}

TEST_CASE(
    "Axes: a state, a fraction's arcs and a node event in the Earth's equator (spec 0032 increment 4.1)",
    "[trajectory][axes][flight]" )
{
    const dyn::TrajectoryDescription t = trajectory( raise_text );
    const std::string written = dyn::write_trajectory( t );
    CHECK( written.contains( "      axes: date\n" ) );
    CHECK( written.contains( "    end: ascending_node(geo)\n" ) );
    const auto back = dyn::read_trajectory( written, universe() );
    REQUIRE( back );
    CHECK( cfg::same( *back, t ) );

    const dyn::Options tight{ .rtol = 1e-12, .atol = 1e-12 };
    const auto f = dyn::fly_trajectory( universe(), t, { .options = tight, .keep_solutions = true } );
    REQUIRE( f );
    const dyn::FlownArc& raise = f->arcs[0];
    const dyn::FlownArc& coast = f->arcs[1];

    // The state's elements are the equator's of date at its epoch: 0.5 deg there, not in ICRF's axes.
    const Tdb t0 = epoch( "2026-01-03T00:00:00 TDB" );
    const PlaneAngles own = plane_angles( raise.start.x, rows( view( false ), t0 ) );
    const PlaneAngles icrf = plane_angles( raise.start.x, Mat3d::Identity() );
    CHECK( std::abs( own.inclination - 0.5 * deg ) < 1e-14 );
    CHECK( std::abs( own.node - 40.0 * deg ) < 1e-12 );
    INFO( std::format( "in ICRF's axes: i {:.4f} deg, node {:.4f} deg", icrf.inclination / deg, icrf.node / deg ) );
    CHECK( std::abs( icrf.inclination - 0.5 * deg ) > 0.05 * deg );

    // The fraction's arcs: at each edge the score about the pole of date at the edge's epoch is the threshold.
    const double half = std::numbers::pi * 0.7 / 2.0;
    const double threshold = std::cos( half ) * std::cos( half );
    REQUIRE( raise.switches > 4 );
    REQUIRE( raise.solution.size() == raise.switches + 1 );
    for ( std::size_t k = 0; k + 1 < raise.solution.size(); ++k )
    {
        const auto& piece = raise.solution[k];
        const Vec6d x = piece.end.x;
        CHECK( std::abs( dyn::pole_node_score( x, pole( view( false ), piece.end.t ) ) - threshold ) < 1e-9 );
    }
    CHECK( std::abs( raise.on_time / ( 6.0 * 3600.0 ) - 0.7 ) < 0.05 );

    // The node event of the fixed axes: the height above their equator zero, rising.
    const Vec3d p = pole( view( true ), coast.end.epoch );
    CHECK( std::abs( p.dot( Vec3d{ coast.end.x.head< 3 >() } ) ) < 1e-7 );
    CHECK( p.dot( Vec3d{ coast.end.x.tail< 3 >() } ) > 0.0 );
    CHECK( std::abs( coast.end.x[2] ) > 1.0 ); // not ICRF's node: 0.5 deg of inclination against a 0.145 deg tilt
}

// The angle between two directions.
[[nodiscard]] double angle( const Vec3d& a, const Vec3d& b )
{
    return std::atan2( a.cross( b ).norm(), a.dot( b ) );
}

TEST_CASE(
    "Axes: the equator's pole is the CIP, without the polar motion (spec 0032 revision 27)", "[trajectory][axes]" )
{
    // The real EOP of 2026 (the other cases read a file without polar motion).
    namespace tf = lunorbit::time_frames;
    dyn::UniverseDescription u = universe();
    REQUIRE( u.earth_orientation );
    dyn::EarthOrientationDescription orientation = u.earth_orientation.value_or( dyn::EarthOrientationDescription{} );
    orientation.eop = LUNORBIT_EOP_2026_PATH;
    u.earth_orientation = orientation;
    auto d = dyn::model_description( u, "j2" );
    REQUIRE( d );
    const auto m = dyn::build( std::move( *d ) );
    REQUIRE( m );
    const tf::EarthOrientationTable table = m->earth_orientation();
    const dyn::OrbitAxesView date{ .source = dyn::PoleSource::Earth, .earth = table };
    const auto itrf_z = [&]( const Tdb& at )
    {
        const auto r = tf::icrf_from_itrf( table, at, 0.0 );
        REQUIRE( r );
        return Vec3d{ r->col( 2 ) };
    };
    const Tdb t = epoch( "2026-01-04T00:00:00 TDB" );
    const auto v = tf::earth_orientation_values( table, t, 0.0 );
    REQUIRE( v );
    const double polar_motion = std::hypot( v->xp, v->yp );
    INFO( std::format( "the polar motion {:.3e} rad", polar_motion ) );
    CHECK( polar_motion > 1e-6 );

    // ITRF's z is off the CIP by the polar motion and circles it once a day; the CIP moves by precession and nutation.
    CHECK( std::abs( angle( pole( date, t ), itrf_z( t ) ) - polar_motion ) < 1e-3 * polar_motion );
    const double cip_hour = angle( pole( date, t ), pole( date, moved( t, 3600.0 ) ) );
    const double itrf_hour = angle( itrf_z( t ), itrf_z( moved( t, 3600.0 ) ) );
    INFO( std::format( "in an hour the CIP moves {:.3e} rad, ITRF's z {:.3e}", cip_hour, itrf_hour ) );
    CHECK( cip_hour < 5e-8 );
    CHECK( itrf_hour > 2e-7 );
    CHECK( pole_rate( date, t ).norm() < 2e-11 );

    // The CIP is Q's third column: X and Y the table's.
    CHECK( pole( date, t )[0] == v->x );
    CHECK( pole( date, t )[1] == v->y );
}

TEST_CASE( "Axes: a state's epoch partial carries the axes' rate (spec 0032 increment 4.1)", "[trajectory][axes]" )
{
    // A single arc of no length from a state of date whose epoch is free: the start's rows are the state's.
    const auto at = [&]( double seconds )
    {
        dyn::TrajectoryDescription t = trajectory( raise_text );
        t.timeline.resize( 2 );
        t.timeline[1].thrust.reset();
        t.timeline[1].end = dyn::EndCondition{ .duration = cfg::fixed( 0.0 ) };
        dyn::TimelineEntry& s = t.timeline[0];
        const Tdb t0 = s.epoch.value_or( cfg::Adjustable< Tdb >{} ).value;
        s.epoch = cfg::Adjustable< Tdb >{ .value = moved( t0, seconds ), .free = true };
        const auto f = dyn::fly_trajectory( universe(), t, { .partials = true } );
        REQUIRE( f );
        return f->arcs[0];
    };
    const dyn::FlownArc nominal = at( 0.0 );
    const auto columns = dyn::dense( nominal.start_partials, 1 );
    const Eigen::Matrix< double, 6, 1 > analytic = columns.col( 0 ).head< 6 >();
    const Vec6d differences = ( at( 3600.0 ).start.x - at( -3600.0 ).start.x ) / 7200.0;
    INFO(
        std::format(
            "the state's rate by its epoch {:.3e}, against the differences' {:.3e}", analytic.norm(),
            differences.norm() ) );
    CHECK( analytic.norm() > 1e-9 );
    CHECK( ( analytic - differences ).norm() < 1e-4 * analytic.norm() );
    CHECK( columns( 7, 0 ) == 1.0 );
}

[[nodiscard]] std::vector< std::string > universe_errors( std::string_view axes_entries, bool orientation = true )
{
    std::string text = universe_text( axes_entries );
    if ( !orientation )
    {
        const std::size_t from = text.find( "earth_orientation:" );
        const std::size_t to = text.find( "bodies:" );
        text.erase( from, to - from );
    }
    const auto r = dyn::read_universe( text, "u.yaml" );
    REQUIRE( r );
    const auto resolved = dyn::resolve_universe( *r );
    REQUIRE_FALSE( resolved );
    std::vector< std::string > out;
    for ( const lunorbit::Error& e : resolved.error() )
    {
        out.push_back( e.path + ": " + e.message );
    }
    return out;
}

[[nodiscard]] std::vector< std::string > trajectory_errors( std::string_view text )
{
    const auto t = dyn::read_trajectory( text, universe(), "t.yaml" );
    REQUIRE_FALSE( t );
    std::vector< std::string > out;
    for ( const lunorbit::Error& e : t.error() )
    {
        out.push_back( e.source + ": " + e.path + ": " + e.message );
    }
    return out;
}

[[nodiscard]] std::string replaced( std::string_view from, std::string_view to )
{
    std::string text{ raise_text };
    const std::size_t at = text.find( from );
    REQUIRE( at != std::string::npos );
    text.replace( at, from.size(), to );
    return text;
}

[[nodiscard]] dyn::OrbitAxesView itrf_view( bool fixed )
{
    return dyn::OrbitAxesView{ .source = dyn::PoleSource::Itrf,
                               .earth = model().earth_orientation(),
                               .fixed = fixed,
                               .epoch = epoch( "2026-01-02T00:00:00 TDB" ) };
}

// The Earth by the IAU model beside ITRF and the CIP's equator, with Earth orientation in the first universe alone.
[[nodiscard]] dyn::UniverseDescription iau_universe( bool oriented )
{
    constexpr std::string_view iau_axes = R"(axes:
  - name: iau
    type: body_fixed
    body: Earth
    model: iau
  - name: iau_equator
    type: equator
    body: Earth
    model: iau
)";
    std::string text = universe_text(
        oriented ? std::string{ two_axes } + std::string{ iau_axes.substr( 6 ) } : std::string{ iau_axes } );
    const std::size_t orientation = text.find( "earth_orientation:" );
    const std::size_t bodies = text.find( "bodies:" );
    REQUIRE( orientation != std::string::npos );
    REQUIRE( bodies != std::string::npos );
    if ( !oriented )
    {
        text.erase( orientation, text.find( '\n', text.find( "eop:", orientation ) ) + 1 - orientation );
    }
    text.insert( text.find( "bodies:" ), std::format( "constants:\n  - {}\n", LUNORBIT_PCK_PATH ) );
    auto r = dyn::read_universe( text, "earth.yaml" );
    REQUIRE( r );
    auto resolved = dyn::resolve_universe( *r );
    REQUIRE( resolved );
    return std::move( *resolved );
}

TEST_CASE( "Axes: the Earth's by the IAU model (spec 0040 test 3)", "[trajectory][axes]" )
{
    namespace tf = lunorbit::time_frames;
    const auto constants = tf::read_text_kernel( LUNORBIT_PCK_PATH );
    REQUIRE( constants );
    const tf::IauOrientation earth = tf::iau_orientation( *constants, 399 ).value();
    const auto in = []( const dyn::UniverseDescription& u, std::string_view axes, const Tdb& t )
    {
        const auto r = dyn::axes_transforms( u, axes, "j2", std::span{ &t, 1 } );
        REQUIRE( r );
        return r->front();
    };
    // Spec 0008's model, its rows and rate (there against SPICE's IAU_EARTH), also at an epoch no file of Earth
    // orientation reaches, in a universe without one.
    const dyn::UniverseDescription oriented = iau_universe( true );
    const dyn::UniverseDescription without = iau_universe( false );
    for ( const std::string_view at : { "2026-01-04T06:00:00 TDB", "2031-06-01T00:00:00 TDB" } )
    {
        CAPTURE( at );
        const Tdb t = epoch( at );
        const tf::AxesTransform< double > iau = tf::iau_transform( earth, t );
        const lunorbit::Mat6d q = in( without, "iau", t );
        CHECK( ( q.topLeftCorner< 3, 3 >() - iau.r ).cwiseAbs().maxCoeff() < 1e-15 );
        CHECK( ( q.bottomLeftCorner< 3, 3 >() - iau.r_dot ).cwiseAbs().maxCoeff() < 1e-19 );
        CHECK( in( without, "iau_equator", t ).row( 2 ).head< 3 >() == q.row( 2 ).head< 3 >() );
    }
    // Against ITRF and the CIP: the formula's angle is 5 arcminutes (20 s of the Earth's turn) from UT1's, its pole
    // without the nutation.
    const Tdb t = epoch( "2026-01-04T06:00:00 TDB" );
    CHECK( in( oriented, "iau", t ) == in( without, "iau", t ) );
    const auto apart = [&]( std::string_view a, std::string_view b )
    {
        const Mat3d d =
            in( oriented, a, t ).topLeftCorner< 3, 3 >() * in( oriented, b, t ).topLeftCorner< 3, 3 >().transpose();
        const Vec3d v{ d( 1, 2 ) - d( 2, 1 ), d( 2, 0 ) - d( 0, 2 ), d( 0, 1 ) - d( 1, 0 ) };
        return std::asin( v.norm() / 2.0 ) * 180.0 / std::numbers::pi * 60.0;
    };
    const double fixed = apart( "iau", "itrf" );
    const double equator = apart( "iau_equator", "date" );
    INFO( std::format( "IAU_EARTH from ITRF {:.2f} arcmin, its equator from the CIP's {:.2f}", fixed, equator ) );
    std::println( "  IAU_EARTH from ITRF on 2026-01-04: {:.2f} arcmin, the equators {:.2f}", fixed, equator );
    CHECK( fixed > 2.0 );
    CHECK( fixed < 10.0 );
    CHECK( equator < 0.5 );

    // The Moon's models are not the Earth's.
    const std::string text =
        universe_text( "axes:\n  - name: a\n    type: body_fixed\n    body: Earth\n    model: me\n" );
    const auto read = dyn::read_universe( text, "earth.yaml" );
    REQUIRE( read );
    const auto refused = dyn::resolve_universe( *read );
    REQUIRE( !refused );
    CHECK(
        refused.error().front().message ==
        "the Earth's body-fixed axes are ITRF (model itrf, or none) or the IAU model's (iau)" );
}

TEST_CASE( "Axes and bodies from kept models: the same bits (spec 0040 test 2)", "[trajectory][axes]" )
{
    const auto kept = std::make_shared< dyn::FlightModels >();
    const dyn::UniverseDescription other = iau_universe( true ); // the same axes' names and one more pair
    const std::array epochs{ epoch( "2026-01-03T00:00:00 TDB" ), epoch( "2026-01-04T06:00:00 TDB" ) };
    // Built, used again, another universe's built anew, and back.
    for ( const dyn::UniverseDescription* u : { &universe(), &universe(), &other, &universe() } )
    {
        for ( const std::string_view axes : { "geo", "date", "itrf" } )
        {
            CAPTURE( axes );
            const auto a = dyn::axes_transforms( *u, axes, "j2", epochs, kept );
            const auto b = dyn::axes_transforms( *u, axes, "j2", epochs );
            REQUIRE( a );
            REQUIRE( b );
            CHECK( *a == *b );
        }
        CHECK( dyn::axes_transforms( *u, "iau", "j2", epochs, kept ).has_value() == ( u == &other ) );
    }
}

TEST_CASE( "Axes: ITRF, the Earth's body-fixed axes (spec 0032 increment 6.1)", "[trajectory][axes]" )
{
    const Tdb t = epoch( "2026-01-04T06:00:00 TDB" );
    const auto q = lunorbit::time_frames::icrf_from_itrf( model().earth_orientation(), t, 0.0 );
    REQUIRE( q );

    // Its rows are spec 0011's Q R W transposed, its pole their third row, to the bit; fixed axes at their epoch.
    CHECK( rows( itrf_view( false ), t ) == Mat3d{ q->transpose() } );
    CHECK( pole( itrf_view( false ), t ) == Vec3d{ q->col( 2 ) } );
    CHECK( rows( itrf_view( true ), t ) == rows( itrf_view( false ), epoch( "2026-01-02T00:00:00 TDB" ) ) );
    CHECK( pole_rate( itrf_view( true ), t ).norm() == 0.0 );
    // With the EOP of zeros there is no polar motion: ITRF's z is the CIP.
    CHECK( ( pole( itrf_view( false ), t ) - pole( view( false ), t ) ).norm() < 1e-15 );

    // The rows' rate from a dual offset against a central difference: the Earth's rotation (a step of 1 s: the
    // difference's own error is h^2 omega^3 / 6, 6.5e-12 at 10 s).
    using D = lunorbit::math::Dual< double, lunorbit::math::Static< 1 > >;
    const auto dual = dyn::axes_rows( itrf_view( false ), t, D::variable( 0.0, 0 ) );
    REQUIRE( dual );
    const double h = 1.0;
    const Mat3d difference =
        ( rows( itrf_view( false ), moved( t, h ) ) - rows( itrf_view( false ), moved( t, -h ) ) ) / ( 2.0 * h );
    double largest = 0.0;
    for ( int i = 0; i < 3; ++i )
    {
        for ( int j = 0; j < 3; ++j )
        {
            largest = std::max( largest, std::abs( ( *dual )( i, j ).d[0] - difference( i, j ) ) );
        }
    }
    CHECK( largest < 1e-13 );

    // A state's node in ITRF is its node of date less ITRF's x's angle east of the equator's x about the pole, and
    // its rate with the state held is the Earth's rotation (the node's longitude falls as the Earth turns).
    const Vec6d x = dyn::keplerian_state( 7000.0, 0.01, 53.0 * deg, 0.7, 0.2, 1.1, gm );
    const Mat3d date = rows( view( false ), t );
    const Mat3d itrf = rows( itrf_view( false ), t );
    const Vec3d x_itrf = date * Vec3d{ itrf.row( 0 ).transpose() };
    const double theta = std::atan2( x_itrf[1], x_itrf[0] );
    const double node = plane_angles( x, itrf ).node;
    CHECK(
        std::abs( std::remainder( node - ( plane_angles( x, date ).node - theta ), 2.0 * std::numbers::pi ) ) < 1e-13 );
    const Vec3d hx = Vec3d{ x.head< 3 >() }.cross( Vec3d{ x.tail< 3 >() } );
    const D lx = ( *dual )( 0, 0 ) * hx[0] + ( *dual )( 0, 1 ) * hx[1] + ( *dual )( 0, 2 ) * hx[2];
    const D ly = ( *dual )( 1, 0 ) * hx[0] + ( *dual )( 1, 1 ) * hx[1] + ( *dual )( 1, 2 ) * hx[2];
    const D node_dual = atan2( lx, -ly );
    CHECK( node_dual.v == node );
    const double earth_rate = 7.292115146706979e-5; // rad/s, the Earth rotation angle's (spec 0011 (5))
    INFO( std::format( "the node's rate {:.15e} rad/s", node_dual.d[0] ) );
    CHECK( std::abs( node_dual.d[0] + earth_rate ) < 1e-10 );

    // A state written in ITRF: its elements are those of the inertial state in ITRF's axes at its epoch (the node its
    // longitude, 40 deg east); a node event in ITRF ends where the height above its equator is zero, rising.
    std::string text = replaced( "      frame: date\n", "      frame: itrf\n" );
    const std::size_t at = text.find( "ascending_node(geo)" );
    REQUIRE( at != std::string::npos );
    text.replace( at, 19, "ascending_node(itrf)" );
    const dyn::TrajectoryDescription tr = trajectory( text );
    const auto back = dyn::read_trajectory( dyn::write_trajectory( tr ), universe() );
    REQUIRE( back );
    CHECK( cfg::same( *back, tr ) );
    const dyn::Options tight{ .rtol = 1e-12, .atol = 1e-12 };
    const auto f = dyn::fly_trajectory( universe(), tr, { .options = tight } );
    REQUIRE( f );
    const Tdb t0 = epoch( "2026-01-03T00:00:00 TDB" );
    const PlaneAngles own = plane_angles( f->arcs[0].start.x, rows( itrf_view( false ), t0 ) );
    CHECK( std::abs( own.inclination - 0.5 * deg ) < 1e-14 );
    CHECK( std::abs( own.node - 40.0 * deg ) < 1e-12 );
    const dyn::FlownArc& coast = f->arcs[1];
    const Vec3d p = pole( itrf_view( false ), coast.end.epoch );
    CHECK( std::abs( p.dot( Vec3d{ coast.end.x.head< 3 >() } ) ) < 1e-7 );
    CHECK( p.dot( Vec3d{ coast.end.x.tail< 3 >() } ) > 0.0 );
}

// Spec 0032 section 10.1: a coast of an hour from a Cartesian state in `frame` (its components and velocity given), the
// epoch 2026-01-03T00:00:00 TDB.
[[nodiscard]] std::string cartesian_text( std::string_view frame, const Vec6d& x )
{
    return std::format(
        R"(schema_version: 2
kind: trajectory
name: cartesian
spacecraft: sat
timeline:
  - name: start
    type: control
    epoch: 2026-01-03T00:00:00 TDB
    mass: 1000 kg
    orbit:
      type: cartesian
      center: Earth
      frame: {}
      x: {} km
      y: {} km
      z: {} km
      vx: {} km/s
      vy: {} km/s
      vz: {} km/s
  - name: coast
    dynamics: j2
    end: 1 h
)",
        frame, x[0], x[1], x[2], x[3], x[4], x[5] );
}

TEST_CASE(
    "Cartesian states: in ICRF, in turning axes, their partials (spec 0032 increment 6.6)", "[trajectory][axes]" )
{
    const dyn::Options tight{ .rtol = 1e-12, .atol = 1e-12 };
    const Tdb t0 = epoch( "2026-01-03T00:00:00 TDB" );

    // A Keplerian state and its Cartesian form in ICRF's axes fly the same bits.
    const Vec6d x = dyn::keplerian_state( 7000.0, 0.01, 53.0 * deg, 0.7, 0.2, 1.1, gm );
    std::string keplerian = replaced( "      frame: date\n", "      frame: icrf\n" );
    const dyn::TrajectoryDescription by_elements = [&]
    {
        dyn::TrajectoryDescription t = trajectory( keplerian );
        t.timeline.resize( 2 );
        t.timeline[1].thrust.reset();
        t.timeline[1].end = dyn::EndCondition{ .duration = cfg::fixed( 3600.0 ) };
        auto& o = std::get< dyn::KeplerianOrbit >( *t.timeline[0].orbit ); // NOLINT: read above
        o.semi_major_axis = cfg::fixed( 7000.0 );
        o.eccentricity = cfg::fixed( 0.01 );
        o.inclination = cfg::fixed( 53.0 * deg );
        o.node = cfg::fixed( 0.7 );
        o.argument_of_perigee = cfg::fixed( 0.2 );
        o.true_anomaly = cfg::fixed( 1.1 );
        return t;
    }();
    const dyn::TrajectoryDescription by_components = trajectory( cartesian_text( "icrf", x ) );
    const auto fe = dyn::fly_trajectory( universe(), by_elements, { .options = tight } );
    const auto fc = dyn::fly_trajectory( universe(), by_components, { .options = tight } );
    REQUIRE( fe );
    REQUIRE( fc );
    CHECK( fc->arcs[0].start.x == fe->arcs[0].start.x );
    CHECK( fc->arcs[0].end.x == fe->arcs[0].end.x );

    // Read, written and read back, the components as written.
    const std::string written = dyn::write_trajectory( by_components );
    CHECK( written.contains( "      type: cartesian\n" ) );
    const auto back = dyn::read_trajectory( written, universe() );
    REQUIRE( back );
    CHECK( cfg::same( *back, by_components ) );

    // In ITRF of date the velocity is relative to the turning Earth, (1): v = Qᵀ v_A + Q̇ᵀ r_A, Q̇ by a central
    // difference of spec 0011's Q R W over 1/8 s (its truncation h^2 omega^3 r / 6 and its rounding eps r / ( 2 h ),
    // each about 1e-11 km/s here). A state at rest over the equator moves inertially at the Earth's rotation times its
    // distance from the pole (the precession's and nutation's rates add some 1e-7 km/s).
    const auto q = lunorbit::time_frames::icrf_from_itrf( model().earth_orientation(), t0, 0.0 );
    const auto qp = lunorbit::time_frames::icrf_from_itrf( model().earth_orientation(), moved( t0, 0.125 ), 0.0 );
    const auto qm = lunorbit::time_frames::icrf_from_itrf( model().earth_orientation(), moved( t0, -0.125 ), 0.0 );
    REQUIRE( q );
    REQUIRE( qp );
    REQUIRE( qm );
    const Mat3d q_rate = ( *qp - *qm ) / 0.25;
    const Vec6d local{ 5000.0, -4500.0, 1200.0, 3.1, 4.2, 5.3 };
    const auto fi =
        dyn::fly_trajectory( universe(), trajectory( cartesian_text( "itrf", local ) ), { .options = tight } );
    REQUIRE( fi );
    const Vec6d start = fi->arcs[0].start.x;
    CHECK( Vec3d{ start.head< 3 >() } == Vec3d{ *q * Vec3d{ local.head< 3 >() } } );
    const Vec3d v_by_hand = *q * Vec3d{ local.tail< 3 >() } + q_rate * Vec3d{ local.head< 3 >() };
    INFO(
        std::format(
            "the velocity against (1) by hand: {:.3e} km/s", ( Vec3d{ start.tail< 3 >() } - v_by_hand ).norm() ) );
    CHECK( ( Vec3d{ start.tail< 3 >() } - v_by_hand ).norm() < 5e-11 );

    const Vec6d resting{ 7000.0, 0.0, 0.0, 0.0, 0.0, 0.0 };
    dyn::TrajectoryDescription at_rest = trajectory( cartesian_text( "itrf", resting ) );
    // No length: it would fall into the Earth within the hour.
    at_rest.timeline[1].end = dyn::EndCondition{ .duration = cfg::fixed( 0.0 ) };
    const auto fr = dyn::fly_trajectory( universe(), at_rest, { .options = tight } );
    REQUIRE( fr );
    const double earth_rate = 7.292115146706979e-5; // rad/s, the Earth rotation angle's (spec 0011 (5))
    INFO( std::format( "at rest over the equator: {:.12f} km/s", Vec3d{ fr->arcs[0].start.x.tail< 3 >() }.norm() ) );
    CHECK( std::abs( Vec3d{ fr->arcs[0].start.x.tail< 3 >() }.norm() - earth_rate * 7000.0 ) < 1e-6 );

    // The errors: a component left out, axes the universe does not have, each located.
    std::string broken = cartesian_text( "nowhere", local );
    broken.erase( broken.find( "      vz:" ), broken.find( "  - name: coast" ) - broken.find( "      vz:" ) );
    const std::vector< std::string > errors = trajectory_errors( broken );
    for ( const std::string& e : errors )
    {
        UNSCOPED_INFO( e );
    }
    CHECK(
        std::ranges::any_of(
            errors, []( const std::string& e ) { return e.contains( "timeline.start.orbit: missing key 'vz'" ); } ) );
    CHECK(
        std::ranges::any_of(
            errors, []( const std::string& e ) { return e.contains( "orbit.frame" ) && e.contains( "nowhere" ); } ) );

    // The partials of the start: each component's column (the turn and the transport), and the epoch's (the axes'
    // rate and, for the velocity, its rate) against central differences.
    const auto start_at = [&]( std::size_t free, double step )
    {
        dyn::TrajectoryDescription t = trajectory( cartesian_text( "itrf", local ) );
        t.timeline[1].end = dyn::EndCondition{ .duration = cfg::fixed( 0.0 ) };
        dyn::TimelineEntry& s = t.timeline[0];
        auto& o = std::get< dyn::CartesianOrbit >( s.orbit.value() ); // NOLINT(bugprone-unchecked-optional-access)
        std::array< cfg::Adjustable<>*, 6 > c{ &o.x, &o.y, &o.z, &o.vx, &o.vy, &o.vz };
        if ( free < 6 )
        {
            c[free]->value += step;
            c[free]->free = true;
        }
        else
        {
            const Tdb at = s.epoch.value_or( cfg::Adjustable< Tdb >{} ).value;
            s.epoch = cfg::Adjustable< Tdb >{ .value = moved( at, step ), .free = true };
        }
        const auto f = dyn::fly_trajectory( universe(), t, { .partials = true } );
        REQUIRE( f );
        return f->arcs[0];
    };
    const std::array< double, 7 > steps{ 1.0, 1.0, 1.0, 1e-3, 1e-3, 1e-3, 2.0 }; // km, km/s, s
    for ( std::size_t j = 0; j < 7; ++j )
    {
        const double h = steps[j];
        const dyn::FlownArc nominal = start_at( j, 0.0 );
        const Eigen::Matrix< double, 6, 1 > analytic = dyn::dense( nominal.start_partials, 1 ).col( 0 ).head< 6 >();
        const Vec6d differences = ( start_at( j, h ).start.x - start_at( j, -h ).start.x ) / ( 2.0 * h );
        INFO(
            std::format(
                "column {}: {:.6e} against the differences' {:.6e}, apart {:.3e}", j, analytic.norm(),
                differences.norm(), ( analytic - differences ).norm() ) );
        CHECK( ( analytic.head< 3 >() - differences.head< 3 >() ).norm() < 1e-7 * analytic.norm() + 1e-12 );
        CHECK( ( analytic.tail< 3 >() - differences.tail< 3 >() ).norm() < 1e-7 * analytic.norm() + 1e-12 );
    }
}

TEST_CASE( "Axes: the errors (spec 0032 increment 4.1)", "[trajectory][axes]" )
{
    using V = std::vector< std::string >;
    CHECK(
        universe_errors( "axes:\n  - name: icrf\n    type: equator\n    body: Earth\n" ) ==
        V{ "axes.icrf: 'icrf' is ICRF's axes, which need no entry; name these otherwise" } );
    CHECK(
        universe_errors( "axes:\n  - name: lunar\n    type: equator\n    body: Moon\n" ) ==
        V{ "axes.lunar.model: name the model of the equator of Moon (spec 0034): pa (the principal axes, a gravity "
           "field's), me (the mean Earth / polar axis frame, sites' and maps') or iau (the IAU model, about 100 m "
           "from me)" } );
    CHECK(
        universe_errors( "axes:\n  - name: geo\n    type: equator\n    body: Earth\n", false ) ==
        V{ "axes.geo.body: the Earth's equator needs the universe's earth_orientation (its pole the CIP, spec "
           "0011)" } );
    CHECK(
        universe_errors( "axes:\n  - name: lunar\n    type: body_fixed\n    body: Moon\n" ) ==
        V{ "axes.lunar.model: name the model of the body-fixed axes of Moon (spec 0034): pa (the principal axes, a "
           "gravity field's), me (the mean Earth / polar axis frame, sites' and maps') or iau (the IAU model, about "
           "100 m from me)" } );
    CHECK(
        universe_errors( "axes:\n  - name: itrf\n    type: body_fixed\n    body: Earth\n", false ) ==
        V{ "axes.itrf.body: the Earth's body-fixed axes, ITRF, need the universe's earth_orientation (spec 0011)" } );

    CHECK(
        trajectory_errors( replaced( "      axes: date\n", "" ) ) ==
        V{ "t.yaml:22:5: timeline.raise.thrust: a fraction's arcs are centred on the nodes of an equator: name its "
           "axes "
           "('axes: icrf' or the universe's)" } );
    CHECK(
        trajectory_errors( replaced( "      fraction: 70 %\n", "" ) ) ==
        V{ "t.yaml:25:13: timeline.raise.thrust.axes: axes without a fraction: they centre a fraction's arcs" } );
    CHECK(
        trajectory_errors( replaced( "ascending_node(geo)", "ascending_node" ) ) ==
        V{ "t.yaml:30:10: timeline.coast.end: a node is of an equator: name its axes, as 'ascending_node(icrf)' or the "
           "universe's" } );
    CHECK(
        trajectory_errors( replaced( "ascending_node(geo)", "apogee(geo)" ) ) ==
        V{ "t.yaml:30:10: timeline.coast.end: an apsis has no axes; only a node's are named" } );
    CHECK(
        trajectory_errors( replaced( "      frame: date\n", "      frame: dat\n" ) ) ==
        V{ "t.yaml:13:14: timeline.injection.orbit.frame: no Axes named 'dat' (defined: icrf, geo, date, itrf); did "
           "you mean 'date'?" } );
    CHECK(
        trajectory_errors( replaced( "ascending_node(geo)", "ascending_node(gep)" ) ) ==
        V{ "t.yaml:30:10: timeline.coast.end: no Axes named 'gep' (defined: icrf, geo, date, itrf); did you mean "
           "'geo'?" } );
    CHECK(
        trajectory_errors( replaced( "ascending_node(geo)", "ascending_node(" ) ) ==
        V{ "t.yaml:30:25: timeline.coast.end: expected the axes' name: '' is not a name: letters, digits, '_' and '-', "
           "starting with a letter" } );
    CHECK(
        trajectory_errors( replaced( "ascending_node(geo)", "ascending_node(geo) 2" ) ) ==
        V{ "t.yaml:30:30: timeline.coast.end: expected the end of the event, found '2'" } );

    // A universe made in code whose axes the dynamics cannot turn: no Earth orientation.
    dyn::UniverseDescription u = universe();
    u.earth_orientation.reset();
    const auto f = dyn::fly_trajectory( u, trajectory( raise_text ) );
    REQUIRE_FALSE( f );
    REQUIRE( f.error().size() >= 2 );
    CHECK( f.error()[0].path == "timeline.raise.thrust.axes" );
    CHECK(
        f.error()[0].message ==
        "the Earth's axes (date) need their dynamics' Earth orientation: the universe's earth_orientation and the "
        "dynamics' span" );
}

// Two stations (spec 0032 section 9.3): Kiruna with a constant mask, and one with a horizon.
constexpr std::string_view two_stations = R"(stations:
  - name: kiruna
    body: Earth
    axes: itrf
    latitude: 67.857 deg
    longitude: 20.964 deg
    height: 402 m
    mask: 5 deg
  - name: hills
    body: Earth
    axes: itrf
    latitude: -50 deg
    longitude: -170 deg
    height: 0.1 km
    horizon:
      - azimuth: 0 deg
        elevation: 3 deg
      - azimuth: 120 deg
        elevation: 10 deg
      - azimuth: 250 deg
        elevation: 1 deg
)";

// The universe with the Earth's shape (WGS84's) and the named axes, then `entries`.
[[nodiscard]] std::string shaped( std::string_view entries )
{
    std::string text = universe_text( std::string{ two_axes } + std::string{ entries } );
    const std::string j2 = "    j2: 1.0826359e-3\n";
    text.insert(
        text.find( j2 ) + j2.size(),
        "    shape:\n      equatorial_radius: 6378.137 km\n      flattening: 0.0033528106647474805\n" );
    return text;
}

// The errors of a universe's text, read and resolved.
[[nodiscard]] std::vector< std::string > resolve_errors( const std::string& text )
{
    std::vector< std::string > out;
    const auto r = dyn::read_universe( text, "u.yaml" );
    if ( !r )
    {
        for ( const lunorbit::Error& e : r.error() )
        {
            out.push_back( std::format( "{}: {}", e.path, e.message ) );
        }
        return out;
    }
    const auto resolved = dyn::resolve_universe( *r );
    REQUIRE_FALSE( resolved );
    for ( const lunorbit::Error& e : resolved.error() )
    {
        out.push_back( std::format( "{}: {}", e.path, e.message ) );
    }
    return out;
}

TEST_CASE( "Stations: in the universe, read, written, read back (spec 0032 increment 6.3)", "[trajectory][stations]" )
{
    const auto u = dyn::read_universe( shaped( two_stations ), "earth.yaml" );
    REQUIRE( u );
    REQUIRE( u->stations.size() == 2 );
    const dyn::UniverseStation& kiruna = u->stations[0];
    CHECK( kiruna.name == "kiruna" );
    CHECK( kiruna.body.name == "Earth" );
    CHECK( kiruna.axes.name == "itrf" );
    CHECK( std::abs( kiruna.latitude - 67.857 * deg ) < 1e-15 );
    CHECK( std::abs( kiruna.longitude - 20.964 * deg ) < 1e-15 );
    CHECK( std::abs( kiruna.height - 0.402 ) < 1e-15 );
    CHECK( std::abs( kiruna.mask - 5.0 * deg ) < 1e-15 );
    CHECK( kiruna.horizon.empty() );
    const dyn::UniverseStation& hills = u->stations[1];
    CHECK( hills.mask == 0.0 );
    REQUIRE( hills.horizon.size() == 3 );
    CHECK( std::abs( hills.horizon[1].azimuth - 120.0 * deg ) < 1e-15 );
    CHECK( std::abs( hills.horizon[1].elevation - 10.0 * deg ) < 1e-15 );
    const auto resolved = dyn::resolve_universe( *u );
    if ( !resolved )
    {
        for ( const lunorbit::Error& e : resolved.error() )
        {
            UNSCOPED_INFO( e.path << ": " << e.message );
        }
    }
    REQUIRE( resolved );

    const std::string text = dyn::write_universe( *u );
    CHECK( text.find( "stations:\n  - name: kiruna\n    body: Earth\n    axes: itrf\n" ) != std::string::npos );
    const auto back = dyn::read_universe( text, "written.yaml" );
    REQUIRE( back );
    CHECK( cfg::same( *back, *u ) );
}

TEST_CASE( "Stations: the universe's errors (spec 0032 increment 6.3)", "[trajectory][stations]" )
{
    using V = std::vector< std::string >;
    const std::string station = "stations:\n  - name: s\n    body: Earth\n    axes: itrf\n    latitude: 10 deg\n"
                                "    longitude: 0 deg\n    height: 0 km\n";
    const auto with = [&]( std::string_view from, std::string_view to )
    {
        std::string s = station;
        s.replace( s.find( from ), from.size(), to );
        return s;
    };
    const std::string axes =
        "stations.s.axes: a station turns with its body's body-fixed axes of date: name axes of type body_fixed, body "
        "Earth and no epoch";
    // Without the body's shape.
    CHECK(
        resolve_errors( universe_text( std::string{ two_axes } + station ) ) ==
        V{ "stations.s.body: the station stands on Earth's ellipsoid: give the body its shape (equatorial_radius and "
           "flattening), or the universe's constants a kernel with its radii" } );
    // Axes that are not the body's body-fixed ones of date.
    CHECK( resolve_errors( shaped( with( "axes: itrf", "axes: date" ) ) ) == V{ axes } );
    CHECK( resolve_errors( shaped( with( "axes: itrf", "axes: geo" ) ) ) == V{ axes } );
    CHECK(
        resolve_errors( shaped( with( "axes: itrf", "axes: icrf" ) ) ) ==
        V{ "stations.s.axes: no Axes named 'icrf' (defined: geo, date, itrf); did you mean 'itrf'?" } );
    // A horizon out of order.
    CHECK(
        resolve_errors( shaped(
            station + "    horizon:\n      - azimuth: 120 deg\n        elevation: 1 deg\n      - azimuth: 30 deg\n"
                      "        elevation: 2 deg\n" ) ) ==
        V{ "stations.s.horizon[1].azimuth: the horizon's points go by increasing azimuth, from north towards east" } );
    // The reader's: a reference, a latitude beyond the pole.
    const V typo = resolve_errors( shaped( with( "axes: itrf", "axes: itrff" ) ) );
    REQUIRE( typo.size() == 1 );
    CHECK( typo[0].ends_with( "did you mean 'itrf'?" ) );
    const V pole = resolve_errors( shaped( with( "latitude: 10 deg", "latitude: 95 deg" ) ) );
    REQUIRE( pole.size() == 1 );
    std::println( "  {}\n  {}", typo[0], pole[0] );
}

} // namespace
} // namespace lunorbit_unity_id
