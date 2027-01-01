// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// The circular restricted three-body problem and the bicircular model (lunorbit/dynamics/three_body.hpp; spec 0032
// section 11.1, increment 6.13): the inertial acceleration (2) turned into the axes that turn with the two bodies
// against the CR3BP's usual nondimensional equations; the five libration points equilibria; flights of (2) and (3)
// against SciPy's of the rotating nondimensional equations (oracle/independent/gen_three_body_reference.py); the
// bodies' velocities and the accelerations' partials by the state and the epoch against central differences. The
// universe's force types (increment 6.14): flights against SciPy, the Jacobi constant, the errors. The bodies' motion
// (section 11.3, increment 6.15): the turning axes and a state about the Moon by hand, one document in the CR3BP and in
// the ephemerides, JPL's L1 Lyapunov orbit closing on itself. The lunar work runs on the host and the GPU alone (spec
// 0032 section 10): the on-board cross build leaves this file out.
#include <algorithm>
#include <array>
#include <cmath>
#include <expected>
#include <format>
#include <fstream>
#include <numbers>
#include <optional>
#include <print>
#include <random>
#include <sstream>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

#include <Eigen/Geometry>
#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/host/integrate.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/trajectory_config.hpp"
#include "lunorbit/dynamics/host/trajectory_description.hpp"
#include "lunorbit/dynamics/host/trajectory_flight.hpp"
#include "lunorbit/dynamics/host/universe.hpp"
#include "lunorbit/dynamics/host/universe_config.hpp"
#include "lunorbit/dynamics/orbit_axes.hpp"
#include "lunorbit/dynamics/three_body.hpp"
#include "lunorbit/host/config/scalars.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/host/ad.hpp"
#include "lunorbit/math/roots.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/config.hpp"

namespace lunorbit_unity_id
{

namespace
{

namespace dyn = lunorbit::dynamics;
using lunorbit::Mat3d;
using lunorbit::Vec;
using lunorbit::Vec3;
using lunorbit::Vec3d;
using lunorbit::Vec6d;
using Vec4d = Vec< double, 4 >;
using Tdb = lunorbit::time_frames::Epoch< lunorbit::time_frames::TimeScale::TDB >;
using lunorbit::time_frames::Duration;

// DE440's gm (gm_de440.tpc) and the distance of JPL's three-body periodic orbits (the oracle's).
constexpr double mu_earth = 3.9860043550702266e05;
constexpr double mu_moon = 4.9028001184575496e03;
constexpr double mu_sun = 1.3271244004127942e11;
constexpr double distance = 389703.0;
constexpr double mass_ratio = mu_moon / ( mu_earth + mu_moon );

dyn::CircularBodies earth_moon()
{
    return dyn::circular_bodies( mu_earth, mu_moon, distance );
}

// The turn about z by `angle`.
Mat3d turn( double angle )
{
    Mat3d r;
    r << std::cos( angle ), -std::sin( angle ), 0.0, std::sin( angle ), std::cos( angle ), 0.0, 0.0, 0.0, 1.0;
    return r;
}

// The CR3BP's usual nondimensional acceleration in the turning axes, the primary at ( -mu, 0, 0 ) and the secondary
// at ( 1 - mu, 0, 0 ) (Koon, Lo, Marsden and Ross, 2011, eq. (2.3.11)).
Vec3d usual_acceleration( const Vec3d& r, const Vec3d& v )
{
    const double mu = mass_ratio;
    const Vec3d r1 = r - Vec3d{ -mu, 0.0, 0.0 };
    const Vec3d r2 = r - Vec3d{ 1.0 - mu, 0.0, 0.0 };
    const double k1 = ( 1.0 - mu ) / std::pow( r1.norm(), 3 );
    const double k2 = mu / std::pow( r2.norm(), 3 );
    return Vec3d{ 2.0 * v[1] + r[0] - k1 * r1[0] - k2 * r2[0], -2.0 * v[0] + r[1] - k1 * r1[1] - k2 * r2[1],
                  -k1 * r1[2] - k2 * r2[2] };
}

// The x-axis' equilibrium condition, the quintic's form (ibid., eq. (2.4.4)).
double axis_force( double x )
{
    const double mu = mass_ratio;
    const double a = x + mu;
    const double b = x - 1.0 + mu;
    return x - ( 1.0 - mu ) * a / std::pow( std::fabs( a ), 3 ) - mu * b / std::pow( std::fabs( b ), 3 );
}

double axis_root( double a, double b )
{
    const auto root = lunorbit::math::brent_root( axis_force, a, b, axis_force( a ), axis_force( b ), 0.0, 200 );
    REQUIRE( root.converged );
    return root.x;
}

// A case of oracle/independent/data/three_body_reference.txt: the bodies, the span and the inertial states.
struct ReferenceCase
{
    std::string name;
    double mu_1{ 0.0 };
    double mu_2{ 0.0 };
    double l{ 0.0 };
    double mu_sun{ 0.0 };
    double sun_distance{ 0.0 };
    double sun_angle{ 0.0 };
    double t_end{ 0.0 };
    Vec6d x0{ Vec6d::Zero() };
    Vec6d expected{ Vec6d::Zero() };
};

std::vector< ReferenceCase > reference_cases()
{
    std::ifstream in( LUNORBIT_THREE_BODY_REFERENCE_PATH );
    REQUIRE( in );
    std::vector< ReferenceCase > out;
    std::string line;
    while ( std::getline( in, line ) )
    {
        if ( line.empty() || line[0] == '#' )
        {
            continue;
        }
        std::istringstream row( line );
        ReferenceCase c;
        row >> c.name >> c.mu_1 >> c.mu_2 >> c.l >> c.mu_sun >> c.sun_distance >> c.sun_angle >> c.t_end;
        for ( int i = 0; i < 6; ++i )
        {
            row >> c.x0[i];
        }
        for ( int i = 0; i < 6; ++i )
        {
            row >> c.expected[i];
        }
        REQUIRE( row );
        out.push_back( c );
    }
    return out;
}

// A universe of the Earth, the Moon and the Sun with DE440's gm, without ephemerides: the CR3BP and the bicircular
// model about the Earth-Moon barycentre (spec 0032 section 11.2), the bodies' epoch at 2026-01-01, and axes that turn
// with two of them (section 11.3); `extra` added to the bicircular dynamics' term.
std::string three_body_universe( std::string_view cr3bp_center = "EMB", std::string_view extra = "" )
{
    return std::format(
        R"(schema_version: 1
kind: universe
name: three-body
constants:
  - {}
bodies:
  - Earth
  - Moon
  - Sun
  - name: EMB
    naif_id: 3
spacecraft:
  - name: probe
axes:
  - name: earth_moon
    type: rotating
    body: Earth
    secondary: Moon
  - name: earth_moon_fixed
    type: rotating
    body: Earth
    secondary: Moon
    epoch: 2026-01-02T00:00:00 TDB
  - name: emb_sun
    type: rotating
    body: EMB
    secondary: Sun
  - name: earth_sun
    type: rotating
    body: Earth
    secondary: Sun
dynamics:
  - name: cr3bp
    center: {}
    forces:
      - type: cr3bp
        body: Earth
        secondary: Moon
        distance: 389703 km
        epoch: 2026-01-01T00:00:00 TDB
  - name: bcm
    center: EMB
    forces:
      - type: bicircular
        body: Earth
        secondary: Moon
        distance: 389703 km
        epoch: 2026-01-01T00:00:00 TDB
        sun: Sun
        sun_distance: 149597870.7 km
        sun_angle: 0.7 rad
{})",
        LUNORBIT_GM_DE440_PATH, cr3bp_center, extra );
}

// The universe read and resolved; its errors' messages joined where it fails.
std::expected< dyn::UniverseDescription, std::string > resolved_universe( const std::string& text )
{
    auto read = dyn::read_universe( text, "three-body.yaml" );
    if ( !read )
    {
        return std::unexpected{ read.error().front().path + ": " + read.error().front().message };
    }
    auto resolved = dyn::resolve_universe( *read );
    if ( !resolved )
    {
        return std::unexpected{ resolved.error().front().path + ": " + resolved.error().front().message };
    }
    return *resolved;
}

const dyn::UniverseDescription& three_body_universe_resolved()
{
    static const dyn::UniverseDescription u = []
    {
        auto r = resolved_universe( three_body_universe() );
        INFO( ( r ? std::string{} : r.error() ) );
        REQUIRE( r );
        return *r;
    }();
    return u;
}

// The dynamics' model, the bicircular term's Sun angle `sun_angle` where given; the build's error where it fails.
std::expected< dyn::Model, std::string > three_body_model(
    const dyn::UniverseDescription& u, std::string_view dynamics, std::optional< double > sun_angle = std::nullopt )
{
    auto d = dyn::model_description( u, dynamics );
    if ( !d )
    {
        return std::unexpected{ d.error().path + ": " + d.error().message };
    }
    if ( sun_angle )
    {
        std::get< dyn::Bicircular >( d->dynamics.forces[0] ).sun_angle = *sun_angle;
    }
    auto m = dyn::build( std::move( *d ) );
    if ( !m )
    {
        return std::unexpected{ m.error().path + ": " + m.error().message };
    }
    return std::move( *m );
}

// The Jacobi constant by hand [km^2/s^2]: in the turning axes, n^2 ( x^2 + y^2 ) + 2 ( mu_1 / r_1 + mu_2 / r_2 ) -
// |v|^2 (Koon, Lo, Marsden and Ross, 2011, eq. (2.3.14), dimensional).
double jacobi( const dyn::CircularBodies& b, const Vec6d& x, double seconds )
{
    const Mat3d q = turn( b.rate * seconds );
    const Vec3d z{ 0.0, 0.0, 1.0 };
    const Vec3d r = q.transpose() * x.head< 3 >();
    const Vec3d v = q.transpose() * x.tail< 3 >() - b.rate * z.cross( r );
    const double r1 = ( r - dyn::circle_of( b, dyn::CircularBody::Primary ).radius * Vec3d::UnitX() ).norm();
    const double r2 = ( r - dyn::circle_of( b, dyn::CircularBody::Secondary ).radius * Vec3d::UnitX() ).norm();
    return b.rate * b.rate * ( r[0] * r[0] + r[1] * r[1] ) + 2.0 * ( b.mu_primary / r1 + b.mu_secondary / r2 ) -
           v.squaredNorm();
}

} // namespace

TEST_CASE( "Three-body: the CR3BP in the turning axes is its usual form (spec 0032 increment 6.13)", "[three_body]" )
{
    const dyn::CircularBodies bodies = earth_moon();
    const double n = bodies.rate;
    const Vec3d z{ 0.0, 0.0, 1.0 };
    std::mt19937_64 rng{ 2026 };
    std::uniform_real_distribution< double > place{ -1.5, 1.5 };
    std::uniform_real_distribution< double > speed{ -0.5, 0.5 };
    std::uniform_real_distribution< double > time{ -3.0e6, 3.0e6 };
    int checked = 0;
    while ( checked < 200 )
    {
        const Vec3d r{ place( rng ), place( rng ), 0.3 * place( rng ) };
        const Vec3d v{ speed( rng ), speed( rng ), speed( rng ) };
        if ( ( r - Vec3d{ -mass_ratio, 0.0, 0.0 } ).norm() < 0.05 ||
             ( r - Vec3d{ 1.0 - mass_ratio, 0.0, 0.0 } ).norm() < 0.05 )
        {
            continue;
        }
        const double t = time( rng );
        // The state in the inertial frame [km, km/s], the acceleration there, turned back.
        const Mat3d q = turn( n * t );
        const Vec3d position = distance * ( q * r );
        const Vec3d a = dyn::three_body_acceleration( bodies, position, t );
        const Vec3d turned = q.transpose() * a;
        const Vec3d rotating =
            turned - 2.0 * n * n * distance * z.cross( v ) - n * n * distance * z.cross( z.cross( r ) );
        const Vec3d expected = n * n * distance * usual_acceleration( r, v );
        CHECK( ( rotating - expected ).norm() < 1e-13 * n * n * distance );
        ++checked;
    }
}

TEST_CASE( "Three-body: the five libration points are equilibria (spec 0032 increment 6.13)", "[three_body]" )
{
    const dyn::CircularBodies bodies = earth_moon();
    const double n = bodies.rate;
    const double mu = mass_ratio;
    const std::array< Vec3d, 5 > points{ Vec3d{ axis_root( 0.5, 1.0 - mu - 1e-3 ), 0.0, 0.0 },
                                         Vec3d{ axis_root( 1.0 - mu + 1e-3, 1.5 ), 0.0, 0.0 },
                                         Vec3d{ axis_root( -1.5, -0.5 ), 0.0, 0.0 },
                                         Vec3d{ 0.5 - mu, std::numbers::sqrt3 / 2.0, 0.0 },
                                         Vec3d{ 0.5 - mu, -std::numbers::sqrt3 / 2.0, 0.0 } };
    // L1 and L2 about 58 000 and 64 500 km from the Moon, L3 beyond the Earth.
    CHECK( std::fabs( ( 1.0 - mu - points[0][0] ) * distance - 58'000.0 ) < 1'000.0 );
    CHECK( std::fabs( ( points[1][0] - 1.0 + mu ) * distance - 64'500.0 ) < 1'000.0 );
    CHECK( std::fabs( points[2][0] + 1.0 ) < 0.01 );
    for ( const double t : { 0.0, 1.0e5, -7.3e5, 2.2e6 } )
    {
        const Mat3d q = turn( n * t );
        for ( const Vec3d& point : points )
        {
            // At rest in the turning axes: the acceleration is the centripetal one.
            const Vec3d r = distance * ( q * point );
            const Vec3d a = dyn::three_body_acceleration( bodies, r, t );
            CHECK( ( a + n * n * r ).norm() < 1e-13 * n * n * distance );
        }
    }
}

TEST_CASE( "Three-body: the bodies on their circles (spec 0032 increment 6.13)", "[three_body]" )
{
    const dyn::CircularBodies bodies = dyn::bicircular_bodies( mu_earth, mu_moon, distance, mu_sun, 149597870.7, 0.7 );
    // (1): the unit of time of JPL's periodic orbits (382 981.29 s, their gm), the barycentre, the distance; (3): the
    // Sun's sidereal year, and its turn backward at 0.924 n in the turning axes.
    CHECK( std::fabs( 1.0 / bodies.rate - 382981.29 ) < 1.0 );
    CHECK( std::fabs( 2.0 * std::numbers::pi / bodies.sun_rate / 86400.0 - 365.256 ) < 1e-3 );
    CHECK( std::fabs( ( bodies.sun_rate - bodies.rate ) / bodies.rate + 0.9237 ) < 1e-4 );
    for ( const double t : { 0.0, 4.0e5, -1.3e6 } )
    {
        const Vec6d primary = dyn::circular_state( bodies, dyn::CircularBody::Primary, t );
        const Vec6d secondary = dyn::circular_state( bodies, dyn::CircularBody::Secondary, t );
        const Vec6d sun = dyn::circular_state( bodies, dyn::CircularBody::Sun, t );
        CHECK( ( mu_earth * primary + mu_moon * secondary ).norm() < 1e-9 * mu_earth );
        CHECK( std::fabs( ( secondary - primary ).head< 3 >().norm() - distance ) < 1e-9 );
        CHECK( std::fabs( sun.head< 3 >().norm() - 149597870.7 ) < 1e-6 );
        CHECK( dyn::circular_state( bodies, dyn::CircularBody::Barycentre, t ) == Vec6d::Zero() );
        // At t = 0 the secondary on +x, the Sun at its angle.
        if ( t == 0.0 )
        {
            CHECK( secondary[1] == 0.0 );
            CHECK( secondary[0] > 0.0 );
            CHECK( std::fabs( std::atan2( sun[1], sun[0] ) - 0.7 ) < 1e-15 );
        }
        // The velocities are the positions' rates.
        for ( const auto which : { dyn::CircularBody::Primary, dyn::CircularBody::Secondary, dyn::CircularBody::Sun } )
        {
            const auto [state, rate] =
                lunorbit::ad::derivative( [&]( const auto& s ) { return dyn::circular_state( bodies, which, s ); }, t );
            CHECK( ( rate.head< 3 >() - state.tail< 3 >() ).norm() < 1e-15 * state.tail< 3 >().norm() );
        }
    }
}

TEST_CASE(
    "Three-body: flights of the CR3BP and the bicircular model against SciPy (spec 0032 increment 6.13)",
    "[three_body]" )
{
    const std::vector< ReferenceCase > cases = reference_cases();
    CHECK( cases.size() == 3 );
    for ( const ReferenceCase& c : cases )
    {
        const dyn::CircularBodies bodies =
            c.mu_sun > 0.0 ? dyn::bicircular_bodies( c.mu_1, c.mu_2, c.l, c.mu_sun, c.sun_distance, c.sun_angle )
                           : dyn::circular_bodies( c.mu_1, c.mu_2, c.l );
        const auto f = [&]( double t, const auto& x )
        {
            using T = std::remove_cvref_t< decltype( x[0] ) >;
            Vec< T, 6 > dx;
            dx.template head< 3 >() = x.template tail< 3 >();
            dx.template tail< 3 >() =
                dyn::three_body_acceleration( bodies, Vec3< T >{ x.template head< 3 >() }, T{ t } );
            return dx;
        };
        const auto flight = lunorbit::integrate( f, 0.0, c.x0, c.t_end, dyn::Options{ .rtol = 1e-13, .atol = 1e-13 } );
        REQUIRE( flight );
        const Vec6d x = flight->end.x;
        INFO(
            c.name << ": " << ( x - c.expected ).head< 3 >().norm() << " km, " << ( x - c.expected ).tail< 3 >().norm()
                   << " km/s" );
        CHECK( ( x - c.expected ).head< 3 >().norm() < 1e-6 );
        CHECK( ( x - c.expected ).tail< 3 >().norm() < 1e-11 );
    }
}

TEST_CASE(
    "Three-body: the accelerations' partials by the state and the epoch (spec 0032 increment 6.13)",
    "[three_body][ad]" )
{
    for ( const double sun : { 0.0, mu_sun } )
    {
        const dyn::CircularBodies bodies =
            sun > 0.0 ? dyn::bicircular_bodies( mu_earth, mu_moon, distance, sun, 149597870.7, 2.1 ) : earth_moon();
        const auto acceleration = [&]( const auto& u )
        {
            using T = std::remove_cvref_t< decltype( u[0] ) >;
            return dyn::three_body_acceleration( bodies, Vec3< T >{ u[0], u[1], u[2] }, u[3] );
        };
        const Vec4d u0{ 4.4e5, 3.0e4, -1.2e4, 3.7e5 };
        const auto [value, jacobian] = lunorbit::ad::jacobian( acceleration, u0 );
        CHECK( value == acceleration( u0 ) ); // values as without derivatives
        for ( int column = 0; column < 4; ++column )
        {
            const double h = column < 3 ? 10.0 : 60.0;
            Vec4d plus = u0;
            Vec4d minus = u0;
            plus[column] += h;
            minus[column] -= h;
            const Vec3d difference = ( acceleration( plus ) - acceleration( minus ) ) / ( 2.0 * h );
            INFO( "column " << column );
            CHECK( ( jacobian.col( column ) - difference ).norm() < 1e-7 * difference.norm() );
        }
    }
}

TEST_CASE(
    "Three-body: the universe's cr3bp and bicircular dynamics flown against SciPy (spec 0032 increment 6.14)",
    "[three_body]" )
{
    const dyn::UniverseDescription& u = three_body_universe_resolved();
    const auto t0 = lunorbit::config::Scalar< Tdb >::read( "2026-01-01T00:00:00 TDB" );
    REQUIRE( t0 );
    for ( const ReferenceCase& c : reference_cases() )
    {
        // DE440's gm, read from its kernel, are the oracle's.
        auto model = c.mu_sun > 0.0 ? three_body_model( u, "bcm", c.sun_angle ) : three_body_model( u, "cr3bp" );
        INFO( c.name << ( model ? std::string{} : ": " + model.error() ) );
        REQUIRE( model );
        const dyn::ForceTerm term = model->view().terms[0];
        CHECK( term.three_body.mu_primary == c.mu_1 );
        CHECK( term.three_body.mu_secondary == c.mu_2 );
        CHECK( term.three_body.mu_sun == c.mu_sun );
        const auto flight = lunorbit::integrate(
            model->dynamics(), *t0, c.x0, *t0 + Duration::nearest( c.t_end ).value(),
            dyn::Options{ .rtol = 1e-13, .atol = 1e-13 } );
        REQUIRE( flight );
        const Vec6d x = flight->end.x;
        INFO( ( x - c.expected ).head< 3 >().norm() << " km, " << ( x - c.expected ).tail< 3 >().norm() << " km/s" );
        CHECK( ( x - c.expected ).head< 3 >().norm() < 1e-6 );
        CHECK( ( x - c.expected ).tail< 3 >().norm() < 1e-11 );
    }
}

TEST_CASE(
    "Three-body: a trajectory in the CR3BP keeps its Jacobi constant over ten revolutions (spec 0032 increment 6.14)",
    "[three_body]" )
{
    const dyn::UniverseDescription& u = three_body_universe_resolved();
    auto model = three_body_model( u, "cr3bp" );
    REQUIRE( model );
    const dyn::CircularBodies b = model->view().terms[0].three_body;
    // About the Earth at 80 000 km, 4 deg out of the Moon's plane: ten revolutions in 26 days.
    const double radius = 80'000.0;
    const double speed = std::sqrt( b.mu_primary / radius );
    const double earth = dyn::circle_of( b, dyn::CircularBody::Primary ).radius;
    const double tilt = 4.0 * std::numbers::pi / 180.0;
    const Vec6d x0{
        earth + radius, 0.0, 0.0, 0.0, earth * b.rate + speed * std::cos( tilt ), speed * std::sin( tilt )
    };
    const std::string text = std::format(
        R"(schema_version: 2
kind: trajectory
name: ten
spacecraft: probe
timeline:
  - name: start
    type: control
    epoch: 2026-01-01T00:00:00 TDB
    mass: 500 kg
    orbit:
      type: cartesian
      center: EMB
      frame: icrf
      x: {:.17g} km
      y: 0 km
      z: 0 km
      vx: 0 km/s
      vy: {:.17g} km/s
      vz: {:.17g} km/s
  - name: ten
    dynamics: cr3bp
    end: 26 d
)",
        x0[0], x0[4], x0[5] );
    auto t = dyn::read_trajectory( text, u );
    if ( !t )
    {
        UNSCOPED_INFO( t.error().front().path << ": " << t.error().front().message );
    }
    REQUIRE( t );
    auto f = dyn::fly_trajectory( u, *t, { .options = dyn::Options{ .rtol = 1e-13, .atol = 1e-13 } } );
    if ( !f )
    {
        UNSCOPED_INFO( f.error().front().path << ": " << f.error().front().message );
    }
    REQUIRE( f );
    const dyn::FlownArc& arc = f->arcs[0];
    CHECK( arc.start.x == x0 );
    const double c0 = jacobi( b, arc.start.x, 0.0 );
    const double c1 = jacobi( b, arc.end.x, 26.0 * 86400.0 );
    INFO( "C " << c0 << " km^2/s^2, changed by " << ( c1 - c0 ) / c0 );
    CHECK( std::fabs( c1 - c0 ) < 1e-12 * std::fabs( c0 ) );
    // Not trivially: the Moon moved it off its ellipse.
    CHECK( std::fabs( arc.end.x.head< 3 >().norm() - x0.head< 3 >().norm() ) > 10.0 );
}

TEST_CASE( "Three-body: the errors of the cr3bp and bicircular force types (spec 0032 increment 6.14)", "[three_body]" )
{
    // About a body, not the barycentre.
    const auto earth = resolved_universe( three_body_universe( "Earth" ) );
    REQUIRE( !earth );
    CHECK( earth.error().find( "dynamics.cr3bp.center" ) == 0 );
    CHECK( earth.error().find( "not a barycentre" ) != std::string::npos );
    // A body not in the universe.
    {
        std::string text = three_body_universe();
        text.replace( text.find( "secondary: Moon", text.find( "dynamics:" ) ), 15, "secondary: Mon" );
        const auto r = resolved_universe( text );
        REQUIRE( !r );
        CHECK( r.error().find( "dynamics.cr3bp.forces[0].secondary" ) == 0 );
        CHECK( r.error().find( "did you mean 'Moon'" ) != std::string::npos );
    }
    // The build's: another gravity term beside it, the values, a body twice.
    const auto refused =
        [&]( const std::string& text, std::string_view dynamics, std::string_view path, std::string_view message )
    {
        const auto u = resolved_universe( text );
        INFO( ( u ? std::string{} : u.error() ) );
        REQUIRE( u );
        const auto m = three_body_model( *u, dynamics );
        REQUIRE( !m );
        INFO( m.error() );
        CHECK( m.error().find( path ) == 0 );
        CHECK( m.error().find( message ) != std::string::npos );
    };
    refused(
        three_body_universe( "EMB", "      - type: third_body\n        body: Sun\n" ), "bcm", "dynamics.forces[1]",
        "third_body beside the bicircular term" );
    {
        std::string text = three_body_universe();
        text.replace( text.find( "distance: 389703 km" ), 19, "distance: 0 km" );
        refused( text, "cr3bp", "dynamics.forces[0].distance", "must be positive" );
    }
    {
        std::string text = three_body_universe();
        text.replace( text.find( "sun_distance: 149597870.7 km" ), 28, "sun_distance: 300000 km" );
        refused( text, "bcm", "dynamics.forces[0].sun_distance", "greater than distance" );
    }
    {
        std::string text = three_body_universe();
        text.replace( text.find( "secondary: Moon", text.find( "dynamics:" ) ), 15, "secondary: Earth" );
        refused( text, "cr3bp", "dynamics.forces[0].secondary", "named twice" );
    }
}

namespace
{

namespace fl = dyn::detail::flight_impl;
namespace cfg = lunorbit::config;

Tdb epoch( std::string_view text )
{
    const auto e = cfg::Scalar< Tdb >::read( text );
    REQUIRE( e );
    return *e;
}

// Section 11.3 (4) by hand: the rows of the axes that turn with the circles at the angle theta, and their rate at the
// rate n.
Mat3d turning_rows( double theta )
{
    return turn( theta ).transpose();
}

Mat3d turning_rate( double theta, double n )
{
    Mat3d out;
    out << -n * std::sin( theta ), n * std::cos( theta ), 0.0, -n * std::cos( theta ), -n * std::sin( theta ), 0.0, 0.0,
        0.0, 0.0;
    return out;
}

// The rows of named axes in a model (the view the flight takes) and their rate by a dual offset.
dyn::OrbitAxesView axes_of( const dyn::UniverseDescription& u, const dyn::Model& m, std::string_view axes )
{
    const fl::RotatingChains chains( u, m );
    auto v = fl::axes_view( u, cfg::Ref< dyn::UniverseAxes >{ std::string{ axes } }, m, chains, "axes" );
    INFO( ( v ? std::string{} : v.error().message ) );
    REQUIRE( v );
    return *v;
}

Mat3d rows_at( const dyn::OrbitAxesView& a, const Tdb& t )
{
    const auto q = dyn::axes_rows( a, t, 0.0 );
    REQUIRE( q );
    return *q;
}

Mat3d rate_at( const dyn::OrbitAxesView& a, const Tdb& t )
{
    using D = lunorbit::math::Dual< double, lunorbit::math::Static< 1 > >;
    const auto q = dyn::axes_rows( a, t, D::variable( 0.0, 0 ) );
    REQUIRE( q );
    Mat3d out;
    for ( int i = 0; i < 3; ++i )
    {
        for ( int j = 0; j < 3; ++j )
        {
            out( i, j ) = ( *q )( i, j ).d[0];
        }
    }
    return out;
}

// A trajectory of one coast in `dynamics` from the control point `start`, a Cartesian state `x` about `center` in
// `frame` at `start`, until its end `end`.
std::string coast_text(
    std::string_view dynamics, std::string_view start, std::string_view center, std::string_view frame, const Vec6d& x,
    std::string_view end = "end: 6 h" )
{
    return std::format(
        R"(schema_version: 2
kind: trajectory
name: coast
spacecraft: probe
timeline:
  - name: start
    type: control
    epoch: {}
    mass: 500 kg
    orbit:
      type: cartesian
      center: {}
      frame: {}
      x: {:.17g} km
      y: {:.17g} km
      z: {:.17g} km
      vx: {:.17g} km/s
      vy: {:.17g} km/s
      vz: {:.17g} km/s
  - name: coast
    dynamics: {}
    {}
)",
        start, center, frame, x[0], x[1], x[2], x[3], x[4], x[5], dynamics, end );
}

// The trajectory flown, or the first error's path and message.
std::expected< dyn::TrajectoryFlight, std::string > flown( const dyn::UniverseDescription& u, const std::string& text )
{
    auto t = dyn::read_trajectory( text, u );
    if ( !t )
    {
        return std::unexpected{ t.error().front().path + ": " + t.error().front().message };
    }
    auto f = dyn::fly_trajectory( u, *t, { .options = dyn::Options{ .rtol = 1e-13, .atol = 1e-13 } } );
    if ( !f )
    {
        return std::unexpected{ f.error().front().path + ": " + f.error().front().message };
    }
    return std::move( *f );
}

dyn::TrajectoryFlight fly_text( const dyn::UniverseDescription& u, const std::string& text )
{
    auto f = flown( u, text );
    INFO( ( f ? std::string{} : f.error() ) );
    REQUIRE( f );
    return std::move( *f );
}

// A state about the dynamics' centre at t in ICRF, turned about `body` into named axes: r_A = Q ( r - r_b ),
// v_A = Q ( v - v_b ) + Q̇ ( r - r_b ), the body's state from the flight's own chain (section 9.4 or 11.3); the velocity
// relative to the body in the axes' components without their turn, Q ( v - v_b ), and the turn Q̇ Qᵀ (its rate about
// z the element ( 0, 1 )).
struct Turned
{
    Vec6d state{ Vec6d::Zero() };
    Vec3d velocity{ Vec3d::Zero() };
    Mat3d turn{ Mat3d::Zero() };
};

Turned turned(
    const dyn::UniverseDescription& u, const dyn::TrajectoryDescription& t, std::string_view dynamics,
    std::string_view axes, std::string_view body, const Tdb& at, const Vec6d& x )
{
    auto m = fl::flown_model( u, t, std::string{ dynamics }, 500.0, false );
    REQUIRE( m );
    auto v = fl::axes_view( u, cfg::Ref< dyn::UniverseAxes >{ std::string{ axes } }, m->model, m->chains, "axes" );
    REQUIRE( v );
    const auto named = [&]( std::string_view name )
    { return std::ranges::find( u.bodies, std::string{ name }, &dyn::UniverseBody::name ); };
    const auto centre =
        named( std::ranges::find( u.dynamics, std::string{ dynamics }, &dyn::UniverseDynamics::name )->center.name );
    Vec6d relative = x;
    if ( body != centre->name )
    {
        auto chain = fl::model_chain( m->model, {}, *named( body ), *centre );
        INFO( ( chain ? std::string{} : chain.error() ) );
        REQUIRE( chain );
        const auto b = chain->state( at, 0.0 );
        REQUIRE( b );
        relative -= *b;
    }
    const Mat3d q = rows_at( *v, at );
    const Mat3d q_dot = rate_at( *v, at );
    Turned out{ .velocity = q * relative.tail< 3 >(), .turn = q_dot * q.transpose() };
    out.state << q * relative.head< 3 >(), out.velocity + q_dot * relative.head< 3 >();
    return out;
}

Vec6d in_axes(
    const dyn::UniverseDescription& u, const dyn::TrajectoryDescription& t, std::string_view dynamics,
    std::string_view axes, std::string_view body, const Tdb& at, const Vec6d& x )
{
    return turned( u, t, dynamics, axes, body, at, x ).state;
}

dyn::TrajectoryDescription read_text( const dyn::UniverseDescription& u, const std::string& text )
{
    auto t = dyn::read_trajectory( text, u );
    REQUIRE( t );
    return *t;
}

// JPL's Three-Body Periodic Orbits catalogue (ssd-api.jpl.nasa.gov/periodic_orbits.api: the Earth-Moon system, the
// family lyapunov about L1, its member at a Jacobi constant of 3.15001683280912): the system's units and mass ratio,
// the orbit's x, vy and period, nondimensional; its stability index 939 (the largest multiplier about 1880).
constexpr double jpl_length = 389703.264829278; // km
constexpr double jpl_time = 382981.289129055;   // s
constexpr double jpl_mass_ratio = 1.215058560962404e-02;
constexpr double jpl_x = 8.1596252146384562e-01;
constexpr double jpl_vy = 2.0722124749217649e-01;
constexpr double jpl_period = 2.8447547942812985;
constexpr double jpl_jacobi = 3.15001683280912;

// The Earth and the Moon with the gm of JPL's units (l^3 / t^2 split by the mass ratio), so that the catalogue's
// states are the model's (DE440's gm give a mass ratio 1.2e-9 off and a unit of time 1 ms off); no files.
std::string jpl_universe()
{
    const double gm = jpl_length * jpl_length * jpl_length / ( jpl_time * jpl_time );
    return std::format(
        R"(schema_version: 1
kind: universe
name: jpl-earth-moon
bodies:
  - name: Earth
    gm: {:.17g} km^3/s^2
  - name: Moon
    gm: {:.17g} km^3/s^2
  - name: EMB
    naif_id: 3
spacecraft:
  - name: probe
axes:
  - name: earth_moon
    type: rotating
    body: Earth
    secondary: Moon
dynamics:
  - name: cr3bp
    center: EMB
    forces:
      - type: cr3bp
        body: Earth
        secondary: Moon
        distance: {:.17g} km
        epoch: 2026-01-01T00:00:00 TDB
)",
        ( 1.0 - jpl_mass_ratio ) * gm, jpl_mass_ratio * gm, jpl_length );
}

// The Earth, the Moon and their barycentre with DE440's gm, the axes that turn with them and a dynamics `lunar`: about
// the Earth with the Moon's pull from DE432s, or the CR3BP about the barycentre.
std::string lunar_universe( bool circles )
{
    const std::string_view ephemeris = R"(  - name: lunar
    center: Earth
    span:
      start: 2026-01-01T00:00:00 TDB
      end: 2026-01-15T00:00:00 TDB
    forces:
      - type: point_mass
        body: Earth
      - type: third_body
        body: Moon
)";
    const std::string_view cr3bp = R"(  - name: lunar
    center: EMB
    forces:
      - type: cr3bp
        body: Earth
        secondary: Moon
        distance: 389703 km
        epoch: 2026-01-01T00:00:00 TDB
)";
    return std::format(
        R"(schema_version: 1
kind: universe
name: lunar
constants:
  - {}
{}bodies:
  - Earth
  - Moon
  - name: EMB
    naif_id: 3
spacecraft:
  - name: probe
axes:
  - name: earth_moon
    type: rotating
    body: Earth
    secondary: Moon
dynamics:
{})",
        LUNORBIT_GM_DE440_PATH, circles ? "" : std::format( "ephemerides:\n  - {}\n", LUNORBIT_DE432S_PATH ),
        circles ? cr3bp : ephemeris );
}

} // namespace

TEST_CASE(
    "Three-body: the turning axes and a state about the Moon on the circles (spec 0032 increment 6.15)",
    "[three_body]" )
{
    const dyn::UniverseDescription& u = three_body_universe_resolved();
    auto model = three_body_model( u, "cr3bp" );
    REQUIRE( model );
    const dyn::CircularBodies b = model->view().terms[0].three_body;
    const Tdb bodies = epoch( "2026-01-01T00:00:00 TDB" );
    const Tdb t0 = epoch( "2026-01-03T06:00:00 TDB" );
    const double theta = b.rate * ( t0 - bodies ).to_seconds();

    // (4): the Earth and the Moon's axes of date and fixed at an epoch, by the model's angle.
    const dyn::OrbitAxesView date = axes_of( u, *model, "earth_moon" );
    CHECK( date.source == dyn::PoleSource::Circular );
    CHECK( ( rows_at( date, t0 ) - turning_rows( theta ) ).cwiseAbs().maxCoeff() < 1e-15 );
    CHECK( ( rate_at( date, t0 ) - turning_rate( theta, b.rate ) ).cwiseAbs().maxCoeff() < 1e-20 );
    const auto pole = dyn::axes_pole( date, t0, 0.0 );
    REQUIRE( pole );
    CHECK( ( *pole - Vec3d::UnitZ() ).norm() < 1e-15 );
    const dyn::OrbitAxesView fixed = axes_of( u, *model, "earth_moon_fixed" );
    const double theta_fixed = b.rate * 86400.0;
    CHECK( ( rows_at( fixed, t0 ) - turning_rows( theta_fixed ) ).cwiseAbs().maxCoeff() < 1e-15 );
    CHECK( rate_at( fixed, t0 ) == Mat3d::Zero() );
    // The bicircular model's Sun about the barycentre: its angle θ_S0 + n_S t (3).
    auto bcm = three_body_model( u, "bcm" );
    REQUIRE( bcm );
    const dyn::CircularBodies s = bcm->view().terms[0].three_body;
    const double sun = s.sun_angle + s.sun_rate * ( t0 - bodies ).to_seconds();
    const dyn::OrbitAxesView emb_sun = axes_of( u, *bcm, "emb_sun" );
    CHECK( ( rows_at( emb_sun, t0 ) - turning_rows( sun ) ).cwiseAbs().maxCoeff() < 1e-15 );
    CHECK( ( rate_at( emb_sun, t0 ) - turning_rate( sun, s.sun_rate ) ).cwiseAbs().maxCoeff() < 1e-21 );

    // A state about the Moon in the axes starts at the Moon of (1) plus the state turned by (4): r = r_M + Qᵀ r_A,
    // v = v_M + Qᵀ v_A + Q̇ᵀ r_A.
    const Vec6d local{ 8000.0, -3000.0, 2500.0, 0.12, 0.65, -0.2 };
    const double moon_radius = dyn::circle_of( b, dyn::CircularBody::Secondary ).radius;
    const Vec3d e{ std::cos( theta ), std::sin( theta ), 0.0 };
    const Vec3d e_perp{ -std::sin( theta ), std::cos( theta ), 0.0 };
    const Mat3d q = turning_rows( theta );
    const Mat3d q_dot = turning_rate( theta, b.rate );
    Vec6d by_hand;
    by_hand << moon_radius * e + q.transpose() * local.head< 3 >(),
        moon_radius * b.rate * e_perp + q.transpose() * local.tail< 3 >() + q_dot.transpose() * local.head< 3 >();
    const std::string text = coast_text( "cr3bp", "2026-01-03T06:00:00 TDB", "Moon", "earth_moon", local );
    const dyn::TrajectoryFlight f = fly_text( u, text );
    const Vec6d start = f.arcs[0].start.x - by_hand;
    std::println(
        "  a state about the Moon in the CR3BP's turning axes: {:.2e} km, {:.2e} km/s from (1) and (4) by hand",
        start.head< 3 >().norm(), start.tail< 3 >().norm() );
    CHECK( start.head< 3 >().norm() < 1e-9 );
    CHECK( start.tail< 3 >().norm() < 1e-14 );

    // Its end turned back about the Moon in the axes at the end's epoch (by the flight's chain and view) starts a
    // flight there; in the bicircular model the same circles give the same start.
    const dyn::FlightEnd& end = f.arcs[0].end;
    const Vec6d back = in_axes( u, read_text( u, text ), "cr3bp", "earth_moon", "Moon", end.epoch, end.x );
    const dyn::TrajectoryFlight again =
        fly_text( u, coast_text( "cr3bp", std::format( "{}", end.epoch ), "Moon", "earth_moon", back ) );
    CHECK( again.arcs[0].start.epoch == end.epoch );
    CHECK( ( again.arcs[0].start.x - end.x ).head< 3 >().norm() < 1e-9 );
    CHECK( ( again.arcs[0].start.x - end.x ).tail< 3 >().norm() < 1e-14 );
    const dyn::TrajectoryFlight in_bcm =
        fly_text( u, coast_text( "bcm", "2026-01-03T06:00:00 TDB", "Moon", "earth_moon", local ) );
    CHECK( in_bcm.arcs[0].start.x == f.arcs[0].start.x );
}

TEST_CASE(
    "Three-body: one trajectory document flown in the CR3BP and in the ephemerides (spec 0032 increment 6.15)",
    "[three_body]" )
{
    // About the Moon at 5 100 km in the Earth and the Moon's axes, six hours: the same document in a universe whose
    // dynamics `lunar` is the CR3BP about the barycentre and in one whose `lunar` flies about the Earth with DE432s's
    // Moon. Both start where the document says, each about its own Moon in its own axes. They are not one flight: on
    // 2026-01-03 the Moon is near its perigee (361 375 km), where the axes turn 15 % faster than the circles' n, so
    // the velocity relative to the axes is, relative to the Moon, ( n − ω ) ẑ × r_A apart (2 m/s here; the rest of
    // ( Ω_e − Ω_c ) r_A, Ω = Q̇ Qᵀ, from the Moon's orbit's plane turning), and the Earth's tide is 25 % stronger.
    const Vec6d local{ 5000.0, 0.0, 1000.0, 0.0, 0.96, 0.15 };
    std::array< Turned, 2 > starts{};
    std::array< Vec6d, 2 > ends{};
    for ( const bool circles : { true, false } )
    {
        INFO( ( circles ? "the CR3BP" : "the ephemerides" ) );
        const auto u = resolved_universe( lunar_universe( circles ) );
        INFO( ( u ? std::string{} : u.error() ) );
        REQUIRE( u );
        const std::string text = coast_text( "lunar", "2026-01-03T00:00:00 TDB", "Moon", "earth_moon", local );
        const dyn::TrajectoryFlight f = fly_text( *u, text );
        const dyn::TrajectoryDescription t = read_text( *u, text );
        const Turned start = turned( *u, t, "lunar", "earth_moon", "Moon", f.arcs[0].start.epoch, f.arcs[0].start.x );
        CHECK( ( start.state - local ).head< 3 >().norm() < 1e-9 );
        CHECK( ( start.state - local ).tail< 3 >().norm() < 1e-14 );
        starts.at( circles ? 0 : 1 ) = start;
        ends.at( circles ? 0 : 1 ) =
            in_axes( *u, t, "lunar", "earth_moon", "Moon", f.arcs[0].end.epoch, f.arcs[0].end.x );
    }
    const double n = starts[0].turn( 0, 1 );
    const double omega = starts[1].turn( 0, 1 );
    const Vec3d about_z = ( n - omega ) * Vec3d{ -local[1], local[0], 0.0 };
    const Vec3d by_turn = ( starts[1].turn - starts[0].turn ) * local.head< 3 >();
    const Vec3d velocity = starts[0].velocity - starts[1].velocity;
    const Vec6d apart = ends[0] - ends[1];
    std::println(
        "  one document about the Moon, six hours in the CR3BP and in DE432s: the axes' turn {:.4f} n, so {:.2e} km/s "
        "apart about the Moon at the start ({:.1e} from ( n − ω ) ẑ × r_A, {:.1e} from the turns), {:.1f} km and "
        "{:.2e} km/s at the end",
        omega / n, velocity.norm(), ( velocity - about_z ).norm(), ( velocity - by_turn ).norm(),
        apart.head< 3 >().norm(), apart.tail< 3 >().norm() );
    CHECK( omega / n > 1.15 );
    CHECK( omega / n < 1.16 );
    CHECK( ( velocity - about_z ).norm() < 2e-3 * velocity.norm() );
    CHECK( ( velocity - by_turn ).norm() < 1e-9 * velocity.norm() );
    CHECK( apart.head< 3 >().norm() > 100.0 );
    CHECK( apart.head< 3 >().norm() < 400.0 );
}

TEST_CASE(
    "Three-body: JPL's L1 Lyapunov orbit closes on itself after a period (spec 0032 increment 6.15)", "[three_body]" )
{
    const auto u = resolved_universe( jpl_universe() );
    INFO( ( u ? std::string{} : u.error() ) );
    REQUIRE( u );
    const Vec6d local{ jpl_x * jpl_length, 0.0, 0.0, 0.0, jpl_vy * jpl_length / jpl_time, 0.0 };
    const double period = jpl_period * jpl_time;
    const std::string text = coast_text(
        "cr3bp", "2026-01-03T00:00:00 TDB", "EMB", "earth_moon", local, std::format( "end: {:.17g} s", period ) );
    const dyn::TrajectoryFlight f = fly_text( *u, text );
    const dyn::TrajectoryDescription t = read_text( *u, text );
    const Vec6d end = in_axes( *u, t, "cr3bp", "earth_moon", "EMB", f.arcs[0].end.epoch, f.arcs[0].end.x );
    const Vec6d closure = end - local;
    // The Jacobi constant by hand, in JPL's units: C = jacobi / ( n l )^2.
    auto model = three_body_model( *u, "cr3bp" );
    REQUIRE( model );
    const dyn::CircularBodies b = model->view().terms[0].three_body;
    const double scale = b.rate * b.rate * b.distance * b.distance;
    const double c =
        jacobi( b, f.arcs[0].start.x, ( f.arcs[0].start.epoch - epoch( "2026-01-01T00:00:00 TDB" ) ).to_seconds() ) /
        scale;
    std::println(
        "  JPL's L1 Lyapunov orbit at C = 3.15 ({:.2f} days): {:.2e} km, {:.2e} km/s from its start after a period; "
        "C {:.2e} from JPL's",
        period / 86400.0, closure.head< 3 >().norm(), closure.tail< 3 >().norm(), c - jpl_jacobi );
    CHECK( std::fabs( b.rate * jpl_time - 1.0 ) < 1e-14 );
    CHECK( closure.head< 3 >().norm() < 1e-3 );
    CHECK( closure.tail< 3 >().norm() < 1e-8 );
    CHECK( std::fabs( c - jpl_jacobi ) < 1e-12 );
}

TEST_CASE( "Three-body: a body the model does not move (spec 0032 increment 6.15)", "[three_body]" )
{
    // The CR3BP moves the Earth, the Moon and their barycentre alone: the Sun as a state's centre, as the axes' body
    // and as an event's function's body are errors at their use; in the bicircular model the Sun is on its circle.
    const dyn::UniverseDescription& u = three_body_universe_resolved();
    const Vec6d x{ 1.0e6, 0.0, 0.0, 0.0, 0.5, 0.0 };
    const auto refused = [&]( const std::string& text, std::string_view path )
    {
        const auto f = flown( u, text );
        REQUIRE( !f );
        INFO( f.error() );
        CHECK( f.error().find( path ) == 0 );
        CHECK(
            f.error().find( "the three-body dynamics cr3bp moves Earth, Moon and EMB alone, not Sun" ) !=
            std::string::npos );
    };
    refused( coast_text( "cr3bp", "2026-01-03T00:00:00 TDB", "Sun", "icrf", x ), "timeline.start" );
    refused( coast_text( "cr3bp", "2026-01-03T00:00:00 TDB", "EMB", "earth_sun", x ), "timeline.start" );
    refused(
        coast_text( "cr3bp", "2026-01-03T00:00:00 TDB", "EMB", "icrf", x, "end: Sun.radial_velocity = 0 km/s rising" ),
        "timeline.coast.end" );
    // 400 000 km from the barycentre towards the Sun, about the Sun in their turning axes (the barycentre at -a_S on
    // x).
    const auto sun = flown(
        u, coast_text(
               "bcm", "2026-01-03T00:00:00 TDB", "Sun", "emb_sun",
               Vec6d{ -149597870.7 + 400000.0, 0.0, 0.0, 0.0, 1.0, 0.0 } ) );
    INFO( ( sun ? std::string{} : sun.error() ) );
    CHECK( sun.has_value() );
    CHECK( flown( u, coast_text( "bcm", "2026-01-03T00:00:00 TDB", "EMB", "earth_sun", x ) ).has_value() );
}

} // namespace lunorbit_unity_id
