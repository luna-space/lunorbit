// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Hyperbolic orbits and the hyperbola's functions (spec 0036 increment 36.1; dynamics/conics.hpp,
// host/trajectory_description.hpp `orbit_state`, dynamics/point_function.hpp): Keplerian states beyond e = 1 and the
// periapsis form against CSPICE's conics, the asymptotes and the B-plane against mpmath
// (oracle/independent/gen_hyperbola_reference.py), the partials against central differences, the asymptote's form
// read back, C3, v_infinity and the flight path angle by their closed forms, and the checks' errors.
#include <array>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <numbers>
#include <sstream>
#include <string>
#include <vector>

#include <Eigen/Geometry>
#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/conics.hpp"
#include "lunorbit/dynamics/host/trajectory_description.hpp"
#include "lunorbit/dynamics/point_function.hpp"
#include "lunorbit/host/config/adjustable.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"

namespace lunorbit_unity_id
{
namespace
{

namespace dyn = lunorbit::dynamics;
namespace cfg = lunorbit::config;
using lunorbit::Mat3d;
using lunorbit::Vec3d;
using lunorbit::Vec6d;

constexpr double pi = std::numbers::pi;
constexpr double mu_moon = 4902.800118;    // km^3/s^2, the oracle's
constexpr double mu_earth = 398600.435436; // km^3/s^2

// The oracle's rows: "elements mu a e i node omega nu x y z vx vy vz" and
// "asymptote mu x y z vx vy vz c3 e Sin(3) Sout(3) b_dot_t b_dot_r".
struct ElementsRow
{
    double mu{ 0.0 };
    std::array< double, 6 > elements{}; // a [km], e, i, node, omega, nu [rad]
    Vec6d state;
};

struct AsymptoteRow
{
    double mu{ 0.0 };
    Vec6d state;
    double c3{ 0.0 };
    double e{ 0.0 };
    Vec3d incoming;
    Vec3d outgoing;
    double b_dot_t{ 0.0 };
    double b_dot_r{ 0.0 };
};

struct Reference
{
    std::vector< ElementsRow > elements;
    std::vector< AsymptoteRow > asymptotes;
};

[[nodiscard]] Reference reference()
{
    std::ifstream in( LUNORBIT_HYPERBOLA_REFERENCE_PATH );
    REQUIRE( in );
    Reference out;
    std::string line;
    while ( std::getline( in, line ) )
    {
        if ( line.empty() || line.starts_with( '#' ) )
        {
            continue;
        }
        std::istringstream fields( line );
        std::string kind;
        fields >> kind;
        if ( kind == "elements" )
        {
            ElementsRow r;
            fields >> r.mu;
            for ( double& x : r.elements )
            {
                fields >> x;
            }
            for ( Eigen::Index k = 0; k < 6; ++k )
            {
                fields >> r.state[k];
            }
            REQUIRE( fields );
            out.elements.push_back( r );
        }
        else
        {
            REQUIRE( kind == "asymptote" );
            AsymptoteRow r;
            fields >> r.mu;
            for ( Eigen::Index k = 0; k < 6; ++k )
            {
                fields >> r.state[k];
            }
            fields >> r.c3 >> r.e;
            for ( Eigen::Index k = 0; k < 3; ++k )
            {
                fields >> r.incoming[k];
            }
            for ( Eigen::Index k = 0; k < 3; ++k )
            {
                fields >> r.outgoing[k];
            }
            fields >> r.b_dot_t >> r.b_dot_r;
            REQUIRE( fields );
            out.asymptotes.push_back( r );
        }
    }
    return out;
}

[[nodiscard]] dyn::KeplerianOrbit keplerian( const std::array< double, 6 >& el, bool by_periapsis )
{
    dyn::KeplerianOrbit k{ .center = { .name = "Moon" },
                           .frame = { .name = "icrf" },
                           .eccentricity = cfg::fixed( el[1] ),
                           .inclination = cfg::fixed( el[2] ),
                           .node = cfg::fixed( el[3] ),
                           .argument_of_perigee = cfg::fixed( el[4] ),
                           .true_anomaly = cfg::fixed( el[5] ) };
    if ( by_periapsis )
    {
        k.periapsis_radius = cfg::fixed( el[0] * ( 1.0 - el[1] ) );
    }
    else
    {
        k.semi_major_axis = cfg::fixed( el[0] );
    }
    return k;
}

struct Asymptote
{
    double rp{ 0.0 };
    double v_infinity{ 0.0 };
    double right_ascension{ 0.0 };
    double declination{ 0.0 };
    double theta{ 0.0 };
    double nu{ 0.0 };
    bool incoming{ true };
};

[[nodiscard]] dyn::AsymptoteOrbit asymptote( const Asymptote& a )
{
    return dyn::AsymptoteOrbit{ .center = { .name = "Moon" },
                                .frame = { .name = "icrf" },
                                .direction =
                                    a.incoming ? dyn::AsymptoteDirection::Incoming : dyn::AsymptoteDirection::Outgoing,
                                .periapsis_radius = cfg::fixed( a.rp ),
                                .v_infinity = cfg::fixed( a.v_infinity ),
                                .right_ascension = cfg::fixed( a.right_ascension ),
                                .declination = cfg::fixed( a.declination ),
                                .b_plane_angle = cfg::fixed( a.theta ),
                                .true_anomaly = cfg::fixed( a.nu ) };
}

// The function at a state in ICRF about the body, in axes turned by `rows` at `rate` (none: ICRF's).
[[nodiscard]] double value_of(
    dyn::PointFunction f, const Vec6d& x, double mu, const Mat3d& rows = Mat3d::Identity(),
    const Mat3d& rate = Mat3d::Zero() )
{
    dyn::PointData data{};
    data.function = f;
    data.gm = mu;
    return dyn::point_value< double >( data, x, 0.0, 0.0, rows, rate, Vec6d::Zero() );
}

[[nodiscard]] double wrapped( double angle )
{
    return std::remainder( angle, 2.0 * pi );
}

[[nodiscard]] Vec3d direction( double right_ascension, double declination )
{
    return Vec3d{ std::cos( declination ) * std::cos( right_ascension ),
                  std::cos( declination ) * std::sin( right_ascension ), std::sin( declination ) };
}

TEST_CASE( "Hyperbolas: Keplerian states beyond e = 1 against CSPICE's conics (spec 0036 test 1)", "[conics]" )
{
    const Reference ref = reference();
    REQUIRE( ref.elements.size() == 24 );
    int hyperbolas = 0;
    for ( const ElementsRow& r : ref.elements )
    {
        const auto& el = r.elements;
        hyperbolas += el[1] > 1.0 ? 1 : 0;
        INFO( "a " << el[0] << " e " << el[1] << " nu " << el[5] );
        for ( const bool by_periapsis : { false, true } )
        {
            INFO( ( by_periapsis ? "periapsis_radius" : "semi_major_axis" ) );
            const Vec6d x = dyn::orbit_state( keplerian( el, by_periapsis ), r.mu );
            CHECK( ( x.head< 3 >() - r.state.head< 3 >() ).norm() <= 1e-12 * r.state.head< 3 >().norm() );
            CHECK( ( x.tail< 3 >() - r.state.tail< 3 >() ).norm() <= 1e-12 * r.state.tail< 3 >().norm() );
        }
        // The elements' functions read the state back: a negative beyond e = 1, the periapsis radius p / ( 1 + e ).
        const double rp = el[0] * ( 1.0 - el[1] );
        CHECK( std::abs( value_of( dyn::PointFunction::SemiMajorAxis, r.state, r.mu ) - el[0] ) <= 1e-11 * rp );
        CHECK( std::abs( value_of( dyn::PointFunction::Eccentricity, r.state, r.mu ) - el[1] ) <= 1e-12 );
        CHECK( std::abs( value_of( dyn::PointFunction::PerigeeRadius, r.state, r.mu ) - rp ) <= 1e-11 * rp );
        CHECK(
            std::abs( value_of( dyn::PointFunction::ApogeeRadius, r.state, r.mu ) - el[0] * ( 1.0 + el[1] ) ) <=
            1e-11 * std::abs( el[0] * ( 1.0 + el[1] ) ) );
        CHECK( std::abs( wrapped( value_of( dyn::PointFunction::Inclination, r.state, r.mu ) - el[2] ) ) <= 1e-12 );
        CHECK( std::abs( wrapped( value_of( dyn::PointFunction::Node, r.state, r.mu ) - el[3] ) ) <= 1e-12 );
        CHECK(
            std::abs( wrapped( value_of( dyn::PointFunction::ArgumentOfPerigee, r.state, r.mu ) - el[4] ) ) <= 1e-11 );
        CHECK( std::abs( wrapped( value_of( dyn::PointFunction::TrueAnomaly, r.state, r.mu ) - el[5] ) ) <= 1e-11 );
    }
    CHECK( hyperbolas >= 12 );
}

TEST_CASE( "Hyperbolas: the periapsis form through e = 1, the parabola's state by hand (spec 0036 test 1)", "[conics]" )
{
    // At e = 1: p = 2 r_p, r = p / ( 1 + cos nu ), v = sqrt( mu / p ) ( -sin nu, 1 + cos nu ) in the perifocal axes.
    const double rp = 7000.0;
    const double nu = 1.2;
    dyn::KeplerianOrbit parabola = keplerian( { 1.0, 1.0, 0.0, 0.0, 0.0, nu }, true );
    parabola.periapsis_radius = cfg::fixed( rp );
    const Vec6d s = dyn::orbit_state( parabola, mu_earth );
    const double p = 2.0 * rp;
    const double radius = p / ( 1.0 + std::cos( nu ) );
    const double speed = std::sqrt( mu_earth / p );
    const Vec6d expected{ radius * std::cos( nu ), radius * std::sin( nu ),          0.0,
                          -speed * std::sin( nu ), speed * ( 1.0 + std::cos( nu ) ), 0.0 };
    CHECK( ( s - expected ).norm() <= 1e-12 * rp );
    // Escape speed at every point.
    CHECK( std::abs( s.tail< 3 >().squaredNorm() - 2.0 * mu_earth / s.head< 3 >().norm() ) <= 1e-12 );
    // Either side of e = 1 the state moves by the eccentricity's step alone (no pole in this form).
    dyn::KeplerianOrbit below = parabola;
    below.eccentricity = cfg::fixed( 1.0 - 1e-9 );
    dyn::KeplerianOrbit above = parabola;
    above.eccentricity = cfg::fixed( 1.0 + 1e-9 );
    CHECK(
        ( dyn::orbit_state( above, mu_earth ) - dyn::orbit_state( below, mu_earth ) ).head< 3 >().norm() <= 1e-5 * rp );
}

// The partials by duals of each of the orbit's six values against central differences of `orbit_state`.
void check_partials( const dyn::OrbitDescription& orbit, double mu, const std::array< double, 6 >& steps )
{
    using D6 = lunorbit::math::Dual< double, lunorbit::math::Static< 6 > >;
    const lunorbit::Vec6< D6 > xd = dyn::orbit_state_of< D6 >(
        orbit, mu,
        []( const cfg::Adjustable<>& v, int j ) { return D6::variable( v.value, static_cast< std::size_t >( j ) ); } );
    const Vec6d x = dyn::orbit_state( orbit, mu );
    for ( int j = 0; j < 6; ++j )
    {
        const auto moved = [&]( double by )
        {
            return dyn::orbit_state_of< double >(
                orbit, mu, [&]( const cfg::Adjustable<>& v, int k ) { return v.value + ( k == j ? by : 0.0 ); } );
        };
        const auto h = steps[static_cast< std::size_t >( j )];
        const Vec6d differences = ( moved( h ) - moved( -h ) ) / ( 2.0 * h );
        Vec6d partials;
        for ( Eigen::Index k = 0; k < 6; ++k )
        {
            CHECK( xd[k].v == x[k] );
            partials[k] = xd[k].d[static_cast< std::size_t >( j )];
        }
        INFO( "column " << j << ": duals " << partials.transpose() << ", differences " << differences.transpose() );
        CHECK( ( partials.head< 3 >() - differences.head< 3 >() ).norm() <= 1e-7 * partials.head< 3 >().norm() + 1e-9 );
        CHECK(
            ( partials.tail< 3 >() - differences.tail< 3 >() ).norm() <= 1e-7 * partials.tail< 3 >().norm() + 1e-12 );
    }
}

TEST_CASE( "Hyperbolas: the forms' partials against central differences (spec 0036 test 1)", "[conics]" )
{
    const std::array< double, 6 > lengths{ 1e-3, 1e-7, 1e-7, 1e-7, 1e-7, 1e-7 };
    SECTION( "semi-major axis, beyond e = 1" )
    {
        check_partials( keplerian( { -8000.0, 1.6, 0.5, 1.0, 2.0, 0.7 }, false ), mu_earth, lengths );
    }
    SECTION( "periapsis radius: an ellipse, the parabola, a hyperbola" )
    {
        for ( const double e : { 0.4, 1.0, 1.3 } )
        {
            INFO( "e " << e );
            dyn::KeplerianOrbit k = keplerian( { 1.0, e, 1.2, -0.4, 0.9, -1.1 }, true );
            k.periapsis_radius = cfg::fixed( 6900.0 );
            check_partials( k, mu_earth, lengths );
        }
    }
    SECTION( "the asymptote's form, incoming and outgoing" )
    {
        const std::array< double, 6 > steps{ 1e-3, 1e-8, 1e-7, 1e-7, 1e-7, 1e-7 };
        check_partials(
            asymptote(
                { .rp = 1900.0,
                  .v_infinity = 0.8,
                  .right_ascension = 0.6,
                  .declination = -0.3,
                  .theta = 1.1,
                  .nu = -0.5,
                  .incoming = true } ),
            mu_moon, steps );
        check_partials(
            asymptote(
                { .rp = 1900.0,
                  .v_infinity = 0.8,
                  .right_ascension = 0.6,
                  .declination = -0.3,
                  .theta = 1.1,
                  .nu = 0.5,
                  .incoming = false } ),
            mu_moon, steps );
    }
}

TEST_CASE( "Hyperbolas: the asymptotes and the B-plane against mpmath (spec 0036 test 2)", "[conics]" )
{
    const Reference ref = reference();
    REQUIRE( ref.asymptotes.size() == 24 );
    for ( const AsymptoteRow& r : ref.asymptotes )
    {
        INFO( "c3 " << r.c3 << " e " << r.e );
        const dyn::Asymptotes< double > a =
            dyn::asymptotes( Vec3d{ r.state.head< 3 >() }, Vec3d{ r.state.tail< 3 >() }, r.mu );
        CHECK( std::abs( a.c3 - r.c3 ) <= 1e-13 * r.state.tail< 3 >().squaredNorm() );
        CHECK( std::abs( a.eccentricity - r.e ) <= 1e-13 * r.e );
        CHECK( ( a.incoming - r.incoming ).norm() <= 1e-13 );
        CHECK( ( a.outgoing - r.outgoing ).norm() <= 1e-13 );
        const double b = std::hypot( r.b_dot_t, r.b_dot_r );
        CHECK( std::abs( a.b_dot_t - r.b_dot_t ) <= 1e-12 * b );
        CHECK( std::abs( a.b_dot_r - r.b_dot_r ) <= 1e-12 * b );
        // The same as the functions, in ICRF's axes.
        using F = dyn::PointFunction;
        CHECK( std::abs( value_of( F::C3, r.state, r.mu ) - r.c3 ) <= 1e-13 * r.state.tail< 3 >().squaredNorm() );
        CHECK( std::abs( value_of( F::VInfinity, r.state, r.mu ) - std::sqrt( r.c3 ) ) <= 1e-12 * std::sqrt( r.c3 ) );
        CHECK( std::abs( value_of( F::BDotT, r.state, r.mu ) - r.b_dot_t ) <= 1e-12 * b );
        CHECK( std::abs( value_of( F::BDotR, r.state, r.mu ) - r.b_dot_r ) <= 1e-12 * b );
        CHECK(
            std::abs( wrapped(
                value_of( F::IncomingRightAscension, r.state, r.mu ) - std::atan2( r.incoming[1], r.incoming[0] ) ) ) <=
            1e-12 );
        CHECK( std::abs( value_of( F::IncomingDeclination, r.state, r.mu ) - std::asin( r.incoming[2] ) ) <= 1e-12 );
        CHECK(
            std::abs( wrapped(
                value_of( F::OutgoingRightAscension, r.state, r.mu ) - std::atan2( r.outgoing[1], r.outgoing[0] ) ) ) <=
            1e-12 );
        CHECK( std::abs( value_of( F::OutgoingDeclination, r.state, r.mu ) - std::asin( r.outgoing[2] ) ) <= 1e-12 );
        // The semi-major axis -mu / C3.
        CHECK( std::abs( value_of( F::SemiMajorAxis, r.state, r.mu ) + r.mu / r.c3 ) <= 1e-11 * r.mu / r.c3 );
    }
}

TEST_CASE( "Hyperbolas: the asymptote's form read back by the functions (spec 0036 test 2)", "[conics]" )
{
    const std::array cases{
        Asymptote{ .rp = 1838.0,
                   .v_infinity = 0.9,
                   .right_ascension = 0.5,
                   .declination = -0.2,
                   .theta = 0.0,
                   .nu = 0.0,
                   .incoming = true },
        Asymptote{ .rp = 1838.0,
                   .v_infinity = 0.9,
                   .right_ascension = 0.5,
                   .declination = -0.2,
                   .theta = 2.0,
                   .nu = -1.4,
                   .incoming = true },
        Asymptote{ .rp = 2500.0,
                   .v_infinity = 2.1,
                   .right_ascension = -2.8,
                   .declination = 1.1,
                   .theta = -1.0,
                   .nu = 0.8,
                   .incoming = true },
        Asymptote{ .rp = 1838.0,
                   .v_infinity = 0.9,
                   .right_ascension = 0.5,
                   .declination = -0.2,
                   .theta = 0.0,
                   .nu = 0.0,
                   .incoming = false },
        Asymptote{ .rp = 1900.0,
                   .v_infinity = 0.4,
                   .right_ascension = 3.0,
                   .declination = 0.6,
                   .theta = 2.9,
                   .nu = 1.5,
                   .incoming = false },
        Asymptote{ .rp = 4000.0,
                   .v_infinity = 3.0,
                   .right_ascension = -0.1,
                   .declination = -1.3,
                   .theta = -2.2,
                   .nu = -0.3,
                   .incoming = false },
    };
    using F = dyn::PointFunction;
    for ( const Asymptote& c : cases )
    {
        INFO(
            "rp " << c.rp << " v_inf " << c.v_infinity << " theta " << c.theta << " nu " << c.nu
                  << ( c.incoming ? " incoming" : " outgoing" ) );
        const Vec6d x = dyn::orbit_state( asymptote( c ), mu_moon );
        const Vec3d r = x.head< 3 >();
        const Vec3d v = x.tail< 3 >();
        // (1): C3 = v_inf^2, e = 1 + r_p v_inf^2 / mu, b.
        const double c3 = c.v_infinity * c.v_infinity;
        const double e = 1.0 + c.rp * c3 / mu_moon;
        const double b = c.rp * std::sqrt( 1.0 + 2.0 * mu_moon / ( c.rp * c3 ) );
        CHECK( std::abs( value_of( F::C3, x, mu_moon ) - c3 ) <= 1e-13 * v.squaredNorm() );
        CHECK( std::abs( value_of( F::Eccentricity, x, mu_moon ) - e ) <= 1e-13 * e );
        CHECK( std::abs( value_of( F::PerigeeRadius, x, mu_moon ) - c.rp ) <= 1e-12 * c.rp );
        CHECK( std::abs( wrapped( value_of( F::TrueAnomaly, x, mu_moon ) - c.nu ) ) <= 1e-12 );
        if ( c.nu == 0.0 )
        {
            CHECK( std::abs( r.norm() - c.rp ) <= 1e-12 * c.rp );
            CHECK( std::abs( r.dot( v ) ) <= 1e-12 * r.norm() * v.norm() );
        }
        // The direction given is the asymptote's of its side.
        const Vec3d s = direction( c.right_ascension, c.declination );
        const dyn::Asymptotes< double > a = dyn::asymptotes( r, v, mu_moon );
        CHECK( ( ( c.incoming ? a.incoming : a.outgoing ) - s ).norm() <= 1e-13 );
        CHECK(
            std::abs( wrapped(
                value_of( c.incoming ? F::IncomingRightAscension : F::OutgoingRightAscension, x, mu_moon ) -
                c.right_ascension ) ) <= 1e-12 );
        CHECK(
            std::abs(
                value_of( c.incoming ? F::IncomingDeclination : F::OutgoingDeclination, x, mu_moon ) -
                c.declination ) <= 1e-12 );
        // (2): B = b ( cos theta T + sin theta R ) on the side's asymptote, B = b ( S x h ) for either.
        const Vec3d h = r.cross( v ).normalized();
        const Vec3d t = s.cross( Vec3d::UnitZ() ).normalized();
        const Vec3d rr = s.cross( t );
        const Vec3d expected = b * ( std::cos( c.theta ) * t + std::sin( c.theta ) * rr );
        CHECK( ( b * s.cross( h ) - expected ).norm() <= 1e-12 * b );
        if ( c.incoming )
        {
            CHECK( std::abs( value_of( F::BDotT, x, mu_moon ) - b * std::cos( c.theta ) ) <= 1e-12 * b );
            CHECK( std::abs( value_of( F::BDotR, x, mu_moon ) - b * std::sin( c.theta ) ) <= 1e-12 * b );
        }
    }
}

TEST_CASE( "Hyperbolas: C3, v_infinity and the flight path angle by their closed forms (spec 0036 test 3)", "[conics]" )
{
    using F = dyn::PointFunction;
    const Reference ref = reference();
    // Bound and unbound states: C3 = v^2 - 2 mu / r, v_infinity its root (not finite where bound), the flight path
    // angle asin( r . v / ( r v ) ).
    std::vector< std::pair< Vec6d, double > > states;
    states.reserve( ref.elements.size() );
    for ( const ElementsRow& r : ref.elements )
    {
        states.emplace_back( r.state, r.mu );
    }
    int bound = 0;
    for ( const auto& [x, mu] : states )
    {
        const Vec3d r = x.head< 3 >();
        const Vec3d v = x.tail< 3 >();
        const double c3 = v.squaredNorm() - 2.0 * mu / r.norm();
        CHECK( std::abs( value_of( F::C3, x, mu ) - c3 ) <= 1e-14 * v.squaredNorm() );
        if ( c3 > 0.0 )
        {
            CHECK( std::abs( value_of( F::VInfinity, x, mu ) - std::sqrt( c3 ) ) <= 1e-13 * std::sqrt( c3 ) );
        }
        else
        {
            ++bound;
            CHECK( !std::isfinite( value_of( F::VInfinity, x, mu ) ) );
            for ( const F f : { F::BDotR, F::BDotT, F::IncomingRightAscension, F::IncomingDeclination,
                                F::OutgoingRightAscension, F::OutgoingDeclination } )
            {
                CHECK( dyn::needs_hyperbola( f ) );
                CHECK( !std::isfinite( value_of( f, x, mu ) ) );
            }
        }
        const double gamma = std::asin( r.dot( v ) / ( r.norm() * v.norm() ) );
        CHECK( std::abs( value_of( F::FlightPathAngle, x, mu ) - gamma ) <= 1e-14 );
        // In turning axes ( a body's body-fixed ones turning at 1e-4 rad/s about z, at 0.7 rad ) the components'
        // (spec 0032 section 10.2): asin( ( x vx + y vy + z vz ) / ( |r| |v| ) ) of the functions x to vz there.
        const double w = 1e-4;
        const double phi = 0.7;
        Mat3d rows;
        rows << std::cos( phi ), std::sin( phi ), 0.0, -std::sin( phi ), std::cos( phi ), 0.0, 0.0, 0.0, 1.0;
        Mat3d rate;
        rate << -std::sin( phi ), std::cos( phi ), 0.0, -std::cos( phi ), -std::sin( phi ), 0.0, 0.0, 0.0, 0.0;
        rate *= w;
        Vec3d rt;
        Vec3d vt;
        const std::array< F, 3 > positions{ F::X, F::Y, F::Z };
        const std::array< F, 3 > velocities{ F::Vx, F::Vy, F::Vz };
        for ( std::size_t k = 0; k < 3; ++k )
        {
            rt[static_cast< Eigen::Index >( k )] = value_of( positions[k], x, mu, rows, rate );
            vt[static_cast< Eigen::Index >( k )] = value_of( velocities[k], x, mu, rows, rate );
        }
        const double turning = std::asin( rt.dot( vt ) / ( rt.norm() * vt.norm() ) );
        CHECK( std::abs( value_of( F::FlightPathAngle, x, mu, rows, rate ) - turning ) <= 1e-14 );
        CHECK( std::abs( turning - gamma ) > 1e-6 ); // the axes' rate counts
    }
    CHECK( bound >= 4 );
}

TEST_CASE( "Hyperbolas: the forms' checks (spec 0036 section 2)", "[conics]" )
{
    const auto errors = []( const dyn::OrbitDescription& orbit )
    {
        std::vector< lunorbit::Error > out;
        dyn::detail::trajectory_impl::check_orbit_form( orbit, "o", out );
        std::vector< std::string > text;
        text.reserve( out.size() );
        for ( const lunorbit::Error& e : out )
        {
            text.push_back( e.path + ": " + e.message );
        }
        return text;
    };
    using V = std::vector< std::string >;
    const std::array< double, 6 > ellipse{ 7000.0, 0.1, 0.5, 0.0, 0.0, 0.0 };
    CHECK( errors( keplerian( ellipse, false ) ).empty() );
    CHECK( errors( keplerian( ellipse, true ) ).empty() );
    CHECK( errors( keplerian( { -7000.0, 1.5, 0.5, 0.0, 0.0, 2.0 }, false ) ).empty() );
    dyn::KeplerianOrbit both = keplerian( ellipse, false );
    both.periapsis_radius = cfg::fixed( 6300.0 );
    CHECK( errors( both ) == V{ "o: 'semi_major_axis' and 'periapsis_radius' both given: one of the two" } );
    dyn::KeplerianOrbit neither = keplerian( ellipse, false );
    neither.semi_major_axis.reset();
    CHECK( errors( neither ) == V{ "o: give 'semi_major_axis' or 'periapsis_radius'" } );
    CHECK(
        errors( keplerian( { 7000.0, 1.0, 0.5, 0.0, 0.0, 0.0 }, false ) ) ==
        V{ "o.semi_major_axis: a parabola has no semi-major axis: give 'periapsis_radius'" } );
    CHECK(
        errors( keplerian( { 7000.0, 1.5, 0.5, 0.0, 0.0, 0.0 }, false ) ) ==
        V{ "o.semi_major_axis: a hyperbola's semi_major_axis is negative, a = -mu / v_infinity^2 (e 1.5)" } );
    CHECK(
        errors( keplerian( { -7000.0, 0.5, 0.5, 0.0, 0.0, 0.0 }, false ) ) ==
        V{ "o.semi_major_axis: an ellipse's semi_major_axis is positive (e 0.5)" } );
    // The true anomaly inside the asymptotes, 1 + e cos nu > 0: acos( -1 / 1.5 ) = 131.81 deg.
    CHECK(
        errors( keplerian( { -7000.0, 1.5, 0.5, 0.0, 0.0, 2.4 }, false ) ) ==
        V{ "o.true_anomaly: the true anomaly is beyond the asymptotes: within +-131.81 deg for e 1.5" } );
    dyn::KeplerianOrbit beyond = keplerian( { 1.0, 1.5, 0.5, 0.0, 0.0, -2.4 }, true );
    beyond.periapsis_radius = cfg::fixed( 7000.0 );
    CHECK(
        errors( beyond ) ==
        V{ "o.true_anomaly: the true anomaly is beyond the asymptotes: within +-131.81 deg for e 1.5" } );
    // The asymptote along its axes' pole.
    CHECK( errors( asymptote( { .rp = 1838.0, .v_infinity = 0.9, .declination = 0.3 } ) ).empty() );
    CHECK(
        errors( asymptote( { .rp = 1838.0, .v_infinity = 0.9, .declination = pi / 2.0 } ) ) ==
        V{ "o.declination: the asymptote is along its axes' pole: the B-plane's T (S x z) is not defined there" } );
}

} // namespace
} // namespace lunorbit_unity_id
