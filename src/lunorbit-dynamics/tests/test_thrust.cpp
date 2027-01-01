// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Spec 0027 increment 2: thrusters, and the thrust term with its mass flow, on seven components. A model of the Earth's
// point mass and J2 with a thrust term, 500 km and 51.6 degrees, 120 kg, a thruster of 1 N at 220 s; a burn of ten
// minutes from 30 minutes after t0 (the segment between two boundaries whose thrust parameters are not zero).
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <numbers>
#include <print>
#include <sstream>
#include <string>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/model_config.hpp"
#include "lunorbit/dynamics/host/segments.hpp"
#include "lunorbit/dynamics/thrust.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/host/dynamic.hpp"
#include "lunorbit/math/host/variables.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/host/epoch_text.hpp"

namespace lunorbit_unity_id
{

namespace
{

namespace dyn = lunorbit::dynamics;
namespace tf = lunorbit::time_frames;
using lunorbit::Vec;
using lunorbit::Vec3;
using lunorbit::Vec3d;
using Tdb = tf::Epoch< tf::TimeScale::TDB >;
using Global = lunorbit::math::Dual< double, lunorbit::math::Dynamic >;
using Variables = lunorbit::ad::Variables<>;
using Vec7d = Vec< double, 7 >;
using namespace tf::literals;

constexpr double isp = 220.0;
constexpr double m0 = 120.0;
constexpr double g0 = 9.80665e-3; // km/s^2

// The arcs' start.
Tdb epoch0()
{
    return tf::parse_epoch< tf::TimeScale::TDB >( "2026-01-01T00:00:00 TDB" ).value();
}

// The model: point mass and J2, a thrust term in RTN (FR, FT, FN) or in ICRF (Fx, Fy, Fz), the spacecraft's mass and
// thruster.
dyn::ModelDescription thrust_description( bool inertial )
{
    dyn::ModelDescription d;
    d.bodies = { { .name = "Earth", .naif_id = 399, .gm = 398600.4415, .radius = 6378.1363, .j2 = 1.0826359e-3 } };
    d.spacecraft =
        dyn::SpacecraftDescription{ .mass = m0,
                                    .thrusters = { { .name = "main", .thrust = 1e-3, .specific_impulse = isp } } };
    dyn::Thrust thrust{ .body = "Earth", .thruster = "main" };
    if ( inertial )
    {
        d.parameters = { { .name = "Fx", .value = 0.0 },
                         { .name = "Fy", .value = 0.0 },
                         { .name = "Fz", .value = 0.0 } };
        thrust.x = "Fx";
        thrust.y = "Fy";
        thrust.z = "Fz";
    }
    else
    {
        d.parameters = { { .name = "FR", .value = 0.0 },
                         { .name = "FT", .value = 0.0 },
                         { .name = "FN", .value = 0.0 } };
        thrust.radial = "FR";
        thrust.along_track = "FT";
        thrust.cross_track = "FN";
    }
    d.dynamics = { .name = "Thrust",
                   .center = "Earth",
                   .forces = { dyn::PointMass{ .body = "Earth" }, dyn::ZonalJ2{ .body = "Earth" }, thrust } };
    return d;
}

// 500 km, circular, 51.6 degrees, with the mass.
Vec7d start()
{
    const double r = 6378.137 + 500.0;
    const double v = std::sqrt( 398600.4415 / r );
    const double inc = 51.6 * std::numbers::pi / 180.0;
    Vec7d x;
    x << r, 0.0, 0.0, 0.0, v * std::cos( inc ), v * std::sin( inc ), m0;
    return x;
}

dyn::Options tight()
{
    return { .rtol = 1e-13, .atol = 1e-13 };
}

dyn::Options fixed_steps()
{
    return { .rtol = 1.0, .atol = 1.0, .h_max = 30.0, .h_initial = 30.0 };
}

// The arc through a burn of thrust f [kN] over [on, off], to t1: three segments, the thrust in the middle one.
dyn::SegmentedArc< lunorbit::math::Dynamic, false, 7 > burn_arc(
    const dyn::Model& model, const Vec< Global, 7 >& x0, const Vec3< Global >& f, const Tdb& on, const Tdb& off,
    const Tdb& t1, const dyn::Options& options )
{
    const std::vector< Global > coast( 3, Global{ 0.0 } );
    const std::vector< std::vector< Global > > p{ coast, { f[0], f[1], f[2] }, coast };
    const std::vector< Tdb > boundaries{ on, off };
    return dyn::propagate_segments( model, epoch0(), x0, p, boundaries, t1, options ).value();
}

Vec< Global, 7 > constant( const Vec7d& x )
{
    Vec< Global, 7 > out;
    for ( int i = 0; i < 7; ++i )
    {
        out[i] = Global{ x[i] };
    }
    return out;
}

Vec7d values( const Vec< Global, 7 >& x )
{
    Vec7d out;
    for ( int i = 0; i < 7; ++i )
    {
        out[i] = x[i].v;
    }
    return out;
}

Vec7d burn_end(
    const dyn::Model& model, const Vec7d& x0, const Vec3d& f, const Tdb& on, const Tdb& off, const Tdb& t1,
    const dyn::Options& options )
{
    const Vec3< Global > fg{ Global{ f[0] }, Global{ f[1] }, Global{ f[2] } };
    return values( burn_arc( model, constant( x0 ), fg, on, off, t1, options ).state( t1 ).value() );
}

} // namespace

TEST_CASE( "A burn's mass against the closed form (spec 0027 test 4)", "[thrust][mass][spec0027]" )
{
    const Tdb t0 = epoch0();
    const dyn::Model model = dyn::build( thrust_description( false ) ).value();
    const Tdb on = t0 + 30_min;
    const Tdb off = on + 10_min;
    const Tdb t1 = t0 + 2_h;
    const Vec3< Global > f{ Global{ 0.0 }, Global{ 1e-3 }, Global{ 0.0 } }; // 1 N along-track
    const auto arc = burn_arc( model, constant( start() ), f, on, off, t1, tight() );
    const double spent = 1e-3 * 600.0 / ( g0 * isp );
    UNSCOPED_INFO( "propellant " << spent << " kg" );
    CHECK( arc.state( on ).value()[6].v == m0 );
    CHECK( std::abs( arc.state( off ).value()[6].v - ( m0 - spent ) ) < 1e-12 );
    CHECK( std::abs( arc.state( on + 5_min ).value()[6].v - ( m0 - spent / 2.0 ) ) < 1e-12 );
    CHECK( arc.state( t1 ).value()[6].v == arc.state( off ).value()[6].v );
    // The flow is the model's: a thrust of zero moves nothing.
    const Vec3< Global > none{ Global{ 0.0 }, Global{ 0.0 }, Global{ 0.0 } };
    CHECK( burn_arc( model, constant( start() ), none, on, off, t1, tight() ).state( t1 ).value()[6].v == m0 );
}

TEST_CASE( "A burn's arc against an independent integration (spec 0027 test 5)", "[thrust][mass][spec0027]" )
{
    const Tdb t0 = epoch0();
    std::ifstream in( LUNORBIT_THRUST_REFERENCE_PATH );
    REQUIRE( in );
    std::string line;
    int cases = 0;
    while ( std::getline( in, line ) )
    {
        if ( line.empty() || line[0] == '#' )
        {
            continue;
        }
        std::istringstream row( line );
        std::string name;
        std::string frame;
        double on_s = 0.0;
        double off_s = 0.0;
        double end_s = 0.0;
        double isp_s = 0.0;
        Vec3d f;
        Vec7d x0;
        Vec7d expected;
        row >> name >> frame >> on_s >> off_s >> end_s >> isp_s >> f[0] >> f[1] >> f[2];
        for ( int i = 0; i < 7; ++i )
        {
            row >> x0[i];
        }
        for ( int i = 0; i < 7; ++i )
        {
            row >> expected[i];
        }
        REQUIRE( row );
        CHECK( isp_s == isp );
        const dyn::Model model = dyn::build( thrust_description( frame == "icrf" ) ).value();
        const Vec7d x = burn_end(
            model, x0, f, t0 + tf::Duration::from_seconds( static_cast< long >( on_s ) ),
            t0 + tf::Duration::from_seconds( static_cast< long >( off_s ) ),
            t0 + tf::Duration::from_seconds( static_cast< long >( end_s ) ), tight() );
        const double position = ( x.head< 3 >() - expected.head< 3 >() ).norm() * 1e6;             // mm
        const double velocity = ( x.segment< 3 >( 3 ) - expected.segment< 3 >( 3 ) ).norm() * 1e9; // um/s
        UNSCOPED_INFO(
            name << ": position " << position << " mm, velocity " << velocity << " um/s, mass " << x[6] - expected[6]
                 << " kg" );
        CHECK( position < 1.0 );
        CHECK( std::abs( x[6] - expected[6] ) < 1e-12 );
        ++cases;
    }
    CHECK( cases == 3 );
}

TEST_CASE( "The thrust's partials against central differences (spec 0027 test 6)", "[thrust][mass][spec0027]" )
{
    const Tdb t0 = epoch0();
    const Tdb on = t0 + 30_min;
    const Tdb off = on + 10_min;
    const Tdb t1 = t0 + 2_h;
    for ( const bool inertial : { false, true } )
    {
        INFO( ( inertial ? "icrf" : "rtn" ) );
        const dyn::Model model = dyn::build( thrust_description( inertial ) ).value();
        const Vec3d f = inertial ? Vec3d{ 3e-4, 8e-4, -2e-4 } : Vec3d{ 2e-4, 8e-4, -3e-4 };
        const Vec7d x0 = start();
        Variables vars;
        const auto x = vars.add( "x0", x0 );
        const auto fg = vars.add( "F", f );
        const auto end = burn_arc( model, x, fg, on, off, t1, fixed_steps() ).state( t1 ).value();
        const Eigen::MatrixXd phi = vars.at( end, "x0" ).value();
        const Eigen::MatrixXd psi = vars.at( end, "F" ).value();
        // 10 m, 1 cm/s, 0.02 kg.
        const std::array< double, 7 > h{ 1e-2, 1e-2, 1e-2, 1e-5, 1e-5, 1e-5, 0.02 };
        double worst = 0.0;
        for ( int j = 0; j < 7; ++j )
        {
            Vec7d up = x0;
            Vec7d down = x0;
            up[j] += h[static_cast< std::size_t >( j )];
            down[j] -= h[static_cast< std::size_t >( j )];
            const Vec7d difference = ( burn_end( model, up, f, on, off, t1, fixed_steps() ) -
                                       burn_end( model, down, f, on, off, t1, fixed_steps() ) ) /
                                     ( 2.0 * h[static_cast< std::size_t >( j )] );
            const double e = ( phi.col( j ) - difference ).norm() / difference.norm();
            UNSCOPED_INFO( "x0 column " << j << ": relative error " << e );
            worst = std::max( worst, e );
        }
        CHECK( worst < 1e-6 );
        // 1 mN: the mass flow's |F| curves most in the small components, so the differences' truncation goes as h^2
        // (1.2e-6 and 2.2e-6 of F_R and F_N in RTN at 10 mN, 2e-8 at 1 mN; round-off from 0.3 mN).
        for ( int j = 0; j < 3; ++j )
        {
            const double hf = 1e-6;
            Vec3d up = f;
            Vec3d down = f;
            up[j] += hf;
            down[j] -= hf;
            const Vec7d difference = ( burn_end( model, x0, up, on, off, t1, fixed_steps() ) -
                                       burn_end( model, x0, down, on, off, t1, fixed_steps() ) ) /
                                     ( 2.0 * hf );
            const double e = ( psi.col( j ) - difference ).norm() / difference.norm();
            UNSCOPED_INFO( "F column " << j << ": relative error " << e );
            CHECK( e < 1e-6 );
        }
        CHECK( phi( 6, 6 ) == 1.0 ); // the flow does not depend on the mass
    }
}

TEST_CASE( "The impulse as a short burn's limit (spec 0027 test 7)", "[thrust][impulse][mass][spec0027]" )
{
    const Tdb t0 = epoch0();
    const double dv = 1e-3; // 1 m/s
    const double ratio = std::exp( -dv / ( g0 * isp ) );
    const Tdb middle = t0 + 35_min;
    const Tdb t1 = t0 + 2_h;
    for ( const bool inertial : { false, true } )
    {
        INFO( ( inertial ? "icrf" : "rtn" ) );
        const dyn::Model model = dyn::build( thrust_description( inertial ) ).value();
        const Vec3d u = inertial ? Vec3d{ 0.3, 0.8, -0.2 }.normalized() : Vec3d{ 0.0, 1.0, 0.0 };
        const Vec3< Global > dv_g{ Global{ dv * u[0] }, Global{ dv * u[1] }, Global{ dv * u[2] } };
        const std::vector< dyn::Impulse< lunorbit::math::Dynamic > > impulse{
            { .boundary = 0, .delta_v = dv_g, .rtn = !inertial, .mass_ratio = Global{ ratio } }
        };
        const std::vector< Global > coast( 3, Global{ 0.0 } );
        const std::vector< std::vector< Global > > p{ coast, coast };
        const std::vector< Tdb > at{ middle };
        const Vec7d jump = values(
            dyn::propagate_segments( model, t0, constant( start() ), p, at, t1, tight(), impulse )
                .value()
                .state( t1 )
                .value() );
        std::vector< double > differences;
        for ( const long seconds : { 600L, 60L, 6L } )
        {
            // The thrust that gives dv over the burn by the rocket equation (spec 0027 increment 3).
            const double thrust = g0 * isp * m0 * ( 1.0 - ratio ) / static_cast< double >( seconds );
            const Tdb on = middle - tf::Duration::from_seconds( seconds / 2 );
            const Tdb off = middle + tf::Duration::from_seconds( seconds / 2 );
            const Vec7d x = burn_end( model, start(), Vec3d{ thrust * u }, on, off, t1, tight() );
            const double d = ( x.head< 3 >() - jump.head< 3 >() ).norm() * 1e3;
            UNSCOPED_INFO( seconds << " s burn against the impulse: " << d << " m, mass " << x[6] - jump[6] << " kg" );
            CHECK( std::abs( x[6] - jump[6] ) < 1e-12 );
            differences.push_back( d );
        }
        // Second order in the burn's length: a tenth of the length, a hundredth of the difference.
        CHECK( differences[1] / differences[0] < 0.02 );
        CHECK( differences[1] / differences[0] > 0.005 );
        CHECK( differences[2] / differences[1] < 0.02 );
        CHECK( differences[2] / differences[1] > 0.005 );
    }
}

TEST_CASE( "Thrust terms and thrusters in model files, and their refusals", "[thrust][model_config][spec0027]" )
{
    const auto error = []( const dyn::ModelDescription& m )
    {
        const auto built = dyn::build( m );
        REQUIRE( !built );
        return built.error().path + ": " + built.error().message;
    };
    const auto thrust_of = []( dyn::ModelDescription& m ) -> dyn::Thrust&
    { return std::get< dyn::Thrust >( m.dynamics.forces[2] ); };
    {
        auto m = thrust_description( false );
        thrust_of( m ).x = "FR";
        CHECK( error( m ) == "dynamics.forces[2]: thrust has components in RTN and in ICRF: one frame" );
    }
    {
        auto m = thrust_description( false );
        thrust_of( m ).radial.clear();
        thrust_of( m ).along_track.clear();
        thrust_of( m ).cross_track.clear();
        CHECK(
            error( m ) == "dynamics.forces[2]: thrust needs components: radial, along_track and cross_track (RTN), or "
                          "x, y and z (ICRF)" );
    }
    {
        auto m = thrust_description( false );
        thrust_of( m ).along_track = "F";
        CHECK( error( m ) == "dynamics.forces[2].along_track: unknown parameter 'F'" );
    }
    {
        auto m = thrust_description( false );
        thrust_of( m ).thruster = "aux";
        CHECK( error( m ) == "dynamics.forces[2].thruster: the spacecraft has no thruster 'aux'" );
        thrust_of( m ).thruster.clear();
        CHECK( error( m ) == "dynamics.forces[2].thruster: thrust needs a thruster of the spacecraft" );
        thrust_of( m ).thruster = "main";
        thrust_of( m ).specific_impulse = 300.0;
        CHECK(
            error( m ) ==
            "dynamics.forces[2].specific_impulse: thrust gives a specific_impulse beside the spacecraft: name its "
            "thruster" );
    }
    {
        auto m = thrust_description( false );
        m.spacecraft.reset();
        CHECK( error( m ) == "dynamics.forces[2].thruster: thruster 'main': the model has no spacecraft to have it" );
        thrust_of( m ).thruster.clear();
        thrust_of( m ).mass = m0;
        CHECK(
            error( m ) ==
            "dynamics.forces[2].specific_impulse: thrust needs a positive specific_impulse (or a spacecraft's "
            "thruster)" );
        thrust_of( m ).specific_impulse = isp;
        CHECK( dyn::build( m ).has_value() ); // the term's own, without a spacecraft
    }
    {
        auto m = thrust_description( false );
        m.spacecraft =
            dyn::SpacecraftDescription{ .mass = m0,
                                        .thrusters = { { .name = "main", .thrust = 1e-3, .specific_impulse = isp },
                                                       { .name = "main", .thrust = 1e-3, .specific_impulse = isp } } };
        CHECK( error( m ) == "spacecraft.thrusters[1].name: duplicate name 'main'" );
        m.spacecraft =
            dyn::SpacecraftDescription{ .mass = m0,
                                        .thrusters = { { .name = "main", .thrust = 1e-3, .specific_impulse = 0.0 } } };
        CHECK( error( m ) == "spacecraft.thrusters[0].specific_impulse: specific_impulse must be positive" );
    }
    // The file: units of force and time, written and read back alike; the built model keeps the term's specific
    // impulse and mass in place of the spacecraft's thruster.
    const std::string text = dyn::write_model( thrust_description( true ) );
    CHECK( text.contains( "type: thrust" ) );
    const auto again = dyn::read_model( text );
    REQUIRE( again );
    CHECK( dyn::write_model( *again ) == text );
    const std::string yaml = R"(schema_version: 1
bodies:
  - name: Earth
    naif_id: 399
    gm: 398600.4415 km^3/s^2
    radius: 6378.1363 km
parameters:
  - name: FT
    value: 0.001
spacecraft:
  mass: 120 kg
  thrusters:
    - name: main
      thrust: 1 N
      specific_impulse: 220 s
dynamics:
  center: Earth
  forces:
    - type: point_mass
      body: Earth
    - type: thrust
      body: Earth
      thruster: main
      along_track: FT
)";
    const auto read = dyn::read_model( yaml );
    REQUIRE( read );
    REQUIRE( read->spacecraft );
    CHECK( read->spacecraft.value_or( dyn::SpacecraftDescription{} ).thrusters.at( 0 ).thrust == 1e-3 ); // kN
    const auto built = dyn::build( *read );
    REQUIRE( built );
    const auto& term = std::get< dyn::Thrust >( built->description().dynamics.forces[1] );
    CHECK( term.specific_impulse == isp );
    CHECK( term.mass == m0 );
    CHECK( term.thruster.empty() );
}

// ------------------------------------------------------------------------------------------------------------------
// Spec 0027 revision 2, test 10: the mass under thrust in closed form on six components, against the seventh component.

namespace
{

// The thrust model with the spacecraft's mass as the parameter "mass" (spec 0026), which the closed form needs.
dyn::ModelDescription with_mass_parameter( dyn::ModelDescription d )
{
    d.parameters.push_back( { .name = "mass", .value = m0 } );
    dyn::SpacecraftDescription spacecraft = d.spacecraft.value_or( dyn::SpacecraftDescription{} );
    spacecraft.mass_parameter = "mass";
    d.spacecraft = spacecraft;
    return d;
}

// A burn arc in pieces: the thrust's level in each (0: a coast), an impulse at one boundary.
struct Pieces
{
    std::vector< Tdb > boundaries;
    std::vector< double > levels;
};

Pieces pieces( const Tdb& t0 )
{
    // A burn of 10 minutes from 30 minutes, at half, full and half thrust; an impulse at 50 minutes; a second burn of
    // 5 minutes at full thrust from 70 minutes; the arc ends at 2 hours.
    return Pieces{ .boundaries = { t0 + 30_min, t0 + 33_min, t0 + 37_min, t0 + 40_min, t0 + 50_min, t0 + 70_min,
                                   t0 + 75_min },
                   .levels = { 0.0, 0.5, 1.0, 0.5, 0.0, 0.0, 1.0, 0.0 } };
}

// The parameter values of each piece, in the model's order (the three thrust components, then "mass").
std::vector< std::vector< Global > > piece_values( const Pieces& arc, const Vec3< Global >& f, const Global& mass )
{
    std::vector< std::vector< Global > > out;
    out.reserve( arc.levels.size() );
    for ( const double level : arc.levels )
    {
        out.push_back( { Global{ level } * f[0], Global{ level } * f[1], Global{ level } * f[2], mass } );
    }
    return out;
}

} // namespace

TEST_CASE( "The mass in closed form against the seventh component (spec 0027 test 10)", "[thrust][mass][spec0027]" )
{
    const Tdb t0 = epoch0();
    const Tdb t1 = t0 + 2_h;
    const Pieces arc = pieces( t0 );
    for ( const bool inertial : { false, true } )
    {
        INFO( ( inertial ? "icrf" : "rtn" ) );
        const dyn::Model model = dyn::build( with_mass_parameter( thrust_description( inertial ) ) ).value();
        const Vec3d f_value = inertial ? Vec3d{ 3e-4, 8e-4, -2e-4 } : Vec3d{ 2e-4, 8e-4, -3e-4 };
        Variables vars;
        const auto x = vars.add( "x0", start().head< 6 >().eval() );
        const auto f = vars.add( "F", f_value );
        const auto mass = vars.add( "mass", m0 );
        const auto p = piece_values( arc, f, mass );
        // An impulse at 50 minutes that spends 0.5 % of the mass.
        const std::vector< dyn::Impulse< lunorbit::math::Dynamic > > impulse{
            { .boundary = 4,
              .delta_v = Vec3< Global >{ Global{ 0.0 }, Global{ 1e-4 }, Global{ 0.0 } },
              .rtn = true,
              .mass_ratio = Global{ 0.995 } }
        };
        const auto six = dyn::propagate_segments( model, t0, x, p, arc.boundaries, t1, fixed_steps(), impulse ).value();
        Vec< Global, 7 > x7;
        for ( int i = 0; i < 6; ++i )
        {
            x7[i] = x[i];
        }
        x7[6] = mass;
        const auto seven =
            dyn::propagate_segments( model, t0, x7, p, arc.boundaries, t1, fixed_steps(), impulse ).value();

        double position = 0.0;
        double mass_error = 0.0;
        double columns = 0.0;
        for ( const Tdb t : { t0 + 35_min, t0 + 45_min, t0 + 72_min, t1 } )
        {
            const auto a = six.state( t ).value();
            const auto b = seven.state( t ).value();
            for ( int i = 0; i < 3; ++i )
            {
                position = std::max( position, std::abs( a[i].v - b[i].v ) );
            }
            const Global m6 = mass * six.relative_mass_at( t );
            mass_error = std::max( mass_error, std::abs( m6.v - b[6].v ) );
            const Eigen::MatrixXd ja = vars.at( a, { "x0", "F", "mass" } ).value();
            const Eigen::MatrixXd jb = vars.at( b.head< 6 >().eval(), { "x0", "F", "mass" } ).value();
            for ( Eigen::Index j = 0; j < ja.cols(); ++j )
            {
                columns = std::max( columns, ( ja.col( j ) - jb.col( j ) ).norm() / jb.col( j ).norm() );
            }
        }
        UNSCOPED_INFO( "position " << position * 1e6 << " mm, mass " << mass_error << " kg, columns " << columns );
        CHECK( position < 1e-9 );    // 1 um
        CHECK( mass_error < 1e-12 ); // kg
        CHECK( columns < 1e-9 );
        // The thrust's spent mass: what the burns' levels give, and the impulse's ratio after the first.
        const double rate = f_value.norm() / ( g0 * isp );
        const double before_impulse = m0 - rate * ( 0.5 * 180.0 + 240.0 + 0.5 * 180.0 );
        const double expected = before_impulse * 0.995 - rate * 300.0;
        CHECK( std::abs( ( mass * six.relative_mass_at( t1 ) ).v - expected ) < 1e-12 );
    }
}

TEST_CASE( "A thrust of zero is no thrust, bit for bit (spec 0027 test 10)", "[thrust][mass][spec0027]" )
{
    const Tdb t0 = epoch0();
    const Tdb t1 = t0 + 2_h;
    const Pieces arc = pieces( t0 );
    auto without = with_mass_parameter( thrust_description( false ) );
    without.dynamics.forces.pop_back(); // no thrust term
    const dyn::Model plain = dyn::build( without ).value();
    const dyn::Model model = dyn::build( with_mass_parameter( thrust_description( false ) ) ).value();
    Variables a;
    const auto xa = a.add( "x0", start().head< 6 >().eval() );
    Variables b;
    const auto xb = b.add( "x0", start().head< 6 >().eval() );
    const Vec3< Global > zero{ Global{ 0.0 }, Global{ 0.0 }, Global{ 0.0 } };
    const auto with_thrust =
        dyn::propagate_segments( model, t0, xa, piece_values( arc, zero, Global{ m0 } ), arc.boundaries, t1, tight() )
            .value();
    const auto no_thrust =
        dyn::propagate_segments( plain, t0, xb, piece_values( arc, zero, Global{ m0 } ), arc.boundaries, t1, tight() )
            .value();
    const auto x1 = with_thrust.state( t1 ).value();
    const auto y1 = no_thrust.state( t1 ).value();
    for ( int i = 0; i < 6; ++i )
    {
        CHECK( x1[i].v == y1[i].v );
        for ( std::size_t j = 0; j < 6; ++j )
        {
            CHECK( x1[i].d[j] == y1[i].d[j] );
        }
    }
    CHECK( ( with_thrust.relative_mass_at( t1 ) ).v == 1.0 );
}

TEST_CASE( "An epoch partial keeps the mass at the start (spec 0027 test 18)", "[thrust][mass][spec0027]" )
{
    // Revision 4: on a thrust arc the initial epoch's column of the state against central differences of arcs from
    // t0 +- 0.25 s with the same x0 and the same mass at the start; a single arc burning throughout, and segments whose
    // first and last burn. Before revision 4 the mass stayed anchored at the nominal start, and the column held mdot
    // dx/dm besides (found by LUNOPT's benchmark T3 on this engine's shooting).
    const Tdb t0 = epoch0();
    const Tdb t1 = t0 + 40_min;
    const dyn::Model model = dyn::build( with_mass_parameter( thrust_description( true ) ) ).value();
    Variables vars;
    const auto x = vars.add( "x0", start().head< 6 >().eval() );
    const auto t0v = vars.add( "t0", 0.0 );
    const auto f = vars.add( "F", Vec3d{ 3e-4, 8e-4, -2e-4 } );
    const auto mass = vars.add( "mass", m0 );
    const Pieces arc{ .boundaries = { t0 + 10_min, t0 + 20_min }, .levels = { 1.0, 0.0, 1.0 } };
    const auto p = piece_values( arc, f, mass );
    const tf::Duration h = 0.25_s;
    const auto column_error = []( const Eigen::MatrixXd& column, const Vec< double, 6 >& reference )
    { return ( column - reference ).cwiseAbs().maxCoeff() / reference.cwiseAbs().maxCoeff(); };

    // One arc.
    const auto one = dyn::propagate_boundary( model, t0, t0v, x, p[0], t1, tight() ).value();
    const auto end = [&]( const Tdb& from )
    {
        return lunorbit::math::values(
                   dyn::propagate_boundary( model, from, x, p[0], t1, tight() ).value().state( t1 ).value() )
            .eval();
    };
    const Vec< double, 6 > one_reference = ( end( t0 + h ) - end( t0 - h ) ) / ( 2.0 * h.to_seconds() );
    const double one_error = column_error( vars.at( one.state( t1 ).value(), "t0" ).value(), one_reference );

    // Segments.
    const auto pieces_arc = dyn::propagate_segments( model, t0, t0v, x, p, arc.boundaries, t1, tight() ).value();
    const auto pieces_end = [&]( const Tdb& from )
    {
        return lunorbit::math::values(
                   dyn::propagate_segments( model, from, x, p, arc.boundaries, t1, tight() )
                       .value()
                       .state( t1 )
                       .value() )
            .eval();
    };
    const Vec< double, 6 > pieces_reference =
        ( pieces_end( t0 + h ) - pieces_end( t0 - h ) ) / ( 2.0 * h.to_seconds() );
    const double pieces_error =
        column_error( vars.at( pieces_arc.state( t1 ).value(), "t0" ).value(), pieces_reference );
    // The relative mass at the end: what the first burn spent, shorter by the start's move.
    const double spent = ( pieces_arc.relative_mass_at( t1 ) ).v;
    const double mass_up =
        ( dyn::propagate_segments( model, t0 + h, x, p, arc.boundaries, t1, tight() ).value().relative_mass_at( t1 ) )
            .v;
    const double mass_down =
        ( dyn::propagate_segments( model, t0 - h, x, p, arc.boundaries, t1, tight() ).value().relative_mass_at( t1 ) )
            .v;
    const double mass_rate = ( mass_up - mass_down ) / ( 2.0 * h.to_seconds() );
    const double mass_column = vars.at( pieces_arc.relative_mass_at( t1 ), "t0" ).value()( 0 );
    std::println(
        "spec 0027 test 18: the epoch column against differences, one arc {:.1e}, segments {:.1e}; the relative mass "
        "{:.9f}, its epoch partial {:.6e} ({:.6e})",
        one_error, pieces_error, spent, mass_column, mass_rate );
    CHECK( one_error < 1e-7 );
    CHECK( pieces_error < 1e-7 );
    CHECK( std::abs( mass_column - mass_rate ) < 1e-12 );
}

} // namespace lunorbit_unity_id
