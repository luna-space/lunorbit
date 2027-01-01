// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Solar radiation pressure (spec 0014, increment 2, tests 9 to 13): the shadow function and the SRP term against an
// independent mpmath evaluation (oracle/independent/gen_srp_reference.py), with their gradients through duals; the
// model against the same term on CSPICE's Sun and Moon (oracle/independent/gen_force_reference.py); model files;
// propagation through eclipses.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <numbers>
#include <span>
#include <sstream>
#include <string>
#include <string_view>
#include <tuple>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/dop853.hpp"
#include "lunorbit/dynamics/host/integrate.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/model_boundary.hpp"
#include "lunorbit/dynamics/host/model_config.hpp"
#include "lunorbit/dynamics/host/segments.hpp"
#include "lunorbit/dynamics/host/stormer_cowell.hpp"
#include "lunorbit/dynamics/host/trajectory.hpp"
#include "lunorbit/dynamics/host/two_pass.hpp"
#include "lunorbit/dynamics/model.hpp"
#include "lunorbit/dynamics/srp.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/host/dynamic.hpp"
#include "lunorbit/math/host/variables.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/host/epoch_text.hpp"

#include "force_support.hpp"
#include "json_reader.hpp"

namespace lunorbit_unity_id
{

namespace
{

namespace dyn = lunorbit::dynamics;
namespace tf = lunorbit::time_frames;
using lunorbit::Mat3d;
using lunorbit::Vec;
using lunorbit::Vec3;
using lunorbit::Vec3d;
using lunorbit::Vec6d;
using Tdb = tf::Epoch< tf::TimeScale::TDB >;
using D1 = lunorbit::math::Dual< double, lunorbit::math::Static< 1 > >;
using D3 = lunorbit::math::Dual< double, lunorbit::math::Static< 3 > >;
using D7 = lunorbit::math::Dual< double, lunorbit::math::Static< 7 > >;
using D8 = lunorbit::math::Dual< double, lunorbit::math::Static< 8 > >;
using namespace tf::literals;

// The constants of the reference files (spec 0014 test 16): radii, c_R A / m in internal units, and (7)'s flux.
constexpr double sun_radius = 695700.0;
constexpr double earth_radius = 6378.137;
constexpr double moon_radius = 1737.4;
constexpr double ballistic = 1.3 * 1e-6 / 100.0;
constexpr double flux = 4.56e-3 * 149597870.7 * 149597870.7;

Tdb tdb( std::string_view text )
{
    return tf::parse_epoch< tf::TimeScale::TDB >( text ).value();
}

bool same_bits( double a, double b )
{
    return std::bit_cast< std::uint64_t >( a ) == std::bit_cast< std::uint64_t >( b );
}

struct ShadowCase
{
    Vec3d r{ Vec3d::Zero() };
    Vec3d s_sun{ Vec3d::Zero() };
    Vec3d s_o{ Vec3d::Zero() };
    double r_sun{ 0.0 };
    double r_o{ 0.0 };
    double nu{ 0.0 };
    Vec3d gradient{ Vec3d::Zero() };
};

struct SrpCase
{
    Vec3d r{ Vec3d::Zero() };
    Vec3d s_sun{ Vec3d::Zero() };
    Vec3d s_moon{ Vec3d::Zero() };
    double k{ 0.0 };
    Vec3d a{ Vec3d::Zero() };
    Mat3d jacobian{ Mat3d::Zero() };
};

struct Reference
{
    std::vector< ShadowCase > shadow;
    std::vector< SrpCase > srp;
};

void read3( std::istringstream& s, Vec3d& x )
{
    s >> x[0] >> x[1] >> x[2];
}

const Reference& reference()
{
    static const Reference ref = []
    {
        Reference out;
        std::ifstream in{ LUNORBIT_SRP_REFERENCE_PATH };
        std::string line;
        while ( std::getline( in, line ) )
        {
            std::istringstream s{ line };
            std::string kind;
            s >> kind;
            if ( kind == "s" )
            {
                ShadowCase c;
                read3( s, c.r );
                read3( s, c.s_sun );
                read3( s, c.s_o );
                s >> c.r_sun >> c.r_o >> c.nu;
                read3( s, c.gradient );
                out.shadow.push_back( c );
            }
            else if ( kind == "a" )
            {
                SrpCase c;
                read3( s, c.r );
                read3( s, c.s_sun );
                read3( s, c.s_moon );
                s >> c.k;
                read3( s, c.a );
                for ( int i = 0; i < 9; ++i )
                {
                    s >> c.jacobian( i / 3, i % 3 );
                }
                out.srp.push_back( c );
            }
        }
        return out;
    }();
    return ref;
}

// The term of the "a" records: the Sun at pair 0, the Earth (the centre) and the Moon (pair 1) as occulters.
constexpr dyn::SrpData reference_srp{ .ballistic = ballistic,
                                      .source_radius = sun_radius,
                                      .source = 0,
                                      .occulter_count = 2,
                                      .occulters = { dyn::Occulter{ .pair = -1, .radius = earth_radius },
                                                     dyn::Occulter{ .pair = 1, .radius = moon_radius } } };

template< class T >
Vec3< T > reference_term( const Vec3< T >& r, const SrpCase& c )
{
    std::array< Vec3< T >, dyn::max_point_pairs > s{};
    for ( int i = 0; i < 3; ++i )
    {
        s[0][i] = T{ c.s_sun[i] };
        s[1][i] = T{ c.s_moon[i] };
    }
    return dyn::detail::model_impl::srp_term( reference_srp, r, s );
}

Vec3< D3 > variables( const Vec3d& r )
{
    Vec3< D3 > out;
    for ( int i = 0; i < 3; ++i )
    {
        out[i] = D3::variable( r[i], static_cast< std::size_t >( i ) );
    }
    return out;
}

dyn::EarthOrientationDescription orientation( const char* eop )
{
    const std::string tables = LUNORBIT_IERS_TABLES_DIR;
    return dyn::EarthOrientationDescription{
        .precession_nutation = { tables + "/tab5.2a.txt", tables + "/tab5.2b.txt", tables + "/tab5.2d.txt" }, .eop = eop
    };
}

dyn::ShapeDescription sphere( double radius )
{
    return dyn::ShapeDescription{ .equatorial_radius = radius, .flattening = 0.0 };
}

std::vector< dyn::BodyDescription > bodies()
{
    return { { .name = "Earth",
               .naif_id = 399,
               .gm = 398600.4415,
               .radius = 6378.13646,
               .shape = dyn::ShapeDescription{ .equatorial_radius = earth_radius, .flattening = 1.0 / 298.257223563 } },
             { .name = "Moon", .naif_id = 301, .gm = 4902.800066, .shape = sphere( moon_radius ) },
             { .name = "Sun", .naif_id = 10, .gm = 132712440041.93938, .shape = sphere( sun_radius ) } };
}

dyn::SolarRadiationPressure stage3( double cr = 1.3, std::string scale = {} )
{
    return dyn::SolarRadiationPressure{ .body = "Sun",
                                        .scale = std::move( scale ),
                                        .area = 1e-6,
                                        .mass = 100.0,
                                        .cr = cr,
                                        .occulters = { "Earth", "Moon" } };
}

dyn::SpanDescription week()
{
    return { .start = tdb( "2026-01-01T00:00:00 TDB" ), .end = tdb( "2026-01-08T00:00:00 TDB" ) };
}

dyn::Model srp_only( dyn::SolarRadiationPressure srp, std::vector< dyn::ParameterDescription > parameters = {} )
{
    dyn::ModelDescription d;
    d.ephemerides = { LUNORBIT_DE432S_PATH };
    d.bodies = bodies();
    d.parameters = std::move( parameters );
    d.dynamics = { .name = "srp", .center = "Earth", .span = week(), .forces = { std::move( srp ) } };
    return dyn::build( std::move( d ) ).value();
}

// Point mass, EIGEN-5C 8 x 8, drag (Cd) and SRP (Cr) with the Earth and the Moon as occulters (without them: no
// shadow); the spacecraft's mass in both terms.
dyn::ModelDescription leo_description( bool occulters, double mass = 100.0 )
{
    return [occulters, mass]
    {
        dyn::ModelDescription d;
        d.ephemerides = { LUNORBIT_DE432S_PATH };
        d.bodies = bodies();
        d.parameters = { { .name = "Cd", .value = 2.2 }, { .name = "Cr", .value = 1.3 } };
        d.earth_orientation = orientation( LUNORBIT_EOP_2026_PATH );
        d.dynamics = { .name = "LEO drag and SRP",
                       .center = "Earth",
                       .span = week(),
                       .forces = { dyn::PointMass{ .body = "Earth" },
                                   dyn::SphericalHarmonics{
                                       .body = "Earth", .field = LUNORBIT_EIGEN5C_PATH, .degree = 8, .order = 8 },
                                   dyn::Drag{ .body = "Earth",
                                              .scale = "Cd",
                                              .area = 1e-6,
                                              .mass = 100.0,
                                              .cd = 1.0,
                                              .atmosphere = dyn::ExponentialAtmosphere{ .reference_height = 400.0,
                                                                                        .reference_density = 3.725e-3,
                                                                                        .scale_height = 58.515 } },
                                   stage3( 1.0, "Cr" ) } };
        if ( !occulters )
        {
            std::get< dyn::SolarRadiationPressure >( d.dynamics.forces[3] ).occulters.clear();
        }
        std::get< dyn::Drag >( d.dynamics.forces[2] ).mass = mass;
        std::get< dyn::SolarRadiationPressure >( d.dynamics.forces[3] ).mass = mass;
        return d;
    }();
}

dyn::Model build_leo_model( bool occulters, double mass = 100.0 )
{
    return dyn::build( leo_description( occulters, mass ) ).value();
}

const dyn::Model& leo_model()
{
    static const dyn::Model m = build_leo_model( true );
    return m;
}

// Circular at 400 km, inclination 51.6 deg: about 36 minutes of each orbit in the Earth's shadow in January 2026.
Vec6d leo400()
{
    const double r = earth_radius + 400.0;
    const double v = std::sqrt( 398600.4415 / r );
    const double inc = 51.6 * std::numbers::pi / 180.0;
    Vec6d x;
    x << r, 0.0, 0.0, 0.0, v * std::cos( inc ), v * std::sin( inc );
    return x;
}

double relative( const Eigen::MatrixXd& a, const Eigen::MatrixXd& b )
{
    return ( a - b ).cwiseAbs().maxCoeff() / b.cwiseAbs().maxCoeff();
}

} // namespace

TEST_CASE( "Shadow function against mpmath (spec 0014 test 9)", "[srp]" )
{
    const auto& ref = reference().shadow;
    REQUIRE( ref.size() == 55 );
    double e_nu = 0.0;
    double e_gradient = 0.0;
    int partial = 0;
    for ( const ShadowCase& c : ref )
    {
        const Vec3d u = c.s_sun - c.r;
        const Vec3d w = c.s_o - c.r;
        const double nu = dyn::shadow_factor( u, w, c.r_sun, c.r_o );
        e_nu = std::max( e_nu, std::abs( nu - c.nu ) );

        const Vec3< D3 > r = variables( c.r );
        const D3 nud = dyn::shadow_factor( Vec3< D3 >{ c.s_sun - r }, Vec3< D3 >{ c.s_o - r }, c.r_sun, c.r_o );
        CHECK( same_bits( nud.v, nu ) );
        const Vec3d g{ nud.d[0], nud.d[1], nud.d[2] };
        if ( c.gradient.norm() > 1e-30 )
        {
            // Against the gradient's scale 1 / ( a |w| ): nu changes by O(1) across the penumbra, a |w| wide. Near a
            // contact the gradient goes to zero as the square root of the distance to it, and the rounding of the
            // separation c (1e-16) is a large part of that distance (spec 0014, results).
            ++partial;
            const double scale = 1.0 / ( std::asin( c.r_sun / u.norm() ) * w.norm() );
            e_gradient = std::max( e_gradient, ( g - c.gradient ).norm() / scale );
        }
        else
        {
            CHECK( g.norm() == 0.0 );
        }
    }
    UNSCOPED_INFO( "nu " << e_nu << ", gradient " << e_gradient << " (" << partial << " partial cases)" );
    CHECK( partial >= 30 );
    CHECK( e_nu <= 1e-13 );
    CHECK( e_gradient <= 1e-8 );
}

TEST_CASE( "SRP term against mpmath, and its Jacobian (spec 0014 test 10)", "[srp]" )
{
    const auto& ref = reference().srp;
    REQUIRE( ref.size() == 28 );
    double e_value = 0.0;
    double e_jacobian = 0.0;
    for ( const SrpCase& c : ref )
    {
        REQUIRE( c.k == ballistic );
        const Vec3d a = reference_term( c.r, c );
        const double unshadowed = ballistic * flux / ( c.r - c.s_sun ).squaredNorm();
        e_value = std::max( e_value, ( a - c.a ).norm() / unshadowed );

        const Vec3< D3 > ad = reference_term( variables( c.r ), c );
        Mat3d j;
        for ( int i = 0; i < 3; ++i )
        {
            CHECK( same_bits( ad[i].v, a[i] ) );
            for ( int k = 0; k < 3; ++k )
            {
                j( i, k ) = ad[i].d[static_cast< std::size_t >( k )];
            }
        }
        if ( c.jacobian.cwiseAbs().maxCoeff() > 1e-40 ) // in the umbra the oracle has round-off, lunorbit zeros
        {
            // Against the scale of the shadow's part, as for the gradient of test 9: the unshadowed magnitude
            // over a |w| for the nearer occulter in the sense of 1 / ( a |w| ).
            const double a_sun = std::asin( sun_radius / ( c.s_sun - c.r ).norm() );
            const double scale = unshadowed / ( a_sun * std::min( c.r.norm(), ( c.s_moon - c.r ).norm() ) ) +
                                 c.jacobian.cwiseAbs().maxCoeff();
            e_jacobian = std::max( e_jacobian, ( j - c.jacobian ).cwiseAbs().maxCoeff() / scale );
        }
    }
    UNSCOPED_INFO( "value " << e_value << ", Jacobian " << e_jacobian );
    CHECK( e_value <= 1e-13 ); // nu's own error (test 9)
    CHECK( e_jacobian <= 1e-8 );
}

namespace
{

// The model's radiation pressure against a reference file's `srp_cases` (force_support.hpp's check_model_srp): of
// the unshadowed magnitude, in sunlight and in the shadows.
void model_srp_against( const lunorbit::dynamics::test::Json& reference, double sunlit_limit, double shadow_limit )
{
    const dyn::Model m = srp_only( stage3() );
    auto clear = stage3();
    clear.occulters.clear();
    const dyn::Model unshadowed = srp_only( clear );
    const auto f = m.dynamics();
    const auto& cases = reference["srp_cases"];
    REQUIRE( cases.size() == 24 );
    double e_sunlit = 0.0;
    double e_shadow = 0.0;
    int sunlit = 0;
    for ( std::size_t k = 0; k < cases.size(); ++k )
    {
        const Tdb t = tdb( cases[k]["epoch"].str() );
        Vec6d x;
        Vec3d a_ref;
        for ( std::size_t i = 0; i < 6; ++i )
        {
            x[static_cast< int >( i )] = cases[k]["x_km_kms"][i].num();
        }
        for ( std::size_t i = 0; i < 3; ++i )
        {
            a_ref[static_cast< int >( i )] = cases[k]["srp_km_s2"][i].num();
        }
        const Vec3d a = f( t, 0.0, x ).value().tail< 3 >();
        const Vec3d full = unshadowed.dynamics()( t, 0.0, x ).value().tail< 3 >();
        const double e = ( a - a_ref ).norm() / full.norm();
        if ( a_ref.norm() > ( 1.0 - 1e-12 ) * full.norm() )
        {
            ++sunlit;
            e_sunlit = std::max( e_sunlit, e );
        }
        else
        {
            e_shadow = std::max( e_shadow, e );
        }
    }
    UNSCOPED_INFO( "against the reference: sunlit " << e_sunlit << " (" << sunlit << " cases), shadow " << e_shadow );
    CHECK( sunlit >= 4 );
    CHECK( e_sunlit <= sunlit_limit );
    CHECK( e_shadow <= shadow_limit );
}

} // namespace

TEST_CASE( "SRP in the model against the reference (spec 0014 test 11)", "[srp][model]" )
{
    // Measured 5.0e-16 in sunlight and 3.5e-14 of the unshadowed magnitude in the shadows.
    model_srp_against( lunorbit::dynamics::test::load_json( LUNORBIT_FORCE_REFERENCE_PATH ), 1e-14, 1e-12 );
    const dyn::Model m = srp_only( stage3() );
    const auto f = m.dynamics();

    // Value parts do not depend on the scalar type, also with a dual time offset (epoch partials).
    const Tdb t = tdb( "2026-01-03T05:17:00 TDB" );
    const Vec6d x = leo400();
    const auto fd = m.dynamics( std::span< const D7 >{} ).value();
    Vec< D7, 6 > xd;
    for ( int i = 0; i < 6; ++i )
    {
        xd[i] = D7::variable( x[i], static_cast< std::size_t >( i ) );
    }
    for ( const double dt : { 0.0, 0.375, 1234.5 } )
    {
        const Vec6d a = f( t, dt, x ).value();
        const auto ad = fd( t, D7::variable( dt, 6 ), xd ).value();
        for ( int i = 0; i < 6; ++i )
        {
            CHECK( same_bits( ad[i].v, a[i] ) );
        }
    }

    // c_R as a parameter: cr: 1, scale: Cr.
    const dyn::Model scaled = srp_only( stage3( 1.0, "Cr" ), { { .name = "Cr", .value = 1.3 } } );
    const Vec3d a_plain = f( t, 0.0, x ).value().tail< 3 >();
    const Vec3d a_scaled = scaled.dynamics()( t, 0.0, x ).value().tail< 3 >();
    CHECK( ( a_scaled - a_plain ).norm() <= 1e-15 * a_plain.norm() );

    // The parameter column against central differences.
    const std::array< D1, 1 > pd{ D1::variable( 1.3, 0 ) };
    const auto fp = scaled.dynamics( std::span< const D1 >{ pd } ).value();
    Vec< D1, 6 > xp;
    for ( int i = 0; i < 6; ++i )
    {
        xp[i] = D1{ x[i] };
    }
    const auto ap = fp( t, 0.0, xp ).value();
    constexpr double step = 1e-3;
    const std::array< double, 1 > up{ 1.3 + step };
    const std::array< double, 1 > down{ 1.3 - step };
    const Vec6d a_up = scaled.dynamics( std::span< const double >{ up } ).value()( t, 0.0, x ).value();
    const Vec6d a_down = scaled.dynamics( std::span< const double >{ down } ).value()( t, 0.0, x ).value();
    for ( int i = 3; i < 6; ++i )
    {
        const double fd_column = ( a_up[i] - a_down[i] ) / ( 2.0 * step );
        CHECK( std::abs( ap[i].d[0] - fd_column ) <= 1e-8 * a_plain.norm() );
    }
}

TEST_CASE( "SRP in model files (spec 0014 test 12)", "[srp][model_config]" )
{
    const std::string yaml = R"(schema_version: 1
bodies:
  - name: Earth
    naif_id: 399
    gm: 398600.4415 km^3/s^2
    shape:
      equatorial_radius: 6378.137 km
      flattening: 0.0033528106647474805
  - name: Sun
    naif_id: 10
    gm: 132712440041.93938 km^3/s^2
    shape:
      equatorial_radius: 695700 km
      flattening: 0
parameters:
  - name: Cr
    value: 1.3
dynamics:
  center: Earth
  forces:
    - type: solar_radiation_pressure
      body: Sun
      scale: Cr
      area: 1 m^2
      mass: 100 kg
      cr: 1
      occulters:
        - Earth
)";
    const auto d = dyn::read_model( yaml, "srp.yaml" );
    REQUIRE( d );
    const auto& srp = std::get< dyn::SolarRadiationPressure >( d->dynamics.forces[0] );
    CHECK( srp.body == "Sun" );
    CHECK( srp.scale == "Cr" );
    CHECK( srp.area == 1e-6 );
    CHECK( srp.mass == 100.0 );
    CHECK( srp.cr == 1.0 );
    CHECK( srp.occulters == std::vector< std::string >{ "Earth" } );
    // Written and read back, bit for bit.
    const auto again = dyn::read_model( dyn::write_model( *d ) );
    REQUIRE( again );
    CHECK( dyn::write_model( *again ) == dyn::write_model( *d ) );
    CHECK( lunorbit::config::same( *again, *d ) );
    // Without occulters the key may be left out.
    const std::string bare = yaml.substr( 0, yaml.find( "      occulters:" ) );
    const auto plain = dyn::read_model( bare, "srp.yaml" );
    REQUIRE( plain );
    CHECK( std::get< dyn::SolarRadiationPressure >( plain->dynamics.forces[0] ).occulters.empty() );

    // Build errors name their path.
    const auto error = []( const dyn::ModelDescription& m ) { return dyn::build( m ).error(); };
    dyn::ModelDescription base;
    base.ephemerides = { LUNORBIT_DE432S_PATH };
    base.bodies = bodies();
    base.dynamics = { .center = "Earth", .span = week(), .forces = { stage3() } };
    REQUIRE( dyn::build( base ) );
    {
        auto m = base;
        std::get< dyn::SolarRadiationPressure >( m.dynamics.forces[0] ).body = "Moon";
        const auto e = error( m );
        CHECK( e.path == "dynamics.forces[0].body" );
        CHECK( e.message == "solar_radiation_pressure needs the Sun (NAIF 10), got 'Moon'" );
    }
    {
        auto m = base;
        m.bodies[2].shape.reset();
        CHECK( error( m ).message == "occulters need a shape for the Sun (its radius)" );
        std::get< dyn::SolarRadiationPressure >( m.dynamics.forces[0] ).occulters.clear();
        CHECK( dyn::build( m ) ); // without occulters the Sun's radius is not needed
    }
    {
        auto m = base;
        m.bodies[1].shape.reset();
        const auto e = error( m );
        CHECK( e.path == "dynamics.forces[0].occulters[1]" );
        CHECK( e.message == "occulter 'Moon' needs a shape (its radius)" );
    }
    const auto srp_error = [&]( auto change )
    {
        auto m = base;
        change( std::get< dyn::SolarRadiationPressure >( m.dynamics.forces[0] ) );
        const auto e = error( m );
        return e.path + ": " + e.message;
    };
    using Srp = dyn::SolarRadiationPressure;
    CHECK( srp_error( []( Srp& x ) { x.area = 0.0; } ) == "dynamics.forces[0].area: area must be positive" );
    CHECK( srp_error( []( Srp& x ) { x.mass = -1.0; } ) == "dynamics.forces[0].mass: mass must be positive" );
    CHECK( srp_error( []( Srp& x ) { x.cr = std::nan( "" ); } ) == "dynamics.forces[0].cr: cr must be positive" );
    CHECK(
        srp_error( []( Srp& x ) { x.occulters.emplace_back( "Mars" ); } ) ==
        "dynamics.forces[0].occulters[2]: unknown body 'Mars'" );
    CHECK(
        srp_error( []( Srp& x ) { x.occulters.emplace_back( "Earth" ); } ) ==
        "dynamics.forces[0].occulters[2]: occulter 'Earth' given twice" );
    CHECK(
        srp_error( []( Srp& x ) { x.occulters.emplace_back( "Sun" ); } ) ==
        "dynamics.forces[0].occulters[2]: the Sun cannot occult itself" );
    CHECK(
        srp_error( []( Srp& x ) { x.occulters = { "Earth", "Moon", "Earth", "Moon", "Earth" }; } ) ==
        "dynamics.forces[0].occulters: more than 4 occulters" );
}

TEST_CASE(
    "LEO with drag and SRP through eclipses: DOP853, Stormer-Cowell and the two-pass STM with the Cd and Cr columns "
    "(spec 0014 test 13)",
    "[srp][model]" )
{
    const dyn::Model& m = leo_model();
    const Tdb t0 = tdb( "2026-01-01T00:00:00 TDB" );
    const Tdb t1 = t0 + 1_day;
    const Vec6d x0 = leo400();
    const auto f = m.dynamics();
    const auto at = []( const auto& traj, const Tdb& t ) { return Vec6d{ traj.state( t ).value() }; };
    const auto reference = dyn::propagate( f, dyn::Dop853Settings{ .rtol = 1e-15, .atol = 1e-15 }, t0, x0, t1 ).value();

    // The orbit passes through the Earth's shadow: count the shadow entries and exits (nu crossing 1/2).
    const dyn::Model shadow = srp_only( stage3() );
    auto clear = stage3();
    clear.occulters.clear();
    const dyn::Model sunlit = srp_only( clear );
    int transitions = 0;
    bool dark = false;
    for ( int k = 0; k <= 86400 / 10; ++k )
    {
        const Tdb t = t0 + tf::Duration::from_seconds( 10 * k );
        const Vec6d x = at( reference, t );
        const double nu = shadow.dynamics()( t, 0.0, x ).value().tail< 3 >().norm() /
                          sunlit.dynamics()( t, 0.0, x ).value().tail< 3 >().norm();
        if ( k > 0 && ( nu < 0.5 ) != dark )
        {
            ++transitions;
        }
        dark = nu < 0.5;
    }
    UNSCOPED_INFO( "shadow transitions in one day: " << transitions );
    CHECK( transitions >= 30 );

    const auto dop = dyn::propagate( f, dyn::Dop853Settings{ .rtol = 1e-13, .atol = 1e-13 }, t0, x0, t1 ).value();
    const double step = dyn::stormer_cowell_step( m, x0 ).value();
    const auto sc = dyn::propagate_stormer_cowell( f, dyn::StormerCowellSettings{ .step = step }, t0, x0, t1 ).value();

    // No DOP853 step straddles a contact: the contact functions keep their signs inside every step, and the steps
    // end on the contacts (|g| at the end of the step within the root tolerance times the rate, about 1e-3 rad/s).
    int straddled = 0;
    int contacts = 0;
    const auto g_at = [&]( const Tdb& t, const Vec6d& x ) { return f.switching( t, 0.0, x ).value(); };
    for ( const auto& seg : dop.segments )
    {
        const auto g0 = g_at( seg.t, Vec6d{ lunorbit::dynamics::dense_primal( seg, 0.0 ) } );
        const auto g1 = g_at( seg.end(), Vec6d{ lunorbit::dynamics::dense_primal( seg, 1.0 ) } );
        for ( std::size_t j = 0; j < 2; ++j ) // the Earth's outer and inner contacts
        {
            const bool at_end = std::abs( g1[j] ) < 1e-11;
            contacts += at_end ? 1 : 0;
            if ( std::abs( g0[j] ) > 1e-11 && !at_end && ( g0[j] > 0.0 ) != ( g1[j] > 0.0 ) )
            {
                ++straddled;
            }
        }
    }
    // Stormer-Cowell restarts at each contact.
    std::size_t restarts_at_contacts = 0;
    for ( const auto& piece : sc.restarts )
    {
        const auto g = g_at( piece.start, Vec6d{ sc.state( piece.start ).value() } );
        restarts_at_contacts += std::abs( g[0] ) < 1e-10 || std::abs( g[1] ) < 1e-10 ? 1U : 0U;
    }
    // The restarts' cost: the same arc without the shadow needs no restarts.
    const dyn::Model no_shadow = build_leo_model( false );
    const auto sc_sunlit =
        dyn::propagate_stormer_cowell( no_shadow.dynamics(), dyn::StormerCowellSettings{ .step = step }, t0, x0, t1 )
            .value();
    UNSCOPED_INFO(
        "contacts " << contacts << ", straddled " << straddled << "; Stormer-Cowell pieces " << sc.restarts.size() + 1
                    << ", at contacts " << restarts_at_contacts << "; evaluations " << sc.evaluations
                    << " (without the shadow " << sc_sunlit.evaluations << "; DOP853 at 1e-13: " << dop.end.evaluations
                    << ")" );
    CHECK( sc_sunlit.restarts.empty() );
    CHECK( contacts == 2 * transitions );
    CHECK( straddled == 0 );
    // lunorbit::integrate on the model's dynamics ends its steps at the contacts too, and lists no events for them.
    const auto sol = lunorbit::integrate( f, t0, x0, t1, { .rtol = 1e-13, .atol = 1e-13 } ).value();
    CHECK( ( sol.end.x - dop.end.x ).norm() <= 1e-9 );
    CHECK( sol.events.empty() );
    CHECK( sc.restarts.size() == static_cast< std::size_t >( 2 * transitions ) );
    CHECK( restarts_at_contacts == sc.restarts.size() );
    double e_dop = 0.0;
    double e_sc = 0.0;
    for ( int hour = 0; hour <= 24; ++hour )
    {
        const Tdb t = t0 + tf::Duration::from_hours( hour );
        const Vec6d x = at( reference, t );
        e_dop = std::max( e_dop, ( at( dop, t ) - x ).head< 3 >().norm() );
        e_sc = std::max( e_sc, ( at( sc, t ) - x ).head< 3 >().norm() );
    }
    UNSCOPED_INFO(
        "DOP853 at 1e-13: " << e_dop * 1e3 << " m; Stormer-Cowell at " << step << " s: " << e_sc * 1e3 << " m" );
    CHECK( e_dop <= 1e-6 );
    CHECK( e_sc <= 1e-5 );

    // The STM and the Cd and Cr columns: two-pass against co-propagation at 1e-14.
    const std::array< D8, 2 > pd{ D8::variable( 2.2, 6 ), D8::variable( 1.3, 7 ) };
    const auto fd = m.dynamics( std::span< const D8 >{ pd } ).value();
    Vec< D8, 6 > xd;
    for ( int i = 0; i < 6; ++i )
    {
        xd[i] = D8::variable( x0[i], static_cast< std::size_t >( i ) );
    }
    const auto co = dyn::propagate( fd, dyn::Dop853Settings{ .rtol = 1e-14, .atol = 1e-14 }, t0, xd, t1 ).value();
    Eigen::Matrix< double, 6, 8 > l_co;
    for ( int i = 0; i < 6; ++i )
    {
        for ( int j = 0; j < 8; ++j )
        {
            l_co( i, j ) = co.end.x[i].d[static_cast< std::size_t >( j )];
        }
    }
    const std::array< double, 2 > p{ 2.2, 1.3 };
    const dyn::TwoPassOptions options{ .state = { .rtol = 1e-13, .atol = 1e-13 }, .threads = 1 };
    const auto two = dyn::propagate_two_pass( m, t0, x0, p, t1, options ).value();
    const auto lt = two.local( t1 ).value();
    const double e_phi = relative( lt.phi, l_co.leftCols< 6 >() );
    const double e_cd = relative( lt.psi.col( 0 ), l_co.col( 6 ) );
    const double e_cr = relative( lt.psi.col( 1 ), l_co.col( 7 ) );
    UNSCOPED_INFO( "two-pass against co-propagation: STM " << e_phi << ", Cd " << e_cd << ", Cr " << e_cr );
    // The penumbra steps leave about 0.1 mm per day in the state at any tolerance (spec 0014, results): the two runs'
    // states differ by that much, which moves the STM by about 1e-8 relative; the Cr column carries it divided by
    // c_R, against a column of 3 m.
    CHECK( e_phi <= 1e-6 );
    CHECK( e_cd <= 1e-6 );
    CHECK( e_cr <= 1e-4 );
}

TEST_CASE( "Stormer-Cowell: a shadow contact in the first grid step, and the state on the whole arc", "[srp][model]" )
{
    // The arc starts (order - 1) steps and half a step before a contact, so that the first piece has its start, the
    // first grid epoch, no multistep step, and DOP853 from the grid to the contact (found on Swarm A, 2026-10-01).
    const dyn::Model& m = leo_model();
    const auto f = m.dynamics();
    const Tdb t0 = tdb( "2026-01-01T00:00:00 TDB" );
    const Vec6d x0 = leo400();
    const dyn::StormerCowellSettings settings{ .step = dyn::stormer_cowell_step( m, x0 ).value() };
    const auto first = dyn::propagate_stormer_cowell( f, settings, t0, x0, t0 + 3_h ).value();
    REQUIRE( !first.restarts.empty() );
    const Tdb contact = first.restarts.front().start;
    const tf::Duration step = first.step;
    const Tdb ts = contact - step * ( settings.order - 1 ) - tf::Duration::nearest( 0.5 * first.h ).value();
    const auto arc =
        dyn::propagate_stormer_cowell( f, settings, ts, Vec6d{ first.state( ts ).value() }, ts + 30_min ).value();
    CHECK( arc.step_count() == 0 );
    CHECK( !arc.tail.empty() );
    REQUIRE( !arc.restarts.empty() );
    CHECK( std::abs( ( arc.restarts.front().start - contact ).to_seconds() ) < 1e-3 ); // found again from ts
    // Every epoch of the arc has a state, close to the reference.
    const auto reference =
        dyn::propagate(
            f, dyn::Dop853Settings{ .rtol = 1e-14, .atol = 1e-14 }, ts, Vec6d{ arc.state( ts ).value() }, ts + 30_min )
            .value();
    double e = 0.0;
    int missing = 0;
    for ( int k = 0; k <= 1800; ++k )
    {
        const Tdb t = ts + tf::Duration::from_seconds( k );
        const auto x = arc.state( t );
        if ( !x )
        {
            ++missing;
            continue;
        }
        e = std::max( e, ( Vec6d{ *x } - Vec6d{ reference.state( t ).value() } ).head< 3 >().norm() );
    }
    UNSCOPED_INFO( "largest difference from DOP853 " << e * 1e3 << " m" );
    CHECK( missing == 0 );
    CHECK( e <= 1e-6 );

    // A last piece shorter than the start (DOP853 alone) whose first grid epoch is before its end: the arc ends
    // (order - 1) steps and half a step after the last contact of the shadow entry (found on Swarm A, 2026-10-02).
    const auto entry = dyn::propagate_stormer_cowell( f, settings, t0, x0, contact + 5_min ).value();
    const Tdb last_contact = entry.restarts.back().start;
    const Tdb te = last_contact + step * ( settings.order - 1 ) + tf::Duration::nearest( 0.5 * first.h ).value();
    const auto short_end = dyn::propagate_stormer_cowell( f, settings, t0, x0, te ).value();
    REQUIRE( !short_end.restarts.empty() );
    const auto& last = short_end.restarts.back();
    CHECK( last.step_count() == 0 );
    CHECK( last.tail.empty() );
    CHECK( last.grid < last.end );
    int missing_end = 0;
    for ( Tdb t = last.start; !( te < t ); t = t + tf::Duration::from_seconds( 1 ) )
    {
        missing_end += short_end.state( t ) ? 0 : 1;
    }
    CHECK( missing_end == 0 );
}

// --- The mass change of a burn (spec 0019, revision 4) ---------------------------------------------------------------

namespace
{

using Global = lunorbit::math::Dual< double, lunorbit::math::Dynamic >;
using Variables = lunorbit::ad::Variables<>;

constexpr double standard_gravity = 9.80665e-3; // km/s^2

dyn::Options fixed_steps()
{
    return { .rtol = 1.0, .atol = 1.0, .h_max = 60.0, .h_initial = 60.0 };
}

Vec6d plain( const Vec< Global, 6 >& x )
{
    Vec6d out;
    for ( int i = 0; i < 6; ++i )
    {
        out[i] = x[i].v;
    }
    return out;
}

// One arc of the model in double on the fixed steps: the state at t1 from x at t0 with the values of Cd and Cr.
Vec6d plain_arc( const dyn::Model& model, const Tdb& t0, const Vec6d& x, double cd, double cr, const Tdb& t1 )
{
    Vec< Global, 6 > x0;
    for ( int i = 0; i < 6; ++i )
    {
        x0[i] = Global{ x[i] };
    }
    const std::vector< std::vector< Global > > p{ { Global{ cd }, Global{ cr } } };
    const auto arc = dyn::propagate_segments( model, t0, x0, p, std::span< const Tdb >{}, t1, fixed_steps() ).value();
    return plain( arc.state( t1 ).value() );
}

// The state after a burn of dv in the RTN axes of x.
Vec6d jumped( Vec6d x, const Vec3d& dv )
{
    const auto axes = dyn::rtn_axes( Vec3d{ x.head< 3 >() }, Vec3d{ x.tail< 3 >() } ).axes;
    x.tail< 3 >() += axes[0] * dv[0] + axes[1] * dv[1] + axes[2] * dv[2];
    return x;
}

struct BurnArc
{
    Tdb t0{ tdb( "2026-01-02T00:00:00 TDB" ) };
    Tdb burn{ t0 + 3_h };
    Tdb t1{ t0 + 6_h };
};

// Spec 0019 (4) and (5) by hand: the arc to the burn, the jump, and the arc from it with Cd and Cr over the mass
// ratio of the rocket equation at the specific impulse isp [s].
Vec6d by_hand( const dyn::Model& model, const Vec6d& x0, const Vec3d& dv, double cd, double cr, double isp )
{
    const BurnArc arc;
    const Vec6d before = plain_arc( model, arc.t0, x0, cd, cr, arc.burn );
    const double ratio = std::exp( -dv.norm() / ( standard_gravity * isp ) );
    return plain_arc( model, arc.burn, jumped( before, dv ), cd / ratio, cr / ratio, arc.t1 );
}

} // namespace

TEST_CASE( "A burn's mass change against a model of the lighter mass (spec 0019 test 14)", "[srp][impulse][mass]" )
{
    const BurnArc span;
    const dyn::Model model = build_leo_model( true );
    const dyn::Model lighter = build_leo_model( true, 90.0 );
    const dyn::Model lightest = build_leo_model( true, 72.0 );
    Variables vars;
    const auto x0 = vars.add( "x0", leo400() );
    vars.add( "Cd", 2.2 );
    vars.add( "Cr", 1.3 );
    const Vec3d dv{ 0.0, 5e-5, 0.0 }; // 5 cm/s along-track
    const auto dvv = vars.add( "dv", dv );
    const std::vector< Tdb > boundary{ span.burn };
    const auto p = dyn::segment_parameter_values( model, vars, 2 ).value();
    const std::vector< dyn::Impulse< lunorbit::math::Dynamic > > burn{
        { .boundary = 0, .delta_v = dvv, .mass_ratio = Global{ 0.9 } }
    };
    const auto arc = dyn::propagate_segments( model, span.t0, x0, p, boundary, span.t1, fixed_steps(), burn ).value();
    REQUIRE( arc.mass_ratio.size() == 2 );
    CHECK( arc.mass_ratio[0].v == 1.0 );
    CHECK( arc.mass_ratio[1].v == 0.9 );
    CHECK( arc.relative_mass( 1 ).v == 0.9 );

    // By hand: from the jumped state with the model of 90 kg.
    const Vec6d after = jumped( plain( arc.state( span.burn ).value() ), dv );
    const Vec6d expected = plain_arc( lighter, span.burn, after, 2.2, 1.3, span.t1 );
    const Vec6d end = plain( arc.state( span.t1 ).value() );
    UNSCOPED_INFO( "relative difference " << ( end - expected ).norm() / expected.norm() );
    CHECK( ( end - expected ).norm() < 1e-12 * expected.norm() );

    // Without the mass change: no record of a mass, and an orbit more than a metre away after three hours.
    const std::vector< dyn::Impulse< lunorbit::math::Dynamic > > jump{ { .boundary = 0, .delta_v = dvv } };
    const auto same = dyn::propagate_segments( model, span.t0, x0, p, boundary, span.t1, fixed_steps(), jump ).value();
    CHECK( same.mass_ratio.empty() );
    CHECK( same.relative_mass( 1 ).v == 1.0 );
    const double apart = ( end - plain( same.state( span.t1 ).value() ) ).head< 3 >().norm();
    UNSCOPED_INFO( "the mass change moves the orbit by " << apart * 1e3 << " m" );
    CHECK( apart > 1e-3 );

    // Two burns multiply: 0.9, then 0.8 of that.
    const Tdb second = span.burn + 1_h;
    const std::vector< Tdb > two{ span.burn, second };
    const auto p3 = dyn::segment_parameter_values( model, vars, 3 ).value();
    const std::vector< dyn::Impulse< lunorbit::math::Dynamic > > burns{
        { .boundary = 0, .delta_v = dvv, .mass_ratio = Global{ 0.9 } },
        { .boundary = 1, .delta_v = dvv, .mass_ratio = Global{ 0.8 } }
    };
    const auto twice = dyn::propagate_segments( model, span.t0, x0, p3, two, span.t1, fixed_steps(), burns ).value();
    REQUIRE( twice.mass_ratio.size() == 3 );
    CHECK( std::abs( twice.mass_ratio[2].v - 0.72 ) < 1e-15 );
    const Vec6d at_second = jumped( plain( twice.state( second ).value() ), dv );
    const Vec6d expected2 = plain_arc( lightest, second, at_second, 2.2, 1.3, span.t1 );
    const Vec6d end2 = plain( twice.state( span.t1 ).value() );
    CHECK( ( end2 - expected2 ).norm() < 1e-12 * expected2.norm() );
}

TEST_CASE(
    "A burn's mass change: the partials against central differences (spec 0019 test 15)", "[srp][impulse][mass]" )
{
    const BurnArc span;
    const dyn::Model model = build_leo_model( false );
    const double isp = 1.0;              // s: a burn of metres per second takes a good part of the mass
    const Vec3d dv{ 1e-3, 5e-3, -2e-3 }; // km/s
    Variables vars;
    const auto x0 = vars.add( "x0", leo400() );
    vars.add( "Cd", 2.2 );
    vars.add( "Cr", 1.3 );
    const auto dvv = vars.add( "dv", dv );
    const std::vector< Tdb > boundary{ span.burn };
    const auto p = dyn::segment_parameter_values( model, vars, 2 ).value();
    // Eq. (4) on the dual dv.
    const Global ratio =
        exp( -sqrt( dvv[0] * dvv[0] + dvv[1] * dvv[1] + dvv[2] * dvv[2] ) / ( standard_gravity * isp ) );
    CHECK( std::abs( ratio.v - std::exp( -dv.norm() / standard_gravity ) ) < 1e-15 );
    CHECK( ratio.v < 0.62 );
    const std::vector< dyn::Impulse< lunorbit::math::Dynamic > > burn{
        { .boundary = 0, .delta_v = dvv, .mass_ratio = ratio }
    };
    const auto arc = dyn::propagate_segments( model, span.t0, x0, p, boundary, span.t1, fixed_steps(), burn ).value();
    const auto end = arc.state( span.t1 ).value();
    const Vec6d value = by_hand( model, leo400(), dv, 2.2, 1.3, isp );
    CHECK( ( plain( end ) - value ).norm() < 1e-12 * value.norm() );

    // dv: through the jump and through the mass.
    const Eigen::MatrixXd j_dv = vars.at( end, "dv" ).value();
    for ( int c = 0; c < 3; ++c )
    {
        // The rocket equation at 1 s bends over 1e-2 km/s: a step of 1e-4 km/s leaves 3e-6 of the smaller columns.
        const double h = 1e-5;
        Vec3d plus = dv;
        Vec3d minus = dv;
        plus[c] += h;
        minus[c] -= h;
        const Eigen::VectorXd difference =
            ( by_hand( model, leo400(), plus, 2.2, 1.3, isp ) - by_hand( model, leo400(), minus, 2.2, 1.3, isp ) ) /
            ( 2.0 * h );
        UNSCOPED_INFO( "dv[" << c << "]: " << ( j_dv.col( c ) - difference ).norm() / difference.norm() );
        CHECK( ( j_dv.col( c ) - difference ).norm() < 1e-6 * difference.norm() );
    }
    // The test resolves the mass's part of the column: without it the column is another by far more than 1e-6.
    const std::vector< dyn::Impulse< lunorbit::math::Dynamic > > constant{
        { .boundary = 0, .delta_v = dvv, .mass_ratio = Global{ ratio.v } }
    };
    const auto frozen =
        dyn::propagate_segments( model, span.t0, x0, p, boundary, span.t1, fixed_steps(), constant ).value();
    const Eigen::MatrixXd j_frozen = vars.at( frozen.state( span.t1 ).value(), "dv" ).value();
    UNSCOPED_INFO( "the mass's part of the dv columns: " << ( j_dv - j_frozen ).norm() / j_dv.norm() );
    CHECK( ( j_dv - j_frozen ).norm() > 1e-4 * j_dv.norm() );

    // x0, Cd and Cr through the burn.
    const Eigen::MatrixXd j_x0 = vars.at( end, "x0" ).value();
    for ( int c = 0; c < 6; ++c )
    {
        const double h = c < 3 ? 1e-3 : 1e-6;
        Vec6d plus = leo400();
        Vec6d minus = leo400();
        plus[c] += h;
        minus[c] -= h;
        const Eigen::VectorXd difference =
            ( by_hand( model, plus, dv, 2.2, 1.3, isp ) - by_hand( model, minus, dv, 2.2, 1.3, isp ) ) / ( 2.0 * h );
        CHECK( ( j_x0.col( c ) - difference ).norm() < 1e-6 * difference.norm() );
    }
    const Eigen::VectorXd d_cd = ( by_hand( model, leo400(), dv, 2.2 + 1e-3, 1.3, isp ) -
                                   by_hand( model, leo400(), dv, 2.2 - 1e-3, 1.3, isp ) ) /
                                 2e-3;
    // Radiation pressure moves the orbit by millimetres: a long step, the response being linear.
    const Eigen::VectorXd d_cr =
        ( by_hand( model, leo400(), dv, 2.2, 1.3 + 0.3, isp ) - by_hand( model, leo400(), dv, 2.2, 1.3 - 0.3, isp ) ) /
        0.6;
    CHECK( ( vars.at( end, "Cd" ).value().col( 0 ) - d_cd ).norm() < 1e-6 * d_cd.norm() );
    CHECK( ( vars.at( end, "Cr" ).value().col( 0 ) - d_cr ).norm() < 1e-6 * d_cr.norm() );
}

TEST_CASE( "A burn's mass change: what a model must have (spec 0019 revision 4)", "[srp][impulse][mass]" )
{
    const auto scales = dyn::mass_scales( build_leo_model( true ) ).value();
    CHECK( scales.mass == 100.0 );
    CHECK( scales.parameters == std::vector< std::size_t >{ 0, 1 } );

    const auto message = []( dyn::ModelDescription d )
    {
        const auto found = dyn::mass_scales( dyn::build( std::move( d ) ).value() );
        return found ? std::string{} : found.error().message;
    };
    dyn::ModelDescription unscaled = leo_description( true );
    std::get< dyn::SolarRadiationPressure >( unscaled.dynamics.forces[3] ).scale.clear();
    CHECK( message( unscaled ).starts_with( "dynamics.forces[3] has no scale parameter" ) );
    dyn::ModelDescription two_masses = leo_description( true );
    std::get< dyn::Drag >( two_masses.dynamics.forces[2] ).mass = 90.0;
    CHECK( message( two_masses ).contains( "one spacecraft has one mass" ) );
    dyn::ModelDescription shared = leo_description( true );
    std::get< dyn::PointMass >( shared.dynamics.forces[0] ).scale = "Cd";
    CHECK( message( shared ).starts_with( "parameter 'Cd' scales a term with a mass and one without" ) );
    dyn::ModelDescription gravity = leo_description( true );
    gravity.dynamics.forces.resize( 2 );
    CHECK( message( gravity ).starts_with( "the model has no drag or radiation pressure term" ) );

    // A burn cannot take all of the mass, and a model without a mass cannot take a mass change.
    const BurnArc span;
    const dyn::Model model = build_leo_model( true );
    Variables vars;
    const auto x0 = vars.add( "x0", leo400() );
    const auto dvv = vars.add( "dv", Vec3d{ 0.0, 1e-5, 0.0 } );
    const std::vector< Tdb > boundary{ span.burn };
    const auto p = dyn::segment_parameter_values( model, vars, 2 ).value();
    const std::vector< dyn::Impulse< lunorbit::math::Dynamic > > nothing_left{
        { .boundary = 0, .delta_v = dvv, .mass_ratio = Global{ 0.0 } }
    };
    const auto refused =
        dyn::propagate_segments( model, span.t0, x0, p, boundary, span.t1, fixed_steps(), nothing_left );
    REQUIRE( !refused );
    CHECK( refused.error().message.contains( "a mass ratio of 0" ) );
    const dyn::Model massless = dyn::build( std::move( gravity ) ).value();
    const auto pm = dyn::segment_parameter_values( massless, vars, 2 ).value();
    const std::vector< dyn::Impulse< lunorbit::math::Dynamic > > burn{
        { .boundary = 0, .delta_v = dvv, .mass_ratio = Global{ 0.9 } }
    };
    const auto no_mass = dyn::propagate_segments( massless, span.t0, x0, pm, boundary, span.t1, fixed_steps(), burn );
    REQUIRE( !no_mass );
    CHECK( no_mass.error().message.contains( "no mass to change" ) );
}

namespace
{

// Spec 0026: the LEO model with a parameter "mass" (nominal: the terms' mass) named by its drag and SRP terms.
dyn::ModelDescription with_mass_parameter( dyn::ModelDescription d, double nominal = 100.0 )
{
    d.parameters.push_back( { .name = "mass", .value = nominal } );
    std::get< dyn::Drag >( d.dynamics.forces[2] ).mass_parameter = "mass";
    std::get< dyn::SolarRadiationPressure >( d.dynamics.forces[3] ).mass_parameter = "mass";
    return d;
}

} // namespace

TEST_CASE( "The mass as a parameter: bit for bit at its nominal value (spec 0026 test 1)", "[srp][mass][spec0026]" )
{
    const BurnArc span;
    const dyn::Model model = build_leo_model( true );
    const dyn::Model massed = dyn::build( with_mass_parameter( leo_description( true ) ) ).value();
    Variables a;
    const auto xa = a.add( "x0", leo400() );
    a.add( "Cd", 2.2 );
    a.add( "Cr", 1.3 );
    Variables b;
    const auto xb = b.add( "x0", leo400() );
    b.add( "Cd", 2.2 );
    b.add( "Cr", 1.3 );
    const std::vector< Tdb > boundary{ span.burn };
    const auto arc =
        dyn::propagate_segments(
            model, span.t0, xa, dyn::segment_parameter_values( model, a, 2 ).value(), boundary, span.t1, fixed_steps() )
            .value();
    const auto other = dyn::propagate_segments(
                           massed, span.t0, xb, dyn::segment_parameter_values( massed, b, 2 ).value(), boundary,
                           span.t1, fixed_steps() )
                           .value();
    const auto x1 = arc.state( span.t1 ).value();
    const auto y1 = other.state( span.t1 ).value();
    for ( int i = 0; i < 6; ++i )
    {
        CHECK( x1[i].v == y1[i].v );
        REQUIRE( x1[i].d.size() == y1[i].d.size() );
        for ( std::size_t j = 0; j < x1[i].d.size(); ++j )
        {
            CHECK( x1[i].d[j] == y1[i].d[j] ); // x0, Cd and Cr's columns
        }
    }
    CHECK( other.mass_ratio.empty() );
}

TEST_CASE( "A burn's mass change through the mass parameter (spec 0026 test 2)", "[srp][impulse][mass][spec0026]" )
{
    const BurnArc span;
    const dyn::Model massed = dyn::build( with_mass_parameter( leo_description( true ) ) ).value();
    const dyn::Model lighter = build_leo_model( true, 90.0 );
    const auto scales = dyn::mass_scales( massed ).value();
    CHECK( scales.parameter == 2 );
    CHECK( scales.mass == 100.0 );
    CHECK( scales.parameters.empty() );
    Variables vars;
    const auto x0 = vars.add( "x0", leo400() );
    vars.add( "Cd", 2.2 );
    vars.add( "Cr", 1.3 );
    const Vec3d dv{ 0.0, 5e-5, 0.0 };
    const auto dvv = vars.add( "dv", dv );
    const std::vector< Tdb > boundary{ span.burn };
    const std::vector< dyn::Impulse< lunorbit::math::Dynamic > > burn{
        { .boundary = 0, .delta_v = dvv, .mass_ratio = Global{ 0.9 } }
    };
    const auto arc = dyn::propagate_segments(
                         massed, span.t0, x0, dyn::segment_parameter_values( massed, vars, 2 ).value(), boundary,
                         span.t1, fixed_steps(), burn )
                         .value();
    const Vec6d after = jumped( plain( arc.state( span.burn ).value() ), dv );
    const Vec6d expected = plain_arc( lighter, span.burn, after, 2.2, 1.3, span.t1 );
    const Vec6d end = plain( arc.state( span.t1 ).value() );
    UNSCOPED_INFO( "relative difference " << ( end - expected ).norm() / expected.norm() );
    CHECK( ( end - expected ).norm() < 1e-12 * expected.norm() );

    // Without scale parameters, which spec 0019 revision 4 needed: the same orbit with the coefficients in the terms.
    dyn::ModelDescription bare = with_mass_parameter( leo_description( true ) );
    auto& drag = std::get< dyn::Drag >( bare.dynamics.forces[2] );
    auto& srp = std::get< dyn::SolarRadiationPressure >( bare.dynamics.forces[3] );
    drag.scale.clear();
    drag.cd = 2.2;
    srp.scale.clear();
    srp.cr *= 1.3;
    const dyn::Model unscaled = dyn::build( std::move( bare ) ).value();
    Variables plain_vars;
    const auto y0 = plain_vars.add( "x0", leo400() );
    const auto dvy = plain_vars.add( "dv", dv );
    const std::vector< dyn::Impulse< lunorbit::math::Dynamic > > burn_y{
        { .boundary = 0, .delta_v = dvy, .mass_ratio = Global{ 0.9 } }
    };
    const auto bare_arc = dyn::propagate_segments(
                              unscaled, span.t0, y0, dyn::segment_parameter_values( unscaled, plain_vars, 2 ).value(),
                              boundary, span.t1, fixed_steps(), burn_y )
                              .value();
    const Vec6d bare_end = plain( bare_arc.state( span.t1 ).value() );
    UNSCOPED_INFO( "without scales " << ( bare_end - end ).norm() / end.norm() );
    CHECK( ( bare_end - end ).norm() < 1e-12 * end.norm() );
}

TEST_CASE( "The mass's partials and the model's checks (spec 0026 test 3)", "[srp][impulse][mass][spec0026]" )
{
    const BurnArc span;
    const dyn::Model massed = dyn::build( with_mass_parameter( leo_description( true ) ) ).value();
    const Vec3d dv{ 0.0, 5e-5, 0.0 };
    const Tdb second = span.burn + 1_h;
    const std::vector< Tdb > two{ span.burn, second };
    const auto end_at = [&]( double mass, Eigen::MatrixXd* columns )
    {
        Variables vars;
        const auto x0 = vars.add( "x0", leo400() );
        vars.add( "Cd", 2.2 );
        vars.add( "Cr", 1.3 );
        vars.add( "mass", mass );
        const auto dvv = vars.add( "dv", dv );
        const std::vector< dyn::Impulse< lunorbit::math::Dynamic > > burns{
            { .boundary = 0, .delta_v = dvv, .mass_ratio = Global{ 0.9 } },
            { .boundary = 1, .delta_v = dvv, .mass_ratio = Global{ 0.8 } }
        };
        const auto arc = dyn::propagate_segments(
                             massed, span.t0, x0, dyn::segment_parameter_values( massed, vars, 3 ).value(), two,
                             span.t1, fixed_steps(), burns )
                             .value();
        const auto x = arc.state( span.t1 ).value();
        if ( columns != nullptr )
        {
            *columns = vars.at( x, "mass" ).value();
        }
        return plain( x );
    };
    Eigen::MatrixXd column;
    const Vec6d nominal = end_at( 100.0, &column );
    const double h = 0.02; // kg: the truncation of a central difference of 1 / m is ( h / m )^2
    const Vec6d difference = ( end_at( 100.0 + h, nullptr ) - end_at( 100.0 - h, nullptr ) ) / ( 2.0 * h );
    REQUIRE( column.rows() == 6 );
    UNSCOPED_INFO(
        "d|r|/dm " << difference.head< 3 >().norm() * 1e6 << " mm/kg; relative error "
                   << ( column.col( 0 ) - difference ).norm() / difference.norm() );
    CHECK( ( column.col( 0 ) - difference ).norm() < 1e-6 * difference.norm() );
    CHECK( nominal.allFinite() );

    // The checks: one parameter, on every term with a mass, of one mass.
    const auto message = []( dyn::ModelDescription d )
    {
        const auto built = dyn::build( std::move( d ) );
        return built ? std::string{} : built.error().message;
    };
    dyn::ModelDescription half = with_mass_parameter( leo_description( true ) );
    std::get< dyn::SolarRadiationPressure >( half.dynamics.forces[3] ).mass_parameter.clear();
    CHECK( message( half ) == "a mass_parameter on every drag and radiation pressure term, or on none" );
    dyn::ModelDescription two_names = with_mass_parameter( leo_description( true ) );
    std::get< dyn::SolarRadiationPressure >( two_names.dynamics.forces[3] ).mass_parameter = "Cr";
    CHECK( message( two_names ) == "one spacecraft has one mass: every term names the same parameter" );
    dyn::ModelDescription two_masses = with_mass_parameter( leo_description( true ) );
    std::get< dyn::Drag >( two_masses.dynamics.forces[2] ).mass = 90.0;
    CHECK( message( two_masses ).contains( "one spacecraft has one mass" ) );
    dyn::ModelDescription unknown = with_mass_parameter( leo_description( true ) );
    std::get< dyn::Drag >( unknown.dynamics.forces[2] ).mass_parameter = "m";
    CHECK( message( unknown ) == "unknown parameter 'm'" );
}

TEST_CASE( "The mass as the state's seventh component, seven against six (spec 0026 test 5)", "[srp][mass][spec0026]" )
{
    const BurnArc span;
    const Tdb t1 = span.t0 + 24_h;
    const dyn::Model massed = dyn::build( with_mass_parameter( leo_description( true ) ) ).value();
    const dyn::Model light = build_leo_model( true, 90.0 );
    const dyn::Dop853Settings fixed{ .rtol = 1.0, .atol = 1.0, .h_max = 60.0, .h_initial = 60.0 };
    // Six components with the mass parameter at 90 kg.
    const std::vector< double > p6{ 2.2, 1.3, 90.0 };
    const auto six =
        dyn::propagate( massed.dynamics( std::span< const double >{ p6 } ).value(), fixed, span.t0, leo400(), t1 )
            .value();
    // Seven with the mass in the state (the parameter's nominal 100 kg is not used).
    const std::vector< double > p7{ 2.2, 1.3, 100.0 };
    Vec< double, 7 > x0;
    x0.head< 6 >() = leo400();
    x0[6] = 90.0;
    const auto seven =
        dyn::propagate( massed.mass_dynamics( std::span< const double >{ p7 } ).value(), fixed, span.t0, x0, t1 )
            .value();
    const Vec6d a = six.end.x;
    const Vec< double, 7 > b = seven.end.x;
    UNSCOPED_INFO( "seven against six " << ( b.head< 6 >() - a ).norm() / a.norm() );
    CHECK( ( b.head< 6 >() - a ).norm() <= 1e-15 * a.norm() );
    CHECK( b[6] == 90.0 ); // no flow
    // And against a model built with 90 kg.
    const std::vector< double > pl{ 2.2, 1.3 };
    const auto lighter =
        dyn::propagate( light.dynamics( std::span< const double >{ pl } ).value(), fixed, span.t0, leo400(), t1 )
            .value();
    UNSCOPED_INFO( "against a 90 kg model " << ( b.head< 6 >() - lighter.end.x ).norm() / lighter.end.x.norm() );
    CHECK( ( b.head< 6 >() - lighter.end.x ).norm() <= 1e-12 * lighter.end.x.norm() );
    // Adaptive steps: the mass, which does not change, takes no share of the error.
    const dyn::Dop853Settings adaptive{ .rtol = 1e-13, .atol = 1e-13 };
    const auto six_a =
        dyn::propagate( massed.dynamics( std::span< const double >{ p6 } ).value(), adaptive, span.t0, leo400(), t1 )
            .value();
    const auto seven_a =
        dyn::propagate( massed.mass_dynamics( std::span< const double >{ p7 } ).value(), adaptive, span.t0, x0, t1 )
            .value();
    const double apart = ( seven_a.end.x.head< 6 >() - six_a.end.x ).head< 3 >().norm();
    UNSCOPED_INFO( "adaptive: " << apart * 1e6 << " mm apart after a day" );
    CHECK( apart < 1e-6 ); // 1 mm
}

// --- The mass as the state's seventh component: the boundary and the segmented arc (spec 0026 increment 2) ---------

namespace
{

using Vec7d = Vec< double, 7 >;

// x with the mass m as its seventh component.
Vec7d with_mass( const Vec6d& x, double m )
{
    Vec7d y;
    y.head< 6 >() = x;
    y[6] = m;
    return y;
}

template< int N >
Vec< double, N > plain_n( const Vec< Global, N >& x )
{
    Vec< double, N > out;
    for ( int i = 0; i < N; ++i )
    {
        out[i] = x[i].v;
    }
    return out;
}

// Two burns of the same dv: at 3 h (spending 10 %) and at `second` (spending 20 % of what is left).
std::vector< dyn::Impulse< lunorbit::math::Dynamic > > two_burns( const Vec3< Global >& dv )
{
    return { { .boundary = 0, .delta_v = dv, .mass_ratio = Global{ 0.9 } },
             { .boundary = 1, .delta_v = dv, .mass_ratio = Global{ 0.8 } } };
}

// The seven-component segmented arc in double: the state at t1 from x0 (with its mass) through the two burns.
Vec7d seven_end(
    const dyn::Model& model, const Tdb& t0, const Vec7d& x0, double cd, double cr, std::span< const Tdb > boundaries,
    const Tdb& t1, const Vec3d& dv )
{
    Vec< Global, 7 > x;
    for ( int i = 0; i < 7; ++i )
    {
        x[i] = Global{ x0[i] };
    }
    const Vec3< Global > dvg{ Global{ dv[0] }, Global{ dv[1] }, Global{ dv[2] } };
    std::vector< std::vector< Global > > p(
        boundaries.size() + 1, std::vector< Global >{ Global{ cd }, Global{ cr } } );
    const auto burns = two_burns( dvg );
    const auto arc = dyn::propagate_segments( model, t0, x, p, boundaries, t1, fixed_steps(), burns ).value();
    return plain_n( arc.state( t1 ).value() );
}

// Spec 0026 test 7: the six components with the mass a closed form of time, m( t ) = m0 + flow ( t - t0 ), through the
// model's acceleration with that mass: an integration in which the mass is not a state.
struct ClosedFormMass
{
    using Error = dyn::ModelError;
    dyn::MassModelDynamics< double > f;
    Tdb t0;
    double m0{ 0.0 };
    double flow{ 0.0 };

    lunorbit::Expected< Vec6d, Error > operator()( const Tdb& t_ref, const double& dt, const Vec6d& x ) const
    {
        Vec7d y;
        y.head< 6 >() = x;
        y[6] = m0 + flow * ( ( t_ref - t0 ).to_seconds() + dt );
        const auto d = f( t_ref, dt, y );
        if ( !d )
        {
            return lunorbit::Unexpected{ d.error() };
        }
        return Vec6d{ d->head< 6 >() };
    }
};

} // namespace

TEST_CASE(
    "Seven against six through two burns: the boundary and the segments (spec 0026 test 5)",
    "[srp][impulse][mass][spec0026]" )
{
    const BurnArc span;
    const Tdb t1 = span.t0 + 24_h;
    const std::vector< Tdb > two{ span.burn, span.t0 + 12_h };
    const dyn::Model massed = dyn::build( with_mass_parameter( leo_description( true ) ) ).value();
    const Vec3d dv{ 0.0, 5e-5, 0.0 };
    // Six components (increment 1): the mass parameter, set in each piece by the burns' ratios.
    Variables a;
    const auto xa = a.add( "x0", leo400() );
    a.add( "Cd", 2.2 );
    a.add( "Cr", 1.3 );
    a.add( "mass", 100.0 );
    const auto burns_a = two_burns( a.add( "dv", dv ) );
    const auto six = dyn::propagate_segments(
                         massed, span.t0, xa, dyn::segment_parameter_values( massed, a, 3 ).value(), two, t1,
                         fixed_steps(), burns_a )
                         .value();
    // Seven: the mass in the state; the mass parameter stays at its nominal value, which no term then uses.
    Variables b;
    const auto xb = b.add( "x0", with_mass( leo400(), 100.0 ) );
    b.add( "Cd", 2.2 );
    b.add( "Cr", 1.3 );
    const auto burns_b = two_burns( b.add( "dv", dv ) );
    const auto seven = dyn::propagate_segments(
                           massed, span.t0, xb, dyn::segment_parameter_values( massed, b, 3 ).value(), two, t1,
                           fixed_steps(), burns_b )
                           .value();
    CHECK( seven.mass_ratio.empty() );
    const auto x6 = six.state( t1 ).value();
    const auto x7 = seven.state( t1 ).value();
    const Vec6d e6 = plain( x6 );
    const Vec7d e7 = plain_n( x7 );
    UNSCOPED_INFO( "seven against six " << ( e7.head< 6 >() - e6 ).norm() / e6.norm() );
    CHECK( ( e7.head< 6 >() - e6 ).norm() < 1e-12 * e6.norm() );
    // The mass: the burns' to round-off, and the mass of each piece.
    CHECK( std::abs( e7[6] - 72.0 ) < 1e-13 );
    CHECK( std::abs( seven.values( span.burn + 1_h ).value()[6] - 90.0 ) < 1e-13 );
    CHECK( seven.values( span.t0 + 1_h ).value()[6] == 100.0 );
    // The mass's columns: d m( t1 ) / d m0 is the product of the ratios, d m / d( r0, v0 ) is zero, and the orbit's
    // column of m0 is the six-component arc's column of the mass parameter.
    const Eigen::MatrixXd d7 = b.at( x7, "x0" ).value();
    REQUIRE( d7.rows() == 7 );
    REQUIRE( d7.cols() == 7 );
    CHECK( std::abs( d7( 6, 6 ) - 0.72 ) < 1e-15 );
    CHECK( d7.row( 6 ).head< 6 >().cwiseAbs().maxCoeff() == 0.0 );
    const Eigen::MatrixXd dm6 = a.at( x6, "mass" ).value();
    const Eigen::VectorXd dm7 = d7.col( 6 ).head< 6 >();
    UNSCOPED_INFO(
        "d|r|/dm0 " << dm7.head< 3 >().norm() * 1e6 << " mm/kg; against the mass parameter's column "
                    << ( dm7 - dm6.col( 0 ) ).norm() / dm6.col( 0 ).norm() );
    CHECK( ( dm7 - dm6.col( 0 ) ).norm() < 1e-9 * dm6.col( 0 ).norm() );
    // The boundary alone (one piece, no burn) against the six-component boundary with the mass parameter at 90 kg.
    Variables c;
    const auto xc = c.add( "x0", with_mass( leo400(), 90.0 ) );
    const std::vector< Global > pc{ Global{ 2.2 }, Global{ 1.3 }, Global{ 100.0 } };
    const auto one = dyn::propagate_boundary( massed, span.t0, xc, pc, t1, fixed_steps() ).value();
    Vec< Global, 6 > x6c;
    for ( int i = 0; i < 6; ++i )
    {
        x6c[i] = Global{ leo400()[i] };
    }
    const std::vector< Global > p6{ Global{ 2.2 }, Global{ 1.3 }, Global{ 90.0 } };
    const auto one6 = dyn::propagate_boundary( massed, span.t0, x6c, p6, t1, fixed_steps() ).value();
    const Vec6d o6 = plain( one6.state( t1 ).value() );
    const Vec7d o7 = plain_n( one.state( t1 ).value() );
    CHECK( ( o7.head< 6 >() - o6 ).norm() <= 1e-15 * o6.norm() );
    CHECK( o7[6] == 90.0 );
    CHECK( one.local_columns() == 7 + 3 );
}

TEST_CASE(
    "The seven-component transition and the parameters' columns (spec 0026 test 6)", "[srp][impulse][mass][spec0026]" )
{
    const BurnArc span;
    const std::vector< Tdb > two{ span.burn, span.burn + 1_h };
    // Without occulters: the shadow contacts end steps where the state puts them, which differences would see.
    const dyn::Model model = build_leo_model( false );
    const Vec3d dv{ 0.0, 5e-5, 0.0 };
    const Vec7d x0 = with_mass( leo400(), 100.0 );
    Variables vars;
    const auto x = vars.add( "x0", x0 );
    vars.add( "Cd", 2.2 );
    vars.add( "Cr", 1.3 );
    const auto burns = two_burns( vars.add( "dv", dv ) );
    const auto arc = dyn::propagate_segments(
                         model, span.t0, x, dyn::segment_parameter_values( model, vars, 3 ).value(), two, span.t1,
                         fixed_steps(), burns )
                         .value();
    const auto end = arc.state( span.t1 ).value();
    const Eigen::MatrixXd phi = vars.at( end, "x0" ).value();
    const Eigen::MatrixXd psi = vars.at( end, { "Cd", "Cr" } ).value();
    // Central differences: 10 m, 1 cm/s, 0.02 kg (the truncation of 1 / m is ( h / m )^2), 1 % of Cd and 10 % of Cr.
    // Smaller steps meet the round-off of the fixed-step propagation (about 0.2 um in position after six hours): at
    // 10 cm and 0.1 mm/s the differences lie up to 3e-6 from the partials, falling as 1 / h.
    const std::array< double, 7 > h{ 1e-2, 1e-2, 1e-2, 1e-5, 1e-5, 1e-5, 0.02 };
    double worst = 0.0;
    for ( int j = 0; j < 7; ++j )
    {
        Vec7d up = x0;
        Vec7d down = x0;
        up[j] += h[static_cast< std::size_t >( j )];
        down[j] -= h[static_cast< std::size_t >( j )];
        const Vec7d difference = ( seven_end( model, span.t0, up, 2.2, 1.3, two, span.t1, dv ) -
                                   seven_end( model, span.t0, down, 2.2, 1.3, two, span.t1, dv ) ) /
                                 ( 2.0 * h[static_cast< std::size_t >( j )] );
        const double e = ( phi.col( j ) - difference ).norm() / difference.norm();
        UNSCOPED_INFO( "column " << j << ": relative error " << e );
        worst = std::max( worst, e );
    }
    CHECK( worst < 1e-6 );
    for ( int j = 0; j < 2; ++j )
    {
        const double hp = j == 0 ? 1e-2 * 2.2 : 0.1 * 1.3;
        const double dcd = j == 0 ? hp : 0.0;
        const double dcr = j == 1 ? hp : 0.0;
        const Vec7d difference = ( seven_end( model, span.t0, x0, 2.2 + dcd, 1.3 + dcr, two, span.t1, dv ) -
                                   seven_end( model, span.t0, x0, 2.2 - dcd, 1.3 - dcr, two, span.t1, dv ) ) /
                                 ( 2.0 * hp );
        const double e = ( psi.col( j ) - difference ).norm() / difference.norm();
        UNSCOPED_INFO( ( j == 0 ? "Cd" : "Cr" ) << ": relative error " << e );
        CHECK( e < 1e-6 );
        CHECK( psi( 6, j ) == 0.0 ); // the coefficients do not move the mass
    }
    UNSCOPED_INFO( "d|r|/dm0 after six hours and two burns: " << phi.col( 6 ).head< 3 >().norm() * 1e6 << " mm/kg" );
    CHECK( std::abs( phi( 6, 6 ) - 0.72 ) < 1e-15 );
}

TEST_CASE( "A constant flow against the closed form (spec 0026 test 7)", "[srp][mass][spec0026]" )
{
    const BurnArc span;
    const Tdb t1 = span.t0 + 24_h;
    const dyn::Model model = build_leo_model( false ); // no shadow: no contacts
    const double flow = -1e-4;                         // kg/s: 8.64 kg in a day
    const double m0 = 100.0;
    const dyn::Options tight{ .rtol = 1e-13, .atol = 1e-13 };
    Variables vars;
    const auto x = vars.add( "x0", with_mass( leo400(), m0 ) );
    const std::vector< Global > p{ Global{ 2.2 }, Global{ 1.3 } };
    const auto arc = dyn::propagate_boundary( model, span.t0, x, p, t1, tight, flow ).value();
    const auto end = arc.state( t1 ).value();
    const Vec7d e = plain_n( end );
    const double closed = m0 + flow * ( t1 - span.t0 ).to_seconds();
    UNSCOPED_INFO( "the mass after a day " << e[6] << " kg, " << ( e[6] - closed ) << " kg from the closed form" );
    CHECK( std::abs( e[6] - closed ) < 1e-12 );
    CHECK( std::abs( arc.state( span.t0 + 6_h ).value()[6].v - ( m0 + flow * 6.0 * 3600.0 ) ) < 1e-12 );
    // The orbit against the six components with the mass a closed form of time.
    const std::vector< double > pv{ 2.2, 1.3 };
    const ClosedFormMass f{
        .f = model.mass_dynamics( std::span< const double >{ pv } ).value(), .t0 = span.t0, .m0 = m0, .flow = flow
    };
    const dyn::Dop853Settings settings{ .rtol = 1e-13, .atol = 1e-13 };
    const auto quadrature = dyn::propagate( f, settings, span.t0, leo400(), t1 ).value();
    const double apart = ( e.head< 3 >() - quadrature.end.x.head< 3 >() ).norm();
    // And how far the flow moves the orbit: against the same arc without it.
    const auto constant = dyn::propagate_boundary( model, span.t0, x, p, t1, tight ).value();
    const double moved = ( e.head< 3 >() - plain_n( constant.state( t1 ).value() ).head< 3 >() ).norm();
    UNSCOPED_INFO(
        "against the closed-form mass " << apart * 1e6 << " mm; the flow moves the orbit " << moved * 1e3 << " m" );
    CHECK( apart < 1e-6 ); // 1 mm
    CHECK( moved > 1e-3 ); // the flow matters: more than a metre
    // The mass's own columns: d m / d m0 = 1 under a constant flow, and nothing else moves it.
    const Eigen::MatrixXd phi = vars.at( end, "x0" ).value();
    CHECK( phi( 6, 6 ) == 1.0 );
    CHECK( phi.row( 6 ).head< 6 >().cwiseAbs().maxCoeff() == 0.0 );
}

TEST_CASE( "Stormer-Cowell refuses the seven-component state (spec 0026 test 8)", "[srp][mass][spec0026]" )
{
    const BurnArc span;
    const dyn::Model& model = leo_model();
    const dyn::StormerCowellSettings sc{ .step = 20.0 };
    const std::vector< Global > p{ Global{ 2.2 }, Global{ 1.3 } };
    Vec< Global, 7 > x7;
    Vec< Global, 6 > x6;
    for ( int i = 0; i < 7; ++i )
    {
        x7[i] = Global{ with_mass( leo400(), 100.0 )[i] };
    }
    for ( int i = 0; i < 6; ++i )
    {
        x6[i] = Global{ leo400()[i] };
    }
    const auto alone = dyn::propagate_boundary( model, span.t0, x7, p, span.t1, sc );
    REQUIRE( !alone );
    CHECK( alone.error().message.contains( "Stormer-Cowell" ) );
    CHECK( alone.error().message.contains( "mass" ) );
    const std::vector< Tdb > two{ span.burn, span.burn + 1_h };
    const std::vector< std::vector< Global > > pp( 3, p );
    const Vec3< Global > dv{ Global{ 0.0 }, Global{ 5e-5 }, Global{ 0.0 } };
    const auto burns = two_burns( dv );
    const auto segmented = dyn::propagate_segments( model, span.t0, x7, pp, two, span.t1, sc, burns );
    REQUIRE( !segmented );
    CHECK( segmented.error().message.starts_with( "segment 0: Stormer-Cowell" ) );
    // The same model and burns on six components: Stormer-Cowell as in increment 1.
    const auto six = dyn::propagate_segments( model, span.t0, x6, pp, two, span.t1, sc, burns );
    CHECK( six.has_value() );
}

// ------------------------------------------------------------------------------------------------------------------
// Spec 0027 increment 1: the spacecraft block, the mass once for every term.

namespace
{

// The LEO model with its mass in a spacecraft block and the terms without one (and the mass parameter, if any, the
// spacecraft's).
dyn::ModelDescription with_spacecraft( dyn::ModelDescription d, const std::string& mass_parameter = {} )
{
    auto& drag = std::get< dyn::Drag >( d.dynamics.forces[2] );
    auto& srp = std::get< dyn::SolarRadiationPressure >( d.dynamics.forces[3] );
    d.spacecraft = dyn::SpacecraftDescription{ .mass = drag.mass, .mass_parameter = mass_parameter };
    drag.mass = 0.0;
    srp.mass = 0.0;
    drag.mass_parameter.clear();
    srp.mass_parameter.clear();
    return d;
}

} // namespace

TEST_CASE( "The spacecraft block builds the same model (spec 0027 test 1)", "[srp][mass][spacecraft][spec0027]" )
{
    const BurnArc span;
    for ( const bool massed : { false, true } )
    {
        INFO( ( massed ? "with the mass parameter" : "without a mass parameter" ) );
        const dyn::ModelDescription terms =
            massed ? with_mass_parameter( leo_description( true ) ) : leo_description( true );
        const dyn::Model plain = dyn::build( terms ).value();
        const dyn::Model block = dyn::build( with_spacecraft( terms, massed ? "mass" : "" ) ).value();
        // The block is read into the terms: the models' descriptions are the same.
        CHECK( dyn::write_model( block.description() ) == dyn::write_model( plain.description() ) );
        CHECK( !block.description().spacecraft );

        Variables a;
        const auto xa = a.add( "x0", leo400() );
        a.add( "Cd", 2.2 );
        a.add( "Cr", 1.3 );
        Variables b;
        const auto xb = b.add( "x0", leo400() );
        b.add( "Cd", 2.2 );
        b.add( "Cr", 1.3 );
        const std::vector< Tdb > boundary{ span.burn };
        const auto one = dyn::propagate_segments(
                             plain, span.t0, xa, dyn::segment_parameter_values( plain, a, 2 ).value(), boundary,
                             span.t1, fixed_steps() )
                             .value();
        const auto other = dyn::propagate_segments(
                               block, span.t0, xb, dyn::segment_parameter_values( block, b, 2 ).value(), boundary,
                               span.t1, fixed_steps() )
                               .value();
        const auto x1 = one.state( span.t1 ).value();
        const auto y1 = other.state( span.t1 ).value();
        for ( int i = 0; i < 6; ++i )
        {
            CHECK( x1[i].v == y1[i].v );
            REQUIRE( x1[i].d.size() == y1[i].d.size() );
            for ( std::size_t j = 0; j < x1[i].d.size(); ++j )
            {
                CHECK( x1[i].d[j] == y1[i].d[j] ); // x0, Cd and Cr's columns
            }
        }
    }
}

TEST_CASE( "The spacecraft block's refusals (spec 0027 test 2)", "[srp][mass][spacecraft][spec0027]" )
{
    const auto error = []( const dyn::ModelDescription& m )
    {
        const auto built = dyn::build( m );
        REQUIRE( !built );
        return built.error().path + ": " + built.error().message;
    };
    const dyn::ModelDescription block = with_spacecraft( leo_description( true ) );
    {
        auto m = block;
        std::get< dyn::Drag >( m.dynamics.forces[2] ).mass = 100.0;
        CHECK(
            error( m ) == "dynamics.forces[2].mass: drag gives a mass beside the spacecraft's: give it once, in "
                          "spacecraft" );
    }
    {
        auto m = with_spacecraft( with_mass_parameter( leo_description( true ) ), "mass" );
        std::get< dyn::SolarRadiationPressure >( m.dynamics.forces[3] ).mass_parameter = "mass";
        CHECK(
            error( m ) == "dynamics.forces[3].mass_parameter: solar_radiation_pressure names a mass parameter "
                          "beside the spacecraft: give it once, in spacecraft" );
    }
    {
        auto m = leo_description( true );
        std::get< dyn::Drag >( m.dynamics.forces[2] ).mass = 0.0;
        CHECK( error( m ) == "dynamics.forces[2].mass: drag needs a mass: the term's or the spacecraft's" );
    }
    for ( const double mass : { 0.0, -5.0 } )
    {
        auto m = block;
        m.spacecraft = dyn::SpacecraftDescription{ .mass = mass };
        CHECK( error( m ) == "spacecraft.mass: mass must be positive" );
    }
    {
        auto m = block;
        m.spacecraft = dyn::SpacecraftDescription{ .mass = 100.0, .mass_parameter = "m0" };
        CHECK( error( m ) == "spacecraft.mass_parameter: unknown parameter 'm0'" );
    }
    // A model without a drag or radiation pressure term may have a spacecraft: nothing takes its mass.
    {
        auto m = block;
        m.dynamics.forces.resize( 2 );
        CHECK( dyn::build( m ).has_value() );
    }
}

TEST_CASE( "The spacecraft block in model files (spec 0027 test 3)", "[srp][mass][spacecraft][model_config][spec0027]" )
{
    const dyn::ModelDescription block = with_spacecraft( with_mass_parameter( leo_description( true ) ), "mass" );
    const std::string text = dyn::write_model( block );
    CHECK( text.contains( "spacecraft:" ) );
    CHECK( text.contains( "mass_parameter: mass" ) );
    const auto again = dyn::read_model( text );
    REQUIRE( again );
    CHECK( dyn::write_model( *again ) == text );
    REQUIRE( again->spacecraft );
    CHECK( again->spacecraft.value_or( dyn::SpacecraftDescription{} ).mass == 100.0 );
    CHECK( std::get< dyn::Drag >( again->dynamics.forces[2] ).mass == 0.0 );
    // The masses in the terms, as every model file before spec 0027, read as before.
    const auto terms = dyn::read_model( dyn::write_model( leo_description( true ) ) );
    REQUIRE( terms );
    CHECK( !terms->spacecraft );
    CHECK( std::get< dyn::Drag >( terms->dynamics.forces[2] ).mass == 100.0 );
}

} // namespace lunorbit_unity_id

void lunorbit::dynamics::test::check_model_srp( const Json& reference, double sunlit_limit, double shadow_limit )
{
    lunorbit_unity_id::model_srp_against( reference, sunlit_limit, shadow_limit );
}
