// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Atmospheric drag (spec 0014, increment 1, tests 1 to 5): the geodetic height and the drag term against an
// independent mpmath evaluation (oracle/independent/gen_drag_reference.py), the Jacobian against the complex step,
// the model against the same term on ERFA's Earth rotation (oracle/independent/gen_force_reference.py), model
// files, and propagation.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <numbers>
#include <span>
#include <sstream>
#include <string>
#include <string_view>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/dop853.hpp"
#include "lunorbit/dynamics/drag.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/model_boundary.hpp"
#include "lunorbit/dynamics/host/model_config.hpp"
#include "lunorbit/dynamics/host/stormer_cowell.hpp"
#include "lunorbit/dynamics/host/trajectory.hpp"
#include "lunorbit/dynamics/host/two_pass.hpp"
#include "lunorbit/dynamics/model.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/host/epoch_text.hpp"

#include "complex_step.hpp"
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
using lunorbit::dynamics::test::CStep;
using Tdb = tf::Epoch< tf::TimeScale::TDB >;
using D1 = lunorbit::math::Dual< double, lunorbit::math::Static< 1 > >;
using D3 = lunorbit::math::Dual< double, lunorbit::math::Static< 3 > >;
using D6 = lunorbit::math::Dual< double, lunorbit::math::Static< 6 > >;
using D7 = lunorbit::math::Dual< double, lunorbit::math::Static< 7 > >;
using namespace tf::literals;

// The constants of the reference files (spec 0014 test 8): WGS 84, and the stage-2 drag in internal units.
constexpr dyn::Ellipsoid wgs84{ .equatorial_radius = 6378.137, .flattening = 1.0 / 298.257223563 };
constexpr dyn::DragData stage2_drag{
    .ballistic = 2.2 * 1e-6 / 100.0,
    .density = { .reference_height = 400.0, .reference_density = 3.725e-3, .scale_height = 58.515 },
    .shape = wgs84
};

Tdb tdb( std::string_view text )
{
    return tf::parse_epoch< tf::TimeScale::TDB >( text ).value();
}

bool same_bits( double a, double b )
{
    return std::bit_cast< std::uint64_t >( a ) == std::bit_cast< std::uint64_t >( b );
}

struct HeightCase
{
    Vec3d r{ Vec3d::Zero() };
    double h{ 0.0 };
    Vec3d normal{ Vec3d::Zero() };
};

struct DragCase
{
    Mat3d rot{ Mat3d::Zero() };
    Mat3d w{ Mat3d::Zero() };
    Vec3d r{ Vec3d::Zero() };
    Vec3d v{ Vec3d::Zero() };
    Vec3d a{ Vec3d::Zero() };
};

struct Reference
{
    std::vector< HeightCase > heights;
    std::vector< DragCase > drag;
};

const Reference& reference()
{
    static const Reference ref = []
    {
        Reference out;
        std::ifstream in{ LUNORBIT_DRAG_REFERENCE_PATH };
        std::string line;
        while ( std::getline( in, line ) )
        {
            std::istringstream s{ line };
            std::string kind;
            s >> kind;
            if ( kind == "h" )
            {
                HeightCase c;
                s >> c.r[0] >> c.r[1] >> c.r[2] >> c.h >> c.normal[0] >> c.normal[1] >> c.normal[2];
                out.heights.push_back( c );
            }
            else if ( kind == "a" )
            {
                DragCase c;
                for ( int i = 0; i < 9; ++i )
                {
                    s >> c.rot( i / 3, i % 3 );
                }
                for ( int i = 0; i < 9; ++i )
                {
                    s >> c.w( i / 3, i % 3 );
                }
                s >> c.r[0] >> c.r[1] >> c.r[2] >> c.v[0] >> c.v[1] >> c.v[2] >> c.a[0] >> c.a[1] >> c.a[2];
                out.drag.push_back( c );
            }
        }
        return out;
    }();
    return ref;
}

dyn::EarthOrientationDescription orientation( const char* eop )
{
    const std::string tables = LUNORBIT_IERS_TABLES_DIR;
    return dyn::EarthOrientationDescription{
        .precession_nutation = { tables + "/tab5.2a.txt", tables + "/tab5.2b.txt", tables + "/tab5.2d.txt" }, .eop = eop
    };
}

dyn::BodyDescription earth()
{
    return { .name = "Earth",
             .naif_id = 399,
             .gm = 398600.4415,
             .radius = 6378.13646,
             .shape = dyn::ShapeDescription{ .equatorial_radius = wgs84.equatorial_radius,
                                             .flattening = wgs84.flattening } };
}

dyn::Drag stage2( double cd = 2.2, std::string scale = {} )
{
    return dyn::Drag{ .body = "Earth",
                      .scale = std::move( scale ),
                      .area = 1e-6,
                      .mass = 100.0,
                      .cd = cd,
                      .atmosphere = dyn::ExponentialAtmosphere{
                          .reference_height = 400.0, .reference_density = 3.725e-3, .scale_height = 58.515 } };
}

dyn::SpanDescription week()
{
    return { .start = tdb( "2026-01-01T00:00:00 TDB" ), .end = tdb( "2026-01-08T00:00:00 TDB" ) };
}

// Drag alone, ITRF with EOP of zero.
dyn::Model drag_only( dyn::Drag drag, std::vector< dyn::ParameterDescription > parameters = {} )
{
    dyn::ModelDescription d;
    d.bodies = { earth() };
    d.parameters = std::move( parameters );
    d.earth_orientation = orientation( LUNORBIT_EOP_ZERO_2026_PATH );
    d.dynamics = { .name = "drag", .center = "Earth", .span = week(), .forces = { std::move( drag ) } };
    return dyn::build( std::move( d ) ).value();
}

// Point mass, EIGEN-5C 8 x 8 and drag (cd as the parameter Cd); ITRF from the 2026 EOP excerpt.
const dyn::Model& leo_model()
{
    static const dyn::Model m = []
    {
        dyn::ModelDescription d;
        d.bodies = { earth() };
        d.parameters = { { .name = "Cd", .value = 2.2 } };
        d.earth_orientation = orientation( LUNORBIT_EOP_2026_PATH );
        d.dynamics = { .name = "LEO drag",
                       .center = "Earth",
                       .span = week(),
                       .forces = { dyn::PointMass{ .body = "Earth" },
                                   dyn::SphericalHarmonics{
                                       .body = "Earth", .field = LUNORBIT_EIGEN5C_PATH, .degree = 8, .order = 8 },
                                   stage2( 1.0, "Cd" ) } };
        return dyn::build( std::move( d ) ).value();
    }();
    return m;
}

// Circular at 400 km, inclination 51.6 deg.
Vec6d leo400()
{
    const double r = 6378.137 + 400.0;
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

TEST_CASE( "Geodetic height against mpmath (spec 0014 test 1)", "[drag]" )
{
    const auto& ref = reference().heights;
    REQUIRE( ref.size() == 154 );
    double e_h = 0.0;
    double e_normal = 0.0;
    for ( const HeightCase& c : ref )
    {
        e_h = std::max( e_h, std::abs( dyn::geodetic_height( c.r, wgs84 ) - c.h ) );
        if ( std::hypot( c.r[0], c.r[1] ) < 1e-3 )
        {
            continue; // on the z-axis the height has no derivative in x and y
        }
        Vec3< D3 > r;
        for ( int i = 0; i < 3; ++i )
        {
            r[i] = D3::variable( c.r[i], static_cast< std::size_t >( i ) );
        }
        const D3 h = dyn::geodetic_height( r, wgs84 );
        CHECK( same_bits( h.v, dyn::geodetic_height( c.r, wgs84 ) ) );
        for ( std::size_t i = 0; i < 3; ++i )
        {
            e_normal = std::max( e_normal, std::abs( h.d[i] - c.normal[static_cast< int >( i )] ) );
        }
    }
    UNSCOPED_INFO( "height " << e_h << " km, gradient " << e_normal );
    CHECK( e_h <= 1e-10 );
    CHECK( e_normal <= 1e-12 );
}

TEST_CASE( "Drag term against mpmath and its Jacobian against the complex step (spec 0014 test 2)", "[drag]" )
{
    const auto& ref = reference().drag;
    REQUIRE( ref.size() == 40 );
    double e_value = 0.0;
    double e_jacobian = 0.0;
    for ( const DragCase& c : ref )
    {
        const Vec3d a = dyn::drag_acceleration( c.r, c.v, c.rot, c.w, stage2_drag );
        e_value = std::max( e_value, ( a - c.a ).norm() / c.a.norm() );

        // Jacobian with respect to ( r, v ): duals against the complex step, column by column.
        Vec3< D6 > rd;
        Vec3< D6 > vd;
        for ( int i = 0; i < 3; ++i )
        {
            rd[i] = D6::variable( c.r[i], static_cast< std::size_t >( i ) );
            vd[i] = D6::variable( c.v[i], static_cast< std::size_t >( i ) + 3 );
        }
        const Vec3< D6 > ad = dyn::drag_acceleration( rd, vd, c.rot, c.w, stage2_drag );
        Eigen::Matrix< double, 3, 6 > jd;
        Eigen::Matrix< double, 3, 6 > jc;
        for ( int j = 0; j < 6; ++j )
        {
            constexpr double h = 1e-200;
            Vec3< CStep > rc;
            Vec3< CStep > vc;
            for ( int i = 0; i < 3; ++i )
            {
                rc[i] = CStep{ std::complex< double >{ c.r[i], j == i ? h : 0.0 } };
                vc[i] = CStep{ std::complex< double >{ c.v[i], j == i + 3 ? h : 0.0 } };
            }
            const Vec3< CStep > ac = dyn::drag_acceleration( rc, vc, c.rot, c.w, stage2_drag );
            for ( int i = 0; i < 3; ++i )
            {
                jc( i, j ) = ac[i].z.imag() / h;
                jd( i, j ) = ad[i].d[static_cast< std::size_t >( j )];
                CHECK( same_bits( ad[i].v, a[i] ) );
            }
        }
        e_jacobian = std::max( e_jacobian, relative( jd, jc ) );
    }
    UNSCOPED_INFO( "value " << e_value << ", Jacobian " << e_jacobian );
    // The density turns the height's round-off (an ulp of |r|) into |r| / H, about 120, ulps of the value.
    CHECK( e_value <= 1e-13 );
    CHECK( e_jacobian <= 1e-13 );
}

namespace
{

// The model's drag against a reference file's `cases` (force_support.hpp's check_model_drag).
void model_drag_against( const lunorbit::dynamics::test::Json& reference, double limit )
{
    const dyn::Model m = drag_only( stage2() );
    const auto f = m.dynamics();
    const auto& cases = reference["cases"];
    REQUIRE( cases.size() == 40 );
    double e_reference = 0.0;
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
            a_ref[static_cast< int >( i )] = cases[k]["drag_km_s2"][i].num();
        }
        const Vec3d a = f( t, 0.0, x ).value().tail< 3 >();
        e_reference = std::max( e_reference, ( a - a_ref ).norm() / a_ref.norm() );
    }
    UNSCOPED_INFO( "against the reference: " << e_reference );
    CHECK( e_reference <= limit );
}

} // namespace

TEST_CASE( "Drag in the model against the reference (spec 0014 test 3)", "[drag][model]" )
{
    // Measured 1.1e-12: the rate of spec 0011 (2)'s short series for TDB - TT against ERFA's full one, in the
    // atmosphere's velocity.
    model_drag_against( lunorbit::dynamics::test::load_json( LUNORBIT_FORCE_REFERENCE_PATH ), 1e-11 );
    const dyn::Model m = drag_only( stage2() );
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

    // c_D as a parameter: cd: 1, scale: Cd.
    const dyn::Model scaled = drag_only( stage2( 1.0, "Cd" ), { { .name = "Cd", .value = 2.2 } } );
    const Vec3d a_plain = f( t, 0.0, x ).value().tail< 3 >();
    const Vec3d a_scaled = scaled.dynamics()( t, 0.0, x ).value().tail< 3 >();
    CHECK( ( a_scaled - a_plain ).norm() <= 1e-15 * a_plain.norm() );

    // The parameter column against central differences.
    const std::array< D1, 1 > pd{ D1::variable( 2.2, 0 ) };
    const auto fp = scaled.dynamics( std::span< const D1 >{ pd } ).value();
    Vec< D1, 6 > xp;
    for ( int i = 0; i < 6; ++i )
    {
        xp[i] = D1{ x[i] };
    }
    const auto ap = fp( t, 0.0, xp ).value();
    constexpr double step = 1e-3;
    const std::array< double, 1 > up{ 2.2 + step };
    const std::array< double, 1 > down{ 2.2 - step };
    const Vec6d a_up = scaled.dynamics( std::span< const double >{ up } ).value()( t, 0.0, x ).value();
    const Vec6d a_down = scaled.dynamics( std::span< const double >{ down } ).value()( t, 0.0, x ).value();
    for ( int i = 3; i < 6; ++i )
    {
        const double fd_column = ( a_up[i] - a_down[i] ) / ( 2.0 * step );
        CHECK( std::abs( ap[i].d[0] - fd_column ) <= 1e-8 * a_plain.norm() );
    }
}

TEST_CASE( "Drag and shapes in model files (spec 0014 test 4)", "[drag][model_config]" )
{
    const std::string yaml = R"(schema_version: 1
bodies:
  - name: Earth
    naif_id: 399
    gm: 398600.4415 km^3/s^2
    shape:
      equatorial_radius: 6378.137 km
      flattening: 0.0033528106647474805
parameters:
  - name: Cd
    value: 2.2
dynamics:
  center: Earth
  forces:
    - type: drag
      body: Earth
      scale: Cd
      area: 1 m^2
      mass: 100 kg
      cd: 1
      atmosphere:
        type: exponential
        reference_height: 400 km
        reference_density: 3.725e-12 kg/m^3
        scale_height: 58.515 km
)";
    const auto d = dyn::read_model( yaml, "drag.yaml" );
    REQUIRE( d );
    REQUIRE( d->bodies[0].shape );
    const dyn::ShapeDescription shape = d->bodies[0].shape.value_or( dyn::ShapeDescription{} );
    CHECK( shape.equatorial_radius == 6378.137 );
    CHECK( shape.flattening == 0.0033528106647474805 );
    const auto& drag = std::get< dyn::Drag >( d->dynamics.forces[0] );
    CHECK( drag.area == 1e-6 );
    CHECK( drag.mass == 100.0 );
    CHECK( drag.cd == 1.0 );
    CHECK( drag.scale == "Cd" );
    const auto& atmosphere = std::get< dyn::ExponentialAtmosphere >( drag.atmosphere );
    CHECK( atmosphere.reference_height == 400.0 );
    CHECK( atmosphere.reference_density == 3.725e-3 );
    CHECK( atmosphere.scale_height == 58.515 );
    // Written and read back, bit for bit.
    const auto again = dyn::read_model( dyn::write_model( *d ) );
    REQUIRE( again );
    CHECK( dyn::write_model( *again ) == dyn::write_model( *d ) );
    CHECK( lunorbit::config::same( *again, *d ) );

    // Build errors name their path.
    const auto error = []( const dyn::ModelDescription& m ) { return dyn::build( m ).error(); };
    dyn::ModelDescription base;
    base.bodies = { earth() };
    base.earth_orientation = orientation( LUNORBIT_EOP_ZERO_2026_PATH );
    base.dynamics = { .center = "Earth", .span = week(), .forces = { stage2() } };
    REQUIRE( dyn::build( base ) );
    {
        auto m = base;
        m.earth_orientation.reset();
        CHECK( error( m ).message == "drag needs the model's earth_orientation" );
    }
    {
        auto m = base;
        m.bodies[0].shape.reset();
        CHECK( error( m ).message == "drag needs a shape for the centre 'Earth'" );
    }
    {
        auto m = base;
        m.bodies[0].shape = dyn::ShapeDescription{ .equatorial_radius = 6378.137, .flattening = 1.0 };
        CHECK( error( m ).path == "bodies[0].shape" );
    }
    {
        auto m = base;
        m.bodies[0].naif_id = 499;
        CHECK( error( m ).message == "drag needs the Earth (NAIF 399) as the centre" );
    }
    const auto drag_error = [&]( auto change )
    {
        auto m = base;
        change( std::get< dyn::Drag >( m.dynamics.forces[0] ) );
        return error( m ).path;
    };
    CHECK( drag_error( []( dyn::Drag& x ) { x.area = 0.0; } ) == "dynamics.forces[0].area" );
    CHECK( drag_error( []( dyn::Drag& x ) { x.mass = -1.0; } ) == "dynamics.forces[0].mass" );
    CHECK( drag_error( []( dyn::Drag& x ) { x.cd = std::nan( "" ); } ) == "dynamics.forces[0].cd" );
    CHECK(
        drag_error( []( dyn::Drag& x )
                    { std::get< dyn::ExponentialAtmosphere >( x.atmosphere ).reference_density = 0.0; } ) ==
        "dynamics.forces[0].atmosphere.reference_density" );
    CHECK(
        drag_error( []( dyn::Drag& x )
                    { std::get< dyn::ExponentialAtmosphere >( x.atmosphere ).scale_height = 0.0; } ) ==
        "dynamics.forces[0].atmosphere.scale_height" );
}

TEST_CASE(
    "LEO with drag: DOP853, Stormer-Cowell and the two-pass STM with the Cd column (spec 0014 test 5)",
    "[drag][model]" )
{
    const dyn::Model& m = leo_model();
    const Tdb t0 = tdb( "2026-01-01T00:00:00 TDB" );
    const Tdb t1 = t0 + 1_day;
    const Vec6d x0 = leo400();
    const auto f = m.dynamics();
    const auto at = []( const auto& traj, const Tdb& t ) { return Vec6d{ traj.state( t ).value() }; };
    const auto reference = dyn::propagate( f, dyn::Dop853Settings{ .rtol = 1e-15, .atol = 1e-15 }, t0, x0, t1 ).value();
    const auto dop = dyn::propagate( f, dyn::Dop853Settings{ .rtol = 1e-13, .atol = 1e-13 }, t0, x0, t1 ).value();
    const double step = dyn::stormer_cowell_step( m, x0 ).value();
    const auto sc = dyn::propagate_stormer_cowell( f, dyn::StormerCowellSettings{ .step = step }, t0, x0, t1 ).value();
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

    // The STM and the Cd column: two-pass against co-propagation at 1e-14.
    const std::array< D7, 1 > pd{ D7::variable( 2.2, 6 ) };
    const auto fd = m.dynamics( std::span< const D7 >{ pd } ).value();
    Vec< D7, 6 > xd;
    for ( int i = 0; i < 6; ++i )
    {
        xd[i] = D7::variable( x0[i], static_cast< std::size_t >( i ) );
    }
    const auto co = dyn::propagate( fd, dyn::Dop853Settings{ .rtol = 1e-14, .atol = 1e-14 }, t0, xd, t1 ).value();
    Eigen::Matrix< double, 6, 7 > l_co;
    for ( int i = 0; i < 6; ++i )
    {
        for ( int j = 0; j < 7; ++j )
        {
            l_co( i, j ) = co.end.x[i].d[static_cast< std::size_t >( j )];
        }
    }
    const std::array< double, 1 > p{ 2.2 };
    const dyn::TwoPassOptions options{ .state = { .rtol = 1e-13, .atol = 1e-13 }, .threads = 1 };
    const auto two = dyn::propagate_two_pass( m, t0, x0, p, t1, options ).value();
    const auto lt = two.local( t1 ).value();
    const double e_phi = relative( lt.phi, l_co.leftCols< 6 >() );
    const double e_cd = relative( lt.psi, l_co.rightCols< 1 >() );
    UNSCOPED_INFO( "two-pass against co-propagation: STM " << e_phi << ", Cd column " << e_cd );
    CHECK( e_phi <= 1e-8 );
    CHECK( e_cd <= 1e-8 );
}

} // namespace lunorbit_unity_id

void lunorbit::dynamics::test::check_model_drag( const Json& reference, double limit )
{
    lunorbit_unity_id::model_drag_against( reference, limit );
}
