// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// The Moon's gravity field (spec 0035): the SHADR reader on synthetic tables and on GL1800F's first records (test 1);
// GL1800F's field against mpmath (test 3); the term in the Moon's PA, ME and IAU axes against SPICE's rotation, its
// epoch partial, and the build's checks (test 4); a low lunar orbit's day against SciPy (test 5).
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <format>
#include <fstream>
#include <optional>
#include <print>
#include <sstream>
#include <string>
#include <string_view>
#include <utility>
#include <variant>
#include <vector>

#include <catch2/catch_test_macros.hpp>
#include <unistd.h>

#include "lunorbit/dynamics/gravity_field.hpp"
#include "lunorbit/dynamics/host/gravity_field.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/trajectory.hpp"
#include "lunorbit/dynamics/host/universe.hpp"
#include "lunorbit/dynamics/host/universe_config.hpp"
#include "lunorbit/dynamics/model.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/axes.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/text_kernel.hpp"
#include "lunorbit/time_frames/pck.hpp"

#include "spk_test_support.hpp"

namespace lunorbit_unity_id
{

namespace
{

namespace dyn = lunorbit::dynamics;

// A table to degree 3 (header and lines in GL1800F's layout), its lines ended by `end`.
std::string shadr_table( std::string_view end, std::string_view state = "1", std::string_view longitude = "0.0" )
{
    std::string t = std::string{ " 0.1738000000000000E+04, 0.4902800306330200E+04, 0.6325100000000000E-05,    3,    3,"
                                 "    " } +
                    std::string{ state } + ", " + std::string{ longitude } + ", 0.0000000000000000E+00   " +
                    std::string{ end };
    const std::array lines{
        "    1,    0, 0.0000000000000000E+00, 0.0000000000000000E+00, 0.0000000000000000E+00, 0.0E+00",
        "    1,    1, 0.0000000000000000E+00, 0.0000000000000000E+00, 0.0000000000000000E+00, 0.0E+00",
        "    2,    0,-0.9088016373139000E-04, 0.0000000000000000E+00, 0.4593682635805000E-11, 0.0E+00",
        "    2,    1, 0.2312041833498000E-09, 0.1039121337695000E-08, 0.1303864780869000E-11, 0.1E-11",
        "    2,    2, 0.3467294156070000E-04,-0.9348916860847000E-10, 0.7319741224112999E-11, 0.1E-11",
        "    3,    0,-0.3197247000000000E-05, 0.0000000000000000E+00, 0.1000000000000000E-11, 0.0E+00",
        "    3,    1, 0.2636600000000000E-04, 0.5446000000000000E-05, 0.1000000000000000E-11, 0.1E-11",
        "    3,    2, 0.1418000000000000E-04, 0.4877000000000000E-05, 0.1000000000000000E-11, 0.1E-11",
        "    3,    3, 0.1228000000000000E-04,-0.1775000000000000E-05, 0.1000000000000000E-11, 0.1E-11",
    };
    for ( const std::string_view line : lines )
    {
        t += std::string{ line } + "             " + std::string{ end };
    }
    return t;
}

std::filesystem::path written( std::string_view name, const std::string& text )
{
    // A folder of this process's own: the file's name is the model's.
    const auto folder = std::filesystem::temp_directory_path() / std::format( "lunorbit_moon_field_{}", ::getpid() );
    std::filesystem::create_directories( folder );
    const auto path = folder / name;
    std::ofstream( path, std::ios::binary ) << text;
    return path;
}

} // namespace

TEST_CASE( "SHADR reader: synthetic tables (spec 0035 test 1)", "[gravity_field][moon]" )
{
    for ( const std::string_view end : { "\r\n", "\n" } )
    {
        const auto path = written( "lunorbit_field_sha.tab", shadr_table( end ) );
        const auto f = dyn::read_shadr( path );
        REQUIRE( f );
        CHECK( f->model_name == "lunorbit_field_sha" );
        CHECK( f->gm == 4902.8003063302 );
        CHECK( f->radius == 1738.0 );
        CHECK( f->max_degree == 3 );
        CHECK( f->coefficients[dyn::triangle_index( 2, 0 )].c == -0.9088016373139e-04 );
        CHECK( f->coefficients[dyn::triangle_index( 2, 2 )].s == -0.9348916860847e-10 );
        CHECK( f->coefficients[dyn::triangle_index( 3, 3 )].s == -0.1775e-05 );
        CHECK( !f->coefficients[dyn::triangle_index( 3, 3 )].time_variable );
        // To a lower degree: the lines beyond it are not read; read_field tells the kind by its first line.
        const auto two = dyn::read_field( path, 2 );
        REQUIRE( two );
        CHECK( two->max_degree == 2 );
        CHECK( two->coefficients.size() == dyn::triangle_index( 2, 2 ) + 1 );
        CHECK( dyn::build_gravity_field( *two, 2, 2 ).value().c[dyn::triangle_index( 2, 2 )] == 0.3467294156070e-04 );
        std::filesystem::remove( path );
    }
}

TEST_CASE( "SHADR reader: errors (spec 0035 test 1)", "[gravity_field][moon]" )
{
    const auto message = []( const std::string& text, std::size_t degree = 3 )
    {
        const auto path = written( "lunorbit_bad_sha.tab", text );
        const auto f = dyn::read_shadr( path, degree );
        std::filesystem::remove( path );
        REQUIRE( !f );
        return f.error().message;
    };
    CHECK( message( shadr_table( "\n", "2" ) )
               .ends_with( ":1: normalisation state 2: only fully normalised fields (1)" ) );
    CHECK(
        message( shadr_table( "\n", "1", "1.5" ) ).ends_with( ":1: a reference longitude or latitude other than 0" ) );
    CHECK( message( shadr_table( "\n" ), 4 ).ends_with( ": degree 4 asked of a table of degree 3 (at least 2)" ) );
    std::string swapped = shadr_table( "\n" );
    const auto a = swapped.find( "    2,    1," );
    swapped.replace( a, 12, "    2,    2," );
    CHECK( message( swapped ).ends_with( ":5: degree 2 order 2 where degree 2 order 1 comes next" ) );
    std::string cut = shadr_table( "\n" );
    cut.resize( cut.find( "    3,    2," ) );
    CHECK( message( cut ).ends_with( ": the table ends before degree 3 order 2 (degree 3 asked)" ) );
    std::string bad = shadr_table( "\n" );
    bad.replace( bad.find( "-0.9088016373139000E-04" ), 23, "-0.9088016373139000X-04" );
    CHECK( message( bad ).ends_with( ":4: bad record" ) );
    CHECK( message( "radius, gm\n" ).find( ":1: the header line needs" ) != std::string::npos );
}

TEST_CASE( "SHADR reader: GL1800F's first records (spec 0035 tests 1 and 2)", "[gravity_field][moon]" )
{
    // The label's GM and radius; the extract (oracle/cache, beside EIGEN-5C) ends at degree 200, the header says the
    // file's 1800.
    const auto f = dyn::read_field( LUNORBIT_GL1800F_PATH, 200 );
    REQUIRE( f );
    CHECK( f->gm == 4902.8003063302 );
    CHECK( f->radius == 1738.0 );
    CHECK( f->max_degree == 200 );
    CHECK( f->coefficients[dyn::triangle_index( 1, 1 )].c == 0.0 );
    CHECK( f->coefficients[dyn::triangle_index( 2, 0 )].c == -0.9088016373139e-04 );
    CHECK( f->coefficients[dyn::triangle_index( 60, 60 )].c == -0.1359970436663e-06 );
    CHECK( f->coefficients[dyn::triangle_index( 60, 60 )].s == -0.1106923618906e-07 );
    CHECK( f->coefficients[dyn::triangle_index( 200, 200 )].c == 0.2200536751260e-08 );
    CHECK( f->coefficients[dyn::triangle_index( 200, 200 )].s == 0.1343086028668e-07 );
    CHECK( dyn::build_gravity_field( *f, 200, 200 ) );
    const auto more = dyn::read_field( LUNORBIT_GL1800F_PATH, 201 );
    REQUIRE( !more );
    CHECK( more.error().message.ends_with( ": the table ends before degree 201 order 0 (degree 201 asked)" ) );
}

// ---- spec 0035 tests 3 and 4 (35.2) -------------------------------------------------------------------------

namespace
{

namespace tf = lunorbit::time_frames;
using lunorbit::Mat3d;
using lunorbit::Vec3;
using lunorbit::Vec3d;
using Tdb = tf::Epoch< tf::TimeScale::TDB >;
using D4 = lunorbit::math::Dual< double, lunorbit::math::Static< 4 > >;

const dyn::GravityFieldFile& gl1800f()
{
    static const dyn::GravityFieldFile f = dyn::read_field( LUNORBIT_GL1800F_PATH, 200 ).value();
    return f;
}

// One line of oracle/independent/data/moon_gravity_reference.txt: mpmath's acceleration and Hessian in PA.
struct FieldReference
{
    std::size_t degree{ 0 };
    std::size_t order{ 0 };
    Vec3d r{ Vec3d::Zero() };
    Vec3d a{ Vec3d::Zero() };
    Mat3d h{ Mat3d::Zero() };
};

std::vector< FieldReference > field_reference()
{
    std::ifstream in{ LUNORBIT_MOON_GRAVITY_REFERENCE_PATH };
    REQUIRE( in );
    std::vector< FieldReference > out;
    std::string line;
    while ( std::getline( in, line ) )
    {
        if ( line.starts_with( '#' ) )
        {
            continue;
        }
        std::istringstream s{ line };
        FieldReference r;
        s >> r.degree >> r.order >> r.r[0] >> r.r[1] >> r.r[2] >> r.a[0] >> r.a[1] >> r.a[2];
        for ( int k = 0; k < 9; ++k )
        {
            s >> r.h( k / 3, k % 3 );
        }
        REQUIRE( s );
        out.push_back( r );
    }
    return out;
}

// One row of oracle/independent/data/moon_frames_reference.txt (J2000 -> the frame by SPICE's sxform), as test_pck.cpp.
struct FrameRow
{
    std::int32_t frame{ 0 };
    double et{ 0.0 };
    Mat3d r{ Mat3d::Zero() };
    Mat3d r_dot{ Mat3d::Zero() };
};

std::vector< FrameRow > frame_rows( std::int32_t frame )
{
    std::ifstream in{ LUNORBIT_MOON_FRAMES_REFERENCE_PATH };
    REQUIRE( in );
    std::vector< FrameRow > out;
    std::string line;
    while ( std::getline( in, line ) )
    {
        if ( line.starts_with( '#' ) )
        {
            continue;
        }
        std::istringstream s{ line };
        FrameRow row;
        s >> row.frame >> row.et;
        for ( int k = 0; k < 18; ++k )
        {
            s >> ( k < 9 ? row.r( k / 3, k % 3 ) : row.r_dot( ( k - 9 ) / 3, ( k - 9 ) % 3 ) );
        }
        REQUIRE( s );
        if ( row.frame == frame )
        {
            out.push_back( row );
        }
    }
    return out;
}

// A model of the Moon's field alone about the Moon, in the axes of `model`.
dyn::ModelDescription moon_description( std::optional< dyn::AxesModel > model, std::int32_t degree )
{
    return dyn::ModelDescription{
        .bodies = { dyn::BodyDescription{ .name = "Moon", .naif_id = 301, .gm = 4902.800118, .radius = 1737.4 } },
        .orientations = { LUNORBIT_MOON_PA_BPC_PATH },
        .constants = { LUNORBIT_MOON_FK_PATH, LUNORBIT_PCK_PATH },
        .dynamics = dyn::DynamicsDescription{ .name = "lunar",
                                              .center = "Moon",
                                              .forces = { dyn::SphericalHarmonics{ .body = "Moon",
                                                                                   .field = LUNORBIT_GL1800F_PATH,
                                                                                   .degree = degree,
                                                                                   .order = degree,
                                                                                   .model = model } } },
    };
}

bool same_bits( double a, double b )
{
    return std::bit_cast< std::uint64_t >( a ) == std::bit_cast< std::uint64_t >( b );
}

} // namespace

TEST_CASE( "GL1800F's field against mpmath (spec 0035 test 3)", "[gravity_field][moon]" )
{
    const auto refs = field_reference();
    REQUIRE( refs.size() == 160 );
    for ( const auto& [degree, order] :
          { std::pair< std::size_t, std::size_t >{ 60, 60 }, { 20, 20 }, { 8, 8 }, { 200, 200 } } )
    {
        const dyn::GravityField f = dyn::build_gravity_field( gl1800f(), degree, order ).value();
        double e_a = 0.0;
        double e_h = 0.0;
        double e_trace = 0.0;
        std::size_t count = 0;
        for ( const FieldReference& ref : refs )
        {
            if ( ref.degree != degree || ref.order != order )
            {
                continue;
            }
            ++count;
            const dyn::FieldAccelerationGradient ag = dyn::field_acceleration_gradient( f.view(), ref.r );
            e_a = std::max( e_a, ( ag.a - ref.a ).norm() / ref.a.norm() );
            e_h = std::max( e_h, ( ag.g - ref.h ).cwiseAbs().maxCoeff() / ref.h.cwiseAbs().maxCoeff() );
            e_trace = std::max( e_trace, std::abs( ag.g.trace() ) / ag.g.cwiseAbs().maxCoeff() );
        }
        std::println(
            "  GL1800F {} x {} against mpmath ({} points, 50 to 70 000 km): acceleration {:.2e}, Hessian {:.2e}, "
            "trace {:.2e}",
            degree, order, count, e_a, e_h, e_trace );
        CHECK( count == 40 );
        // Spec 0035 test 3: spec 0012's bounds, the acceleration's 1e-14 to degree 100 and 1e-16 n beyond (the
        // recursion's rounding grows with the degree: 4.2e-15 at 60, 1.4e-14 at 200).
        CHECK( e_a <= std::max( 1e-14, 1e-16 * static_cast< double >( degree ) ) );
        CHECK( e_h <= 1e-12 );
        CHECK( e_trace <= 1e-13 );
    }
}

TEST_CASE( "The field in the Moon's PA and ME against SPICE's rotation (spec 0035 test 4)", "[gravity_field][moon]" )
{
    namespace impl = dyn::detail::model_impl;
    // ICRF positions about the Moon: 100 km and 3262 km high, in several directions.
    const std::array< Vec3d, 4 > points{ Vec3d{ 1838.0, 0.0, 0.0 }, Vec3d{ -300.0, 1200.0, 1350.0 },
                                         Vec3d{ 2900.0, -2500.0, -3200.0 }, Vec3d{ 0.0, 0.0, -1838.0 } };
    for ( const auto& [model, frame] :
          { std::pair{ dyn::AxesModel::Pa, 31000 }, std::pair{ dyn::AxesModel::Me, 31001 } } )
    {
        const dyn::Model m = dyn::build( moon_description( model, 8 ) ).value();
        const dyn::ModelView view = m.view();
        REQUIRE( view.center_axes.source == dyn::CenterAxes::Pck );
        REQUIRE( view.earth_orientation.count == 0 );
        const dyn::GravityFieldView& field = view.fields[0];
        const std::vector< FrameRow > rows = frame_rows( frame );
        REQUIRE( rows.size() == 106 );
        double e_value = 0.0;
        double e_rate = 0.0;
        double e_differences = 0.0;
        double e_state = 0.0;
        bool bitwise = true;
        for ( const FrameRow& row : rows )
        {
            const Tdb t = tf::test::at_et( row.et );
            // Test 1's bound on the rows (spec 0034): 8 eps |w| + 1e-14, w the angle of rotation; the central
            // differences' over 2 s: that rounding of w over the step's turn 2 omega, and the step's truncation.
            const auto angles = tf::pck_angles( view.center_axes.pck, 31008, t, 0.0 );
            REQUIRE( angles );
            const double bound = 8.0 * 2.220446049250313e-16 * std::abs( ( *angles )[2] ) + 1e-14;
            constexpr double omega = 2.6617e-6; // rad/s
            const double difference_bound = bound / ( 2.0 * omega ) + 1e-9;
            const auto rot = impl::center_rotation( view, t, 0.0 ).value();
            const D4 dt = D4::variable( 0.0, 3 );
            const auto rot_d = impl::center_rotation( view, t, dt ).value();
            for ( const Vec3d& r : points )
            {
                // (1) with SPICE's rows Q (ICRF to the body): a = Q^T a_b( Q r ), the rate Q_dot^T a_b + Q^T G_b Q_dot
                // r.
                const dyn::FieldAccelerationGradient ag = dyn::field_acceleration_gradient( field, Vec3d{ row.r * r } );
                const Vec3d a_ref = row.r.transpose() * ag.a;
                const Vec3d rate_ref =
                    row.r_dot.transpose() * ag.a + row.r.transpose() * ( ag.g * Vec3d{ row.r_dot * r } );
                const Mat3d g_ref = row.r.transpose() * ag.g * row.r;
                const Vec3d a = impl::field_term( field, rot, r, 0.0 );
                Vec3< D4 > rd;
                for ( int i = 0; i < 3; ++i )
                {
                    rd[i] = D4::variable( r[i], static_cast< std::size_t >( i ) );
                }
                const Vec3< D4 > ad = impl::field_term( field, rot_d, rd, dt );
                // Central differences in the epoch, 1 s either side.
                const Vec3d ap = impl::field_term( field, impl::center_rotation( view, t, 1.0 ).value(), r, 1.0 );
                const Vec3d am = impl::field_term( field, impl::center_rotation( view, t, -1.0 ).value(), r, -1.0 );
                Vec3d rate;
                Mat3d g;
                for ( int i = 0; i < 3; ++i )
                {
                    bitwise = bitwise && same_bits( ad[i].v, a[i] );
                    rate[i] = ad[i].d[3];
                    for ( int j = 0; j < 3; ++j )
                    {
                        g( i, j ) = ad[i].d[static_cast< std::size_t >( j )];
                    }
                }
                e_value = std::max( e_value, ( a - a_ref ).norm() / a_ref.norm() / bound );
                e_rate = std::max( e_rate, ( rate - rate_ref ).norm() / rate_ref.norm() / bound );
                e_differences =
                    std::max( e_differences, ( rate - 0.5 * ( ap - am ) ).norm() / rate.norm() / difference_bound );
                e_state =
                    std::max( e_state, ( g - g_ref ).cwiseAbs().maxCoeff() / g_ref.cwiseAbs().maxCoeff() / bound );
            }
        }
        std::println(
            "  the field in {} against SPICE's rows (106 epochs, 4 points), of test 1's bound: value {:.2f}, rate "
            "{:.2f}, state partials {:.2f}; the rate against central differences {:.2f} of theirs",
            frame == 31000 ? "PA" : "ME", e_value, e_rate, e_state, e_differences );
        CHECK( e_value <= 1.0 );
        CHECK( e_rate <= 1.0 );
        CHECK( e_state <= 1.0 );
        CHECK( e_differences <= 1.0 );
        CHECK( bitwise );
    }
}

TEST_CASE( "The Moon's field: the IAU model and the build's checks (spec 0035 section 3)", "[gravity_field][moon]" )
{
    namespace impl = dyn::detail::model_impl;
    // iau: spec 0008's IAU_MOON from the text PCK, its rows the view's.
    const dyn::Model iau = dyn::build( moon_description( dyn::AxesModel::Iau, 8 ) ).value();
    const dyn::ModelView view = iau.view();
    REQUIRE( view.center_axes.source == dyn::CenterAxes::Iau );
    const Tdb t = tf::test::at_et( 8.2e8 );
    const auto constants = tf::read_text_kernel( LUNORBIT_PCK_PATH ).value();
    const Mat3d q = tf::iau_rotation( tf::iau_orientation( constants, 301 ).value(), t, 0.0 );
    CHECK( impl::center_rotation( view, t, 0.0 ).value().r == Mat3d{ q.transpose() } );

    const auto error = []( dyn::ModelDescription d )
    {
        auto m = dyn::build( std::move( d ) );
        REQUIRE( !m );
        return m.error().path + ": " + m.error().message;
    };
    CHECK(
        error( moon_description( std::nullopt, 8 ) ) ==
        "dynamics.forces[0].body: spherical_harmonics about 'Moon' needs the field's axes, model pa, me or iau "
        "(itrf, the default, is the Earth's)" );
    auto earth = moon_description( dyn::AxesModel::Pa, 8 );
    earth.bodies[0] = dyn::BodyDescription{ .name = "Earth", .naif_id = 399, .gm = 398600.4415, .radius = 6378.0 };
    earth.dynamics.center = "Earth";
    std::get< dyn::SphericalHarmonics >( earth.dynamics.forces[0] ).body = "Earth";
    CHECK(
        error( earth ) == "dynamics.forces[0].model: pa and me are the Moon's axes; the centre 'Earth' is NAIF 399" );
    auto no_files = moon_description( dyn::AxesModel::Pa, 8 );
    no_files.orientations.clear();
    CHECK( error( no_files ).starts_with( "dynamics.forces[0].model: MOON_PA is the binary PCK frame 31008" ) );
    auto no_frames = moon_description( dyn::AxesModel::Me, 8 );
    no_frames.constants = { LUNORBIT_PCK_PATH };
    CHECK(
        error( no_frames ).starts_with( "dynamics.forces[0].model: MOON_ME (the frame kernel among the constants" ) );
    auto late = moon_description( dyn::AxesModel::Pa, 8 );
    late.dynamics.span = dyn::SpanDescription{ .start = tf::test::at_et( 0.0 ), .end = tf::test::at_et( 3.5e10 ) };
    CHECK(
        error( late ).starts_with( "dynamics.forces[0].model: the orientation files do not cover the model's span" ) );
    auto two = moon_description( dyn::AxesModel::Pa, 8 );
    two.dynamics.forces.emplace_back(
        dyn::SphericalHarmonics{
            .body = "Moon", .field = LUNORBIT_GL1800F_PATH, .degree = 4, .order = 4, .model = dyn::AxesModel::Me } );
    CHECK(
        error( two ) ==
        "dynamics.forces[1].model: the centre's fields turn with one model's axes: me, where forces[0] has pa" );
}

TEST_CASE( "The Moon's field in a universe's dynamics (spec 0035 section 3)", "[gravity_field][moon]" )
{
    // The universe's orientation files and constants reach the model's description, whose build turns the field with
    // PA; the field's own GM and radius scale it, the point mass keeps the universe's gm.
    const std::string text = std::format(
        R"(schema_version: 1
kind: universe
name: moon
constants:
  - {}
orientations:
  - {}
bodies:
  - name: Moon
    gm: 4902.800118 km^3/s^2
dynamics:
  - name: lunar
    center: Moon
    forces:
      - type: point_mass
        body: Moon
      - type: spherical_harmonics
        body: Moon
        field: {}
        degree: 8
        order: 8
        model: pa
)",
        LUNORBIT_MOON_FK_PATH, LUNORBIT_MOON_PA_BPC_PATH, LUNORBIT_GL1800F_PATH );
    auto read = dyn::read_universe( text, "moon.yaml" );
    REQUIRE( read );
    auto universe = dyn::resolve_universe( *read );
    REQUIRE( universe );
    const auto description = dyn::model_description( *universe, "lunar" );
    REQUIRE( description );
    CHECK( description->orientations.size() == 1 );
    CHECK( description->constants.size() == 1 );
    const auto model = dyn::build( *description );
    INFO( ( model ? std::string{} : model.error().message ) );
    REQUIRE( model );
    const dyn::ModelView view = model->view();
    CHECK( view.center_axes.source == dyn::CenterAxes::Pck );
    CHECK( view.earth_orientation.count == 0 );
    CHECK( view.fields[0].gm == 4902.8003063302 );
    CHECK( view.terms[0].field.mu == 4902.800118 );

    // A round trip of the term's model through the file.
    CHECK( dyn::write_universe( *read ).find( "model: pa" ) != std::string::npos );
}

TEST_CASE( "A low lunar orbit in GL1800F 60 x 60 against SciPy (spec 0035 test 5)", "[gravity_field][moon]" )
{
    // oracle/independent/gen_moon_orbit_reference.py: a day from a 100 km circle 88 deg inclined to PA's equator, the
    // Moon's point mass, GL1800F to 60 x 60 in PA, the Earth and the Sun, SciPy's DOP853 at 1e-13 on its own
    // right-hand side (a spherical form of the field, CSPICE's rotation and states); its GMs DE440's.
    std::ifstream in{ LUNORBIT_MOON_ORBIT_REFERENCE_PATH };
    REQUIRE( in );
    std::array< double, 3 > gm{};
    std::vector< std::pair< double, lunorbit::Vec6d > > rows;
    std::string line;
    while ( std::getline( in, line ) )
    {
        if ( line.starts_with( '#' ) )
        {
            continue;
        }
        std::istringstream s{ line };
        if ( line.starts_with( "gm " ) )
        {
            std::string head;
            s >> head >> gm[0] >> gm[1] >> gm[2];
            continue;
        }
        std::pair< double, lunorbit::Vec6d > row;
        s >> row.first;
        for ( int i = 0; i < 6; ++i )
        {
            s >> row.second[i];
        }
        REQUIRE( s );
        rows.push_back( row );
    }
    REQUIRE( rows.size() == 25 );

    dyn::ModelDescription d = moon_description( dyn::AxesModel::Pa, 60 );
    d.ephemerides = { LUNORBIT_DE440S_PATH };
    d.bodies = { dyn::BodyDescription{ .name = "Moon", .naif_id = 301, .gm = gm[0], .radius = 1737.4 },
                 dyn::BodyDescription{ .name = "Earth", .naif_id = 399, .gm = gm[1] },
                 dyn::BodyDescription{ .name = "Sun", .naif_id = 10, .gm = gm[2] } };
    d.dynamics.forces.insert( d.dynamics.forces.begin(), dyn::PointMass{ .body = "Moon" } );
    d.dynamics.forces.emplace_back( dyn::ThirdBody{ .body = "Earth" } );
    d.dynamics.forces.emplace_back( dyn::ThirdBody{ .body = "Sun" } );
    const dyn::Model model = dyn::build( std::move( d ) ).value();
    const Tdb t0 = tf::test::at_et( rows.front().first );
    const Tdb t1 = tf::test::at_et( rows.back().first );
    const auto flown = dyn::propagate(
        model.dynamics(), dyn::Dop853Settings{ .rtol = 1e-13, .atol = 1e-13 }, t0, rows.front().second, t1 );
    REQUIRE( flown );
    double worst = 0.0;
    double worst_speed = 0.0;
    for ( const auto& [et, x] : rows )
    {
        const lunorbit::Vec6d y = flown->state( tf::test::at_et( et ) ).value();
        worst = std::max( worst, ( y.head< 3 >() - x.head< 3 >() ).norm() );
        worst_speed = std::max( worst_speed, ( y.tail< 3 >() - x.tail< 3 >() ).norm() );
    }
    std::println(
        "  a day at 100 km in GL1800F 60 x 60, the Earth and the Sun, against SciPy: {:.4f} mm and {:.2e} mm/s at most "
        "({} steps)",
        worst * 1e6, worst_speed * 1e6, flown->segments.size() );
    // Measured (2026-12-13): 0.0075 mm over the day, the two integrations' own errors.
    CHECK( worst <= 1e-6 );
}

} // namespace lunorbit_unity_id
