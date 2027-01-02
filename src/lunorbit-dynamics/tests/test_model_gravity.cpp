// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// The spherical-harmonic force term in the model layer (spec 0012, tests 5, 6 and 9): the derivative boundary against
// duals through the whole evaluation (rotation and recursion), value parts, the STM of a LEO arc by co-propagation and
// by the two-pass method, and the coefficients' yearly rates in time.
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
#include <span>
#include <string>
#include <utility>
#include <vector>

#include <catch2/catch_test_macros.hpp>
#include <unistd.h>

#include "lunorbit/dynamics/gravity_field.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/trajectory.hpp"
#include "lunorbit/dynamics/host/two_pass.hpp"
#include "lunorbit/dynamics/model.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/earth_orientation.hpp"
#include "lunorbit/time_frames/host/epoch_text.hpp"

namespace lunorbit_unity_id
{

namespace
{

namespace dyn = lunorbit::dynamics;
namespace tf = lunorbit::time_frames;
using lunorbit::Mat3;
using lunorbit::Vec;
using lunorbit::Vec3;
using lunorbit::Vec3d;
using lunorbit::Vec6d;
using Tdb = tf::Epoch< tf::TimeScale::TDB >;
using D4 = lunorbit::math::Dual< double, lunorbit::math::Static< 4 > >;
using D6 = lunorbit::math::Dual< double, lunorbit::math::Static< 6 > >;
using namespace tf::literals;

Tdb tdb( const char* text )
{
    return tf::parse_epoch< tf::TimeScale::TDB >( text ).value();
}

// Point mass, EIGEN-5C 70 x 70, Moon and Sun; ITRF from the 2026 EOP excerpt; 2026-01-01 to 2026-01-08.
const dyn::Model& model()
{
    static const dyn::Model m = []
    {
        const std::string tables = LUNORBIT_IERS_TABLES_DIR;
        dyn::ModelDescription d;
        d.ephemerides = { LUNORBIT_DE432S_PATH };
        d.bodies = { { .name = "Earth", .naif_id = 399, .gm = 398600.4415, .radius = 6378.13646 },
                     { .name = "Moon", .naif_id = 301, .gm = 4902.800066 },
                     { .name = "Sun", .naif_id = 10, .gm = 132712440041.93938 } };
        d.earth_orientation =
            dyn::EarthOrientationDescription{ .precession_nutation = { tables + "/tab5.2a.txt", tables + "/tab5.2b.txt",
                                                                       tables + "/tab5.2d.txt" },
                                              .eop = LUNORBIT_EOP_2026_PATH };
        d.dynamics = { .name = "LEO 70x70",
                       .center = "Earth",
                       .span = dyn::SpanDescription{ .start = tdb( "2026-01-01T00:00:00 TDB" ),
                                                     .end = tdb( "2026-01-08T00:00:00 TDB" ) },
                       .forces = { dyn::PointMass{ .body = "Earth" },
                                   dyn::SphericalHarmonics{
                                       .body = "Earth", .field = LUNORBIT_EIGEN5C_PATH, .degree = 70, .order = 70 },
                                   dyn::ThirdBody{ .body = "Moon" }, dyn::ThirdBody{ .body = "Sun" } } };
        return dyn::build( std::move( d ) ).value();
    }();
    return m;
}

Vec6d leo()
{
    return Vec6d{ 3140.427, 4934.945, 3411.061, -6.099408, 0.6961136, 4.608379 };
}

bool same_bits( double a, double b )
{
    return std::bit_cast< std::uint64_t >( a ) == std::bit_cast< std::uint64_t >( b );
}

double relative( const Eigen::MatrixXd& a, const Eigen::MatrixXd& b )
{
    return ( a - b ).cwiseAbs().maxCoeff() / b.cwiseAbs().maxCoeff();
}

} // namespace

TEST_CASE(
    "Field term: derivative boundary against duals through rotation and recursion (spec 0012 test 5)",
    "[gravity_field][model]" )
{
    const dyn::ModelView view = model().view();
    REQUIRE( view.fields.size() == 1 );
    REQUIRE( view.earth_orientation.count > 0 );
    const dyn::GravityFieldView& field = view.fields[0];
    const Tdb t_ref = tdb( "2026-01-03T05:17:00 TDB" );
    double e_value = 0.0;
    double e_state = 0.0;
    double e_epoch = 0.0;
    bool bitwise = true;
    for ( const double dt : { 0.0, 0.375, 1234.5 } )
    {
        const Vec3d r0 = leo().head< 3 >();
        // Reference: x, y, z on columns 0-2, dt on column 3, all through the rotation and the recursion in D4.
        Vec3< D4 > r;
        for ( int i = 0; i < 3; ++i )
        {
            r[i] = D4::variable( r0[i], static_cast< std::size_t >( i ) );
        }
        const D4 dtd = D4::variable( dt, 3 );
        const Mat3< D4 > rot = tf::icrf_from_itrf( view.earth_orientation, t_ref, dtd ).value();
        Vec3< D4 > rb;
        for ( int i = 0; i < 3; ++i )
        {
            rb[i] = rot( 0, i ) * r[0] + rot( 1, i ) * r[1] + rot( 2, i ) * r[2];
        }
        const double years = dyn::rate_years( field, t_ref, dt );
        const D4 yd = ( ( t_ref - field.epoch ).to_seconds() + dtd ) / dyn::seconds_per_year;
        const Vec3< D4 > ab = dyn::field_acceleration( field, rb, yd );
        Vec3< D4 > reference;
        for ( int i = 0; i < 3; ++i )
        {
            reference[i] = rot( i, 0 ) * ab[0] + rot( i, 1 ) * ab[1] + rot( i, 2 ) * ab[2];
        }

        // The model's term: the field in double and the boundary.
        const auto e = dyn::detail::model_impl::center_rotation( view, t_ref, dtd ).value();
        const Vec3< D4 > term = dyn::detail::model_impl::field_term( field, e, r, dtd, years );
        const Vec3d plain = dyn::detail::model_impl::field_term(
            field, dyn::detail::model_impl::center_rotation( view, t_ref, dt ).value(), r0, dt, years );
        double scale_state = 0.0;
        double scale_epoch = 0.0;
        for ( int i = 0; i < 3; ++i )
        {
            e_value = std::max( e_value, std::abs( term[i].v - reference[i].v ) / reference.norm().v );
            bitwise = bitwise && same_bits( term[i].v, plain[i] );
            for ( std::size_t c = 0; c < 3; ++c )
            {
                scale_state = std::max( scale_state, std::abs( reference[i].d[c] ) );
            }
            scale_epoch = std::max( scale_epoch, std::abs( reference[i].d[3] ) );
        }
        for ( int i = 0; i < 3; ++i )
        {
            for ( std::size_t c = 0; c < 3; ++c )
            {
                e_state = std::max( e_state, std::abs( term[i].d[c] - reference[i].d[c] ) / scale_state );
            }
            e_epoch = std::max( e_epoch, std::abs( term[i].d[3] - reference[i].d[3] ) / scale_epoch );
        }
    }
    UNSCOPED_INFO( "value " << e_value << ", state columns " << e_state << ", epoch column " << e_epoch );
    CHECK( e_value <= 1e-15 );
    CHECK( e_state <= 1e-13 );
    CHECK( e_epoch <= 1e-12 );
    CHECK( bitwise );

    // The whole model: value parts do not depend on the scalar type (spec 0004 test 2).
    const auto f = model().dynamics();
    const auto fd = model().dynamics( std::span< const D6 >{} ).value();
    const Vec6d x = leo();
    Vec< D6, 6 > xd;
    for ( int i = 0; i < 6; ++i )
    {
        xd[i] = D6::variable( x[i], static_cast< std::size_t >( i ) );
    }
    const auto a = f( t_ref, 0.0, x ).value();
    const auto ad = fd( t_ref, 0.0, xd ).value();
    for ( int i = 0; i < 6; ++i )
    {
        CHECK( same_bits( ad[i].v, a[i] ) );
    }
}

TEST_CASE( "A field's yearly rates follow the time, whatever the span (spec 0012 test 9)", "[gravity_field][model]" )
{
    // A field of degree 3 whose rates are so large that a day shows: a thousandth of C20 a year.
    const auto path = std::filesystem::temp_directory_path() / std::format( "lunorbit_rates_{}.gfc", ::getpid() );
    {
        std::ofstream out{ path };
        out << "modelname rates\nearth_gravity_constant 3.986004415E+14\nradius 6378136.3\nmax_degree 3\n"
               "norm fully_normalized\ntide_system tide_free\nend_of_head\ngfc 0 0 1.0 0.0\n"
               "gfct 2 0 -4.8417e-4 0.0 0.0 0.0 20041001\ndot 2 0 4.8e-7 0.0 0.0 0.0\n"
               "gfct 2 1 -2.1e-10 1.4e-9 0.0 0.0 20041001\ndot 2 1 3.0e-7 -2.0e-7 0.0 0.0\n"
               "gfc 2 2 2.439e-6 -1.400e-6 0.0 0.0\ngfc 3 0 9.57e-7 0.0 0.0 0.0\n"
               "gfc 3 1 2.03e-6 2.48e-7 0.0 0.0\ngfc 3 2 9.05e-7 -6.19e-7 0.0 0.0\n"
               "gfc 3 3 7.21e-7 1.414e-6 0.0 0.0\n";
    }
    const auto built = [&]( const char* start, std::optional< Tdb > epoch )
    {
        dyn::ModelDescription d = model().description();
        d.dynamics.span->start = tdb( start );
        d.dynamics.forces = { dyn::PointMass{ .body = "Earth" },
                              dyn::SphericalHarmonics{
                                  .body = "Earth", .field = path, .degree = 3, .order = 3, .epoch = epoch } };
        return dyn::build( std::move( d ) ).value();
    };
    const dyn::Model early = built( "2025-10-15T00:00:00 TDB", std::nullopt );
    const dyn::Model late = built( "2026-01-01T00:00:00 TDB", std::nullopt );
    const Tdb t = tdb( "2026-01-03T05:17:00 TDB" );
    const dyn::Model held = built( "2025-10-15T00:00:00 TDB", t );
    std::filesystem::remove( path );
    const auto force = []( const dyn::Model& m, const Tdb& at, double dt )
    { return Vec3d{ m.dynamics()( at, dt, leo() ).value().tail< 3 >() }; };

    // The same force at an epoch from either span, and that of the field held at this epoch.
    const Vec3d a = force( early, t, 0.0 );
    CHECK( ( a - force( late, t, 0.0 ) ).norm() <= 2e-15 * a.norm() );
    CHECK( ( a - force( held, t, 0.0 ) ).norm() <= 2e-15 * a.norm() );
    // Held, it is another one ten days later; the two spans' stay together there.
    const double apart = ( force( early, t, 4 * 86400.0 ) - force( held, t, 4 * 86400.0 ) ).norm() / a.norm();
    UNSCOPED_INFO( "held against followed, four days on: " << apart );
    CHECK( apart > 1e-9 );
    CHECK( ( force( early, t, 4 * 86400.0 ) - force( late, t, 4 * 86400.0 ) ).norm() <= 2e-15 * a.norm() );

    // The epoch column with the rates' part (14), against a central difference; without that part it would be off by
    // the force's own change in time.
    using D1 = lunorbit::math::Dual< double, lunorbit::math::Static< 1 > >;
    const auto by_epoch = [&]( const dyn::Model& m )
    {
        const auto fd = m.dynamics( std::span< const D1 >{} ).value();
        Vec< D1, 6 > x;
        for ( int i = 0; i < 6; ++i )
        {
            x[i] = D1{ leo()[i] };
        }
        const auto d = fd( t, D1::variable( 0.0, 0 ), x ).value();
        return Vec3d{ d[3].d[0], d[4].d[0], d[5].d[0] };
    };
    const Vec3d column = by_epoch( early );
    const double h = 8.0;
    const Vec3d difference = ( 8.0 * ( force( early, t, h ) - force( early, t, -h ) ) -
                               ( force( early, t, 2.0 * h ) - force( early, t, -2.0 * h ) ) ) /
                             ( 12.0 * h );
    const double rates = ( column - by_epoch( held ) ).norm() / column.norm();
    const double off = ( column - difference ).norm() / column.norm();
    UNSCOPED_INFO( "the rates' part of the epoch column: " << rates << "; against differences: " << off );
    CHECK( rates > 1e-7 );
    CHECK( off < 0.01 * rates );
}

TEST_CASE(
    "LEO with a 70 x 70 field: STM accuracy of co-propagation and two-pass (spec 0012 test 6)",
    "[gravity_field][model]" )
{
    // DOP853 controls its steps on the state alone; with a 70 x 70 field the co-propagated STM is less accurate
    // than the two-pass STM (Lobatto IIIA on the same steps, spec 0009) at the same tolerance. Reference:
    // co-propagation at 1e-14.
    const dyn::Model& m = model();
    const Tdb t0 = tdb( "2026-01-01T00:00:00 TDB" );
    const Tdb t1 = t0 + 6_h;
    const auto fd = m.dynamics( std::span< const D6 >{} ).value();
    Vec< D6, 6 > xd;
    for ( int i = 0; i < 6; ++i )
    {
        xd[i] = D6::variable( leo()[i], static_cast< std::size_t >( i ) );
    }
    const auto co = [&]( double tol )
    {
        const auto arc = dyn::propagate( fd, dyn::Dop853Settings{ .rtol = tol, .atol = tol }, t0, xd, t1 ).value();
        Eigen::Matrix< double, 6, 6 > p;
        Vec6d x;
        for ( int i = 0; i < 6; ++i )
        {
            x[i] = arc.end.x[i].v;
            for ( int j = 0; j < 6; ++j )
            {
                p( i, j ) = arc.end.x[i].d[static_cast< std::size_t >( j )];
            }
        }
        return std::pair{ p, x };
    };
    const auto [reference, x_reference] = co( 1e-14 );
    const auto [phi_co, x_co] = co( 1e-13 );
    const dyn::TwoPassOptions options{ .state = { .rtol = 1e-13, .atol = 1e-13 }, .threads = 1 };
    const auto two = dyn::propagate_two_pass( m, t0, leo(), std::span< const double >{}, t1, options ).value();
    const auto lt = two.local( t1 ).value();
    const double e_co = relative( phi_co, reference );
    const double e_two = relative( lt.phi, reference );
    UNSCOPED_INFO( "STM against co-propagation at 1e-14: co-propagated " << e_co << ", two-pass " << e_two );
    CHECK( e_co <= 1e-8 );
    CHECK( e_two <= 1e-9 );
    CHECK( e_two < e_co );
    for ( int i = 0; i < 6; ++i )
    {
        CHECK( same_bits( lt.x[i], x_co[i] ) ); // pass 1 is the double propagation, bitwise the value parts
    }
}

} // namespace lunorbit_unity_id
