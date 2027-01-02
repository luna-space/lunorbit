// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Spherical-harmonic gravity (spec 0012, tests 1 to 4 and 9): the ICGEM reader, J2 against spec 0001, the acceleration
// and its gradient against an independent mpmath evaluation (oracle/independent/gen_gravity_reference.py) and
// against dual numbers through the acceleration.
#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <format>
#include <fstream>
#include <print>
#include <sstream>
#include <string>
#include <vector>

#include <catch2/catch_test_macros.hpp>
#include <unistd.h>

#include "lunorbit/dynamics/gravity_field.hpp"
#include "lunorbit/dynamics/host/gravity_field.hpp"
#include "lunorbit/dynamics/slice_dynamics.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/epoch.hpp"

namespace lunorbit_unity_id
{

namespace
{

namespace dyn = lunorbit::dynamics;
using lunorbit::Mat3d;
using lunorbit::Vec3;
using lunorbit::Vec3d;
using D3 = lunorbit::math::Dual< double, lunorbit::math::Static< 3 > >;

const dyn::GravityFieldFile& eigen5c()
{
    static const dyn::GravityFieldFile f = dyn::read_icgem( LUNORBIT_EIGEN5C_PATH ).value();
    return f;
}

struct Reference
{
    std::size_t degree{ 0 };
    std::size_t order{ 0 };
    Vec3d r{ Vec3d::Zero() };
    Vec3d a{ Vec3d::Zero() };
    Mat3d h{ Mat3d::Zero() };
};

std::vector< Reference > reference()
{
    std::ifstream in{ LUNORBIT_GRAVITY_REFERENCE_PATH };
    std::vector< Reference > out;
    std::string line;
    while ( std::getline( in, line ) )
    {
        if ( line.starts_with( '#' ) )
        {
            continue;
        }
        std::istringstream s{ line };
        Reference r;
        s >> r.degree >> r.order >> r.r[0] >> r.r[1] >> r.r[2];
        s >> r.a[0] >> r.a[1] >> r.a[2];
        for ( int i = 0; i < 3; ++i )
        {
            for ( int j = 0; j < 3; ++j )
            {
                s >> r.h( i, j );
            }
        }
        out.push_back( r );
    }
    return out;
}

dyn::GravityField field( std::size_t degree, std::size_t order )
{
    return dyn::build_gravity_field( eigen5c(), degree, order ).value();
}

bool bitwise_equal( const Vec3d& a, const Vec3d& b )
{
    for ( int i = 0; i < 3; ++i )
    {
        if ( std::bit_cast< std::uint64_t >( a[i] ) != std::bit_cast< std::uint64_t >( b[i] ) )
        {
            return false;
        }
    }
    return true;
}

} // namespace

TEST_CASE( "ICGEM reader (spec 0012 test 1)", "[gravity_field]" )
{
    const dyn::GravityFieldFile& f = eigen5c();
    CHECK( f.model_name == "EIGEN-5C" );
    CHECK( f.tide_system == "tide_free" );
    CHECK( f.gm == 398600.4415 );
    CHECK( f.radius == 6378.13646 );
    CHECK( f.max_degree == 360 );
    const dyn::GfcCoefficient& c20 = f.coefficients[dyn::triangle_index( 2, 0 )];
    CHECK( c20.c == -0.484165270522e-03 );
    CHECK( c20.time_variable );
    CHECK( c20.c_rate == 0.1162755e-10 );
    CHECK( f.coefficients[dyn::triangle_index( 2, 1 )].s_rate == 0.1606e-10 );
    CHECK( f.coefficients[dyn::triangle_index( 360, 360 )].c != 0.0 );

    // Drifts at one year after the reference epoch (2004-10-01 is day 1735 since 2000-01-01).
    const auto later = dyn::build_gravity_field( f, 4, 4, c20.reference_day + 365.25 ).value();
    CHECK( later.c[dyn::triangle_index( 2, 0 )] == c20.c + c20.c_rate );
    const auto now = dyn::build_gravity_field( f, 4, 4 ).value();
    CHECK( now.c[dyn::triangle_index( 2, 0 )] == c20.c );
    CHECK( now.c[dyn::triangle_index( 3, 3 )] == f.coefficients[dyn::triangle_index( 3, 3 )].c );
    CHECK( dyn::build_gravity_field( f, 4, 2 ).value().c[dyn::triangle_index( 4, 3 )] == 0.0 ); // truncated order

    CHECK( !dyn::build_gravity_field( f, 400, 400 ) );
    CHECK( !dyn::build_gravity_field( f, 10, 11 ) );

    const auto path = std::filesystem::temp_directory_path() / std::format( "lunorbit_bad_field_{}.gfc", ::getpid() );
    {
        std::ofstream out{ path };
        out << "earth_gravity_constant 3.986004415E+14\nradius 6378136.3\nmax_degree 2\nnorm fully_normalized\n"
               "end_of_head\ngfc 0 0 1.0 0.0\ngfc 2 0 -4.8e-4 zero\n";
    }
    const auto bad = dyn::read_icgem( path );
    REQUIRE( !bad );
    CHECK( bad.error().message.find( ":7: bad record" ) != std::string::npos );
    std::filesystem::remove( path );
}

TEST_CASE( "J2 only against spec 0001 (spec 0012 test 2)", "[gravity_field]" )
{
    const dyn::GravityField j2 = field( 2, 0 );
    const dyn::EarthField e{ .mu = j2.gm,
                             .radius = j2.radius,
                             .j2 = -std::sqrt( 5.0 ) * j2.c[dyn::triangle_index( 2, 0 )] };
    double worst = 0.0;
    for ( const Reference& ref : reference() )
    {
        const Vec3d a = dyn::field_acceleration( j2.view(), ref.r );
        const Vec3d b = dyn::j2_acceleration( ref.r, e );
        worst = std::max( worst, ( a - b ).norm() / b.norm() );
    }
    UNSCOPED_INFO( "J2: " << worst );
    CHECK( worst <= 1e-15 );
}

TEST_CASE( "Acceleration and gradient against mpmath and duals (spec 0012 tests 3 and 4)", "[gravity_field]" )
{
    const auto refs = reference();
    REQUIRE( refs.size() == 120 );
    for ( const auto& [degree, order] : { std::pair< std::size_t, std::size_t >{ 70, 70 }, { 8, 8 }, { 2, 0 } } )
    {
        const dyn::GravityField f = field( degree, order );
        double e_a = 0.0;
        double e_h = 0.0;
        double e_dual = 0.0;
        double e_symmetric = 0.0;
        double e_trace = 0.0;
        bool bitwise = true;
        for ( const Reference& ref : refs )
        {
            if ( ref.degree != degree || ref.order != order )
            {
                continue;
            }
            const Vec3d a = dyn::field_acceleration( f.view(), ref.r );
            const dyn::FieldAccelerationGradient ag = dyn::field_acceleration_gradient( f.view(), ref.r );
            bitwise = bitwise && bitwise_equal( a, ag.a );
            e_a = std::max( e_a, ( a - ref.a ).norm() / ref.a.norm() );
            e_h = std::max( e_h, ( ag.g - ref.h ).cwiseAbs().maxCoeff() / ref.h.cwiseAbs().maxCoeff() );
            e_symmetric = std::max( e_symmetric, ( ag.g - ag.g.transpose() ).cwiseAbs().maxCoeff() );
            e_trace = std::max( e_trace, std::abs( ag.g.trace() ) / ag.g.cwiseAbs().maxCoeff() );

            // Duals through the acceleration (the generic recursion with Dual< double, Static< 3 > >).
            Vec3< D3 > rd;
            for ( int i = 0; i < 3; ++i )
            {
                rd[i] = D3::variable( ref.r[i], static_cast< std::size_t >( i ) );
            }
            const Vec3< D3 > ad = dyn::field_acceleration( f.view(), rd );
            Mat3d jd;
            for ( int i = 0; i < 3; ++i )
            {
                for ( int j = 0; j < 3; ++j )
                {
                    jd( i, j ) = ad[i].d[static_cast< std::size_t >( j )];
                }
                bitwise =
                    bitwise && std::bit_cast< std::uint64_t >( ad[i].v ) == std::bit_cast< std::uint64_t >( a[i] );
            }
            e_dual = std::max( e_dual, ( ag.g - jd ).cwiseAbs().maxCoeff() / jd.cwiseAbs().maxCoeff() );
        }
        UNSCOPED_INFO(
            degree << " x " << order << ": acceleration " << e_a << ", Hessian " << e_h << " (mpmath); "
                   << "gradient vs duals " << e_dual << "; asymmetry " << e_symmetric << ", trace " << e_trace );
        CHECK( e_a <= 1e-14 );
        CHECK( e_h <= 1e-12 );
        CHECK( e_dual <= 1e-14 );
        CHECK( e_symmetric == 0.0 );
        CHECK( e_trace <= 1e-13 );
        CHECK( bitwise );
    }
}

TEST_CASE( "Yearly rates followed in time (spec 0012 test 9)", "[gravity_field]" )
{
    using Tdb = lunorbit::time_frames::Epoch< lunorbit::time_frames::TimeScale::TDB >;
    using D1 = lunorbit::math::Dual< double, lunorbit::math::Static< 1 > >;
    const Tdb start = Tdb::from_offset( lunorbit::time_frames::Duration::from_days( 9500 ) );
    const double day = 9500.0;

    // EIGEN-5C's rates, to degree 4 and order 1, a hundred thousand times as large so that they show.
    dyn::GravityFieldFile f = eigen5c();
    for ( dyn::GfcCoefficient& k : f.coefficients )
    {
        k.c_rate *= 1e5;
        k.s_rate *= 1e5;
    }
    const dyn::GravityField moving = dyn::build_gravity_field_in_time( f, 20, 20, start ).value();
    CHECK( moving.rate_degree == 4 );
    CHECK( moving.rate_order == 1 );
    const dyn::GravityFieldView view = moving.view();
    CHECK( dyn::rate_years( view, start, 0.0 ) == 0.0 );
    CHECK( dyn::rate_years( view, start + lunorbit::time_frames::Duration::from_days( 1461 ), 0.0 ) == 4.0 );
    CHECK( dyn::rate_years( view, start, dyn::seconds_per_year ) == 1.0 );

    double e_a = 0.0;
    double e_g = 0.0;
    double e_rate = 0.0;
    double e_difference = 0.0;
    bool bitwise = true;
    for ( const Reference& ref : reference() )
    {
        for ( const double years : { -3.0, 0.0, 0.25, 7.5 } )
        {
            // Against the field built at that epoch.
            const dyn::GravityField held = dyn::build_gravity_field( f, 20, 20, day + 365.25 * years ).value();
            const Vec3d b = dyn::field_acceleration( held.view(), ref.r );
            const dyn::FieldAccelerationGradient bg = dyn::field_acceleration_gradient( held.view(), ref.r );
            const Vec3d a = dyn::field_acceleration( view, ref.r, years );
            const dyn::FieldAccelerationGradient ag = dyn::field_acceleration_gradient( view, ref.r, years );
            e_a = std::max( e_a, ( a - b ).norm() / b.norm() );
            e_g = std::max( e_g, ( ag.g - bg.g ).cwiseAbs().maxCoeff() / bg.g.cwiseAbs().maxCoeff() );
            bitwise = bitwise && bitwise_equal( a, ag.a ) && bg.rate == Vec3d::Zero();
            if ( years == 0.0 )
            {
                bitwise = bitwise && bitwise_equal( a, b ); // at the start, the field of before
            }
            // The rates' own acceleration: by a dual in the years, and as the difference of two years' fields.
            Vec3< D1 > rd;
            for ( int i = 0; i < 3; ++i )
            {
                rd[i] = D1{ ref.r[i] };
            }
            const Vec3< D1 > ad = dyn::field_acceleration( view, rd, D1::variable( years, 0 ) );
            const Vec3d later = dyn::field_acceleration( view, ref.r, years + 1.0 );
            for ( int i = 0; i < 3; ++i )
            {
                e_rate = std::max( e_rate, std::abs( ad[i].d[0] - ag.rate[i] ) / ag.rate.norm() );
                e_difference = std::max( e_difference, std::abs( later[i] - a[i] - ag.rate[i] ) / a.norm() );
            }
        }
    }
    UNSCOPED_INFO(
        "against the field at the epoch: " << e_a << ", gradient " << e_g << "; the rates' part against a dual "
                                           << e_rate << ", against a year's difference " << e_difference );
    CHECK( e_a <= 2e-15 );
    CHECK( e_g <= 2e-15 );
    CHECK( e_rate <= 1e-15 );
    CHECK( e_difference <= 1e-15 );
    CHECK( bitwise );

    // A truncation that leaves every rate out, and a file without them, have none to follow.
    for ( dyn::GfcCoefficient& k : f.coefficients )
    {
        k.c_rate = 0.0;
        k.s_rate = 0.0;
    }
    const dyn::GravityField still = dyn::build_gravity_field_in_time( f, 20, 20, start ).value();
    CHECK( still.rate_degree == 0 );
    CHECK( still.rate_acceleration.empty() );
    CHECK( dyn::rate_years( still.view(), start, 1e9 ) == 0.0 );
    CHECK( dyn::build_gravity_field_in_time( eigen5c(), 20, 0, start ).value().rate_order == 0 );
    CHECK( !dyn::build_gravity_field_in_time( f, 400, 400, start ) );
}

TEST_CASE( "Performance: field evaluation (spec 0012, recorded)", "[.][benchmark]" )
{
    for ( const std::size_t n : { 8U, 30U, 70U, 120U } )
    {
        const dyn::GravityField f = field( n, n );
        const Vec3d r{ 3140.427, 4934.945, 3411.061 };
        constexpr int calls = 20'000;
        double sink = 0.0;
        const auto t0 = std::chrono::steady_clock::now();
        for ( int k = 0; k < calls; ++k )
        {
            sink += dyn::field_acceleration( f.view(), Vec3d{ r[0] + 1e-9 * k, r[1], r[2] } )[0];
        }
        const auto t1 = std::chrono::steady_clock::now();
        for ( int k = 0; k < calls; ++k )
        {
            sink += dyn::field_acceleration_gradient( f.view(), Vec3d{ r[0] + 1e-9 * k, r[1], r[2] } ).g( 0, 1 );
        }
        const auto t2 = std::chrono::steady_clock::now();
        std::println(
            "  {:3} x {:3}: acceleration {:6.2f} us, with gradient {:6.2f} us  ({:g})", n, n,
            std::chrono::duration< double, std::micro >( t1 - t0 ).count() / calls,
            std::chrono::duration< double, std::micro >( t2 - t1 ).count() / calls, sink );
    }
}

} // namespace lunorbit_unity_id
