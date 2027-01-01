// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Axes and body orientation (spec 0008): transformation algebra, IAU rotations and their rates against SPICE,
// derivatives, and the text kernel reader.
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <map>
#include <numbers>
#include <print>
#include <random>
#include <sstream>
#include <string>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/axes.hpp"
#include "lunorbit/time_frames/eme2000.hpp"
#include "lunorbit/time_frames/host/text_kernel.hpp"
#include "lunorbit/time_frames/spk.hpp"
#include "lunorbit/time_frames/spk_chain.hpp"

namespace lunorbit_unity_id
{

using Catch::Matchers::ContainsSubstring;
using lunorbit::Mat3d;
using lunorbit::Vec;
using lunorbit::time_frames::AxesTransform;
using lunorbit::time_frames::IauOrientation;
namespace tf = lunorbit::time_frames;

namespace
{

using Tdb = tf::Epoch< tf::TimeScale::TDB >;

AxesTransform< double > random_transform( std::mt19937_64& rng )
{
    std::uniform_real_distribution< double > angle{ -3.0, 3.0 };
    const double a = angle( rng );
    const double b = angle( rng );
    const double w = 1e-4 * angle( rng ); // rad/s
    const Mat3d r = tf::rotation_z( a ) * tf::rotation_x( b );
    const Mat3d omega{ { 0.0, w, 0.0 }, { -w, 0.0, 0.0 }, { 0.0, 0.0, 0.0 } };
    return AxesTransform< double >{ .r = r, .r_dot = omega * r };
}

Mat3d six_block( const std::array< double, 18 >& v, std::size_t first )
{
    Mat3d m;
    for ( int i = 0; i < 3; ++i )
    {
        for ( int j = 0; j < 3; ++j )
        {
            m( i, j ) = v[first + static_cast< std::size_t >( 3 * i + j )];
        }
    }
    return m;
}

const tf::TextKernel& pck()
{
    static const tf::TextKernel kernel = tf::read_text_kernel( LUNORBIT_PCK_PATH ).value();
    return kernel;
}

} // namespace

TEST_CASE( "Axes: composition, inverse and states (spec 0008 test 1)", "[axes]" )
{
    std::mt19937_64 rng{ 1 };
    for ( int k = 0; k < 100; ++k )
    {
        const auto ab = random_transform( rng );
        const auto bc = random_transform( rng );
        const auto ac = tf::compose( bc, ab );
        // Eq. (2) to rounding: compose sums in a fixed order, Eigen's product may not (it vectorises on ARM).
        CHECK( ( ac.r - bc.r * ab.r ).cwiseAbs().maxCoeff() < 1e-15 );
        CHECK( ( ac.r_dot - ( bc.r_dot * ab.r + bc.r * ab.r_dot ) ).cwiseAbs().maxCoeff() < 1e-19 );
        const auto identity = tf::compose( tf::inverse( ab ), ab );
        CHECK( ( identity.r - Mat3d::Identity() ).cwiseAbs().maxCoeff() < 1e-15 );
        CHECK( ( ab.r * ab.r.transpose() - Mat3d::Identity() ).cwiseAbs().maxCoeff() < 1e-15 );
        // r_dot r^T is skew-symmetric for a rotation, so the inverse's rate is the transpose (eq. (3)).
        CHECK( ( identity.r_dot ).cwiseAbs().maxCoeff() < 1e-19 );

        Vec< double, 6 > x;
        x << 7000.0, -100.0, 30.0, 1.0, 7.5, -0.2;
        Eigen::Matrix< double, 6, 6 > m = Eigen::Matrix< double, 6, 6 >::Zero();
        m.topLeftCorner< 3, 3 >() = ab.r;
        m.bottomLeftCorner< 3, 3 >() = ab.r_dot;
        m.bottomRightCorner< 3, 3 >() = ab.r;
        CHECK( ( tf::apply( ab, x ) - m * x ).cwiseAbs().maxCoeff() < 1e-12 );
    }
}

TEST_CASE( "Axes: IAU orientation and the ecliptic against SPICE (spec 0008 tests 2 and 3)", "[axes]" )
{
    std::map< std::int32_t, IauOrientation > models;
    std::ifstream in{ LUNORBIT_IAU_REFERENCE_PATH };
    REQUIRE( in );
    // Largest |dR| and relative |dR_dot|, each divided by its bound 8 eps |W| + 1e-14 (W in radians): the double
    // rounding of the prime meridian angle, which grows with time (spec 0008 test 2).
    std::map< std::int32_t, std::array< double, 4 > > worst;
    std::string line;
    std::size_t rows = 0;
    while ( std::getline( in, line ) )
    {
        if ( line.starts_with( '#' ) )
        {
            continue;
        }
        std::istringstream s{ line };
        std::int32_t body = 0;
        double et = 0.0;
        std::array< double, 18 > v{};
        s >> body >> et;
        for ( double& x : v )
        {
            s >> x;
        }
        REQUIRE( s );
        const Tdb t = tf::epoch_from_spk_time( et ).value();
        REQUIRE( tf::spk_et( t, 0.0 ) == et );
        AxesTransform< double > a;
        if ( body == 0 )
        {
            a = tf::ecliptic_j2000();
        }
        else
        {
            if ( !models.contains( body ) )
            {
                const auto m = tf::iau_orientation( pck(), body );
                REQUIRE( m );
                models[body] = *m;
            }
            a = tf::iau_transform( models[body], t );
        }
        const Mat3d r = six_block( v, 0 );
        const Mat3d r_dot = six_block( v, 9 );
        const double dr = ( a.r - r ).cwiseAbs().maxCoeff();
        const double scale = r_dot.cwiseAbs().maxCoeff();
        const double drdot =
            body == 0 ? a.r_dot.cwiseAbs().maxCoeff() : ( a.r_dot - r_dot ).cwiseAbs().maxCoeff() / scale;
        double bound = 1e-14;
        if ( body != 0 )
        {
            const double days = et / 86400.0;
            bound += 8.0 * 2.220446049250313e-16 * std::abs( models[body].pm[0] + models[body].pm[1] * days ) *
                     std::numbers::pi / 180.0;
        }
        worst[body][0] = std::max( worst[body][0], dr );
        worst[body][1] = std::max( worst[body][1], drdot );
        worst[body][2] = std::max( worst[body][2], dr / bound );
        worst[body][3] = std::max( worst[body][3], drdot / bound );
        ++rows;
    }
    CHECK( rows == 63 * 11 );
    std::println( "\nIAU orientation against SPICE (pck00011.tpc, 63 epochs 1952-2047)" );
    std::println( "  body  max |dR|   max |dR_dot|/|R_dot|  (as fractions of 8 eps |W| + 1e-14)" );
    for ( const auto& [body, w] : worst )
    {
        std::println( "  {:4}  {:9.2e}  {:9.2e}   ({:4.2f}, {:4.2f})", body, w[0], w[1], w[2], w[3] );
        if ( body == 0 )
        {
            CHECK( w[0] <= 1e-16 );
            CHECK( w[1] == 0.0 );
        }
        else
        {
            CHECK( w[2] <= 1.0 );
            CHECK( w[3] <= 1.0 );
        }
    }
}

TEST_CASE( "Axes: rates and epoch partials (spec 0008 test 4)", "[axes]" )
{
    using D1 = lunorbit::math::Dual< double, lunorbit::math::Static< 1 > >;
    // Near J2000, where W is small, so that rounding (eps |W| / h) stays below the truncation error ((w h)^2 / 6).
    const Tdb t = tf::epoch_from_spk_time( 1e6 ).value();
    for ( const std::int32_t body : { 399, 301, 599, 499 } )
    {
        const IauOrientation m = tf::iau_orientation( pck(), body ).value();
        const auto a = tf::iau_transform( m, t );
        // Central differences in dt.
        const double h = 1.0;
        const Mat3d fd = ( tf::iau_rotation( m, t, h ) - tf::iau_rotation( m, t, -h ) ) / ( 2.0 * h );
        CHECK( ( fd - a.r_dot ).cwiseAbs().maxCoeff() <= 1e-8 * a.r_dot.cwiseAbs().maxCoeff() );
        // Value parts with a dual offset are bitwise those of the double evaluation.
        const auto rd = tf::iau_rotation( m, t, D1::variable( 0.0, 0 ) );
        const Mat3d r = tf::iau_rotation( m, t, 0.0 );
        for ( int i = 0; i < 3; ++i )
        {
            for ( int j = 0; j < 3; ++j )
            {
                CHECK( std::bit_cast< std::uint64_t >( rd( i, j ).v ) == std::bit_cast< std::uint64_t >( r( i, j ) ) );
            }
        }
    }
}

// Against US Naval Observatory Circular 179 (Kaplan 2005), eq. (3.4): the matrix to the second order in the offsets.
TEST_CASE( "Axes: EME2000 against the GCRF, the frame bias (spec 0042 4.10)", "[axes]" )
{
    const Mat3d b = tf::gcrf_to_eme2000();
    const double a = -14.6 / 206'264'806.247; // the circular's milliarcseconds in a radian
    const double x = -16.6170 / 206'264'806.247;
    const double e = -6.8192 / 206'264'806.247;
    const Mat3d published{ { 1.0 - 0.5 * ( a * a + x * x ), a, -x },
                           { -a - e * x, 1.0 - 0.5 * ( a * a + e * e ), -e },
                           { x - e * a, e + x * a, 1.0 - 0.5 * ( e * e + x * x ) } };
    CHECK( ( b - published ).cwiseAbs().maxCoeff() < 1e-15 );
    CHECK( ( b * b.transpose() - Mat3d::Identity() ).cwiseAbs().maxCoeff() < 1e-15 );
}

TEST_CASE( "Text kernels: syntax and errors (spec 0008 test 5)", "[axes][kernel]" )
{
    const std::string text = "KPL/PCK\n"
                             "BODY1_X = ( 9 )  this is text, not data\n"
                             "\\begindata\n"
                             "   BODY1_A = ( 1.5D2, -2.0d-1\n"
                             "               3 )\n"
                             "   BODY1_A += 4\n"
                             "   BODY1_B = 'it''s'\n"
                             "   BODY1_C=(+1E1)\n"
                             "\\begintext\n"
                             "BODY1_C = ( 99 )\n"
                             "\\begindata is a marker only alone on its line\n"
                             "BODY1_C = ( 98 )\n";
    const auto k = tf::parse_text_kernel( text, "k.tpc" );
    REQUIRE( k );
    CHECK( k->find( "BODY1_X" ) == nullptr );
    CHECK( k->find( "BODY1_A" )->numbers == std::vector< double >{ 150.0, -0.2, 3.0, 4.0 } );
    CHECK( k->find( "BODY1_B" )->strings == std::vector< std::string >{ "it's" } );
    CHECK( k->find( "BODY1_C" )->numbers == std::vector< double >{ 10.0 } );

    const auto error = []( const std::string& t )
    { return std::format( "{}", tf::parse_text_kernel( t, "k.tpc" ).error() ); };
    CHECK( error( "\\begindata\nA = ( 1 2\n" ) == "k.tpc:2: time_frames.text_kernel: 'A': missing ')'" );
    CHECK( error( "\\begindata\nA = ( 1 x )\n" ) == "k.tpc:2: time_frames.text_kernel: 'A': 'x' is not a number" );
    CHECK( error( "\\begindata\nA 1\n" ) == "k.tpc:2: time_frames.text_kernel: expected '=' or '+=' after 'A'" );
    CHECK( error( "\\begindata\nA = 'x\n" ) == "k.tpc:2: time_frames.text_kernel: unterminated string" );
    CHECK(
        error( "\\begindata\nA = @2026-JAN-01\n" ) ==
        "k.tpc:2: time_frames.text_kernel: 'A': dates are not supported" );

    CHECK_THAT(
        std::format( "{}", tf::iau_orientation( pck(), 12345 ).error() ),
        ContainsSubstring( "BODY12345_POLE_RA: missing" ) );
    CHECK_THAT(
        std::format( "{}", tf::iau_orientation( pck(), 1000093 ).error() ),
        ContainsSubstring( "BODY1000093_CONSTANTS_JED_EPOCH is not supported" ) );
    const IauOrientation moon = tf::iau_orientation( pck(), 301 ).value();
    CHECK( moon.terms == 13 );
    CHECK( moon.pm[2] == -1.4e-12 );
    const IauOrientation mars = tf::iau_orientation( pck(), 499 ).value();
    CHECK( mars.phase_degree == 2 );
}

} // namespace lunorbit_unity_id
