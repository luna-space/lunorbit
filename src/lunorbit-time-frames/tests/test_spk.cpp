// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// SPK type 2/3 evaluation, precedence and chaining on synthetic kernels (spec 0002: eqs. (1)-(4'),
// segment selection, frames, acceptance tests 3 and 6).
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "lunorbit/math/dual.hpp"
#include "lunorbit/time_frames/daf.hpp"
#include "lunorbit/time_frames/host/spk_kernels.hpp"
#include "lunorbit/time_frames/spk.hpp"

#include "spk_test_support.hpp"

namespace lunorbit_unity_id
{

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;
using lunorbit::time_frames::ByteOrder;
using lunorbit::time_frames::DafError;
using lunorbit::time_frames::SpkKernels;
using lunorbit::time_frames::test::at_et;
using lunorbit::time_frames::test::chebyshev_data;
using lunorbit::time_frames::test::TestSegment;
using lunorbit::time_frames::test::write_spk;

namespace
{

// Type 2 segment whose x coefficient c0 is the record index plus `offset` and c1 = 2 (y, z: zero):
// x = r + offset + 2 tau, so the record used and tau are visible in the result.
TestSegment indexed_segment(
    std::int32_t target, std::int32_t center, double init, double intlen, std::size_t n, double offset = 0.0 )
{
    TestSegment s{ .target = target,
                   .center = center,
                   .frame = 1,
                   .type = 2,
                   .start = init,
                   .end = init + static_cast< double >( n ) * intlen,
                   .data = {} };
    s.data = chebyshev_data(
        init, intlen, n, 3, 3,
        [&]( std::size_t r, std::size_t c, std::size_t k )
        {
            if ( c != 0 )
            {
                return 0.0;
            }
            if ( k == 0 )
            {
                return static_cast< double >( r ) + offset;
            }
            return k == 1 ? 2.0 : 0.0;
        } );
    return s;
}

SpkKernels load( const std::vector< TestSegment >& segments, ByteOrder order = ByteOrder::Little )
{
    SpkKernels k;
    REQUIRE( k.load_image( write_spk( segments, order ), "synthetic" ) );
    return k;
}

} // namespace

TEST_CASE( "Type 2: record selection and normalised time (eqs. 1-4)", "[spk]" )
{
    const SpkKernels k{ load( { indexed_segment( 1000, 0, 0.0, 100.0, 5 ) } ) };
    const auto x = [&]( double t ) { return ( *k.state( 1000, 0, at_et( t ), 0.0 ) )[0]; };
    // Record r covers [100 r, 100 r + 100]; tau = ( t - MID ) / 50.
    CHECK( x( 25.0 ) == 0.0 + 2.0 * ( -0.5 ) );
    CHECK( x( 100.0 ) == 1.0 + 2.0 * ( -1.0 ) ); // boundary: next record (eq. 1)
    CHECK( x( 499.0 ) == 4.0 + 2.0 * ( 0.98 ) );
    CHECK( x( 500.0 ) == 4.0 + 2.0 * 1.0 );                                 // segment end: last record
    CHECK( ( *k.state( 1000, 0, at_et( 250.0 ), 0.0 ) )[3] == 2.0 / 50.0 ); // velocity = p' / RADIUS
    const auto outside{ k.state( 1000, 0, at_et( 500.5 ), 0.0 ) };
    REQUIRE( !outside );
    CHECK( outside.error().message.find( "no ephemeris coverage" ) != std::string::npos );
}

TEST_CASE( "Type 3: velocity from its own coefficients (eq. 4')", "[spk]" )
{
    // Position x = 10 + 3 tau, velocity vx = 7 - tau (independent coefficient sets).
    TestSegment s{ .target = 1001, .center = 0, .frame = 1, .type = 3, .start = 0.0, .end = 200.0, .data = {} };
    s.data = chebyshev_data(
        0.0, 200.0, 1, 2, 6,
        []( std::size_t, std::size_t c, std::size_t k )
        {
            if ( c == 0 )
            {
                return k == 0 ? 10.0 : 3.0;
            }
            if ( c == 3 )
            {
                return k == 0 ? 7.0 : -1.0;
            }
            return 0.0;
        } );
    const SpkKernels k{ load( { s } ) };
    const auto st{ k.state( 1001, 0, at_et( 150.0 ), 0.0 ) }; // tau = 0.5
    REQUIRE( st );
    CHECK( ( *st )[0] == 11.5 );
    CHECK( ( *st )[3] == 6.5 );
}

TEST_CASE( "ECLIPJ2000 segments are rotated to J2000 (parser requirement 5)", "[spk]" )
{
    // Constant position ( 0, 1, 0 ) and velocity ( 0, 0, 0 ) in ECLIPJ2000.
    TestSegment s{ .target = 1002, .center = 0, .frame = 17, .type = 3, .start = 0.0, .end = 10.0, .data = {} };
    s.data = chebyshev_data(
        0.0, 10.0, 1, 1, 6, []( std::size_t, std::size_t c, std::size_t ) { return c == 1 ? 1.0 : 0.0; } );
    const SpkKernels k{ load( { s } ) };
    const auto st{ *k.state( 1002, 0, at_et( 5.0 ), 0.0 ) };
    CHECK( st[0] == 0.0 );
    CHECK( st[1] == 0.9174820620691818 );
    CHECK( st[2] == 0.3977771559319137 );

    TestSegment other{ s };
    other.frame = 3; // not supported in-house
    const SpkKernels k2{ load( { other } ) };
    CHECK( k2.segments()[0].status == DafError::UnsupportedFrame );
    REQUIRE( !k2.state( 1002, 0, at_et( 5.0 ), 0.0 ) );
}

TEST_CASE( "Unsupported segment types are recorded and reported", "[spk]" )
{
    TestSegment s{
        .target = 1003, .center = 0, .frame = 1, .type = 13, .start = 0.0, .end = 10.0, .data = { 1.0, 2.0, 3.0 }
    };
    const SpkKernels k{ load( { s } ) };
    REQUIRE( k.segments().size() == 1 );
    CHECK( k.segments()[0].status == DafError::UnsupportedType );
    const auto st{ k.state( 1003, 0, at_et( 5.0 ), 0.0 ) };
    REQUIRE( !st );
    CHECK( st.error().message.find( "unsupported SPK segment type" ) != std::string::npos );
}

TEST_CASE( "Precedence: later segments and later files win (spec 0002 test 6)", "[spk]" )
{
    // Within one file: segment A [0, 300] (x = r + 100 + ...), segment B [200, 500] (x = r + 200 + ...).
    const SpkKernels k{ load(
        { indexed_segment( 2000, 0, 0.0, 100.0, 3, 100.0 ), indexed_segment( 2000, 0, 200.0, 100.0, 3, 200.0 ) } ) };
    const auto x = [&]( const SpkKernels& kernels, double t )
    { return ( *kernels.state( 2000, 0, at_et( t ), 0.0 ) )[0]; };
    CHECK( x( k, 150.0 ) == 101.0 ); // only A
    CHECK( x( k, 250.0 ) == 200.0 ); // both: B (later in the file)
    CHECK( x( k, 450.0 ) == 202.0 ); // only B

    // Across files: the later loaded file wins in the overlap.
    SpkKernels two;
    REQUIRE( two.load_image(
        write_spk( std::vector{ indexed_segment( 2000, 0, 200.0, 100.0, 3, 200.0 ) }, ByteOrder::Little ), "first" ) );
    REQUIRE( two.load_image(
        write_spk( std::vector{ indexed_segment( 2000, 0, 0.0, 100.0, 3, 100.0 ) }, ByteOrder::Big ),
        "second (big-endian)" ) );
    CHECK( x( two, 250.0 ) == 102.0 ); // second file
    CHECK( x( two, 350.0 ) == 201.0 ); // only the first file covers it
}

TEST_CASE( "Chaining along the centre tree", "[spk]" )
{
    // 3 w.r.t. 0, 301 and 399 w.r.t. 3 (the DE layout), constant positions on x.
    const auto constant = []( std::int32_t target, std::int32_t center, double x )
    {
        TestSegment s{
            .target = target, .center = center, .frame = 1, .type = 2, .start = 0.0, .end = 10.0, .data = {}
        };
        s.data = chebyshev_data(
            0.0, 10.0, 1, 1, 3, [x]( std::size_t, std::size_t c, std::size_t ) { return c == 0 ? x : 0.0; } );
        return s;
    };
    const SpkKernels k{ load( { constant( 3, 0, 1000.0 ), constant( 301, 3, 12.0 ), constant( 399, 3, -0.5 ) } ) };
    const auto x = [&]( std::int32_t t, std::int32_t c ) { return ( *k.state( t, c, at_et( 5.0 ), 0.0 ) )[0]; };
    CHECK( x( 301, 399 ) == 12.5 ); // (301 wrt 3) - (399 wrt 3)
    CHECK( x( 399, 301 ) == -12.5 );
    CHECK( x( 301, 0 ) == 1012.0 ); // (301 wrt 3) + (3 wrt 0)
    CHECK( x( 0, 399 ) == -999.5 ); // -( 399 wrt 3 ) - ( 3 wrt 0 )
    CHECK( x( 3, 3 ) == 0.0 );
    REQUIRE( !k.state( 499, 0, at_et( 5.0 ), 0.0 ) ); // no segment for 499: not connected
}

TEST_CASE( "Derivatives with respect to dt (spec 0002 test 3)", "[spk]" )
{
    using D1 = lunorbit::math::Dual< double, lunorbit::math::Static< 1 > >;
    // Type 2: d position / d dt equals the evaluated velocity.
    TestSegment s{ .target = 3000, .center = 0, .frame = 1, .type = 2, .start = 0.0, .end = 1000.0, .data = {} };
    s.data = chebyshev_data(
        0.0, 250.0, 4, 6, 3, []( std::size_t r, std::size_t c, std::size_t k )
        { return std::sin( 1.0 + static_cast< double >( r * 31 + c * 7 + k ) ) / static_cast< double >( k + 1 ); } );
    TestSegment s3{ s };
    s3.target = 3001;
    s3.type = 3;
    // Type 3 with velocity coefficients equal to the exact derivative of the position series:
    // d/dt sum c_k T_k(tau) = (1 / RADIUS) sum c_k T'_k(tau), here for x = c0 + c1 tau + c2 T_2(tau):
    // x' = ( c1 + 4 c2 tau ) / RADIUS = ( c1 / R ) T_0 + ( 4 c2 / R ) T_1.
    s3.data = chebyshev_data(
        0.0, 250.0, 4, 3, 6,
        []( std::size_t, std::size_t c, std::size_t k )
        {
            constexpr double radius{ 125.0 };
            const std::array< double, 3 > p{ 5.0, -2.0, 0.75 };
            if ( c < 3 )
            {
                return p[k];
            }
            if ( k == 0 )
            {
                return p[1] / radius; // velocity series: T_0 coefficient
            }
            return k == 1 ? 4.0 * p[2] / radius : 0.0;
        } );
    const SpkKernels k{ load( { s, s3 } ) };
    for ( const double t : { 3.0, 249.0, 250.0, 600.5, 999.0 } )
    {
        for ( const std::int32_t body : { 3000, 3001 } )
        {
            const auto d{ k.state( body, 0, at_et( t ), D1::variable( 0.0, 0 ) ) };
            REQUIRE( d );
            for ( std::size_t c{ 0 }; c < 3; ++c )
            {
                CHECK_THAT(
                    ( *d )[c].d[0], WithinRel( ( *d )[c + 3].v, 1e-13 ) || WithinAbs( ( *d )[c + 3].v, 1e-16 ) );
            }
        }
    }
}

} // namespace lunorbit_unity_id
