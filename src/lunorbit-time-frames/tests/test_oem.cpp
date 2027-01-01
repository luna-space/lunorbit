// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// CCSDS Orbit Ephemeris Messages (spec 0017, increment 1): the writer by the letter and its refusals (test 1), the
// reader on messages in the layout of the standard's annex G and its errors (test 2), the round trip (test 3), time
// tags as epochs (test 5) and Lagrange interpolation (test 6). Test 4 (an independent reader) is in
// oracle/independent/check_oem.py and its data.
#include <array>
#include <cmath>
#include <cstddef>
#include <format>
#include <numbers>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/calendar.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/earth_orientation.hpp"
#include "lunorbit/time_frames/host/epoch_text.hpp"
#include "lunorbit/time_frames/host/oem.hpp"

namespace lunorbit_unity_id
{

namespace
{

namespace tf = lunorbit::time_frames;
using Catch::Matchers::ContainsSubstring;
using lunorbit::Mat6d;
using lunorbit::Vec3d;
using lunorbit::Vec6d;

tf::DateTime tag( std::string_view s )
{
    return tf::parse_time_tag( s ).value();
}

// The message of test 1: two segments; the first with accelerations, comments in every allowed place, covariance in
// RTN and in REF_FRAME; the second with REF_FRAME_EPOCH, no interpolation and no covariance.
tf::Oem message()
{
    tf::Oem m;
    m.header = { .version = "3.0",
                 .comments = { "lunorbit test message" },
                 .classification = "SBU",
                 .creation_date = tag( "2026-11-13T12:00:00" ),
                 .originator = "LUNORBIT",
                 .message_id = "T-1" };
    tf::OemSegment a;
    a.metadata = { .comments = { "first arc" },
                   .object_name = "TEST SAT",
                   .object_id = "2026-001A",
                   .center_name = "EARTH",
                   .ref_frame = "GCRF",
                   .time_system = "UTC",
                   .start_time = tag( "2026-10-01T00:00:00" ),
                   .useable_start_time = tag( "2026-10-01T00:00:00" ),
                   .useable_stop_time = tag( "2026-10-01T00:01:00" ),
                   .stop_time = tag( "2026-10-01T00:01:00" ),
                   .interpolation = "LAGRANGE",
                   .interpolation_degree = 1 };
    a.comments = { "predicted" };
    for ( int k = 0; k < 2; ++k )
    {
        Vec6d x;
        x << 6778.125 + k, -1234.5, 0.0, -0.25, 7.5, 0.001 * ( k + 1 );
        a.states.push_back(
            { .epoch = tag( k == 0 ? "2026-10-01T00:00:00" : "2026-10-01T00:01:00" ),
              .x = x,
              .acceleration = Vec3d{ -8e-3, 1.25e-3, 0.0 } } );
    }
    a.covariance_comments = { "formal" };
    for ( int k = 0; k < 2; ++k )
    {
        Mat6d p;
        for ( int i = 0; i < 6; ++i )
        {
            for ( int j = 0; j <= i; ++j )
            {
                p( i, j ) = static_cast< double >( ( ( i + 1 ) * 10 + ( j + 1 ) ) * ( k + 1 ) ) * 0x1p-10;
                p( j, i ) = p( i, j );
            }
        }
        a.covariances.push_back(
            { .epoch = a.states[static_cast< std::size_t >( k )].epoch, .frame = k == 0 ? "RTN" : "", .matrix = p } );
    }
    tf::OemSegment b;
    b.metadata = { .object_name = "TEST SAT",
                   .object_id = "2026-001A",
                   .center_name = "EARTH",
                   .ref_frame = "ITRF2020",
                   .ref_frame_epoch = tag( "2026-01-01T00:00:00" ),
                   .time_system = "UTC",
                   .start_time = tag( "2026-10-01T00:02:00" ),
                   .stop_time = tag( "2026-10-01T00:03:00" ) };
    for ( int k = 0; k < 2; ++k )
    {
        Vec6d x;
        x << -4000.0 - k, 5000.5, 1.0e-9, 1.0, -2.0, 3.0;
        b.states.push_back( { .epoch = tag( k == 0 ? "2026-10-01T00:02:00" : "2026-10-01T00:03:00" ), .x = x } );
    }
    m.segments = { a, b };
    return m;
}

constexpr std::string_view expected = R"OEM(CCSDS_OEM_VERS       = 3.0
COMMENT lunorbit test message
CLASSIFICATION       = SBU
CREATION_DATE        = 2026-11-13T12:00:00.000
ORIGINATOR           = LUNORBIT
MESSAGE_ID           = T-1

META_START
COMMENT first arc
OBJECT_NAME          = TEST SAT
OBJECT_ID            = 2026-001A
CENTER_NAME          = EARTH
REF_FRAME            = GCRF
TIME_SYSTEM          = UTC
START_TIME           = 2026-10-01T00:00:00.000
USEABLE_START_TIME   = 2026-10-01T00:00:00.000
USEABLE_STOP_TIME    = 2026-10-01T00:01:00.000
STOP_TIME            = 2026-10-01T00:01:00.000
INTERPOLATION        = LAGRANGE
INTERPOLATION_DEGREE = 1
META_STOP

COMMENT predicted
2026-10-01T00:00:00.000  6.778125000000000e+03 -1.234500000000000e+03  0.000000000000000e+00 -2.500000000000000e-01  7.500000000000000e+00  1.000000000000000e-03 -8.000000000000000e-03  1.250000000000000e-03  0.000000000000000e+00
2026-10-01T00:01:00.000  6.779125000000000e+03 -1.234500000000000e+03  0.000000000000000e+00 -2.500000000000000e-01  7.500000000000000e+00  2.000000000000000e-03 -8.000000000000000e-03  1.250000000000000e-03  0.000000000000000e+00

COVARIANCE_START
COMMENT formal
EPOCH                = 2026-10-01T00:00:00.000
COV_REF_FRAME        = RTN
 1.074218750000000e-02
 2.050781250000000e-02  2.148437500000000e-02
 3.027343750000000e-02  3.125000000000000e-02  3.222656250000000e-02
 4.003906250000000e-02  4.101562500000000e-02  4.199218750000000e-02  4.296875000000000e-02
 4.980468750000000e-02  5.078125000000000e-02  5.175781250000000e-02  5.273437500000000e-02  5.371093750000000e-02
 5.957031250000000e-02  6.054687500000000e-02  6.152343750000000e-02  6.250000000000000e-02  6.347656250000000e-02  6.445312500000000e-02

EPOCH                = 2026-10-01T00:01:00.000
 2.148437500000000e-02
 4.101562500000000e-02  4.296875000000000e-02
 6.054687500000000e-02  6.250000000000000e-02  6.445312500000000e-02
 8.007812500000000e-02  8.203125000000000e-02  8.398437500000000e-02  8.593750000000000e-02
 9.960937500000000e-02  1.015625000000000e-01  1.035156250000000e-01  1.054687500000000e-01  1.074218750000000e-01
 1.191406250000000e-01  1.210937500000000e-01  1.230468750000000e-01  1.250000000000000e-01  1.269531250000000e-01  1.289062500000000e-01
COVARIANCE_STOP

META_START
OBJECT_NAME          = TEST SAT
OBJECT_ID            = 2026-001A
CENTER_NAME          = EARTH
REF_FRAME            = ITRF2020
REF_FRAME_EPOCH      = 2026-01-01T00:00:00.000
TIME_SYSTEM          = UTC
START_TIME           = 2026-10-01T00:02:00.000
STOP_TIME            = 2026-10-01T00:03:00.000
META_STOP

2026-10-01T00:02:00.000 -4.000000000000000e+03  5.000500000000000e+03  1.000000000000000e-09  1.000000000000000e+00 -2.000000000000000e+00  3.000000000000000e+00
2026-10-01T00:03:00.000 -4.001000000000000e+03  5.000500000000000e+03  1.000000000000000e-09  1.000000000000000e+00 -2.000000000000000e+00  3.000000000000000e+00
)OEM";

std::string refusal( const tf::Oem& m, const tf::OemFormat& f = {} )
{
    const auto text = tf::format_oem( m, f );
    REQUIRE( !text.has_value() );
    return text.error().message;
}

// A message in the layout of annex G (Figures G-11 to G-13), written for the test.
constexpr std::string_view annex_layout = R"OEM(CCSDS_OEM_VERS = 2.0

COMMENT header comment
CREATION_DATE = 2026-318T11:17:33Z
ORIGINATOR = TEST

META_START
OBJECT_NAME         = TEST SAT
OBJECT_ID           = 2026-001A
CENTER_NAME         = EARTH
REF_FRAME           = GCRF
TIME_SYSTEM         = GPS
START_TIME          = 2026-10-01T00:00:00
STOP_TIME           = 2026-274T00:02:00.5
INTERPOLATION       = LAGRANGE
INTERPOLATION_DEGREE = +2
META_STOP

COMMENT   data comment

2026-10-01T00:00:00 2789.619 -280.045 -1746.755    4.73372 -2.49586 -1.04195
2026-10-01T00:01:00Z   2783.419 -308.143 -1877.071 +5.18604 -2.42124 -1.99608E+00
2026-274T00:02:00.5 2776.033 -063.042 -2.008682e3 5.63678 -2.33951 -1.94687 0.008 0.001 -0.159

COVARIANCE_START
EPOCH = 2026-10-01T00:00:00
COV_REF_FRAME = RTN
 3.3313494e-04
 4.6189273e-04 6.7824216e-04
-3.0700078e-04 -4.2212341e-04 3.2319319e-04
-3.3493650e-07 -4.6860842e-07 2.4849495e-07       4.2960228e-10
-2.2118325e-07 -2.8641868e-07 1.7980986e-07       2.6088992e-10   1.7675147e-10
-3.0413460e-07 -4.9894969e-07 3.5403109e-07       1.8692631e-10   1.0088625e-10   6.2244443e-10
COVARIANCE_STOP
)OEM";

std::string with_line_ends( std::string_view text, std::string_view end )
{
    std::string out;
    for ( const char c : text )
    {
        if ( c == '\n' )
        {
            out += end;
        }
        else
        {
            out += c;
        }
    }
    return out;
}

std::string parse_error( std::string_view text )
{
    const auto oem = tf::parse_oem( text );
    REQUIRE( !oem.has_value() );
    return oem.error().message;
}

// A minimal valid message with the given lines in place of the data section.
std::string minimal( std::string_view data )
{
    return std::format(
        "CCSDS_OEM_VERS = 3.0\nCREATION_DATE = 2026-11-13T00:00:00\nORIGINATOR = TEST\nMETA_START\nOBJECT_NAME = "
        "X\nOBJECT_ID = Y\nCENTER_NAME = EARTH\nREF_FRAME = GCRF\nTIME_SYSTEM = UTC\nSTART_TIME = "
        "2026-10-01T00:00:00\nSTOP_TIME = 2026-10-01T00:01:00\nMETA_STOP\n{}",
        data );
}

constexpr std::string_view line0 = "2026-10-01T00:00:00 1 2 3 4 5 6\n"; // line 13 of minimal()

double label_difference( const tf::DateTime& a, const tf::DateTime& b )
{
    return ( tf::detail::calendar_offset( a ) - tf::detail::calendar_offset( b ) ).to_seconds();
}

// A segment of `n` states every `step` seconds from 2026-10-01T00:00:00 UTC, x( t ) from f.
template< class F >
tf::OemSegment sampled( int n, int step, int degree, F f )
{
    tf::OemSegment s;
    const auto t0 = tag( "2026-10-01T00:00:00" );
    for ( int k = 0; k < n; ++k )
    {
        s.states.push_back(
            { .epoch = tf::detail::calendar_from_offset(
                  tf::detail::calendar_offset( t0 ) + tf::Duration::from_seconds( k * step ) ),
              .x = f( static_cast< double >( k * step ) ) } );
    }
    s.metadata = { .object_name = "X",
                   .object_id = "Y",
                   .center_name = "EARTH",
                   .ref_frame = "GCRF",
                   .time_system = "UTC",
                   .start_time = s.states.front().epoch,
                   .stop_time = s.states.back().epoch,
                   .interpolation = "LAGRANGE",
                   .interpolation_degree = degree };
    return s;
}

tf::DateTime at_seconds( double seconds )
{
    const auto t0 = tag( "2026-10-01T00:00:00" );
    return tf::detail::calendar_from_offset( tf::detail::calendar_offset( t0 ) + *tf::Duration::nearest( seconds ) );
}

// A Keplerian LEO orbit (a = 6778 km, e = 0.001, i = 51.6 deg) at t seconds from perigee [km, km/s].
Vec6d kepler( double t )
{
    constexpr double mu = 398600.4418;
    constexpr double a = 6778.0;
    constexpr double e = 0.001;
    const double n = std::sqrt( mu / ( a * a * a ) );
    const double m = n * t;
    double big_e = m;
    for ( int k = 0; k < 20; ++k )
    {
        big_e -= ( big_e - e * std::sin( big_e ) - m ) / ( 1.0 - e * std::cos( big_e ) );
    }
    const double c = std::cos( big_e );
    const double s = std::sin( big_e );
    const double b = a * std::sqrt( 1.0 - e * e );
    const double r = a * ( 1.0 - e * c );
    const Vec3d p{ a * ( c - e ), b * s, 0.0 };
    const Vec3d v = Vec3d{ -a * s, b * c, 0.0 } * ( n * a / r );
    const double inc = 51.6 * std::numbers::pi / 180.0;
    lunorbit::Mat3d rot;
    rot << 1.0, 0.0, 0.0, 0.0, std::cos( inc ), -std::sin( inc ), 0.0, std::sin( inc ), std::cos( inc );
    Vec6d out;
    out << rot * p, rot * v;
    return out;
}

} // namespace

TEST_CASE( "OEM: the writer by the letter (spec 0017 test 1)", "[oem]" )
{
    const auto text = tf::format_oem( message(), { .epoch_digits = 3 } );
    REQUIRE( text );
    CHECK( *text == expected );
}

TEST_CASE( "OEM: the writer's refusals (spec 0017 test 1)", "[oem]" )
{
    auto m = message();
    m.header.version = "1.0";
    CHECK_THAT( refusal( m ), ContainsSubstring( "3.0 or 2.0" ) );
    m = message();
    m.header.version = "2.0";
    CHECK_THAT( refusal( m ), ContainsSubstring( "need version 3.0" ) );
    m.header.classification.clear();
    m.header.message_id.clear();
    CHECK( tf::format_oem( m ) );
    m = message();
    m.header.originator.clear();
    CHECK_THAT( refusal( m ), ContainsSubstring( "ORIGINATOR is empty" ) );
    m = message();
    m.segments[1].metadata.object_id.clear();
    CHECK_THAT( refusal( m ), ContainsSubstring( "segment 1: OBJECT_ID is empty" ) );
    m = message();
    m.segments.clear();
    CHECK_THAT( refusal( m ), ContainsSubstring( "no segments" ) );
    m = message();
    m.segments[1].states.clear();
    CHECK_THAT( refusal( m ), ContainsSubstring( "segment 1: no states" ) );
    m = message();
    std::swap( m.segments[1].states[0], m.segments[1].states[1] );
    CHECK_THAT( refusal( m ), ContainsSubstring( "state 1: not after" ) );
    m = message();
    m.segments[1].states[0].x[2] = std::nan( "" );
    CHECK_THAT( refusal( m ), ContainsSubstring( "not finite" ) );
    m = message();
    m.segments[0].metadata.start_time = tag( "2026-10-01T00:00:01" );
    m.segments[0].metadata.useable_start_time.reset();
    CHECK_THAT( refusal( m ), ContainsSubstring( "states outside [START_TIME, STOP_TIME]" ) );
    m = message();
    m.segments[0].metadata.useable_stop_time = tag( "2026-10-01T00:05:00" );
    CHECK_THAT( refusal( m ), ContainsSubstring( "USEABLE time outside" ) );
    m = message();
    m.segments[0].covariances[1].epoch = tag( "2026-10-01T00:01:30" );
    CHECK_THAT( refusal( m ), ContainsSubstring( "covariance 1:" ) );
    m = message();
    m.segments[0].covariances[0].matrix( 0, 5 ) += 1e-3;
    CHECK_THAT( refusal( m ), ContainsSubstring( "not symmetric" ) );
    m = message();
    m.segments[0].metadata.interpolation_degree = 2;
    CHECK_THAT( refusal( m ), ContainsSubstring( "INTERPOLATION_DEGREE 2 with 2 states" ) );
    m = message();
    m.segments[0].metadata.interpolation_degree = 0;
    CHECK_THAT( refusal( m ), ContainsSubstring( "INTERPOLATION_DEGREE 0" ) );
    m = message();
    m.segments[1].metadata.time_system = "TAI";
    CHECK_THAT( refusal( m ), ContainsSubstring( "TIME_SYSTEM differs" ) );
    m = message();
    m.segments[0].comments.emplace_back( "a\ttab" );
    CHECK_THAT( refusal( m ), ContainsSubstring( "not printable ASCII" ) );
    m = message();
    m.header.comments.emplace_back( 250, 'x' );
    CHECK_THAT( refusal( m ), ContainsSubstring( "line 3 has 258 characters" ) );
    CHECK_THAT( refusal( message(), { .epoch_digits = 10 } ), ContainsSubstring( "epoch_digits 10" ) );
}

TEST_CASE( "OEM: the reader on the layout of annex G (spec 0017 test 2)", "[oem]" )
{
    for ( const std::string_view end : { "\n", "\r\n", "\r", "\n\r" } )
    {
        const auto oem = tf::parse_oem( with_line_ends( annex_layout, end ) );
        REQUIRE( oem );
        CHECK( oem->header.version == "2.0" );
        CHECK( oem->header.comments == std::vector< std::string >{ "header comment" } );
        CHECK( oem->header.creation_date == tag( "2026-11-14T11:17:33" ) );
        CHECK( oem->header.originator == "TEST" );
        REQUIRE( oem->segments.size() == 1 );
        const auto& s = oem->segments[0];
        CHECK( s.metadata.object_name == "TEST SAT" );
        CHECK( s.metadata.time_system == "GPS" );
        CHECK( s.metadata.stop_time == tag( "2026-10-01T00:02:00.5" ) );
        CHECK( s.metadata.interpolation == "LAGRANGE" );
        CHECK( s.metadata.interpolation_degree == 2 );
        CHECK( s.comments == std::vector< std::string >{ "  data comment" } );
        REQUIRE( s.states.size() == 3 );
        CHECK( s.states[1].epoch == tag( "2026-10-01T00:01:00" ) );
        CHECK( s.states[1].x[3] == 5.18604 );
        CHECK( s.states[1].x[5] == -1.99608 );
        CHECK_FALSE( s.states[1].acceleration );
        CHECK( s.states[2].x[1] == -63.042 );
        CHECK( s.states[2].x[2] == -2008.682 );
        REQUIRE( s.states[2].acceleration.has_value() );
        CHECK( s.states[2].acceleration.value_or( Vec3d::Zero() )[2] == -0.159 );
        REQUIRE( s.covariances.size() == 1 );
        CHECK( s.covariances[0].frame == "RTN" );
        CHECK( s.covariances[0].matrix( 3, 1 ) == -4.6860842e-07 );
        CHECK( s.covariances[0].matrix( 1, 3 ) == -4.6860842e-07 );
        CHECK( s.covariances[0].matrix( 5, 5 ) == 6.2244443e-10 );
    }
}

TEST_CASE( "OEM: the reader's errors (spec 0017 test 2)", "[oem]" )
{
    CHECK_THAT( parse_error( "\n  \n" ), ContainsSubstring( "an empty message" ) );
    CHECK_THAT(
        parse_error( "ORIGINATOR = X\n" ), ContainsSubstring( "line 1: the first line is not CCSDS_OEM_VERS" ) );
    CHECK_THAT( parse_error( "CCSDS_OEM_VERS = 4.0\n" ), ContainsSubstring( "line 1: CCSDS_OEM_VERS 4.0" ) );
    CHECK_THAT( parse_error( "CCSDS_OEM_VERS = 3.0\nFOO = 1\n" ), ContainsSubstring( "line 2: unknown header" ) );
    CHECK_THAT(
        parse_error( "CCSDS_OEM_VERS = 3.0\nCREATION_DATE = 2026-11-13T00:00:00\nMETA_START\n" ),
        ContainsSubstring( "line 3: ORIGINATOR missing" ) );
    CHECK_THAT(
        parse_error( "CCSDS_OEM_VERS = 3.0\nORIGINATOR = A\nORIGINATOR = B\n" ),
        ContainsSubstring( "line 3: ORIGINATOR given twice" ) );
    CHECK_THAT( parse_error( minimal( "" ) ), ContainsSubstring( "line 12: a segment without ephemeris" ) );
    CHECK( tf::parse_oem( minimal( line0 ) ) );
    CHECK_THAT(
        parse_error( minimal( "2026-10-01T00:00:00 1 2 3 4 5 6 7\n" ) ),
        ContainsSubstring( "line 13: an ephemeris data line with 8 items" ) );
    CHECK_THAT(
        parse_error( minimal( "2026-10-01T00:00:00 1 2 3x 4 5 6\n" ) ),
        ContainsSubstring( "line 13: not a number: '3x'" ) );
    CHECK_THAT(
        parse_error( minimal( "2026-13-01T00:00:00 1 2 3 4 5 6\n" ) ), ContainsSubstring( "line 13: the epoch" ) );
    CHECK_THAT(
        parse_error( minimal( std::format( "{}COMMENT late\n", line0 ) ) ),
        ContainsSubstring( "line 14: a comment between ephemeris data lines" ) );
    CHECK_THAT(
        parse_error( minimal( std::format( "{}COVARIANCE_START\nEPOCH = 2026-10-01T00:00:00\n1\n2 3 4\n", line0 ) ) ),
        ContainsSubstring( "line 17: covariance row 2 with 3 values" ) );
    CHECK_THAT(
        parse_error( minimal(
            std::format( "{}COVARIANCE_START\nEPOCH = 2026-10-01T00:00:00\n1\n2 3\nCOVARIANCE_STOP\n", line0 ) ) ),
        ContainsSubstring( "line 18: a covariance matrix with 2 of its 6 rows" ) );
    CHECK_THAT(
        parse_error( minimal( std::format( "{}COVARIANCE_START\n1\n", line0 ) ) ),
        ContainsSubstring( "line 15: covariance values before EPOCH" ) );
    CHECK_THAT(
        parse_error( minimal( std::format( "{}COVARIANCE_START\nEPOCH = 2026-10-01T00:00:00\n", line0 ) ) ),
        ContainsSubstring( "COVARIANCE_STOP missing" ) );
    CHECK_THAT(
        parse_error(
            "CCSDS_OEM_VERS = 3.0\nCREATION_DATE = 2026-11-13T00:00:00\nORIGINATOR = A\nMETA_START\n"
            "OBJECT_NAME = X\nMETA_STOP\n" ),
        ContainsSubstring( "line 6: OBJECT_ID missing" ) );
    CHECK_THAT(
        parse_error( "CCSDS_OEM_VERS = 3.0\nCREATION_DATE = 2026-11-13T00:00:00\nORIGINATOR = A\nMETA_START\n" ),
        ContainsSubstring( "META_STOP missing" ) );
}

TEST_CASE( "OEM: the round trip (spec 0017 test 3)", "[oem]" )
{
    auto m = message();
    // Values with all 17 digits, read back to the 16 written.
    m.segments[1].states[0].x << std::numbers::pi * 1e3, -std::numbers::e, 1.0 / 3.0, std::numbers::sqrt2 * 1e-3,
        -std::numbers::ln2, 6.02214076e23;
    const auto text = tf::format_oem( m );
    REQUIRE( text );
    const auto back = tf::parse_oem( *text );
    REQUIRE( back );
    const auto again = tf::format_oem( *back );
    REQUIRE( again );
    CHECK( *again == *text );
    const Vec6d& x = m.segments[1].states[0].x;
    const Vec6d& y = back->segments[1].states[0].x;
    CHECK( ( ( x - y ).array().abs() / x.array().abs() ).maxCoeff() < 1e-15 );
    CHECK( back->segments[0].covariances[0].matrix == m.segments[0].covariances[0].matrix );
    CHECK( back->segments[0].covariances[1].frame.empty() );
    CHECK( back->segments[1].metadata.ref_frame_epoch == m.segments[1].metadata.ref_frame_epoch );
    CHECK( back->segments[0].metadata.useable_start_time == m.segments[0].metadata.useable_start_time );
}

TEST_CASE( "OEM: time tags as epochs (spec 0017 test 5)", "[oem]" )
{
    using tf::TimeScale;
    // Eq. (1) against spec 0006's text epochs and spec 0011's TT -> TDB.
    for ( const auto& [system, text] :
          std::array< std::pair< std::string_view, std::string_view >, 4 >{ { { "UTC", "2016-12-31T23:59:60.5" },
                                                                              { "TAI", "2026-10-01T00:00:00.25" },
                                                                              { "TT", "2026-10-01T12:00:00" },
                                                                              { "GPS", "2026-10-01T00:00:17" } } } )
    {
        const auto t = tf::oem_epoch( tag( text ), system );
        REQUIRE( t );
        const auto tt = tf::parse_epoch< TimeScale::TT >( std::format( "{} {}", text, system ) );
        REQUIRE( tt );
        CHECK( *t == tf::tdb_from_tt( *tt ) );
        // Back: the same tag, to the round trip of TT -> TDB -> TT (picoseconds).
        const auto back = tf::oem_time_tag( *t, system );
        REQUIRE( back );
        CHECK( std::abs( label_difference( *back, tag( text ) ) ) < 1e-12 );
        if ( system == "UTC" )
        {
            CHECK( back->time.second == 60 );
        }
    }
    const auto tdb = tf::oem_epoch( tag( "2026-10-01T00:00:00" ), "tdb" );
    REQUIRE( tdb );
    CHECK( *tdb == tf::parse_epoch< TimeScale::TDB >( "2026-10-01T00:00:00 TDB" ).value() );
    CHECK( tf::oem_time_tag( *tdb, "TDB" ).value() == tag( "2026-10-01T00:00:00" ) );
    // Across the leap second: one second apart in UTC labels, two in TT.
    const auto before = tf::oem_epoch( tag( "2016-12-31T23:59:59" ), "UTC" ).value();
    const auto after = tf::oem_epoch( tag( "2017-01-01T00:00:00" ), "UTC" ).value();
    CHECK( std::abs( ( after - before ).to_seconds() - 2.0 ) < 1e-9 );
    CHECK_THAT( tf::oem_epoch( tag( "2026-10-01T00:00:00" ), "UT1" ).error().message, ContainsSubstring( "UT1" ) );
    CHECK_FALSE( tf::oem_epoch( tag( "2026-10-01T23:59:60" ), "UTC" ) );
}

TEST_CASE( "OEM: Lagrange interpolation (spec 0017 test 6)", "[oem]" )
{
    // A polynomial of the degree, exactly, also in the first and last intervals.
    const auto poly = []( double t )
    {
        const double u = t / 600.0;
        Vec6d x;
        x << 7000.0 + u * ( 3.0 - u * ( 0.5 + u * ( 0.25 - u * 0.125 ) ) ), -2.0 * u, u * u * u * u, 1.0, u * u,
            -u * u * u;
        return x;
    };
    const auto s = sampled( 20, 60, 4, poly );
    for ( const double t : { 0.0, 7.5, 30.0, 59.0, 600.0, 610.25, 1111.0, 1139.0, 1140.0 } )
    {
        const auto x = tf::interpolate( s, at_seconds( t ) );
        REQUIRE( x );
        CHECK( ( *x - poly( t ) ).cwiseAbs().maxCoeff() < 1e-10 );
    }
    auto linear = s;
    linear.metadata.interpolation = "LINEAR";
    CHECK( std::abs( tf::interpolate( linear, at_seconds( 90.0 ) ).value()[1] - poly( 90.0 )[1] ) < 1e-14 );
    // A LEO orbit every 60 s with degree 8: within 1 mm and 1 um/s at the midpoints.
    const auto orbit = sampled( 121, 60, 8, kepler );
    double dr = 0.0;
    double dv = 0.0;
    for ( int k = 0; k < 120; ++k )
    {
        const double t = 60.0 * k + 30.0;
        const Vec6d e = tf::interpolate( orbit, at_seconds( t ) ).value() - kepler( t );
        dr = std::max( dr, e.head< 3 >().norm() );
        dv = std::max( dv, e.tail< 3 >().norm() );
    }
    CHECK( dr < 1e-6 );
    CHECK( dv < 1e-9 );
    // Errors.
    CHECK_THAT( tf::interpolate( s, at_seconds( -1.0 ) ).error().message, ContainsSubstring( "outside" ) );
    CHECK_THAT( tf::interpolate( s, at_seconds( 1141.0 ) ).error().message, ContainsSubstring( "outside" ) );
    auto hermite = s;
    hermite.metadata.interpolation = "HERMITE";
    CHECK_THAT( tf::interpolate( hermite, at_seconds( 1.0 ) ).error().message, ContainsSubstring( "HERMITE" ) );
    auto none = s;
    none.metadata.interpolation.clear();
    CHECK_THAT( tf::interpolate( none, at_seconds( 1.0 ) ).error().message, ContainsSubstring( "(none)" ) );
    auto few = sampled( 4, 60, 4, poly );
    CHECK_THAT( tf::interpolate( few, at_seconds( 1.0 ) ).error().message, ContainsSubstring( "4 states" ) );
}

} // namespace lunorbit_unity_id
