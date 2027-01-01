// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// The fixes file (spec 0018 tests 1 to 3): round trips, epochs in every scale and across a leap second, and the errors
// with their lines.
#include <cmath>
#include <cstddef>
#include <string>
#include <string_view>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include "lunorbit/estimation/host/fixes.hpp"
#include "lunorbit/estimation/host/fixes_file.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/host/epoch_text.hpp"

namespace lunorbit_unity_id
{

namespace
{

using namespace lunorbit::estimation;
using Catch::Matchers::ContainsSubstring;
using lunorbit::Vec3d;

Gps gps( std::string_view text )
{
    return lunorbit::time_frames::parse_epoch< lunorbit::time_frames::TimeScale::GPS >( text ).value();
}

FixSet sample( bool velocities )
{
    FixSet f{ .sigma_r = 1e-3, .sigma_v = 1e-6 };
    for ( int k = 0; k < 4; ++k )
    {
        f.epochs.push_back(
            gps( "2026-10-01T00:00:00 GPS" ) + lunorbit::time_frames::Duration::from_milliseconds( 10'500 * k ) );
        f.positions.emplace_back( -1723.554367123 + k, -813.147859456, -6528.448237789e-3 );
        if ( velocities )
        {
            f.velocities.emplace_back( 7.079512123456, 1.959766e-9, -2.114504 * k );
        }
    }
    return f;
}

std::string error_of( std::string_view text )
{
    const auto f = parse_fixes_csv( text, 1e-3, 0.0, "fixes.csv" );
    REQUIRE( !f.has_value() );
    return std::format( "{}", f.error() );
}

} // namespace

TEST_CASE( "Fixes file: round trips (spec 0018 test 1)", "[estimation][fixes-file]" )
{
    for ( const bool velocities : { true, false } )
    {
        const FixSet f = sample( velocities );
        const std::string text = format_fixes_csv( f );
        CHECK( text.starts_with( "# fixes\n# frame: ITRF\n# units: km, km/s\nepoch,x,y,z" ) );
        CHECK(
            text.find( "2026-10-01T00:00:10.5 GPS,-1722.554367123,-813.147859456,-6.528448238" ) != std::string::npos );
        const auto back = parse_fixes_csv( text, f.sigma_r, f.sigma_v );
        REQUIRE( back );
        REQUIRE( back->epochs.size() == 4 );
        CHECK( back->epochs == f.epochs );
        CHECK( back->sigma_r == f.sigma_r );
        CHECK( back->velocities.size() == ( velocities ? 4 : 0 ) );
        for ( std::size_t i = 0; i < 4; ++i )
        {
            CHECK( ( back->positions[i] - f.positions[i] ).cwiseAbs().maxCoeff() < 0.6e-9 );
            if ( velocities )
            {
                CHECK( ( back->velocities[i] - f.velocities[i] ).cwiseAbs().maxCoeff() < 0.6e-12 );
            }
        }
        // Written again: the same text.
        CHECK( format_fixes_csv( *back ) == text );
    }
    // Columns in another order, blanks, comments and blank lines, CR LF.
    const auto f = parse_fixes_csv(
        "# a comment\r\n\r\n z , epoch, x, y \r\n 3 , 2026-10-01T00:00:00 GPS , 1, 2 \r\n# another\r\n"
        "6,2026-10-01T00:00:01 GPS,4,5\r\n",
        2e-3, 0.0 );
    REQUIRE( f );
    REQUIRE( f->epochs.size() == 2 );
    CHECK( f->positions[0] == Vec3d{ 1.0, 2.0, 3.0 } );
    CHECK( f->positions[1] == Vec3d{ 4.0, 5.0, 6.0 } );
    CHECK( f->velocities.empty() );
    CHECK( f->sigma_r == 2e-3 );
}

TEST_CASE( "Fixes file: epochs in every scale (spec 0018 test 2)", "[estimation][fixes-file]" )
{
    const auto f = parse_fixes_csv(
        "epoch,x,y,z\n"
        "2016-12-31T23:59:59 UTC,1,0,0\n"
        "2016-12-31T23:59:60.5 UTC,1,0,0\n"
        "2017-01-01T00:00:37 TAI,1,0,0\n"
        "2017-01-01T00:01:10.184 TT,1,0,0\n"
        "2017-01-01T00:01:00 GPS,1,0,0\n",
        1e-3, 0.0 );
    REQUIRE( f );
    REQUIRE( f->epochs.size() == 5 );
    // GPS = UTC + 17 s before the leap second: 23:59:59 UTC is 00:00:16 GPS, and 23:59:60.5 is 00:00:17.5;
    // GPS = TAI - 19 s and TT - 51.184 s.
    CHECK( f->epochs[0] == gps( "2017-01-01T00:00:16 GPS" ) );
    CHECK( f->epochs[1] == gps( "2017-01-01T00:00:17.5 GPS" ) );
    CHECK( f->epochs[2] == gps( "2017-01-01T00:00:18 GPS" ) );
    CHECK( f->epochs[3] == gps( "2017-01-01T00:00:19 GPS" ) );
    CHECK( f->epochs[4] == gps( "2017-01-01T00:01:00 GPS" ) );
}

TEST_CASE( "Fixes file: errors with their lines (spec 0018 test 3)", "[estimation][fixes-file]" )
{
    CHECK_THAT(
        error_of( "epoch,x,y\n" ), ContainsSubstring( "fixes.csv:1" ) && ContainsSubstring( "column 'z' missing" ) );
    CHECK_THAT( error_of( "epoch,x,y,z,w\n" ), ContainsSubstring( "unknown column 'w'" ) );
    CHECK_THAT( error_of( "epoch,x,y,z,vx\n" ), ContainsSubstring( "all or none" ) );
    CHECK_THAT( error_of( "epoch,x,y,z,x\n" ), ContainsSubstring( "given twice" ) );
    CHECK_THAT(
        error_of( "epoch,x,y,z\n2026-10-01T00:00:00 GPS,1,2,three\n" ),
        ContainsSubstring( "fixes.csv:2" ) && ContainsSubstring( "z: not a number: 'three'" ) );
    CHECK_THAT(
        error_of( "epoch,x,y,z\n2026-10-01T00:00:00 GPS,1,2\n" ), ContainsSubstring( "3 fields, the header has 4" ) );
    CHECK_THAT( error_of( "epoch,x,y,z\n2026-10-01T00:00:00,1,2,3\n" ), ContainsSubstring( "fixes.csv:2" ) );
    CHECK_THAT(
        error_of( "epoch,x,y,z\n2026-10-01T00:00:01 GPS,1,2,3\n2026-10-01T00:00:00 GPS,1,2,3\n" ),
        ContainsSubstring( "fixes.csv:3" ) && ContainsSubstring( "not after" ) );
    CHECK_THAT( error_of( "# frame: GCRF\nepoch,x,y,z\n" ), ContainsSubstring( "frame 'GCRF': ITRF only" ) );
    CHECK_THAT( error_of( "# only comments\n" ), ContainsSubstring( "no header line" ) );
    CHECK_FALSE( read_fixes_csv( "/nonexistent/fixes.csv", 1e-3 ) );
}

} // namespace lunorbit_unity_id
