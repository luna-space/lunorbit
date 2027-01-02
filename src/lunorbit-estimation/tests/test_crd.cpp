// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// The reader of laser ranging files (spec 0043, "Laser ranges", test 17): a file by hand, each of its numbers by hand,
// and what is no such file or not to be used refused by its line.
#include <cmath>
#include <string>
#include <string_view>
#include <tuple>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/estimation/host/crd.hpp"
#include "lunorbit/time_frames/host/oem.hpp"
#include "lunorbit/time_frames/station.hpp"

namespace lunorbit_unity_id
{

using namespace lunorbit;
using namespace lunorbit::estimation;
namespace tf = lunorbit::time_frames;

namespace
{

// A session from ten to midnight on, its second point after it: two weather records, a transmission's and a bounce's
// epochs; then another station's.
constexpr std::string_view file = R"(H1 CRD  2 2026 03 10 01
H2 ALPHA      7001 11 01  4 TEST
H3 ball       0000001 0001 00000001 0 1 1
H4  1 2026 03 09 23 50 00 2026 03 10 00 10 00  0 0 0 0 1 0 2 0
C0 0 532.000 std
20 85800.000  900.00 280.00  50. 1
20   600.000  910.00 290.00  60. 1
11 86000.000000000000 0.040000000000 std 2 120.0 500 40.0 0.1 0.0 0.0 0.0 0
11   100.000000000000 0.050000000000 std 1 120.0 500 40.0 0.1 0.0 0.0 0.0 0
50 std 40.0 0.1 0.0 0.0 0
H8
H1 CRD  2 2026 03 10 02
H2 BRAVO      7002 11 01  4 TEST
H3 ball       0000001 0001 00000001 0 1 1
H4  1 2026 03 10 01 00 00 2026 03 10 01 10 00  0 0 0 0 1 0 2 0
C0 0 1064.0 ir
11  3700.000000000000 0.045000000000 ir 0 120.0 500 40.0 0.1 0.0 0.0 0.0 0
H8
H9
)";

CrdSettings both()
{
    return { .sigma = 2e-5, .stations = { { "7001", "alpha" }, { "7002", "bravo" } } };
}

std::string why( const std::string& text, const CrdSettings& s = both() )
{
    const auto r = parse_crd( text, s );
    return r ? std::string{ "read" } : r.error().message;
}

// The file with one text in another's place.
std::string with( std::string_view old, std::string_view now )
{
    std::string out{ file };
    const auto at = out.find( old );
    REQUIRE( at != std::string::npos );
    return out.replace( at, old.size(), now );
}

double apart( const Tdb& t, std::string_view utc )
{
    return ( t - tf::oem_epoch( tf::parse_time_tag( utc ).value(), "UTC" ).value() ).to_seconds();
}

} // namespace

TEST_CASE( "laser ranging files: each normal point at its reception, with its light", "[estimation][tracking][laser]" )
{
    const auto r = parse_crd( file, both() ).value();
    CHECK( r.satellite == "ball" );
    CHECK( r.stations == std::vector< std::string >{ "alpha", "bravo" } );
    CHECK( r.passed_over.empty() );
    REQUIRE( r.measurements.size() == 3 );
    const auto& [sent, bounced, received] = std::tie( r.measurements[0], r.measurements[1], r.measurements[2] );
    CHECK( std::fabs( sent.value - 0.02 * tf::speed_of_light ) < 1e-9 );
    CHECK( std::fabs( apart( sent.epoch, "2026-03-09T23:53:20.040" ) ) < 1e-7 );
    CHECK( std::fabs( apart( bounced.epoch, "2026-03-10T00:01:40.025" ) ) < 1e-7 );
    CHECK( std::fabs( apart( received.epoch, "2026-03-10T01:01:40" ) ) < 1e-7 );
    for ( const TrackingMeasurement& m : r.measurements )
    {
        CHECK( m.kind == TrackingKind::LaserRange );
        CHECK( m.sigma == 2e-5 );
        CHECK( m.count == 0.0 );
    }
    CHECK( received.station == 1 );
    // The weather a sixth and two thirds of the way from one record to the next, 1200 s on, over midnight.
    const LaserLight first = sent.light.value_or( LaserLight{} );
    const LaserLight second = bounced.light.value_or( LaserLight{} );
    CHECK( std::fabs( first.wavelength - 0.532 ) < 1e-15 );
    CHECK( std::fabs( first.pressure - ( 900.0 + 10.0 / 6.0 ) ) < 1e-9 );
    CHECK( std::fabs( second.temperature - ( 280.0 + 10.0 * 700.0 / 1200.0 ) ) < 1e-9 );
    CHECK( std::fabs( second.humidity - ( 50.0 + 10.0 * 700.0 / 1200.0 ) ) < 1e-9 );
    CHECK( !received.light ); // no weather in its session
}

TEST_CASE( "laser ranging files: the stations and the target taken", "[estimation][tracking][laser]" )
{
    CrdSettings s = both();
    s.stations.erase( "7002" );
    s.centre_of_mass = 2.5e-4;
    const auto one = parse_crd( file, s ).value();
    CHECK( one.stations.size() == 1 );
    CHECK( one.measurements.size() == 2 );
    CHECK( one.passed_over.at( "7002" ) == 1 );
    CHECK( std::fabs( one.measurements[0].value - 0.02 * tf::speed_of_light - 2.5e-4 ) < 1e-9 );
    // A session its own station calls suspect is passed over, and so said.
    const auto doubted = parse_crd( with( "0 0 0 0 1 0 2 0\nC0 0 532", "0 0 0 0 1 0 2 2\nC0 0 532" ), both() ).value();
    CHECK( doubted.measurements.size() == 1 );
    CHECK( doubted.passed_over.at( "7001 (suspect)" ) == 2 );
    // A session sent again counts once.
    CHECK( parse_crd( std::string{ file } + std::string{ file }, both() ).value().measurements.size() == 3 );
    const auto all = parse_crd( file, { .sigma = 2e-5 } ).value();
    CHECK( all.stations == std::vector< std::string >{ "7001", "7002" } );
    s.stations = { { "9999", "far" } };
    CHECK( why( std::string{ file }, s ).contains( "the file has ball by 7001, 7002" ) );
    const std::string two = with(
        "H3 ball       0000001 0001 00000001 0 1 1\nH4  1 2026 03 10",
        "H3 cube       0000002 0002 00000002 0 1 1\nH4  1 2026 03 10" );
    CHECK( why( two ).contains( "ball, cube: say which" ) );
    s = both();
    s.satellite = "cube";
    CHECK( parse_crd( two, s ).value().measurements.size() == 1 );
    s.satellite = "cone";
    CHECK( why( two, s ).contains( "no target 'cone'" ) );
}

TEST_CASE( "laser ranging files: a header holds for the sessions below it", "[estimation][tracking][laser]" )
{
    // A station's file: its configuration beside it, two sessions on one target with full-rate data between them, then
    // another target's.
    constexpr std::string_view blocks = R"(H1 CRD  2 2026 03 10 01
H2 ALPHA      7001 11 01  4 TEST
C0 0 532.000 std
40 0 0 std 5 5 1.0 100.0 0.0 1.0 0.0 0.0 0.0 3 3 0
H3 ball       0000001 0001 00000001 0 1 1
H4  1 2026 03 09 23 50 00 2026 03 10 00 10 00  0 0 0 0 1 0 2 0
11 86000.000000000000 0.040000000000 std 2 120.0 500 40.0 0.1 0.0 0.0 0.0 0
H8
H4  0 2026 03 10 01 00 00 2026 03 10 01 10 00  0 0 0 0 1 0 2 0
10  3600.000000000000 0.041000000000 std 2 2 0 0 0
H8
H4  1 2026 03 10 01 00 00 2026 03 10 01 10 00  0 0 0 0 1 0 2 0
11  3700.000000000000 0.042000000000 std 2 120.0 500 40.0 0.1 0.0 0.0 0.0 0
H8
H3 cube       0000002 0002 00000002 0 1 1
H4  1 2026 03 10 02 00 00 2026 03 10 02 10 00  0 0 0 0 1 0 2 0
C0 0 1064.0 ir
11  7300.000000000000 0.043000000000 ir 2 120.0 500 40.0 0.1 0.0 0.0 0.0 0
H8
H9
)";
    CrdSettings s{ .sigma = 2e-5, .satellite = "ball" };
    const auto ball = parse_crd( blocks, s ).value();
    REQUIRE( ball.measurements.size() == 2 );
    CHECK( ball.stations == std::vector< std::string >{ "7001" } );
    CHECK( std::fabs( ball.measurements[0].value - 0.02 * tf::speed_of_light ) < 1e-9 );
    CHECK( std::fabs( ball.measurements[1].value - 0.021 * tf::speed_of_light ) < 1e-9 );
    s.satellite = "cube";
    CHECK( parse_crd( blocks, s ).value().measurements.size() == 1 );
    // What a session's own configuration says is not the next one's.
    const std::string block{ blocks };
    const auto last = block.rfind( "H4 " );
    const std::string strayed = block.substr( 0, block.size() - 3 ) + "H4" + block.substr( last + 2, 61 ) +
                                "\n11  7400.0 0.043 ir 2 120.0 500 40.0 0.1 0.0 0.0 0.0 0\nH8\nH9\n";
    CHECK( why( strayed, s ).contains( "no C0 record of the configuration ir" ) );
}

TEST_CASE( "laser ranging files: what is not read is refused by its line", "[estimation][tracking][laser]" )
{
    CHECK( why( "" ).contains( "no session" ) );
    CHECK( why( "CCSDS_TDM_VERS = 2.0\n" ).contains( "before an H1" ) );
    CHECK( why( with( "CRD  2", "CRD  3" ) ).contains( "line 1" ) );
    CHECK( why( with( "H8\nH1", "H1" ) ).contains( "before the H8" ) );
    CHECK( why( std::string{ file.substr( 0, file.size() - 6 ) } ).contains( "without its H8" ) );
    const std::string one{ file.substr( 0, file.find( "H1 CRD  2 2026 03 10 02" ) ) };
    const auto type = one.find( "H4  1" );
    CHECK( why( std::string{ one }.replace( type, 5, "H4  0" ) ).contains( "full-rate or engineering data alone" ) );
    CHECK( why( with( "H2 ALPHA      7001 11 01  4 TEST\n", "" ) ).contains( "without its station" ) );
    CHECK( why( with( "H8\nH1", "H8\nH8\nH1" ) ).contains( "an H8 without the session" ) );
    CHECK( why( with( "H8\nH1", "H4\nH1" ) ).contains( "an H4 before the H8" ) );
    CHECK( why( with( "H8\nH1", "H8\n20 1.0 900.0 280.0 50. 1\nH1" ) ).contains( "outside a session" ) );
    CHECK( why( with( "H8\nH1", "H7\nH1" ) ).contains( "an H7 before the H8" ) );
    CHECK( why( with( "H4  1 2026 03 09", "H4  1 2026 02 30" ) ).contains( "no date" ) );
    CHECK( why( with( "00 10 00  0 0 0 0 1 0 2 0", "00 10 00  0 1 0 0 1 0 2 0" ) ).contains( "correction in them" ) );
    CHECK( why( with( "00 10 00  0 0 0 0 1 0 2 0", "00 10 00  0 0 0 0 1 0 1 0" ) ).contains( "ranges of type 1" ) );
    CHECK( why( with( "01  4 TEST", "01  9 TEST" ) ).contains( "timescale 9" ) );
    CHECK( why( with( "C0 0 532.000 std", "C0 0 532.000 two" ) ).contains( "no C0 record of the configuration std" ) );
    CHECK( why( with( "C0 0 532.000", "C0 0 0.532" ) ).contains( "nm" ) );
    CHECK( why( with( "900.00 280.00", "900.00 7.00" ) ).contains( "none on the ground" ) );
    CHECK( why( with( "0.040000000000 std 2", "0.040000000000 std 5" ) ).contains( "event 5" ) );
    CHECK( why( with( "0.040000000000", "40.0" ) ).contains( "flight" ) );
    CHECK( why( with( "11 86000", "10 86000" ) ).contains( "full-rate" ) );
    CHECK( why( with( "50 std", "77 std" ) ).contains( "no record 77" ) );
    CrdSettings s = both();
    s.sigma = 0.0;
    CHECK( why( std::string{ file }, s ).contains( "sigma" ) );
    CHECK( read_crd( "no_such_file.np2", both() ).error().message.contains( "no_such_file.np2" ) );
}

} // namespace lunorbit_unity_id
