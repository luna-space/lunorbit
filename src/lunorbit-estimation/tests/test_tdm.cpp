// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Tracking Data Messages read (spec 0043, "Tracking data messages"): each keyword's value, unit and tag as the standard
// has them, against numbers by hand; what it leaves to an agreement asked for; what is not read refused by its line.
// And measurements written as one, which reads back as them.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <format>
#include <limits>
#include <numbers>
#include <string>
#include <string_view>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/estimation/host/tdm.hpp"
#include "lunorbit/time_frames/host/oem.hpp"

namespace lunorbit_unity_id
{

using namespace lunorbit;
using namespace lunorbit::estimation;

namespace
{

constexpr double light = 299792.458; // km/s

// A message of one segment: the metadata's lines after the participants', the data's lines.
std::string message( std::string_view metadata, std::string_view data )
{
    return std::format(
        "CCSDS_TDM_VERS = 2.0\n"
        "COMMENT made for a test\n"
        "CREATION_DATE = 2026-069T20:15\n"
        "ORIGINATOR = TEST\n\n"
        "META_START\n"
        "TIME_SYSTEM = UTC\n"
        "PARTICIPANT_1 = NORTH\n"
        "PARTICIPANT_2 = SAT\n"
        "PARTICIPANT_3 = SOUTH\n"
        "MODE = SEQUENTIAL\n"
        "{}META_STOP\n"
        "DATA_START\n"
        "{}DATA_STOP\n",
        metadata, data );
}

TdmSettings all_sigmas()
{
    return { .sigma = { 5e-3, 6e-3, 1e-6, 1e-4, 2e-4 }, .two_way = TdmTwoWay::Half };
}

Tdb utc( std::string_view tag )
{
    return time_frames::oem_epoch( time_frames::parse_time_tag( tag ).value(), "UTC" ).value();
}

// The seconds a measurement was received after a tag.
double after( const TrackingMeasurement& m, std::string_view tag )
{
    return ( m.epoch - utc( tag ) ).to_seconds();
}

std::string refused( const std::string& text, const TdmSettings& s = all_sigmas() )
{
    const auto t = parse_tdm( text, s );
    return t ? std::string{ "read" } : t.error().message;
}

bool says( const std::string& message, std::string_view part )
{
    return message.contains( part );
}

} // namespace

TEST_CASE( "tdm: a pass of ranges, integrated Doppler and angles", "[estimation][tracking][tdm]" )
{
    const auto t = parse_tdm(
                       message(
                           "PATH = 1,2,1\nINTEGRATION_INTERVAL = 10.0\nINTEGRATION_REF = MIDDLE\nRANGE_UNITS = km\n"
                           "RANGE_MODULUS = 0.0\nANGLE_TYPE = AZEL\n",
                           "RANGE = 2026-03-10T04:00:00.500 1234.5\n"
                           "DOPPLER_INTEGRATED = 2026-069T04:00:00.500Z -6.25\n"
                           "ANGLE_1 = 2026-03-10T04:00:00.500 -90.0\n"
                           "ANGLE_2 = 2026-03-10T04:00:00.500 30.0\n"
                           "CARRIER_POWER = 2026-03-10T04:00:00.500 -120\n" ),
                       all_sigmas() )
                       .value();
    CHECK( t.spacecraft == "SAT" );
    CHECK( t.stations == std::vector< std::string >{ "NORTH" } );
    CHECK( t.passed_over == std::map< std::string, std::size_t >{ { "CARRIER_POWER", 1 } } );
    REQUIRE( t.measurements.size() == 4 );
    const auto& range = t.measurements[0];
    CHECK( range.kind == TrackingKind::Range );
    CHECK( range.value == 1234.5 );
    CHECK( range.sigma == 5e-3 );
    CHECK( after( range, "2026-03-10T04:00:00.5" ) == 0.0 );
    CHECK_FALSE( range.uplink.has_value() );
    const auto& rate = t.measurements[1];
    CHECK( rate.kind == TrackingKind::RangeRate );
    CHECK( rate.value == -6.25 );
    CHECK( rate.count == 10.0 );
    CHECK( after( rate, "2026-03-10T04:00:00.5" ) == 5.0 ); // the count's end
    CHECK( t.measurements[2].kind == TrackingKind::Azimuth );
    CHECK( std::fabs( t.measurements[2].value + 0.5 * std::numbers::pi ) < 1e-15 );
    CHECK( t.measurements[3].kind == TrackingKind::Elevation );
    CHECK( std::fabs( t.measurements[3].value - std::numbers::pi / 6.0 ) < 1e-15 );
}

TEST_CASE( "tdm: the whole way, seconds, delays, corrections and tags of the sending", "[estimation][tracking][tdm]" )
{
    TdmSettings s = all_sigmas();
    s.two_way = TdmTwoWay::Whole;
    s.delays = TdmDelays::Included;
    s.stations = { { "NORTH", "kiruna" } };
    // 8 ms up and down, 0.1 ms of it the station's two delays and the transponder's halves; tagged at the sending.
    const std::string text = message(
        "PATH = 1,2,1\nRANGE_UNITS = s\nTIMETAG_REF = TRANSMIT\nTRANSMIT_DELAY_1 = 2e-5\nRECEIVE_DELAY_1 = 3e-5\n"
        "TRANSMIT_DELAY_2 = 2.5e-5\nRECEIVE_DELAY_2 = 2.5e-5\nCORRECTION_RANGE = 1e-6\nCORRECTIONS_APPLIED = NO\n",
        "RANGE = 2026-03-10T04:00:00 0.008\n" );
    const auto t = parse_tdm( text, s ).value();
    CHECK( t.stations == std::vector< std::string >{ "kiruna" } );
    const auto& m = t.measurements.at( 0 );
    CHECK( std::fabs( m.value - 0.5 * light * ( 0.008001 - 1e-4 ) ) < 1e-9 );
    CHECK( std::fabs( after( m, "2026-03-10T04:00:00" ) - ( 0.008001 - 3e-5 ) ) < 1e-12 );
    // Removed by the station: neither taken off.
    s.delays = TdmDelays::Removed;
    CHECK( std::fabs( parse_tdm( text, s ).value().measurements[0].value - 0.5 * light * 0.008001 ) < 1e-9 );
    CHECK( says( refused( text, all_sigmas() ), "say delays 'included'" ) );
    // A three-way signal received elsewhere, and a one-way one: no question of halves there.
    TdmSettings unsaid = all_sigmas();
    unsaid.two_way = TdmTwoWay::Unsaid;
    const auto one = parse_tdm( message( "PATH = 2,3\n", "RANGE = 2026-03-10T04:00:00 900.0\n" ), unsaid ).value();
    CHECK( one.measurements.at( 0 ).kind == TrackingKind::RangeOneWay );
    CHECK( one.measurements[0].value == 900.0 );
    const auto three =
        parse_tdm( message( "PATH = 1,2,3\n", "RANGE = 2026-03-10T04:00:00 900.0\n" ), all_sigmas() ).value();
    CHECK( three.stations == std::vector< std::string >{ "SOUTH", "NORTH" } );
    CHECK( three.measurements.at( 0 ).station == 0 );
    CHECK( three.measurements[0].uplink == 1 );
}

TEST_CASE( "tdm: a range rate from the received frequency", "[estimation][tracking][tdm]" )
{
    // 240 / 221 on 2.1 GHz received from a spacecraft that recedes at 5 km/s; the uplink in a segment of its own.
    constexpr double up = 2.1e9;
    constexpr double nominal = up * 240.0 / 221.0;
    const double shift = -2.0 * 5.0 / light * nominal;
    const std::string uplink = message( "PATH = 1,2,1\n", "TRANSMIT_FREQ_1 = 2026-03-10T03:59:00 2100000000.0\n" );
    const std::string downlink = message(
        std::format(
            "PATH = 1,2,1\nTURNAROUND_NUMERATOR = 240\nTURNAROUND_DENOMINATOR = 221\nFREQ_OFFSET = {:.9f}\n"
            "INTEGRATION_INTERVAL = 1.0\nINTEGRATION_REF = START\n",
            nominal ),
        std::format( "RECEIVE_FREQ_1 = 2026-03-10T04:00:00 {:.9f}\n", shift ) );
    const std::string both = uplink + downlink.substr( downlink.find( "META_START" ) );
    TdmSettings s = all_sigmas();
    s.two_way = TdmTwoWay::Unsaid; // a frequency says it itself
    const auto t = parse_tdm( both, s ).value();
    const auto& m = t.measurements.at( 0 );
    CHECK( m.kind == TrackingKind::RangeRate );
    CHECK( std::fabs( m.value - 5.0 ) < 1e-11 );
    CHECK( m.count == 1.0 );
    CHECK( after( m, "2026-03-10T04:00:00" ) == 1.0 );
    CHECK( t.passed_over.at( "TRANSMIT_FREQ" ) == 1 );
    CHECK( says( refused( downlink, s ), "without the uplink's" ) );
    // The frequency changed between: no one rate.
    std::string changed = both;
    const std::string first = "TRANSMIT_FREQ_1 = 2026-03-10T03:59:00 2100000000.0\n";
    changed.insert( changed.find( first ) + first.size(), "TRANSMIT_FREQ_1 = 2026-03-10T04:00:00.5 2100000001.0\n" );
    CHECK( says( refused( changed, s ), "changes within the count" ) );
    // Another ratio: no spacecraft's rate.
    std::string wrong = both;
    wrong.replace( wrong.find( "= 240" ), 5, "= 880" );
    CHECK( says( refused( wrong, s ), "turnaround ratio" ) );
}

TEST_CASE( "tdm: what the message does not say is asked, what is not read is named", "[estimation][tracking][tdm]" )
{
    const std::string range = "RANGE = 2026-03-10T04:00:00 1234.5\n";
    TdmSettings s = all_sigmas();
    s.two_way = TdmTwoWay::Unsaid;
    CHECK( says( refused( message( "PATH = 1,2,1\n", range ), s ), "line 15: a two-way RANGE" ) );
    s = all_sigmas();
    s.sigma[0] = 0.0;
    CHECK( says( refused( message( "PATH = 1,2,1\n", range ), s ), "give sigma['range']" ) );
    s.skip = { "RANGE" };
    CHECK( says( refused( message( "PATH = 1,2,1\n", range ), s ), "no measurement of an orbit in the message" ) );
    CHECK( says( refused( message( "", range ) ), "no PATH" ) );
    CHECK( says( refused( message( "PATH = 1,2,3,2,1\n", range ) ), "relayed" ) );
    CHECK( says( refused( message( "PATH = 1,4,1\n", range ) ), "no PARTICIPANT_4" ) );
    CHECK( says( refused( message( "PATH = 1,2,1\nRANGE_UNITS = RU\n", range ) ), "RANGE_UNITS = RU" ) );
    CHECK( says( refused( message( "PATH = 1,2,1\nRANGE_MODULUS = 150\n", range ) ), "ambiguous" ) );
    CHECK( says( refused( message( "PATH = 1,2,1\nRANGE_MODULES = 150\n", range ) ), "did you mean 'RANGE_MODULUS'" ) );
    CHECK( says( refused( message( "PATH = 1,2,1\nCORRECTION_RANGE = 1\n", range ) ), "CORRECTIONS_APPLIED" ) );
    CHECK( says(
        refused( message( "PATH = 1,2,1\nANGLE_TYPE = XSYE\n", "ANGLE_1 = 2026-03-10T04:00:00 3\n" ) ), "XSYE" ) );
    CHECK( says(
        refused( message( "PATH = 1,2,1\n", "DOPPLER_INTEGRATED = 2026-03-10T04:00:00 3\n" ) ),
        "INTEGRATION_INTERVAL" ) );
    CHECK( says( refused( message( "PATH = 2,1\n", "RECEIVE_FREQ_1 = 2026-03-10T04:00:00 3\n" ) ), "oscillator" ) );
    CHECK( says( refused( message( "PATH = 1,2,1\n", "DOPPLER_COUNT = 2026-03-10T04:00:00 3\n" ) ), "`skip`" ) );
    CHECK( says( refused( message( "PATH = 1,2,1\n", "RANGE = 2026-03-10T04:00:00\n" ) ), "an epoch and a number" ) );
    CHECK( says( refused( "CCSDS_OEM_VERS = 2.0\n" ), "line 1" ) );
    CHECK( says( refused( "" ), "no segment" ) );
    CHECK( says( refused( "<?xml version=\"1.0\"?>\n" ), "XML" ) );
    // Two spacecraft in one message: which?
    std::string other = message( "PATH = 1,2,1\n", range );
    other.replace( other.find( "= SAT" ), 5, "= TWO" );
    const std::string two = message( "PATH = 1,2,1\n", range ) + other.substr( other.find( "META_START" ) );
    CHECK( says( refused( two ), "tracks SAT, TWO" ) );
    s = all_sigmas();
    s.spacecraft = "TWO";
    CHECK( parse_tdm( two, s ).value().measurements.size() == 1 );
    s.spacecraft = "ONE";
    CHECK( says( refused( two, s ), "no spacecraft 'ONE'" ) );
}

TEST_CASE( "tdm: a keyword's number and a word's spelling are the standard's", "[estimation][tracking][tdm]" )
{
    // Each of these read as the default would be a wrong range or a delay left in.
    const std::string range = "RANGE = 2026-03-10T04:00:00 1234.5\n";
    const auto with = [&]( std::string_view line )
    { return refused( message( std::format( "PATH = 1,2,1\n{}\n", line ), range ) ); };
    CHECK( with( "TIMETAG_REF = RECEIVE" ) == "read" );
    CHECK( says( with( "TIMETAG_REF = TRANSMITTED" ), "one of TRANSMIT, RECEIVE" ) );
    CHECK( says( with( "INTEGRATION_REF = BEGIN" ), "one of START, MIDDLE, END" ) );
    CHECK( says( with( "TRANSMIT_DELAY = 0.000077" ), "TRANSMIT_DELAY stands with its participant's number" ) );
    CHECK( says( with( "PARTICIPANT = X" ), "PARTICIPANT_1" ) );
    CHECK( says( with( "RANGE_UNITS_1 = s" ), "RANGE_UNITS_1 stands without a number" ) );
    CHECK( says( with( "RANGE_MODULUS_1 = 100" ), "without a number" ) );
    CHECK( says( with( "CORRECTION_RANGE_1 = 0.5" ), "without a number" ) );
    CHECK( says( with( "CORRECTION_ANGLE = 0.5" ), "not the standard's" ) );
    CHECK( says( with( "TRANSMIT_DELAY_1 = -0.5" ), "not negative" ) );
    const auto data = [&]( std::string_view line )
    { return refused( message( "PATH = 1,2,1\n", std::format( "{}\n", line ) ) ); };
    CHECK( says( data( "RANGE_3 = 2026-03-10T04:00:00 1" ), "without a number: RANGE" ) );
    CHECK( says( data( "TRANSMIT_FREQ = 2026-03-10T04:00:00 1" ), "TRANSMIT_FREQ_1" ) );
    CHECK( says( data( "RANGE = 2026-03-10T04:00:00 1e300" ), "taken up to 1e+07 km" ) );
    CHECK( says(
        refused( message(
            "PATH = 1,2,1\nINTEGRATION_INTERVAL = 9.2e18\nINTEGRATION_REF = START\n",
            "DOPPLER_INTEGRATED = 2026-03-10T04:00:00 3\n" ) ),
        "a day at most" ) );
    TdmSettings s = all_sigmas();
    s.skip = { "DOPPLER" };
    CHECK( says( refused( message( "PATH = 1,2,1\n", range ), s ), "skip names 'DOPPLER'" ) );
}

TEST_CASE( "tdm: a segment its sender calls degraded is asked about", "[estimation][tracking][tdm]" )
{
    const std::string good = message( "PATH = 1,2,1\n", "RANGE = 2026-03-10T04:00:00 1234.5\n" );
    const std::string bad =
        message( "PATH = 1,2,1\nDATA_QUALITY = DEGRADED\n", "RANGE = 2026-03-10T05:00:00 1500.0\n" );
    const std::string both = good + bad.substr( bad.find( "META_START" ) );
    CHECK( says( refused( both ), "DATA_QUALITY = DEGRADED" ) );
    TdmSettings s = all_sigmas();
    s.skip = { "DEGRADED" };
    const auto t = parse_tdm( both, s ).value();
    REQUIRE( t.measurements.size() == 1 );
    CHECK( t.measurements[0].value == 1234.5 );
}

TEST_CASE( "tdm: the uplink of a received frequency is its segment's own first", "[estimation][tracking][tdm]" )
{
    // A spacecraft that recedes at 5 km/s, on uplinks of a kilohertz apart at once, each segment with its own.
    const auto received = [&]( double up ) { return up * 240.0 / 221.0 * ( 1.0 - 2.0 * 5.0 / light ); };
    const std::string ratio = "TURNAROUND_NUMERATOR = 240\nTURNAROUND_DENOMINATOR = 221\n";
    const auto segment = [&]( double up, std::string_view sent, std::string_view at )
    {
        return message(
            "PATH = 1,2,1\n" + ratio, std::format(
                                          "TRANSMIT_FREQ_1 = 2026-03-10T{} {:.1f}\nRECEIVE_FREQ_1 = 2026-03-10T{} "
                                          "{:.9f}\n",
                                          sent, up, at, received( up ) ) );
    };
    const std::string first = segment( 2.1e9, "03:59:00", "04:00:00" );
    const std::string second = segment( 2.100001e9, "03:59:30", "04:00:00" );
    const auto t = parse_tdm( first + second.substr( second.find( "META_START" ) ), all_sigmas() ).value();
    REQUIRE( t.measurements.size() == 2 );
    CHECK( std::fabs( t.measurements[0].value - 5.0 ) < 1e-9 );
    CHECK( std::fabs( t.measurements[1].value - 5.0 ) < 1e-9 );
    // An uplink that begins after the reception is not its own.
    CHECK( says( refused( segment( 2.1e9, "16:00:00", "04:00:00" ) ), "of a later epoch" ) );
    // Two frequencies at one epoch: neither.
    std::string two = first;
    two.insert( two.find( "RECEIVE_FREQ_1" ), "TRANSMIT_FREQ_1 = 2026-03-10T03:59:00 2100001000.0\n" );
    CHECK( says( refused( two ), "two frequencies at one epoch" ) );
    // Two downlinks in one segment, whose PATH is of one of them.
    std::string links = first;
    links.insert( links.find( "DATA_STOP" ), "RECEIVE_FREQ_3 = 2026-03-10T04:00:01 2280542986.4\n" );
    CHECK( says( refused( links ), "RECEIVE_FREQ_3 beside RECEIVE_FREQ_1" ) );
    std::string half = first;
    half.erase( half.find( "TURNAROUND_DENOMINATOR" ), std::string_view{ "TURNAROUND_DENOMINATOR = 221\n" }.size() );
    CHECK( says( refused( half ), "stand together" ) );
    // An uplink alone, on its way from the station to the spacecraft.
    const std::string alone = message( "PATH = 1,2\n", "TRANSMIT_FREQ_1 = 2026-03-10T03:59:00 2100000000.0\n" );
    const std::string down = message(
        "PATH = 1,2,1\n" + ratio, std::format( "RECEIVE_FREQ_1 = 2026-03-10T04:00:00 {:.9f}\n", received( 2.1e9 ) ) );
    const auto apart = parse_tdm( alone + down.substr( down.find( "META_START" ) ), all_sigmas() ).value();
    REQUIRE( apart.measurements.size() == 1 );
    CHECK( std::fabs( apart.measurements[0].value - 5.0 ) < 1e-9 );
}

TEST_CASE( "tdm: a message written reads back as its measurements", "[estimation][tracking][tdm]" )
{
    const Tdb t0 = utc( "2026-03-10T23:59:30" ) + time_frames::Duration::nearest( 0.123456789 ).value();
    const auto at = [&]( double s ) { return t0 + time_frames::Duration::nearest( s ).value(); };
    const std::vector< std::string > stations{ "NORTH", "SOUTH" };
    const std::vector< TrackingMeasurement > sent{
        { .epoch = at( 0.0 ), .station = 0, .kind = TrackingKind::Range, .value = 1234.5678901234, .sigma = 5e-3 },
        { .epoch = at( 0.0 ),
          .station = 0,
          .kind = TrackingKind::RangeRate,
          .value = -6.123456789,
          .sigma = 1e-6,
          .count = 10.0 },
        { .epoch = at( 1.0 ), .station = 0, .kind = TrackingKind::RangeRate, .value = 1e-7, .sigma = 1e-6 },
        { .epoch = at( 1.0 ), .station = 0, .kind = TrackingKind::Azimuth, .value = 6.2, .sigma = 1e-4 },
        { .epoch = at( 1.0 ), .station = 0, .kind = TrackingKind::Elevation, .value = -0.01, .sigma = 2e-4 },
        { .epoch = at( 2.0 ), .station = 1, .kind = TrackingKind::RangeOneWay, .value = 2000.25, .sigma = 6e-3 },
        { .epoch = at( 60.0 ),
          .station = 1,
          .kind = TrackingKind::Range,
          .value = 2000.125,
          .sigma = 5e-3,
          .uplink = std::size_t{ 0 } },
        // received by the one that sent it, said so
        { .epoch = at( 61.0 ),
          .station = 1,
          .kind = TrackingKind::Range,
          .value = 2001.0,
          .sigma = 5e-3,
          .uplink = std::size_t{ 1 } }
    };
    for ( const TdmTwoWay two_way : { TdmTwoWay::Whole, TdmTwoWay::Half } )
    {
        const TdmHeader header{ .spacecraft = "2026-010A",
                                .originator = "TEST",
                                .creation_date = time_frames::parse_time_tag( "2026-03-11T08:00:00" ).value(),
                                .two_way = two_way };
        const auto text = format_tdm( stations, sent, header );
        REQUIRE( text );
        INFO( *text );
        CHECK( text->contains( "PATH                 = 3,2,1" ) ); // up from the north, down to the south
        CHECK( text->contains(
            std::format(
                "RANGE                = 2026-03-10T23:59:30.123456789 {}",
                ( two_way == TdmTwoWay::Whole ? 2.0 : 1.0 ) * 1234.5678901234 ) ) );
        TdmSettings s = all_sigmas();
        s.two_way = two_way;
        const auto back = parse_tdm( *text, s );
        REQUIRE( back );
        CHECK( back->spacecraft == "2026-010A" );
        REQUIRE( back->measurements.size() == sent.size() );
        for ( const TrackingMeasurement& m : sent )
        {
            const auto found = std::ranges::find_if(
                back->measurements,
                [&]( const TrackingMeasurement& b )
                {
                    return b.kind == m.kind && back->stations[b.station] == stations[m.station] && b.count == m.count &&
                           std::abs( ( b.epoch - m.epoch ).to_seconds() ) < 1e-9;
                } );
            REQUIRE( found != back->measurements.end() );
            CHECK( std::abs( found->value - m.value ) <= 1e-15 * std::abs( m.value ) );
            CHECK( found->sigma == m.sigma );
            const bool other = m.uplink && *m.uplink != m.station;
            CHECK( found->uplink.has_value() == other );
            CHECK( ( !other || back->stations[found->uplink.value_or( 0 )] == "NORTH" ) );
        }
    }
}

TEST_CASE( "tdm: a message written of far ranges, and beside a leap second", "[estimation][tracking][tdm]" )
{
    const TdmHeader header{ .spacecraft = "FAR", .originator = "TEST", .two_way = TdmTwoWay::Whole };
    TdmSettings s = all_sigmas();
    s.two_way = TdmTwoWay::Whole;
    for ( const TrackingKind kind : { TrackingKind::Range, TrackingKind::RangeOneWay } )
    {
        const TrackingMeasurement far{ .epoch = utc( "2026-03-10T10:00:00" ), .kind = kind, .value = 9.5e6 };
        const auto back = parse_tdm( format_tdm( { "NORTH" }, std::vector{ far }, header ).value(), s );
        REQUIRE( back );
        CHECK( back->measurements.front().value == far.value );
    }
    // The last second of 2016 is 23:59:60: what is rounded up into it, and out of it.
    const auto at = []( std::string_view second, int digits )
    {
        const TdmHeader h{
            .spacecraft = "FAR", .originator = "TEST", .two_way = TdmTwoWay::Whole, .epoch_digits = digits
        };
        const TrackingMeasurement m{ .epoch = utc( std::format( "2016-12-31T23:59:{}", second ) ), .value = 1000.0 };
        const std::string text = format_tdm( { "NORTH" }, std::vector{ m }, h ).value();
        const std::size_t from = text.find( "RANGE                = " ) + 23;
        return text.substr( from, text.find( ' ', from ) - from );
    };
    CHECK( at( "59.51", 0 ) == "2016-12-31T23:59:60" );
    CHECK( at( "59.9999999996", 9 ) == "2016-12-31T23:59:60.000000000" );
    CHECK( at( "60.26", 1 ) == "2016-12-31T23:59:60.3" );
    CHECK( at( "60.75", 0 ) == "2017-01-01T00:00:00" );
    CHECK( at( "58.49", 0 ) == "2016-12-31T23:59:58" );
}

TEST_CASE( "tdm: what no message can say is refused", "[estimation][tracking][tdm]" )
{
    const TdmHeader header{ .spacecraft = "SAT", .originator = "TEST", .two_way = TdmTwoWay::Whole };
    const TrackingMeasurement range{ .epoch = utc( "2026-03-10T10:00:00" ), .value = 1000.0 };
    const auto why = [&]( const std::vector< std::string >& stations, TrackingMeasurement m, const TdmHeader& h )
    {
        const auto text = format_tdm( stations, std::vector{ m }, h );
        return text ? std::string{ "written" } : text.error().message;
    };
    CHECK( why( { "NORTH" }, range, header ) == "written" );
    TdmHeader h = header;
    h.two_way = TdmTwoWay::Unsaid;
    CHECK( says( why( { "NORTH" }, range, h ), "'whole'" ) );
    TrackingMeasurement m = range;
    m.kind = TrackingKind::Elevation;
    CHECK( why( { "NORTH" }, m, h ) == "written" ); // no two-way value
    m.kind = TrackingKind::LaserRange;
    CHECK( says( why( { "NORTH" }, m, header ), "laser_range" ) );
    m = range;
    m.value = std::numeric_limits< double >::quiet_NaN();
    CHECK( says( why( { "NORTH" }, m, header ), "no number" ) );
    m = range;
    m.station = 1;
    CHECK( says( why( { "NORTH" }, m, header ), "not there" ) );
    CHECK( says( why( { "SAT" }, range, header ), "station's name" ) );
    CHECK( says( why( { "a\nb" }, range, header ), "station's name" ) );
    h = header;
    h.spacecraft = "";
    CHECK( says( why( { "NORTH" }, range, h ), "spacecraft" ) );
    h = header;
    h.epoch_digits = 12;
    CHECK( says( why( { "NORTH" }, range, h ), "epoch_digits" ) );
    CHECK( says( format_tdm( { "NORTH" }, {}, header ).error().message, "no measurement" ) );
    CHECK_FALSE( write_tdm( "/nowhere/at/all.tdm", { "NORTH" }, std::vector{ range }, header ) );
}

} // namespace lunorbit_unity_id
