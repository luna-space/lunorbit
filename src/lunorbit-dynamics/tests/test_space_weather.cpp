// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Space weather (spec 0016 test 10): the reader of CelesTrak's SW-All.csv on a committed excerpt
// (tests/data/sw_excerpt.csv: 2026-11-01 to the last daily prediction, 2026-12-26, then two monthly rows), the inputs
// of eq. (13) against values read by hand from the excerpt, and the reader's errors.
#include <cstdint>
#include <filesystem>
#include <format>
#include <fstream>
#include <random>
#include <string>
#include <string_view>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/host/space_weather.hpp"
#include "lunorbit/dynamics/space_weather.hpp"
#include "lunorbit/time_frames/calendar.hpp"

namespace lunorbit_unity_id
{

namespace
{

namespace dyn = lunorbit::dynamics;

std::int64_t day( std::int64_t y, std::int32_t m, std::int32_t d )
{
    return lunorbit::time_frames::days_from_civil( { .year = y, .month = m, .day = d } );
}

// A file in a fresh temporary directory.
std::filesystem::path write_temp( std::string_view name, std::string_view bytes )
{
    std::random_device device;
    const std::filesystem::path dir =
        std::filesystem::temp_directory_path() /
        std::format( "lunorbit_test_{:016x}", ( std::uint64_t{ device() } << 32 ) | device() );
    std::filesystem::create_directories( dir );
    const std::filesystem::path file = dir / name;
    std::ofstream out{ file, std::ios::binary };
    out.write( bytes.data(), static_cast< std::streamsize >( bytes.size() ) );
    return file;
}

constexpr std::string_view header =
    "DATE,BSRN,ND,KP1,KP2,KP3,KP4,KP5,KP6,KP7,KP8,KP_SUM,AP1,AP2,AP3,AP4,AP5,AP6,AP7,AP8,AP_AVG,CP,C9,ISN,"
    "F10.7_OBS,F10.7_ADJ,F10.7_DATA_TYPE,F10.7_OBS_CENTER81,F10.7_OBS_LAST81,F10.7_ADJ_CENTER81,F10.7_ADJ_LAST81\n";
constexpr std::string_view row1 =
    "2026-11-09,2635,15,23,33,27,27,20,27,27,23,207,9,18,12,12,7,12,12,9,11,0.7,3,94,128.8,126.3,OBS,108.6,110.6,"
    "106.7,110.9\n";
constexpr std::string_view row2 =
    "2026-11-10,2635,16,27,30,23,23,10,27,20,20,180,12,15,9,9,4,12,7,7,9,0.5,2,105,131.5,128.9,OBS,108.5,110.7,"
    "106.6,110.9\n";

} // namespace

TEST_CASE( "Space weather: the excerpt's daily rows (spec 0016 test 10)", "[space_weather]" )
{
    const auto sw = dyn::read_space_weather( LUNORBIT_SPACE_WEATHER_EXCERPT_PATH );
    REQUIRE( sw );
    CHECK( sw->first_day == day( 2026, 11, 1 ) );
    CHECK( sw->last_day() == day( 2026, 12, 26 ) ); // the monthly rows end the table
    CHECK( sw->first_predicted == day( 2026, 11, 13 ) );
    // 2026-11-10: F10.7 131.5, its centred mean 108.5, Ap 9, ap 12 15 9 9 4 12 7 7.
    const dyn::SpaceWeatherTable t = sw->view();
    const auto* r = t.rows.data() + static_cast< std::size_t >( day( 2026, 11, 10 ) - t.first_day ) * 11;
    CHECK( r[0] == 131.5 );
    CHECK( r[1] == 108.5 );
    CHECK( r[2] == 9.0 );
    CHECK( ( r[3] == 12.0 && r[4] == 15.0 && r[5] == 9.0 && r[6] == 9.0 ) );
    CHECK( ( r[7] == 4.0 && r[8] == 12.0 && r[9] == 7.0 && r[10] == 7.0 ) );
}

TEST_CASE( "Space weather: NRLMSISE-00's inputs, eq. (13) (spec 0016 test 10)", "[space_weather]" )
{
    const auto sw = dyn::read_space_weather( LUNORBIT_SPACE_WEATHER_EXCERPT_PATH );
    REQUIRE( sw );
    const dyn::SpaceWeatherTable t = sw->view();
    SECTION( "2026-11-10 01:30, the first slot of the day" )
    {
        const auto in = dyn::space_weather_inputs( t, day( 2026, 11, 10 ), 5400.0 );
        REQUIRE( in );
        CHECK( in->day_of_year == 314 );
        CHECK( in->seconds == 5400.0 );
        CHECK( in->f107 == 128.8 );      // 2026-11-09
        CHECK( in->f107_mean == 108.5 ); // 2026-11-10
        CHECK( in->ap[0] == 9.0 );
        CHECK( in->ap[1] == 12.0 ); // 11-10 AP1
        CHECK( in->ap[2] == 9.0 );  // 11-09 AP8
        CHECK( in->ap[3] == 12.0 ); // 11-09 AP7
        CHECK( in->ap[4] == 12.0 ); // 11-09 AP6
        // 11-09 AP5 .. AP1 and 11-08 AP8 .. AP6: 7 12 12 18 9 12 27 18.
        CHECK( in->ap[5] == 115.0 / 8.0 );
        // 11-08 AP5 .. AP1 and 11-07 AP8 .. AP6: 12 18 18 18 39 22 48 15.
        CHECK( in->ap[6] == 190.0 / 8.0 );
    }
    SECTION( "2026-11-10 23:59:59, the last slot" )
    {
        const auto in = dyn::space_weather_inputs( t, day( 2026, 11, 10 ), 86399.0 );
        REQUIRE( in );
        CHECK( ( in->ap[1] == 7.0 && in->ap[2] == 7.0 && in->ap[3] == 12.0 && in->ap[4] == 4.0 ) );
        CHECK( in->ap[5] == 85.0 / 8.0 );  // 9 9 15 12 | 9 12 12 7
        CHECK( in->ap[6] == 120.0 / 8.0 ); // 12 12 18 9 | 12 27 18 12
    }
    SECTION( "2026-11-11 00:00, across the day boundary" )
    {
        const auto in = dyn::space_weather_inputs( t, day( 2026, 11, 11 ), 0.0 );
        REQUIRE( in );
        CHECK( in->day_of_year == 315 );
        CHECK( ( in->f107 == 131.5 && in->f107_mean == 108.3 && in->ap[0] == 6.0 ) );
        CHECK( ( in->ap[1] == 4.0 && in->ap[2] == 7.0 && in->ap[3] == 7.0 && in->ap[4] == 12.0 ) );
    }
    SECTION( "the table's ends: three days before the first row's, the last row" )
    {
        CHECK( dyn::space_weather_inputs( t, day( 2026, 11, 4 ), 0.0 ) );
        CHECK(
            dyn::space_weather_inputs( t, day( 2026, 11, 3 ), 86399.0 ).error() ==
            dyn::SpaceWeatherError::OutsideTable );
        CHECK( dyn::space_weather_inputs( t, day( 2026, 12, 26 ), 86399.0 ) );
        CHECK(
            dyn::space_weather_inputs( t, day( 2026, 12, 27 ), 0.0 ).error() == dyn::SpaceWeatherError::OutsideTable );
    }
    SECTION( "a cut of the table gives the same inputs" )
    {
        const auto cut = dyn::space_weather_within( *sw, day( 2026, 11, 6 ), day( 2026, 11, 20 ) );
        REQUIRE( cut );
        CHECK( cut->first_predicted == day( 2026, 11, 13 ) );
        for ( std::int64_t d = day( 2026, 11, 9 ); d <= day( 2026, 11, 20 ); ++d )
        {
            for ( int hour = 0; hour < 24; ++hour )
            {
                const double s = 3600.0 * hour;
                const auto a = dyn::space_weather_inputs( t, d, s );
                const auto b = dyn::space_weather_inputs( cut->view(), d, s );
                REQUIRE( ( a && b ) );
                CHECK( ( a->ap == b->ap && a->f107 == b->f107 && a->f107_mean == b->f107_mean ) );
            }
        }
        CHECK( !dyn::space_weather_inputs( cut->view(), day( 2026, 11, 8 ), 0.0 ) );
        CHECK( !dyn::space_weather_within( *sw, day( 2026, 10, 31 ), day( 2026, 11, 20 ) ) );
        CHECK( !dyn::space_weather_within( *sw, day( 2026, 11, 6 ), day( 2026, 12, 27 ) ) );
    }
}

TEST_CASE( "Space weather: the reader's errors (spec 0016 test 10)", "[space_weather]" )
{
    const auto message = []( std::string_view text )
    {
        const auto sw = dyn::read_space_weather( write_temp( "sw.csv", text ) );
        REQUIRE( !sw );
        return sw.error().message;
    };
    const std::string ok = std::string{ header } + std::string{ row1 } + std::string{ row2 };
    REQUIRE( dyn::read_space_weather( write_temp( "sw.csv", ok ) ) );
    CHECK( !dyn::read_space_weather( "no/such/SW-All.csv" ) );
    CHECK( message( "" ).ends_with( "empty file" ) );
    CHECK( message( "DATE,AP1\n" ).contains( "no column" ) );
    CHECK( message( std::string{ header } ).ends_with( "no daily rows" ) );
    // A row with a field missing, a bad number, a bad date, a gap, an unknown type.
    std::string s = std::string{ header } + std::string{ row1 }.substr( 0, row1.find( ",OBS" ) ) + "\n";
    CHECK( message( s ).contains( "fields, the header has" ) );
    s = std::string{ header } + std::string{ row1 };
    s.replace( s.find( ",12,7,12," ), 9, ",12,x,12," );
    CHECK( message( s ).contains( "bad AP5 'x'" ) );
    s = std::string{ header } + std::string{ row1 };
    s.replace( s.find( "2026-11-09" ), 10, "2026-13-09" );
    CHECK( message( s ).contains( "bad date" ) );
    CHECK( message( std::string{ header } + std::string{ row2 } + std::string{ row1 } )
               .contains( "does not follow the previous row's day" ) );
    s = std::string{ header } + std::string{ row1 };
    s.replace( s.find( ",OBS," ), 5, ",XYZ," );
    CHECK( message( s ).contains( "unknown F10.7_DATA_TYPE 'XYZ'" ) );
}

} // namespace lunorbit_unity_id
