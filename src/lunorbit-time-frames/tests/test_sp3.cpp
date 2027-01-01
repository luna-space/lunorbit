// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// SP3-c and SP3-d files (spec 0015 test 1): positions, velocities, a missing record, the time systems GPS and UTC,
// the layout of SP3-d precise orbits, and the errors of malformed files.
#include <cstddef>
#include <format>
#include <string>
#include <string_view>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/epoch_text.hpp"
#include "lunorbit/time_frames/host/sp3.hpp"

namespace lunorbit_unity_id
{

namespace
{

namespace tf = lunorbit::time_frames;
using lunorbit::Vec3d;
using Gps = tf::Epoch< tf::TimeScale::GPS >;

Gps gps( std::string_view text )
{
    return tf::parse_epoch< tf::TimeScale::GPS >( text ).value();
}

// A P or V line in the columns of the format: the ID in columns 2-4, the components in 5-18, 19-32, 33-46, the clock
// in 47-60.
std::string record( char kind, std::string_view id, const Vec3d& x, double clock = 999999.999999 )
{
    return std::format( "{}{:3}{:14.6f}{:14.6f}{:14.6f}{:14.6f}\n", kind, id, x[0], x[1], x[2], clock );
}

Vec3d r47_0()
{
    return { 6778.123456, -12.5, 0.000001 };
}

Vec3d v47_0() // dm/s
{
    return { -1234.567891, 47661.234567, 60090.000001 };
}

Vec3d r47_1()
{
    return { 6777.987654, 35.2, 60.1 };
}

Vec3d r48_0()
{
    return { -1000.0, 6800.25, 1.75 };
}

// Three epochs (the third at a fractional second); L48 has no position at the second.
std::string file( char flag, std::string_view system )
{
    std::string s = std::format(
        "#c{}2026  1  2  0  0  0.00000000       3 ORBIT IGS14 FIT  ESA \n"
        "## 2400 432000.00000000     1.00000000 61042 0.0000000000000\n"
        "+    2   L47L48\n"
        "++         0  0\n"
        "%c L  cc {} ccc cccc cccc cccc cccc ccccc ccccc ccccc ccccc\n"
        "%c cc cc ccc ccc cccc cccc cccc cccc ccccc ccccc ccccc ccccc\n"
        "%f  0.0000000  0.000000000  0.00000000000  0.000000000000000\n"
        "%i    0    0    0    0      0      0      0      0         0\n"
        "/* a comment\n",
        flag, system );
    const bool v = flag == 'V';
    s += "*  2026  1  2  0  0  0.00000000\n";
    s += record( 'P', "L47", r47_0() );
    if ( v )
    {
        s += record( 'V', "L47", v47_0() );
    }
    s += record( 'P', "L48", r48_0() );
    s += "*  2026  1  2  0  0  1.00000000\n";
    s += record( 'P', "L47", r47_1() );
    s += record( 'P', "L48", Vec3d::Zero() ); // bad or absent
    if ( v )
    {
        s += record( 'V', "L48", v47_0() ); // of the absent position: ignored
    }
    s += "*  2026  1  2  0  0  2.50000000\n";
    s += record( 'P', "L47", r47_1() );
    s += record( 'P', "L48", r48_0() );
    s += "EOF\n";
    return s;
}

} // namespace

TEST_CASE( "SP3-c: positions, velocities, missing records, time systems (spec 0015 test 1)", "[sp3]" )
{
    const auto f = tf::parse_sp3( file( 'V', "GPS" ), "orbit.sp3" );
    INFO( ( f ? "" : f.error().message ) );
    REQUIRE( f );
    CHECK( f->velocities );
    CHECK( f->time_system == "GPS" );
    CHECK( f->frame == "IGS14" );
    CHECK( f->orbit_type == "FIT" );
    CHECK( f->agency == "ESA" );
    REQUIRE( f->satellites.size() == 2 );
    const tf::Sp3Satellite* l47 = f->satellite( "L47" );
    const tf::Sp3Satellite* l48 = f->satellite( "L48" );
    REQUIRE( l47 != nullptr );
    REQUIRE( l48 != nullptr );
    CHECK( f->satellite( "L49" ) == nullptr );
    REQUIRE( l47->records.size() == 3 );
    REQUIRE( l48->records.size() == 2 ); // the absent position is left out
    CHECK( l47->records[0].t == gps( "2026-01-02T00:00:00 GPS" ) );
    CHECK( l47->records[2].t == gps( "2026-01-02T00:00:02.5 GPS" ) );
    CHECK( l48->records[1].t == gps( "2026-01-02T00:00:02.5 GPS" ) );
    CHECK( l47->records[0].r == r47_0() );
    CHECK( l47->records[1].r == r47_1() );
    CHECK( l48->records[0].r == r48_0() );
    REQUIRE( l47->records[0].v );
    CHECK( l47->records[0].v.value_or( Vec3d::Zero() ) == v47_0() * 1e-4 ); // dm/s -> km/s
    CHECK( !l47->records[1].v );
    CHECK( !l48->records[0].v );

    // UTC epochs become GPS epochs: GPS - UTC = 18 s in 2026.
    const auto utc = tf::parse_sp3( file( 'V', "UTC" ), "utc.sp3" );
    REQUIRE( utc );
    CHECK( utc->time_system == "UTC" );
    CHECK( utc->satellites[0].records[0].t == gps( "2026-01-02T00:00:18 GPS" ) );
    // Positions only.
    const auto p = tf::parse_sp3( file( 'P', "GPS" ), "p.sp3" );
    REQUIRE( p );
    CHECK( !p->velocities );
    CHECK( !p->satellites[0].records[0].v );
}

TEST_CASE( "SP3-d: a precise orbit's layout (spec 0015 test 1)", "[sp3]" )
{
    // As in the SP3-d files of Swarm's precise orbits: zero-padded epoch fields, a negative value against the ID,
    // trailing blanks, comment lines of 60 and more characters. Synthetic values.
    const std::string text = "#dV2026 10  1  0  0  0.00000000    8640 U+u   IGc20 FIT TUD \n"
                             "## 2438 345600.00000000    10.00000000 61314 0.0000000000000\n"
                             "+    1   L47  0  0  0  0  0  0  0  0  0  0  0  0  0  0  0  0\n"
                             "++         0  0  0  0  0  0  0  0  0  0  0  0  0  0  0  0  0\n"
                             "%c M  cc GPS ccc cccc cccc cccc cccc ccccc ccccc ccccc ccccc\n"
                             "%c cc cc ccc ccc cccc cccc cccc cccc ccccc ccccc ccccc ccccc\n"
                             "%f  0.0000000  0.000000000  0.00000000000  0.000000000000000\n"
                             "%f  0.0000000  0.000000000  0.00000000000  0.000000000000000\n"
                             "%i    0    0    0    0      0      0      0      0         0\n"
                             "%i    0    0    0    0      0      0      0      0         0\n"
                             "/* Created by: a reduced-dynamic orbit determination program, with a long comment line\n"
                             "/*                                                          \n"
                             "*  2026 10 01 00 00 00.00000000                             \n"
                             "PL47  1900.1234567   500.7654321  6500.0000001 999999.999999\n"
                             "VL47-72000.1234567 -9600.7654321 22000.0000001 999999.999999\n"
                             "*  2026 10 01 00 00 10.00000000                             \n"
                             "PL47 -1900.1234567  -500.7654321 -6500.0000001 999999.999999\n"
                             "VL47 72000.1234567  9600.7654321-22000.0000001 999999.999999\n"
                             "EOF\n";
    const auto f = tf::parse_sp3( text, "d.sp3" );
    INFO( ( f ? "" : f.error().message ) );
    REQUIRE( f );
    CHECK( f->version == 'd' );
    CHECK( f->frame == "IGc20" );
    CHECK( f->agency == "TUD" );
    CHECK( f->time_system == "GPS" );
    REQUIRE( f->satellites.size() == 1 );
    const auto& records = f->satellites[0].records;
    REQUIRE( records.size() == 2 );
    CHECK( records[1].t == gps( "2026-10-01T00:00:10 GPS" ) );
    CHECK( records[0].r == Vec3d{ 1900.1234567, 500.7654321, 6500.0000001 } );
    CHECK( records[0].v.value_or( Vec3d::Zero() ) == Vec3d{ -72000.1234567, -9600.7654321, 22000.0000001 } * 1e-4 );
    CHECK( records[1].v.value_or( Vec3d::Zero() ) == Vec3d{ 72000.1234567, 9600.7654321, -22000.0000001 } * 1e-4 );
    CHECK( tf::parse_sp3( file( 'V', "GPS" ), "c.sp3" )->version == 'c' );
}

TEST_CASE( "SP3-c: second 60 (spec 0015 test 1)", "[sp3]" )
{
    // The first epoch line rewritten; the epoch of L47's first record.
    const auto first = []( std::string_view epoch_line, std::string_view system )
    {
        std::string s = file( 'V', system );
        const std::string_view from = "*  2026  1  2  0  0  0.00000000";
        s.replace( s.find( from ), from.size(), epoch_line );
        const auto f = tf::parse_sp3( s, "s.sp3" );
        INFO( ( f ? "" : f.error().message ) );
        REQUIRE( f );
        return f->satellites[0].records[0].t;
    };
    // GPS: a minute's start written as second 60 of the minute before (GMV's navigation files).
    CHECK( first( "*  2026  1  1 23 59 60.00000000", "GPS" ) == gps( "2026-01-02T00:00:00 GPS" ) );
    CHECK( first( "*  2026  1  1 23 59 60.50000000", "GPS" ) == gps( "2026-01-02T00:00:00.5 GPS" ) );
    // UTC: the leap second at the end of 2016 (TAI - UTC from 36 to 37 s; GPS = TAI - 19 s), and second 60 of a
    // minute without one.
    CHECK( first( "*  2016 12 31 23 59 59.00000000", "UTC" ) == gps( "2017-01-01T00:00:16 GPS" ) );
    CHECK( first( "*  2016 12 31 23 59 60.00000000", "UTC" ) == gps( "2017-01-01T00:00:17 GPS" ) );
    CHECK( first( "*  2017  1  1  0  0  0.00000000", "UTC" ) == gps( "2017-01-01T00:00:18 GPS" ) );
    CHECK( first( "*  2026  1  1 23 59 60.00000000", "UTC" ) == first( "*  2026  1  2  0  0  0.00000000", "UTC" ) );
}

TEST_CASE( "SP3-c: errors name the line", "[sp3]" )
{
    const auto error = []( const std::string& text ) { return tf::parse_sp3( text, "bad.sp3" ).error().message; };
    const std::string good = file( 'V', "GPS" );
    const auto replace = [&]( std::string_view from, std::string_view to )
    {
        std::string s = good;
        s.replace( s.find( from ), from.size(), to );
        return s;
    };
    CHECK(
        error( replace( "#cV", "#aV" ) ) == "bad.sp3:1: not an SP3-c or SP3-d file (line 1 must start with #c or #d)" );
    CHECK( error( replace( "#cV", "#cX" ) ) == "bad.sp3:1: position/velocity flag 'X', not P or V" );
    CHECK( error( replace( "cc GPS ccc", "cc GLO ccc" ) ) == "bad.sp3:5: time system 'GLO': GPS, UTC or TAI" );
    CHECK( error( replace( "PL48", "PL49" ) ) == "bad.sp3:13: satellite 'L49' is not in the header" );
    CHECK( error( replace( "  6778.123456", "  6778.12x456" ) ) == "bad.sp3:11: P record of 'L47'" );
    CHECK( error( replace( "*  2026  1  2  0  0  1.00000000", "*  2026 13  2  0  0  1.00000000" ) )
               .starts_with( "bad.sp3:14: epoch line" ) );
    CHECK( error( replace( "*  2026  1  2  0  0  1.00000000", "*  2026  1  2  0  0 61.00000000" ) )
               .starts_with( "bad.sp3:14: epoch line" ) );
    CHECK( error( replace( "/* a comment", "?? what" ) ) == "bad.sp3:9: unknown line '?? what'" );
    CHECK(
        error( replace( "+    2   L47L48", "+    3   L47L48" ) ) ==
        "bad.sp3: the header lists no satellites, or fewer than it counts" );
    CHECK( !tf::read_sp3( "/nonexistent/file.sp3" ) );
}

} // namespace lunorbit_unity_id
