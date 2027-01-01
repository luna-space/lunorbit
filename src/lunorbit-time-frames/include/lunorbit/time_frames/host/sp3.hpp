// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// SP3-c and SP3-d orbit files (spec 0015, "Data"), tier H: the header's time system, frame label, orbit type and
// agency, and per satellite the epochs, positions and velocities. ESA Swarm's on-board navigation solutions
// (SW_OPER_GPSxNAV_1B) are SP3-c files, its precise orbits (SW_OPER_SP3xCOM_2_) SP3-d. Formats: S. Hilla, "The
// Extended Standard Product 3 Orbit Format (SP3-c)", NGS, 2010-08-17, and "(SP3-d)", IGS, 2016-02-21; the columns
// below are those documents' (1-based), the code's are 0-based. What is read here has the same columns in both: SP3-d
// widens the satellite count to columns 4-6 (read as such) and allows any number of "+", "++" and comment lines.
//
//   const auto file = lunorbit::time_frames::read_sp3( "SW_OPER_GPSANAV_1B_....sp3" ).value();
//   for ( const auto& record : file.satellites[0].records ) { ... record.t, record.r [km], record.v [km/s] ... }
#include <algorithm>
#include <charconv>
#include <cstddef>
#include <expected>
#include <filesystem>
#include <format>
#include <fstream>
#include <optional>
#include <sstream>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>
#include <vector>

#include "lunorbit/host/error.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/epoch_text.hpp"
#include "lunorbit/time_frames/utc.hpp"

namespace lunorbit::time_frames
{

// One epoch of one satellite: the position [km] and, in a file with velocities, the velocity [km/s].
// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
struct Sp3Record
{
    Epoch< TimeScale::GPS > t{};
    Vec3d r{ Vec3d::Zero() };
    std::optional< Vec3d > v{};
};

struct Sp3Satellite
{
    std::string id{}; // three characters, such as "L47" or "G01"
    std::vector< Sp3Record > records{};
};

struct Sp3File
{
    char version{ 'c' };       // 'c' or 'd'
    bool velocities{ false };  // the file has V records (P/V flag of line 1)
    std::string time_system{}; // of the epochs in the file (first %c line): GPS, UTC or TAI; epochs here are GPS
    std::string frame{};       // coordinate system label (line 1), such as "ITRF" or "WGS84"
    std::string orbit_type{};
    std::string agency{};
    std::vector< Sp3Satellite > satellites{}; // in the order of the header

    // The satellite with this ID; nullptr if the file has none.
    [[nodiscard]] const Sp3Satellite* satellite( std::string_view id ) const noexcept
    {
        for ( const auto& s : satellites )
        {
            if ( s.id == id )
            {
                return &s;
            }
        }
        return nullptr;
    }
};
// NOLINTEND(readability-redundant-member-init)

namespace detail::sp3_impl
{

// Characters first .. last (0-based, inclusive) of a line, without surrounding blanks; empty past its end.
[[nodiscard]] inline std::string_view columns( std::string_view line, std::size_t first, std::size_t last ) noexcept
{
    if ( first >= line.size() )
    {
        return {};
    }
    std::string_view s = line.substr( first, last - first + 1 );
    while ( !s.empty() && s.front() == ' ' )
    {
        s.remove_prefix( 1 );
    }
    while ( !s.empty() && ( s.back() == ' ' || s.back() == '\r' ) )
    {
        s.remove_suffix( 1 );
    }
    return s;
}

[[nodiscard]] inline std::optional< double > number( std::string_view s ) noexcept
{
    double x = 0.0;
    if ( s.empty() )
    {
        return std::nullopt;
    }
    const auto r = std::from_chars( s.data(), s.data() + s.size(), x );
    if ( r.ec != std::errc{} || r.ptr != s.data() + s.size() )
    {
        return std::nullopt;
    }
    return x;
}

// Columns 5-18, 19-32, 33-46 of a P or V line.
[[nodiscard]] inline std::optional< Vec3d > vector( std::string_view line ) noexcept
{
    Vec3d out;
    for ( int i = 0; i < 3; ++i )
    {
        const auto first = 4 + 14 * static_cast< std::size_t >( i );
        const auto x = number( columns( line, first, first + 13 ) );
        if ( !x )
        {
            return std::nullopt;
        }
        out[i] = *x;
    }
    return out;
}

// An epoch line "*  YYYY MM DD hh mm ss.ssssssss" in the file's time system, as a GPS epoch. Second 60 is the minute's
// start plus 60 s: the next minute in GPS and TAI (GMV's navigation files write half of the minutes' starts so) and the
// leap second in a UTC minute that has one.
[[nodiscard]] inline std::optional< Epoch< TimeScale::GPS > > epoch( std::string_view line, std::string_view system )
{
    std::istringstream fields{ std::string{ line.substr( 1 ) } };
    int year = 0;
    int month = 0;
    int day = 0;
    int hour = 0;
    int minute = 0;
    std::string seconds;
    if ( !( fields >> year >> month >> day >> hour >> minute >> seconds ) )
    {
        return std::nullopt;
    }
    const auto dot = seconds.find( '.' );
    const std::string whole = seconds.substr( 0, dot );
    const std::string fraction = dot == std::string::npos ? std::string{} : seconds.substr( dot );
    int second = 0;
    const auto [end, ec] = std::from_chars( whole.data(), whole.data() + whole.size(), second );
    if ( whole.empty() || ec != std::errc{} || end != whole.data() + whole.size() || second < 0 || second > 60 )
    {
        return std::nullopt;
    }
    const int carry = second == 60 ? 60 : 0;
    const std::string text = std::format(
        "{:04}-{:02}-{:02}T{:02}:{:02}:{:02}{} {}", year, month, day, hour, minute, second - carry, fraction, system );
    const auto e = parse_epoch< TimeScale::GPS >( text, LeapSecondTable::iers() );
    if ( !e )
    {
        return std::nullopt;
    }
    return *e + Duration::from_seconds( carry );
}

// The state of a parse: one handler per line type (SP3-c section 2).
class Parser
{
public:
    explicit Parser( std::string_view name )
        : name_{ name }
    {
    }

    [[nodiscard]] Sp3File& file() noexcept { return out_; }
    [[nodiscard]] std::size_t satellite_count() const noexcept { return satellite_count_; }

    // The next line; false and error() after an error, done() after the EOF line.
    [[nodiscard]] bool line( std::string_view line )
    {
        ++number_;
        if ( number_ == 1 )
        {
            return first( line );
        }
        if ( line.starts_with( "EOF" ) )
        {
            done_ = true;
            return true;
        }
        if ( line.starts_with( "+ " ) )
        {
            return satellites( line );
        }
        if ( line.starts_with( "%c" ) && system_.empty() )
        {
            return time_system( line );
        }
        if ( line.starts_with( "*" ) )
        {
            return epoch_line( line );
        }
        if ( line.starts_with( "P" ) || line.starts_with( "V" ) )
        {
            return record( line );
        }
        if ( line.starts_with( "##" ) || line.starts_with( "++" ) || line.starts_with( "%" ) ||
             line.starts_with( "/*" ) || line.empty() )
        {
            return true;
        }
        return fail( std::format( "unknown line '{}'", line ) );
    }

    [[nodiscard]] bool done() const noexcept { return done_; }
    [[nodiscard]] const Error& error() const noexcept { return error_; }

private:
    bool fail( std::string_view what )
    {
        error_ = Error{ .component = "time_frames.sp3", .message = std::format( "{}:{}: {}", name_, number_, what ) };
        return false;
    }

    // Line 1: version, position/velocity flag, frame, orbit type, agency.
    bool first( std::string_view line )
    {
        if ( line.size() < 3 || line[0] != '#' || ( line[1] != 'c' && line[1] != 'd' ) )
        {
            return fail( "not an SP3-c or SP3-d file (line 1 must start with #c or #d)" );
        }
        out_.version = line[1];
        if ( line[2] != 'P' && line[2] != 'V' )
        {
            return fail( std::format( "position/velocity flag '{}', not P or V", line[2] ) );
        }
        out_.velocities = line[2] == 'V';
        out_.frame = std::string{ columns( line, 46, 50 ) };
        out_.orbit_type = std::string{ columns( line, 52, 54 ) };
        out_.agency = std::string{ columns( line, 56, 59 ) };
        return true;
    }

    // "+ " lines: the number of satellites (columns 5-6 of the first) and their IDs from column 10, 3 characters each.
    bool satellites( std::string_view line )
    {
        if ( satellite_count_ == 0 )
        {
            const auto n = number( columns( line, 3, 5 ) );
            if ( !n || *n < 1.0 )
            {
                return fail( "number of satellites (columns 5-6)" );
            }
            satellite_count_ = static_cast< std::size_t >( *n );
        }
        for ( std::size_t k = 9; k + 2 < line.size() && out_.satellites.size() < satellite_count_; k += 3 )
        {
            out_.satellites.push_back( Sp3Satellite{ .id = std::string{ line.substr( k, 3 ) }, .records = {} } );
        }
        return true;
    }

    // The first %c line: the time system in columns 10-12.
    bool time_system( std::string_view line )
    {
        out_.time_system = std::string{ columns( line, 9, 11 ) };
        system_ = out_.time_system == "ccc" ? "GPS" : out_.time_system;
        if ( system_ != "GPS" && system_ != "UTC" && system_ != "TAI" )
        {
            return fail( std::format( "time system '{}': GPS, UTC or TAI", out_.time_system ) );
        }
        return true;
    }

    bool epoch_line( std::string_view line )
    {
        if ( system_.empty() )
        {
            return fail( "epoch before the %c line with the time system" );
        }
        current_ = epoch( line, system_ );
        last_ = nullptr;
        return current_ ? true : fail( std::format( "epoch line '{}'", line ) );
    }

    // P and V lines: a position of 0 is bad or absent; a velocity belongs to the P record just before it.
    bool record( std::string_view line )
    {
        if ( !current_ )
        {
            return fail( "record before the first epoch line" );
        }
        const std::string_view id = line.substr( 1, std::min< std::size_t >( 3, line.size() - 1 ) );
        const auto found = std::ranges::find( out_.satellites, id, &Sp3Satellite::id );
        if ( found == out_.satellites.end() )
        {
            return fail( std::format( "satellite '{}' is not in the header", id ) );
        }
        const auto x = vector( line );
        if ( !x )
        {
            return fail( std::format( "{} record of '{}'", line[0], id ) );
        }
        if ( line[0] == 'V' )
        {
            if ( last_ != nullptr && last_id_ == id && !x->isZero( 0.0 ) )
            {
                last_->v = *x * 1e-4; // dm/s -> km/s
            }
            return true;
        }
        last_ = nullptr;
        if ( !x->isZero( 0.0 ) )
        {
            found->records.push_back( Sp3Record{ .t = *current_, .r = *x, .v = std::nullopt } );
            last_ = &found->records.back();
            last_id_ = found->id;
        }
        return true;
    }

    std::string_view name_;
    Sp3File out_;
    Error error_;
    std::size_t number_{ 0 };
    std::string system_;
    std::optional< Epoch< TimeScale::GPS > > current_;
    std::size_t satellite_count_{ 0 };
    Sp3Record* last_{ nullptr }; // the P record of the last P line at the current epoch
    std::string last_id_;
    bool done_{ false };
};

} // namespace detail::sp3_impl

// Parses the text of an SP3-c or SP3-d file; `name` prefixes the messages of errors ("name:line: ...").
[[nodiscard]] inline std::expected< Sp3File, Error > parse_sp3( std::string_view text, std::string_view name = "sp3" )
{
    detail::sp3_impl::Parser parser{ name };
    std::size_t start = 0;
    while ( start < text.size() && !parser.done() )
    {
        const std::size_t end = std::min( text.find( '\n', start ), text.size() );
        std::string_view line = text.substr( start, end - start );
        start = end + 1;
        if ( !line.empty() && line.back() == '\r' )
        {
            line.remove_suffix( 1 );
        }
        if ( !parser.line( line ) )
        {
            return std::unexpected{ parser.error() };
        }
    }
    Sp3File& out = parser.file();
    if ( out.satellites.size() != parser.satellite_count() || parser.satellite_count() == 0 )
    {
        return std::unexpected{ Error{
            .component = "time_frames.sp3",
            .message = std::format( "{}: the header lists no satellites, or fewer than it counts", name ) } };
    }
    return std::move( out );
}

// Reads an SP3-c or SP3-d file.
[[nodiscard]] inline std::expected< Sp3File, Error > read_sp3( const std::filesystem::path& file )
{
    const std::ifstream in{ file, std::ios::binary };
    if ( !in )
    {
        return std::unexpected{ Error{ .component = "time_frames.sp3",
                                       .message = std::format( "cannot open '{}'", file.string() ) } };
    }
    std::ostringstream text;
    text << in.rdbuf();
    return parse_sp3( text.str(), file.string() );
}

} // namespace lunorbit::time_frames
