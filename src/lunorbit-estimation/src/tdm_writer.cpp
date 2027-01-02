// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Ground stations' tracking as a CCSDS Tracking Data Message in KVN (spec 0043, "A message written"): what parse_tdm
// reads back as the same measurements.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <format>
#include <fstream>
#include <map>
#include <numbers>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>
#include <vector>

#include "lunorbit/estimation/host/tdm.hpp"
#include "lunorbit/time_frames/host/oem.hpp"

namespace lunorbit::estimation
{

namespace
{

[[nodiscard]] std::unexpected< Error > fail( std::string message )
{
    return std::unexpected{ Error{ .component = "estimation.tdm", .message = std::move( message ) } };
}

// A name as a participant's: printable, with no space about it, which a reader takes off.
[[nodiscard]] bool a_name( std::string_view s )
{
    return !s.empty() && s.front() != ' ' && s.back() != ' ' &&
           std::ranges::all_of( s, []( char c ) { return c >= ' ' && c <= '~'; } );
}

// The measurements that share a segment's metadata: the receiving station, the sending one where it is another, the way
// (two-way or from the spacecraft alone) and the count of their range rates.
struct Together
{
    std::size_t station{ 0 };
    std::optional< std::size_t > uplink;
    bool two_way{ false };
    double count{ 0.0 };

    [[nodiscard]] auto operator<=>( const Together& ) const = default;
};

struct Written
{
    std::string_view keyword;
    double value{ 0.0 };
};

// A measurement's keyword and its value in the message's units; `way` is 2 where two-way values are the whole way's.
[[nodiscard]] std::optional< Written > written( const TrackingMeasurement& m, double way )
{
    constexpr double degree = std::numbers::pi / 180.0;
    switch ( m.kind )
    {
    case TrackingKind::Range:
        return Written{ .keyword = "RANGE", .value = way * m.value };
    case TrackingKind::RangeOneWay:
        return Written{ .keyword = "RANGE", .value = m.value };
    case TrackingKind::RangeRate:
        return Written{ .keyword = m.count > 0.0 ? "DOPPLER_INTEGRATED" : "DOPPLER_INSTANTANEOUS",
                        .value = way * m.value };
    case TrackingKind::Azimuth:
        return Written{ .keyword = "ANGLE_1", .value = m.value / degree };
    case TrackingKind::Elevation:
        return Written{ .keyword = "ANGLE_2", .value = m.value / degree };
    case TrackingKind::LaserRange:
        break;
    }
    return std::nullopt;
}

[[nodiscard]] bool is_two_way( TrackingKind kind )
{
    return kind == TrackingKind::Range || kind == TrackingKind::RangeRate;
}

// What keeps the measurements from a message, or nothing.
[[nodiscard]] std::string problem(
    const std::vector< std::string >& stations, std::span< const TrackingMeasurement > measurements,
    const TdmHeader& header )
{
    if ( !a_name( header.spacecraft ) || !a_name( header.originator ) )
    {
        return "a message names its spacecraft and its originator, in printable ASCII";
    }
    if ( header.epoch_digits < 0 || header.epoch_digits > 9 )
    {
        return std::format( "epoch_digits {}: 0 .. 9", header.epoch_digits );
    }
    for ( const std::string& s : stations )
    {
        if ( !a_name( s ) || s == header.spacecraft )
        {
            return std::format( "the station's name '{}': printable ASCII, not the spacecraft's", s );
        }
    }
    if ( measurements.empty() )
    {
        return "no measurement to write";
    }
    for ( std::size_t i = 0; i < measurements.size(); ++i )
    {
        const TrackingMeasurement& m = measurements[i];
        if ( m.station >= stations.size() || ( m.uplink && *m.uplink >= stations.size() ) )
        {
            return std::format( "measurement {} names a station that is not there", i );
        }
        if ( m.kind == TrackingKind::LaserRange )
        {
            return std::format(
                "measurement {} is a laser_range: a tracking data message has no place for its light, leave them out",
                i );
        }
        if ( !std::isfinite( m.value ) || !( m.count >= 0.0 ) )
        {
            return std::format( "measurement {} is no number", i );
        }
        if ( is_two_way( m.kind ) && header.two_way == TdmTwoWay::Unsaid )
        {
            return "two-way ranges and range rates: say two_way 'whole' (the way up and down) or 'half' of it, as is "
                   "agreed with the message's reader";
        }
    }
    return {};
}

void keyword( std::string& out, std::string_view key, std::string_view value )
{
    out += std::format( "{:<20} = {}\n", key, value );
}

using Segments = std::map< Together, std::vector< const TrackingMeasurement* > >;

// The measurements by segment, each segment's in the order of their epochs.
[[nodiscard]] Segments segments_of( std::span< const TrackingMeasurement > measurements )
{
    Segments out;
    for ( const TrackingMeasurement& m : measurements )
    {
        const bool two_way = is_two_way( m.kind );
        const bool relayed = two_way && m.uplink && *m.uplink != m.station;
        out[{ .station = m.station,
              .uplink = relayed ? m.uplink : std::nullopt,
              .two_way = two_way,
              .count = m.kind == TrackingKind::RangeRate ? m.count : 0.0 }]
            .push_back( &m );
    }
    for ( auto& [of, rows] : out )
    {
        std::ranges::stable_sort( rows, {}, &TrackingMeasurement::epoch );
    }
    return out;
}

// A segment's data lines, with what its metadata says of them.
struct Data
{
    std::string lines;
    std::string first; // time tags
    std::string last;
    bool ranges{ false };
    bool angles{ false };
};

// An epoch's UTC tag to `digits` decimals of a second, the nearest: rounded before it is a tag, as what is rounded up
// within one may pass over a leap second.
[[nodiscard]] std::expected< std::string, Error > tag_of( const Tdb& epoch, int digits )
{
    std::int64_t unit = 1'000'000'000'000'000'000;
    for ( int i = 0; i < digits; ++i )
    {
        unit /= 10;
    }
    auto tag = time_frames::oem_time_tag( epoch + time_frames::Duration::from_attoseconds( unit / 2 ), "UTC" );
    if ( !tag )
    {
        return std::unexpected{ tag.error() };
    }
    tag->time.attoseconds -= tag->time.attoseconds % unit;
    return time_frames::format_time_tag( *tag, digits );
}

[[nodiscard]] std::expected< Data, Error > data_of(
    const std::vector< const TrackingMeasurement* >& rows, double way, int epoch_digits )
{
    Data out;
    for ( const TrackingMeasurement* const m : rows )
    {
        auto tag = tag_of( m->epoch, epoch_digits );
        if ( !tag )
        {
            return std::unexpected{ tag.error() };
        }
        const auto x = written( *m, way );
        if ( !x )
        {
            return fail( "a measurement of no keyword" );
        }
        out.last = std::move( *tag );
        out.first = out.first.empty() ? out.last : out.first;
        out.angles = out.angles || x->keyword.starts_with( "ANGLE" );
        out.ranges = out.ranges || x->keyword == "RANGE";
        keyword( out.lines, x->keyword, std::format( "{} {}", out.last, x->value ) );
    }
    return out;
}

void write_segment(
    std::string& out, const Together& of, const Data& data, const std::vector< std::string >& stations,
    const TdmHeader& header )
{
    out += "\nMETA_START\n";
    if ( of.two_way )
    {
        out += header.two_way == TdmTwoWay::Whole ? "COMMENT Two-way values are of the whole way, up and down.\n"
                                                  : "COMMENT Two-way values are half of the way up and down.\n";
    }
    keyword( out, "TIME_SYSTEM", "UTC" );
    keyword( out, "START_TIME", data.first );
    keyword( out, "STOP_TIME", data.last );
    keyword( out, "PARTICIPANT_1", stations[of.station] );
    keyword( out, "PARTICIPANT_2", header.spacecraft );
    if ( of.uplink )
    {
        keyword( out, "PARTICIPANT_3", stations[*of.uplink] );
    }
    keyword( out, "MODE", "SEQUENTIAL" );
    const std::string_view down = of.two_way ? "1,2,1" : "2,1"; // without another station's uplink
    keyword( out, "PATH", of.uplink ? "3,2,1" : down );
    keyword( out, "TIMETAG_REF", "RECEIVE" );
    if ( of.count > 0.0 )
    {
        keyword( out, "INTEGRATION_INTERVAL", std::format( "{}", of.count ) );
        keyword( out, "INTEGRATION_REF", "END" );
    }
    if ( data.ranges )
    {
        keyword( out, "RANGE_UNITS", "km" );
    }
    if ( data.angles )
    {
        keyword( out, "ANGLE_TYPE", "AZEL" );
    }
    out += "META_STOP\n\nDATA_START\n" + data.lines + "DATA_STOP\n";
}

} // namespace

std::expected< std::string, Error > format_tdm(
    const std::vector< std::string >& stations, std::span< const TrackingMeasurement > measurements,
    const TdmHeader& header )
{
    if ( std::string why = problem( stations, measurements, header ); !why.empty() )
    {
        return fail( std::move( why ) );
    }
    const double way = header.two_way == TdmTwoWay::Whole ? 2.0 : 1.0;
    std::string out;
    keyword( out, "CCSDS_TDM_VERS", "2.0" );
    keyword( out, "CREATION_DATE", time_frames::format_time_tag( header.creation_date, 6 ) );
    keyword( out, "ORIGINATOR", header.originator );
    for ( const auto& [of, rows] : segments_of( measurements ) )
    {
        const auto data = data_of( rows, way, header.epoch_digits );
        if ( !data )
        {
            return std::unexpected{ data.error() };
        }
        write_segment( out, of, *data, stations, header );
    }
    return out;
}

std::expected< void, Error > write_tdm(
    const std::filesystem::path& path, const std::vector< std::string >& stations,
    std::span< const TrackingMeasurement > measurements, const TdmHeader& header )
{
    const auto text = format_tdm( stations, measurements, header );
    if ( !text )
    {
        return std::unexpected{ text.error() };
    }
    std::ofstream out{ path, std::ios::binary };
    out << *text;
    out.close();
    if ( !out )
    {
        return fail( std::format( "cannot write '{}'", path.string() ) );
    }
    return {};
}

} // namespace lunorbit::estimation
