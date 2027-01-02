// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Ground stations' tracking from a CCSDS Tracking Data Message in KVN (spec 0043, "Tracking data messages"), tier H:
// CCSDS 503.0-B-2, June 2020, versions 1.0 and 2.0 of the message. Ranges, range rates (given as such, or as received
// frequencies with the uplink's) and azimuths and elevations, as the estimator takes them. What the standard leaves to
// an agreement between the agencies is asked for, and the error says so; nothing is guessed.
//
//   TdmSettings s{ .two_way = TdmTwoWay::Half };
//   s.sigma[std::size_t( TrackingKind::Range )] = 5e-3;                       // km
//   const auto pass = read_tdm( "pass.tdm", s ).value();                      // pass.stations, pass.measurements
//
// And measurements as such a message, which reads back as them:
//
//   write_tdm( "sent.tdm", pass.stations, pass.measurements,
//              { .spacecraft = "2026-010A", .originator = "ME", .creation_date = now, .two_way = TdmTwoWay::Whole } );
#include <array>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <filesystem>
#include <map>
#include <set>
#include <span>
#include <string>
#include <string_view>
#include <vector>

#include "lunorbit/estimation/host/tracking.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/time_frames/calendar.hpp"

namespace lunorbit::estimation
{

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them

// What a two-way (or three-way) RANGE, DOPPLER_INTEGRATED and DOPPLER_INSTANTANEOUS are: the whole round trip's, or
// half of it (3.5.2.3, 3.5.2.7: "the ICD should specify").
enum class TdmTwoWay : std::uint8_t
{
    Unsaid,
    Whole,
    Half,
};

// Whether the measurements and their tags still have the delays TRANSMIT_DELAY_n and RECEIVE_DELAY_n name (3.4.15.2).
enum class TdmDelays : std::uint8_t
{
    Unsaid,
    Included, // the reader takes them off
    Removed,  // the station did
};

struct TdmSettings
{
    std::array< double, tracking_kinds.size() > sigma{}; // by kind, its unit: a message has none; 0: not given
    TdmTwoWay two_way{ TdmTwoWay::Unsaid };
    TdmDelays delays{ TdmDelays::Unsaid };
    double turnaround{ 0.0 };                        // the transponder's ratio where the message has none; 0: not given
    std::map< std::string, std::string > stations{}; // the message's names of them to one's own; the others stay
    std::string spacecraft{};                        // the participant taken; empty: the only one
    std::set< std::string > skip{};                  // keywords of the data left out; DEGRADED: segments so marked
};

struct TdmTracking
{
    std::string spacecraft{};
    std::vector< std::string > stations{}; // by the measurements' numbers
    std::vector< TrackingMeasurement > measurements{};
    std::map< std::string, std::size_t > passed_over{}; // the records left out, by keyword
};

// What a message says beside its measurements.
struct TdmHeader
{
    std::string spacecraft{}; // the participant's name: the international designator is the custom
    std::string originator{};
    time_frames::DateTime creation_date{};  // UTC
    TdmTwoWay two_way{ TdmTwoWay::Unsaid }; // as is agreed with who reads it: needed for two-way values
    int epoch_digits{ 9 };                  // fraction digits of the time tags, 0 .. 9
};

// NOLINTEND(readability-redundant-member-init)

[[nodiscard]] std::expected< TdmTracking, Error > parse_tdm( std::string_view text, const TdmSettings& settings );

[[nodiscard]] std::expected< TdmTracking, Error > read_tdm(
    const std::filesystem::path& path, const TdmSettings& settings );

// Measurements as a message of version 2.0, the tags in UTC and of the reception, a segment for each receiving and
// sending station, way and count: two-way ranges and range rates, one-way ranges [km], azimuths and elevations [deg].
// No standard deviations, which a message does not have, and no laser ranges, whose light it has no place for.
[[nodiscard]] std::expected< std::string, Error > format_tdm(
    const std::vector< std::string >& stations, std::span< const TrackingMeasurement > measurements,
    const TdmHeader& header );

[[nodiscard]] std::expected< void, Error > write_tdm(
    const std::filesystem::path& path, const std::vector< std::string >& stations,
    std::span< const TrackingMeasurement > measurements, const TdmHeader& header );

} // namespace lunorbit::estimation
