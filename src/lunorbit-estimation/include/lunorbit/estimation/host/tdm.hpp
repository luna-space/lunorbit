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
#include <array>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <filesystem>
#include <map>
#include <set>
#include <string>
#include <string_view>
#include <vector>

#include "lunorbit/estimation/host/tracking.hpp"
#include "lunorbit/host/error.hpp"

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

// NOLINTEND(readability-redundant-member-init)

[[nodiscard]] std::expected< TdmTracking, Error > parse_tdm( std::string_view text, const TdmSettings& settings );

[[nodiscard]] std::expected< TdmTracking, Error > read_tdm(
    const std::filesystem::path& path, const TdmSettings& settings );

} // namespace lunorbit::estimation
