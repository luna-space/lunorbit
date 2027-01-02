// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Laser ranges from the normal points of a Consolidated Laser Ranging Data file (spec 0043, "Laser ranges"), tier H:
// the ILRS's CRD format, versions 1 and 2. Each normal point with its light and weather, tagged at reception.
//
//   const CrdSettings s{ .sigma = 2e-5, .stations = { { "7090", "yarragadee" } } };
//   const auto points = read_crd( "lageos1_202603.np2", s ).value();          // points.stations, points.measurements
#include <cstddef>
#include <expected>
#include <filesystem>
#include <map>
#include <string>
#include <string_view>
#include <vector>

#include "lunorbit/estimation/host/tracking.hpp"
#include "lunorbit/host/error.hpp"

namespace lunorbit::estimation
{

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them

struct CrdSettings
{
    double sigma{ 0.0 }; // [km], of a normal point: the file's scatter within one says nothing of the model's
    std::map< std::string, std::string > stations{}; // the pad numbers taken, with one's own names; empty: all, by them
    std::string satellite{};                         // the target taken, by its name; empty: the only one
    double centre_of_mass{ 0.0 }; // [km], the satellite's centre of mass beyond what its reflectors answer from
};

struct CrdRanges
{
    std::string satellite{};
    std::vector< std::string > stations{};              // by the measurements' numbers
    std::vector< TrackingMeasurement > measurements{};  // by reception
    std::map< std::string, std::size_t > passed_over{}; // the other stations' points, by pad number
};

// NOLINTEND(readability-redundant-member-init)

[[nodiscard]] std::expected< CrdRanges, Error > parse_crd( std::string_view text, const CrdSettings& settings );

[[nodiscard]] std::expected< CrdRanges, Error > read_crd(
    const std::filesystem::path& path, const CrdSettings& settings );

} // namespace lunorbit::estimation
