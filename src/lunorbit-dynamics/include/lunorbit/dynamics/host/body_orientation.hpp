// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once

// A body's orientation from NAIF's files (spec 0034 section 2.3): the Moon's principal axes and mean Earth / polar axis
// frame through a frame kernel on binary PCK files, or a body's IAU model from a text PCK. Shared by the universe's
// body axes and a model's field about another body than the Earth (spec 0035 section 3).
#include <cstdint>
#include <expected>
#include <memory>
#include <string>
#include <string_view>

#include "lunorbit/time_frames/axes.hpp"
#include "lunorbit/time_frames/host/pck_kernels.hpp"
#include "lunorbit/time_frames/host/text_kernel.hpp"
#include "lunorbit/time_frames/pck.hpp"

namespace lunorbit::dynamics
{

// Where a body's equator and body-fixed axes come from (spec 0034 section 2.3), and a gravity field's axes (spec 0035).
enum class AxesModel : std::uint8_t
{
    Itrf, // the Earth's ITRF (spec 0011), its default
    Pa,   // the Moon's principal axes: the frame kernel's MOON_PA, a binary PCK's frame (spec 0034 (1))
    Me,   // the Moon's mean Earth / polar axis frame: the frame kernel's MOON_ME, (2) from the principal axes
    Iau,  // the IAU model of a text PCK's BODYnnn_POLE_RA, _POLE_DEC and _PM (spec 0008)
};

// The orientation of a body's axes (spec 0034 section 2.3): a binary PCK's frame turned by a frame kernel's fixed
// rotation (`pa`, `me`), or the IAU model of a text PCK (`iau`).
struct BodyOrientation
{
    std::shared_ptr< const time_frames::PckKernels > files; // pa, me: the orientation files
    time_frames::PckFrame frame{};
    std::shared_ptr< const time_frames::IauOrientation > iau; // iau
};

// The frame kernel's MOON_PA (`pa`) or MOON_ME (`me`) among the constants, on the orientation files, which must hold
// its PCK frame with type-2 segments relative to J2000; or why not.
[[nodiscard]] std::expected< BodyOrientation, std::string > pck_orientation(
    AxesModel model, const time_frames::TextKernel& constants,
    const std::shared_ptr< const time_frames::PckKernels >& files );

// The IAU model of the body `naif_id` from the constants (spec 0008), or why not; `body` names it in the message.
[[nodiscard]] std::expected< BodyOrientation, std::string > iau_body_orientation(
    std::string_view body, std::int32_t naif_id, const time_frames::TextKernel& constants );

} // namespace lunorbit::dynamics
