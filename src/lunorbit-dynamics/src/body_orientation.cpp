// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Compiled once (ADR-0033): the definitions declared in lunorbit/dynamics/host/body_orientation.hpp.
#include "lunorbit/dynamics/host/body_orientation.hpp"

#include <algorithm>
#include <format>

#include "lunorbit/time_frames/host/frame_kernel.hpp"

namespace lunorbit::dynamics
{

std::expected< BodyOrientation, std::string > pck_orientation(
    AxesModel model, const time_frames::TextKernel& constants,
    const std::shared_ptr< const time_frames::PckKernels >& files )
{
    const std::string_view name = model == AxesModel::Pa ? "MOON_PA" : "MOON_ME";
    const auto frame = time_frames::pck_frame( constants, name );
    if ( !frame )
    {
        return std::unexpected{ std::format(
            "{} (the frame kernel among the constants names it, such as NAIF's moon_de440_250416.tf): {}", name,
            frame.error().message ) };
    }
    if ( frame->pck == 0 )
    {
        return std::unexpected{ std::format(
            "{} is fixed in ICRF in the frame kernel, not in a binary PCK's frame", name ) };
    }
    const auto& segments = files->segments();
    if ( std::ranges::find( segments, frame->pck, &time_frames::SpkSegment::target ) == segments.end() )
    {
        std::string held;
        for ( const std::int32_t f : files->frames() )
        {
            held += ( held.empty() ? "" : ", " ) + std::to_string( f );
        }
        return std::unexpected{ std::format(
            "{} is the binary PCK frame {} (the frame kernel's), which the orientation files do not hold (they hold "
            "{})",
            name, frame->pck, held.empty() ? std::string{ "none" } : held ) };
    }
    const auto refused = std::ranges::find_if(
        segments, [&]( const time_frames::SpkSegment& s )
        { return s.target == frame->pck && s.status != time_frames::DafError::Ok; } );
    if ( refused != segments.end() )
    {
        return std::unexpected{ std::format(
            "the orientation files' frame {} ({}) has a segment of type {} relative to frame {}: type 2 relative to "
            "J2000 is read",
            frame->pck, name, refused->type, refused->frame ) };
    }
    return BodyOrientation{ .files = files, .frame = *frame, .iau = nullptr };
}

std::expected< BodyOrientation, std::string > iau_body_orientation(
    std::string_view body, std::int32_t naif_id, const time_frames::TextKernel& constants )
{
    auto m = time_frames::iau_orientation( constants, naif_id );
    if ( !m )
    {
        return std::unexpected{ std::format( "{}'s IAU model from the constants: {}", body, m.error().message ) };
    }
    return BodyOrientation{ .files = nullptr,
                            .frame = {},
                            .iau = std::make_shared< const time_frames::IauOrientation >( *m ) };
}

} // namespace lunorbit::dynamics
