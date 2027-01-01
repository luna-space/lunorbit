// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Error codes of epochs, calendar conversions and time scales (spec 0006, "Errors"; ADR-0008).
// Tier K (ADR-0025).

#include <cstdint>

namespace lunorbit::time_frames
{

enum class [[nodiscard]] TimeError : std::uint8_t
{
    Ok,
    NotFinite,                    // a real number of seconds is NaN or infinite
    OutOfRange,                   // outside the int64-seconds range
    InvalidDate,                  // no such calendar date
    InvalidTime,                  // hour, minute, second or fraction out of range
    InvalidLeapSecond,            // 23:59:60 on a day without a leap second, or a removed second
    OutsideLeapSecondTable,       // UTC before the first table entry (1972)
    BadLeapSecondTable,           // empty, unordered, or steps other than +-1 s
    Syntax,                       // malformed text
    UnknownScale,                 // time-scale name not recognised
    UnsupportedConversion,        // no conversion between these scales yet
    OutsideEopTable,              // epoch outside the EOP rows (spec 0011)
    OutsideEarthOrientationTable, // epoch outside the span of an Earth orientation table (spec 0011)
    OutsideEphemerides,           // epoch outside the ephemerides of two bodies' turning axes (spec 0032 section 10.3)
    OutsideOrientation,           // epoch outside a body's orientation files (spec 0034 section 2.3)
};

[[nodiscard]] constexpr const char* describe( TimeError e ) noexcept
{
    switch ( e )
    {
    case TimeError::Ok:
        return "ok";
    case TimeError::NotFinite:
        return "time value is not finite";
    case TimeError::OutOfRange:
        return "time value out of range";
    case TimeError::InvalidDate:
        return "invalid calendar date";
    case TimeError::InvalidTime:
        return "invalid time of day";
    case TimeError::InvalidLeapSecond:
        return "no such second in this UTC day (leap seconds)";
    case TimeError::OutsideLeapSecondTable:
        return "UTC epoch before the first leap-second table entry";
    case TimeError::BadLeapSecondTable:
        return "invalid leap-second table";
    case TimeError::Syntax:
        return "malformed epoch text";
    case TimeError::UnknownScale:
        return "unknown time scale";
    case TimeError::UnsupportedConversion:
        return "conversion between these time scales is not supported";
    case TimeError::OutsideEopTable:
        return "epoch outside the Earth orientation parameter rows";
    case TimeError::OutsideEarthOrientationTable:
        return "epoch outside the span of the Earth orientation table";
    case TimeError::OutsideEphemerides:
        return "epoch outside the ephemerides of the axes' two bodies";
    case TimeError::OutsideOrientation:
        return "epoch outside the body's orientation files";
    }
    return "unknown time error";
}

} // namespace lunorbit::time_frames
