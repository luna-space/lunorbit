// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Epochs in a time scale: the exact duration since 2000-01-01T00:00:00 of that scale (spec 0006, eq. (2)),
// and the exact conversions between TAI, TT and GPS (eq. (9)). Tier K (ADR-0025).
//
// The scale is a template parameter (ADR-0014): epochs in different scales cannot be compared or
// subtracted without an explicit convert<>(). UTC is not a stored scale (see utc.hpp).

#include <compare>
#include <cstdint>

#include "lunorbit/config.hpp"
#include "lunorbit/time_frames/duration.hpp"

namespace lunorbit::time_frames
{

enum class TimeScale : std::uint8_t
{
    TAI, // International Atomic Time
    TT,  // Terrestrial Time
    TDB, // Barycentric Dynamical Time (conversions to the others: spec 0006, open question)
    GPS, // GPS system time
};

template< TimeScale S >
class Epoch
{
public:
    static constexpr TimeScale scale{ S };

    // 2000-01-01T00:00:00 in scale S.
    constexpr Epoch() noexcept = default;

    [[nodiscard]] LUNORBIT_HD static constexpr Epoch from_offset( const Duration& since_origin ) noexcept
    {
        Epoch e;
        e.offset_ = since_origin;
        return e;
    }

    // Time since 2000-01-01T00:00:00 in scale S.
    [[nodiscard]] LUNORBIT_HD constexpr const Duration& offset() const noexcept { return offset_; }

    LUNORBIT_HD constexpr Epoch& operator+=( const Duration& d ) noexcept
    {
        offset_ += d;
        return *this;
    }

    LUNORBIT_HD constexpr Epoch& operator-=( const Duration& d ) noexcept
    {
        offset_ -= d;
        return *this;
    }

    [[nodiscard]] LUNORBIT_HD friend constexpr Epoch operator+( Epoch e, const Duration& d ) noexcept
    {
        e += d;
        return e;
    }

    [[nodiscard]] LUNORBIT_HD friend constexpr Epoch operator+( const Duration& d, Epoch e ) noexcept
    {
        e += d;
        return e;
    }

    [[nodiscard]] LUNORBIT_HD friend constexpr Epoch operator-( Epoch e, const Duration& d ) noexcept
    {
        e -= d;
        return e;
    }

    [[nodiscard]] LUNORBIT_HD friend constexpr Duration operator-( const Epoch& a, const Epoch& b ) noexcept
    {
        return a.offset_ - b.offset_;
    }

    [[nodiscard]] constexpr bool operator==( const Epoch& ) const noexcept = default;
    [[nodiscard]] constexpr auto operator<=>( const Epoch& ) const noexcept = default;

private:
    Duration offset_; // zero by Duration's default member initialisers
};

// Scales with a constant offset from TAI (spec 0006 eq. (9)).
[[nodiscard]] LUNORBIT_HD constexpr bool has_fixed_offset_to_tai( TimeScale s ) noexcept
{
    return s == TimeScale::TAI || s == TimeScale::TT || s == TimeScale::GPS;
}

// TT - TAI = 32.184 s (IAU 1991) and GPS - TAI = -19 s, exactly.
[[nodiscard]] LUNORBIT_HD constexpr Duration tt_minus_tai() noexcept
{
    return Duration::from_milliseconds( 32'184 );
}

[[nodiscard]] LUNORBIT_HD constexpr Duration gps_minus_tai() noexcept
{
    return Duration::from_seconds( -19 );
}

namespace detail
{

[[nodiscard]] LUNORBIT_HD constexpr Duration offset_from_tai( TimeScale s ) noexcept
{
    switch ( s )
    {
    case TimeScale::TT:
        return tt_minus_tai();
    case TimeScale::GPS:
        return gps_minus_tai();
    case TimeScale::TAI:
    case TimeScale::TDB:
        break;
    }
    return {};
}

} // namespace detail

// Exact conversion between TAI, TT and GPS (eq. (9)); every scale counts from its own 2000-01-01T00:00:00,
// so the offsets add directly. Conversions involving TDB do not compile yet (spec 0006).
template< TimeScale To, TimeScale From >
    requires( has_fixed_offset_to_tai( To ) && has_fixed_offset_to_tai( From ) )
[[nodiscard]] LUNORBIT_HD constexpr Epoch< To > convert( const Epoch< From >& e ) noexcept
{
    return Epoch< To >::from_offset( e.offset() - detail::offset_from_tai( From ) + detail::offset_from_tai( To ) );
}

} // namespace lunorbit::time_frames
