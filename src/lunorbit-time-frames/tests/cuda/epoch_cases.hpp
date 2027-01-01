// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// One test case of the tier-K time types, computed identically on host and device (spec 0006, test 9).
#include <array>
#include <cstdint>

#include "lunorbit/config.hpp"
#include "lunorbit/time_frames/calendar.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/utc.hpp"

namespace lunorbit::time_frames::cuda_test
{

struct EpochCase
{
    std::int64_t a_seconds{};
    std::int64_t a_atto{};
    std::int64_t b_seconds{};
    std::int64_t b_atto{};
    std::int32_t factor{};
    double x{};
};

struct EpochResult
{
    std::array< std::int64_t, 2 > sum{};
    std::array< std::int64_t, 2 > difference{};
    std::array< std::int64_t, 2 > product{};
    std::array< std::int64_t, 2 > nearest{};
    std::array< std::int64_t, 7 > utc{}; // y m d h min s attoseconds of a as a TAI epoch
    double whole{};
    double fraction{};
    double seconds{};
    std::int32_t order{}; // sign of a <=> b
    std::int32_t nearest_status{};
    std::int32_t utc_status{};
    std::int32_t padding{}; // no implicit padding: results are compared with memcmp
};

static_assert( sizeof( EpochResult ) == 15 * 8 + 3 * 8 + 4 * 4 );

LUNORBIT_HD inline EpochResult compute( const EpochCase& c ) noexcept
{
    const Duration a{ Duration::from_parts( c.a_seconds, c.a_atto ) };
    const Duration b{ Duration::from_parts( c.b_seconds, c.b_atto ) };
    EpochResult r{};
    const Duration s{ a + b };
    const Duration d{ a - b };
    const Duration p{ b * c.factor };
    r.sum[0] = s.seconds();
    r.sum[1] = s.attoseconds();
    r.difference[0] = d.seconds();
    r.difference[1] = d.attoseconds();
    r.product[0] = p.seconds();
    r.product[1] = p.attoseconds();
    const auto n{ Duration::nearest( c.x ) };
    r.nearest_status = static_cast< std::int32_t >( n.has_value() ? TimeError::Ok : n.error() );
    if ( n )
    {
        r.nearest[0] = n->seconds();
        r.nearest[1] = n->attoseconds();
    }
    const SplitSeconds sp{ a.split() };
    r.whole = sp.whole;
    r.fraction = sp.fraction;
    r.seconds = a.to_seconds();
    r.order = a < b ? -1 : ( a == b ? 0 : 1 );
    const auto utc{ tai_to_utc( Epoch< TimeScale::TAI >::from_offset( a ), LeapSecondTable::iers() ) };
    r.utc_status = static_cast< std::int32_t >( utc.has_value() ? TimeError::Ok : utc.error() );
    if ( utc )
    {
        r.utc[0] = utc->date.year;
        r.utc[1] = utc->date.month;
        r.utc[2] = utc->date.day;
        r.utc[3] = utc->time.hour;
        r.utc[4] = utc->time.minute;
        r.utc[5] = utc->time.second;
        r.utc[6] = utc->time.attoseconds;
    }
    return r;
}

} // namespace lunorbit::time_frames::cuda_test
