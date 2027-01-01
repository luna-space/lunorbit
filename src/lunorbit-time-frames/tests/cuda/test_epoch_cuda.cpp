// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// GPU vs CPU for the tier-K time types (spec 0006, acceptance test 9): integer arithmetic and the
// correctly rounded int64 -> double conversions and division give bitwise identical results.
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <random>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "epoch_cases.hpp"
#include "epoch_kernels.hpp"

namespace ct = lunorbit::time_frames::cuda_test;

TEST_CASE( "CUDA Duration, Epoch and UTC results are bitwise equal to the host", "[time][cuda]" )
{
    if ( ct::device_count() == 0 )
    {
        SKIP( "no CUDA device" );
    }
    std::mt19937_64 rng{ 11 };
    std::uniform_int_distribution< std::int64_t > s{ -( std::int64_t{ 1 } << 40 ), std::int64_t{ 1 } << 40 };
    std::uniform_int_distribution< std::int64_t > utc_s{ -883'612'800, 946'684'800 }; // TAI 1972 .. 2030
    std::uniform_int_distribution< std::int64_t > a{ 0, 999'999'999'999'999'999 };
    std::uniform_int_distribution< std::int32_t > k{ -1'000'000, 1'000'000 };
    std::uniform_int_distribution< int > binade{ -70, 70 };
    std::uniform_real_distribution< double > m{ 1.0, 2.0 };
    const std::size_t n{ 20'000 };
    std::vector< ct::EpochCase > cases( n ); // ( n ): n elements
    for ( std::size_t i{ 0 }; i < n; ++i )
    {
        cases[i] = { .a_seconds = i % 2 == 0 ? s( rng ) : utc_s( rng ),
                     .a_atto = a( rng ),
                     .b_seconds = s( rng ),
                     .b_atto = a( rng ),
                     .factor = k( rng ),
                     .x = std::ldexp( m( rng ), binade( rng ) ) * ( i % 3 == 0 ? -1.0 : 1.0 ) };
    }
    cases[0].x = std::numeric_limits< double >::quiet_NaN();
    std::vector< ct::EpochResult > device( n );
    const auto r{ ct::compute_on_device( cases.data(), device.data(), n ) };
    INFO( r.message );
    REQUIRE( r.ok );
    std::size_t mismatches{ 0 };
    for ( std::size_t i{ 0 }; i < n; ++i )
    {
        const ct::EpochResult host{ ct::compute( cases[i] ) };
        mismatches += std::memcmp( &host, &device[i], sizeof( host ) ) == 0 ? 0U : 1U;
    }
    CHECK( mismatches == 0 );
}
