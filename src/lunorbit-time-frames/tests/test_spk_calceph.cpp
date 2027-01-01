// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// In-house SPK reader against CALCEPH linked into the test (spec 0002, acceptance test 1; spec 0006 test 8).
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <random>
#include <span>
#include <utility>
#include <vector>

#include <calceph.h>
#include <catch2/catch_test_macros.hpp>

#include "lunorbit/time_frames/daf.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/spk_kernels.hpp"
#include "lunorbit/time_frames/spk.hpp"

namespace lunorbit_unity_id
{

using lunorbit::time_frames::Duration;
using lunorbit::time_frames::Epoch;
using lunorbit::time_frames::SpkKernels;
using lunorbit::time_frames::TimeScale;

namespace
{

constexpr double origin_jd{ 2451544.5 }; // 2000-01-01T00:00:00, the epoch origin (spec 0006)
constexpr std::int64_t ticks_per_day{ std::int64_t{ 1 } << 25 };
constexpr std::int64_t atto_per_tick{ 2'574'920'654'296'875 }; // 86 400 s / 2^25 = 675 * 5^18 as, exact
constexpr std::int64_t days_2026{ 9497 };                      // 2026-01-01

// An epoch as whole days plus ticks of 2^-25 day (2.6 ms) from 2000-01-01T00:00:00 TDB: exact in
// attoseconds and in CALCEPH's ( JD0, fraction ) argument, so both libraries see the same instant.
struct TestEpoch
{
    std::int64_t days{};
    std::int64_t tick{}; // [0, 2^25)

    [[nodiscard]] Epoch< TimeScale::TDB > tdb() const
    {
        return Epoch< TimeScale::TDB >::from_offset(
            Duration::from_days( days ) +
            Duration::from_attoseconds( atto_per_tick ) * static_cast< std::int32_t >( tick ) );
    }

    [[nodiscard]] double jd0() const { return origin_jd + static_cast< double >( days ); }

    [[nodiscard]] double fraction() const
    {
        return static_cast< double >( tick ) / static_cast< double >( ticks_per_day );
    }
};

struct Calceph
{
    t_calcephbin* eph{ nullptr };

    Calceph()
        : eph{ calceph_open( LUNORBIT_DE432S_PATH ) }
    {
        REQUIRE( eph != nullptr );
        REQUIRE( calceph_prefetch( eph ) != 0 );
    }

    Calceph( const Calceph& ) = delete;
    Calceph& operator=( const Calceph& ) = delete;
    Calceph( Calceph&& ) = delete;
    Calceph& operator=( Calceph&& ) = delete;

    ~Calceph() { calceph_close( eph ); }

    [[nodiscard]] std::array< double, 6 > state( std::int32_t target, std::int32_t center, const TestEpoch& e ) const
    {
        std::array< double, 6 > pv{};
        const int unit{ CALCEPH_UNIT_KM + CALCEPH_UNIT_SEC + CALCEPH_USE_NAIFID };
        REQUIRE( calceph_compute_unit( eph, e.jd0(), e.fraction(), target, center, unit, pv.data() ) != 0 );
        return pv;
    }
};

double norm3( double x, double y, double z )
{
    return std::sqrt( x * x + y * y + z * z );
}

} // namespace

TEST_CASE( "In-house SPK evaluation agrees with CALCEPH (spec 0002 test 1)", "[spk][calceph]" )
{
    const Calceph cal;
    CHECK( calceph_isthreadsafe( cal.eph ) == 1 ); // required for the ground backend (spec 0002)
    SpkKernels k;
    REQUIRE( k.load_file( LUNORBIT_DE432S_PATH ) );

    std::vector< TestEpoch > epochs;
    std::mt19937_64 rng{ 59 };
    std::uniform_int_distribution< std::int64_t > day{ -18279, 18262 }; // the file covers days -18280 .. 18264
    std::uniform_int_distribution< std::int64_t > tick{ 0, ticks_per_day - 1 };
    for ( int i{ 0 }; i < 10000; ++i )
    {
        epochs.push_back( { .days = day( rng ), .tick = tick( rng ) } );
    }
    // Every record boundary of every segment in 2026, exactly and 2^-25 day (2.6 ms) either side. DE432
    // records start at 00:00 TDB, i.e. at whole days from the origin.
    for ( const auto& s : k.segments() )
    {
        for ( std::size_t r{ 0 }; r <= s.n_records; ++r )
        {
            const auto t{ lunorbit::time_frames::epoch_from_spk_time(
                s.init + static_cast< double >( r ) * s.intlen ) };
            REQUIRE( t );
            const std::int64_t seconds{ t->offset().seconds() };
            REQUIRE( ( seconds % 86'400 == 0 && t->offset().attoseconds() == 0 ) );
            const std::int64_t d{ seconds / 86'400 };
            if ( d < days_2026 || d > days_2026 + 365 )
            {
                continue;
            }
            epochs.push_back( { .days = d - 1, .tick = ticks_per_day - 1 } );
            epochs.push_back( { .days = d, .tick = 0 } );
            epochs.push_back( { .days = d, .tick = 1 } );
        }
    }
    INFO( epochs.size() << " epochs" );
    REQUIRE( epochs.size() > 10000 );

    std::vector< std::pair< std::int32_t, std::int32_t > > pairs;
    for ( const std::int32_t c : { 0, 399 } )
    {
        for ( const std::int32_t t : { 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 199, 299, 301, 399 } )
        {
            if ( t != c )
            {
                pairs.emplace_back( t, c );
            }
        }
    }
    for ( const auto& [target, center] : pairs )
    {
        double worst_dr{ 0.0 };
        double worst_rel{ 0.0 };
        double worst_dv{ 0.0 };
        for ( const auto& e : epochs )
        {
            const auto ours{ k.state( target, center, e.tdb(), 0.0 ) };
            REQUIRE( ours );
            const auto ref{ cal.state( target, center, e ) };
            const double dr{ norm3( ( *ours )[0] - ref[0], ( *ours )[1] - ref[1], ( *ours )[2] - ref[2] ) };
            const double dv{ norm3( ( *ours )[3] - ref[3], ( *ours )[4] - ref[4], ( *ours )[5] - ref[5] ) };
            worst_dr = std::fmax( worst_dr, dr );
            worst_rel = std::fmax( worst_rel, dr / norm3( ref[0], ref[1], ref[2] ) );
            worst_dv = std::fmax( worst_dv, dv );
        }
        INFO(
            "target " << target << " w.r.t. " << center << ": |dr| " << worst_dr << " km, |dr|/|r| " << worst_rel
                      << ", |dv| " << worst_dv << " km/s" );
        const bool moon{ target == 301 && center == 399 };
        CHECK( ( worst_dr <= ( moon ? 1e-9 : 1e-6 ) || worst_rel <= 1e-15 ) );
        CHECK( worst_dv <= 1e-12 );
    }
}

} // namespace lunorbit_unity_id
