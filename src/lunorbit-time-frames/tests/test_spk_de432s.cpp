// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// de432s.bsp against SPICE reference states (spec 0002, acceptance tests 2, 3 and 8; spec 0006 test 8).
// Uses only the tier-K reader on an image in a static buffer, so it runs unchanged in the on-board build
// (QEMU).
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
#include <span>
#include <utility>
#include <vector>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "lunorbit/math/dual.hpp"
#include "lunorbit/time_frames/calendar.hpp"
#include "lunorbit/time_frames/daf.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/spk.hpp"

#include "spk_test_support.hpp"

namespace lunorbit_unity_id
{

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;
using lunorbit::time_frames::DafImage;
using lunorbit::time_frames::Duration;
using lunorbit::time_frames::SpkSegment;
using lunorbit::time_frames::TimeScale;
using lunorbit::time_frames::test::at_et;

namespace test = lunorbit::time_frames::test;

namespace
{

struct Kernel
{
    std::array< DafImage, 1 > images{};
    std::array< SpkSegment, 16 > table{};
    std::size_t n{ 0 };

    [[nodiscard]] std::span< const SpkSegment > segments() const { return std::span{ table }.first( n ); }
};

const Kernel& kernel()
{
    static const Kernel k = []
    {
        Kernel r{};
        const auto image{ DafImage::open( test::load_static( LUNORBIT_DE432S_PATH ) ) };
        REQUIRE( image );
        r.images[0] = *image;
        const auto n{ lunorbit::time_frames::read_spk_segments( *image, r.table ) };
        REQUIRE( n );
        r.n = *n;
        return r;
    }();
    return k;
}

double norm3( double x, double y, double z )
{
    return std::sqrt( x * x + y * y + z * z );
}

} // namespace

TEST_CASE( "de432s states agree with SPICE (spec 0002 tests 2 and 8)", "[spk][de432s]" )
{
    const auto reference{ test::read_reference( LUNORBIT_SPICE_REFERENCE_PATH ) };
    REQUIRE( reference.size() == 4050 );
    const Kernel& k{ kernel() };

    // Largest differences per (target, centre): position (km), relative position, velocity (km/s).
    std::map< std::pair< std::int32_t, std::int32_t >, std::array< double, 3 > > worst;
    for ( const auto& r : reference )
    {
        const auto s{ lunorbit::time_frames::spk_state(
            std::span{ k.images }, k.segments(), r.target, r.center, at_et( r.et ), 0.0 ) };
        REQUIRE( s );
        const double dp{ norm3( ( *s )[0] - r.state[0], ( *s )[1] - r.state[1], ( *s )[2] - r.state[2] ) };
        const double dv{ norm3( ( *s )[3] - r.state[3], ( *s )[4] - r.state[4], ( *s )[5] - r.state[5] ) };
        const double p{ norm3( r.state[0], r.state[1], r.state[2] ) };
        auto& w{ worst[{ r.target, r.center }] };
        w[0] = std::fmax( w[0], dp );
        w[1] = std::fmax( w[1], dp / p );
        w[2] = std::fmax( w[2], dv );
    }
    for ( const auto& [pair, w] : worst )
    {
        INFO(
            "target " << pair.first << " w.r.t. " << pair.second << ": |dr| " << w[0] << " km, |dr|/|r| " << w[1]
                      << ", |dv| " << w[2] << " km/s" );
        // Thresholds: 10x the inter-library agreement measured on 2026-11-05 (Moon 5e-10 km, Sun 9e-8 km),
        // and for all bodies 1e-15 relative (a few ulp of the position) for the summation-order
        // differences between implementations; velocities 1e-12 km/s.
        const bool moon{ pair == std::pair{ 301, 399 } };
        CHECK( ( w[0] <= ( moon ? 5e-9 : 9e-7 ) || w[1] <= 1e-15 ) );
        CHECK( w[2] <= 1e-12 );
    }
}

TEST_CASE( "de432s: derivative with respect to dt equals the velocity (spec 0002 test 3)", "[spk][de432s]" )
{
    using D1 = lunorbit::math::Dual< double, lunorbit::math::Static< 1 > >;
    const Kernel& k{ kernel() };
    const std::array< std::pair< std::int32_t, std::int32_t >, 4 > pairs{
        { { 301, 399 }, { 10, 399 }, { 399, 0 }, { 5, 0 } }
    };
    for ( const double et : { -1.2e9, 0.0, 8.2e8, 1.5e9 } )
    {
        for ( const auto& [target, center] : pairs )
        {
            const auto s{ lunorbit::time_frames::spk_state(
                std::span{ k.images }, k.segments(), target, center, at_et( et ), D1::variable( 0.0, 0 ) ) };
            REQUIRE( s );
            for ( std::size_t c{ 0 }; c < 3; ++c )
            {
                CHECK_THAT( ( *s )[c].d[0], WithinRel( ( *s )[c + 3].v, 1e-13 ) );
            }
        }
    }
}

TEST_CASE( "de432s: sub-microsecond epochs keep their precision (spec 0002, spec 0006 eq. (12))", "[spk][de432s]" )
{
    const Kernel& k{ kernel() };
    const auto state = [&]( const lunorbit::time_frames::Epoch< TimeScale::TDB >& t, double dt )
    {
        const auto s{ lunorbit::time_frames::spk_state( std::span{ k.images }, k.segments(), 10, 399, t, dt ) };
        REQUIRE( s );
        return *s;
    };
    const auto midnight{ lunorbit::time_frames::epoch_from_calendar< TimeScale::TDB >(
        { .date = { .year = 2026, .month = 1, .day = 1 }, .time = {} } ) };
    REQUIRE( midnight );
    CHECK( lunorbit::time_frames::spk_time( *midnight ).whole == 820497600.0 ); // ET of 2026-01-01T00:00:00 TDB
    CHECK( lunorbit::time_frames::spk_time( *midnight ).fraction == 0.0 );

    // 2026-01-01T00:00:00.123456789 TDB: the fraction reaches the evaluator as the same double whether it is
    // part of the epoch or passed as dt, so the states are identical.
    const auto exact{ *midnight + Duration::from_nanoseconds( 123'456'789 ) };
    const auto in_epoch{ state( exact, 0.0 ) };
    const auto in_dt{ state( *midnight, 0.123456789 ) };
    for ( std::size_t c{ 0 }; c < 6; ++c )
    {
        CHECK( in_epoch[c] == in_dt[c] );
    }

    // ET in one double is off by up to half an ulp of 8.2e8 s (6e-8 s), i.e. up to ~2e-6 km at 30 km/s;
    // the difference of the two results is that shift times the velocity, to 2 ulp of the position (the
    // positions themselves are quantised to ~1.5e-8 km).
    const auto rounded{ at_et( 820497600.0 + 0.123456789 ) };
    const double shift{ ( rounded - exact ).to_seconds() };
    REQUIRE( std::fabs( shift ) > 1e-8 );
    const auto joined{ state( rounded, 0.0 ) };
    for ( std::size_t c{ 0 }; c < 3; ++c )
    {
        const double p{ in_epoch[c] };
        const double ulp{ std::nextafter( std::fabs( p ), INFINITY ) - std::fabs( p ) };
        CHECK_THAT( joined[c] - p, WithinAbs( shift * in_epoch[c + 3], 2.0 * ulp ) );
    }
}

} // namespace lunorbit_unity_id
