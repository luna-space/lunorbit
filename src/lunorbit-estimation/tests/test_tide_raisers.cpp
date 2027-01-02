// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// The Moon and the Sun that raise the stations' tide (lunorbit/estimation/host/tide_raisers.hpp; spec 0043, "Laser
// ranges"), of a universe on DE432s: between the hours they are read at, against the ephemerides themselves; the arc's
// ends; what a universe lacks.
#include <array>
#include <cstddef>
#include <string_view>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/host/trajectory_flight.hpp"
#include "lunorbit/dynamics/host/universe.hpp"
#include "lunorbit/estimation/host/tide_raisers.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/epoch.hpp"

namespace lunorbit_unity_id
{
namespace
{

namespace dyn = lunorbit::dynamics;
namespace est = lunorbit::estimation;
using lunorbit::time_frames::Duration;
using Tdb = lunorbit::time_frames::Epoch< lunorbit::time_frames::TimeScale::TDB >;

constexpr double gm_earth = 398600.4415;
constexpr double gm_moon = 4902.800066;
constexpr double gm_sun = 132712440041.9394;

[[nodiscard]] dyn::UniverseDescription universe()
{
    dyn::UniverseDescription u;
    u.ephemerides = { LUNORBIT_DE432S_PATH };
    u.bodies.push_back( { .name = "Earth", .naif_id = 399, .gm = gm_earth } );
    u.bodies.push_back( { .name = "Sun", .naif_id = 10, .gm = gm_sun } );
    u.bodies.push_back( { .name = "Moon", .naif_id = 301, .gm = gm_moon } );
    return u;
}

// Seconds into 2026-03-09.
[[nodiscard]] Tdb at( double seconds )
{
    return Tdb::from_offset( Duration::from_days( 9564 ) + Duration::nearest( seconds ).value() );
}

[[nodiscard]] bool says( const auto& result, std::string_view words )
{
    return !result && result.error().message.find( words ) != std::string_view::npos;
}

TEST_CASE( "the stations' tide: the Moon and the Sun between the hours they are read at", "[estimation][tracking]" )
{
    const dyn::UniverseDescription u = universe();
    const auto raisers = est::tide_raisers( u, at( 0.0 ), at( 86400.0 ) );
    REQUIRE( raisers );
    // The hours themselves, the middles between them, where a cubic is farthest off, an hour beyond the arc's ends.
    std::vector< Tdb > epochs;
    for ( int half_hour = -2; half_hour <= 50; ++half_hour )
    {
        epochs.push_back( at( 1800.0 * half_hour ) );
    }
    epochs.push_back( at( 40123.25 ) );
    const std::array bodies{ std::string_view{ "Moon" }, std::string_view{ "Sun" } };
    for ( std::size_t b = 0; b < 2; ++b )
    {
        const auto states = dyn::point_states( u, bodies[b], "Earth", "icrf", "", epochs );
        REQUIRE( states );
        for ( std::size_t i = 0; i < epochs.size(); ++i )
        {
            const auto there = ( *raisers )( epochs[i] );
            REQUIRE( there );
            // A centimetre of 384 400 km moves a station by 1e-11 of its tide.
            CHECK( ( ( *there )[b].position - ( *states )[i].head< 3 >() ).norm() < 1.5e-5 );
            CHECK( ( *there )[b].mass_ratio == ( b == 0 ? gm_moon : gm_sun ) / gm_earth );
        }
    }
    CHECK( says( ( *raisers )( at( -3601.0 ) ), "outside the hours" ) );
    CHECK( says( ( *raisers )( at( 86400.0 + 3.0 * 3600.0 ) ), "outside the hours" ) );

    // An arc of one epoch.
    const auto instant = est::tide_raisers( u, at( 10.0 ), at( 10.0 ) );
    REQUIRE( instant );
    CHECK( ( *instant )( at( 10.0 ) ) );
}

TEST_CASE( "the stations' tide: what a universe lacks is said", "[estimation][tracking]" )
{
    dyn::UniverseDescription moonless = universe();
    moonless.bodies.pop_back();
    CHECK( says( est::tide_raisers( moonless, at( 0.0 ), at( 60.0 ) ), "among the universe's bodies" ) );

    dyn::UniverseDescription weightless = universe();
    weightless.bodies[2].gm.reset();
    CHECK( says( est::tide_raisers( weightless, at( 0.0 ), at( 60.0 ) ), "the gm of the Earth" ) );

    dyn::UniverseDescription blind = universe();
    blind.ephemerides.clear();
    CHECK( says( est::tide_raisers( blind, at( 0.0 ), at( 60.0 ) ), "for the stations' tide" ) );

    CHECK( says( est::tide_raisers( universe(), at( 60.0 ), at( 0.0 ) ), "ends before it starts" ) );
}

} // namespace
} // namespace lunorbit_unity_id
