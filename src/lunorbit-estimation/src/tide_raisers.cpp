// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// A universe's Moon and Sun for the stations' solid tide (spec 0043, "Laser ranges").
#include "lunorbit/estimation/host/tide_raisers.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <format>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "lunorbit/dynamics/host/trajectory_flight.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/host/format.hpp"

namespace lunorbit::estimation
{

namespace
{

constexpr std::int64_t hour = 3600; // [s], between the states read

[[nodiscard]] std::unexpected< Error > fail( std::string message )
{
    return std::unexpected{ Error{ .component = "estimation.station_tides", .message = std::move( message ) } };
}

[[nodiscard]] const dynamics::UniverseBody* body_of( const dynamics::UniverseDescription& universe, std::int32_t naif )
{
    const auto found =
        std::ranges::find_if( universe.bodies, [&]( const auto& b ) { return b.naif_id.value_or( -1 ) == naif; } );
    return found == universe.bodies.end() ? nullptr : &*found;
}

// The bodies' states at the hours from `first` on.
struct Hours
{
    Tdb first;
    std::array< std::vector< Vec6d >, 2 > states;
    std::array< double, 2 > mass_ratio{};

    // Hermite's cubic through the two hours about t.
    [[nodiscard]] std::expected< std::array< TideRaiser, 2 >, Error > at( const Tdb& t ) const
    {
        const double since = ( t - first ).to_seconds() / hour;
        const double last = static_cast< double >( states[0].size() ) - 2.0;
        if ( !( since >= 0.0 ) || since > last + 1.0 )
        {
            return fail( std::format( "{} is outside the hours the Moon and the Sun were read for", t ) );
        }
        const double k = std::min( std::floor( since ), last );
        const double s = since - k;
        const auto i = static_cast< std::size_t >( k );
        std::array< TideRaiser, 2 > out;
        for ( std::size_t b = 0; b < 2; ++b )
        {
            const Vec6d& x0 = states[b][i];
            const Vec6d& x1 = states[b][i + 1];
            out[b].position = ( 1.0 + 2.0 * s ) * ( 1.0 - s ) * ( 1.0 - s ) * x0.head< 3 >() +
                              s * s * ( 3.0 - 2.0 * s ) * x1.head< 3 >() +
                              hour * s * ( 1.0 - s ) * ( ( 1.0 - s ) * x0.tail< 3 >() - s * x1.tail< 3 >() );
            out[b].mass_ratio = mass_ratio[b];
        }
        return out;
    }
};

} // namespace

std::expected< TideRaisersAt, Error > tide_raisers(
    const dynamics::UniverseDescription& universe, const Tdb& t0, const Tdb& t1,
    const std::shared_ptr< dynamics::FlightModels >& models )
{
    const dynamics::UniverseBody* const earth = body_of( universe, 399 );
    const std::array bodies{ body_of( universe, 301 ), body_of( universe, 10 ) };
    if ( earth == nullptr || bodies[0] == nullptr || bodies[1] == nullptr )
    {
        return fail( "the stations' tide needs the Earth, the Moon and the Sun among the universe's bodies" );
    }
    const double gm_earth = earth->gm.value_or( 0.0 );
    if ( !( gm_earth > 0.0 ) || !bodies[0]->gm || !bodies[1]->gm )
    {
        return fail( "the stations' tide needs the gm of the Earth, the Moon and the Sun" );
    }
    if ( t1 < t0 )
    {
        return fail( "an arc that ends before it starts" );
    }
    const auto step = time_frames::Duration::from_seconds( hour );
    Hours hours{ .first = t0 - step, .states = {} };
    std::vector< Tdb > epochs;
    for ( Tdb t = hours.first; t < t1 + step + step; t = t + step )
    {
        epochs.push_back( t );
    }
    for ( std::size_t b = 0; b < 2; ++b )
    {
        auto states = dynamics::point_states( universe, bodies[b]->name, earth->name, "icrf", "", epochs, models );
        if ( !states )
        {
            return fail( std::format( "{} for the stations' tide: {}", bodies[b]->name, states.error().message ) );
        }
        hours.states[b] = std::move( *states );
        hours.mass_ratio[b] = bodies[b]->gm.value_or( 0.0 ) / gm_earth;
    }
    return [held = std::make_shared< const Hours >( std::move( hours ) )]( const Tdb& t ) { return held->at( t ); };
}

} // namespace lunorbit::estimation
