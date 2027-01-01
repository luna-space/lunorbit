// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Compiled once (ADR-0033): the definitions declared in lunorbit/problem/host/samples.hpp.
#include "lunorbit/problem/host/samples.hpp"

namespace lunorbit::problem
{

TransferSetup sample_setup( const TransferSetup& s, const FlightSample& sample )
{
    TransferSetup out = s;
    out.model.thrust *= sample.spacecraft.thrust;
    out.model.exhaust *= sample.spacecraft.exhaust;
    out.model.pointing_r = sample.spacecraft.pointing[0];
    out.model.pointing_t = sample.spacecraft.pointing[1];
    out.model.pointing_n = sample.spacecraft.pointing[2];
    out.x0[5] = sample.mass;
    return out;
}

std::expected< SampleBatchOf, Error > sample_batch(
    const dynamics::Model& model, const TransferSetup& s, const std::vector< dynamics::Costates< double > >& nodes,
    double duration, const time_frames::Epoch< time_frames::TimeScale::TDB >& t0,
    std::span< const FlightSample > samples, const std::vector< double >& fractions, unsigned threads )
{
    if ( const auto refused = detail::transfer_impl::shadow_refused( model.dynamics(), s ) )
    {
        return std::unexpected{ *refused };
    }
    const auto law = law_in_time( nodes, duration, t0, fractions );
    if ( !law )
    {
        return std::unexpected{ law.error() };
    }
    const std::size_t n = samples.size();
    SampleBatchOf out{ .batch = dynamics::SampleBatch{ .law_epochs = law->epochs,
                                                       .law_values = law->values,
                                                       .law_fractions = law->fractions,
                                                       .mu = s.model.mu,
                                                       .t0 = t0,
                                                       .flights = std::vector< dynamics::SampleFlight >( n ),
                                                       .switch_epochs = {},
                                                       .switch_entries = {} },
                       .masses = std::vector< double >( n, 0.0 ),
                       .refused = std::vector< std::optional< Error > >( n ) };
    std::vector< std::optional< dynamics::SwitchTable > > tables( n );
    const auto prepare = [&]( std::size_t k )
    {
        const FlightSample& sample = samples[k];
        dynamics::SampleFlight& flight = out.batch.flights[k];
        flight.x0 = sample.x0;
        flight.mass = sample.mass; // a refused sample: no thrust, no flight (its end t0)
        flight.end = t0;
        const auto stop = time_frames::Duration::nearest( sample.until );
        if ( std::isnan( sample.until ) || sample.until < 0.0 || sample.until > duration || !stop )
        {
            out.refused[k] = detail::transfer_impl::error(
                std::format( "the flight's stop {} s outside the law's {} s", sample.until, duration ) );
            return;
        }
        const TransferSetup own = sample_setup( s, sample );
        auto table = detail::transfer_impl::flight_switch( own, *law, t0 );
        if ( !table )
        {
            out.refused[k] = table.error();
            return;
        }
        const time_frames::Epoch< time_frames::TimeScale::TDB > end =
            sample.until > 0.0 ? t0 + *stop : law->epochs.back();
        const double flow = std::min( own.model.fraction, 1.0 ) * own.model.thrust / own.model.exhaust;
        // The design's mass at the end: linear at a constant fraction, the averaged arc's where it varies (36).
        if ( law->fractions.empty() )
        {
            out.masses[k] = own.x0[5] - flow * ( end - t0 ).to_seconds();
        }
        else
        {
            const auto arc = dynamics::propagate_averaged( own.model, *law, t0, own.x0, end, own.integration );
            if ( !arc )
            {
                out.refused[k] = arc.error();
                return;
            }
            out.masses[k] = arc->end()[5];
        }
        tables[k] = std::move( *table );
        flight.thrust = own.model.thrust;
        flight.flow = flow;
        flight.mass = own.x0[5];
        flight.end = end;
        flight.model = own.model;
    };
    const std::size_t workers = std::min< std::size_t >(
        threads > 0 ? threads : std::max( 1U, std::thread::hardware_concurrency() ), std::max< std::size_t >( n, 1 ) );
    {
        std::vector< std::jthread > pool;
        for ( std::size_t w = 1; w < workers; ++w )
        {
            pool.emplace_back(
                [&, w]
                {
                    for ( std::size_t k = w; k < n; k += workers )
                    {
                        prepare( k );
                    }
                } );
        }
        for ( std::size_t k = 0; k < n; k += workers )
        {
            prepare( k );
        }
    }
    for ( std::size_t k = 0; k < n; ++k )
    {
        const std::optional< dynamics::SwitchTable >& found = tables[k];
        if ( !found.has_value() )
        {
            continue;
        }
        const dynamics::SwitchTable& table = *found;
        dynamics::SampleFlight& flight = out.batch.flights[k];
        flight.first = static_cast< std::uint32_t >( out.batch.switch_entries.size() );
        flight.count = static_cast< std::uint32_t >( table.entries.size() );
        out.batch.switch_epochs.insert( out.batch.switch_epochs.end(), table.epochs.begin(), table.epochs.end() );
        out.batch.switch_entries.insert( out.batch.switch_entries.end(), table.entries.begin(), table.entries.end() );
    }
    return out;
}

} // namespace lunorbit::problem
