// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Compiled once (ADR-0033): the definitions declared in lunorbit/problem/host/design_law.hpp.
#include "lunorbit/problem/host/design_law.hpp"

namespace lunorbit::problem
{

std::expected< DesignLaw, Error > design_law(
    const TransferSetup& setup, std::span< const dynamics::Costates< double > > nodes,
    std::span< const double > fractions, double duration, const config::Ref< dynamics::UniverseAxes >& axes, bool free )
{
    using namespace detail::design_law_impl;
    if ( auto e = refused( setup ) )
    {
        return std::unexpected{ std::move( *e ) };
    }
    if ( nodes.size() < 2 )
    {
        return std::unexpected{ error(
            std::format( "a costates law has two nodes or more; the design has {}", nodes.size() ) ) };
    }
    if ( !( duration > 0.0 ) )
    {
        return std::unexpected{ error( "a design without a duration" ) };
    }
    DesignLaw out{ .law = { .axes = axes, .nodes = {} },
                   .duration = duration,
                   .fraction = setup.model.fraction,
                   .eclipses = setup.model.eclipses };
    if ( setup.fraction == FractionForm::One )
    {
        if ( fractions.size() != 1 )
        {
            return std::unexpected{ error( std::format( "a design of one free fraction with {}", fractions.size() ) ) };
        }
        out.fraction = fractions[0];
    }
    for ( const dynamics::Costates< double >& n : nodes )
    {
        out.law.nodes.push_back( dynamics::CostateNode{ .value = n, .free = free } );
    }
    return out;
}

std::expected< DesignLaw, Error > design_law(
    const TransferSetup& setup, const CollocationResult& result, const config::Ref< dynamics::UniverseAxes >& axes,
    bool free )
{
    return design_law( setup, result.nodes, result.fractions, result.outcome.duration, axes, free );
}

} // namespace lunorbit::problem
