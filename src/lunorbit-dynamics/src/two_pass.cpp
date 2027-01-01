// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Compiled once (ADR-0033): the definitions declared in lunorbit/dynamics/host/two_pass.hpp.
#include "lunorbit/dynamics/host/two_pass.hpp"

namespace lunorbit::dynamics
{

std::expected< TwoPassArc, Error > propagate_two_pass(
    const Model& model, const time_frames::Epoch< time_frames::TimeScale::TDB >& t0, const Vec6d& x0,
    std::span< const double > p, const time_frames::Epoch< time_frames::TimeScale::TDB >& t1,
    const TwoPassOptions& options )
{
    using namespace detail::two_pass_impl;
    if ( const auto ok = check_parameters( model, p ); !ok )
    {
        return std::unexpected{ ok.error() };
    }
    const auto f = model.dynamics( p );
    if ( !f )
    {
        return std::unexpected{ f.error() };
    }
    if ( options.batch != nullptr )
    {
        if ( const auto ok = check_batch( model, options ); !ok )
        {
            return std::unexpected{ ok.error() };
        }
        const auto tableau = lobatto_tableau( options.nodes );
        if ( !tableau )
        {
            return std::unexpected{ tableau.error() };
        }
        const auto f0 = ( *f )( t0, 0.0, x0 );
        if ( !f0 )
        {
            return std::unexpected{ Error{ .component = "dynamics.two_pass", .message = describe( f0.error() ) } };
        }
        TwoPassArc arc{ .nominal = {}, .p_value = { p.begin(), p.end() }, .f0 = *f0, .run = {} };
        const auto done = with_capacity(
            6 + p.size(),
            [&]< std::size_t C >() { return two_pass_streamed< C >( *f, t0, x0, p, t1, options, *tableau, arc ); } );
        if ( !done )
        {
            return std::unexpected{ done.error() };
        }
        return arc;
    }
    auto nominal = propagate( *f, pass1_settings( options.state ), t0, x0, t1, 0.0, options.state.reserve );
    if ( !nominal )
    {
        return std::unexpected{ nominal.error() };
    }
    if ( nominal->segments.empty() )
    {
        return std::unexpected{ Error{ .component = "dynamics.two_pass", .message = "the arc has no steps" } };
    }
    const auto f0 = ( *f )( t0, 0.0, x0 );
    if ( !f0 )
    {
        return std::unexpected{ Error{ .component = "dynamics.two_pass", .message = describe( f0.error() ) } };
    }
    TwoPassArc arc{ .nominal = std::move( *nominal ), .p_value = { p.begin(), p.end() }, .f0 = *f0, .run = {} };
    const auto run = [&]< std::size_t C >() -> std::expected< void, Error >
    {
        if ( options.method == TwoPassMethod::Lobatto )
        {
            auto r = pass2_lobatto< C >( model, p, arc.nominal, options );
            if ( !r )
            {
                return std::unexpected{ r.error() };
            }
            arc.run = std::move( *r );
            return {};
        }
        auto r = pass2< C >( model, p, arc.nominal, options );
        if ( !r )
        {
            return std::unexpected{ r.error() };
        }
        arc.run = std::move( *r );
        return {};
    };
    const auto done = with_capacity( 6 + p.size(), run );
    if ( !done )
    {
        return std::unexpected{ done.error() };
    }
    return arc;
}

std::expected< void, Error > parameter_jacobians(
    const Model& model, std::span< const double > p,
    std::span< const LobattoNode< time_frames::TimeScale::TDB > > nodes, std::span< const std::size_t > which,
    const std::optional< ParameterMassLine >& line, Eigen::Matrix< double, 3, Eigen::Dynamic >& out )
{
    using namespace detail::two_pass_impl;
    if ( const auto ok = check_parameters( model, p ); !ok )
    {
        return std::unexpected{ ok.error() };
    }
    for ( const std::size_t k : which )
    {
        if ( k >= p.size() )
        {
            return std::unexpected{ Error{
                .component = "dynamics.two_pass",
                .message = std::format( "parameter {} of a model with {} parameters", k, p.size() ) } };
        }
    }
    const auto width = static_cast< Eigen::Index >( which.size() );
    out.resize( 3, static_cast< Eigen::Index >( nodes.size() ) * width );
    return with_capacity(
        6 + p.size(),
        [&]< std::size_t C >() -> std::expected< void, Error >
        {
            using Local = math::Dual< double, math::Static< C > >;
            std::vector< Local > p_local;
            p_local.reserve( p.size() );
            for ( std::size_t j = 0; j < p.size(); ++j )
            {
                p_local.push_back( Local::variable( p[j], 6 + j ) );
            }
            auto f = model.dynamics( std::span< const Local >{ p_local } );
            if ( !f )
            {
                return std::unexpected{ f.error() };
            }
            if ( line )
            {
                f->mass_in_time = true;
                f->mass_start = line->start;
                f->external_rate = true;
                f->mass_rate = line->rate;
            }
            for ( std::size_t i = 0; i < nodes.size(); ++i )
            {
                const auto j = node_jacobian< C >( *f, nodes[i].t_ref, nodes[i].dt, nodes[i].x );
                if ( !j )
                {
                    return std::unexpected{ Error{
                        .component = "dynamics.two_pass",
                        .message = std::format(
                            "node {} ({} + {} s): {}", i, nodes[i].t_ref, nodes[i].dt, describe( j.error() ) ) } };
                }
                for ( Eigen::Index k = 0; k < width; ++k )
                {
                    out.col( static_cast< Eigen::Index >( i ) * width + k ) =
                        j->col( static_cast< Eigen::Index >( 6 + which[static_cast< std::size_t >( k )] ) );
                }
            }
            return {};
        } );
}

} // namespace lunorbit::dynamics
