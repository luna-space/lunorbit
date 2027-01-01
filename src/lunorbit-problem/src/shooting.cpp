// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Compiled once (ADR-0033): the definitions declared in lunorbit/problem/host/shooting.hpp.
#include "lunorbit/problem/host/shooting.hpp"

namespace lunorbit::problem
{

SparseProblem shooting_problem( const std::shared_ptr< const detail::shooting_impl::Data >& d )
{
    namespace impl = detail::shooting_impl;
    SparseProblem p;
    for ( std::size_t j = 0; j < d->nodes(); ++j )
    {
        for ( int c = 0; c < 4; ++c )
        {
            p.variables.push_back( Variable{ .name = std::format( "w[{}][{}]", j, c ) } );
        }
    }
    for ( std::size_t k = 1; k <= d->segments(); ++k )
    {
        for ( const char* name : { "p", "f", "g", "h", "k", "m" } )
        {
            p.variables.push_back( Variable{ .name = std::format( "y[{}].{}", k, name ) } );
        }
    }
    p.variables.push_back( Variable{ .name = "duration", .scale = 86400.0, .lower = 3600.0 } );
    for ( std::size_t k = 0; k < d->segments(); ++k )
    {
        for ( int c = 0; c < 6; ++c )
        {
            p.constraints.push_back(
                Constraint{ .name = std::format( "continuity[{}][{}]", k, c ), .target = 0.0, .tolerance = 1e-10 } );
        }
    }
    const std::vector< Constraint > targets = target_constraints( d->setup.transfer.target );
    p.constraints.insert( p.constraints.end(), targets.begin(), targets.end() );
    const Eigen::Index measured = d->duration();
    p.objective = [measured]( const Eigen::VectorXd& z ) -> std::expected< ObjectiveValue, Error >
    {
        ObjectiveValue out{ .f = z[measured], .gradient = Eigen::VectorXd::Zero( z.size() ) };
        out.gradient[measured] = 1.0;
        return out;
    };
    p.values = [d]( const Eigen::VectorXd& z ) { return lunopt::with_error( impl::constraints( *d, z ) ); };
    p.derivatives = [d]( const Eigen::VectorXd& z ) { return impl::derivatives( *d, z ); };
    p.hessian = [d]( const Eigen::VectorXd& z, double, const Eigen::VectorXd& y ) { return impl::hessian( *d, z, y ); };
    return p;
}

std::expected< ShootingStart, Error > shooting_start( const ShootingSetup& s )
{
    if ( s.transfer.start || has_ranges( s.transfer.target ) || !s.transfer.path.empty() )
    {
        return std::unexpected{ detail::shooting_impl::error(
            "a start given by its elements, a range at the target or path constraints: the collocation's (spec 0028 "
            "(56), (58), (82))" ) };
    }
    if ( dynamics::detail::averaged_impl::timed( s.transfer.model ) )
    {
        return std::unexpected{ detail::shooting_impl::error(
            "a model with the Sun, the Moon or eclipses: the collocation's for now (spec 0028 revisions 23, 24)" ) };
    }
    auto data = detail::shooting_impl::data_of( s );
    if ( !data )
    {
        return std::unexpected{ data.error() };
    }
    auto z = detail::shooting_impl::start( **data );
    if ( !z )
    {
        return std::unexpected{ z.error() };
    }
    return ShootingStart{ .data = *data, .z = std::move( *z ) };
}

ShootingResult shooting_result( const detail::shooting_impl::Data& d, SqpResult sqp )
{
    ShootingResult out;
    for ( std::size_t j = 0; j < d.nodes(); ++j )
    {
        const Vec< double, 4 > w = sqp.z.segment< 4 >( detail::shooting_impl::Data::w( j ) );
        out.nodes.push_back( detail::collocation_impl::on_sphere( d.centres[j], d.bases[j], w ) );
    }
    for ( std::size_t k = 0; k <= d.segments(); ++k )
    {
        dynamics::AveragedState< double > x = d.start_of( sqp.z, k );
        x[0] *= d.p0;
        x[5] *= d.m0;
        out.states.push_back( x );
    }
    const auto& end = out.states.back();
    out.outcome = TransferOutcome{ .duration = sqp.z[d.duration()],
                                   .end = end,
                                   .propellant = d.m0 - end[5],
                                   .delta_v = d.setup.transfer.model.exhaust * std::log( d.m0 / end[5] ) };
    out.sqp = std::move( sqp );
    return out;
}

std::expected< ShootingResult, Error > shot_transfer( const ShootingSetup& s, const SqpOptions& options )
{
    auto start = shooting_start( s );
    if ( !start )
    {
        return std::unexpected{ start.error() };
    }
    auto r = minimise_sparse( shooting_problem( start->data ), start->z, options );
    if ( !r )
    {
        return std::unexpected{ r.error() };
    }
    return shooting_result( *start->data, std::move( *r ) );
}

} // namespace lunorbit::problem
