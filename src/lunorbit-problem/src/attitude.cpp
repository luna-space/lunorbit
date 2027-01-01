// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Compiled once (ADR-0033): the definitions declared in lunorbit/problem/host/attitude.hpp.
#include "lunorbit/problem/host/attitude.hpp"

namespace lunorbit::problem
{

std::expected< AttitudeProblem, Error > attitude_problem( const AttitudeSetup& s )
{
    namespace impl = detail::attitude_impl;
    auto data = impl::data_of( s );
    if ( !data )
    {
        return std::unexpected{ data.error() };
    }
    const std::shared_ptr< impl::Data > d = *data;
    const impl::Guess guess = impl::first_guess( *d );
    SparseProblem p;
    for ( std::size_t k = 0; k < d->count(); ++k )
    {
        for ( const char* name : { "w", "x", "y", "z" } )
        {
            p.variables.push_back( Variable{ .name = std::format( "q[{}].{}", k, name ) } );
        }
        for ( const char* name : { "omega.x", "omega.y", "omega.z", "alpha.x", "alpha.y", "alpha.z" } )
        {
            p.variables.push_back( Variable{ .name = std::format( "{}[{}]", name, k ), .lower = -1.0, .upper = 1.0 } );
        }
    }
    p.variables.push_back( Variable{ .name = "rho" } );
    for ( std::size_t k = 0; d->coasting && k < d->count(); ++k ) // (19)
    {
        for ( int j = 0; j < 2; ++j )
        {
            p.variables.push_back(
                Variable{ .name = std::format( "slack[{}][{}]", k, j ), .lower = -1.0, .upper = 1.0 } );
        }
    }
    for ( std::size_t i = 0; i < d->intervals(); ++i )
    {
        for ( const char* rule : { "simpson", "hermite" } )
        {
            for ( int c = 0; c < 7; ++c )
            {
                p.constraints.push_back(
                    Constraint{ .name = std::format( "{}[{}][{}]", rule, i, c ), .target = 0.0, .tolerance = 1e-10 } );
            }
        }
    }
    for ( std::size_t k = 0; k < d->count(); ++k )
    {
        for ( int j = 0; j < 2; ++j )
        {
            p.constraints.push_back(
                Constraint{ .name = std::format( "pointing[{}][{}]", k, j ), .target = 0.0, .tolerance = 1e-9 } );
        }
    }
    p.constraints.push_back( Constraint{ .name = "norm", .target = 1.0, .tolerance = 1e-12 } );
    const std::shared_ptr< const impl::Data > c = d;
    p.objective = [c]( const Eigen::VectorXd& z ) -> std::expected< ObjectiveValue, Error >
    { return impl::objective( *c, z ); };
    p.values = [c]( const Eigen::VectorXd& z ) -> std::expected< Eigen::VectorXd, lunopt::Error >
    { return impl::constraints( *c, z ); };
    p.derivatives = [c]( const Eigen::VectorXd& z ) -> std::expected< SparseEvaluation, Error >
    { return SparseEvaluation{ .g = impl::constraints( *c, z ), .jacobian = impl::jacobian( *c, z ) }; };
    p.hessian = [c]( const Eigen::VectorXd& z, double sigma,
                     const Eigen::VectorXd& y ) -> std::expected< SparseMatrix, Error >
    { return impl::hessian( *c, z, sigma, y ); };
    return AttitudeProblem{ .problem = std::move( p ),
                            .z = guess.z,
                            .data = c,
                            .guess_rate = guess.rate,
                            .guess_acceleration = guess.acceleration };
}

SqpOptions attitude_options()
{
    return SqpOptions{ .optimality = 1e-6, .objective_scale = 1.0, .negligible = 1e-9 };
}

AttitudeResult attitude_result( const AttitudeProblem& start, SqpResult r )
{
    namespace impl = detail::attitude_impl;
    const impl::Data& d = *start.data;
    AttitudeResult out = impl::result_of( d, r.z );
    out.infeasibility = impl::violation( start.problem, r.residual );
    out.demand = impl::demand_of( d );
    out.sqp = std::move( r );
    out.guess_power = impl::power( d, start.z );
    out.guess_rate = start.guess_rate;
    out.guess_acceleration = start.guess_acceleration;
    return out;
}

std::expected< AttitudeResult, Error > attitude_over_revolution( const AttitudeSetup& s, const SqpOptions& options )
{
    namespace impl = detail::attitude_impl;
    auto start = attitude_problem( s );
    if ( !start )
    {
        return std::unexpected{ start.error() };
    }
    // (38): what no attitude can follow is answered at once, at the first guess, with the solver's "infeasible".
    const AttitudeDemand demand = impl::demand_of( *start->data );
    if ( demand.rate > s.refusal * demand.available )
    {
        const auto f = start->problem.objective( start->z );
        const auto g = start->problem.values( start->z );
        if ( !f || !g )
        {
            return std::unexpected{ f ? g.error() : f.error() };
        }
        SqpResult refused{
            .z = start->z, .f = f->f, .g = *g, .residual = *g, .evaluations = 1, .stop = SqpStop::Infeasible
        };
        for ( std::size_t i = 0; i < start->problem.constraints.size(); ++i )
        {
            refused.residual[static_cast< Eigen::Index >( i )] -= start->problem.constraints[i].target;
        }
        AttitudeResult out = attitude_result( *start, std::move( refused ) );
        out.refused = true;
        return out;
    }
    auto r = minimise_sparse( start->problem, start->z, options );
    if ( !r )
    {
        return std::unexpected{ r.error() };
    }
    return attitude_result( *start, std::move( *r ) );
}

} // namespace lunorbit::problem
