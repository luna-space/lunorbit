// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Compiled once (ADR-0033): the definitions declared in lunorbit/problem/host/phases.hpp.
#include "lunorbit/problem/host/phases.hpp"

namespace lunorbit::problem
{

SparseProblem phased_problem( const std::shared_ptr< const detail::phases_impl::Phased >& d )
{
    namespace impl = detail::phases_impl;
    SparseProblem p;
    impl::unknowns_and_defects( *d, p );
    const std::vector< Constraint > targets = target_constraints( d->setup.target );
    p.constraints.insert( p.constraints.end(), targets.begin(), targets.end() );
    if ( d->timed() )
    {
        p.constraints.push_back( Constraint{ .name = "duration", .target = d->setup.duration, .tolerance = 1e-3 } );
    }
    for ( const std::size_t q : d->fixed() )
    {
        p.constraints.push_back(
            Constraint{ .name = std::format( "phase[{}].duration", q ),
                        .target = d->setup.phases[q].duration_min,
                        .tolerance = 1e-3 } );
    }
    for ( const std::size_t q : d->joined() )
    {
        p.constraints.push_back(
            Constraint{ .name = std::format( "phase[{}].fraction", q ), .target = 0.0, .tolerance = 1e-9 } );
    }
    // (48): the least total time, or the most final mass (its scaled value at the last point).
    const std::vector< Eigen::Index > measured =
        d->timed() ? std::vector< Eigen::Index >{ d->end() + 5 } : d->durations();
    const double sign = d->timed() ? -1.0 : 1.0;
    p.objective = [measured, sign]( const Eigen::VectorXd& z ) -> std::expected< ObjectiveValue, Error >
    {
        ObjectiveValue out{ .f = 0.0, .gradient = Eigen::VectorXd::Zero( z.size() ) };
        for ( const Eigen::Index i : measured )
        {
            out.f += sign * z[i];
            out.gradient[i] = sign;
        }
        return out;
    };
    p.values = [d]( const Eigen::VectorXd& z ) -> std::expected< Eigen::VectorXd, lunopt::Error >
    {
        const auto u = impl::unpack( *d, z );
        return impl::constraints( *d, u, impl::rates( *d, u ) );
    };
    p.derivatives = [d]( const Eigen::VectorXd& z ) -> std::expected< SparseEvaluation, Error >
    {
        const auto u = impl::unpack( *d, z );
        const auto f = impl::rates( *d, u );
        return SparseEvaluation{ .g = impl::constraints( *d, u, f ), .jacobian = impl::jacobian( *d, u, f ) };
    };
    p.hessian = [d]( const Eigen::VectorXd& z, double,
                     const Eigen::VectorXd& y ) -> std::expected< SparseMatrix, Error >
    { return impl::hessian( *d, impl::unpack( *d, z ), y ); };
    return p;
}

std::expected< PhasedResult, Error > collocated_phases( const PhasedSetup& s, const SqpOptions& options )
{
    namespace impl = detail::phases_impl;
    if ( has_ranges( s.target ) )
    {
        return std::unexpected{ Error{ .component = "problem.phases",
                                       .message = "a range at the target: a lone transfer's (spec 0028 (58))" } };
    }
    auto data = impl::phased_of( s );
    if ( !data )
    {
        return std::unexpected{ data.error() };
    }
    auto z = impl::start( **data );
    if ( !z )
    {
        return std::unexpected{ z.error() };
    }
    auto r = minimise_sparse( phased_problem( *data ), *z, options );
    if ( !r )
    {
        return std::unexpected{ r.error() };
    }
    return impl::result( **data, std::move( *r ) );
}

std::expected< double, Error > node_miss( const TransferSetup& s )
{
    if ( std::isnan( s.target.raan ) || !( s.model.thrust > 0.0 ) )
    {
        return std::unexpected{ detail::phases_impl::error( "the node's miss needs the target's node and a thrust" ) };
    }
    const auto a = detail::phases_impl::arithmetic_of( s );
    return a.route( std::max( a.a0, a.a ), 0.0 ).miss;
}

std::expected< Overshoot, Error > overshoot(
    const TransferSetup& s, std::size_t nodes, double interval, double duration )
{
    namespace impl = detail::phases_impl;
    const auto& t = s.target;
    if ( std::isnan( t.raan ) || t.node_rate == 0.0 || !( s.model.thrust > 0.0 ) || s.model.j2 == 0.0 || nodes < 2 ||
         !( interval > 0.0 ) || !( duration >= 0.0 ) )
    {
        return std::unexpected{ impl::error(
            "an overshoot needs a target plane that drifts (its node given, a node rate), J2, a thrust, a law of at "
            "least two nodes, an interval and a total duration 0 (free) or given" ) };
    }
    const impl::Arithmetic arithmetic = impl::arithmetic_of( s );
    const double low = std::max( arithmetic.a0, t.a );
    const auto hold = [&]( double top )
    {
        if ( duration == 0.0 )
        {
            return 0.0;
        }
        const auto r = arithmetic.route( top, 0.0 );
        return duration - r.up.duration - r.down.duration;
    };
    const auto miss = [&]( double top ) { return arithmetic.route( top, std::max( hold( top ), 0.0 ) ).miss; };
    Overshoot out{ .miss = arithmetic.route( low, 0.0 ).miss };
    const double above = j2_rates( s.model, low + 1.0, 0.0, t.i ).node - t.node_rate;
    if ( out.miss * above >= 0.0 )
    {
        return std::unexpected{ impl::error(
            std::format(
                "no overshoot: the direct transfer arrives {:.4f} deg short of the plane, and the drift above the "
                "target "
                "runs the same way",
                out.miss * 180.0 / std::numbers::pi ) ) };
    }
    // The first top, in steps of 10 km up to 3000 km above, where the miss changes its sign; then bisection.
    double a = low;
    double b = low;
    bool found = false;
    for ( int n = 1; n <= 300 && !found; ++n )
    {
        a = b;
        b = low + 10.0 * n;
        if ( hold( b ) < 0.0 )
        {
            return std::unexpected{ impl::error(
                std::format(
                    "no overshoot within {:.3f} days: up and down take longer than the total", duration / 86400.0 ) ) };
        }
        found = miss( a ) * miss( b ) <= 0.0;
    }
    if ( !found )
    {
        return std::unexpected{ impl::error( "no overshoot within 3000 km above the target closes the node" ) };
    }
    for ( int n = 0; n < 60 && b - a > 1e-6; ++n )
    {
        const double m = 0.5 * ( a + b );
        ( miss( a ) * miss( m ) <= 0.0 ? b : a ) = m;
    }
    out.top = 0.5 * ( a + b );
    out.hold = hold( out.top );
    // The legs: up (Edelbaum's guess to the top, the target's inclination), the coast, down (to the target).
    PhasedSetup& phased = out.setup;
    phased.x0 = s.x0;
    phased.target = t;
    phased.duration = duration;
    phased.integration = s.integration;
    const PhaseSetup up = impl::thrust_phase( s, s.x0, out.top, t.i, 1.0, nodes, interval );
    auto x = impl::guess_end( s, s.x0, up );
    PhaseSetup coast{ .model = s.model, .nodes = 0, .guess_duration = std::max( out.hold, 3600.0 ) };
    coast.model.thrust = 0.0;
    coast.intervals = impl::mesh( 0, coast.guess_duration, interval );
    if ( x && duration > 0.0 )
    {
        x = impl::guess_end( s, *x, coast );
    }
    if ( !x )
    {
        return std::unexpected{ x.error() };
    }
    const PhaseSetup down = impl::thrust_phase( s, *x, t.a, t.i, -1.0, nodes, interval );
    if ( duration > 0.0 )
    {
        phased.phases = { up, coast, down };
        return out;
    }
    const std::size_t k = 2 * nodes - 1;
    PhaseSetup one{ .model = s.model, .nodes = k, .guess_duration = up.guess_duration + down.guess_duration };
    const auto last = static_cast< double >( nodes - 1 );
    for ( std::size_t j = 0; j < k; ++j )
    {
        const double at = one.guess_duration * static_cast< double >( j ) / static_cast< double >( k - 1 );
        const bool rising = at <= up.guess_duration;
        const PhaseSetup& leg = rising ? up : down;
        const double s_leg = rising ? at / up.guess_duration : ( at - up.guess_duration ) / down.guess_duration;
        one.guess_nodes.push_back( leg.guess_nodes[static_cast< std::size_t >( std::lround( s_leg * last ) )] );
    }
    one.intervals = impl::mesh( k, one.guess_duration, interval );
    phased.phases = { one };
    return out;
}

} // namespace lunorbit::problem
