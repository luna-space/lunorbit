// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Compiled once (ADR-0033): the definitions declared in lunorbit/problem/host/collocation.hpp.
#include "lunorbit/problem/host/collocation.hpp"

namespace lunorbit::problem
{

std::expected< dynamics::AveragedState< double >, Error > law_end(
    const TransferSetup& s, const std::vector< dynamics::Costates< double > >& nodes, double duration,
    const std::vector< double >& fractions )
{
    if ( nodes.size() < 2 || ( fractions.size() > 1 && fractions.size() != nodes.size() ) )
    {
        return std::unexpected{ detail::collocation_impl::error(
            "a law of at least two nodes, and one fraction or one per node" ) };
    }
    const auto fraction = [&]( std::size_t j ) { return fractions.size() == 1 ? fractions.front() : fractions[j]; };
    dynamics::AveragedState< double > x = s.x0;
    const auto last = static_cast< double >( nodes.size() - 1 );
    for ( std::size_t j = 0; j + 1 < nodes.size(); ++j )
    {
        const bool switched = !fractions.empty();
        const detail::transfer_impl::Piece< double > piece{ .model = &s.model,
                                                            .a = nodes[j],
                                                            .b = nodes[j + 1],
                                                            .s_a = static_cast< double >( j ) / last,
                                                            .s_b = static_cast< double >( j + 1 ) / last,
                                                            .duration = duration,
                                                            .switched = switched,
                                                            .fraction_a = switched ? fraction( j ) : 1.0,
                                                            .fraction_b = switched ? fraction( j + 1 ) : 1.0 };
        auto arc = dynamics::integrate( piece, piece.s_a, x, piece.s_b, s.integration );
        if ( !arc )
        {
            return std::unexpected{ arc.error() };
        }
        x = arc->end.x;
    }
    return x;
}

std::expected< std::vector< dynamics::AveragedState< double > >, Error > law_states(
    const TransferSetup& s, const std::vector< dynamics::Costates< double > >& nodes, double duration, double start,
    const std::vector< double >& times, const std::vector< double >& fractions )
{
    const bool ordered = std::ranges::is_sorted( times ) && !times.empty() && times.front() >= start &&
                         times.back() <= duration * ( 1.0 + 1e-12 );
    if ( nodes.size() < 2 || !( duration > 0.0 ) || !( start >= 0.0 ) || !ordered ||
         ( fractions.size() > 1 && fractions.size() != nodes.size() ) )
    {
        return std::unexpected{ detail::collocation_impl::error(
            "a law of at least two nodes and a duration, a start within it, times increasing from the start to the "
            "duration, and one fraction or one per node" ) };
    }
    const auto fraction = [&]( std::size_t j ) { return fractions.size() == 1 ? fractions.front() : fractions[j]; };
    const bool switched = !fractions.empty();
    const auto last = static_cast< double >( nodes.size() - 1 );
    std::vector< dynamics::AveragedState< double > > out;
    dynamics::AveragedState< double > x = s.x0;
    double from = start / duration;
    std::size_t next = 0;
    for ( std::size_t j = 0; j + 1 < nodes.size() && next < times.size(); ++j )
    {
        const detail::transfer_impl::Piece< double > piece{ .model = &s.model,
                                                            .a = nodes[j],
                                                            .b = nodes[j + 1],
                                                            .s_a = static_cast< double >( j ) / last,
                                                            .s_b = static_cast< double >( j + 1 ) / last,
                                                            .duration = duration,
                                                            .switched = switched,
                                                            .fraction_a = switched ? fraction( j ) : 1.0,
                                                            .fraction_b = switched ? fraction( j + 1 ) : 1.0 };
        const double to = std::min( piece.s_b, times.back() / duration );
        if ( !( to > from ) )
        {
            continue;
        }
        auto arc = dynamics::integrate( piece, from, x, to, s.integration );
        if ( !arc )
        {
            return std::unexpected{ arc.error() };
        }
        while ( next < times.size() && times[next] / duration <= to )
        {
            auto at = arc->state( std::max( times[next] / duration, from ) );
            if ( !at )
            {
                return std::unexpected{ at.error() };
            }
            out.push_back( *at );
            ++next;
        }
        x = arc->end.x;
        from = to;
    }
    while ( out.size() < times.size() ) // times at the start itself
    {
        out.push_back( x );
    }
    return out;
}

SparseProblem collocation_problem( const std::shared_ptr< const detail::collocation_impl::Data >& d )
{
    namespace impl = detail::collocation_impl;
    SparseProblem p;
    for ( std::size_t k = 1; k < d->points(); ++k )
    {
        for ( const char* name : { "p", "f", "g", "h", "k", "m" } )
        {
            p.variables.push_back( Variable{ .name = std::format( "y[{}].{}", k, name ) } );
        }
    }
    for ( std::size_t j = 0; j < d->nodes(); ++j )
    {
        for ( int c = 0; c < 4; ++c )
        {
            p.variables.push_back( Variable{ .name = std::format( "w[{}][{}]", j, c ) } );
        }
    }
    for ( std::size_t j = 0; j < d->fractions; ++j )
    {
        p.variables.push_back(
            Variable{ .name = std::format( "fraction[{}]", j ),
                      .lower = d->setup.transfer.fraction_min,
                      .upper = d->setup.transfer.fraction_max } );
    }
    p.variables.push_back( Variable{ .name = "duration", .scale = 86400.0, .lower = 3600.0 } );
    for ( const char* name : { "p", "f", "g", "h", "k", "m" } )
    {
        if ( d->starts > 0 ) // (56): point 0's state
        {
            p.variables.push_back( Variable{ .name = std::format( "y[0].{}", name ) } );
        }
    }
    for ( std::size_t i = 0; i < d->intervals(); ++i )
    {
        for ( const char* rule : { "simpson", "hermite" } )
        {
            for ( int c = 0; c < 6; ++c )
            {
                p.constraints.push_back(
                    Constraint{ .name = std::format( "{}[{}][{}]", rule, i, c ), .target = 0.0, .tolerance = 1e-10 } );
            }
        }
    }
    const std::vector< Constraint > targets = target_constraints( d->setup.transfer.target );
    p.constraints.insert( p.constraints.end(), targets.begin(), targets.end() );
    if ( d->timed() )
    {
        p.constraints.push_back(
            Constraint{ .name = "duration", .target = d->setup.transfer.duration, .tolerance = 1e-3 } );
    }
    if ( const auto& given = d->setup.transfer.start; d->starts > 0 && given ) // (56): named start.*, then the mass
    {
        for ( Constraint c : target_constraints( *given ) )
        {
            c.name = "start." + c.name;
            p.constraints.push_back( c );
        }
        p.constraints.push_back( Constraint{ .name = "start.m", .target = 1.0, .tolerance = 1e-12 } );
    }
    impl::add_path_rows( *d, p );
    impl::add_slacks_and_lifts( *d, p );
    // (21) the least time, or (38) the most final mass (its scaled value at the last point).
    const Eigen::Index measured = d->timed() ? d->state( d->points() - 1 ) + 5 : d->duration();
    const double sign = d->timed() ? -1.0 : 1.0;
    p.objective = [measured, sign]( const Eigen::VectorXd& z ) -> std::expected< ObjectiveValue, Error >
    {
        ObjectiveValue out{ .f = sign * z[measured], .gradient = Eigen::VectorXd::Zero( z.size() ) };
        out.gradient[measured] = sign;
        return out;
    };
    p.values = [d]( const Eigen::VectorXd& z ) -> std::expected< Eigen::VectorXd, lunopt::Error >
    {
        const impl::Unpacked u = impl::unpack( *d, z );
        return impl::constraints( *d, u, impl::rates( *d, u ) );
    };
    p.derivatives = [d]( const Eigen::VectorXd& z ) { return impl::derivatives_of( *d, z ); };
    p.hessian = [d]( const Eigen::VectorXd& z, double, const Eigen::VectorXd& y )
    { return impl::hessian_of( *d, z, y ); };
    return p;
}

std::expected< CollocationStart, Error > collocation_start( const CollocationSetup& given )
{
    namespace impl = detail::collocation_impl;
    const auto turned = impl::turned_start( given );
    if ( !turned )
    {
        return std::unexpected{ turned.error() };
    }
    const CollocationSetup& s = *turned;
    const Eigen::VectorXd guess = transfer_guess( impl::guess_transfer( s.transfer ) );
    auto data = impl::start_data( s, guess );
    if ( !data )
    {
        return std::unexpected{ data.error() };
    }
    const impl::Data& d = **data;
    const bool warm = !s.guess_nodes.empty();
    const double duration = warm && !d.timed() && s.guess_duration > 0.0 ? s.guess_duration : guess[guess.size() - 1];
    Eigen::VectorXd z = Eigen::VectorXd::Zero( d.unknowns() );
    z[d.duration()] = duration;
    // (36), (42): the free fractions of the first guess.
    const std::vector< double > phi = impl::start_fractions( s, d, duration );
    for ( std::size_t j = 0; j < d.fractions; ++j )
    {
        z[d.fraction( j )] = phi[j];
    }
    dynamics::AveragedState< double > x = s.transfer.x0;
    const auto last = static_cast< double >( d.nodes() - 1 );
    for ( std::size_t k = 1; k < d.points(); ++k )
    {
        const auto [j, theta] = d.segment( k - 1 );
        (void)theta;
        const detail::transfer_impl::Piece< double > piece{ .model = &s.transfer.model,
                                                            .a = d.centres[j],
                                                            .b = d.centres[j + 1],
                                                            .s_a = static_cast< double >( j ) / last,
                                                            .s_b = static_cast< double >( j + 1 ) / last,
                                                            .duration = duration,
                                                            .switched = d.fractions > 0,
                                                            .fraction_a = phi[j],
                                                            .fraction_b = phi[j + 1] };
        const double s_from = 0.5 * static_cast< double >( k - 1 ) * d.h();
        const double s_to = 0.5 * static_cast< double >( k ) * d.h();
        auto arc = dynamics::integrate( piece, s_from, x, s_to, s.transfer.integration );
        if ( !arc )
        {
            return std::unexpected{ arc.error() };
        }
        x = arc->end.x;
        dynamics::AveragedState< double > y = x;
        y[0] /= d.p0;
        y[5] /= d.m0;
        z.segment< 6 >( d.state( k ) ) = y;
    }
    if ( d.starts > 0 ) // (56): point 0's unknowns, the (turned) start
    {
        z.segment< 6 >( d.state( 0 ) ) = d.start();
    }
    impl::set_lifts( d, z ); // spec 0029 (35)
    if ( !d.slacks.empty() ) // (58): each slack its row's value at the first guess, within its range
    {
        const impl::Unpacked u = impl::unpack( d, z );
        const Eigen::VectorXd g = impl::constraints( d, u, impl::rates( d, u ) );
        for ( std::size_t j = 0; j < d.slacks.size(); ++j )
        {
            const BoundaryRange& r = d.slacks[j];
            z[d.slack( j )] = std::clamp( g[static_cast< Eigen::Index >( r.row )] + u.slacks[j], r.lower, r.upper );
        }
    }
    return CollocationStart{ .data = *data, .z = std::move( z ) };
}

CollocationResult collocation_result( const detail::collocation_impl::Data& d, SqpResult sqp )
{
    namespace impl = detail::collocation_impl;
    const impl::Unpacked u = impl::unpack( d, sqp.z );
    CollocationResult out{ .sqp = std::move( sqp ) };
    for ( const auto& y : u.y )
    {
        dynamics::AveragedState< double > x = y;
        x[0] *= d.p0;
        x[5] *= d.m0;
        out.states.push_back( x );
    }
    for ( const auto& n : u.nodes )
    {
        out.nodes.push_back( n.value );
    }
    for ( std::size_t j = 0; j < d.fractions; ++j )
    {
        out.fractions.push_back( out.sqp.z[d.fraction( j )] );
    }
    const auto& end = out.states.back();
    out.outcome = TransferOutcome{ .duration = u.duration,
                                   .end = end,
                                   .propellant = d.m0 - end[5],
                                   .delta_v = d.setup.transfer.model.exhaust * std::log( d.m0 / end[5] ) };
    out.path_excursions = impl::path_excursions( d, u );
    for ( const PathConstraint& c : d.setup.transfer.path ) // (91)
    {
        out.places.push_back( impl::places_of( c ) );
    }
    return out;
}

std::expected< PlacesRefined, Error > refine_places(
    std::shared_ptr< const detail::collocation_impl::Data > data, SqpResult sqp, const SqpOptions& options,
    std::size_t rounds, std::chrono::steady_clock::time_point since )
{
    namespace impl = detail::collocation_impl;
    PlacesRefined out{ .data = std::move( data ), .sqp = std::move( sqp ) };
    while ( out.rounds < rounds && out.sqp.met )
    {
        const auto wanted = impl::wanted_places( *out.data, impl::unpack( *out.data, out.sqp.z ) );
        CollocationSetup next = out.data->setup;
        bool added = false;
        for ( std::size_t c = 0; c < wanted.size(); ++c )
        {
            auto& places = next.transfer.path[c].places;
            places.insert( places.end(), wanted[c].begin(), wanted[c].end() );
            added = added || !wanted[c].empty();
        }
        if ( !added )
        {
            break;
        }
        auto more = impl::data_of( next, out.data->centres );
        if ( !more )
        {
            return std::unexpected{ more.error() };
        }
        SqpOptions round = options;
        round.max_seconds =
            options.max_seconds - std::chrono::duration< double >( std::chrono::steady_clock::now() - since ).count();
        auto again =
            minimise_sparse( collocation_problem( *more ), impl::with_places( *out.data, **more, out.sqp.z ), round );
        if ( !again )
        {
            return std::unexpected{ again.error() };
        }
        again->iterations += out.sqp.iterations;
        again->evaluations += out.sqp.evaluations;
        again->history.insert( again->history.begin(), out.sqp.history.begin(), out.sqp.history.end() );
        out.sqp = std::move( *again );
        out.data = *more;
        ++out.rounds;
    }
    return out;
}

std::expected< CollocationResult, Error > collocated_transfer( const CollocationSetup& s, const SqpOptions& options )
{
    const auto since = std::chrono::steady_clock::now();
    auto start = collocation_start( s );
    if ( !start )
    {
        return std::unexpected{ start.error() };
    }
    auto r = minimise_sparse( collocation_problem( start->data ), start->z, options );
    if ( !r )
    {
        return std::unexpected{ r.error() };
    }
    auto refined = refine_places( start->data, std::move( *r ), options, s.place_rounds, since );
    if ( !refined )
    {
        return std::unexpected{ refined.error() };
    }
    CollocationResult out = collocation_result( *refined->data, std::move( refined->sqp ) );
    out.place_rounds = refined->rounds;
    return out;
}

std::expected< CollocationSensitivity, Error > collocation_sensitivity(
    const CollocationSetup& s, const CollocationResult& r )
{
    namespace impl = detail::collocation_impl;
    if ( s.transfer.start )
    {
        return std::unexpected{ impl::error(
            "the sensitivity of a start given by its elements: not yet (spec 0028 (56))" ) };
    }
    if ( !s.transfer.path.empty() )
    {
        return std::unexpected{ impl::error( "the sensitivity with path constraints: not yet (spec 0028 (82))" ) };
    }

    auto data = impl::start_data( s, transfer_guess( s.transfer ) );
    if ( !data )
    {
        return std::unexpected{ data.error() };
    }
    const impl::Data& d = **data;
    const Eigen::VectorXd& z = r.sqp.z;
    const Eigen::VectorXd& lambda = r.sqp.multipliers;
    if ( z.size() != d.unknowns() || lambda.size() != d.equations() )
    {
        return std::unexpected{ impl::error( "the sensitivity of an optimum of this setup" ) };
    }
    const SparseProblem p = collocation_problem( *data );
    const auto at = p.derivatives( z );
    const auto w = at ? p.hessian( z, 1.0, lambda ) : std::unexpected{ at.error() };
    if ( !w )
    {
        return std::unexpected{ w.error() };
    }
    std::vector< Eigen::Index > held;
    for ( std::size_t j = 0; j < d.fractions; ++j )
    {
        const double v = z[d.fraction( j )];
        const auto& t = d.setup.transfer;
        if ( v <= t.fraction_min + 1e-9 || v >= t.fraction_max - 1e-9 )
        {
            held.push_back( d.fraction( j ) );
        }
    }
    const SparseMatrix k = impl::kkt_matrix( *w, at->jacobian, held );
    Eigen::MatrixXd rhs = Eigen::MatrixXd::Zero( k.rows(), CollocationSensitivity::parameters );
    for ( int q = 0; q < CollocationSensitivity::parameters; ++q )
    {
        auto partial = impl::parameter_partials( d, z, lambda, q );
        if ( !partial )
        {
            return std::unexpected{ partial.error() };
        }
        rhs.col( q ).head( partial->size() ) = -*partial;
    }
    Eigen::SparseLU< SparseMatrix, Eigen::COLAMDOrdering< int > > lu;
    lu.compute( k );
    if ( lu.info() != Eigen::Success )
    {
        return std::unexpected{ impl::error( "the KKT system at the optimum is singular" ) };
    }
    const Eigen::MatrixXd x = lu.solve( rhs );
    CollocationSensitivity out;
    out.residual = ( k * x - rhs ).norm() / std::max( rhs.norm(), 1e-300 );
    const impl::Unpacked u = impl::unpack( d, z );
    for ( std::size_t j = 0; j < d.nodes(); ++j )
    {
        out.nodes.emplace_back( u.nodes[j].first * x.middleRows< 4 >( d.w( j ) ) );
    }
    out.duration = x.row( d.duration() );
    for ( std::size_t j = 0; j < d.fractions; ++j )
    {
        out.fractions.emplace_back( x.row( d.fraction( j ) ) );
    }
    Eigen::Matrix< double, 6, CollocationSensitivity::parameters > start =
        Eigen::Matrix< double, 6, CollocationSensitivity::parameters >::Zero();
    start.leftCols< 6 >().setIdentity();
    out.states.push_back( start );
    for ( std::size_t i = 1; i < d.points(); ++i )
    {
        Eigen::Matrix< double, 6, CollocationSensitivity::parameters > y = x.middleRows< 6 >( d.state( i ) );
        y.row( 0 ) *= d.p0;
        y.row( 5 ) *= d.m0;
        out.states.push_back( y );
    }
    return out;
}

} // namespace lunorbit::problem
