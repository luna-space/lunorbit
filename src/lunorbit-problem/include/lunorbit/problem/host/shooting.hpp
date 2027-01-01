// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Multiple shooting of the averaged transfer (spec 0028 revision 14, (50) to (52)), tier H: the transfer's normalised
// time cut into M = S ( K - 1 ) segments, S to each node interval of the law; the unknowns the nodes' w (the
// stereographic map (20) about the first guess's directions), the scaled state at each segment's end (the last the
// transfer's end) and the duration T; each segment integrated by DOP853 from the state before it (the start for the
// first), its end equal to the next unknown state (the continuity, six a segment); the targets of (14), (40) on the
// last. The Jacobian by forward duals of 15 (the segment's start, its node interval's two nodes' w, T) through each
// segment's integration; the Lagrangian's Hessian exact, by nested duals of 15, the step sequence the primal's. The
// segments over threads, each into its own place: the result does not depend on the number of threads. The fastest
// transfer (the model's fraction) only: a measurement against the collocation (increment 4), as single shooting was
// measured in revision 12.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <expected>
#include <format>
#include <memory>
#include <optional>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#include <Eigen/Core>
#include <Eigen/SparseCore>

#include "lunorbit/dynamics/averaged.hpp"
#include "lunorbit/dynamics/host/integrate.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/problem/host/collocation.hpp"
#include "lunorbit/problem/host/sparse.hpp"
#include "lunorbit/problem/host/sparse_sqp.hpp"
#include "lunorbit/problem/host/transfer.hpp"

namespace lunorbit::problem
{

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
// (50): the transfer of increment 2 (its model, start, target, K nodes and the integration's tolerances, the
// segments'), S segments to each node interval, the threads (0: as many as the hardware has); a warm start (42) as the
// collocation's.
struct ShootingSetup
{
    TransferSetup transfer{};
    std::size_t segments{ 1 };
    unsigned threads{ 0 };
    std::vector< dynamics::Costates< double > > guess_nodes{};
    double guess_duration{ 0.0 };
};

// What the shooting found: the SQP's result, what the transfer reaches, the law's nodes (unit costates at
// s_j = j / ( K - 1 )) and the states at the segments' ends (the start first, unscaled).
struct ShootingResult
{
    SqpResult sqp{};
    TransferOutcome outcome{};
    std::vector< dynamics::Costates< double > > nodes{};
    std::vector< dynamics::AveragedState< double > > states{};
};
// NOLINTEND(readability-redundant-member-init)

namespace detail::shooting_impl
{

using collocation_impl::Basis;
using collocation_impl::Triplets;
using D15 = math::Dual< double, math::Static< 15 > >;
using DD15 = math::Dual< D15, math::Static< 15 > >;

[[nodiscard]] inline Error error( std::string message )
{
    return Error{ .component = "problem.shooting", .message = std::move( message ) };
}

// The problem's data and its layout: the nodes' w first, then the states at the segments' ends, then T; the
// continuity's rows segment by segment, then the targets.
// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
struct Data
{
    ShootingSetup setup{};
    double p0{ 1.0 };
    double m0{ 1.0 };
    std::size_t targets{ 0 };
    std::vector< dynamics::Costates< double > > centres{};
    std::vector< Basis > bases{};

    [[nodiscard]] std::size_t nodes() const noexcept { return setup.transfer.nodes; }
    [[nodiscard]] std::size_t segments() const noexcept { return setup.segments * ( nodes() - 1 ); }
    [[nodiscard]] static Eigen::Index w( std::size_t j ) noexcept { return static_cast< Eigen::Index >( 4 * j ); }
    // The first unknown of the state at segment k's start (k >= 1: the end of segment k - 1); -1 for the start.
    [[nodiscard]] Eigen::Index state( std::size_t k ) const noexcept
    {
        return k == 0 ? -1 : static_cast< Eigen::Index >( 4 * nodes() + 6 * ( k - 1 ) );
    }
    [[nodiscard]] Eigen::Index duration() const noexcept
    {
        return static_cast< Eigen::Index >( 4 * nodes() + 6 * segments() );
    }
    [[nodiscard]] Eigen::Index unknowns() const noexcept { return duration() + 1; }
    [[nodiscard]] Eigen::Index target_row() const noexcept { return static_cast< Eigen::Index >( 6 * segments() ); }
    [[nodiscard]] Eigen::Index equations() const noexcept
    {
        return target_row() + static_cast< Eigen::Index >( targets );
    }
    [[nodiscard]] std::size_t interval( std::size_t k ) const noexcept { return k / setup.segments; }
    [[nodiscard]] dynamics::AveragedState< double > start() const
    {
        dynamics::AveragedState< double > y = setup.transfer.x0;
        y[0] /= p0;
        y[5] /= m0;
        return y;
    }
    // The scaled state at segment k's start, from the unknowns.
    [[nodiscard]] dynamics::AveragedState< double > start_of( const Eigen::VectorXd& z, std::size_t k ) const
    {
        return k == 0 ? start() : dynamics::AveragedState< double >{ z.segment< 6 >( state( k ) ) };
    }
};
// NOLINTEND(readability-redundant-member-init)

// (51): segment k's end (scaled) from its start (scaled), its node interval's two nodes' w and T, in the scalar T of
// the inputs (doubles, or duals for the partials).
template< class T >
[[nodiscard]] std::expected< dynamics::AveragedState< T >, Error > segment_end(
    const Data& d, std::size_t k, const dynamics::AveragedState< T >& y, const Vec< T, 4 >& w_a, const Vec< T, 4 >& w_b,
    const T& duration )
{
    const std::size_t j = d.interval( k );
    const auto last = static_cast< double >( d.nodes() - 1 );
    const transfer_impl::Piece< T > piece{ .model = &d.setup.transfer.model,
                                           .a = collocation_impl::on_sphere( d.centres[j], d.bases[j], w_a ),
                                           .b = collocation_impl::on_sphere( d.centres[j + 1], d.bases[j + 1], w_b ),
                                           .s_a = static_cast< double >( j ) / last,
                                           .s_b = static_cast< double >( j + 1 ) / last,
                                           .duration = duration };
    dynamics::AveragedState< T > x = y;
    x[0] = x[0] * d.p0;
    x[5] = x[5] * d.m0;
    const auto m = static_cast< double >( d.segments() );
    auto arc = dynamics::integrate(
        piece, static_cast< double >( k ) / m, x, static_cast< double >( k + 1 ) / m, d.setup.transfer.integration );
    if ( !arc )
    {
        return std::unexpected{ arc.error() };
    }
    dynamics::AveragedState< T > out = arc->end.x;
    out[0] = out[0] / d.p0;
    out[5] = out[5] / d.m0;
    return out;
}

// Segment k's inputs from z as the scalar T, input a seeded by `seed( value, a )`: its start's six (the start's,
// seeded too but in no column), the two nodes' four each, T.
template< class T, class Seed >
[[nodiscard]] std::expected< dynamics::AveragedState< T >, Error > seeded_end(
    const Data& d, std::size_t k, const Eigen::VectorXd& z, const Seed& seed )
{
    const std::size_t j = d.interval( k );
    const dynamics::AveragedState< double > y0 = d.start_of( z, k );
    dynamics::AveragedState< T > y;
    for ( int c = 0; c < 6; ++c )
    {
        y[c] = seed( y0[c], static_cast< std::size_t >( c ) );
    }
    Vec< T, 4 > w_a;
    Vec< T, 4 > w_b;
    for ( int c = 0; c < 4; ++c )
    {
        w_a[c] = seed( z[Data::w( j ) + c], 6 + static_cast< std::size_t >( c ) );
        w_b[c] = seed( z[Data::w( j + 1 ) + c], 10 + static_cast< std::size_t >( c ) );
    }
    return segment_end( d, k, y, w_a, w_b, seed( z[d.duration()], 14 ) );
}

// The global unknown of segment k's input a (-1: the start's state, not an unknown).
[[nodiscard]] inline Eigen::Index input( const Data& d, std::size_t k, std::size_t a ) noexcept
{
    const std::size_t j = d.interval( k );
    if ( a < 6 )
    {
        return k == 0 ? -1 : d.state( k ) + static_cast< Eigen::Index >( a );
    }
    if ( a < 10 )
    {
        return Data::w( j ) + static_cast< Eigen::Index >( a - 6 );
    }
    if ( a < 14 )
    {
        return Data::w( j + 1 ) + static_cast< Eigen::Index >( a - 10 );
    }
    return d.duration();
}

// The segments' work over threads, as many as there are segments (a segment is a whole integration, not a point),
// each into its own place; the first error, if any.
template< class R, class F >
[[nodiscard]] std::expected< std::vector< R >, Error > over_segments( const Data& d, const F& f )
{
    std::vector< std::optional< std::expected< R, Error > > > out( d.segments() );
    const unsigned available =
        d.setup.threads > 0 ? d.setup.threads : std::max( 1U, std::thread::hardware_concurrency() );
    const std::size_t workers = std::min< std::size_t >( available, d.segments() );
    if ( workers <= 1 )
    {
        for ( std::size_t k = 0; k < d.segments(); ++k )
        {
            out[k] = f( k );
        }
    }
    else
    {
        std::vector< std::jthread > pool;
        pool.reserve( workers );
        for ( std::size_t t = 0; t < workers; ++t )
        {
            pool.emplace_back(
                [&f, &out, t, workers]
                {
                    for ( std::size_t k = t; k < out.size(); k += workers )
                    {
                        out[k] = f( k );
                    }
                } );
        }
    }
    std::vector< R > values;
    values.reserve( out.size() );
    for ( auto& r : out )
    {
        if ( !r.has_value() )
        {
            return std::unexpected{ error( "a segment not evaluated" ) };
        }
        if ( !r->has_value() )
        {
            return std::unexpected{ r->error() };
        }
        values.push_back( std::move( r->value() ) );
    }
    return values;
}

[[nodiscard]] inline Eigen::VectorXd targets_of( const Data& d, const Eigen::VectorXd& z )
{
    dynamics::AveragedState< double > end = z.segment< 6 >( d.state( d.segments() ) );
    end[0] *= d.p0;
    end[5] *= d.m0;
    const auto t = transfer_targets( d.setup.transfer.target, end, z[d.duration()] );
    return Eigen::Map< const Eigen::VectorXd >( t.data(), static_cast< Eigen::Index >( t.size() ) );
}

// (51), (14): the continuity, segment by segment, then the targets.
[[nodiscard]] inline std::expected< Eigen::VectorXd, Error > constraints( const Data& d, const Eigen::VectorXd& z )
{
    const auto ends = over_segments< dynamics::AveragedState< double > >(
        d,
        [&]( std::size_t k ) { return seeded_end< double >( d, k, z, []( double v, std::size_t ) { return v; } ); } );
    if ( !ends )
    {
        return std::unexpected{ ends.error() };
    }
    Eigen::VectorXd g( d.equations() );
    for ( std::size_t k = 0; k < d.segments(); ++k )
    {
        g.segment< 6 >( static_cast< Eigen::Index >( 6 * k ) ) = ( *ends )[k] - z.segment< 6 >( d.state( k + 1 ) );
    }
    g.tail( static_cast< Eigen::Index >( d.targets ) ) = targets_of( d, z );
    return g;
}

// The constraints and their Jacobian: each segment's end in duals of 15.
[[nodiscard]] inline std::expected< SparseEvaluation, Error > derivatives( const Data& d, const Eigen::VectorXd& z )
{
    const auto ends = over_segments< dynamics::AveragedState< D15 > >(
        d, [&]( std::size_t k )
        { return seeded_end< D15 >( d, k, z, []( double v, std::size_t a ) { return D15::variable( v, a ); } ); } );
    if ( !ends )
    {
        return std::unexpected{ ends.error() };
    }
    Eigen::VectorXd g( d.equations() );
    Triplets e;
    e.reserve( 6 * d.segments() * 16 + 16 * d.targets );
    for ( std::size_t k = 0; k < d.segments(); ++k )
    {
        const auto row = static_cast< Eigen::Index >( 6 * k );
        for ( int c = 0; c < 6; ++c )
        {
            const D15& v = ( *ends )[k][c];
            g[row + c] = v.v - z[d.state( k + 1 ) + c];
            for ( std::size_t a = 0; a < 15; ++a )
            {
                const Eigen::Index column = input( d, k, a );
                if ( column >= 0 && v.d[a] != 0.0 )
                {
                    e.emplace_back( row + c, column, v.d[a] );
                }
            }
            e.emplace_back( row + c, d.state( k + 1 ) + c, -1.0 );
        }
    }
    g.tail( static_cast< Eigen::Index >( d.targets ) ) = targets_of( d, z );
    const dynamics::AveragedState< double > end = z.segment< 6 >( d.state( d.segments() ) );
    collocation_impl::target_entries(
        d.setup.transfer.target, end, d.p0, d.m0, z[d.duration()], d.state( d.segments() ), { d.duration() },
        d.target_row(), e );
    SparseMatrix jacobian( d.equations(), d.unknowns() );
    jacobian.setFromTriplets( e.begin(), e.end() );
    return SparseEvaluation{ .g = std::move( g ), .jacobian = std::move( jacobian ) };
}

// (52): the Lagrangian's Hessian, the lower triangle: per segment the second partials of y_k^T ( its end ) over its 15
// inputs by nested duals; the targets' over the end and T. The continuity's - x_{k+1} and the objective are linear.
[[nodiscard]] inline std::expected< SparseMatrix, Error > hessian(
    const Data& d, const Eigen::VectorXd& z, const Eigen::VectorXd& y )
{
    using Block = Eigen::Matrix< double, 15, 15 >;
    const auto blocks = over_segments< Block >(
        d,
        [&]( std::size_t k ) -> std::expected< Block, Error >
        {
            const auto end = seeded_end< DD15 >(
                d, k, z, []( double v, std::size_t a ) { return DD15::variable( D15::variable( v, a ), a ); } );
            if ( !end )
            {
                return std::unexpected{ end.error() };
            }
            DD15 weighted{ 0.0 };
            for ( int c = 0; c < 6; ++c )
            {
                weighted = weighted + y[static_cast< Eigen::Index >( 6 * k ) + c] * ( *end )[c];
            }
            Block out;
            for ( std::size_t a = 0; a < 15; ++a )
            {
                for ( std::size_t b = 0; b < 15; ++b )
                {
                    out( static_cast< Eigen::Index >( a ), static_cast< Eigen::Index >( b ) ) = weighted.d[a].d[b];
                }
            }
            return out;
        } );
    if ( !blocks )
    {
        return std::unexpected{ blocks.error() };
    }
    Triplets e;
    for ( std::size_t k = 0; k < d.segments(); ++k )
    {
        for ( std::size_t a = 0; a < 15; ++a )
        {
            const Eigen::Index ra = input( d, k, a );
            for ( std::size_t b = 0; b <= a && ra >= 0; ++b )
            {
                const Eigen::Index rb = input( d, k, b );
                if ( rb >= 0 )
                {
                    collocation_impl::lower_entry(
                        e, ra, rb,
                        ( *blocks )[k]( static_cast< Eigen::Index >( a ), static_cast< Eigen::Index >( b ) ) );
                }
            }
        }
    }
    const dynamics::AveragedState< double > end = z.segment< 6 >( d.state( d.segments() ) );
    collocation_impl::target_curvature(
        d.setup.transfer.target, end, d.p0, d.m0, z[d.duration()], d.state( d.segments() ), { d.duration() }, y,
        d.target_row(), e );
    SparseMatrix out( d.unknowns(), d.unknowns() );
    if ( out.rows() > 0 ) // clang's analyzer otherwise follows an empty matrix into Eigen's alloca of no elements
    {
        out.setFromTriplets( e.begin(), e.end() );
    }
    return out;
}

// The data: the nodes' centres the warm start's law (42) or the first guess's (transfer_guess).
[[nodiscard]] inline std::expected< std::shared_ptr< const Data >, Error > data_of( const ShootingSetup& s )
{
    const auto& t = s.transfer;
    if ( t.nodes < 2 || s.segments < 1 || t.duration > 0.0 || t.fraction != FractionForm::Given )
    {
        return std::unexpected{ error(
            "multiple shooting of the fastest transfer: at least two nodes and one segment a node interval, the "
            "duration free and the model's fraction" ) };
    }
    auto d = std::make_shared< Data >(
        Data{ .setup = s, .p0 = t.x0[0], .m0 = t.x0[5], .targets = target_constraints( t.target ).size() } );
    std::vector< dynamics::Costates< double > > centres = s.guess_nodes;
    if ( centres.empty() )
    {
        const Eigen::VectorXd guess = transfer_guess( t );
        for ( std::size_t j = 0; j < t.nodes; ++j )
        {
            const auto at = static_cast< Eigen::Index >( 4 * j );
            dynamics::Costates< double > c;
            c << t.gauge, guess[at], guess[at + 1], guess[at + 2], guess[at + 3];
            centres.push_back( c );
        }
    }
    if ( centres.size() != t.nodes )
    {
        return std::unexpected{ error( "a warm start of one node per node" ) };
    }
    for ( const auto& c : centres )
    {
        const dynamics::Costates< double > u = c / c.norm();
        d->centres.push_back( u );
        d->bases.push_back( collocation_impl::complement( u ) );
    }
    return d;
}

// The first guess: the centres' law (w = 0) over the guessed duration, its states at the segments' ends by
// propagation (the continuity met at the start).
[[nodiscard]] inline std::expected< Eigen::VectorXd, Error > start( const Data& d )
{
    Eigen::VectorXd z = Eigen::VectorXd::Zero( d.unknowns() );
    const bool warm = !d.setup.guess_nodes.empty() && d.setup.guess_duration > 0.0;
    z[d.duration()] = warm ? d.setup.guess_duration : [&]
    {
        const Eigen::VectorXd guess = transfer_guess( d.setup.transfer );
        return guess[guess.size() - 1];
    }();
    dynamics::AveragedState< double > y = d.start();
    const Vec< double, 4 > zero = Vec< double, 4 >::Zero();
    for ( std::size_t k = 0; k < d.segments(); ++k )
    {
        auto end = segment_end< double >( d, k, y, zero, zero, z[d.duration()] );
        if ( !end )
        {
            return std::unexpected{ end.error() };
        }
        y = *end;
        z.segment< 6 >( d.state( k + 1 ) ) = y;
    }
    return z;
}

} // namespace detail::shooting_impl

// (50) to (52) as a sparse problem: the w (scale 1), the states (scale 1, the scaled units of (19)), T (a day, at
// least an hour); the continuity (tolerance 1e-10) and the targets; the least time.
[[nodiscard]] SparseProblem shooting_problem( const std::shared_ptr< const detail::shooting_impl::Data >& d );

// The problem's data and its first guess, for a solve of one's own (the tests count the Hessians).
struct ShootingStart
{
    std::shared_ptr< const detail::shooting_impl::Data > data;
    Eigen::VectorXd z;
};

[[nodiscard]] std::expected< ShootingStart, Error > shooting_start( const ShootingSetup& s );

// What the unknowns z of the data reach.
[[nodiscard]] ShootingResult shooting_result( const detail::shooting_impl::Data& d, SqpResult sqp );

// (50) to (52) minimised from the first guess (or the warm start).
[[nodiscard]] std::expected< ShootingResult, Error > shot_transfer(
    const ShootingSetup& s, const SqpOptions& options = { .optimality = 1e-6 } );

} // namespace lunorbit::problem
