// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// A transfer of phases by collocation (spec 0028 revision 13, (46) to (48)), tier H: each phase its own model (its
// thrust, fraction and pointing; a coast has no thrust and no law), law (K nodes), mesh (N intervals) and duration, the
// states continuous across the boundaries (a phase's first point is the phase before's last, the mass included), the
// target on the last phase's last point after the total duration (the drift (40) by the sum of the phases'); the least
// total time, or the most final mass for a given total. Each phase's blocks are increment 4's (collocation.hpp) placed
// among the problem's unknowns and equations. The overshoot (49): a missed plane recovered from above, its first guess
// from the node's drift along Edelbaum's legs.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <expected>
#include <format>
#include <limits>
#include <memory>
#include <numbers>
#include <string>
#include <utility>
#include <vector>

#include <Eigen/Core>
#include <Eigen/SparseCore>

#include "lunorbit/dynamics/averaged.hpp"
#include "lunorbit/dynamics/host/integrate.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/problem/host/collocation.hpp"
#include "lunorbit/problem/host/sparse.hpp"
#include "lunorbit/problem/host/sparse_sqp.hpp"
#include "lunorbit/problem/host/transfer.hpp"

namespace lunorbit::problem
{

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
// Spec 0028 (46): one phase. Its model (the thrust, exhaust, fraction and pointing), its law's nodes K (0: a coast, no
// thrust and no law), its mesh N (a multiple of K - 1; a coast's any), its fraction's form and bounds (36), its
// duration's bounds [s], and its first guess: the law's nodes (K costates, the stereographic map's centres (20)), the
// duration [s] and the free fractions (one or one per node; none: the model's, within the bounds). Revision 21: its
// free fraction joined to the phase before's (one: the same; per node: its first node's the last node's of the phase
// before), a row of its own.
struct PhaseSetup
{
    dynamics::AveragedModel model{};
    std::size_t nodes{ 6 };
    std::size_t intervals{ 10 };
    FractionForm fraction{ FractionForm::Given };
    double fraction_min{ 0.05 };
    double fraction_max{ 0.95 };
    bool fraction_joined{ false };
    double duration_min{ 3600.0 };
    double duration_max{ std::numeric_limits< double >::infinity() };
    std::vector< dynamics::Costates< double > > guess_nodes{};
    double guess_duration{ 0.0 };
    std::vector< double > guess_fractions{};
};

// Spec 0028 (46) to (48): a transfer of phases from the start x0 to the target, the least total time (duration 0, every
// fraction the model's) or the most final mass for the given total duration [s].
struct PhasedSetup
{
    dynamics::AveragedState< double > x0{ dynamics::AveragedState< double >::Zero() }; // mean elements and the mass
    TransferTarget target{};
    std::vector< PhaseSetup > phases{};
    double duration{ 0.0 }; // s; 0: free
    dynamics::Options integration{ .rtol = 1e-10, .atol = 1e-10 };
    unsigned threads{ 0 };
};

// What the phases reached: the SQP's result, the whole transfer's outcome (the total duration, the end, the propellant
// and the Δv), and each phase's (its outcome, its law's nodes, its free fractions, its states at its 2 N + 1 points,
// the first its start).
struct PhasedResult
{
    SqpResult sqp{};
    TransferOutcome outcome{};
    std::vector< CollocationResult > phases{};
};

// Spec 0028 (49): an overshoot for a target whose plane drifts: the phases with their first guess (at the least time
// one law up and down; for a given total up to the top, a coast there, down to the target), the top's semi-major axis
// [km], the coast [s], and the node the direct transfer would arrive at, less the target's [rad] (by the arithmetic of
// (49)).
struct Overshoot
{
    PhasedSetup setup{};
    double top{ 0.0 };
    double hold{ 0.0 };
    double miss{ 0.0 };
};
// NOLINTEND(readability-redundant-member-init)

namespace detail::phases_impl
{

using collocation_impl::Data;
using collocation_impl::Triplets;
using collocation_impl::Unpacked;
using States = std::vector< dynamics::AveragedState< double > >;

[[nodiscard]] inline Error error( std::string message )
{
    return Error{ .component = "problem.phases", .message = std::move( message ) };
}

// The problem: the phases' data placed one after another among the unknowns (each phase's states, w, fractions and T)
// and the equations (each phase's defects), then the targets' rows and the given total's.
// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
struct Phased
{
    PhasedSetup setup{};
    std::vector< Data > phases{};
    std::size_t targets{ 0 };
    Eigen::Index unknowns{ 0 };
    Eigen::Index defects{ 0 };

    [[nodiscard]] bool timed() const noexcept { return setup.duration > 0.0; }
    // Spec 0028 revision 18: the phases whose duration is given (its bounds equal), each a row of its own.
    [[nodiscard]] std::vector< std::size_t > fixed() const
    {
        std::vector< std::size_t > out;
        for ( std::size_t p = 0; p < setup.phases.size(); ++p )
        {
            if ( setup.phases[p].duration_min == setup.phases[p].duration_max )
            {
                out.push_back( p );
            }
        }
        return out;
    }
    // Revision 21: the phases whose free fraction is joined to the phase before's, each a row of its own.
    [[nodiscard]] std::vector< std::size_t > joined() const
    {
        std::vector< std::size_t > out;
        for ( std::size_t p = 1; p < setup.phases.size(); ++p )
        {
            if ( setup.phases[p].fraction_joined )
            {
                out.push_back( p );
            }
        }
        return out;
    }
    [[nodiscard]] Eigen::Index equations() const noexcept
    {
        return defects + static_cast< Eigen::Index >( targets ) + ( timed() ? 1 : 0 ) +
               static_cast< Eigen::Index >( fixed().size() ) + static_cast< Eigen::Index >( joined().size() );
    }
    [[nodiscard]] Eigen::Index fixed_row( std::size_t j ) const noexcept
    {
        return total_row() + ( timed() ? 1 : 0 ) + static_cast< Eigen::Index >( j );
    }
    [[nodiscard]] Eigen::Index joined_row( std::size_t j ) const
    {
        return fixed_row( fixed().size() ) + static_cast< Eigen::Index >( j );
    }
    // The joined phase q's first fraction and the phase before's last.
    [[nodiscard]] std::pair< Eigen::Index, Eigen::Index > joined_fractions( std::size_t q ) const
    {
        const Data& before = phases[q - 1];
        return { phases[q].fraction( 0 ), before.fraction( before.fractions - 1 ) };
    }
    [[nodiscard]] Eigen::Index target_row() const noexcept { return defects; }
    [[nodiscard]] Eigen::Index total_row() const noexcept { return defects + static_cast< Eigen::Index >( targets ); }
    [[nodiscard]] const Data& last() const { return phases.back(); }
    [[nodiscard]] Eigen::Index end() const { return last().state( last().points() - 1 ); }
    [[nodiscard]] std::vector< Eigen::Index > durations() const
    {
        std::vector< Eigen::Index > out;
        out.reserve( phases.size() );
        for ( const Data& d : phases )
        {
            out.push_back( d.duration() );
        }
        return out;
    }
};
// NOLINTEND(readability-redundant-member-init)

// A phase's check: a law of K >= 2 nodes on a whole number of intervals per node interval (a coast: none, any mesh), a
// fraction free only where the total is given (48), its bounds within ( 0, 1 ), the duration's bounds ordered, a first
// guess of one node per node and a duration.
[[nodiscard]] inline std::expected< void, Error > check( const PhasedSetup& s, std::size_t p )
{
    const PhaseSetup& f = s.phases[p];
    const bool coast = f.nodes == 0;
    const auto fail = [p]( const std::string& what )
    { return std::unexpected{ error( std::format( "phase {}: {}", p, what ) ) }; };
    if ( !coast && ( f.nodes < 2 || f.intervals < f.nodes - 1 || f.intervals % ( f.nodes - 1 ) != 0 ) )
    {
        return fail(
            std::format(
                "{} intervals for {} nodes: a whole number of intervals per node interval", f.intervals, f.nodes ) );
    }
    if ( f.intervals < 1 )
    {
        return fail( "at least one interval" );
    }
    if ( coast && f.fraction != FractionForm::Given )
    {
        return fail( "a coast has no fraction" );
    }
    const bool free = f.fraction != FractionForm::Given;
    if ( free && !( s.duration > 0.0 ) )
    {
        return fail( "the least total time takes the models' fractions; a free fraction needs the total given (48)" );
    }
    if ( f.fraction_joined &&
         ( p == 0 || !free || s.phases[p - 1].fraction == FractionForm::Given || s.phases[p - 1].nodes == 0 ) )
    {
        return fail( "a joined fraction: free, after a phase whose fraction is free too" );
    }
    const bool bounded = 0.0 < f.fraction_min && f.fraction_min <= f.fraction_max && f.fraction_max < 1.0; // not NaN
    if ( free && !bounded )
    {
        return fail(
            std::format(
                "the fraction's bounds {} to {}: within ( 0, 1 ), the lower not above the upper", f.fraction_min,
                f.fraction_max ) );
    }
    const bool ordered = f.duration_min >= 0.0 && f.duration_min <= f.duration_max; // not NaN
    if ( !ordered )
    {
        return fail( "the duration's bounds: the lower at least 0 and not above the upper" );
    }
    if ( ( !coast && f.guess_nodes.size() != f.nodes ) ||
         ( f.guess_fractions.size() > 1 && f.guess_fractions.size() != f.nodes ) || !( f.guess_duration > 0.0 ) )
    {
        return fail(
            "a first guess of one node per node (a coast none), one fraction or one per node, and a duration" );
    }
    return {};
}

// (46): the problem's data, each phase's placed after the phase before's, its point 0 that phase's last point.
[[nodiscard]] inline std::expected< std::shared_ptr< const Phased >, Error > phased_of( const PhasedSetup& s )
{
    if ( s.phases.empty() || !( s.duration >= 0.0 ) )
    {
        return std::unexpected{ error( "a transfer of at least one phase, its total duration 0 (free) or given" ) };
    }
    auto out = std::make_shared< Phased >();
    out->setup = s;
    out->targets = target_constraints( s.target ).size();
    for ( std::size_t p = 0; p < s.phases.size(); ++p )
    {
        if ( auto ok = check( s, p ); !ok )
        {
            return std::unexpected{ ok.error() };
        }
        const PhaseSetup& f = s.phases[p];
        TransferSetup transfer{ .model = f.model,
                                .x0 = s.x0,
                                .target = s.target,
                                .nodes = f.nodes,
                                .integration = s.integration,
                                .fraction = f.fraction,
                                .fraction_min = f.fraction_min,
                                .fraction_max = f.fraction_max };
        if ( f.nodes == 0 )
        {
            transfer.model.thrust = 0.0; // (46): a coast
        }
        std::size_t fractions = 0;
        if ( f.fraction == FractionForm::One )
        {
            fractions = 1;
        }
        else if ( f.fraction == FractionForm::PerNode )
        {
            fractions = f.nodes;
        }
        Data d{ .setup = CollocationSetup{ .transfer = transfer,
                                           .intervals = f.intervals,
                                           .threads = s.threads,
                                           .guess_nodes = f.guess_nodes,
                                           .guess_duration = f.guess_duration,
                                           .guess_fractions = f.guess_fractions },
                .p0 = s.x0[0],
                .m0 = s.x0[5],
                .targets = 0,
                .fractions = fractions,
                .first = out->unknowns,
                .first_row = out->defects,
                .joined = p == 0 ? -1 : out->end() };
        for ( const auto& c : f.guess_nodes )
        {
            const dynamics::Costates< double > u = c / c.norm();
            d.centres.push_back( u );
            d.bases.push_back( collocation_impl::complement( u ) );
        }
        for ( const Data& before : out->phases ) // (73): the phase starts when the earlier phases end
        {
            d.earlier.push_back( before.duration() );
        }
        out->unknowns += d.unknowns();
        out->defects += static_cast< Eigen::Index >( 12 * f.intervals );
        out->phases.push_back( std::move( d ) );
    }
    return out;
}

// The unknowns read phase by phase, and the rates at every phase's points.
[[nodiscard]] inline std::vector< Unpacked > unpack( const Phased& d, const Eigen::VectorXd& z )
{
    std::vector< Unpacked > out;
    out.reserve( d.phases.size() );
    double start = 0.0; // (72): each phase starts when the earlier ones end
    for ( const Data& p : d.phases )
    {
        out.push_back( collocation_impl::unpack( p, z ) );
        out.back().start = start;
        start += out.back().duration;
    }
    return out;
}

[[nodiscard]] inline std::vector< States > rates( const Phased& d, const std::vector< Unpacked >& u )
{
    std::vector< States > out;
    out.reserve( d.phases.size() );
    for ( std::size_t p = 0; p < d.phases.size(); ++p )
    {
        out.push_back( collocation_impl::rates( d.phases[p], u[p] ) );
    }
    return out;
}

[[nodiscard]] inline double total( const std::vector< Unpacked >& u )
{
    double t = 0.0;
    for ( const Unpacked& p : u )
    {
        t += p.duration;
    }
    return t;
}

// (47): the phases' defects, the targets on the last point after the total, the given total.
[[nodiscard]] inline Eigen::VectorXd constraints(
    const Phased& d, const std::vector< Unpacked >& u, const std::vector< States >& f )
{
    Eigen::VectorXd g( d.equations() );
    for ( std::size_t p = 0; p < d.phases.size(); ++p )
    {
        collocation_impl::defects( d.phases[p], u[p], f[p], g );
    }
    dynamics::AveragedState< double > end = u.back().y.back();
    end[0] *= d.last().p0;
    end[5] *= d.last().m0;
    const double t = total( u );
    const std::vector< double > targets = transfer_targets( d.setup.target, end, t );
    for ( std::size_t r = 0; r < d.targets; ++r )
    {
        g[d.target_row() + static_cast< Eigen::Index >( r )] = targets[r];
    }
    if ( d.timed() )
    {
        g[d.total_row()] = t;
    }
    const std::vector< std::size_t > fixed = d.fixed();
    for ( std::size_t j = 0; j < fixed.size(); ++j ) // a phase's given duration
    {
        g[d.fixed_row( j )] = u[fixed[j]].duration;
    }
    const std::vector< std::size_t > joined = d.joined();
    for ( std::size_t j = 0; j < joined.size(); ++j ) // revision 21: a joined fraction
    {
        // The fraction at the phase's first point (its first node's) less the phase before's at its last.
        g[d.joined_row( j )] = u[joined[j]].phi.front() - u[joined[j] - 1].phi.back();
    }
    return g;
}

[[nodiscard]] inline SparseMatrix jacobian(
    const Phased& d, const std::vector< Unpacked >& u, const std::vector< States >& f )
{
    Triplets e;
    for ( std::size_t p = 0; p < d.phases.size(); ++p )
    {
        collocation_impl::phase_entries( d.phases[p], u[p], f[p], e );
    }
    const std::vector< Eigen::Index > durations = d.durations();
    collocation_impl::target_entries(
        d.setup.target, u.back().y.back(), d.last().p0, d.last().m0, total( u ), d.end(), durations, d.target_row(),
        e );
    for ( std::size_t p = 0; p < durations.size() && d.timed(); ++p )
    {
        e.emplace_back( d.total_row(), durations[p], 1.0 );
    }
    const std::vector< std::size_t > fixed = d.fixed();
    for ( std::size_t j = 0; j < fixed.size(); ++j )
    {
        e.emplace_back( d.fixed_row( j ), durations[fixed[j]], 1.0 );
    }
    const std::vector< std::size_t > joined = d.joined();
    for ( std::size_t j = 0; j < joined.size(); ++j )
    {
        const auto [first, before] = d.joined_fractions( joined[j] );
        e.emplace_back( d.joined_row( j ), first, 1.0 );
        e.emplace_back( d.joined_row( j ), before, -1.0 );
    }
    SparseMatrix out( d.equations(), d.unknowns );
    out.setFromTriplets( e.begin(), e.end() );
    return out;
}

[[nodiscard]] inline SparseMatrix hessian( const Phased& d, const std::vector< Unpacked >& u, const Eigen::VectorXd& y )
{
    Triplets e;
    for ( std::size_t p = 0; p < d.phases.size(); ++p )
    {
        collocation_impl::phase_curvature( d.phases[p], u[p], y, e );
    }
    collocation_impl::target_curvature(
        d.setup.target, u.back().y.back(), d.last().p0, d.last().m0, total( u ), d.end(), d.durations(), y,
        d.target_row(), e );
    SparseMatrix out( d.unknowns, d.unknowns );
    out.setFromTriplets( e.begin(), e.end() );
    return out;
}

// A phase's piece between the points k - 1 and k of its first guess: its law's (the nodes' centres, its fractions) or
// a coast's.
[[nodiscard]] inline transfer_impl::Piece< double > guess_piece(
    const Data& d, std::size_t k, const std::vector< double >& phi, double duration, double start )
{
    if ( !d.law() )
    {
        const dynamics::Costates< double > any = dynamics::Costates< double >::Unit( 0 );
        return transfer_impl::Piece< double >{ .model = &d.setup.transfer.model,
                                               .a = any,
                                               .b = any,
                                               .s_a = 0.0,
                                               .s_b = 1.0,
                                               .duration = duration,
                                               .start = start };
    }
    const auto last = static_cast< double >( d.nodes() - 1 );
    const std::size_t j = d.segment( k - 1 ).first;
    return transfer_impl::Piece< double >{ .model = &d.setup.transfer.model,
                                           .a = d.centres[j],
                                           .b = d.centres[j + 1],
                                           .s_a = static_cast< double >( j ) / last,
                                           .s_b = static_cast< double >( j + 1 ) / last,
                                           .duration = duration,
                                           .switched = d.fractions > 0,
                                           .fraction_a = phi[j],
                                           .fraction_b = phi[j + 1],
                                           .start = start };
}

// The first guess: phase by phase, its law's centres flown from the phase before's end over its guessed duration, its
// free fractions the guess's (or the model's) within their bounds.
[[nodiscard]] inline std::expected< Eigen::VectorXd, Error > start( const Phased& d )
{
    Eigen::VectorXd z = Eigen::VectorXd::Zero( d.unknowns );
    dynamics::AveragedState< double > x = d.setup.x0;
    double begins = 0.0; // (72): the phase's start in the first guess
    for ( std::size_t p = 0; p < d.phases.size(); ++p )
    {
        const Data& data = d.phases[p];
        const PhaseSetup& f = d.setup.phases[p];
        const double duration = f.guess_duration;
        z[data.duration()] = duration;
        std::vector< double > phi( std::max< std::size_t >( data.nodes(), 1 ), 1.0 );
        for ( std::size_t j = 0; j < phi.size() && data.fractions > 0; ++j )
        {
            double v = f.model.fraction;
            if ( !f.guess_fractions.empty() )
            {
                v = f.guess_fractions.size() == 1 ? f.guess_fractions.front() : f.guess_fractions[j];
            }
            phi[j] = std::clamp( v, f.fraction_min, f.fraction_max );
        }
        if ( data.fractions == 1 )
        {
            std::ranges::fill( phi, phi.front() );
        }
        for ( std::size_t j = 0; j < data.fractions; ++j )
        {
            z[data.fraction( j )] = phi[j];
        }
        for ( std::size_t k = 1; k < data.points(); ++k )
        {
            const auto piece = guess_piece( data, k, phi, duration, begins );
            const double s_from = 0.5 * static_cast< double >( k - 1 ) * data.h();
            const double s_to = 0.5 * static_cast< double >( k ) * data.h();
            auto arc = dynamics::integrate( piece, s_from, x, s_to, d.setup.integration );
            if ( !arc )
            {
                return std::unexpected{ arc.error() };
            }
            x = arc->end.x;
            dynamics::AveragedState< double > y = x;
            y[0] /= data.p0;
            y[5] /= data.m0;
            z.segment< 6 >( data.state( k ) ) = y;
        }
        begins += duration;
    }
    return z;
}

// What the unknowns z of the problem reach: the whole and each phase.
[[nodiscard]] inline PhasedResult result( const Phased& d, SqpResult sqp )
{
    PhasedResult out;
    double t = 0.0;
    double delta_v = 0.0;
    for ( const Data& data : d.phases )
    {
        const Unpacked u = collocation_impl::unpack( data, sqp.z );
        CollocationResult r;
        for ( const auto& y : u.y )
        {
            dynamics::AveragedState< double > x = y;
            x[0] *= data.p0;
            x[5] *= data.m0;
            r.states.push_back( x );
        }
        for ( const auto& n : u.nodes )
        {
            r.nodes.push_back( n.value );
        }
        for ( std::size_t j = 0; j < data.fractions; ++j )
        {
            r.fractions.push_back( sqp.z[data.fraction( j )] );
        }
        const auto& first = r.states.front();
        const auto& end = r.states.back();
        const double dv = data.law() ? data.setup.transfer.model.exhaust * std::log( first[5] / end[5] ) : 0.0;
        r.outcome =
            TransferOutcome{ .duration = u.duration, .end = end, .propellant = first[5] - end[5], .delta_v = dv };
        t += u.duration;
        delta_v += dv;
        out.phases.push_back( std::move( r ) );
    }
    const auto& end = out.phases.back().states.back();
    out.outcome =
        TransferOutcome{ .duration = t, .end = end, .propellant = d.setup.x0[5] - end[5], .delta_v = delta_v };
    out.sqp = std::move( sqp );
    return out;
}

// Phase q's duration in days within its bounds; a given one (its bounds equal) a row of its own, the unknown free (the
// SQP takes no unknown fixed by its bounds).
[[nodiscard]] inline Variable duration_variable( std::size_t q, const PhaseSetup& f )
{
    const bool given = f.duration_min == f.duration_max;
    return Variable{ .name = std::format( "phase[{}].duration", q ),
                     .scale = 86400.0,
                     .lower = given ? 0.0 : f.duration_min,
                     .upper = given ? std::numeric_limits< double >::infinity() : f.duration_max };
}

// The problem's unknowns (each phase's states, w, fractions within their bounds, T in days within its bounds) and the
// phases' defects (tolerance 1e-10), named by phase.
inline void unknowns_and_defects( const Phased& d, SparseProblem& p )
{
    for ( std::size_t q = 0; q < d.phases.size(); ++q )
    {
        const auto& data = d.phases[q];
        const PhaseSetup& f = d.setup.phases[q];
        for ( std::size_t k = 1; k < data.points(); ++k )
        {
            for ( const char* name : { "p", "f", "g", "h", "k", "m" } )
            {
                p.variables.push_back( Variable{ .name = std::format( "phase[{}].y[{}].{}", q, k, name ) } );
            }
        }
        for ( std::size_t j = 0; j < data.nodes(); ++j )
        {
            for ( int c = 0; c < 4; ++c )
            {
                p.variables.push_back( Variable{ .name = std::format( "phase[{}].w[{}][{}]", q, j, c ) } );
            }
        }
        for ( std::size_t j = 0; j < data.fractions; ++j )
        {
            p.variables.push_back(
                Variable{ .name = std::format( "phase[{}].fraction[{}]", q, j ),
                          .lower = f.fraction_min,
                          .upper = f.fraction_max } );
        }
        p.variables.push_back( duration_variable( q, f ) );
    }
    for ( std::size_t q = 0; q < d.phases.size(); ++q )
    {
        for ( std::size_t i = 0; i < d.phases[q].intervals(); ++i )
        {
            for ( const char* rule : { "simpson", "hermite" } )
            {
                for ( int c = 0; c < 6; ++c )
                {
                    p.constraints.push_back(
                        Constraint{ .name = std::format( "phase[{}].{}[{}][{}]", q, rule, i, c ),
                                    .target = 0.0,
                                    .tolerance = 1e-10 } );
                }
            }
        }
    }
}

} // namespace detail::phases_impl

// (46) to (48) as a sparse problem on the data: each phase's states (scale 1, the scaled units of (19)), w (scale 1),
// fractions (within their bounds) and T (a day, within its bounds); each phase's defects (tolerance 1e-10), the targets
// of (14) after the total, the given total (1e-3 s); the least total time, or the most final mass.
[[nodiscard]] SparseProblem phased_problem( const std::shared_ptr< const detail::phases_impl::Phased >& d );

// (46) to (48) minimised from the phases' first guess.
[[nodiscard]] std::expected< PhasedResult, Error > collocated_phases(
    const PhasedSetup& s, const SqpOptions& options = { .optimality = 1e-6 } );

namespace detail::phases_impl
{

// (49): a leg of Edelbaum's between circles, from a0 to a1 [km] and i0 to i1 [rad], from the mass m [kg] at the
// model's thrust and fraction: its duration [s], the mass after it, and the node's drift against the target's over it
// [rad]. The speed falls linearly with the Δv spent (Edelbaum's coplanar limit), the inclination with it; the time to
// spend it the rocket equation's; the drift J2's node rate (11) less the target's, by Gauss–Legendre in the Δv.
// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
struct Leg
{
    double duration{ 0.0 };
    double mass{ 0.0 };
    double drift{ 0.0 };
};
// NOLINTEND(readability-redundant-member-init)

[[nodiscard]] inline Leg leg(
    const dynamics::AveragedModel& m, double a0, double a1, double i0, double i1, double mass, double target_rate )
{
    // Gauss–Legendre's 8 points and weights on [ -1, 1 ] (its positive half).
    static constexpr std::array< double, 4 > x{ 0.1834346424956498, 0.5255324099163290, 0.7966664774136267,
                                                0.9602898564975363 };
    static constexpr std::array< double, 4 > w{ 0.3626837833783620, 0.3137066458778873, 0.2223810344533745,
                                                0.1012285362903763 };
    const double dv = edelbaum( m.mu, a0, a1, i1 - i0 ).delta_v;
    const double c = m.exhaust;
    const double flow = m.thrust * std::min( m.fraction, 1.0 ); // the thrust's mean over a revolution
    const double v0 = std::sqrt( m.mu / a0 );
    const double v1 = std::sqrt( m.mu / a1 );
    Leg out{ .duration = mass * c * ( 1.0 - std::exp( -dv / c ) ) / flow, .mass = mass * std::exp( -dv / c ) };
    for ( std::size_t n = 0; n < 2 * x.size(); ++n )
    {
        const double q = 0.5 * ( 1.0 + ( n < x.size() ? -x[n] : x[n - x.size()] ) );
        const double weight = 0.5 * w[n % x.size()];
        const double v = v0 + q * ( v1 - v0 );
        const double rate = j2_rates( m, m.mu / ( v * v ), 0.0, i0 + q * ( i1 - i0 ) ).node;
        const double dt_dq = dv * mass * std::exp( -q * dv / c ) / flow;
        out.drift += weight * ( rate - target_rate ) * dt_dq;
    }
    return out;
}

// (49): the node at the arrival less the target's, over the legs up to the top a [km], a coast there of `hold` [s] and
// down to the target; the legs as well.
// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
struct Route
{
    Leg up{};
    Leg down{};
    double hold{ 0.0 };
    double miss{ 0.0 };
};
// NOLINTEND(readability-redundant-member-init)

struct Arithmetic
{
    dynamics::AveragedModel model{};
    double a0{ 0.0 };
    double i0{ 0.0 };
    double node0{ 0.0 }; // the start's node less the target's, at the start
    double mass{ 0.0 };
    double a{ 0.0 }; // the target's
    double i{ 0.0 };
    double rate{ 0.0 }; // the target's node rate

    [[nodiscard]] Route route( double top, double hold ) const
    {
        Route r{ .up = leg( model, a0, top, i0, i, mass, rate ), .hold = hold };
        r.down = leg( model, top, a, i, i, r.up.mass, rate );
        const double coast = ( j2_rates( model, top, 0.0, i ).node - rate ) * hold;
        r.miss = std::remainder( node0 + r.up.drift + coast + r.down.drift, 2.0 * std::numbers::pi );
        return r;
    }
};

// (49)'s arithmetic for s: its start's circle and node against its target's.
[[nodiscard]] inline Arithmetic arithmetic_of( const TransferSetup& s )
{
    const double e2 = s.x0[1] * s.x0[1] + s.x0[2] * s.x0[2];
    return Arithmetic{ .model = s.model,
                       .a0 = s.x0[0] / ( 1.0 - e2 ),
                       .i0 = 2.0 * std::atan( std::hypot( s.x0[3], s.x0[4] ) ),
                       .node0 = std::atan2( s.x0[4], s.x0[3] ) - s.target.raan,
                       .mass = s.x0[5],
                       .a = s.target.a,
                       .i = s.target.i,
                       .rate = s.target.node_rate };
}

// The mesh of a phase of `nodes` over `duration` [s] at about `interval` [s] an interval: K - 1 node intervals of at
// least two each (a coast: at least two).
[[nodiscard]] inline std::size_t mesh( std::size_t nodes, double duration, double interval )
{
    const double count = std::round( duration / interval );
    if ( nodes == 0 )
    {
        return static_cast< std::size_t >( std::max( 2.0, count ) );
    }
    const auto per = static_cast< double >( nodes - 1 );
    return ( nodes - 1 ) * static_cast< std::size_t >( std::max( 2.0, std::round( count / per ) ) );
}

// A thrust phase from x towards the circle of a [km] and i [rad] (the gauge: +1 up, -1 down): Edelbaum's first guess
// (transfer_guess) as its nodes and duration.
[[nodiscard]] inline PhaseSetup thrust_phase(
    const TransferSetup& s, const dynamics::AveragedState< double >& x, double a, double i, double gauge,
    std::size_t nodes, double interval )
{
    TransferSetup leg = s;
    leg.x0 = x;
    leg.target = TransferTarget{ .a = a, .i = i };
    leg.nodes = nodes;
    leg.gauge = gauge;
    leg.duration = 0.0;
    leg.fraction = FractionForm::Given;
    const Eigen::VectorXd z = transfer_guess( leg );
    PhaseSetup out{ .model = s.model, .nodes = nodes, .guess_duration = z[z.size() - 1] };
    for ( std::size_t j = 0; j < nodes; ++j )
    {
        const auto at = static_cast< Eigen::Index >( 4 * j );
        dynamics::Costates< double > c;
        c << gauge, z[at], z[at + 1], z[at + 2], z[at + 3];
        out.guess_nodes.push_back( c );
    }
    out.intervals = mesh( nodes, out.guess_duration, interval );
    return out;
}

// The end of a phase's first guess flown from x.
[[nodiscard]] inline std::expected< dynamics::AveragedState< double >, Error > guess_end(
    const TransferSetup& s, const dynamics::AveragedState< double >& x, const PhaseSetup& f )
{
    TransferSetup leg = s;
    leg.x0 = x;
    leg.model = f.model;
    std::vector< dynamics::Costates< double > > nodes = f.guess_nodes;
    if ( f.nodes == 0 )
    {
        leg.model.thrust = 0.0;
        nodes.assign( 2, dynamics::Costates< double >::Unit( 0 ) );
    }
    return law_end( leg, nodes, f.guess_duration );
}

} // namespace detail::phases_impl

// Spec 0028 (49): the node at which s's direct transfer arrives, less its target's there [rad, within ( -pi, pi ]], by
// the arithmetic of the node's drift along Edelbaum's leg: negative for a prograde orbit that passes the plane (its
// node regresses past the target's). The target's node must be given.
[[nodiscard]] std::expected< double, Error > node_miss( const TransferSetup& s );

// Spec 0028 (49): the overshoot to the drifting plane of s's target (its node given, moving at node_rate) from s's
// start under s's model: up to a circle above the target, where the node drifts back against the target's, then down
// onto it. The top from the arithmetic of the node's drift along Edelbaum's legs: the least time where `duration` is 0
// (the top where the drift up and down closes the node), else a coast at the top for the rest of the given total (the
// lowest top that closes it within the total: the least propellant). Each leg's law of `nodes` nodes, its first guess
// Edelbaum's (transfer_guess); the meshes at about `interval` [s] an interval. At the least time the legs are one
// phase, one law of 2 nodes - 1 taking the legs' first guesses in turn: between two thrust phases of one model the
// boundary is free at the least time (the law is continuous across it), a direction the objective hardly sees.
// Refused where the direct transfer does not pass the plane (no top closes the node: the drift above runs the wrong
// way) or the total is too short.
[[nodiscard]] std::expected< Overshoot, Error > overshoot(
    const TransferSetup& s, std::size_t nodes = 6, double interval = 86400.0, double duration = 0.0 );

} // namespace lunorbit::problem
