// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The hybrid transfer (spec 0028 increment 5, E5; revision 18), tier H: the commanded horizon (a week by default) flown
// in the full dynamics, the rest averaged, the two joined in mean elements. Option 1, by iteration (option 2, the
// two as one problem, is `joint_transfer` below; spec 0028 measures them against each other): the transfer
// solved averaged in two phases (the horizon, of a fixed duration, then the rest); the horizon's law flown in the full
// dynamics from the osculating start; the flight's coasting mean (27) at the horizon's end against the averaged
// horizon's end; that difference over the horizon added to the horizon's averaged rates as a constant (60); the two
// phases solved again, warm, until the averaged horizon ends where the flight does (61). The rest then starts from the
// flight's mean: what the commanded horizon really leaves.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <expected>
#include <format>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#include <Eigen/Core>
#include <Eigen/SparseCore>

#include "lunorbit/dynamics/averaged.hpp"
#include "lunorbit/dynamics/host/equinoctial_means.hpp"
#include "lunorbit/dynamics/host/steered.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/problem/host/collocation.hpp"
#include "lunorbit/problem/host/phases.hpp"
#include "lunorbit/problem/host/sparse.hpp"
#include "lunorbit/problem/host/sparse_sqp.hpp"
#include "lunorbit/problem/host/sqp.hpp"
#include "lunorbit/problem/host/transfer.hpp"

namespace lunorbit::problem
{

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
// (61): the hybrid transfer of the averaged setup (its model, its target, the rest's K nodes; its x0's mass the
// start's, its elements replaced by the start's mean) from the osculating state x0 at the epoch, in the transfer's axes
// (18): the horizon [s] commanded in the full dynamics, of its own nodes and mesh; the rest's mesh; the most solves
// after the first; the agreement asked of the averaged horizon's end with the flight's mean (| dp | / p and | df | to |
// dk |). The fastest transfer (the model's fraction), or since revision 20 the most final mass for the setup's given
// duration (its fraction form and bounds, the rest's joined to the horizon's since revision 21). The whole transfer's
// first guess where given (a previous plan's law over guess_duration, its fractions): the replan's warm start; none:
// Edelbaum's.
struct HybridSetup
{
    TransferSetup transfer{};
    Tdb epoch{};
    Vec6d x0{ Vec6d::Zero() };
    double horizon{ 7.0 * 86400.0 };
    std::size_t horizon_nodes{ 3 };
    std::size_t horizon_intervals{ 8 };
    std::size_t intervals{ 36 };
    unsigned threads{ 0 };
    int corrections{ 8 };
    double tolerance{ 1e-7 };
    dynamics::EquinoctialMeanOptions means{};
    double fixed_step{ 0.0 }; // (62): the joint problem's fixed step [s]; 0: 1/256 of the start's period
    std::vector< dynamics::Costates< double > > guess_nodes{};
    double guess_duration{ 0.0 };
    std::vector< double > guess_fractions{};
};

// One solve of (61): the transfer's duration and propellant, the flight's mean at the horizon's end less the averaged
// horizon's (p [km], f, g, h, k, the mass [kg]), its agreement, and the SQP's iterations and verdicts.
struct HybridStep
{
    int solve{ 0 };
    double duration{ 0.0 };
    double propellant{ 0.0 };
    dynamics::AveragedState< double > mismatch{ dynamics::AveragedState< double >::Zero() };
    double agreement{ 0.0 };
    int iterations{ 0 };
    bool converged{ false };
    bool met{ false };
};

// What (61) found: the last solve's two phases (the horizon, then the rest), the start's mean, the horizon's law flown
// in the full dynamics and its end's mean, the horizon's rate correction (60), each solve's step, and whether the
// averaged horizon ended where the flight did.
struct HybridResult
{
    PhasedResult design{};
    dynamics::AveragedState< double > start{ dynamics::AveragedState< double >::Zero() };
    FlownTransfer flight{};
    dynamics::AveragedState< double > flown_end{ dynamics::AveragedState< double >::Zero() };
    std::array< double, 5 > bias{};
    std::vector< HybridStep > steps{};
    bool agreed{ false };
};
// NOLINTEND(readability-redundant-member-init)

namespace detail::hybrid_impl
{

[[nodiscard]] inline Error error( std::string message )
{
    return Error{ .component = "problem.hybrid", .message = std::move( message ) };
}

// A law's unit costates at the times `at` [s] (the nodes at s_j = j / ( K - 1 ) of the duration, linear between them).
[[nodiscard]] inline std::vector< dynamics::Costates< double > > law_at(
    const std::vector< dynamics::Costates< double > >& nodes, double duration, const std::vector< double >& at )
{
    const auto last = static_cast< double >( nodes.size() - 1 );
    std::vector< dynamics::Costates< double > > out;
    out.reserve( at.size() );
    for ( const double t : at )
    {
        const double s = std::clamp( t / duration, 0.0, 1.0 ) * last;
        const auto j = std::min( static_cast< std::size_t >( s ), nodes.size() - 2 );
        const double theta = s - static_cast< double >( j );
        const dynamics::Costates< double > c = ( 1.0 - theta ) * nodes[j] + theta * nodes[j + 1];
        out.emplace_back( c / c.norm() );
    }
    return out;
}

// K times evenly from a to b.
[[nodiscard]] inline std::vector< double > evenly( double a, double b, std::size_t k )
{
    std::vector< double > out;
    out.reserve( k );
    for ( std::size_t j = 0; j < k; ++j )
    {
        out.push_back( a + ( b - a ) * static_cast< double >( j ) / static_cast< double >( k - 1 ) );
    }
    return out;
}

// The agreement of (61): | dp | / p, | df |, ..., | dk |, the largest.
[[nodiscard]] inline double agreement( const dynamics::AveragedState< double >& mismatch, double p )
{
    return std::max( std::fabs( mismatch[0] ) / p, mismatch.segment< 4 >( 1 ).cwiseAbs().maxCoeff() );
}

[[nodiscard]] inline std::expected< void, Error > check( const HybridSetup& s )
{
    const auto& t = s.transfer;
    const bool valid = s.horizon > 0.0 && s.horizon_nodes >= 2 && s.horizon_intervals >= s.horizon_nodes - 1 &&
                       s.horizon_intervals % ( s.horizon_nodes - 1 ) == 0 && t.nodes >= 2 &&
                       s.intervals % ( t.nodes - 1 ) == 0 && s.corrections >= 0 && s.tolerance > 0.0;
    if ( !valid )
    {
        return std::unexpected{ error(
            "a positive horizon, two nodes or more in each phase, meshes of whole node intervals, a tolerance" ) };
    }
    if ( t.start || has_ranges( t.target ) || !t.path.empty() )
    {
        return std::unexpected{ error(
            "a fixed start, a target without ranges and no path constraints, for now (spec 0028 revision 18, (82))" ) };
    }
    if ( t.duration > 0.0 && !( t.duration > 1.5 * s.horizon ) )
    {
        return std::unexpected{ error(
            std::format(
                "a given duration of {:.3f} days: the hybrid wants one and a half horizons or more (fly a shorter one "
                "whole)",
                t.duration / 86400.0 ) ) };
    }
    if ( !s.guess_nodes.empty() && ( s.guess_nodes.size() != t.nodes || !( s.guess_duration > 0.0 ) ) )
    {
        return std::unexpected{ error( "a first guess of the setup's nodes over a positive duration" ) };
    }
    return {};
}

// A law's fractions at the times `at` [s] (one: that one; one per node: linear between them; none: none).
[[nodiscard]] inline std::vector< double > fractions_at(
    const std::vector< double >& fractions, double duration, const std::vector< double >& at )
{
    if ( fractions.size() <= 1 )
    {
        return fractions;
    }
    const auto last = static_cast< double >( fractions.size() - 1 );
    std::vector< double > out;
    out.reserve( at.size() );
    for ( const double t : at )
    {
        const double s = std::clamp( t / duration, 0.0, 1.0 ) * last;
        const auto j = std::min( static_cast< std::size_t >( s ), fractions.size() - 2 );
        const double theta = s - static_cast< double >( j );
        out.push_back( ( 1.0 - theta ) * fractions[j] + theta * fractions[j + 1] );
    }
    return out;
}

// The two phases of (61), the horizon then the rest, with the whole transfer's law split at the horizon as their first
// guess: the fastest (the model's fraction) or the most final mass for the setup's duration (its fraction form).
[[nodiscard]] inline PhasedSetup two_phases(
    const HybridSetup& s, const TransferSetup& t, const CollocationResult& whole )
{
    const double horizon = s.horizon;
    const double total = whole.outcome.duration;
    PhasedSetup p{ .x0 = t.x0,
                   .target = t.target,
                   .phases = {},
                   .duration = t.duration,
                   .integration = t.integration,
                   .threads = s.threads };
    // A phase of k nodes on its mesh, its law the whole one's from a to b; the horizon's duration given.
    const auto phase = [&]( std::size_t k, std::size_t intervals, double a, double b )
    {
        const auto at = evenly( a, b, k );
        PhaseSetup out{ .model = t.model,
                        .nodes = k,
                        .intervals = intervals,
                        .fraction = t.fraction,
                        .fraction_min = t.fraction_min,
                        .fraction_max = t.fraction_max,
                        .guess_nodes = law_at( whole.nodes, total, at ),
                        .guess_duration = b - a,
                        .guess_fractions = fractions_at( whole.fractions, total, at ) };
        return out;
    };
    p.phases.push_back( phase( s.horizon_nodes, s.horizon_intervals, 0.0, horizon ) );
    p.phases.front().duration_min = horizon;
    p.phases.front().duration_max = horizon;
    p.phases.push_back( phase( t.nodes, s.intervals, horizon, total ) );
    // Revision 21: one fraction for the whole transfer (the operator's "from now on, 83 %"), or one per node continuous
    // across the join: the phases' own would let the split between the horizon and the rest drift from replan to
    // replan.
    p.phases.back().fraction_joined = t.fraction != FractionForm::Given;
    return p;
}

} // namespace detail::hybrid_impl

// (61): the hybrid transfer by iteration (option 1). The rest is averaged from the averaged horizon's end, which agrees
// with the flight's mean to the tolerance once `agreed`.
template< class F >
[[nodiscard]] std::expected< HybridResult, Error > hybrid_transfer(
    const F& f, const HybridSetup& s, const SqpOptions& options = { .optimality = 1e-6 } )
{
    namespace impl = detail::hybrid_impl;
    if ( auto checked = impl::check( s ); !checked )
    {
        return std::unexpected{ checked.error() };
    }
    const double mu = s.transfer.model.mu;
    const double horizon = s.horizon;
    // (27): the start's mean, the transfer's start.
    const auto mean = dynamics::coasting_mean( f, s.epoch, s.x0, mu, s.means );
    if ( !mean )
    {
        return std::unexpected{ mean.error() };
    }
    TransferSetup t = s.transfer;
    t.x0.head< 5 >() = mean->elements;
    if ( dynamics::detail::averaged_impl::timed( t.model ) ) // (72): the averaged phases start at the hybrid's epoch
    {
        t.model.bodies.epoch = ( s.epoch - dynamics::j2000() ).to_seconds();
    }
    // The one-phase transfer from the mean, whose law split at the horizon is the two phases' first guess; from the
    // previous plan's law where given.
    const auto whole = collocated_transfer(
        CollocationSetup{ .transfer = t,
                          .intervals = s.intervals,
                          .threads = s.threads,
                          .guess_nodes = s.guess_nodes,
                          .guess_duration = s.guess_duration,
                          .guess_fractions = s.guess_fractions },
        options );
    if ( !whole )
    {
        return std::unexpected{ whole.error() };
    }
    const double total = whole->outcome.duration;
    if ( !whole->sqp.met || !( total > 1.5 * horizon ) )
    {
        return std::unexpected{ impl::error(
            std::format(
                "the averaged transfer {} (its duration {:.3f} days): the hybrid wants it met and longer than one and "
                "a "
                "half horizons (fly a shorter one whole)",
                whole->sqp.met ? "met" : "not met", total / 86400.0 ) ) };
    }
    PhasedSetup p = impl::two_phases( s, t, *whole );
    HybridResult out{ .start = t.x0 };
    for ( int k = 0;; ++k )
    {
        auto design = collocated_phases( p, options );
        if ( !design )
        {
            return std::unexpected{ design.error() };
        }
        // The horizon's law flown in the full dynamics from the osculating start, and its end's mean.
        TransferSetup flown = t;
        flown.model = p.phases[0].model;
        flown.nodes = s.horizon_nodes;
        auto flight = flown_transfer(
            f, flown, design->phases[0].nodes, horizon, s.epoch, s.x0, s.means, design->phases[0].fractions );
        if ( !flight )
        {
            return std::unexpected{ flight.error() };
        }
        const auto end = dynamics::coasting_mean( f, flight->end_epoch, flight->end, mu, s.means );
        if ( !end )
        {
            return std::unexpected{ end.error() };
        }
        dynamics::AveragedState< double > flown_end;
        flown_end << end->elements, flight->end_mass;
        const dynamics::AveragedState< double > mismatch = flown_end - design->phases[0].states.back();
        const double agreement = impl::agreement( mismatch, flown_end[0] );
        out.steps.push_back(
            HybridStep{ .solve = k,
                        .duration = design->outcome.duration,
                        .propellant = design->outcome.propellant,
                        .mismatch = mismatch,
                        .agreement = agreement,
                        .iterations = design->sqp.iterations,
                        .converged = design->sqp.converged,
                        .met = design->sqp.met } );
        out.design = std::move( *design );
        out.flight = std::move( *flight );
        out.flown_end = flown_end;
        if ( agreement <= s.tolerance || k == s.corrections )
        {
            out.agreed = agreement <= s.tolerance;
            break;
        }
        // (60): the difference over the horizon added to the horizon's averaged rates; each phase warm from this solve.
        auto& m = p.phases[0].model;
        m.bias_p += mismatch[0] / horizon;
        m.bias_f += mismatch[1] / horizon;
        m.bias_g += mismatch[2] / horizon;
        m.bias_h += mismatch[3] / horizon;
        m.bias_k += mismatch[4] / horizon;
        for ( std::size_t j = 0; j < 2; ++j )
        {
            p.phases[j].guess_nodes = out.design.phases[j].nodes;
            p.phases[j].guess_duration = out.design.phases[j].outcome.duration;
            p.phases[j].guess_fractions = out.design.phases[j].fractions;
        }
    }
    const auto& m = p.phases[0].model;
    out.bias = { m.bias_p, m.bias_f, m.bias_g, m.bias_h, m.bias_k };
    return out;
}

// Compiled once for the model's dynamics, plain and turned (ADR-0033; src/transfers.cpp).
extern template std::expected< HybridResult, Error > hybrid_transfer(
    const dynamics::ModelDynamics< double >&, const HybridSetup&, const SqpOptions& );
extern template std::expected< HybridResult, Error > hybrid_transfer(
    const dynamics::Rotated< dynamics::ModelDynamics< double > >&, const HybridSetup&, const SqpOptions& );

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
// (62): the joint hybrid transfer (option 2): its SQP, option 1's result (its first guess), the horizon's law (unit
// costates at t0 + H j / ( K_H - 1 )) and its flight's osculating end, that end's mean with the mass, the averaged
// rest, and the transfer's duration and propellant.
struct JointResult
{
    SqpResult sqp{};
    HybridResult first{};
    std::vector< dynamics::Costates< double > > horizon_nodes{};
    Vec6d horizon_end{ Vec6d::Zero() };
    dynamics::AveragedState< double > flown_end{ dynamics::AveragedState< double >::Zero() };
    CollocationResult rest{};
    double duration{ 0.0 };
    double propellant{ 0.0 };
};
// NOLINTEND(readability-redundant-member-init)

namespace detail::hybrid_impl
{

using D8 = math::Dual< double, math::Static< 8 > >;

// (62)'s problem: the horizon's nodes on their spheres (about option 1's), the flight's data, the rest's collocation
// placed after the horizon's unknowns (its point 0 joined, among the unknowns), and the cache of the BFGS block.
// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
template< class F >
struct Joint
{
    const F* f{ nullptr };
    HybridSetup setup{};
    TransferSetup transfer{}; // the averaged setup (its x0 the start's mean)
    std::vector< dynamics::Costates< double > > centres{};
    std::vector< collocation_impl::Basis > bases{};
    std::vector< Tdb > epochs{};
    Tdb end{};          // the horizon's
    double flow{ 0.0 }; // kg/s, the design's
    // (62): the flights and the means on a fixed step sequence: a smooth map, its duals exact and its differences
    // clean (adaptive steps left the join's values 1e-8 noisy, their derivatives tens of per cent off).
    dynamics::EquinoctialMeanOptions means{};
    std::optional< dynamics::SwitchTable > coasting{};
    std::shared_ptr< collocation_impl::Data > rest{};

    [[nodiscard]] Eigen::Index horizon_unknowns() const noexcept
    {
        return static_cast< Eigen::Index >( 4 * centres.size() );
    }
    [[nodiscard]] Eigen::Index unknowns() const noexcept { return horizon_unknowns() + rest->own() + 6; }
    [[nodiscard]] Eigen::Index equations() const noexcept { return 6 + rest->equations(); }
    [[nodiscard]] double end_mass() const noexcept { return transfer.x0[5] - flow * setup.horizon; }
};
// NOLINTEND(readability-redundant-member-init)

// The horizon's law in time from z's w (in the scalar L of the flight: doubles, or duals seeded by `seed` on w's
// components).
template< class L, class F, class Seed >
[[nodiscard]] dynamics::AdjointNodes< L > horizon_law( const Joint< F >& j, const Eigen::VectorXd& z, const Seed& seed )
{
    dynamics::AdjointNodes< L > law;
    for ( std::size_t n = 0; n < j.centres.size(); ++n )
    {
        Vec< L, 4 > w;
        for ( int c = 0; c < 4; ++c )
        {
            const auto k = static_cast< Eigen::Index >( 4 * n ) + c;
            w[c] = seed( z[k], k );
        }
        law.epochs.push_back( j.epochs[n] );
        law.values.push_back( collocation_impl::on_sphere( j.centres[n], j.bases[n], w ) );
    }
    return law;
}

// The horizon flown under the law (scalar L) from the osculating start: the end's state.
template< class L, class F >
[[nodiscard]] std::expected< Vec< L, 6 >, Error > fly_horizon(
    const Joint< F >& j, const dynamics::AdjointNodes< L >& law )
{
    const dynamics::Steered< F, L > steered{ .f = j.f,
                                             .law = &law,
                                             .mu = j.transfer.model.mu,
                                             .thrust = j.transfer.model.thrust,
                                             .flow = j.flow,
                                             .mass = j.transfer.x0[5],
                                             .start = j.setup.epoch,
                                             .coasting = j.coasting ? &*j.coasting : nullptr,
                                             .model = &j.transfer.model };
    Vec< L, 6 > x0;
    for ( int c = 0; c < 6; ++c )
    {
        x0[c] = L{ j.setup.x0[c] };
    }
    auto arc = dynamics::integrate( steered, j.setup.epoch, x0, j.end, j.means.integration );
    if ( !arc )
    {
        return std::unexpected{ error( "the horizon's flight: " + arc.error().message ) };
    }
    return arc->end.x;
}

// The mean (27) of the horizon's end, scaled as the rest's states (p over p0).
template< class F >
[[nodiscard]] std::expected< Vec< double, 5 >, Error > scaled_mean( const Joint< F >& j, const Vec6d& x )
{
    const auto m = dynamics::coasting_mean( *j.f, j.end, x, j.transfer.model.mu, j.means );
    if ( !m )
    {
        return std::unexpected{ m.error() };
    }
    Vec< double, 5 > out = m->elements;
    out[0] /= j.rest->p0;
    return out;
}

// The join's rows (62): the rest's point 0 less the flight's end's mean, and its mass less the horizon's end mass.
template< class F >
[[nodiscard]] std::expected< Vec6d, Error > join_values( const Joint< F >& j, const Eigen::VectorXd& z, Vec6d& end )
{
    const auto law = horizon_law< double >( j, z, []( double v, Eigen::Index ) { return v; } );
    const auto flown = fly_horizon< double >( j, law );
    if ( !flown )
    {
        return std::unexpected{ flown.error() };
    }
    end = *flown;
    const auto mean = scaled_mean( j, end );
    if ( !mean )
    {
        return std::unexpected{ mean.error() };
    }
    const Eigen::Index y0 = j.rest->state( 0 );
    Vec6d g;
    for ( int c = 0; c < 5; ++c )
    {
        g[c] = z[y0 + c] - ( *mean )[c];
    }
    g[5] = z[y0 + 5] - j.end_mass() / j.rest->m0;
    return g;
}

// The rest's rows: its defects, then the targets after the total ( H + its T ).
template< class F >
void rest_values(
    const Joint< F >& j, const collocation_impl::Unpacked& u,
    const std::vector< dynamics::AveragedState< double > >& rates, Eigen::VectorXd& g )
{
    const auto& d = *j.rest;
    collocation_impl::defects( d, u, rates, g );
    dynamics::AveragedState< double > end = u.y.back();
    end[0] *= d.p0;
    end[5] *= d.m0;
    const auto targets = transfer_targets( j.transfer.target, end, j.setup.horizon + u.duration );
    for ( std::size_t r = 0; r < d.targets; ++r )
    {
        g[d.target_row( r )] = targets[r];
    }
}

// Runs task( k ) for k in [ 0, count ) over the threads (0: the hardware's), each into its own place.
template< class Task >
void over_threads( std::size_t count, unsigned threads, const Task& task )
{
    const unsigned available = threads > 0 ? threads : std::max( 1U, std::thread::hardware_concurrency() );
    const std::size_t workers = std::min< std::size_t >( available, count );
    std::vector< std::jthread > pool;
    pool.reserve( workers );
    for ( std::size_t t = 0; t < workers; ++t )
    {
        pool.emplace_back(
            [&task, t, workers, count]
            {
                for ( std::size_t k = t; k < count; k += workers )
                {
                    task( k );
                }
            } );
    }
}

// The flight's partials to the eight w of chunk `task` (duals of eight).
template< class F >
[[nodiscard]] std::expected< Eigen::Matrix< double, 6, 8 >, Error > flight_chunk(
    const Joint< F >& j, const Eigen::VectorXd& z, std::size_t task )
{
    const auto first = static_cast< Eigen::Index >( 8 * task );
    const auto law = horizon_law< D8 >(
        j, z,
        [first]( double v, Eigen::Index k )
        {
            return k >= first && k < first + 8 ? D8::variable( v, static_cast< std::size_t >( k - first ) ) : D8{ v };
        } );
    const auto flown = fly_horizon< D8 >( j, law );
    if ( !flown )
    {
        return std::unexpected{ flown.error() };
    }
    Eigen::Matrix< double, 6, 8 > out;
    for ( int c = 0; c < 6; ++c )
    {
        for ( std::size_t k = 0; k < 8; ++k )
        {
            out( c, static_cast< Eigen::Index >( k ) ) = ( *flown )[c].d[k];
        }
    }
    return out;
}

// The step of the mean's central differences along the end's component c: 1e-6 of the position's or the velocity's
// size.
[[nodiscard]] inline double mean_step( const Vec6d& end, int c )
{
    return 1e-6 * ( c < 3 ? end.head< 3 >().norm() : end.tail< 3 >().norm() );
}

// The join's Jacobian on the horizon's w: - d mean / d x ( central differences ) times d x_H / d w ( duals of eight),
// the chunks of duals and the means of the twelve neighbouring ends over threads, each task into its own place.
template< class F >
[[nodiscard]] std::expected< Eigen::MatrixXd, Error > join_partials(
    const Joint< F >& j, const Eigen::VectorXd& z, const Vec6d& end )
{
    const Eigen::Index n = j.horizon_unknowns();
    const auto chunks = static_cast< std::size_t >( ( n + 7 ) / 8 );
    std::vector< Eigen::Matrix< double, 6, 8 > > dx( chunks, Eigen::Matrix< double, 6, 8 >::Zero() );
    std::vector< Vec< double, 5 > > means( 12, Vec< double, 5 >::Zero() );
    std::vector< std::string > failures( chunks + 12 );
    over_threads(
        chunks + 12, j.setup.threads,
        [&]( std::size_t task )
        {
            if ( task < chunks )
            {
                const auto chunk = flight_chunk( j, z, task );
                chunk ? void( dx[task] = *chunk ) : void( failures[task] = chunk.error().message );
                return;
            }
            const std::size_t m = task - chunks; // the end moved along component m / 2, up then down
            const auto c = static_cast< int >( m / 2 );
            Vec6d moved = end;
            moved[c] += ( m % 2 == 0 ? 1.0 : -1.0 ) * mean_step( end, c );
            const auto mean = scaled_mean( j, moved );
            mean ? void( means[m] = *mean ) : void( failures[task] = mean.error().message );
        } );
    for ( const auto& failure : failures )
    {
        if ( !failure.empty() )
        {
            return std::unexpected{ error( "the join's partials: " + failure ) };
        }
    }
    Eigen::Matrix< double, 6, Eigen::Dynamic > flight( 6, n );
    for ( Eigen::Index k = 0; k < n; ++k )
    {
        flight.col( k ) = dx[static_cast< std::size_t >( k / 8 )].col( k % 8 );
    }
    Eigen::Matrix< double, 5, 6 > dm;
    for ( int c = 0; c < 6; ++c )
    {
        const std::size_t up = 2 * static_cast< std::size_t >( c );
        dm.col( c ) = ( means[up] - means[up + 1] ) / ( 2.0 * mean_step( end, c ) );
    }
    Eigen::MatrixXd out = Eigen::MatrixXd::Zero( 6, n );
    out.topRows< 5 >() = -( dm * flight );
    return out;
}

// The BFGS block of the horizon's w (62): Powell's damping; the Lagrangian's gradient from the join's rows.
// NOLINTBEGIN(readability-redundant-member-init): explicit {} as the other members
struct Curvature
{
    Eigen::MatrixXd b{};
    Eigen::VectorXd z{};        // the point of the last update
    Eigen::MatrixXd partials{}; // the join's on w there
    Eigen::VectorXd cached_z{}; // the last derivatives' point
    Eigen::MatrixXd cached{};   // and their join partials

    void update( const Eigen::VectorXd& w, const Eigen::MatrixXd& j, const Eigen::VectorXd& y )
    {
        if ( z.size() == w.size() )
        {
            const Eigen::VectorXd s = w - z;
            Eigen::VectorXd r = ( j - partials ).transpose() * y;
            const Eigen::VectorXd bs = b * s;
            const double sbs = s.dot( bs );
            const double sr = s.dot( r );
            if ( sbs > 0.0 )
            {
                if ( sr < 0.2 * sbs )
                {
                    const double theta = 0.8 * sbs / ( sbs - sr );
                    r = theta * r + ( 1.0 - theta ) * bs;
                }
                b += r * r.transpose() / s.dot( r ) - bs * bs.transpose() / sbs;
            }
        }
        z = w;
        partials = j;
    }
};
// NOLINTEND(readability-redundant-member-init)

} // namespace detail::hybrid_impl

// (62): the joint hybrid transfer (option 2): one problem whose horizon is the full dynamics itself, by single shooting
// from the osculating start under the horizon's law (its K_H nodes' w the unknowns), joined to the averaged rest by
// the mean conversion (the rest's point 0 equal to the coasting mean (27) of the horizon's end, its mass the horizon's
// end's); the rest a collocation (the setup's nodes and mesh) to the target after the total H + T. The join's partials:
// the flight's by duals, the mean's by central differences; the Lagrangian's Hessian the rest's exact and a damped
// BFGS block for the horizon's w. Option 1's result (61) is its first guess; the switch of a fraction below one is
// option 1's horizon's, kept.
// (62)'s problem from option 1's result: its data, the sparse problem and option 1's point as its first guess.
// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
template< class F >
struct JointProblem
{
    std::shared_ptr< detail::hybrid_impl::Joint< F > > data{};
    SparseProblem problem{};
    Eigen::VectorXd z{};
};
// NOLINTEND(readability-redundant-member-init)

namespace detail::hybrid_impl
{

// (62)'s horizon: its nodes on their spheres about option 1's, their epochs, and the fixed step of the flights.
template< class F >
[[nodiscard]] std::expected< void, Error > horizon_of( Joint< F >& j, const CollocationResult& horizon )
{
    const HybridSetup& s = j.setup;
    const auto last = static_cast< double >( s.horizon_nodes - 1 );
    for ( std::size_t n = 0; n < horizon.nodes.size(); ++n )
    {
        const dynamics::Costates< double > u = horizon.nodes[n] / horizon.nodes[n].norm();
        const auto offset = time_frames::Duration::nearest( s.horizon * static_cast< double >( n ) / last );
        if ( !offset )
        {
            return std::unexpected{ error( "the horizon out of range" ) };
        }
        j.centres.push_back( u );
        j.bases.push_back( collocation_impl::complement( u ) );
        j.epochs.push_back( s.epoch + *offset );
    }
    j.end = j.epochs.back();
    const double step =
        s.fixed_step > 0.0 ? s.fixed_step : dynamics::keplerian_period( s.x0, j.transfer.model.mu ) / 256.0;
    j.means = s.means;
    j.means.integration =
        dynamics::Options{ .rtol = 1.0, .atol = 1.0, .h_max = step, .h_initial = step, .max_steps = 10'000'000 };
    return {};
}

// Option 1's switch over the horizon, kept (a fraction below one).
template< class F >
[[nodiscard]] std::expected< void, Error > switch_of( Joint< F >& j, const HybridResult& first )
{
    if ( !( j.transfer.model.fraction < 1.0 ) )
    {
        return {};
    }
    TransferSetup h = j.transfer;
    h.model.bias_p = first.bias[0];
    h.model.bias_f = first.bias[1];
    h.model.bias_g = first.bias[2];
    h.model.bias_h = first.bias[3];
    h.model.bias_k = first.bias[4];
    const auto law = law_in_time( first.design.phases[0].nodes, j.setup.horizon, j.setup.epoch );
    if ( !law )
    {
        return std::unexpected{ law.error() };
    }
    auto table = transfer_impl::flight_switch( h, *law, j.setup.epoch );
    if ( !table )
    {
        return std::unexpected{ table.error() };
    }
    j.coasting = std::move( *table );
    return {};
}

// (62)'s data from option 1's result: the horizon, the switch, and the rest's collocation after the horizon's w (its
// point 0 joined after its own unknowns).
template< class F >
[[nodiscard]] std::expected< std::shared_ptr< Joint< F > >, Error > joint_of(
    const F& f, const HybridSetup& s, const HybridResult& first )
{
    auto j = std::make_shared< Joint< F > >();
    j->f = &f;
    j->setup = s;
    j->transfer = s.transfer;
    j->transfer.x0 = first.start;
    j->flow = std::min( s.transfer.model.fraction, 1.0 ) * s.transfer.model.thrust / s.transfer.model.exhaust;
    if ( auto ok = horizon_of( *j, first.design.phases[0] ); !ok )
    {
        return std::unexpected{ ok.error() };
    }
    if ( auto ok = switch_of( *j, first ); !ok )
    {
        return std::unexpected{ ok.error() };
    }
    const auto& rest = first.design.phases[1];
    TransferSetup r = j->transfer;
    r.x0 = rest.states.front();
    auto data = collocation_impl::data_of(
        CollocationSetup{ .transfer = r, .intervals = s.intervals, .threads = s.threads }, rest.nodes );
    if ( !data )
    {
        return std::unexpected{ data.error() };
    }
    j->rest = std::make_shared< collocation_impl::Data >( **data );
    j->rest->first = j->horizon_unknowns();
    j->rest->first_row = 6;
    j->rest->joined = j->rest->first + j->rest->own();
    return j;
}

// The first guess: option 1's rest (its states scaled, its duration), the horizon's w zero about option 1's law.
template< class F >
[[nodiscard]] Eigen::VectorXd joint_start( const Joint< F >& j, const CollocationResult& rest )
{
    const auto& d = *j.rest;
    Eigen::VectorXd z = Eigen::VectorXd::Zero( j.unknowns() );
    for ( std::size_t k = 0; k < d.points(); ++k )
    {
        dynamics::AveragedState< double > y = rest.states[k];
        y[0] /= d.p0;
        y[5] /= d.m0;
        z.segment< 6 >( d.state( k ) ) = y;
    }
    z[d.duration()] = rest.outcome.duration;
    return z;
}

// The problem's unknowns and rows by name: the horizon's w, the rest's own, its point 0; the join's, the rest's.
template< class F >
void joint_names( const Joint< F >& j, SparseProblem& p )
{
    for ( std::size_t n = 0; n < j.centres.size(); ++n )
    {
        for ( int c = 0; c < 4; ++c )
        {
            p.variables.push_back( Variable{ .name = std::format( "horizon.w[{}][{}]", n, c ) } );
        }
    }
    const SparseProblem own = collocation_problem( j.rest );
    p.variables.insert(
        p.variables.end(), own.variables.begin(),
        own.variables.begin() + static_cast< std::ptrdiff_t >( j.rest->own() ) );
    for ( const char* name : { "p", "f", "g", "h", "k", "m" } )
    {
        p.variables.push_back( Variable{ .name = std::format( "y[0].{}", name ) } );
        p.constraints.push_back(
            Constraint{ .name = std::format( "join.{}", name ), .target = 0.0, .tolerance = j.setup.tolerance } );
    }
    p.constraints.insert( p.constraints.end(), own.constraints.begin(), own.constraints.end() );
}

// The rows' values at z: the join's, then the rest's (`end`: the horizon's flown end).
template< class F >
[[nodiscard]] std::expected< Eigen::VectorXd, Error > joint_values(
    const Joint< F >& j, const Eigen::VectorXd& x, Vec6d& end )
{
    Eigen::VectorXd g( j.equations() );
    const auto join = join_values( j, x, end );
    if ( !join )
    {
        return std::unexpected{ join.error() };
    }
    g.head< 6 >() = *join;
    const collocation_impl::Unpacked u = collocation_impl::unpack( *j.rest, x );
    rest_values( j, u, collocation_impl::rates( *j.rest, u ), g );
    return g;
}

// The values and the Jacobian at z; the join's partials kept for the BFGS block.
template< class F >
[[nodiscard]] std::expected< SparseEvaluation, Error > joint_derivatives(
    const Joint< F >& j, Curvature& curvature, const Eigen::VectorXd& x )
{
    namespace ci = collocation_impl;
    Vec6d end;
    auto g = joint_values( j, x, end );
    if ( !g )
    {
        return std::unexpected{ g.error() };
    }
    const auto partials = join_partials( j, x, end );
    if ( !partials )
    {
        return std::unexpected{ partials.error() };
    }
    curvature.cached_z = x;
    curvature.cached = *partials;
    ci::Triplets e;
    for ( Eigen::Index row = 0; row < 6; ++row )
    {
        for ( Eigen::Index k = 0; k < j.horizon_unknowns(); ++k )
        {
            e.emplace_back( row, k, ( *partials )( row, k ) );
        }
        e.emplace_back( row, j.rest->state( 0 ) + row, 1.0 );
    }
    const auto& d = *j.rest;
    const ci::Unpacked u = ci::unpack( d, x );
    ci::phase_entries( d, u, ci::rates( d, u ), e );
    ci::target_entries(
        j.transfer.target, u.y.back(), d.p0, d.m0, j.setup.horizon + u.duration, d.state( d.points() - 1 ),
        { d.duration() }, d.target_row( 0 ), e );
    SparseMatrix jacobian( j.equations(), j.unknowns() );
    jacobian.setFromTriplets( e.begin(), e.end() );
    return SparseEvaluation{ .g = std::move( *g ), .jacobian = std::move( jacobian ) };
}

// The Lagrangian's Hessian at z: the BFGS block of the horizon's w (updated at a point whose partials are kept), and
// the rest's exact curvature.
template< class F >
[[nodiscard]] SparseMatrix joint_hessian(
    const Joint< F >& j, Curvature& curvature, const Eigen::VectorXd& x, const Eigen::VectorXd& y )
{
    namespace ci = collocation_impl;
    const Eigen::Index n = j.horizon_unknowns();
    if ( curvature.cached_z.size() == x.size() && curvature.cached_z == x )
    {
        curvature.update( x.head( n ), curvature.cached, y.head< 6 >() );
    }
    ci::Triplets e;
    for ( Eigen::Index a = 0; a < n; ++a )
    {
        for ( Eigen::Index b = 0; b <= a; ++b )
        {
            e.emplace_back( a, b, curvature.b( a, b ) );
        }
    }
    const auto& d = *j.rest;
    const ci::Unpacked u = ci::unpack( d, x );
    ci::phase_curvature( d, u, y, e );
    ci::target_curvature(
        j.transfer.target, u.y.back(), d.p0, d.m0, j.setup.horizon + u.duration, d.state( d.points() - 1 ),
        { d.duration() }, y, d.target_row( 0 ), e );
    SparseMatrix out( j.unknowns(), j.unknowns() );
    out.setFromTriplets( e.begin(), e.end() );
    return out;
}

} // namespace detail::hybrid_impl

template< class F >
[[nodiscard]] std::expected< JointProblem< F >, Error > joint_problem(
    const F& f, const HybridSetup& s, const HybridResult& first )
{
    namespace impl = detail::hybrid_impl;
    if ( s.transfer.duration > 0.0 || s.transfer.fraction != FractionForm::Given ||
         dynamics::detail::averaged_impl::timed( s.transfer.model ) )
    {
        return std::unexpected{ impl::error(
            "the joint hybrid: the fastest transfer without the Sun, the Moon and eclipses only (spec 0028 revisions "
            "19, "
            "23, 24)" ) };
    }
    auto data = impl::joint_of( f, s, first );
    if ( !data )
    {
        return std::unexpected{ data.error() };
    }
    const std::shared_ptr< impl::Joint< F > > j = *data;
    SparseProblem p;
    impl::joint_names( *j, p );
    const double h = s.horizon;
    const Eigen::Index duration = j->rest->duration();
    p.objective = [h, duration]( const Eigen::VectorXd& x ) -> std::expected< ObjectiveValue, Error >
    {
        ObjectiveValue out{ .f = h + x[duration], .gradient = Eigen::VectorXd::Zero( x.size() ) };
        out.gradient[duration] = 1.0;
        return out;
    };
    p.values = [j]( const Eigen::VectorXd& x )
    {
        Vec6d end;
        return lunopt::with_error( impl::joint_values( *j, x, end ) );
    };
    auto curvature = std::make_shared< impl::Curvature >();
    curvature->b = 1e-2 * Eigen::MatrixXd::Identity( j->horizon_unknowns(), j->horizon_unknowns() );
    p.derivatives = [j, curvature]( const Eigen::VectorXd& x ) { return impl::joint_derivatives( *j, *curvature, x ); };
    p.hessian = [j, curvature](
                    const Eigen::VectorXd& x, double, const Eigen::VectorXd& y ) -> std::expected< SparseMatrix, Error >
    { return impl::joint_hessian( *j, *curvature, x, y ); };
    Eigen::VectorXd z = impl::joint_start( *j, first.design.phases[1] );
    return JointProblem< F >{ .data = j, .problem = std::move( p ), .z = std::move( z ) };
}

template< class F >
[[nodiscard]] std::expected< JointResult, Error > joint_transfer(
    const F& f, const HybridSetup& s, const SqpOptions& options = { .optimality = 1e-6 } )
{
    namespace impl = detail::hybrid_impl;
    if ( s.transfer.duration > 0.0 || s.transfer.fraction != FractionForm::Given ||
         dynamics::detail::averaged_impl::timed( s.transfer.model ) )
    {
        return std::unexpected{ impl::error(
            "the joint hybrid: the fastest transfer without the Sun, the Moon and eclipses only (spec 0028 revisions "
            "19, "
            "23, 24)" ) };
    }
    auto first = hybrid_transfer( f, s, options );
    if ( !first )
    {
        return std::unexpected{ first.error() };
    }
    auto problem = joint_problem( f, s, *first );
    if ( !problem )
    {
        return std::unexpected{ problem.error() };
    }
    const auto& j = problem->data;
    const auto& d = *j->rest;
    const double h = s.horizon;
    auto sqp = minimise_sparse( problem->problem, problem->z, options );
    if ( !sqp )
    {
        return std::unexpected{ sqp.error() };
    }
    JointResult out{ .sqp = *sqp, .first = std::move( *first ) };
    const auto law = impl::horizon_law< double >( *j, sqp->z, []( double v, Eigen::Index ) { return v; } );
    out.horizon_nodes = law.values;
    Vec6d end;
    if ( const auto join = impl::join_values( *j, sqp->z, end ); !join )
    {
        return std::unexpected{ join.error() };
    }
    out.horizon_end = end;
    out.rest = collocation_result( d, *sqp );
    out.flown_end = out.rest.states.front();
    out.duration = h + out.rest.outcome.duration;
    out.propellant = j->transfer.x0[5] - out.rest.outcome.end[5];
    return out;
}

// Compiled once for the model's dynamics, plain and turned (ADR-0033; src/transfers.cpp).
extern template std::expected< JointResult, Error > joint_transfer(
    const dynamics::ModelDynamics< double >&, const HybridSetup&, const SqpOptions& );
extern template std::expected< JointResult, Error > joint_transfer(
    const dynamics::Rotated< dynamics::ModelDynamics< double > >&, const HybridSetup&, const SqpOptions& );

} // namespace lunorbit::problem
