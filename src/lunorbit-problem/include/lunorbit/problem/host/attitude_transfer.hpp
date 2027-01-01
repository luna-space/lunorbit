// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The trajectory and the attitude together (spec 0029 increment 3, option 2), tier H: the collocated transfer of spec
// 0028, its costates the law's controls, with each design point's revolution in attitude (increment 1's collocation,
// (3) to (8)) joined to it. The pointing rows (6) hold +Z on the law at the point's state and costates, so that the
// body's rate and acceleration limits bind the law through them (the attitude's and the rate's constraints reach
// the costates, and change the thrust law as far as they need); the revolution's time (3) comes from the point's
// state; the objective is the transfer's plus the transfer-average power lost (13).
// Increment 4 (revision 7), the coasts: with eclipses, a fraction below one or a free one, the pointing rows are
// (19)'s, +Z within b of the law, b from the switch and the light moved ahead by the margin (20), with a bounded slack
// each; the switch's threshold and radius at each point (22) from its state, costates and fraction, their partials
// chained (23). The blocks' derivatives by dual numbers, the costates chained through their nodes as the collocation's
// (spec 0028 (20)); the points over threads, assembled in a fixed order.
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <format>
#include <functional>
#include <limits>
#include <memory>
#include <numbers>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include <Eigen/Core>
#include <Eigen/SparseCore>

#include "lunorbit/dynamics/attitude_revolution.hpp"
#include "lunorbit/dynamics/averaged.hpp"
#include "lunorbit/dynamics/equinoctial.hpp"
#include "lunorbit/dynamics/host/attitude_batch.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/vector_ops.hpp"
#include "lunorbit/problem/host/attitude.hpp"
#include "lunorbit/problem/host/collocation.hpp"
#include "lunorbit/problem/host/sparse.hpp"
#include "lunorbit/problem/host/sparse_sqp.hpp"

namespace lunorbit::problem
{

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
// Spec 0029 (13): the transfer (its collocation), each design point's revolution in M intervals, the body's limits, the
// slewing's weight (7), the power lost's weight against the transfer's objective (1: a share of the power lost over
// the transfer costs that share of the objective, a power-limited engine's exchange), the Sun's direction in the
// transfer's frame (fixed; none: the model's at each point's time in the transfer alone), whether each point's attitude
// is solved alone on the transfer alone first (the first guess; else increment 1's first guess (9)).
struct AttitudeTransferSetup
{
    CollocationSetup transfer{};
    std::size_t intervals{ 16 };
    AttitudeLimits limits{};
    double slewing{ dynamics::attitude_slewing };
    // Revision 10: (31) the weight of the accelerations' variation, (30) +Z's cone at the midpoints (AttitudeSetup).
    double jerk{ dynamics::attitude_jerk };
    double cone{ std::numeric_limits< double >::quiet_NaN() }; // NaN: the mesh's
    // Revision 14, (36): the smoothing's accelerations over the lesser of the limit and this many times each point's
    // mean motion squared, the point's state the transfer alone's (AttitudeSetup).
    double smoothing{ dynamics::attitude_smoothing };
    double weight{ 1.0 };
    std::optional< Vec3d > sun{};
    bool sun_at_epoch{ false }; // without `sun`: each point's Sun at the model's bodies' epoch (AttitudeSetup)
    bool solved_first{ true };
    // The attitude blocks' partials in one call on another executor (a GPU's); none: the threads.
    dynamics::AttitudeBlockBatch* batch{ nullptr };
    // (28), (37): with coasts, the depth into a coast, in its switch's widths, from which +Z is free (at least 1; the
    // hold ends at the switch's middle).
    double margin{ dynamics::pointing_margin };
    // (25): the switch's widths solved one after another, each transfer alone warm from the one before, the points'
    // attitudes solved alone on it; none: the model's width alone. Read where the thrust has a switch (a fraction
    // below one, or a free one). The model's samples resolve the narrowest (spec 0028 test 29: 256 at 0.05, as
    // 1 / width).
    std::vector< double > widths{};
    // Revision 12: each point's attitude solved alone (where solved_first), heard on the calling thread as its solve
    // ends, in the order they end: the point, the points' count, its result (its record and figures, as
    // attitude_over_revolution's) and its wall-clock seconds (the problem's set-up included). An exception it throws
    // stops the points not yet begun and is rethrown once those under way have ended. The answers do not depend on it.
    std::function< void( std::size_t, std::size_t, const AttitudeResult&, double ) > first_solved{};
    // Revision 13 (35): the revolutions at shares of the transfer's time of their own (0 to 1), their inputs lifted
    // (CollocationSetup::lifted); none: at the transfer's 2 N + 1 points.
    std::vector< double > places{};
};

// (25): one width's solve: the width, the joint answer's duration [s] and final mass [kg], the transfer alone's
// duration there, the joint solve's iterations.
struct AttitudeTransferStep
{
    double width{ 0.0 };
    double duration{ 0.0 };
    double mass{ 0.0 };
    double alone_duration{ 0.0 };
    int iterations{ 0 };
};

// What the joint solve found: the SQP's result, the transfer's part (as a collocation's result), each point's attitude
// at its state and costates (revision 6: its sqp the joint solve's verdict and counts alone, its infeasibility the
// joint solve's, its first guess's figures (9) at that state), the mean power over the points, +Z's largest angle from
// the law, the largest rate and acceleration flown.
struct AttitudeTransferResult
{
    SqpResult sqp{};
    CollocationResult transfer{};
    double alone_duration{ 0.0 }; // the transfer alone's [s]
    std::vector< AttitudeResult > attitudes{};
    double power{ 0.0 };
    double pointing{ 0.0 };
    double coast_pointing{ 0.0 }; // +Z's largest angle from the law on the coasts (0 without them)
    double mesh_pointing{ 0.0 };  // revision 10: `pointing` at the revolutions' mesh points alone
    double rate{ 0.0 };
    double acceleration{ 0.0 };
    std::vector< AttitudeTransferStep > steps{}; // (25): each width's solve, the last the answer's
    std::vector< double > shares{}; // revision 13: each revolution's share of the transfer's time (a point's k / 2 N)
};
// NOLINTEND(readability-redundant-member-init)

namespace detail::attitude_transfer_impl
{

namespace ci = collocation_impl;
namespace ai = attitude_impl;

[[nodiscard]] inline Error error( std::string message )
{
    return Error{ .component = "problem.attitude_transfer", .message = std::move( message ) };
}

// A node's inputs: its q (4), alpha / alpha_max (3), the point's y ( p / p0, f, g, h, k ) (5), its costates (5); an
// interval's: its three points' unknowns (30), rho (the wrap's), the point's p / p0, f, g.
constexpr std::size_t node_inputs = dynamics::attitude_node_inputs;
constexpr std::size_t node_costates = dynamics::attitude_node_costates;
constexpr std::size_t interval_inputs = dynamics::attitude_interval_inputs;
using D17 = math::Dual< double, math::Static< node_inputs > >;
using DD17 = math::Dual< D17, math::Static< node_inputs > >;
using D34 = math::Dual< double, math::Static< interval_inputs > >;
using DD34 = math::Dual< D34, math::Static< interval_inputs > >;
using Triplets = std::vector< Eigen::Triplet< double > >;
// Increment 4's node (dynamics::attitude_coast_node): the continuous node's 17 inputs, the switch's threshold and
// radius, the two slacks. In a node's chained locals the threshold's and the radius's places are the point's two
// fractions' unknowns (23): one, two between nodes, or none.
constexpr std::size_t coast_inputs = dynamics::attitude_coast_inputs;
constexpr std::size_t coast_threshold = dynamics::attitude_coast_threshold;
constexpr std::size_t coast_slacks = dynamics::attitude_coast_slacks;
using D21 = math::Dual< double, math::Static< coast_inputs > >;
using DD21 = math::Dual< D21, math::Static< coast_inputs > >;
using Matrix21 = Eigen::Matrix< double, coast_inputs, coast_inputs >;
// The switch's inputs (22), (23): the point's y ( p / p0, f, g, h, k ), its costates, its fraction.
constexpr std::size_t switch_inputs = 11;
using D11 = math::Dual< double, math::Static< switch_inputs > >;
using DD11 = math::Dual< D11, math::Static< switch_inputs > >;

// The joint problem: the transfer's collocation (its data and problem) and the points' revolutions (each its fixed
// parts: the eccentric longitudes, the quadrature's weights, the Sun, the wrap's sign), the blocks after the transfer's
// unknowns and rows; the power lost's weight on each point's objective (7).
struct Joint
{
    std::shared_ptr< const ci::Data > trajectory;
    SparseProblem problem;
    std::vector< std::shared_ptr< const ai::Data > > blocks;
    Eigen::Index nt{ 0 };
    Eigen::Index mt{ 0 };
    Eigen::Index na{ 0 };
    Eigen::Index ma{ 0 };
    double weight{ 0.0 };
    dynamics::AttitudeBlockBatch* batch{ nullptr };
    std::vector< dynamics::AttitudeBatchRevolution > revolutions; // the batch's, one a point
    // Increment 4: the blocks with (19)'s rows and slacks (eclipses, or the thrust on for a fraction: `switched`, the
    // model's below one or a free one); the transfer's model; each point's time in the transfer alone [s] and the
    // model's Sun there, fixed (21), for the light and the zone (27).
    bool coasting{ false };
    bool switched{ false };
    dynamics::AveragedModel model{};
    std::vector< double > times;
    std::vector< Vec3d > model_suns;
    // Revision 13 (35): the blocks at the transfer's lifted places (block k reads lift k's unknowns), else at its
    // points.
    bool lifted{ false };

    [[nodiscard]] std::size_t points() const noexcept { return blocks.size(); }
    [[nodiscard]] Eigen::Index first( std::size_t k ) const noexcept
    {
        return nt + static_cast< Eigen::Index >( k ) * na;
    }
    [[nodiscard]] Eigen::Index row( std::size_t k ) const noexcept
    {
        return mt + static_cast< Eigen::Index >( k ) * ma;
    }
    [[nodiscard]] Eigen::Index unknowns() const noexcept { return first( points() ); }
    [[nodiscard]] Eigen::Index equations() const noexcept { return row( points() ); }
};

template< class T >
using NodeValues = dynamics::AttitudeNode< T >;

// Point k's revolution for the tier-K blocks (attitude_revolution.hpp).
[[nodiscard]] inline dynamics::AttitudeRevolution revolution_of( const ai::Data& a, const ci::Data& d )
{
    return dynamics::AttitudeRevolution{ .intervals = a.intervals(),
                                         .sign = a.sign,
                                         .limits = a.setup.limits,
                                         .slewing = a.setup.slewing,
                                         .mu = d.setup.transfer.model.mu,
                                         .p0 = d.p0,
                                         .margin = a.setup.margin,
                                         .cone = a.setup.cone };
}

// (6), (7), (13) at node j of a point's revolution from its inputs u (dynamics::attitude_node).
template< class T >
[[nodiscard]] NodeValues< T > node_values(
    const ai::Data& a, const ci::Data& d, std::size_t j, const std::array< T, node_inputs >& u )
{
    return dynamics::attitude_node( revolution_of( a, d ), j, a.points[j].sun.data(), u );
}

// (5), (8), (13) for interval i of a point's revolution from its inputs u (dynamics::attitude_interval).
template< class T >
[[nodiscard]] std::array< T, 14 > interval_values(
    const ai::Data& a, const ci::Data& d, std::size_t i, const std::array< T, interval_inputs >& u )
{
    return dynamics::attitude_interval( revolution_of( a, d ), i, u );
}

// Block k's place in the transfer: its y's first unknown (-1: the start, fixed); its costates' partials by their
// unknowns, `chain` on the columns w (a point's: its two nodes' w, spec 0028 (20): d lambda / d ( w_j, w_{j+1} ), with
// the nodes' own curvature; revision 13's lifted place's (35): its own five, the identity, w 5 to 7 none, -1); its
// fraction's unknowns with their weights (none: -1); and the values it reads: y ( p / p0, f, g, h, k ), the costates
// and the fraction.
struct Coupling
{
    Eigen::Index state{ -1 };
    std::size_t node{ 0 };
    double theta{ 0.0 };
    Eigen::Matrix< double, 5, 8 > chain{ Eigen::Matrix< double, 5, 8 >::Zero() };
    std::array< Eigen::Index, 8 > w{};
    bool lifted{ false };
    std::array< std::pair< Eigen::Index, double >, 2 > fractions{ { { -1, 0.0 }, { -1, 0.0 } } };
    Eigen::Matrix< double, 5, 1 > y{ Eigen::Matrix< double, 5, 1 >::Zero() };
    dynamics::Costates< double > lambda{ dynamics::Costates< double >::Zero() };
    double phi{ 1.0 };
};

[[nodiscard]] inline Coupling coupling_of( const Joint& jd, const ci::Unpacked& u, std::size_t k )
{
    const ci::Data& d = *jd.trajectory;
    Coupling out;
    if ( jd.lifted ) // (35): the lift's own unknowns, read directly
    {
        const Eigen::Index at = d.lift( k );
        const std::size_t base = k * d.lift_width();
        out.state = at;
        out.lifted = true;
        out.chain.leftCols< 5 >().setIdentity();
        for ( std::size_t s = 0; s < 8; ++s )
        {
            out.w[s] = s < 5 ? at + 5 + static_cast< Eigen::Index >( s ) : -1;
        }
        for ( std::size_t c = 0; c < 5; ++c )
        {
            out.y[static_cast< Eigen::Index >( c )] = u.lifted[base + c];
            out.lambda[static_cast< Eigen::Index >( c )] = u.lifted[base + 5 + c];
        }
        out.phi = d.fractions > 0 ? u.lifted[base + 10] : jd.model.fraction;
        if ( d.fractions > 0 )
        {
            out.fractions[0] = { at + 10, 1.0 };
        }
        return out;
    }
    const auto [j, theta] = d.segment( k );
    out.state = d.state( k );
    out.node = j;
    out.theta = theta;
    out.chain = ci::costate_partials( u, j, theta );
    for ( std::size_t s = 0; s < 4; ++s )
    {
        out.w[s] = d.w( j ) + static_cast< Eigen::Index >( s );
        out.w[4 + s] = d.w( j + 1 ) + static_cast< Eigen::Index >( s );
    }
    out.y = u.y[k].head< 5 >();
    out.lambda = u.lambda[k];
    out.phi = u.phi.empty() ? jd.model.fraction : u.phi[k];
    const auto weights = d.fraction_weights( k );
    for ( std::size_t i = 0; i < weights.size(); ++i )
    {
        out.fractions[i] = weights[i];
    }
    return out;
}

// A local block's unknowns: their values and their columns (-1: fixed); the costates' five from `costates` (none: N)
// go through the nodes' w.
template< std::size_t N >
struct Locals
{
    std::array< double, N > value{};
    std::array< Eigen::Index, N > column{};
};

// Node j of point k: q, alpha, the point's y and costates.
[[nodiscard]] inline Locals< node_inputs > node_locals(
    const Joint& jd, const Eigen::VectorXd& z, std::size_t k, std::size_t j, const Coupling& c )
{
    const ai::Data& a = *jd.blocks[k];
    Locals< node_inputs > out;
    const Eigen::Index at = jd.first( k ) + a.column( j );
    for ( std::size_t i = 0; i < 4; ++i )
    {
        out.column[i] = at + static_cast< Eigen::Index >( i );
    }
    for ( std::size_t i = 0; i < 3; ++i )
    {
        out.column[4 + i] = at + 7 + static_cast< Eigen::Index >( i );
    }
    for ( std::size_t i = 0; i < 5; ++i )
    {
        out.column[7 + i] = c.state >= 0 ? c.state + static_cast< Eigen::Index >( i ) : -1;
        out.value[7 + i] = c.y[static_cast< Eigen::Index >( i )];
        out.column[node_costates + i] = -1; // through the chain's w
        out.value[node_costates + i] = c.lambda[static_cast< Eigen::Index >( i )];
    }
    for ( std::size_t i = 0; i < 7; ++i )
    {
        out.value[i] = z[out.column[i]];
    }
    return out;
}

// Interval i of point k: its three points' unknowns, rho, the point's p / p0, f, g.
[[nodiscard]] inline Locals< interval_inputs > interval_locals(
    const Joint& jd, const Eigen::VectorXd& z, std::size_t k, std::size_t i, const Coupling& c )
{
    const ai::Data& a = *jd.blocks[k];
    Locals< interval_inputs > out;
    for ( std::size_t j = 0; j < 31; ++j )
    {
        out.column[j] = jd.first( k ) + ai::interval_column( a, i, j );
        out.value[j] = z[out.column[j]];
    }
    for ( std::size_t j = 0; j < 3; ++j )
    {
        out.column[31 + j] = c.state >= 0 ? c.state + static_cast< Eigen::Index >( j ) : -1;
        out.value[31 + j] = c.y[static_cast< Eigen::Index >( j )];
    }
    return out;
}

// (22), (23): a point's switch: its threshold and radius, and their first and second partials by a node's chained
// locals (the point's y at 7, its costates at 12, its fractions' unknowns at the threshold's and the radius's places).
struct SwitchChain
{
    double threshold{ 0.0 };
    double radius{ 1.0 };
    Eigen::Matrix< double, 2, coast_inputs > first{ Eigen::Matrix< double, 2, coast_inputs >::Zero() };
    std::array< Matrix21, 2 > second{ Matrix21::Zero(), Matrix21::Zero() };
    std::array< Eigen::Index, 2 > fractions{ -1, -1 }; // the fractions' unknowns
};

// The switch's values of its 11 inputs (dynamics::switch_values), the Sun's place at the point's fixed time.
template< class T >
[[nodiscard]] dynamics::SwitchValues< T > switch_of(
    const Joint& jd, std::size_t k, const std::array< T, switch_inputs >& v )
{
    dynamics::AveragedState< T > x;
    x[0] = v[0] * jd.trajectory->p0;
    for ( int c = 1; c < 5; ++c )
    {
        x[c] = v[static_cast< std::size_t >( c )];
    }
    x[5] = T{ 1.0 }; // the mass: unread
    dynamics::Costates< T > lambda;
    for ( int c = 0; c < 5; ++c )
    {
        lambda[c] = v[5 + static_cast< std::size_t >( c )];
    }
    return dynamics::switch_values( x, lambda, jd.model, v[10], dynamics::At< T >{ T{ jd.times[k] } } );
}

// An input of the switch among a node's chained locals: its places with their weights (y and the costates one place
// each; the fraction's unknowns one, two between nodes, or none).
using SwitchPlaces = std::array< std::array< std::pair< std::size_t, double >, 2 >, switch_inputs >;

[[nodiscard]] inline SwitchPlaces switch_places( const Coupling& coupling, SwitchChain& out )
{
    SwitchPlaces places{};
    for ( std::size_t c = 0; c < 5; ++c )
    {
        places[c] = { { { 7 + c, 1.0 }, { 0, 0.0 } } };
        places[5 + c] = { { { node_costates + c, 1.0 }, { 0, 0.0 } } };
    }
    for ( std::size_t i = 0; i < 2 && coupling.fractions[i].first >= 0; ++i )
    {
        places[10][i] = { coast_threshold + i, coupling.fractions[i].second };
        out.fractions[i] = coupling.fractions[i].first;
    }
    return places;
}

// A value's first partials by the switch's inputs into row `row` of the chain's.
template< class G >
void chain_first( const SwitchPlaces& places, const G& d, Eigen::Index row, SwitchChain& out )
{
    for ( std::size_t a = 0; a < switch_inputs; ++a )
    {
        for ( const auto& [place, weight] : places[a] )
        {
            out.first( row, static_cast< Eigen::Index >( place ) ) += weight * d[a];
        }
    }
}

// A value's second partials likewise.
inline void chain_second( const SwitchPlaces& places, const DD11& value, Matrix21& into )
{
    for ( std::size_t a = 0; a < switch_inputs; ++a )
    {
        for ( std::size_t b = 0; b < switch_inputs; ++b )
        {
            for ( const auto& [pa, wa] : places[a] )
            {
                for ( const auto& [pb, wb] : places[b] )
                {
                    into( static_cast< Eigen::Index >( pa ), static_cast< Eigen::Index >( pb ) ) +=
                        wa * wb * value.d[a].d[b];
                }
            }
        }
    }
}

// The switch's inputs at block k: its y, its costates, its fraction.
[[nodiscard]] inline std::array< double, switch_inputs > switch_point( const Coupling& coupling )
{
    std::array< double, switch_inputs > v{};
    for ( std::size_t c = 0; c < 5; ++c )
    {
        v[c] = coupling.y[static_cast< Eigen::Index >( c )];
        v[5 + c] = coupling.lambda[static_cast< Eigen::Index >( c )];
    }
    v[10] = coupling.phi;
    return v;
}

// Block k's switch with its partials up to `order` (0: the values alone).
[[nodiscard]] inline SwitchChain switch_chain( const Joint& jd, const Coupling& coupling, std::size_t k, int order )
{
    SwitchChain out;
    if ( !jd.switched )
    {
        return out;
    }
    const std::array< double, switch_inputs > v = switch_point( coupling );
    const SwitchPlaces places = switch_places( coupling, out );
    if ( order == 0 )
    {
        const auto r = switch_of( jd, k, v );
        out.threshold = r.threshold;
        out.radius = r.radius;
        return out;
    }
    if ( order == 1 )
    {
        std::array< D11, switch_inputs > u;
        for ( std::size_t c = 0; c < switch_inputs; ++c )
        {
            u[c] = D11::variable( v[c], c );
        }
        const auto r = switch_of( jd, k, u );
        out.threshold = r.threshold.v;
        out.radius = r.radius.v;
        chain_first( places, r.threshold.d, 0, out );
        chain_first( places, r.radius.d, 1, out );
        return out;
    }
    std::array< DD11, switch_inputs > u;
    for ( std::size_t c = 0; c < switch_inputs; ++c )
    {
        u[c] = DD11::variable( D11::variable( v[c], c ), c );
    }
    const auto r = switch_of( jd, k, u );
    out.threshold = r.threshold.v.v;
    out.radius = r.radius.v.v;
    chain_first( places, r.threshold.v.d, 0, out );
    chain_first( places, r.radius.v.d, 1, out );
    chain_second( places, r.threshold, out.second[0] );
    chain_second( places, r.radius, out.second[1] );
    return out;
}

// Node j of point k with coasts: the node's inputs (the switch's threshold and radius among them) and its chained
// locals' columns (the fractions' unknowns in their places, the slacks').
[[nodiscard]] inline Locals< coast_inputs > coast_locals(
    const Joint& jd, const Eigen::VectorXd& z, std::size_t k, std::size_t j, const Coupling& c, const SwitchChain& sw )
{
    const ai::Data& a = *jd.blocks[k];
    const Locals< node_inputs > base = node_locals( jd, z, k, j, c );
    Locals< coast_inputs > out;
    for ( std::size_t i = 0; i < node_inputs; ++i )
    {
        out.value[i] = base.value[i];
        out.column[i] = base.column[i];
    }
    out.value[coast_threshold] = sw.threshold;
    out.value[coast_threshold + 1] = sw.radius;
    out.column[coast_threshold] = sw.fractions[0];
    out.column[coast_threshold + 1] = sw.fractions[1];
    for ( std::size_t i = 0; i < 2; ++i )
    {
        out.column[coast_slacks + i] = jd.first( k ) + a.slack_column( j ) + static_cast< Eigen::Index >( i );
        out.value[coast_slacks + i] = z[out.column[coast_slacks + i]];
    }
    return out;
}

// (19) to (24) at node j of point k from the node's inputs u (dynamics::attitude_coast_node).
template< class T >
[[nodiscard]] NodeValues< T > coast_values(
    const Joint& jd, std::size_t k, std::size_t j, const std::array< T, coast_inputs >& u )
{
    const ai::Data& a = *jd.blocks[k];
    return dynamics::attitude_coast_node(
        revolution_of( a, *jd.trajectory ), jd.model, jd.switched, j, a.points[j].sun.data(), jd.model_suns[k].data(),
        u );
}

// A scalar's gradient by the node's inputs into its chained locals': the threshold's and the radius's parts through
// the switch's partials (22).
template< class G >
[[nodiscard]] std::array< double, coast_inputs > chained( const SwitchChain& sw, const G& g )
{
    std::array< double, coast_inputs > out{};
    for ( std::size_t a = 0; a < coast_inputs; ++a )
    {
        const bool own = a != coast_threshold && a != coast_threshold + 1;
        out[a] = ( own ? g[a] : 0.0 ) + g[coast_threshold] * sw.first( 0, static_cast< Eigen::Index >( a ) ) +
                 g[coast_threshold + 1] * sw.first( 1, static_cast< Eigen::Index >( a ) );
    }
    return out;
}

// Its second partials likewise: J^T H J with J the inputs' partials by the chained locals (the identity but the
// threshold's and the radius's rows), plus the switch's own curvature times the gradient there.
template< class DD >
[[nodiscard]] Matrix21 chained_curvature( const SwitchChain& sw, const DD& phi )
{
    Matrix21 h;
    for ( std::size_t a = 0; a < coast_inputs; ++a )
    {
        for ( std::size_t b = 0; b < coast_inputs; ++b )
        {
            h( static_cast< Eigen::Index >( a ), static_cast< Eigen::Index >( b ) ) = phi.d[a].d[b];
        }
    }
    Matrix21 j = Matrix21::Identity();
    j.row( coast_threshold ) = sw.first.row( 0 );
    j.row( coast_threshold + 1 ) = sw.first.row( 1 );
    Matrix21 out = j.transpose() * h * j;
    out += phi.v.d[coast_threshold] * sw.second[0] + phi.v.d[coast_threshold + 1] * sw.second[1];
    return out;
}

template< class D, std::size_t N >
[[nodiscard]] std::array< D, N > seeded( const Locals< N >& l )
{
    std::array< D, N > out;
    for ( std::size_t c = 0; c < N; ++c )
    {
        out[c] = D::variable( l.value[c], c );
    }
    return out;
}

template< class D, class DD, std::size_t N >
[[nodiscard]] std::array< DD, N > nested( const Locals< N >& l )
{
    std::array< DD, N > out;
    for ( std::size_t c = 0; c < N; ++c )
    {
        out[c] = DD::variable( D::variable( l.value[c], c ), c );
    }
    return out;
}

template< std::size_t N >
[[nodiscard]] std::array< double, N > plain( const Locals< N >& l )
{
    return l.value;
}

// Row `row`'s local partials g into the triplets: the direct columns, and the costates' (from `costates`; none: N)
// through the nodes' w. Revision 12: the entries above `row_floor` of the row's largest alone, so that the Jacobian's
// pattern is the same at every point (the pointing's partials by the point's p are zero to rounding, exactly 0 at some
// points and 1e-17 of their row at others: each change was a new analysis of the KKT system, 1 s at 6.5e5 rows; every
// zero kept instead added 4.4e6 entries to its 7.6e6, which cost more than the analyses).
constexpr double row_floor = 1e-14;

template< std::size_t N, class G >
void emit_row(
    Triplets& e, Eigen::Index row, const G& g, const Locals< N >& l, std::size_t costates, const Coupling& c )
{
    std::array< double, 8 > chained{};
    double largest = 0.0;
    for ( std::size_t a = 0; a < N; ++a )
    {
        if ( l.column[a] >= 0 )
        {
            largest = std::max( largest, std::fabs( g[a] ) );
        }
    }
    if ( costates < N )
    {
        for ( std::size_t s = 0; s < 8; ++s )
        {
            double v = 0.0;
            for ( std::size_t q = 0; q < 5; ++q )
            {
                v += g[costates + q] * c.chain( static_cast< Eigen::Index >( q ), static_cast< Eigen::Index >( s ) );
            }
            chained[s] = v;
            largest = std::max( largest, std::fabs( v ) );
        }
    }
    const double cutoff = row_floor * largest;
    for ( std::size_t a = 0; a < N; ++a )
    {
        if ( l.column[a] >= 0 && std::fabs( g[a] ) > cutoff )
        {
            e.emplace_back( row, l.column[a], g[a] );
        }
    }
    if ( costates >= N )
    {
        return;
    }
    for ( std::size_t s = 0; s < 8; ++s )
    {
        if ( c.w[s] >= 0 && std::fabs( chained[s] ) > cutoff )
        {
            e.emplace_back( row, c.w[s], chained[s] );
        }
    }
}

// The costates' second partials hll and gradient gl through the nodes' w: chained, with the nodes' own curvature times
// the gradient where they are the law's (a lift's costates are linear in its own unknowns).
inline void emit_costate_curvature(
    Triplets& e, const Eigen::Matrix< double, 5, 5 >& hll, const Eigen::Matrix< double, 5, 1 >& gl, const Coupling& c,
    const ci::Unpacked& u )
{
    Eigen::Matrix< double, 8, 8 > ww = c.chain.transpose() * hll * c.chain;
    for ( std::size_t q = 0; q < 5 && !c.lifted; ++q )
    {
        ww.topLeftCorner< 4, 4 >() +=
            gl[static_cast< Eigen::Index >( q )] * ( 1.0 - c.theta ) * u.nodes[c.node].second[q];
        ww.bottomRightCorner< 4, 4 >() +=
            gl[static_cast< Eigen::Index >( q )] * c.theta * u.nodes[c.node + 1].second[q];
    }
    for ( std::size_t s = 0; s < 8 && c.w[s] >= 0; ++s )
    {
        for ( std::size_t t = 0; t <= s; ++t )
        {
            ci::lower_entry(
                e, c.w[s], c.w[t], ww( static_cast< Eigen::Index >( s ), static_cast< Eigen::Index >( t ) ) );
        }
    }
}

// A local scalar's second partials h (N x N by rows) and gradient g into the lower triangle: the direct columns, and
// the costates' (from `costates`; none: N, g unread) through the nodes' w, chained, with the nodes' own curvature times
// the costates' gradient (as the collocation's points, spec 0028 (22)).
template< std::size_t N >
void emit_curvature(
    Triplets& e, const double* g, const double* h, const Locals< N >& l, std::size_t costates, const Coupling& c,
    const ci::Unpacked& u )
{
    const auto at = [&]( std::size_t a, std::size_t b ) { return h[N * a + b]; };
    for ( std::size_t a = 0; a < N; ++a )
    {
        for ( std::size_t b = 0; b <= a && l.column[a] >= 0; ++b )
        {
            if ( l.column[b] >= 0 )
            {
                ci::lower_entry( e, l.column[a], l.column[b], at( a, b ) );
            }
        }
    }
    if ( costates >= N )
    {
        return;
    }
    Eigen::Matrix< double, 5, 5 > hll;
    Eigen::Matrix< double, 5, 1 > gl;
    for ( std::size_t q = 0; q < 5; ++q )
    {
        gl[static_cast< Eigen::Index >( q )] = g[costates + q];
        for ( std::size_t r = 0; r < 5; ++r )
        {
            hll( static_cast< Eigen::Index >( q ), static_cast< Eigen::Index >( r ) ) =
                at( costates + q, costates + r );
        }
    }
    for ( std::size_t a = 0; a < N; ++a )
    {
        if ( l.column[a] < 0 )
        {
            continue;
        }
        for ( std::size_t s = 0; s < 8 && c.w[s] >= 0; ++s )
        {
            double v = 0.0;
            for ( std::size_t q = 0; q < 5; ++q )
            {
                v += at( a, costates + q ) *
                     c.chain( static_cast< Eigen::Index >( q ), static_cast< Eigen::Index >( s ) );
            }
            ci::lower_entry( e, l.column[a], c.w[s], v );
        }
    }
    emit_costate_curvature( e, hll, gl, c, u );
}

// The same from a nested dual phi.
template< std::size_t N, class DD >
void emit_curvature(
    Triplets& e, const DD& phi, const Locals< N >& l, std::size_t costates, const Coupling& c, const ci::Unpacked& u )
{
    std::array< double, N > g{};
    std::array< double, N * N > h{};
    for ( std::size_t a = 0; a < N; ++a )
    {
        g[a] = phi.v.d[a];
        for ( std::size_t b = 0; b < N; ++b )
        {
            h[N * a + b] = phi.d[a].d[b];
        }
    }
    emit_curvature( e, g.data(), h.data(), l, costates, c, u );
}

// (30): point j's pointing bound with the thrust on throughout: the floor at a mesh point, the cone at a midpoint.
[[nodiscard]] inline double continuous_bound( const ai::Data& a, std::size_t j ) noexcept
{
    return dynamics::midpoint_bound( dynamics::pointing_floor, a.setup.cone, j );
}

// Point k's rows into g (its block's rows).
inline void block_values(
    const Joint& jd, const ci::Unpacked& ut, const Eigen::VectorXd& z, std::size_t k, Eigen::VectorXd& g )
{
    const ai::Data& a = *jd.blocks[k];
    const ci::Data& d = *jd.trajectory;
    const Coupling c = coupling_of( jd, ut, k );
    const Eigen::Index row = jd.row( k );
    for ( std::size_t i = 0; i < a.intervals(); ++i )
    {
        const auto r = interval_values( a, d, i, plain( interval_locals( jd, z, k, i, c ) ) );
        for ( std::size_t q = 0; q < 14; ++q )
        {
            g[row + ai::Data::defect_row( i ) + static_cast< Eigen::Index >( q )] = r[q];
        }
    }
    const SwitchChain sw = jd.coasting ? switch_chain( jd, c, k, 0 ) : SwitchChain{};
    for ( std::size_t j = 0; j < a.count(); ++j )
    {
        const auto r = jd.coasting ? coast_values( jd, k, j, plain( coast_locals( jd, z, k, j, c, sw ) ) )
                                   : node_values( a, d, j, plain( node_locals( jd, z, k, j, c ) ) );
        g[row + a.pointing_row( j )] = r.pointing[0];
        g[row + a.pointing_row( j ) + 1] = r.pointing[1];
        if ( !jd.coasting ) // (30): the slacks' part, which the continuous node's block leaves to the host
        {
            const double b = continuous_bound( a, j );
            g[row + a.pointing_row( j )] -= b * z[jd.first( k ) + a.slack_column( j )];
            g[row + a.pointing_row( j ) + 1] -= b * z[jd.first( k ) + a.slack_column( j ) + 1];
        }
    }
    g[row + a.norm_row()] = z.segment< 4 >( jd.first( k ) ).squaredNorm();
}

// (30), (31), revision 10, the parts that are the same for the host's blocks and a batch's: with the thrust on
// throughout the slacks' entries of point k's pointing rows (the cone at the midpoints, the floor at the mesh points);
// the jerk's share of the objective, its gradient and its Hessian (the weight's, times sigma).
inline void cone_jacobian( const Joint& jd, std::size_t k, Triplets& e )
{
    const ai::Data& a = *jd.blocks[k];
    for ( std::size_t j = 0; !jd.coasting && j < a.count(); ++j )
    {
        const double b = continuous_bound( a, j );
        for ( Eigen::Index q = 0; q < 2; ++q )
        {
            e.emplace_back( jd.row( k ) + a.pointing_row( j ) + q, jd.first( k ) + a.slack_column( j ) + q, -b );
        }
    }
}

[[nodiscard]] inline double jerk_objective(
    const Joint& jd, const Eigen::VectorXd& z, std::size_t k, Triplets& gradient )
{
    const ai::Data& a = *jd.blocks[k];
    const double c = jd.weight * ai::jerk_coefficient( a.setup.jerk, a.intervals() );
    double f = 0.0;
    for ( std::size_t i = 0; c > 0.0 && i < a.intervals(); ++i )
    {
        const Eigen::Index pa = jd.first( k ) + a.column( 2 * i ) + 7;
        const Eigen::Index pb = jd.first( k ) + a.column( 2 * i + 2 ) + 7;
        for ( Eigen::Index q = 0; q < 3; ++q )
        {
            const double delta = z[pb + q] - z[pa + q];
            f += c * delta * delta;
            gradient.emplace_back( 0, pa + q, -2.0 * c * delta );
            gradient.emplace_back( 0, pb + q, 2.0 * c * delta );
        }
    }
    return f;
}

inline void jerk_hessian( const Joint& jd, std::size_t k, double sigma, Triplets& e )
{
    const ai::Data& a = *jd.blocks[k];
    const double c = 2.0 * sigma * jd.weight * ai::jerk_coefficient( a.setup.jerk, a.intervals() );
    for ( std::size_t i = 0; c != 0.0 && i < a.intervals(); ++i )
    {
        const Eigen::Index pa = jd.first( k ) + a.column( 2 * i ) + 7;
        const Eigen::Index pb = jd.first( k ) + a.column( 2 * i + 2 ) + 7;
        for ( Eigen::Index q = 0; q < 3; ++q )
        {
            e.emplace_back( pa + q, pa + q, c );
            e.emplace_back( pb + q, pb + q, c );
            e.emplace_back( std::max( pa, pb ) + q, std::min( pa, pb ) + q, -c );
        }
    }
}

inline void block_jacobian(
    const Joint& jd, const ci::Unpacked& ut, const Eigen::VectorXd& z, std::size_t k, Triplets& e )
{
    const ai::Data& a = *jd.blocks[k];
    const ci::Data& d = *jd.trajectory;
    const Coupling c = coupling_of( jd, ut, k );
    const Eigen::Index row = jd.row( k );
    for ( std::size_t i = 0; i < a.intervals(); ++i )
    {
        const auto l = interval_locals( jd, z, k, i, c );
        const auto r = interval_values( a, d, i, seeded< D34 >( l ) );
        for ( std::size_t q = 0; q < 14; ++q )
        {
            emit_row(
                e, row + ai::Data::defect_row( i ) + static_cast< Eigen::Index >( q ), r[q].d, l, interval_inputs, c );
        }
    }
    const SwitchChain sw = jd.coasting ? switch_chain( jd, c, k, 1 ) : SwitchChain{};
    for ( std::size_t j = 0; j < a.count(); ++j )
    {
        if ( jd.coasting ) // (19): the node's partials chained through the switch's
        {
            const auto l = coast_locals( jd, z, k, j, c, sw );
            const auto r = coast_values( jd, k, j, seeded< D21 >( l ) );
            emit_row( e, row + a.pointing_row( j ), chained( sw, r.pointing[0].d ), l, node_costates, c );
            emit_row( e, row + a.pointing_row( j ) + 1, chained( sw, r.pointing[1].d ), l, node_costates, c );
            continue;
        }
        const auto l = node_locals( jd, z, k, j, c );
        const auto r = node_values( a, d, j, seeded< D17 >( l ) );
        emit_row( e, row + a.pointing_row( j ), r.pointing[0].d, l, node_costates, c );
        emit_row( e, row + a.pointing_row( j ) + 1, r.pointing[1].d, l, node_costates, c );
    }
    for ( Eigen::Index q = 0; q < 4; ++q )
    {
        e.emplace_back( row + a.norm_row(), jd.first( k ) + q, 2.0 * z[jd.first( k ) + q] );
    }
}

inline void block_hessian(
    const Joint& jd, const ci::Unpacked& ut, const Eigen::VectorXd& z, std::size_t k, double sigma,
    const Eigen::VectorXd& y, Triplets& e )
{
    const ai::Data& a = *jd.blocks[k];
    const ci::Data& d = *jd.trajectory;
    const Coupling c = coupling_of( jd, ut, k );
    const Eigen::Index row = jd.row( k );
    for ( std::size_t i = 0; i < a.intervals(); ++i )
    {
        const auto l = interval_locals( jd, z, k, i, c );
        const auto r = interval_values( a, d, i, nested< D34, DD34 >( l ) );
        DD34 phi{ 0.0 };
        for ( std::size_t q = 0; q < 14; ++q )
        {
            phi = phi + y[row + ai::Data::defect_row( i ) + static_cast< Eigen::Index >( q )] * r[q];
        }
        emit_curvature( e, phi, l, interval_inputs, c, ut );
    }
    const SwitchChain sw = jd.coasting ? switch_chain( jd, c, k, 2 ) : SwitchChain{};
    for ( std::size_t j = 0; j < a.count(); ++j )
    {
        if ( jd.coasting )
        {
            const auto l = coast_locals( jd, z, k, j, c, sw );
            const auto r = coast_values( jd, k, j, nested< D21, DD21 >( l ) );
            const DD21 phi = y[row + a.pointing_row( j )] * r.pointing[0] +
                             y[row + a.pointing_row( j ) + 1] * r.pointing[1] + ( sigma * jd.weight ) * r.objective;
            const auto gradient = chained( sw, phi.v.d );
            const Matrix21 curvature = chained_curvature( sw, phi );
            emit_curvature( e, gradient.data(), curvature.data(), l, node_costates, c, ut );
            continue;
        }
        const auto l = node_locals( jd, z, k, j, c );
        const auto r = node_values( a, d, j, nested< D17, DD17 >( l ) );
        const DD17 phi = y[row + a.pointing_row( j )] * r.pointing[0] +
                         y[row + a.pointing_row( j ) + 1] * r.pointing[1] + ( sigma * jd.weight ) * r.objective;
        emit_curvature( e, phi, l, node_costates, c, ut );
    }
    for ( Eigen::Index q = 0; q < 4; ++q )
    {
        e.emplace_back( jd.first( k ) + q, jd.first( k ) + q, 2.0 * y[row + a.norm_row()] );
    }
}

// Point k's share of the objective (7) times the weight, and its gradient's entries.
inline double block_objective(
    const Joint& jd, const ci::Unpacked& ut, const Eigen::VectorXd& z, std::size_t k, Triplets& gradient )
{
    const ai::Data& a = *jd.blocks[k];
    const ci::Data& d = *jd.trajectory;
    const Coupling c = coupling_of( jd, ut, k );
    double f = 0.0;
    const SwitchChain sw = jd.coasting ? switch_chain( jd, c, k, 1 ) : SwitchChain{};
    for ( std::size_t j = 0; j < a.count(); ++j )
    {
        if ( jd.coasting )
        {
            const auto l = coast_locals( jd, z, k, j, c, sw );
            const D21 v = jd.weight * coast_values( jd, k, j, seeded< D21 >( l ) ).objective;
            f += v.v;
            emit_row( gradient, 0, chained( sw, v.d ), l, node_costates, c );
            continue;
        }
        const auto l = node_locals( jd, z, k, j, c );
        const D17 v = jd.weight * node_values( a, d, j, seeded< D17 >( l ) ).objective;
        f += v.v;
        emit_row( gradient, 0, v.d, l, node_costates, c );
    }
    return f;
}

// Runs f( k ) for every point over threads, each into its own place.
template< class F >
void over_points( const Joint& jd, const F& f )
{
    ci::for_points( jd.points(), jd.trajectory->setup.threads, [&]( std::size_t k ) { f( k ); } );
}

// Point k's share of the objective with its gradient: its nodes' (7) and the jerk's (31).
[[nodiscard]] inline double point_objective(
    const Joint& jd, const ci::Unpacked& ut, const Eigen::VectorXd& z, std::size_t k, Triplets& gradient )
{
    return block_objective( jd, ut, z, k, gradient ) + jerk_objective( jd, z, k, gradient );
}

// (30), (31) for every point, into its part of the Jacobian's and the Hessian's entries.
inline void cone_jacobians( const Joint& jd, std::vector< Triplets >& parts )
{
    for ( std::size_t k = 0; k < jd.points(); ++k )
    {
        cone_jacobian( jd, k, parts[k] );
    }
}

inline void jerk_hessians( const Joint& jd, double sigma, std::vector< Triplets >& parts )
{
    for ( std::size_t k = 0; k < jd.points(); ++k )
    {
        jerk_hessian( jd, k, sigma, parts[k] );
    }
}

[[nodiscard]] inline Triplets joined( std::vector< Triplets >& parts, Triplets first )
{
    for ( auto& p : parts )
    {
        first.insert( first.end(), p.begin(), p.end() );
        p.clear();
    }
    return first;
}

[[nodiscard]] inline Triplets triplets_of( const SparseMatrix& m )
{
    Triplets out;
    out.reserve( static_cast< std::size_t >( m.nonZeros() ) );
    for ( Eigen::Index col = 0; col < m.outerSize(); ++col )
    {
        for ( SparseMatrix::InnerIterator it( m, col ); it; ++it )
        {
            out.emplace_back( it.row(), it.col(), it.value() );
        }
    }
    return out;
}

// A batch's blocks of every point (point k's intervals from k M, its nodes from 2 k M): their inputs, their weights
// where the multipliers y are given (the Hessian's), their columns and the points' couplings.
struct Gathered
{
    std::vector< dynamics::AttitudeIntervalBlock > intervals;
    std::vector< dynamics::AttitudeNodeBlock > nodes;
    std::vector< Locals< interval_inputs > > interval_places;
    std::vector< Locals< node_inputs > > node_places;
    std::vector< Coupling > couplings;
};

[[nodiscard]] inline Gathered gather(
    const Joint& jd, const ci::Unpacked& ut, const Eigen::VectorXd& z, const Eigen::VectorXd* y, double sigma )
{
    const std::size_t m = jd.blocks.front()->intervals();
    const std::size_t count = 2 * m;
    Gathered out;
    out.intervals.resize( jd.points() * m );
    out.interval_places.resize( jd.points() * m );
    out.nodes.resize( jd.points() * count );
    out.node_places.resize( jd.points() * count );
    out.couplings.resize( jd.points() );
    over_points(
        jd,
        [&]( std::size_t k )
        {
            const ai::Data& a = *jd.blocks[k];
            const Coupling c = coupling_of( jd, ut, k );
            out.couplings[k] = c;
            const Eigen::Index row = jd.row( k );
            for ( std::size_t i = 0; i < m; ++i )
            {
                const std::size_t at = k * m + i;
                out.interval_places[at] = interval_locals( jd, z, k, i, c );
                auto& b = out.intervals[at];
                b.revolution = static_cast< std::uint32_t >( k );
                b.interval = static_cast< std::uint32_t >( i );
                b.u = out.interval_places[at].value;
                for ( std::size_t q = 0; q < 14 && y != nullptr; ++q )
                {
                    b.y[q] = ( *y )[row + ai::Data::defect_row( i ) + static_cast< Eigen::Index >( q )];
                }
            }
            for ( std::size_t j = 0; j < count; ++j )
            {
                const std::size_t at = k * count + j;
                out.node_places[at] = node_locals( jd, z, k, j, c );
                auto& b = out.nodes[at];
                b.revolution = static_cast< std::uint32_t >( k );
                b.node = static_cast< std::uint32_t >( j );
                b.u = out.node_places[at].value;
                if ( y != nullptr )
                {
                    b.y = { ( *y )[row + a.pointing_row( j )], ( *y )[row + a.pointing_row( j ) + 1],
                            sigma * jd.weight };
                }
            }
        } );
    return out;
}

// The blocks' Jacobian entries from the batch's local partials.
[[nodiscard]] inline std::expected< void, Error > batch_jacobian(
    const Joint& jd, const ci::Unpacked& ut, const Eigen::VectorXd& z, std::vector< Triplets >& parts )
{
    const Gathered g = gather( jd, ut, z, nullptr, 0.0 );
    std::vector< double > ip( 14 * interval_inputs * g.intervals.size() );
    std::vector< double > np( 3 * node_inputs * g.nodes.size() );
    if ( auto r = jd.batch->jacobians( jd.revolutions, g.intervals, g.nodes, ip, np ); !r )
    {
        return std::unexpected{ error( std::format( "the attitude blocks' batch: {}", r.error().message ) ) };
    }
    const std::size_t m = jd.blocks.front()->intervals();
    over_points(
        jd,
        [&]( std::size_t k )
        {
            const ai::Data& a = *jd.blocks[k];
            const Eigen::Index row = jd.row( k );
            const Coupling& c = g.couplings[k];
            Triplets& e = parts[k];
            for ( std::size_t i = 0; i < m; ++i )
            {
                const std::size_t at = k * m + i;
                for ( std::size_t q = 0; q < 14; ++q )
                {
                    emit_row(
                        e, row + ai::Data::defect_row( i ) + static_cast< Eigen::Index >( q ),
                        ip.data() + ( 14 * at + q ) * interval_inputs, g.interval_places[at], interval_inputs, c );
                }
            }
            for ( std::size_t j = 0; j < 2 * m; ++j )
            {
                const std::size_t at = k * 2 * m + j;
                for ( std::size_t q = 0; q < 2; ++q )
                {
                    emit_row(
                        e, row + a.pointing_row( j ) + static_cast< Eigen::Index >( q ),
                        np.data() + ( 3 * at + q ) * node_inputs, g.node_places[at], node_costates, c );
                }
            }
            for ( Eigen::Index q = 0; q < 4; ++q )
            {
                e.emplace_back( row + a.norm_row(), jd.first( k ) + q, 2.0 * z[jd.first( k ) + q] );
            }
        } );
    return {};
}

// The blocks' Hessian entries from the batch's local second partials.
[[nodiscard]] inline std::expected< void, Error > batch_hessian(
    const Joint& jd, const ci::Unpacked& ut, const Eigen::VectorXd& z, double sigma, const Eigen::VectorXd& y,
    std::vector< Triplets >& parts )
{
    const Gathered g = gather( jd, ut, z, &y, sigma );
    std::vector< double > ih( interval_inputs * interval_inputs * g.intervals.size() );
    std::vector< double > ng( node_inputs * g.nodes.size() );
    std::vector< double > nh( node_inputs * node_inputs * g.nodes.size() );
    if ( auto r = jd.batch->hessians( jd.revolutions, g.intervals, g.nodes, ih, ng, nh ); !r )
    {
        return std::unexpected{ error( std::format( "the attitude blocks' batch: {}", r.error().message ) ) };
    }
    const std::size_t m = jd.blocks.front()->intervals();
    over_points(
        jd,
        [&]( std::size_t k )
        {
            const ai::Data& a = *jd.blocks[k];
            const Coupling& c = g.couplings[k];
            Triplets& e = parts[k];
            for ( std::size_t i = 0; i < m; ++i )
            {
                const std::size_t at = k * m + i;
                emit_curvature(
                    e, nullptr, ih.data() + at * interval_inputs * interval_inputs, g.interval_places[at],
                    interval_inputs, c, ut );
            }
            for ( std::size_t j = 0; j < 2 * m; ++j )
            {
                const std::size_t at = k * 2 * m + j;
                emit_curvature(
                    e, ng.data() + at * node_inputs, nh.data() + at * node_inputs * node_inputs, g.node_places[at],
                    node_costates, c, ut );
            }
            for ( Eigen::Index q = 0; q < 4; ++q )
            {
                e.emplace_back( jd.first( k ) + q, jd.first( k ) + q, 2.0 * y[jd.row( k ) + a.norm_row()] );
            }
        } );
    return {};
}

// Point k's revolution's unknowns and rows by name, after the problem's.
inline void name_point( SparseProblem& p, const std::string& k, const ai::Data& a )
{
    for ( std::size_t j = 0; j < a.count(); ++j )
    {
        for ( const char* name : { "w", "x", "y", "z" } )
        {
            p.variables.push_back( Variable{ .name = std::format( "{}.q[{}].{}", k, j, name ) } );
        }
        for ( const char* name : { "omega.x", "omega.y", "omega.z", "alpha.x", "alpha.y", "alpha.z" } )
        {
            p.variables.push_back(
                Variable{ .name = std::format( "{}.{}[{}]", k, name, j ), .lower = -1.0, .upper = 1.0 } );
        }
    }
    p.variables.push_back( Variable{ .name = std::format( "{}.rho", k ) } );
    for ( std::size_t j = 0; a.coasting && j < a.count(); ++j ) // (19)
    {
        for ( int c = 0; c < 2; ++c )
        {
            p.variables.push_back(
                Variable{ .name = std::format( "{}.slack[{}][{}]", k, j, c ), .lower = -1.0, .upper = 1.0 } );
        }
    }
    for ( std::size_t i = 0; i < a.intervals(); ++i )
    {
        for ( const char* rule : { "simpson", "hermite" } )
        {
            for ( int c = 0; c < 7; ++c )
            {
                p.constraints.push_back(
                    Constraint{
                        .name = std::format( "{}.{}[{}][{}]", k, rule, i, c ), .target = 0.0, .tolerance = 1e-10 } );
            }
        }
    }
    for ( std::size_t j = 0; j < a.count(); ++j )
    {
        for ( int c = 0; c < 2; ++c )
        {
            p.constraints.push_back(
                Constraint{ .name = std::format( "{}.pointing[{}][{}]", k, j, c ), .target = 0.0, .tolerance = 1e-9 } );
        }
    }
    p.constraints.push_back( Constraint{ .name = std::format( "{}.norm", k ), .target = 1.0, .tolerance = 1e-12 } );
}

// The joint problem's unknowns and rows by name: the transfer's, then each point's revolution's.
[[nodiscard]] inline SparseProblem named( const Joint& base )
{
    SparseProblem p;
    p.variables = base.problem.variables;
    p.constraints = base.problem.constraints;
    for ( std::size_t k = 0; k < base.points(); ++k ) // revision 13: place[k] where lifted
    {
        name_point( p, std::format( "{}[{}]", base.lifted ? "place" : "point", k ), *base.blocks[k] );
    }
    return p;
}

// The joint problem's callbacks on the joint data.
[[nodiscard]] inline SparseProblem joint_problem( const std::shared_ptr< const Joint >& joint )
{
    SparseProblem p = named( *joint );
    p.objective = [joint]( const Eigen::VectorXd& z ) -> std::expected< ObjectiveValue, Error >
    {
        const Joint& jd = *joint;
        const Eigen::VectorXd zt = z.head( jd.nt );
        auto t = jd.problem.objective( zt );
        if ( !t )
        {
            return std::unexpected{ t.error() };
        }
        ObjectiveValue out{ .f = t->f, .gradient = Eigen::VectorXd::Zero( z.size() ) };
        out.gradient.head( jd.nt ) = t->gradient;
        const ci::Unpacked ut = ci::unpack( *jd.trajectory, zt );
        std::vector< double > f( jd.points(), 0.0 );
        std::vector< Triplets > g( jd.points() );
        over_points( jd, [&]( std::size_t k ) { f[k] = point_objective( jd, ut, z, k, g[k] ); } );
        for ( std::size_t k = 0; k < jd.points(); ++k )
        {
            out.f += f[k];
            for ( const auto& e : g[k] )
            {
                out.gradient[e.col()] += e.value();
            }
        }
        return out;
    };
    p.values = [joint]( const Eigen::VectorXd& z ) -> std::expected< Eigen::VectorXd, lunopt::Error >
    {
        const Joint& jd = *joint;
        const Eigen::VectorXd zt = z.head( jd.nt );
        auto t = jd.problem.values( zt );
        if ( !t )
        {
            return std::unexpected{ t.error() };
        }
        Eigen::VectorXd g( jd.equations() );
        g.head( jd.mt ) = *t;
        const ci::Unpacked ut = ci::unpack( *jd.trajectory, zt );
        over_points( jd, [&]( std::size_t k ) { block_values( jd, ut, z, k, g ); } );
        return g;
    };
    p.derivatives = [joint]( const Eigen::VectorXd& z ) -> std::expected< SparseEvaluation, Error >
    {
        const Joint& jd = *joint;
        const Eigen::VectorXd zt = z.head( jd.nt );
        auto t = jd.problem.derivatives( zt );
        if ( !t )
        {
            return std::unexpected{ t.error() };
        }
        Eigen::VectorXd g( jd.equations() );
        g.head( jd.mt ) = t->g;
        const ci::Unpacked ut = ci::unpack( *jd.trajectory, zt );
        std::vector< Triplets > parts( jd.points() );
        if ( jd.batch != nullptr )
        {
            over_points( jd, [&]( std::size_t k ) { block_values( jd, ut, z, k, g ); } );
            if ( auto b = batch_jacobian( jd, ut, z, parts ); !b )
            {
                return std::unexpected{ b.error() };
            }
        }
        else
        {
            over_points(
                jd,
                [&]( std::size_t k )
                {
                    block_values( jd, ut, z, k, g );
                    block_jacobian( jd, ut, z, k, parts[k] );
                } );
        }
        cone_jacobians( jd, parts );
        const Triplets e = joined( parts, triplets_of( t->jacobian ) );
        SparseMatrix jacobian( jd.equations(), jd.unknowns() );
        jacobian.setFromTriplets( e.begin(), e.end() );
        return SparseEvaluation{ .g = std::move( g ), .jacobian = std::move( jacobian ) };
    };
    p.hessian = [joint](
                    const Eigen::VectorXd& z, double sigma,
                    const Eigen::VectorXd& y ) -> std::expected< SparseMatrix, Error >
    {
        const Joint& jd = *joint;
        const Eigen::VectorXd zt = z.head( jd.nt );
        auto t = jd.problem.hessian( zt, sigma, Eigen::VectorXd{ y.head( jd.mt ) } );
        if ( !t )
        {
            return std::unexpected{ t.error() };
        }
        const ci::Unpacked ut = ci::unpack( *jd.trajectory, zt );
        std::vector< Triplets > parts( jd.points() );
        if ( jd.batch != nullptr )
        {
            if ( auto b = batch_hessian( jd, ut, z, sigma, y, parts ); !b )
            {
                return std::unexpected{ b.error() };
            }
        }
        else
        {
            over_points( jd, [&]( std::size_t k ) { block_hessian( jd, ut, z, k, sigma, y, parts[k] ); } );
        }
        jerk_hessians( jd, sigma, parts );
        const Triplets e = joined( parts, triplets_of( *t ) );
        SparseMatrix out( jd.unknowns(), jd.unknowns() );
        out.setFromTriplets( e.begin(), e.end() );
        return out;
    };
    return p;
}

// Revision 13: each block's inputs (spec 0028's 13: the state, the costates, the fraction, the time) in the transfer
// at ut: the points', or the lifted places' (35) on the interpolants with their lifted unknowns in their slots (the
// mass and the time the interpolants').
[[nodiscard]] inline std::vector< ci::PlaceInputs > block_inputs( const ci::Data& d, const ci::Unpacked& ut )
{
    std::vector< ci::PlaceInputs > out;
    if ( d.lifts.empty() )
    {
        for ( std::size_t k = 0; k < d.points(); ++k )
        {
            out.push_back( ci::place_inputs_at( d, ut, k ) );
        }
        return out;
    }
    const auto f = ci::rates( d, ut );
    for ( std::size_t q = 0; q < d.lifts.size(); ++q )
    {
        ci::PlaceInputs in = ci::lift_inputs( d, ut, f, q );
        const std::size_t base = q * d.lift_width();
        for ( std::size_t c = 0; c < 5; ++c )
        {
            in.y[static_cast< Eigen::Index >( c )] = ut.lifted[base + c];
            in.lambda[static_cast< Eigen::Index >( c )] = ut.lifted[base + 5 + c];
        }
        if ( d.fractions > 0 )
        {
            in.phi = ut.lifted[base + 10];
        }
        out.push_back( in );
    }
    return out;
}

// (21), (27): each block's time in the transfer alone and the model's Sun there, for the light and the zone: fixed in
// the joint solve (revision 13: a lifted place's at its share).
inline void fix_suns( Joint& joint, const std::vector< ci::PlaceInputs >& inputs )
{
    for ( const ci::PlaceInputs& in : inputs )
    {
        const double time = in.t;
        joint.times.push_back( time );
        Vec3d sun = Vec3d::Zero();
        if ( dynamics::detail::averaged_impl::limited( joint.model ) )
        {
            const auto place = dynamics::detail::averaged_impl::places( joint.model, time ).sun;
            sun = Vec3d{ place[0], place[1], place[2] };
        }
        joint.model_suns.push_back( sun );
    }
}

// A block's attitude at its inputs (block_inputs): increment 1's setup at its state and costates.
[[nodiscard]] inline AttitudeSetup point_setup(
    const AttitudeTransferSetup& s, const ci::Data& d, const ci::PlaceInputs& in )
{
    dynamics::AveragedState< double > x = in.y;
    x[0] *= d.p0;
    x[5] *= d.m0;
    return AttitudeSetup{ .model = s.transfer.transfer.model,
                          .x = x,
                          .lambda = in.lambda,
                          .fraction = d.fractions == 0 ? std::numeric_limits< double >::quiet_NaN() : in.phi,
                          .time = in.t,
                          .sun = s.sun,
                          .intervals = s.intervals,
                          .limits = s.limits,
                          .slewing = s.slewing,
                          .jerk = s.jerk,
                          .cone = s.cone,
                          .smoothing = s.smoothing,
                          .sun_at_epoch = s.sun_at_epoch,
                          .margin = s.margin };
}

// Each point's attitude problem and, where s.solved_first, its solve alone over the threads, heard as each ends where
// s.first_solved (revision 12): the problems (their z the answers), the answers and the failures.
struct FirstSolves
{
    std::vector< std::expected< AttitudeProblem, Error > > problems;
    std::vector< std::optional< AttitudeResult > > solved;
    std::vector< std::string > failures;
};

[[nodiscard]] inline FirstSolves first_solves(
    const AttitudeTransferSetup& s, const ci::Data& d, const std::vector< ci::PlaceInputs >& inputs )
{
    const std::size_t points = inputs.size();
    FirstSolves out{ .problems = std::vector< std::expected< AttitudeProblem, Error > >(
                         points, std::unexpected{ error( "" ) } ),
                     .solved = std::vector< std::optional< AttitudeResult > >( points ),
                     .failures = std::vector< std::string >( points ) };
    std::vector< double > seconds( points, 0.0 );
    std::atomic< bool > stopped{ false };
    const bool heard = s.solved_first && static_cast< bool >( s.first_solved );
    const auto solve = [&]( std::size_t k )
    {
        if ( stopped.load() )
        {
            return;
        }
        const auto began = std::chrono::steady_clock::now();
        auto& problem = out.problems[k];
        problem = attitude_problem( point_setup( s, d, inputs[k] ) );
        if ( problem && s.solved_first )
        {
            auto r = minimise_sparse( problem->problem, problem->z, attitude_options() );
            if ( !r )
            {
                out.failures[k] = r.error().message;
            }
            else if ( heard ) // the whole result (its first guess's figures from z, before z is the answer)
            {
                out.solved[k] = attitude_result( *problem, std::move( *r ) );
            }
            else
            {
                out.solved[k] = AttitudeResult{ .sqp = std::move( *r ) };
            }
            if ( out.solved[k] )
            {
                problem->z = out.solved[k]->sqp.z;
            }
        }
        seconds[k] = std::chrono::duration< double >( std::chrono::steady_clock::now() - began ).count();
    };
    if ( !heard )
    {
        ci::for_points( points, d.setup.threads, solve );
        return out;
    }
    ci::for_points_heard(
        points, d.setup.threads, solve, stopped,
        [&]( std::size_t k )
        {
            if ( out.solved[k] )
            {
                s.first_solved( k, points, *out.solved[k], seconds[k] );
            }
        } );
    return out;
}

} // namespace detail::attitude_transfer_impl

// Spec 0029 increment 3: the joint problem and its first guess, on the transfer's optimum alone (`alone`, solved with
// the setup's transfer: its unknowns those of collocation_start( s.transfer )), each point's attitude solved alone
// there where s.solved_first (over threads), else increment 1's first guess.
struct AttitudeTransferProblem
{
    SparseProblem problem;
    Eigen::VectorXd z;
    std::shared_ptr< const detail::attitude_transfer_impl::Joint > data;
    std::vector< AttitudeResult > first; // each point's own solve, where solved first
};

[[nodiscard]] std::expected< AttitudeTransferProblem, Error > attitude_transfer_problem(
    const AttitudeTransferSetup& s, const CollocationResult& alone );

namespace detail::attitude_transfer_impl
{

// Point k's attitude at the joint optimum: increment 1's result fields from its block (q, rates, accelerations, the
// power, +Z's angle from the law), on the revolution at the optimum's state and costates; revision 6: the first guess's
// figures there as increment 1 gives them (yaw steering's largest rate and acceleration, its power), and the joint
// solve's verdict and counts (`verdict_of`: none of its unknowns, multipliers or iterations, the result's alone).
[[nodiscard]] inline std::expected< AttitudeResult, Error > point_result(
    const AttitudeTransferSetup& s, const Joint& jd, const ci::PlaceInputs& in, const Eigen::VectorXd& z, std::size_t k,
    const SqpResult& joint, double infeasibility )
{
    auto data = ai::data_of( point_setup( s, *jd.trajectory, in ) );
    if ( !data )
    {
        return std::unexpected{ data.error() };
    }
    ai::Data& a = **data;
    const ai::Guess guess = ai::first_guess( a ); // (9); it sets the wrap's sign, the block's is set after it
    a.sign = jd.blocks[k]->sign;
    AttitudeResult out = ai::result_of( a, Eigen::VectorXd{ z.segment( jd.first( k ), jd.na ) } );
    out.demand = ai::demand_of( a ); // (38): what the joint answer's law asks here (never refused: the law is free)
    out.sqp = SqpResult{ .stationarity = joint.stationarity,
                         .iterations = joint.iterations,
                         .evaluations = joint.evaluations,
                         .met = joint.met,
                         .converged = joint.converged,
                         .within_bounds = joint.within_bounds,
                         .stop = joint.stop };
    out.infeasibility = infeasibility;
    out.guess_power = ai::power( a, guess.z );
    out.guess_rate = guess.rate;
    out.guess_acceleration = guess.acceleration;
    return out;
}

} // namespace detail::attitude_transfer_impl

// (14): the joint solve's options: a met point done where its step promises less than 1e-9 of the merit (the attitudes'
// flat yaw, as increment 1's (12): GTO to GEO's joint solve in 7 iterations, not 130, its objective 5e-7 of the
// transfer from the longer solve's).
[[nodiscard]] SqpOptions attitude_transfer_options();

namespace detail::attitude_transfer_impl
{

// (25): one width's solve: the transfer alone, the joint problem on it and its answer.
struct WidthSolve
{
    CollocationResult alone;
    AttitudeTransferProblem start;
    SqpResult answer;
};

[[nodiscard]] inline std::expected< WidthSolve, Error > solve_width(
    const AttitudeTransferSetup& step, const SqpOptions& options )
{
    auto alone = collocated_transfer( step.transfer );
    if ( !alone )
    {
        return std::unexpected{ alone.error() };
    }
    auto start = attitude_transfer_problem( step, *alone );
    if ( !start )
    {
        return std::unexpected{ start.error() };
    }
    auto r = minimise_sparse( start->problem, start->z, options );
    if ( !r )
    {
        return std::unexpected{ r.error() };
    }
    return WidthSolve{ .alone = std::move( *alone ), .start = std::move( *start ), .answer = std::move( *r ) };
}

[[nodiscard]] inline AttitudeTransferStep step_of( double width, const WidthSolve& w )
{
    const Joint& jd = *w.start.data;
    const ci::Unpacked ut = ci::unpack( *jd.trajectory, Eigen::VectorXd{ w.answer.z.head( jd.nt ) } );
    return AttitudeTransferStep{ .width = width,
                                 .duration = ut.duration,
                                 .mass = ut.y.back()[5] * jd.trajectory->m0,
                                 .alone_duration = w.alone.outcome.duration,
                                 .iterations = w.answer.iterations };
}

// The joint answer's result: the transfer's part, each point's attitude there, the figures over them.
[[nodiscard]] inline std::expected< AttitudeTransferResult, Error > transfer_result(
    const AttitudeTransferSetup& step, WidthSolve w, std::vector< AttitudeTransferStep > steps )
{
    const Joint& jd = *w.start.data;
    AttitudeTransferResult out{ .sqp = std::move( w.answer ),
                                .alone_duration = w.alone.outcome.duration,
                                .steps = std::move( steps ) };
    SqpResult part = out.sqp;
    part.z = out.sqp.z.head( jd.nt );
    part.multipliers = out.sqp.multipliers.head( jd.mt );
    out.transfer = collocation_result( *jd.trajectory, std::move( part ) );
    const ci::Data& d = *jd.trajectory;
    const ci::Unpacked ut = ci::unpack( d, Eigen::VectorXd{ out.sqp.z.head( jd.nt ) } );
    const std::vector< ci::PlaceInputs > inputs = block_inputs( d, ut );
    const double infeasibility = attitude_impl::violation( w.start.problem, out.sqp.residual );
    for ( std::size_t k = 0; k < jd.points(); ++k ) // revision 13
    {
        out.shares.push_back( jd.lifted ? step.places[k] : d.share( k ) );
    }
    double power = 0.0;
    for ( std::size_t k = 0; k < jd.points(); ++k )
    {
        auto a = point_result( step, jd, inputs[k], out.sqp.z, k, out.sqp, infeasibility );
        if ( !a )
        {
            return std::unexpected{ a.error() };
        }
        power += a->power;
        out.pointing = std::max( out.pointing, a->pointing );
        out.coast_pointing = std::max( out.coast_pointing, a->coast_pointing );
        out.mesh_pointing = std::max( out.mesh_pointing, a->mesh_pointing );
        for ( std::size_t j = 0; j < a->rates.size(); ++j )
        {
            out.rate = std::max( out.rate, a->rates[j].cwiseAbs().maxCoeff() );
            out.acceleration = std::max( out.acceleration, a->accelerations[j].cwiseAbs().maxCoeff() );
        }
        out.attitudes.push_back( std::move( *a ) );
    }
    out.power = power / static_cast< double >( jd.points() );
    return out;
}

} // namespace detail::attitude_transfer_impl

// Spec 0029 increment 3: the transfer and each design point's attitude together, the costates the law's controls and +Z
// held on their law; from the transfer alone (solved first) and each point's attitude there. Increment 4 (25): where
// the setup gives widths and the thrust has a switch, one solve a width, its transfer alone warm from the one before.
[[nodiscard]] std::expected< AttitudeTransferResult, Error > attitude_transfer(
    const AttitudeTransferSetup& s, const SqpOptions& options = attitude_transfer_options() );

} // namespace lunorbit::problem
