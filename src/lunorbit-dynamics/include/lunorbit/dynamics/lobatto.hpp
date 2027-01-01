// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Lobatto IIIA collocation of the variational equations on one integrator step (spec 0009 revision 2, eqs. (5)-(8);
// ADR-0026 item 4), tier K. On the pass-1 step [ t_k, t_k + h ] the tangent Y = d x / d( x_k, p ), 6 x C, solves
//
//   Y' = A( t ) Y + [ 0 | B( t ) ],   Y( t_k ) = [ I | 0 ]
//
// with A = d f / d x and B = d f / d p needed only at the s nodes t_k + c_j h: the Jacobians at the nodes come from
// one dual evaluation of the dynamics each, the stage equations are linear and solved directly, and the end node of
// a step is the first node of the next, so a step costs s - 1 Jacobians. Pass 1 gives the states at the nodes: the
// step's own end points, and its dense output inside.
//
// The dynamics must have the form f = ( v, a( t, r, v, p ) ): the first three rows of A are [ 0 I ] and those of B
// are 0. The stage equations then reduce to the velocity rows (eq. (6)), a 3 ( s - 1 ) square system.
#include <array>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>

#include "lunorbit/config.hpp"
#include "lunorbit/dynamics/dop853.hpp"
#include "lunorbit/dynamics/integration.hpp"
#include "lunorbit/expected.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/epoch.hpp"

namespace lunorbit::dynamics
{

inline constexpr std::size_t max_lobatto_nodes = 8;

// The s-node Lobatto IIIA method (Hairer, Wanner, ODE II, IV.5), eq. (5): nodes c_0 = 0 < ... < c_{s-1} = 1 and
// a_ij = L_j( c_i ), with L_j( tau ) = int_0^tau l_j the integrated Lagrange basis on the nodes, stored as
// L_j( tau ) = sum_{q=0..s} e_j,q ( tau - 1/2 )^q for the dense output (eq. (7)); centred, because monomials in tau
// lose up to 2e-13 in double for s = 8. Built on the host (host/lobatto.hpp).
struct LobattoTableau
{
    std::size_t nodes{ 0 };
    std::array< double, max_lobatto_nodes > c{};
    std::array< std::array< double, max_lobatto_nodes >, max_lobatto_nodes > a{};     // a[i][j]
    std::array< std::array< double, max_lobatto_nodes + 1 >, max_lobatto_nodes > e{}; // e[j][q]
};

// Acceleration rows of the Jacobian at a node, d a / d( r, v, p ) = [ J_r | J_v | J_p ], 3 x C (columns past
// 6 + K are zero).
template< std::size_t C >
using NodeJacobian = Eigen::Matrix< double, 3, static_cast< int >( C ) >;

// Y on one step, padded to C columns: [ Phi | Psi ].
template< std::size_t C >
using StepTangent = Eigen::Matrix< double, 6, static_cast< int >( C ) >;

// The result of one step: Y( t_k + h ), the node derivatives K_j = Y'( t_k + c_j h ) (the dense output, eq. (7)),
// and the Jacobian at the end node (the next step's first node).
template< std::size_t C >
struct LobattoStep
{
    StepTangent< C > y{ StepTangent< C >::Zero() };
    std::array< StepTangent< C >, max_lobatto_nodes > k{};
    NodeJacobian< C > end_jacobian{ NodeJacobian< C >::Zero() };
};

// Dynamics that give their node Jacobian themselves (f.node_jacobian< C >( t_ref, dt, x )), with the values of the
// evaluation below: a sum of terms whose parameters reach only some of them (spec 0030 increment 5).
template< class F, std::size_t C, time_frames::TimeScale S >
concept OwnNodeJacobian = requires( const F& f, const time_frames::Epoch< S >& t, double dt, const Vec6d& x ) {
    { f.template node_jacobian< C >( t, dt, x ) } -> std::same_as< Expected< NodeJacobian< C >, typename F::Error > >;
};

// The Jacobian at ( t_ref + dt, x ): f evaluated with the state seeded on columns 0-5; the parameters are seeded
// on columns 6 .. 6 + K - 1 inside f (its parameter values are duals of the same type). Dynamics with their own
// (OwnNodeJacobian) give it.
template< std::size_t C, class F, time_frames::TimeScale S >
[[nodiscard]] LUNORBIT_HD Expected< NodeJacobian< C >, typename F::Error > node_jacobian(
    const F& f, const time_frames::Epoch< S >& t_ref, double dt, const Vec6d& x ) noexcept
{
    if constexpr ( OwnNodeJacobian< F, C, S > )
    {
        return f.template node_jacobian< C >( t_ref, dt, x );
    }
    else
    {
        using Local = math::Dual< double, math::Static< C > >;
        Vec< Local, 6 > xd;
        for ( int i = 0; i < 6; ++i )
        {
            xd[i] = Local::variable( x[i], static_cast< std::size_t >( i ) );
        }
        const auto dx = f( t_ref, dt, xd );
        if ( !dx )
        {
            return Unexpected{ dx.error() };
        }
        NodeJacobian< C > j;
        for ( int r = 0; r < 3; ++r )
        {
            for ( std::size_t c = 0; c < C; ++c )
            {
                j( r, static_cast< Eigen::Index >( c ) ) = ( *dx )[3 + r].d[c];
            }
        }
        return j;
    }
}

namespace detail::lobatto_impl
{

inline constexpr int max_unknowns = 3 * ( static_cast< int >( max_lobatto_nodes ) - 1 );

template< std::size_t C >
using Block = Eigen::Matrix< double, 3, static_cast< int >( C ) >;

[[nodiscard]] LUNORBIT_HD inline double magnitude( double v ) noexcept
{
    return v < 0.0 ? -v : v;
}

using Square = Eigen::Matrix< double, max_unknowns, max_unknowns >;

template< int Cols >
using Rhs = Eigen::Matrix< double, max_unknowns, Cols >;

// The row of the first largest |m( i, k )|, i >= k; -1 if it is zero or not finite.
[[nodiscard]] LUNORBIT_HD inline int pivot_row( const Square& m, int k, int n ) noexcept
{
    int pivot = k;
    double best = magnitude( m( k, k ) );
    for ( int i = k + 1; i < n; ++i )
    {
        if ( magnitude( m( i, k ) ) > best )
        {
            best = magnitude( m( i, k ) );
            pivot = i;
        }
    }
    return best > 0.0 && best <= std::numeric_limits< double >::max() ? pivot : -1;
}

template< class M >
LUNORBIT_HD void swap_rows( M& m, int a, int b, int columns ) noexcept
{
    for ( int j = 0; j < columns; ++j )
    {
        const double t = m( a, j );
        m( a, j ) = m( b, j );
        m( b, j ) = t;
    }
}

// Rows below k minus multiples of row k.
template< int Cols >
LUNORBIT_HD void eliminate( Square& m, Rhs< Cols >& r, int k, int n ) noexcept
{
    for ( int i = k + 1; i < n; ++i )
    {
        const double l = m( i, k ) / m( k, k );
        for ( int j = k + 1; j < n; ++j )
        {
            m( i, j ) -= l * m( k, j );
        }
        for ( int j = 0; j < Cols; ++j )
        {
            r( i, j ) -= l * r( k, j );
        }
    }
}

template< int Cols >
LUNORBIT_HD void back_substitute( const Square& m, Rhs< Cols >& r, int n ) noexcept
{
    for ( int k = n; k-- > 0; )
    {
        for ( int j = 0; j < Cols; ++j )
        {
            double s = r( k, j );
            for ( int i = k + 1; i < n; ++i )
            {
                s -= m( k, i ) * r( i, j );
            }
            r( k, j ) = s / m( k, k );
        }
    }
}

// Solves M X = R for the first n rows (Gaussian elimination with partial pivoting, the first largest pivot); R
// becomes X. False if a pivot is zero or not finite.
template< int Cols >
[[nodiscard]] LUNORBIT_HD bool solve( Square& m, Rhs< Cols >& r, int n ) noexcept
{
    for ( int k = 0; k < n; ++k )
    {
        const int pivot = pivot_row( m, k, n );
        if ( pivot < 0 )
        {
            return false;
        }
        if ( pivot != k )
        {
            swap_rows( m, k, pivot, n );
            swap_rows( r, k, pivot, Cols );
        }
        eliminate< Cols >( m, r, k, n );
    }
    back_substitute< Cols >( m, r, n );
    return true;
}

// The first row of unknown block i >= 1 in eq. (6).
[[nodiscard]] LUNORBIT_HD inline Eigen::Index block_row( int i ) noexcept
{
    return 3 * static_cast< Eigen::Index >( i - 1 );
}

// W = J_r P + J_v V + [ 0 | J_p ]: the acceleration rows of Y' at a node.
template< std::size_t C >
[[nodiscard]] LUNORBIT_HD Block< C > acceleration_rows(
    const NodeJacobian< C >& j, const Block< C >& p, const Block< C >& v ) noexcept
{
    Block< C > w = j.template leftCols< 3 >() * p + j.template middleCols< 3 >( 3 ) * v;
    for ( std::size_t c = 6; c < C; ++c )
    {
        w.col( static_cast< Eigen::Index >( c ) ) += j.col( static_cast< Eigen::Index >( c ) );
    }
    return w;
}

} // namespace detail::lobatto_impl

// Node j of a pass-1 step: the epoch t_ref + dt and the state there. The end points are the step's exact
// initial value and x_end (the next step's initial value); the interior states come from the dense output.
template< time_frames::TimeScale S >
struct LobattoNode
{
    time_frames::Epoch< S > t_ref{};
    double dt{ 0.0 };
    Vec6d x{ Vec6d::Zero() };
};

template< time_frames::TimeScale S >
[[nodiscard]] LUNORBIT_HD LobattoNode< S > lobatto_node(
    const LobattoTableau& tableau, const Dop853Segment< double, 6, S >& segment, const Vec6d& x_end,
    std::size_t j ) noexcept
{
    if ( j == 0 )
    {
        return { .t_ref = segment.t, .dt = 0.0, .x = segment.r[0] };
    }
    if ( j + 1 == tableau.nodes )
    {
        return { .t_ref = segment.end(), .dt = 0.0, .x = x_end };
    }
    const double cj = tableau.c[j];
    return { .t_ref = segment.t, .dt = cj * segment.h, .x = dense_state( segment, cj ) };
}

// Eqs. (5), (6) on one step of length h from the Jacobians at its s nodes (jac[j] at node j): Y( t_k + h ) and the
// node derivatives in out (out.end_jacobian = jac[s - 1]). False if the collocation system is singular. The
// Jacobians may come from anywhere, e.g. a batch on the GPU (spec 0009, "GPU batch").
template< std::size_t C >
[[nodiscard]] LUNORBIT_HD bool lobatto_solve(
    const LobattoTableau& tableau, double h, std::span< const NodeJacobian< C > > jac, LobattoStep< C >& out ) noexcept
{
    using namespace detail::lobatto_impl;
    constexpr int cols = static_cast< int >( C );
    const int s = static_cast< int >( tableau.nodes );
    const auto a = [&]( int i, int j )
    { return tableau.a[static_cast< std::size_t >( i )][static_cast< std::size_t >( j )]; };
    const auto jr = [&]( int j ) { return jac[static_cast< std::size_t >( j )].template leftCols< 3 >(); };
    const auto jv = [&]( int j ) { return jac[static_cast< std::size_t >( j )].template middleCols< 3 >( 3 ); };

    // Y( t_k ) = [ I | 0 ]: P0 = [ I 0 0 ], V0 = [ 0 I 0 ].
    Block< C > p0 = Block< C >::Zero();
    Block< C > v0 = Block< C >::Zero();
    for ( int i = 0; i < 3; ++i )
    {
        p0( i, i ) = 1.0;
        v0( i, 3 + i ) = 1.0;
    }

    // Eq. (6): unknowns V_1 .. V_{s-1}; the known parts W~_j of W_j from P0 and V_0 = V0. With P0 = [ I 0 0 ] and
    // V0 = [ 0 I 0 ] they are columns of the Jacobian: W~_0 = [ J_r | J_v | J_p ] and W~_j = [ J_r | h a_j0 J_r |
    // J_p ], the products with P0 and V0 without the multiplications (exactly the same values).
    std::array< Block< C >, max_lobatto_nodes > known{};
    known[0] = jac[0];
    for ( int j = 1; j < s; ++j )
    {
        const auto ju = static_cast< std::size_t >( j );
        known[ju] = jac[ju];
        known[ju].template middleCols< 3 >( 3 ) = ( h * a( j, 0 ) ) * jr( j );
    }
    const int n = 3 * ( s - 1 );
    Square m;
    Rhs< cols > r;
    for ( int i = 1; i < s; ++i )
    {
        Block< C > rhs = v0;
        for ( int j = 0; j < s; ++j )
        {
            rhs += ( h * a( i, j ) ) * known[static_cast< std::size_t >( j )];
        }
        r.template block< 3, cols >( block_row( i ), 0 ) = rhs;
        for ( int l = 1; l < s; ++l )
        {
            Mat3d b = ( -h * a( i, l ) ) * jv( l );
            for ( int j = 1; j < s; ++j )
            {
                b -= ( h * h * ( a( i, j ) * a( j, l ) ) ) * jr( j );
            }
            if ( i == l )
            {
                b += Mat3d::Identity();
            }
            m.template block< 3, 3 >( block_row( i ), block_row( l ) ) = b;
        }
    }
    if ( !solve< cols >( m, r, n ) )
    {
        return false;
    }

    // P_j = P0 + h sum_l a_jl V_l, W_j = J_r P_j + J_v V_j + [ 0 | J_p ], K_j = [ V_j ; W_j ].
    std::array< Block< C >, max_lobatto_nodes > v{};
    v[0] = v0;
    for ( int l = 1; l < s; ++l )
    {
        v[static_cast< std::size_t >( l )] = r.template block< 3, cols >( block_row( l ), 0 );
    }
    Block< C > p_end = p0;
    for ( int j = 0; j < s; ++j )
    {
        Block< C > pj = p0;
        for ( int l = 0; l < s; ++l )
        {
            pj += ( h * a( j, l ) ) * v[static_cast< std::size_t >( l )];
        }
        const auto ju = static_cast< std::size_t >( j );
        out.k[ju].template topRows< 3 >() = v[ju];
        out.k[ju].template bottomRows< 3 >() = acceleration_rows< C >( jac[ju], pj, v[ju] );
        p_end = pj;
    }
    out.y.template topRows< 3 >() = p_end;
    out.y.template bottomRows< 3 >() = v[static_cast< std::size_t >( s - 1 )];
    out.end_jacobian = jac[static_cast< std::size_t >( s - 1 )];
    return true;
}

// One Lobatto IIIA step of the variational equations on the pass-1 step `segment` (eqs. (5), (6)): x_end is the
// state at the step's end (the next step's initial value, an exact step result), j_start the Jacobian at its start.
// The other s - 1 Jacobians are evaluated here. Returns IntegrationStatus::Ok, or the failure of a Jacobian or of
// the linear solve.
template< std::size_t C, class F, time_frames::TimeScale S >
[[nodiscard]] LUNORBIT_HD IntegrationError< typename F::Error > lobatto_step(
    const LobattoTableau& tableau, const F& f, const Dop853Segment< double, 6, S >& segment, const Vec6d& x_end,
    const NodeJacobian< C >& j_start, LobattoStep< C >& out ) noexcept
{
    using E = F::Error;
    std::array< NodeJacobian< C >, max_lobatto_nodes > jac{};
    jac[0] = j_start;
    for ( std::size_t j = 1; j < tableau.nodes; ++j )
    {
        const LobattoNode< S > node = lobatto_node( tableau, segment, x_end, j );
        const auto jj = node_jacobian< C >( f, node.t_ref, node.dt, node.x );
        if ( !jj )
        {
            return { IntegrationStatus::DynamicsFailed, jj.error() };
        }
        jac[j] = *jj;
    }
    if ( !lobatto_solve< C >(
             tableau, segment.h, std::span< const NodeJacobian< C > >{ jac }.first( tableau.nodes ), out ) )
    {
        return { IntegrationStatus::SingularCollocation, E{} };
    }
    return { IntegrationStatus::Ok, E{} };
}

// Eq. (7): Y( t_k + tau h ) = [ I | 0 ] + h sum_j L_j( tau ) K_j, for tau in [ 0, 1 ].
template< std::size_t C >
[[nodiscard]] LUNORBIT_HD StepTangent< C > lobatto_dense(
    const LobattoTableau& tableau, double h, std::span< const StepTangent< C > > k, double tau ) noexcept
{
    StepTangent< C > y = StepTangent< C >::Zero();
    for ( int i = 0; i < 6; ++i )
    {
        y( i, i ) = 1.0;
    }
    const double u = tau - 0.5;
    for ( std::size_t j = 0; j < tableau.nodes; ++j )
    {
        double l = tableau.e[j][tableau.nodes];
        for ( std::size_t q = tableau.nodes; q-- > 0; )
        {
            l = tableau.e[j][q] + u * l;
        }
        y += ( h * l ) * k[j];
    }
    return y;
}

// Eq. (8): L( t_k+1 ) = Phi_k L( t_k ) + [ 0 | Psi_k ] for L = [ Phi | Psi ]( ., t0 ) padded to C columns.
template< std::size_t C >
[[nodiscard]] LUNORBIT_HD StepTangent< C > compose_step( const StepTangent< C >& y, const StepTangent< C >& l ) noexcept
{
    StepTangent< C > next = y.template leftCols< 6 >() * l;
    next.template rightCols< static_cast< int >( C ) - 6 >() += y.template rightCols< static_cast< int >( C ) - 6 >();
    return next;
}

// The staggered form (spec 0009, "Staggered form"): the Lobatto steps run as pass-1 steps complete, without a
// stored trajectory. A plain state value (ADR-0028): lobatto_sweep receives each accepted segment in order and
// runs the previous one, whose end state is the new segment's initial value; lobatto_sweep_end runs the last.
template< std::size_t C, time_frames::TimeScale S >
struct LobattoSweep
{
    StepTangent< C > l{ StepTangent< C >::Identity() }; // [ Phi | Psi ]( t_k, t0 ), t_k the pending step's start
    Dop853Segment< double, 6, S > pending{};
    NodeJacobian< C > jacobian{ NodeJacobian< C >::Zero() }; // at the pending step's start
    bool has_pending{ false };
    std::int64_t steps{ 0 }; // completed Lobatto steps
};

template< std::size_t C, class F, time_frames::TimeScale S >
[[nodiscard]] LUNORBIT_HD IntegrationError< typename F::Error > lobatto_sweep(
    const LobattoTableau& tableau, const F& f, LobattoSweep< C, S >& sweep,
    const Dop853Segment< double, 6, S >& segment ) noexcept
{
    using E = F::Error;
    if ( sweep.has_pending )
    {
        LobattoStep< C > step;
        const auto e = lobatto_step< C >( tableau, f, sweep.pending, segment.r[0], sweep.jacobian, step );
        if ( e.status != IntegrationStatus::Ok )
        {
            return e;
        }
        sweep.l = compose_step< C >( step.y, sweep.l );
        sweep.jacobian = step.end_jacobian;
        ++sweep.steps;
    }
    else
    {
        const auto j = node_jacobian< C >( f, segment.t, 0.0, segment.r[0] );
        if ( !j )
        {
            return { IntegrationStatus::DynamicsFailed, j.error() };
        }
        sweep.jacobian = *j;
    }
    sweep.pending = segment;
    sweep.has_pending = true;
    return { IntegrationStatus::Ok, E{} };
}

template< std::size_t C, class F, time_frames::TimeScale S >
[[nodiscard]] LUNORBIT_HD IntegrationError< typename F::Error > lobatto_sweep_end(
    const LobattoTableau& tableau, const F& f, LobattoSweep< C, S >& sweep, const Vec6d& x_end ) noexcept
{
    using E = F::Error;
    if ( !sweep.has_pending )
    {
        return { IntegrationStatus::Ok, E{} };
    }
    LobattoStep< C > step;
    const auto e = lobatto_step< C >( tableau, f, sweep.pending, x_end, sweep.jacobian, step );
    if ( e.status != IntegrationStatus::Ok )
    {
        return e;
    }
    sweep.l = compose_step< C >( step.y, sweep.l );
    sweep.has_pending = false;
    ++sweep.steps;
    return { IntegrationStatus::Ok, E{} };
}

} // namespace lunorbit::dynamics
