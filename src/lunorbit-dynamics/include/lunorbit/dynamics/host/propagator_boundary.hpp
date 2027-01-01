// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Propagator boundary (spec 0004 (8), ADR-0006 item 1), tier H.
//
// An arc is propagated once with local derivative columns for its own inputs: the initial state x0 (N columns)
// and the offset of the initial epoch (one column, spec 0004 (8b)). A state at a fixed epoch t is then mapped to
// the inputs' global columns:
//
//   x( t ).d = [ Phi( t, t0 ) | chi( t, t0 ) ] [ x0.d ; t0.d ]
//
// with chi from the offset column converted to the fixed epoch (at_exact_epoch). Model parameters are part of
// the state (with zero derivative), so their columns of Phi are Psi of (8). The cost is one propagation with
// N + 1 columns, whatever the number of global columns; the inputs may use any derivative storage (Static,
// Bounded, Dynamic).
//
// Without epoch partials (no t0_offset argument), the arc has N local columns and double stage offsets, so
// time-dependent models (ephemerides) run in plain arithmetic (spec 0003 (8)).
#include <algorithm>
#include <cstddef>
#include <expected>
#include <string>
#include <type_traits>

#include "lunorbit/dynamics/dop853.hpp"
#include "lunorbit/dynamics/events.hpp"
#include "lunorbit/dynamics/host/trajectory.hpp"
#include "lunorbit/dynamics/integration.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/jacobian.hpp"
#include "lunorbit/math/vector_dual.hpp"
#include "lunorbit/time_frames/epoch.hpp"

namespace lunorbit::dynamics
{

template< int N, time_frames::TimeScale S, math::DerivativePolicy G, bool Epoch = true >
struct BoundaryArc
{
    // Local columns: x0[0 .. N-1], then (with Epoch) the initial-epoch offset.
    static constexpr int inputs_count = Epoch ? N + 1 : N;
    using Local = math::Dual< double, math::Static< static_cast< std::size_t >( inputs_count ) > >;
    using Offset = std::conditional_t< Epoch, Local, double >;
    using Global = math::Dual< double, G >;
    using InputJacobian = math::VectorDual< double, inputs_count, G >::Jacobian;

    Trajectory< Local, N, S, Offset > local;
    InputJacobian inputs{}; // rows: d x0[i] / d( global columns ), then d t0 / d( global columns )

    // The state at the fixed epoch t (t0 <= t <= the arc end), with the inputs' global columns.
    template< class F >
        requires Dynamics< F, double, double, N, S >
    [[nodiscard]] std::expected< Vec< Global, N >, Error > state( const F& f, const time_frames::Epoch< S >& t ) const
    {
        const auto moving = local.state( t ); // at t + delta0
        if ( !moving )
        {
            return std::unexpected{ moving.error() };
        }
        const auto fixed = at_fixed_epoch( f, t, *moving );
        if ( !fixed )
        {
            return std::unexpected{ fixed.error() };
        }
        const Mat< double, N, inputs_count > phi_chi = math::jacobian( *fixed ); // [ Phi | chi ]
        const math::VectorDual< double, N, G > y{ math::values( *fixed ), phi_chi * inputs };
        return math::to_elements( y );
    }

private:
    // The local state at t + delta0 converted to the fixed epoch t (spec 0004 (8b)); unchanged without Epoch.
    template< class F >
    [[nodiscard]] std::expected< Vec< Local, N >, Error > at_fixed_epoch(
        const F& f, const time_frames::Epoch< S >& t, const Vec< Local, N >& x ) const
    {
        if constexpr ( Epoch )
        {
            const auto shifted = at_exact_epoch( f, t, local.end.delta0, x );
            if ( !shifted )
            {
                return std::unexpected{ Error{ .component = "dynamics.boundary",
                                               .message = std::string{ describe( shifted.error() ) } } };
            }
            return *shifted;
        }
        else
        {
            static_cast< void >( f );
            static_cast< void >( t );
            return x;
        }
    }
};

// Propagates x0 from t0 + t0_offset to t_end (an exact epoch) through the boundary. The offset's value must be 0;
// its derivative part carries the global columns of the initial epoch.
template< class F, int N, time_frames::TimeScale S, math::DerivativePolicy G >
    requires Dynamics<
        F, math::Dual< double, math::Static< static_cast< std::size_t >( N ) + 1 > >,
        math::Dual< double, math::Static< static_cast< std::size_t >( N ) + 1 > >, N, S >
std::expected< BoundaryArc< N, S, G >, Error > propagate_boundary(
    const F& f, const Dop853Settings& settings, const time_frames::Epoch< S >& t0,
    const math::Dual< double, G >& t0_offset, const Vec< math::Dual< double, G >, N >& x0,
    const time_frames::Epoch< S >& t_end, std::size_t reserve = 1024 )
{
    using Arc = BoundaryArc< N, S, G >;
    using Local = Arc::Local;
    auto local = propagate(
        f, settings, t0, math::seed< Local >( math::values( x0 ) ), t_end, Local::variable( 0.0, N ), reserve );
    if ( !local )
    {
        return std::unexpected{ local.error() };
    }
    // The global derivative rows of the inputs ( x0, t0 ); missing columns are zero.
    Vec< math::Dual< double, G >, N + 1 > u;
    u.template head< N >() = x0;
    u[N] = t0_offset;
    return Arc{ .local = std::move( *local ), .inputs = math::jacobian( u ) };
}

// Without epoch partials: N local columns, double stage offsets.
template< class F, int N, time_frames::TimeScale S, math::DerivativePolicy G >
    requires Dynamics< F, math::Dual< double, math::Static< static_cast< std::size_t >( N ) > >, double, N, S >
std::expected< BoundaryArc< N, S, G, false >, Error > propagate_boundary(
    const F& f, const Dop853Settings& settings, const time_frames::Epoch< S >& t0,
    const Vec< math::Dual< double, G >, N >& x0, const time_frames::Epoch< S >& t_end, std::size_t reserve = 1024 )
{
    using Arc = BoundaryArc< N, S, G, false >;
    auto local =
        propagate( f, settings, t0, math::seed< typename Arc::Local >( math::values( x0 ) ), t_end, 0.0, reserve );
    if ( !local )
    {
        return std::unexpected{ local.error() };
    }
    return Arc{ .local = std::move( *local ), .inputs = math::jacobian( x0 ) };
}

} // namespace lunorbit::dynamics
