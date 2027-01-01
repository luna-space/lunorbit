// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Spec 0030 increment 5, tier H: the base dynamics' node Jacobians to the state, d a / d( r, v ), at many nodes in
// one call. A transfer's pass 2 takes them from here for every segment at once and adds the thrust's own
// (arcs.hpp, fly_arcs_from): on the host's threads (HostStateJacobians, any dynamics), or a model's node-Jacobian
// batch, the host's or a device's (lunorbit::gpu::DeviceExecutor), seen in the transfer's axes (TurnedStateJacobians).
#include <algorithm>
#include <cstddef>
#include <expected>
#include <format>
#include <limits>
#include <span>
#include <thread>
#include <type_traits>
#include <utility>
#include <vector>

#include "lunorbit/dynamics/events.hpp"
#include "lunorbit/dynamics/host/arcs.hpp"
#include "lunorbit/dynamics/host/jacobian_batch.hpp"
#include "lunorbit/dynamics/host/model_boundary.hpp"
#include "lunorbit/dynamics/host/two_pass.hpp"
#include "lunorbit/dynamics/lobatto.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/epoch.hpp"

namespace lunorbit::dynamics
{

// out[i] = the base's d a / d( r, v ) at nodes[i]. The base's modes must not change it (dynamics whose mode is an
// empty type: a model's, whose shadow contacts end steps alone). Not thread-safe: one call at a time.
class StateJacobianBatch
{
public:
    using Node = LobattoNode< time_frames::TimeScale::TDB >;

    StateJacobianBatch() = default;
    virtual ~StateJacobianBatch() = default;

    [[nodiscard]] virtual std::expected< void, Error > evaluate(
        std::span< const Node > nodes, std::span< StateJacobian > out ) = 0;

protected:
    StateJacobianBatch( const StateJacobianBatch& ) = default;
    StateJacobianBatch& operator=( const StateJacobianBatch& ) = default;
    StateJacobianBatch( StateJacobianBatch&& ) = default;
    StateJacobianBatch& operator=( StateJacobianBatch&& ) = default;
};

namespace detail::state_jacobians_impl
{

inline std::expected< void, Error > check_sizes( std::size_t nodes, std::size_t out )
{
    if ( nodes != out )
    {
        return std::unexpected{ Error{ .component = "dynamics.state_jacobians",
                                       .message = std::format( "{} nodes but room for {} Jacobians", nodes, out ) } };
    }
    return {};
}

} // namespace detail::state_jacobians_impl

// On the host's threads: the nodes in `threads` contiguous ranges, each Jacobian as arcs.hpp's base_jacobians
// evaluates it (the same bits, whatever the thread count).
template< class F >
    requires std::is_empty_v< typename F::Mode >
class HostStateJacobians final : public StateJacobianBatch
{
public:
    // f must outlive the batch.
    explicit HostStateJacobians( const F& f, std::size_t threads = 1 ) noexcept
        : f_{ &f }
        , threads_{ std::max< std::size_t >( threads, 1 ) }
    {
    }

    [[nodiscard]] std::expected< void, Error > evaluate(
        std::span< const Node > nodes, std::span< StateJacobian > out ) override
    {
        if ( const auto ok = detail::state_jacobians_impl::check_sizes( nodes.size(), out.size() ); !ok )
        {
            return ok;
        }
        const std::size_t n = nodes.size();
        const std::size_t threads = std::min( threads_, std::max< std::size_t >( n, 1 ) );
        constexpr std::size_t none = std::numeric_limits< std::size_t >::max();
        std::vector< std::size_t > failed( threads, none );
        std::vector< Error > errors( threads );
        const InMode< F > base{ .model = f_, .mode = {} };
        const auto work = [&]( std::size_t w )
        {
            for ( std::size_t i = w * n / threads; i < ( w + 1 ) * n / threads; ++i )
            {
                const auto j =
                    node_jacobian< ArcPiece< F >::node_capacity >( base, nodes[i].t_ref, nodes[i].dt, nodes[i].x );
                if ( !j )
                {
                    failed[w] = i;
                    errors[w] = to_error(
                        IntegrationError< typename F::Error >{ .status = IntegrationStatus::DynamicsFailed,
                                                               .dynamics = j.error() } );
                    return;
                }
                out[i] = j->template leftCols< 6 >();
            }
        };
        {
            std::vector< std::jthread > pool;
            for ( std::size_t w = 1; w < threads; ++w )
            {
                pool.emplace_back( work, w );
            }
            work( 0 );
        }
        for ( std::size_t w = 0; w < threads; ++w )
        {
            if ( failed[w] != none )
            {
                return std::unexpected{ errors[w] };
            }
        }
        return {};
    }

private:
    const F* f_;
    std::size_t threads_;
};

// A model's node-Jacobian batch for its dynamics turned to the axes q (steered.hpp's Rotated< ModelDynamics >: q's
// rows the axes in the model's frame): each node's state turned back to the model's frame, its Jacobian turned to q's,
// q [ J_r q^T | J_v q^T ]; the model's parameters at their values p (columns of their own, not used). The same as
// HostStateJacobians of the Rotated dynamics to the rounding of the turns (and of the device's elementary
// functions). Nodes go to the batch `chunk` at a time.
class TurnedStateJacobians final : public StateJacobianBatch
{
public:
    // The batch must outlive this.
    TurnedStateJacobians( NodeJacobianBatch& batch, Mat3d q, std::vector< double > p, std::size_t chunk = 1U << 17U )
        : batch_{ &batch }
        , q_{ std::move( q ) }
        , p_{ std::move( p ) }
        , chunk_{ std::max< std::size_t >( chunk, 1 ) }
    {
    }

    [[nodiscard]] std::expected< void, Error > evaluate(
        std::span< const Node > nodes, std::span< StateJacobian > out ) override
    {
        if ( const auto ok = detail::state_jacobians_impl::check_sizes( nodes.size(), out.size() ); !ok )
        {
            return ok;
        }
        if ( 6 + p_.size() > local_capacities.back() )
        {
            return std::unexpected{ Error{
                .component = "dynamics.state_jacobians",
                .message =
                    std::format( "a model of {} parameters: more than a node Jacobian's columns", p_.size() ) } };
        }
        const Mat3d back = q_.transpose();
        std::vector< Node > turned;
        for ( std::size_t first = 0; first < nodes.size(); first += chunk_ )
        {
            const std::size_t count = std::min( chunk_, nodes.size() - first );
            turned.assign(
                nodes.begin() + static_cast< std::ptrdiff_t >( first ),
                nodes.begin() + static_cast< std::ptrdiff_t >( first + count ) );
            for ( Node& node : turned )
            {
                const Vec3d r = back * node.x.head< 3 >();
                const Vec3d v = back * node.x.tail< 3 >();
                node.x.head< 3 >() = r;
                node.x.tail< 3 >() = v;
            }
            const auto ok = detail::two_pass_impl::with_capacity(
                6 + p_.size(),
                [&]< std::size_t C >() -> std::expected< void, Error >
                {
                    std::vector< NodeJacobian< C > > jac( count );
                    if ( auto e = batch_->evaluate(
                             std::span< const double >{ p_ }, std::span< const Node >{ turned },
                             std::span< NodeJacobian< C > >{ jac } );
                         !e )
                    {
                        return e;
                    }
                    for ( std::size_t i = 0; i < count; ++i )
                    {
                        StateJacobian& j = out[first + i];
                        j.leftCols< 3 >() = q_ * jac[i].template leftCols< 3 >() * back;
                        j.rightCols< 3 >() = q_ * jac[i].template middleCols< 3 >( 3 ) * back;
                    }
                    return {};
                } );
            if ( !ok )
            {
                return ok;
            }
        }
        return {};
    }

private:
    NodeJacobianBatch* batch_;
    Mat3d q_;
    std::vector< double > p_;
    std::size_t chunk_;
};

} // namespace lunorbit::dynamics
