// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Node-Jacobian batches (spec 0009, "Streamed pass 2"), tier H: the Jacobians of the Lobatto pass 2 at many nodes in
// one call, on host threads (HostJacobianBatch) or on a GPU (lunorbit::gpu::DeviceExecutor). With a batch,
// propagate_two_pass hands the nodes of completed pass-1 steps to it while pass 1 continues
// (TwoPassOptions::batch).
#include <algorithm>
#include <cstddef>
#include <expected>
#include <format>
#include <limits>
#include <span>
#include <thread>
#include <vector>

#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/model_boundary.hpp"
#include "lunorbit/dynamics/lobatto.hpp"
#include "lunorbit/dynamics/model.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/format.hpp"

namespace lunorbit::dynamics
{

// Evaluates node Jacobians for one model: out[i] = node_jacobian< C >( f, nodes[i] ), where f is the model's dynamics
// with the parameter values p (index order) seeded on columns 6 .. 6 + K - 1, for each local capacity C. Not
// thread-safe: one batch per propagation in flight (a batch may keep a workspace, ADR-0028).
class NodeJacobianBatch
{
public:
    using Node = LobattoNode< time_frames::TimeScale::TDB >;
    template< std::size_t C >
    using Out = std::span< NodeJacobian< C > >;

    NodeJacobianBatch() = default;
    virtual ~NodeJacobianBatch() = default;

    // The model the batch evaluates; propagate_two_pass accepts the batch only for this model.
    [[nodiscard]] virtual const Model& model() const noexcept = 0;

    // Fills out (out.size() == nodes.size()); an error names the first node that failed.
    [[nodiscard]] virtual std::expected< void, Error > evaluate(
        std::span< const double > p, std::span< const Node > nodes, Out< local_capacities[0] > out ) = 0;
    [[nodiscard]] virtual std::expected< void, Error > evaluate(
        std::span< const double > p, std::span< const Node > nodes, Out< local_capacities[1] > out ) = 0;
    [[nodiscard]] virtual std::expected< void, Error > evaluate(
        std::span< const double > p, std::span< const Node > nodes, Out< local_capacities[2] > out ) = 0;
    [[nodiscard]] virtual std::expected< void, Error > evaluate(
        std::span< const double > p, std::span< const Node > nodes, Out< local_capacities[3] > out ) = 0;

protected:
    NodeJacobianBatch( const NodeJacobianBatch& ) = default;
    NodeJacobianBatch& operator=( const NodeJacobianBatch& ) = default;
    NodeJacobianBatch( NodeJacobianBatch&& ) = default;
    NodeJacobianBatch& operator=( NodeJacobianBatch&& ) = default;
};

namespace detail::jacobian_batch_impl
{

inline std::expected< void, Error > check_sizes( std::size_t nodes, std::size_t out )
{
    if ( nodes != out )
    {
        return std::unexpected{ Error{ .component = "dynamics.jacobian_batch",
                                       .message = std::format( "{} nodes but room for {} Jacobians", nodes, out ) } };
    }
    return {};
}

inline Error node_error( std::size_t i, const NodeJacobianBatch::Node& node, const ModelError& e )
{
    return Error{ .component = "dynamics.jacobian_batch",
                  .message = std::format( "node {} ({} + {} s): {}", i, node.t_ref, node.dt, describe( e ) ) };
}

} // namespace detail::jacobian_batch_impl

// The batch on host threads: the nodes split into `threads` contiguous ranges. Results do not depend on the thread
// count (each Jacobian is one model evaluation).
class HostJacobianBatch final : public NodeJacobianBatch
{
public:
    // The model must outlive the batch.
    explicit HostJacobianBatch( const Model& model, std::size_t threads = 1 ) noexcept
        : model_{ &model }
        , threads_{ std::max< std::size_t >( threads, 1 ) }
    {
    }

    [[nodiscard]] const Model& model() const noexcept override { return *model_; }

    [[nodiscard]] std::expected< void, Error > evaluate(
        std::span< const double > p, std::span< const Node > nodes, Out< local_capacities[0] > out ) override
    {
        return run< local_capacities[0] >( p, nodes, out );
    }
    [[nodiscard]] std::expected< void, Error > evaluate(
        std::span< const double > p, std::span< const Node > nodes, Out< local_capacities[1] > out ) override
    {
        return run< local_capacities[1] >( p, nodes, out );
    }
    [[nodiscard]] std::expected< void, Error > evaluate(
        std::span< const double > p, std::span< const Node > nodes, Out< local_capacities[2] > out ) override
    {
        return run< local_capacities[2] >( p, nodes, out );
    }
    [[nodiscard]] std::expected< void, Error > evaluate(
        std::span< const double > p, std::span< const Node > nodes, Out< local_capacities[3] > out ) override
    {
        return run< local_capacities[3] >( p, nodes, out );
    }

private:
    template< std::size_t C >
    std::expected< void, Error > run( std::span< const double > p, std::span< const Node > nodes, Out< C > out ) const
    {
        using Local = math::Dual< double, math::Static< C > >;
        if ( const auto ok = detail::jacobian_batch_impl::check_sizes( nodes.size(), out.size() ); !ok )
        {
            return ok;
        }
        std::vector< Local > p_local;
        p_local.reserve( p.size() );
        for ( std::size_t j = 0; j < p.size(); ++j )
        {
            p_local.push_back( Local::variable( p[j], 6 + j ) );
        }
        const auto f = model_->dynamics( std::span< const Local >{ p_local } );
        if ( !f )
        {
            return std::unexpected{ f.error() };
        }
        const std::size_t n = nodes.size();
        const std::size_t threads = std::min( threads_, std::max< std::size_t >( n, 1 ) );
        constexpr std::size_t none = std::numeric_limits< std::size_t >::max();
        std::vector< std::size_t > failed( threads, none ); // first failed node of each range
        std::vector< ModelError > errors( threads );
        const auto work = [&]( std::size_t w )
        {
            for ( std::size_t i = w * n / threads; i < ( w + 1 ) * n / threads; ++i )
            {
                const auto j = node_jacobian< C >( *f, nodes[i].t_ref, nodes[i].dt, nodes[i].x );
                if ( !j )
                {
                    failed[w] = i;
                    errors[w] = j.error();
                    return;
                }
                out[i] = *j;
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
                return std::unexpected{ detail::jacobian_batch_impl::node_error(
                    failed[w], nodes[failed[w]], errors[w] ) };
            }
        }
        return {};
    }

    const Model* model_;
    std::size_t threads_;
};

} // namespace lunorbit::dynamics
