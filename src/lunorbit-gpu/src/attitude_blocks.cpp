// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// DeviceAttitudeBlocks (host side; the kernels are in attitude.cu).
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <format>
#include <memory>
#include <span>
#include <string>
#include <utility>
#include <vector>

#include "lunorbit/dynamics/attitude_revolution.hpp"
#include "lunorbit/dynamics/host/attitude_batch.hpp"
#include "lunorbit/gpu/host/attitude.hpp"
#include "lunorbit/host/error.hpp"

#include "kernels.hpp"

namespace lunorbit::gpu
{

namespace
{

constexpr std::size_t ni = dynamics::attitude_interval_inputs;
constexpr std::size_t nn = dynamics::attitude_node_inputs;

Error gpu_error( std::string message )
{
    return Error{ .component = "gpu", .message = std::move( message ) };
}

// The blocks packed for the kernels, the weights where `weighted`.
struct Packed
{
    std::vector< dynamics::AttitudeRevolution > revolutions;
    std::vector< double > suns;
    std::vector< std::uint32_t > interval_revolution;
    std::vector< std::uint32_t > interval_index;
    std::vector< double > interval_u;
    std::vector< double > interval_y;
    std::vector< std::uint32_t > node_revolution;
    std::vector< std::uint32_t > node_index;
    std::vector< double > node_u;
    std::vector< double > node_y;

    [[nodiscard]] detail::AttitudeBlocksIn view() const noexcept
    {
        return detail::AttitudeBlocksIn{ .revolutions = revolutions.data(),
                                         .suns = suns.data(),
                                         .count = revolutions.size(),
                                         .interval_revolution = interval_revolution.data(),
                                         .interval_index = interval_index.data(),
                                         .interval_u = interval_u.data(),
                                         .interval_y = interval_y.data(),
                                         .intervals = interval_index.size(),
                                         .node_revolution = node_revolution.data(),
                                         .node_index = node_index.data(),
                                         .node_u = node_u.data(),
                                         .node_y = node_y.data(),
                                         .nodes = node_index.size() };
    }
};

std::expected< Packed, Error > pack(
    std::span< const dynamics::AttitudeBatchRevolution > revolutions,
    std::span< const dynamics::AttitudeIntervalBlock > intervals, std::span< const dynamics::AttitudeNodeBlock > nodes,
    bool weighted )
{
    Packed out;
    for ( const auto& r : revolutions )
    {
        out.revolutions.push_back( r.revolution );
        out.suns.insert( out.suns.end(), r.sun.begin(), r.sun.end() );
    }
    for ( const auto& b : intervals )
    {
        if ( b.revolution >= revolutions.size() || b.interval >= revolutions[b.revolution].revolution.intervals )
        {
            return std::unexpected{ gpu_error(
                std::format( "an interval {} of revolution {}", b.interval, b.revolution ) ) };
        }
        out.interval_revolution.push_back( b.revolution );
        out.interval_index.push_back( b.interval );
        out.interval_u.insert( out.interval_u.end(), b.u.begin(), b.u.end() );
        if ( weighted )
        {
            out.interval_y.insert( out.interval_y.end(), b.y.begin(), b.y.end() );
        }
    }
    for ( const auto& b : nodes )
    {
        if ( b.revolution >= revolutions.size() || b.node >= revolutions[b.revolution].revolution.count() )
        {
            return std::unexpected{ gpu_error( std::format( "a node {} of revolution {}", b.node, b.revolution ) ) };
        }
        out.node_revolution.push_back( b.revolution );
        out.node_index.push_back( b.node );
        out.node_u.insert( out.node_u.end(), b.u.begin(), b.u.end() );
        if ( weighted )
        {
            out.node_y.insert( out.node_y.end(), b.y.begin(), b.y.end() );
        }
    }
    return out;
}

void count( BatchStats& stats, std::size_t blocks, float kernel_ms, std::chrono::steady_clock::time_point start )
{
    stats.launches += blocks > 0 ? 1U : 0U;
    stats.nodes += blocks;
    stats.kernel_ms += static_cast< double >( kernel_ms );
    stats.total_ms += std::chrono::duration< double, std::milli >( std::chrono::steady_clock::now() - start ).count();
}

std::expected< void, Error > sized( std::size_t have, std::size_t want, const char* what )
{
    if ( have != want )
    {
        return std::unexpected{ gpu_error( std::format( "room for {} {} where {} are needed", have, what, want ) ) };
    }
    return {};
}

} // namespace

void detail::BlocksWorkspaceDeleter::operator()( BlocksWorkspace* ws ) const noexcept
{
    release( ws );
}

std::expected< DeviceAttitudeBlocks, Error > DeviceAttitudeBlocks::create( int device )
{
    detail::BlocksWorkspace* ws{ nullptr };
    if ( const auto s = detail::create( device, ws ); !s.ok() )
    {
        return std::unexpected{ gpu_error( s.message ) };
    }
    return DeviceAttitudeBlocks{ std::unique_ptr< detail::BlocksWorkspace, detail::BlocksWorkspaceDeleter >{ ws } };
}

std::expected< void, Error > DeviceAttitudeBlocks::jacobians(
    std::span< const dynamics::AttitudeBatchRevolution > revolutions,
    std::span< const dynamics::AttitudeIntervalBlock > intervals, std::span< const dynamics::AttitudeNodeBlock > nodes,
    std::span< double > interval_partials, std::span< double > node_partials )
{
    if ( auto c = sized( interval_partials.size(), 14 * ni * intervals.size(), "intervals' partials" ); !c )
    {
        return c;
    }
    if ( auto c = sized( node_partials.size(), 3 * nn * nodes.size(), "nodes' partials" ); !c )
    {
        return c;
    }
    const auto start = std::chrono::steady_clock::now();
    auto packed = pack( revolutions, intervals, nodes, false );
    if ( !packed )
    {
        return std::unexpected{ packed.error() };
    }
    float kernel_ms{ 0.0F };
    if ( const auto s = detail::attitude_jacobians(
             *ws_, packed->view(), interval_partials.data(), node_partials.data(), kernel_ms );
         !s.ok() )
    {
        return std::unexpected{ gpu_error( s.message ) };
    }
    count( jacobians_, intervals.size() + nodes.size(), kernel_ms, start );
    return {};
}

std::expected< void, Error > DeviceAttitudeBlocks::hessians(
    std::span< const dynamics::AttitudeBatchRevolution > revolutions,
    std::span< const dynamics::AttitudeIntervalBlock > intervals, std::span< const dynamics::AttitudeNodeBlock > nodes,
    std::span< double > interval_hessians, std::span< double > node_gradients, std::span< double > node_hessians )
{
    if ( auto c = sized( interval_hessians.size(), ni * ni * intervals.size(), "intervals' second partials" ); !c )
    {
        return c;
    }
    if ( auto c = sized( node_gradients.size(), nn * nodes.size(), "nodes' gradients" ); !c )
    {
        return c;
    }
    if ( auto c = sized( node_hessians.size(), nn * nn * nodes.size(), "nodes' second partials" ); !c )
    {
        return c;
    }
    const auto start = std::chrono::steady_clock::now();
    auto packed = pack( revolutions, intervals, nodes, true );
    if ( !packed )
    {
        return std::unexpected{ packed.error() };
    }
    float kernel_ms{ 0.0F };
    if ( const auto s = detail::attitude_hessians(
             *ws_, packed->view(), interval_hessians.data(), node_gradients.data(), node_hessians.data(), kernel_ms );
         !s.ok() )
    {
        return std::unexpected{ gpu_error( s.message ) };
    }
    count( hessians_, intervals.size() + nodes.size(), kernel_ms, start );
    return {};
}

} // namespace lunorbit::gpu
