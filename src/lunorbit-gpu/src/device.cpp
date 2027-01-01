// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// DeviceModel and DeviceExecutor (host side; the kernels are in kernels.cu).
#include "lunorbit/gpu/host/device.hpp"

#include <chrono>
#include <cstddef>
#include <expected>
#include <format>
#include <memory>
#include <span>
#include <utility>
#include <vector>

#include "lunorbit/dynamics/host/jacobian_batch.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/model_boundary.hpp"
#include "lunorbit/dynamics/model.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/time_frames/host/format.hpp"

#include "kernels.hpp"

namespace lunorbit::gpu
{

static_assert( detail::capacities == dynamics::local_capacities, "kernels.hpp lists the local capacities" );

namespace
{

Error cuda_error( const detail::Status& s )
{
    return Error{ .component = "gpu", .message = s.message };
}

} // namespace

void detail::DeviceDataDeleter::operator()( DeviceData* data ) const noexcept
{
    release( data );
}

void detail::WorkspaceDeleter::operator()( Workspace* ws ) const noexcept
{
    release( ws );
}

int device_count() noexcept
{
    return detail::device_count();
}

std::expected< DeviceInfo, Error > device_info( int device )
{
    detail::DeviceProperties p;
    if ( const auto s = detail::properties( device, p ); !s.ok() )
    {
        return std::unexpected{ cuda_error( s ) };
    }
    return DeviceInfo{ .index = device,
                       .name = p.name,
                       .multiprocessors = p.multiprocessors,
                       .compute_major = p.major,
                       .compute_minor = p.minor,
                       .memory_bytes = p.memory };
}

std::expected< std::shared_ptr< const DeviceModel >, Error > DeviceModel::upload(
    const dynamics::Model& model, int device )
{
    detail::DeviceData* data{ nullptr };
    if ( const auto s = detail::upload( model.view(), device, data ); !s.ok() )
    {
        return std::unexpected{ cuda_error( s ) };
    }
    std::unique_ptr< detail::DeviceData, detail::DeviceDataDeleter > owned{ data };
    return std::shared_ptr< const DeviceModel >{ new DeviceModel{ model, std::move( owned ) } };
}

int DeviceModel::device() const noexcept
{
    return detail::device_of( *data_ );
}

std::size_t DeviceModel::bytes() const noexcept
{
    return detail::bytes( *data_ );
}

std::expected< DeviceExecutor, Error > DeviceExecutor::create( std::shared_ptr< const DeviceModel > model )
{
    if ( !model )
    {
        return std::unexpected{ Error{ .component = "gpu", .message = "no device model" } };
    }
    detail::Workspace* ws{ nullptr };
    if ( const auto s = detail::create( model->device(), ws ); !s.ok() )
    {
        return std::unexpected{ cuda_error( s ) };
    }
    return DeviceExecutor{ std::move( model ), std::unique_ptr< detail::Workspace, detail::WorkspaceDeleter >{ ws } };
}

template< std::size_t C >
std::expected< void, Error > DeviceExecutor::run(
    std::span< const double > p, std::span< const Node > nodes, Out< C > out )
{
    if ( nodes.size() != out.size() )
    {
        return std::unexpected{ Error{
            .component = "gpu",
            .message = std::format( "{} nodes but room for {} Jacobians", nodes.size(), out.size() ) } };
    }
    if ( p.size() != model().parameters().size() || 6 + p.size() > C )
    {
        return std::unexpected{ Error{
            .component = "gpu",
            .message = std::format(
                "{} parameter values for {} parameters and {} columns", p.size(), model().parameters().size(), C ) } };
    }
    const auto start = std::chrono::steady_clock::now();
    std::vector< dynamics::ModelError > errors( nodes.size() );
    float kernel_ms{ 0.0F };
    double* storage = out.empty() ? nullptr : out.front().data();
    const auto s = detail::jacobians< C >(
        *model_->data_, *ws_, p.data(), p.size(), nodes.data(), nodes.size(), storage, errors.data(), kernel_ms );
    if ( !s.ok() )
    {
        return std::unexpected{ cuda_error( s ) };
    }
    stats_.launches += nodes.empty() ? 0U : 1U;
    stats_.nodes += nodes.size();
    stats_.kernel_ms += static_cast< double >( kernel_ms );
    stats_.total_ms += std::chrono::duration< double, std::milli >( std::chrono::steady_clock::now() - start ).count();
    for ( std::size_t i = 0; i < errors.size(); ++i )
    {
        if ( errors[i].kind != dynamics::ModelErrorKind::Ok )
        {
            return std::unexpected{ Error{
                .component = "gpu",
                .message = std::format(
                    "node {} ({} + {} s): {}", i, nodes[i].t_ref, nodes[i].dt, dynamics::describe( errors[i] ) ) } };
        }
    }
    return {};
}

std::expected< void, Error > DeviceExecutor::evaluate(
    std::span< const double > p, std::span< const Node > nodes, Out< dynamics::local_capacities[0] > out )
{
    return run< dynamics::local_capacities[0] >( p, nodes, out );
}

std::expected< void, Error > DeviceExecutor::evaluate(
    std::span< const double > p, std::span< const Node > nodes, Out< dynamics::local_capacities[1] > out )
{
    return run< dynamics::local_capacities[1] >( p, nodes, out );
}

std::expected< void, Error > DeviceExecutor::evaluate(
    std::span< const double > p, std::span< const Node > nodes, Out< dynamics::local_capacities[2] > out )
{
    return run< dynamics::local_capacities[2] >( p, nodes, out );
}

std::expected< void, Error > DeviceExecutor::evaluate(
    std::span< const double > p, std::span< const Node > nodes, Out< dynamics::local_capacities[3] > out )
{
    return run< dynamics::local_capacities[3] >( p, nodes, out );
}

} // namespace lunorbit::gpu
