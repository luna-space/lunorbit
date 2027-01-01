// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The node-Jacobian batch of the Lobatto pass 2 on a CUDA device (spec 0009, "Streamed pass 2"; ADR-0018), tier H:
// the model's data copied to the device once (DeviceModel, shared and immutable) and an executor per propagation in
// flight (DeviceExecutor, a NodeJacobianBatch for TwoPassOptions::batch). Built with LUNORBIT_ENABLE_CUDA.
//
//   const auto device = lunorbit::gpu::DeviceModel::upload( model ).value();
//   auto executor = lunorbit::gpu::DeviceExecutor::create( device ).value();
//   const auto arc = propagate_two_pass( model, t0, x0, p, t1, { .batch = &executor } );
#include <cstddef>
#include <expected>
#include <memory>
#include <span>
#include <string>

#include "lunorbit/dynamics/host/jacobian_batch.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/model_boundary.hpp"
#include "lunorbit/host/error.hpp"

namespace lunorbit::gpu
{

namespace detail
{
struct DeviceData;
struct Workspace;
struct DeviceDataDeleter
{
    void operator()( DeviceData* data ) const noexcept;
};
struct WorkspaceDeleter
{
    void operator()( Workspace* ws ) const noexcept;
};
} // namespace detail

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
struct DeviceInfo
{
    int index{ 0 };
    std::string name{};
    int multiprocessors{ 0 };
    int compute_major{ 0 };
    int compute_minor{ 0 };
    std::size_t memory_bytes{ 0 };
};
// NOLINTEND(readability-redundant-member-init)

// Number of CUDA devices; 0 without a driver or a device.
[[nodiscard]] int device_count() noexcept;

[[nodiscard]] std::expected< DeviceInfo, Error > device_info( int device = 0 );

// The model's data on a device (ADR-0018 item 6: read-only and device-resident): the DAF images, SPK chain tables,
// point pairs, terms, gravity fields and the Earth-orientation table. The host model must outlive it.
class DeviceModel
{
public:
    [[nodiscard]] static std::expected< std::shared_ptr< const DeviceModel >, Error > upload(
        const dynamics::Model& model, int device = 0 );

    [[nodiscard]] const dynamics::Model& model() const noexcept { return *model_; }
    [[nodiscard]] int device() const noexcept;
    [[nodiscard]] std::size_t bytes() const noexcept; // device memory of the copy

private:
    friend class DeviceExecutor;
    friend class DeviceSamples;
    DeviceModel( const dynamics::Model& model, std::unique_ptr< detail::DeviceData, detail::DeviceDataDeleter > data )
        : model_{ &model }
        , data_{ std::move( data ) }
    {
    }

    const dynamics::Model* model_;
    std::unique_ptr< detail::DeviceData, detail::DeviceDataDeleter > data_;
};

// Accumulated over the evaluate calls since the executor was made or reset. On GPUs with weak FP64 these are
// recorded, not performance claims (ADR-0018 item 9).
struct BatchStats
{
    std::size_t launches{ 0 };
    std::size_t nodes{ 0 };
    double kernel_ms{ 0.0 }; // the kernels alone (CUDA events)
    double total_ms{ 0.0 };  // the evaluate calls: copies, launches and waiting included (host clock)
};

// The node-Jacobian batch on the device of a DeviceModel: one thread per node; a stream and buffers of its own
// (one executor per propagation in flight). The Jacobians are those of the host to the rounding of the device's
// elementary functions; bitwise for models that use none (spec 0009 test 11).
class DeviceExecutor final : public dynamics::NodeJacobianBatch
{
public:
    [[nodiscard]] static std::expected< DeviceExecutor, Error > create( std::shared_ptr< const DeviceModel > model );

    [[nodiscard]] const dynamics::Model& model() const noexcept override { return model_->model(); }

    [[nodiscard]] std::expected< void, Error > evaluate(
        std::span< const double > p, std::span< const Node > nodes, Out< dynamics::local_capacities[0] > out ) override;
    [[nodiscard]] std::expected< void, Error > evaluate(
        std::span< const double > p, std::span< const Node > nodes, Out< dynamics::local_capacities[1] > out ) override;
    [[nodiscard]] std::expected< void, Error > evaluate(
        std::span< const double > p, std::span< const Node > nodes, Out< dynamics::local_capacities[2] > out ) override;
    [[nodiscard]] std::expected< void, Error > evaluate(
        std::span< const double > p, std::span< const Node > nodes, Out< dynamics::local_capacities[3] > out ) override;

    [[nodiscard]] const BatchStats& stats() const noexcept { return stats_; }
    void reset_stats() noexcept { stats_ = {}; }

private:
    DeviceExecutor(
        std::shared_ptr< const DeviceModel > model, std::unique_ptr< detail::Workspace, detail::WorkspaceDeleter > ws )
        : model_{ std::move( model ) }
        , ws_{ std::move( ws ) }
    {
    }

    template< std::size_t C >
    std::expected< void, Error > run( std::span< const double > p, std::span< const Node > nodes, Out< C > out );

    std::shared_ptr< const DeviceModel > model_;
    std::unique_ptr< detail::Workspace, detail::WorkspaceDeleter > ws_;
    BatchStats stats_{};
};

} // namespace lunorbit::gpu
