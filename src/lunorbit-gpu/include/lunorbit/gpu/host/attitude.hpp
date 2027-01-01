// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Option 2's attitude blocks on a CUDA device (spec 0029 increment 3, the GPU track's G5), tier H: an
// AttitudeBlockBatch for AttitudeTransferSetup::batch. Built with LUNORBIT_ENABLE_CUDA.
#include <expected>
#include <memory>
#include <span>

#include "lunorbit/dynamics/host/attitude_batch.hpp"
#include "lunorbit/gpu/host/device.hpp"
#include "lunorbit/host/error.hpp"

namespace lunorbit::gpu
{

namespace detail
{
struct BlocksWorkspace;
struct BlocksWorkspaceDeleter
{
    void operator()( BlocksWorkspace* ws ) const noexcept;
};
} // namespace detail

// One thread per interval or node (the partials); one per interval or node and input (the second partials: the
// Hessian's row there). The blocks are the host's to the rounding of the device's elementary functions. A stream and
// a buffer of its own: one batch per solve in flight.
class DeviceAttitudeBlocks final : public dynamics::AttitudeBlockBatch
{
public:
    [[nodiscard]] static std::expected< DeviceAttitudeBlocks, Error > create( int device = 0 );

    [[nodiscard]] std::expected< void, Error > jacobians(
        std::span< const dynamics::AttitudeBatchRevolution > revolutions,
        std::span< const dynamics::AttitudeIntervalBlock > intervals,
        std::span< const dynamics::AttitudeNodeBlock > nodes, std::span< double > interval_partials,
        std::span< double > node_partials ) override;
    [[nodiscard]] std::expected< void, Error > hessians(
        std::span< const dynamics::AttitudeBatchRevolution > revolutions,
        std::span< const dynamics::AttitudeIntervalBlock > intervals,
        std::span< const dynamics::AttitudeNodeBlock > nodes, std::span< double > interval_hessians,
        std::span< double > node_gradients, std::span< double > node_hessians ) override;

    [[nodiscard]] const BatchStats& jacobian_stats() const noexcept { return jacobians_; }
    [[nodiscard]] const BatchStats& hessian_stats() const noexcept { return hessians_; }
    void reset_stats() noexcept
    {
        jacobians_ = {};
        hessians_ = {};
    }

private:
    explicit DeviceAttitudeBlocks( std::unique_ptr< detail::BlocksWorkspace, detail::BlocksWorkspaceDeleter > ws )
        : ws_{ std::move( ws ) }
    {
    }

    std::unique_ptr< detail::BlocksWorkspace, detail::BlocksWorkspaceDeleter > ws_;
    BatchStats jacobians_{};
    BatchStats hessians_{};
};

} // namespace lunorbit::gpu
