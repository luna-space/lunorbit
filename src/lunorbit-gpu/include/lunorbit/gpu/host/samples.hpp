// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// A commanded law flown by many samples on a CUDA device (spec 0031 increment 3; the GPU track's G3 and G4), tier H: a
// dynamics::SampleFlights over a DeviceModel's copy of the model, a thread a sample. Built with LUNORBIT_ENABLE_CUDA.
//
//   const auto device = lunorbit::gpu::DeviceModel::upload( model ).value();
//   auto flights = lunorbit::gpu::DeviceSamples::create( device ).value();
//   const auto batch = lunorbit::problem::sample_batch( model, setup, nodes, duration, t0, samples ).value();
//   std::vector< lunorbit::dynamics::SampleOutcome > ends( samples.size() );
//   flights.fly( batch.batch, q, settings, ends ).value();
#include <cstddef>
#include <expected>
#include <memory>
#include <span>

#include "lunorbit/dynamics/dop853.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/sample_batch.hpp"
#include "lunorbit/gpu/host/device.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/eigen.hpp"

namespace lunorbit::gpu
{

namespace detail
{
struct SamplesWorkspace;
struct SamplesWorkspaceDeleter
{
    void operator()( SamplesWorkspace* ws ) const noexcept;
};
} // namespace detail

// The samples' kernel as compiled for the device (spec 0031 test 3, recorded): a thread's local memory (its stack)
// [bytes], its registers, the most threads a block.
struct SampleKernelResources
{
    std::size_t local_bytes{ 0 };
    int registers{ 0 };
    int max_threads{ 0 };
};

// A thread a sample, each dynamics::fly_sample in the model's nominal dynamics from the device's copy: the host's ends
// (HostSampleFlights) to the rounding of the device's elementary functions, which grows along a flight (spec 0031 test
// 3). A stream and a buffer of its own: one batch in flight at a time.
class DeviceSamples final : public dynamics::SampleFlights
{
public:
    [[nodiscard]] static std::expected< DeviceSamples, Error > create( std::shared_ptr< const DeviceModel > model );

    [[nodiscard]] const dynamics::Model& model() const noexcept override { return model_->model(); }

    [[nodiscard]] std::expected< void, Error > fly(
        const dynamics::SampleBatch& batch, const Mat3d& q, const dynamics::Dop853Settings& settings,
        std::span< dynamics::SampleOutcome > out ) override;

    [[nodiscard]] std::expected< SampleKernelResources, Error > resources() const;

    // Accumulated over the fly calls (launches, samples as nodes, the kernels' and the calls' milliseconds).
    [[nodiscard]] const BatchStats& stats() const noexcept { return stats_; }
    void reset_stats() noexcept { stats_ = {}; }

private:
    DeviceSamples(
        std::shared_ptr< const DeviceModel > model,
        std::unique_ptr< detail::SamplesWorkspace, detail::SamplesWorkspaceDeleter > ws )
        : model_{ std::move( model ) }
        , ws_{ std::move( ws ) }
    {
    }

    std::shared_ptr< const DeviceModel > model_;
    std::unique_ptr< detail::SamplesWorkspace, detail::SamplesWorkspaceDeleter > ws_;
    BatchStats stats_{};
};

} // namespace lunorbit::gpu
