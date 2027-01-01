// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// DeviceSamples (host side; the kernel is in samples.cu).
#include <chrono>
#include <expected>
#include <format>
#include <memory>
#include <span>
#include <utility>

#include "lunorbit/dynamics/dop853.hpp"
#include "lunorbit/dynamics/host/sample_batch.hpp"
#include "lunorbit/gpu/host/device.hpp"
#include "lunorbit/gpu/host/samples.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/eigen.hpp"

#include "kernels.hpp"

namespace lunorbit::gpu
{

void detail::SamplesWorkspaceDeleter::operator()( SamplesWorkspace* ws ) const noexcept
{
    release( ws );
}

std::expected< DeviceSamples, Error > DeviceSamples::create( std::shared_ptr< const DeviceModel > model )
{
    if ( !model )
    {
        return std::unexpected{ Error{ .component = "gpu", .message = "no device model" } };
    }
    detail::SamplesWorkspace* ws{ nullptr };
    if ( const auto s = detail::create( model->device(), ws ); !s.ok() )
    {
        return std::unexpected{ Error{ .component = "gpu", .message = s.message } };
    }
    return DeviceSamples{ std::move( model ),
                          std::unique_ptr< detail::SamplesWorkspace, detail::SamplesWorkspaceDeleter >{ ws } };
}

std::expected< void, Error > DeviceSamples::fly(
    const dynamics::SampleBatch& batch, const Mat3d& q, const dynamics::Dop853Settings& settings,
    std::span< dynamics::SampleOutcome > out )
{
    if ( out.size() != batch.flights.size() )
    {
        return std::unexpected{ Error{
            .component = "gpu",
            .message = std::format( "{} samples and room for {} ends", batch.flights.size(), out.size() ) } };
    }
    if ( const auto whole = dynamics::check_batch( batch ); !whole )
    {
        return whole;
    }
    const auto p = model_->model().parameters();
    const detail::SamplesIn in{ .p = p.data(),
                                .k = p.size(),
                                .q = q,
                                .law_epochs = batch.law_epochs.data(),
                                .law_values = batch.law_values.data(),
                                .law_nodes = batch.law_epochs.size(),
                                .law_fractions = batch.law_fractions.data(),
                                .fractions = batch.law_fractions.size(),
                                .mu = batch.mu,
                                .t0 = batch.t0,
                                .flights = batch.flights.data(),
                                .n = batch.flights.size(),
                                .switch_epochs = batch.switch_epochs.data(),
                                .switch_entries = batch.switch_entries.data(),
                                .entries = batch.switch_entries.size(),
                                .settings = settings };
    const auto start = std::chrono::steady_clock::now();
    float kernel_ms{ 0.0F };
    if ( const auto s = detail::fly_batch( *model_->data_, *ws_, in, out.data(), kernel_ms ); !s.ok() )
    {
        return std::unexpected{ Error{ .component = "gpu", .message = s.message } };
    }
    stats_.launches += batch.flights.empty() ? 0U : 1U;
    stats_.nodes += batch.flights.size();
    stats_.kernel_ms += static_cast< double >( kernel_ms );
    stats_.total_ms += std::chrono::duration< double, std::milli >( std::chrono::steady_clock::now() - start ).count();
    return {};
}

std::expected< SampleKernelResources, Error > DeviceSamples::resources() const
{
    detail::KernelResources r{};
    if ( const auto s = detail::samples_kernel_resources( model_->device(), r ); !s.ok() )
    {
        return std::unexpected{ Error{ .component = "gpu", .message = s.message } };
    }
    return SampleKernelResources{ .local_bytes = r.local_bytes,
                                  .registers = r.registers,
                                  .max_threads = r.max_threads };
}

} // namespace lunorbit::gpu
