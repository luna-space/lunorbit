// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The collocation's points of continuous thrust on a CUDA device (spec 0029 increment 2, the GPU track's G5), tier H:
// an AveragedPointBatch for CollocationSetup::batch. Built with LUNORBIT_ENABLE_CUDA.
//
//   auto batch = lunorbit::gpu::DeviceAveragedPoints::create().value();
//   setup.batch = &batch;
//   const auto r = lunorbit::problem::collocated_transfer( setup );
#include <expected>
#include <memory>
#include <span>

#include "lunorbit/dynamics/averaged.hpp"
#include "lunorbit/dynamics/host/averaged_batch.hpp"
#include "lunorbit/gpu/host/device.hpp"
#include "lunorbit/host/error.hpp"

namespace lunorbit::gpu
{

namespace detail
{
struct PointsWorkspace;
struct PointsWorkspaceDeleter
{
    void operator()( PointsWorkspace* ws ) const noexcept;
};
} // namespace detail

// One block per point, its threads over the average's samples (the partials); one block per point and input (the
// curvature: its Hessian's row there). The blocks are the host's to the rounding of the device's elementary functions
// and of the sums' order. A stream and a buffer of its own: one batch per solve in flight.
class DeviceAveragedPoints final : public dynamics::AveragedPointBatch
{
public:
    [[nodiscard]] static std::expected< DeviceAveragedPoints, Error > create( int device = 0 );

    [[nodiscard]] std::expected< void, Error > partials(
        const dynamics::AveragedModel& m, double p0, double m0, bool clocked, bool free_fraction,
        std::span< const dynamics::AveragedPoint > points, std::span< dynamics::AveragedPointPartials > out ) override;
    [[nodiscard]] std::expected< void, Error > curvature(
        const dynamics::AveragedModel& m, double p0, double m0, bool clocked, bool free_fraction,
        std::span< const dynamics::AveragedPoint > points, std::span< dynamics::AveragedPointCurvature > out ) override;

    // The partials' and the curvature's calls apart (launches, points, the kernels' and the calls' milliseconds).
    [[nodiscard]] const BatchStats& partials_stats() const noexcept { return partials_; }
    [[nodiscard]] const BatchStats& curvature_stats() const noexcept { return curvature_; }
    void reset_stats() noexcept
    {
        partials_ = {};
        curvature_ = {};
    }

private:
    explicit DeviceAveragedPoints( std::unique_ptr< detail::PointsWorkspace, detail::PointsWorkspaceDeleter > ws )
        : ws_{ std::move( ws ) }
    {
    }

    std::unique_ptr< detail::PointsWorkspace, detail::PointsWorkspaceDeleter > ws_;
    BatchStats partials_{};
    BatchStats curvature_{};
};

} // namespace lunorbit::gpu
