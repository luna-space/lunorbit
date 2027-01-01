// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The collocation's points evaluated in one call (spec 0029 increments 2 and 5, the GPU track's G5), tier H: at many
// points, of continuous thrust or with coasts, the scaled averaged rates' first partials and the second partials of
// nu^T rates (spec 0028 (19), (22), (73)), on another executor than the collocation's threads
// (lunorbit::gpu::DeviceAveragedPoints). With a batch, collocated_transfer hands it every point's block at once
// (CollocationSetup::batch).
#include <array>
#include <cstddef>
#include <expected>
#include <span>

#include "lunorbit/dynamics/averaged.hpp"
#include "lunorbit/dynamics/averaged_samples.hpp"
#include "lunorbit/host/error.hpp"

namespace lunorbit::dynamics
{

// A point: its inputs (spec 0028 (73): the state scaled by p0 and m0, the costates, the fraction, the time
// [s since the bodies' epoch]) and the weights nu of its rates in the Lagrangian (for the curvature).
struct AveragedPoint
{
    std::array< double, point_inputs > inputs{};
    std::array< double, 6 > nu{};
};

// A point's first partials: d r / d inputs, 6 x 13 by rows (the fraction's column zero where it is not free; the
// time's where the rates are free of it).
struct AveragedPointPartials
{
    std::array< double, 6 * point_inputs > jacobian{};
};

// A point's curvature: the gradient of nu^T r over the inputs and its second partials, 13 x 13 by rows.
struct AveragedPointCurvature
{
    std::array< double, point_inputs > gradient{};
    std::array< double, point_inputs * point_inputs > hessian{};
};

// The scaled rates' blocks at many points of one model; `clocked`: the rates depend on the time (the model's bodies or
// eclipses), its column seeded; `free_fraction`: each point's fraction (its input 11) is free, its column seeded, the
// rates switched (spec 0028 (31) to (34)) as they are where the model's fraction is below one (spec 0029 increment 5).
// Not thread-safe: one batch per solve.
class AveragedPointBatch
{
public:
    AveragedPointBatch() = default;
    virtual ~AveragedPointBatch() = default;

    [[nodiscard]] virtual std::expected< void, Error > partials(
        const AveragedModel& m, double p0, double m0, bool clocked, bool free_fraction,
        std::span< const AveragedPoint > points, std::span< AveragedPointPartials > out ) = 0;
    [[nodiscard]] virtual std::expected< void, Error > curvature(
        const AveragedModel& m, double p0, double m0, bool clocked, bool free_fraction,
        std::span< const AveragedPoint > points, std::span< AveragedPointCurvature > out ) = 0;

protected:
    AveragedPointBatch( const AveragedPointBatch& ) = default;
    AveragedPointBatch& operator=( const AveragedPointBatch& ) = default;
    AveragedPointBatch( AveragedPointBatch&& ) = default;
    AveragedPointBatch& operator=( AveragedPointBatch&& ) = default;
};

} // namespace lunorbit::dynamics
