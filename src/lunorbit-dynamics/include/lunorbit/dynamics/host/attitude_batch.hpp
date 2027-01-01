// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Option 2's attitude blocks evaluated in one call (spec 0029 increment 3, the GPU track's G5), tier H: the local
// partials of the design points' revolutions (attitude_revolution.hpp's intervals and nodes) on another executor than
// the joint problem's threads (lunorbit::gpu::DeviceAttitudeBlocks). With a batch, attitude_transfer hands it every
// block of every point at once (AttitudeTransferSetup::batch).
#include <array>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <span>

#include "lunorbit/dynamics/attitude_revolution.hpp"
#include "lunorbit/host/error.hpp"

namespace lunorbit::dynamics
{

// A design point's revolution and the Sun's direction there.
struct AttitudeBatchRevolution
{
    AttitudeRevolution revolution{};
    std::array< double, 3 > sun{};
};

// An interval of revolution `revolution`: its index, its 34 inputs, and its 14 defects' weights (the Hessian's).
struct AttitudeIntervalBlock
{
    std::uint32_t revolution{ 0 };
    std::uint32_t interval{ 0 };
    std::array< double, attitude_interval_inputs > u{};
    std::array< double, 14 > y{};
};

// A node: its index, its 17 inputs, and the weights of its two pointing rows and its objective (the Hessian's).
struct AttitudeNodeBlock
{
    std::uint32_t revolution{ 0 };
    std::uint32_t node{ 0 };
    std::array< double, attitude_node_inputs > u{};
    std::array< double, 3 > y{};
};

// The blocks' local partials by rows: an interval's defects 14 x 34; a node's pointing rows and objective 3 x 17. Their
// weighted sums' second partials: an interval's 34 x 34; a node's 17 x 17 with its gradient (17). Not thread-safe: one
// batch per solve.
class AttitudeBlockBatch
{
public:
    AttitudeBlockBatch() = default;
    virtual ~AttitudeBlockBatch() = default;

    [[nodiscard]] virtual std::expected< void, Error > jacobians(
        std::span< const AttitudeBatchRevolution > revolutions, std::span< const AttitudeIntervalBlock > intervals,
        std::span< const AttitudeNodeBlock > nodes, std::span< double > interval_partials,
        std::span< double > node_partials ) = 0;
    [[nodiscard]] virtual std::expected< void, Error > hessians(
        std::span< const AttitudeBatchRevolution > revolutions, std::span< const AttitudeIntervalBlock > intervals,
        std::span< const AttitudeNodeBlock > nodes, std::span< double > interval_hessians,
        std::span< double > node_gradients, std::span< double > node_hessians ) = 0;

protected:
    AttitudeBlockBatch( const AttitudeBlockBatch& ) = default;
    AttitudeBlockBatch& operator=( const AttitudeBlockBatch& ) = default;
    AttitudeBlockBatch( AttitudeBlockBatch&& ) = default;
    AttitudeBlockBatch& operator=( AttitudeBlockBatch&& ) = default;
};

} // namespace lunorbit::dynamics
