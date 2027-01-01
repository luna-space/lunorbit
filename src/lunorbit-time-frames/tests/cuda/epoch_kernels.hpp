// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Host launcher for the CUDA epoch test kernel. Plain C++ interface so the test itself never goes
// through nvcc.
#include <cstddef>
#include <string>

#include "epoch_cases.hpp"

namespace lunorbit::time_frames::cuda_test
{

struct LaunchResult
{
    bool ok{ false };
    std::string message;
};

// Number of CUDA devices; 0 if no driver or device.
int device_count() noexcept;

// results[i] = compute( cases[i] ) on the device.
LaunchResult compute_on_device( const EpochCase* cases, EpochResult* results, std::size_t n );

} // namespace lunorbit::time_frames::cuda_test
