// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Host launcher for the CUDA Chebyshev test kernel. Plain C++ interface so
// the test itself never goes through nvcc.
#include <cstddef>
#include <string>

namespace lunorbit::math::cuda_test
{

struct LaunchResult
{
    bool ok{ false };
    std::string message;
};

// Number of CUDA devices; 0 if no driver or device.
int device_count() noexcept;

// Evaluates chebyshev_sum_and_derivative on the device for each tau[i] with
// the same coefficients; writes value[i] and derivative[i].
LaunchResult evaluate_on_device(
    const double* coeffs, std::size_t n_coeffs, const double* tau, double* value, double* derivative,
    std::size_t n_points );

} // namespace lunorbit::math::cuda_test
