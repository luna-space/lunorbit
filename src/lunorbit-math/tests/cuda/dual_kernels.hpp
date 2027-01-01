// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Host launcher for the CUDA Dual test kernel. Plain C++ interface so the test itself never goes
// through nvcc.
#include <cstddef>

#include "chebyshev_kernels.hpp" // LaunchResult

namespace lunorbit::math::cuda_test
{

// For each point i, r = positions[3i .. 3i+2]: two-body acceleration a = -mu r / |r|^3 evaluated
// with Dual< double, 3 > seeded on r. Writes the 3 values to accel[3i ..] and the 3x3 Jacobian
// da/dr (row-major) to jacobian[9i ..].
LaunchResult two_body_jacobian_on_device(
    const double* positions, double mu, double* accel, double* jacobian, std::size_t n_points );

// Spec 0004 eq. (7) on the device: for each point i, inputs u = in_values[7i .. 7i+6] with derivative
// columns in_derivatives[7 n i + n k + c] (k input, c column, n columns <= 16), evaluates the two-body + J2
// RHS through lunorbit::math::through_boundary with Dual< double, Bounded< 16 > > and writes out_values[6i ..]
// and out_derivatives[6 n i + n j + c].
LaunchResult boundary_rhs_on_device(
    const double* in_values, const double* in_derivatives, std::size_t n, double* out_values, double* out_derivatives,
    std::size_t n_points );

} // namespace lunorbit::math::cuda_test
