// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// CUDA test kernel: the tier-K Chebyshev template instantiated in device code.
#include <cuda_runtime.h>

#include "lunorbit/math/chebyshev.hpp"

#include "chebyshev_kernels.hpp"

namespace lunorbit::math::cuda_test
{
namespace
{

__global__ void chebyshev_kernel(
    const double* coeffs, std::size_t n_coeffs, const double* tau, double* value, double* derivative,
    std::size_t n_points )
{
    const std::size_t i{ blockIdx.x * static_cast< std::size_t >( blockDim.x ) + threadIdx.x };
    if ( i < n_points )
    {
        const auto vd = chebyshev_sum_and_derivative( coeffs, n_coeffs, tau[i] );
        value[i] = vd.value;
        derivative[i] = vd.derivative;
    }
}

std::string error_text( cudaError_t e )
{
    return cudaGetErrorString( e );
}

} // namespace

int device_count() noexcept
{
    int n{ 0 };
    return cudaGetDeviceCount( &n ) == cudaSuccess ? n : 0;
}

LaunchResult evaluate_on_device(
    const double* coeffs, std::size_t n_coeffs, const double* tau, double* value, double* derivative,
    std::size_t n_points )
{
    double* d_c{ nullptr };
    double* d_tau{ nullptr };
    double* d_val{ nullptr };
    double* d_der{ nullptr };
    const std::size_t bc{ n_coeffs * sizeof( double ) };
    const std::size_t bp{ n_points * sizeof( double ) };
    LaunchResult r{};
    cudaError_t e{ cudaSuccess };
    if ( ( e = cudaMalloc( &d_c, bc ) ) != cudaSuccess || ( e = cudaMalloc( &d_tau, bp ) ) != cudaSuccess ||
         ( e = cudaMalloc( &d_val, bp ) ) != cudaSuccess || ( e = cudaMalloc( &d_der, bp ) ) != cudaSuccess )
    {
        r.message = "cudaMalloc: " + error_text( e );
    }
    else if (
        ( e = cudaMemcpy( d_c, coeffs, bc, cudaMemcpyHostToDevice ) ) != cudaSuccess ||
        ( e = cudaMemcpy( d_tau, tau, bp, cudaMemcpyHostToDevice ) ) != cudaSuccess )
    {
        r.message = "cudaMemcpy H2D: " + error_text( e );
    }
    else
    {
        const unsigned block{ 128 };
        const auto grid{ static_cast< unsigned >( ( n_points + block - 1 ) / block ) };
        // SpacesInAngles would split the launch chevrons.
        // clang-format off
        chebyshev_kernel<<<grid, block>>>( d_c, n_coeffs, d_tau, d_val, d_der, n_points );
        // clang-format on
        if ( ( e = cudaGetLastError() ) != cudaSuccess || ( e = cudaDeviceSynchronize() ) != cudaSuccess )
        {
            r.message = "kernel: " + error_text( e );
        }
        else if (
            ( e = cudaMemcpy( value, d_val, bp, cudaMemcpyDeviceToHost ) ) != cudaSuccess ||
            ( e = cudaMemcpy( derivative, d_der, bp, cudaMemcpyDeviceToHost ) ) != cudaSuccess )
        {
            r.message = "cudaMemcpy D2H: " + error_text( e );
        }
        else
        {
            r.ok = true;
        }
    }
    cudaFree( d_c );
    cudaFree( d_tau );
    cudaFree( d_val );
    cudaFree( d_der );
    return r;
}

} // namespace lunorbit::math::cuda_test
