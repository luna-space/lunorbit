// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// CUDA test kernel: Duration, Epoch, calendar and UTC instantiated in device code (spec 0006, test 9).
#include <string>

#include <cuda_runtime.h>

#include "epoch_cases.hpp"
#include "epoch_kernels.hpp"

namespace lunorbit::time_frames::cuda_test
{
namespace
{

__global__ void epoch_kernel( const EpochCase* cases, EpochResult* results, std::size_t n )
{
    const std::size_t i{ blockIdx.x * static_cast< std::size_t >( blockDim.x ) + threadIdx.x };
    if ( i < n )
    {
        results[i] = compute( cases[i] );
    }
}

} // namespace

int device_count() noexcept
{
    int n{ 0 };
    return cudaGetDeviceCount( &n ) == cudaSuccess ? n : 0;
}

LaunchResult compute_on_device( const EpochCase* cases, EpochResult* results, std::size_t n )
{
    EpochCase* d_cases{ nullptr };
    EpochResult* d_results{ nullptr };
    LaunchResult r{};
    cudaError_t e{ cudaMalloc( &d_cases, n * sizeof( EpochCase ) ) };
    if ( e == cudaSuccess )
    {
        e = cudaMalloc( &d_results, n * sizeof( EpochResult ) );
    }
    if ( e == cudaSuccess )
    {
        e = cudaMemcpy( d_cases, cases, n * sizeof( EpochCase ), cudaMemcpyHostToDevice );
    }
    if ( e == cudaSuccess )
    {
        const unsigned block{ 128 };
        const auto grid{ static_cast< unsigned >( ( n + block - 1 ) / block ) };
        // SpacesInAngles would split the launch chevrons.
        // clang-format off
        epoch_kernel<<<grid, block>>>( d_cases, d_results, n );
        // clang-format on
        e = cudaGetLastError();
        if ( e == cudaSuccess )
        {
            e = cudaDeviceSynchronize();
        }
    }
    if ( e == cudaSuccess )
    {
        e = cudaMemcpy( results, d_results, n * sizeof( EpochResult ), cudaMemcpyDeviceToHost );
    }
    if ( e == cudaSuccess )
    {
        r.ok = true;
    }
    else
    {
        r.message = cudaGetErrorString( e );
    }
    cudaFree( d_cases );
    cudaFree( d_results );
    return r;
}

} // namespace lunorbit::time_frames::cuda_test
