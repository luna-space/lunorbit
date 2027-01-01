// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// CUDA test kernel: Dual< double, 3 > and the Real functions instantiated in device code.
#include <array>
#include <string>

#include <cuda_runtime.h>

#include "lunorbit/math/boundary.hpp"
#include "lunorbit/math/dual.hpp"

#include "../test_functions.hpp"
#include "../two_body_dual.hpp"
#include "dual_kernels.hpp"

namespace lunorbit::math::cuda_test
{
namespace
{

__global__ void two_body_kernel(
    const double* positions, double mu, double* accel, double* jacobian, std::size_t n_points )
{
    const std::size_t i{ blockIdx.x * static_cast< std::size_t >( blockDim.x ) + threadIdx.x };
    if ( i < n_points )
    {
        test::two_body_jacobian( positions + 3 * i, mu, accel + 3 * i, jacobian + 9 * i );
    }
}

using Bd = Dual< double, Bounded< 16 > >;

__global__ void boundary_kernel(
    const double* in_values, const double* in_derivatives, std::size_t n, double* out_values, double* out_derivatives,
    std::size_t n_points )
{
    const std::size_t i{ blockIdx.x * static_cast< std::size_t >( blockDim.x ) + threadIdx.x };
    if ( i < n_points )
    {
        std::array< Bd, 7 > u{};
        for ( std::size_t k{ 0 }; k < 7; ++k )
        {
            u[k] = Bd::variable( in_values[7 * i + k], 0, n );
            for ( std::size_t c{ 0 }; c < n; ++c )
            {
                u[k].d[c] = in_derivatives[7 * n * i + n * k + c];
            }
        }
        const auto y = through_boundary( test::TwoBodyJ2Rhs{}, u );
        for ( std::size_t j{ 0 }; j < 6; ++j )
        {
            out_values[6 * i + j] = y[j].v;
            for ( std::size_t c{ 0 }; c < n; ++c )
            {
                out_derivatives[6 * n * i + n * j + c] = y[j].d[c];
            }
        }
    }
}

} // namespace

LaunchResult two_body_jacobian_on_device(
    const double* positions, double mu, double* accel, double* jacobian, std::size_t n_points )
{
    double* d_pos{ nullptr };
    double* d_acc{ nullptr };
    double* d_jac{ nullptr };
    const std::size_t b3{ 3 * n_points * sizeof( double ) };
    const std::size_t b9{ 9 * n_points * sizeof( double ) };
    LaunchResult r{};
    cudaError_t e{ cudaSuccess };
    if ( ( e = cudaMalloc( &d_pos, b3 ) ) != cudaSuccess || ( e = cudaMalloc( &d_acc, b3 ) ) != cudaSuccess ||
         ( e = cudaMalloc( &d_jac, b9 ) ) != cudaSuccess )
    {
        r.message = std::string{ "cudaMalloc: " } + cudaGetErrorString( e );
    }
    else if ( ( e = cudaMemcpy( d_pos, positions, b3, cudaMemcpyHostToDevice ) ) != cudaSuccess )
    {
        r.message = std::string{ "cudaMemcpy H2D: " } + cudaGetErrorString( e );
    }
    else
    {
        const unsigned block{ 128 };
        const auto grid{ static_cast< unsigned >( ( n_points + block - 1 ) / block ) };
        // SpacesInAngles would split the launch chevrons.
        // clang-format off
        two_body_kernel<<<grid, block>>>( d_pos, mu, d_acc, d_jac, n_points );
        // clang-format on
        if ( ( e = cudaGetLastError() ) != cudaSuccess || ( e = cudaDeviceSynchronize() ) != cudaSuccess )
        {
            r.message = std::string{ "kernel: " } + cudaGetErrorString( e );
        }
        else if (
            ( e = cudaMemcpy( accel, d_acc, b3, cudaMemcpyDeviceToHost ) ) != cudaSuccess ||
            ( e = cudaMemcpy( jacobian, d_jac, b9, cudaMemcpyDeviceToHost ) ) != cudaSuccess )
        {
            r.message = std::string{ "cudaMemcpy D2H: " } + cudaGetErrorString( e );
        }
        else
        {
            r.ok = true;
        }
    }
    cudaFree( d_pos );
    cudaFree( d_acc );
    cudaFree( d_jac );
    return r;
}

LaunchResult boundary_rhs_on_device(
    const double* in_values, const double* in_derivatives, std::size_t n, double* out_values, double* out_derivatives,
    std::size_t n_points )
{
    const std::array< std::size_t, 4 > sizes{ 7 * n_points, 7 * n * n_points, 6 * n_points, 6 * n * n_points };
    std::array< double*, 4 > dev{};
    LaunchResult r{};
    cudaError_t e{ cudaSuccess };
    for ( std::size_t k{ 0 }; k < 4 && e == cudaSuccess; ++k )
    {
        e = cudaMalloc( &dev[k], sizes[k] * sizeof( double ) );
    }
    if ( e == cudaSuccess )
    {
        e = cudaMemcpy( dev[0], in_values, sizes[0] * sizeof( double ), cudaMemcpyHostToDevice );
    }
    if ( e == cudaSuccess )
    {
        e = cudaMemcpy( dev[1], in_derivatives, sizes[1] * sizeof( double ), cudaMemcpyHostToDevice );
    }
    if ( e == cudaSuccess )
    {
        const unsigned block{ 64 };
        const auto grid{ static_cast< unsigned >( ( n_points + block - 1 ) / block ) };
        // SpacesInAngles would split the launch chevrons.
        // clang-format off
        boundary_kernel<<<grid, block>>>( dev[0], dev[1], n, dev[2], dev[3], n_points );
        // clang-format on
        e = cudaGetLastError();
        if ( e == cudaSuccess )
        {
            e = cudaDeviceSynchronize();
        }
    }
    if ( e == cudaSuccess )
    {
        e = cudaMemcpy( out_values, dev[2], sizes[2] * sizeof( double ), cudaMemcpyDeviceToHost );
    }
    if ( e == cudaSuccess )
    {
        e = cudaMemcpy( out_derivatives, dev[3], sizes[3] * sizeof( double ), cudaMemcpyDeviceToHost );
    }
    r.ok = e == cudaSuccess;
    if ( !r.ok )
    {
        r.message = std::string{ "boundary kernel: " } + cudaGetErrorString( e );
    }
    for ( double* ptr : dev )
    {
        cudaFree( ptr );
    }
    return r;
}

} // namespace lunorbit::math::cuda_test
