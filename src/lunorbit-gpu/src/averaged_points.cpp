// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// DeviceAveragedPoints (host side; the kernels are in averaged.cu).
#include <chrono>
#include <cstddef>
#include <expected>
#include <format>
#include <memory>
#include <span>
#include <utility>
#include <vector>

#include "lunorbit/dynamics/averaged.hpp"
#include "lunorbit/dynamics/host/averaged_batch.hpp"
#include "lunorbit/gpu/host/averaged.hpp"
#include "lunorbit/host/error.hpp"

#include "kernels.hpp"

namespace lunorbit::gpu
{

namespace
{

constexpr std::size_t inputs = dynamics::point_inputs;

Error gpu_error( std::string message )
{
    return Error{ .component = "gpu", .message = std::move( message ) };
}

// The batch's conditions: a block for each point; a switch's samples within what a block's threads keep (spec 0029
// increment 5: 16 a thread, 2048 in all).
std::expected< void, Error > check( const dynamics::AveragedModel& m, std::size_t points, std::size_t out )
{
    if ( m.samples > 2048 )
    {
        return std::unexpected{ gpu_error( std::format( "{} samples a revolution: at most 2048", m.samples ) ) };
    }
    if ( points != out )
    {
        return std::unexpected{ gpu_error( std::format( "{} points but room for {} blocks", points, out ) ) };
    }
    return {};
}

std::vector< double > packed( std::span< const dynamics::AveragedPoint > points )
{
    std::vector< double > out;
    out.reserve( points.size() * inputs );
    for ( const auto& p : points )
    {
        out.insert( out.end(), p.inputs.begin(), p.inputs.end() );
    }
    return out;
}

void count( BatchStats& stats, std::size_t points, float kernel_ms, std::chrono::steady_clock::time_point start )
{
    stats.launches += points > 0 ? 1U : 0U;
    stats.nodes += points;
    stats.kernel_ms += static_cast< double >( kernel_ms );
    stats.total_ms += std::chrono::duration< double, std::milli >( std::chrono::steady_clock::now() - start ).count();
}

} // namespace

void detail::PointsWorkspaceDeleter::operator()( PointsWorkspace* ws ) const noexcept
{
    release( ws );
}

std::expected< DeviceAveragedPoints, Error > DeviceAveragedPoints::create( int device )
{
    detail::PointsWorkspace* ws{ nullptr };
    if ( const auto s = detail::create( device, ws ); !s.ok() )
    {
        return std::unexpected{ gpu_error( s.message ) };
    }
    return DeviceAveragedPoints{ std::unique_ptr< detail::PointsWorkspace, detail::PointsWorkspaceDeleter >{ ws } };
}

std::expected< void, Error > DeviceAveragedPoints::partials(
    const dynamics::AveragedModel& m, double p0, double m0, bool clocked, bool free_fraction,
    std::span< const dynamics::AveragedPoint > points, std::span< dynamics::AveragedPointPartials > out )
{
    if ( auto c = check( m, points.size(), out.size() ); !c )
    {
        return c;
    }
    const auto start = std::chrono::steady_clock::now();
    const std::vector< double > in = packed( points );
    std::vector< double > blocks( points.size() * 6 * inputs );
    float kernel_ms{ 0.0F };
    if ( const auto s = detail::averaged_partials(
             *ws_, m, p0, m0, clocked, free_fraction, in.data(), points.size(), blocks.data(), kernel_ms );
         !s.ok() )
    {
        return std::unexpected{ gpu_error( s.message ) };
    }
    for ( std::size_t k = 0; k < points.size(); ++k )
    {
        const auto first = blocks.begin() + static_cast< std::ptrdiff_t >( k * 6 * inputs );
        std::copy( first, first + static_cast< std::ptrdiff_t >( 6 * inputs ), out[k].jacobian.begin() );
    }
    count( partials_, points.size(), kernel_ms, start );
    return {};
}

std::expected< void, Error > DeviceAveragedPoints::curvature(
    const dynamics::AveragedModel& m, double p0, double m0, bool clocked, bool free_fraction,
    std::span< const dynamics::AveragedPoint > points, std::span< dynamics::AveragedPointCurvature > out )
{
    if ( auto c = check( m, points.size(), out.size() ); !c )
    {
        return c;
    }
    const auto start = std::chrono::steady_clock::now();
    const std::vector< double > in = packed( points );
    std::vector< double > nu;
    nu.reserve( points.size() * 6 );
    for ( const auto& p : points )
    {
        nu.insert( nu.end(), p.nu.begin(), p.nu.end() );
    }
    std::vector< double > gradients( points.size() * inputs );
    std::vector< double > hessians( points.size() * inputs * inputs );
    float kernel_ms{ 0.0F };
    if ( const auto s = detail::averaged_curvature(
             *ws_, m, p0, m0, clocked, free_fraction, in.data(), nu.data(), points.size(), gradients.data(),
             hessians.data(), kernel_ms );
         !s.ok() )
    {
        return std::unexpected{ gpu_error( s.message ) };
    }
    for ( std::size_t k = 0; k < points.size(); ++k )
    {
        const auto g = gradients.begin() + static_cast< std::ptrdiff_t >( k * inputs );
        std::copy( g, g + static_cast< std::ptrdiff_t >( inputs ), out[k].gradient.begin() );
        const auto h = hessians.begin() + static_cast< std::ptrdiff_t >( k * inputs * inputs );
        std::copy( h, h + static_cast< std::ptrdiff_t >( inputs * inputs ), out[k].hessian.begin() );
    }
    count( curvature_, points.size(), kernel_ms, start );
    return {};
}

} // namespace lunorbit::gpu
