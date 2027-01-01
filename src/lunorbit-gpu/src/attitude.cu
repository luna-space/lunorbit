// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Option 2's attitude blocks on the device (spec 0029 increment 3, the GPU track's G5): one thread per interval or node
// for the partials (duals of its 34 or 17 inputs), one per interval or node and input for the weighted sum's second
// partials (those duals nested in a dual of one column along the input: the Hessian's row there), on
// attitude_revolution.hpp's tier-K blocks.
#include <cstddef>
#include <cstdint>
#include <tuple>

#include <cuda_runtime.h>

#include "lunorbit/dynamics/attitude_revolution.hpp"
#include "lunorbit/math/dual.hpp"

#include "kernels.hpp"

namespace lunorbit::gpu::detail
{

struct BlocksWorkspace
{
    int device{ 0 };
    cudaStream_t stream{ nullptr };
    cudaEvent_t begin{ nullptr };
    cudaEvent_t end{ nullptr };
    void* buffer{ nullptr };
    std::size_t capacity{ 0 };
};

namespace
{

constexpr unsigned threads = 64;
constexpr std::size_t ni = dynamics::attitude_interval_inputs;
constexpr std::size_t nn = dynamics::attitude_node_inputs;
using D34 = math::Dual< double, math::Static< ni > >;
using D17 = math::Dual< double, math::Static< nn > >;

Status failed( cudaError_t e, const char* what )
{
    return Status{ .message = std::string{ what } + ": " + cudaGetErrorString( e ) };
}

__global__ void interval_jacobian_kernel(
    const dynamics::AttitudeRevolution* revolutions, const std::uint32_t* of, const std::uint32_t* index,
    const double* u, std::size_t n, double* out )
{
    const std::size_t i{ blockIdx.x * static_cast< std::size_t >( blockDim.x ) + threadIdx.x };
    if ( i >= n )
    {
        return;
    }
    std::array< D34, ni > x;
    for ( std::size_t c{ 0 }; c < ni; ++c )
    {
        x[c] = D34::variable( u[ni * i + c], c );
    }
    const auto r = dynamics::attitude_interval( revolutions[of[i]], index[i], x );
    for ( std::size_t q{ 0 }; q < 14; ++q )
    {
        for ( std::size_t c{ 0 }; c < ni; ++c )
        {
            out[( 14 * i + q ) * ni + c] = r[q].d[c];
        }
    }
}

__global__ void node_jacobian_kernel(
    const dynamics::AttitudeRevolution* revolutions, const double* suns, const std::uint32_t* of,
    const std::uint32_t* index, const double* u, std::size_t n, double* out )
{
    const std::size_t i{ blockIdx.x * static_cast< std::size_t >( blockDim.x ) + threadIdx.x };
    if ( i >= n )
    {
        return;
    }
    std::array< D17, nn > x;
    for ( std::size_t c{ 0 }; c < nn; ++c )
    {
        x[c] = D17::variable( u[nn * i + c], c );
    }
    const auto r = dynamics::attitude_node( revolutions[of[i]], index[i], suns + 3 * of[i], x );
    for ( std::size_t c{ 0 }; c < nn; ++c )
    {
        out[( 3 * i ) * nn + c] = r.pointing[0].d[c];
        out[( 3 * i + 1 ) * nn + c] = r.pointing[1].d[c];
        out[( 3 * i + 2 ) * nn + c] = r.objective.d[c];
    }
}

// Thread t: interval t / 34's Hessian row t % 34 of y^T defects.
__global__ void interval_hessian_kernel(
    const dynamics::AttitudeRevolution* revolutions, const std::uint32_t* of, const std::uint32_t* index,
    const double* u, const double* y, std::size_t n, double* out )
{
    using DD = math::Dual< D34, math::Static< 1 > >;
    const std::size_t t{ blockIdx.x * static_cast< std::size_t >( blockDim.x ) + threadIdx.x };
    const std::size_t i{ t / ni };
    const std::size_t a{ t % ni };
    if ( i >= n )
    {
        return;
    }
    std::array< DD, ni > x;
    for ( std::size_t c{ 0 }; c < ni; ++c )
    {
        const D34 v{ D34::variable( u[ni * i + c], c ) };
        x[c] = c == a ? DD::variable( v, 0 ) : DD{ v };
    }
    const auto r = dynamics::attitude_interval( revolutions[of[i]], index[i], x );
    DD phi{ y[14 * i] * r[0] };
    for ( std::size_t q{ 1 }; q < 14; ++q )
    {
        phi = phi + y[14 * i + q] * r[q];
    }
    for ( std::size_t b{ 0 }; b < ni; ++b )
    {
        out[( ni * i + a ) * ni + b] = phi.d[0].d[b];
    }
}

// Thread t: node t / 17's gradient entry t % 17 and Hessian row t % 17 of y0 pointing0 + y1 pointing1 + y2 objective.
__global__ void node_hessian_kernel(
    const dynamics::AttitudeRevolution* revolutions, const double* suns, const std::uint32_t* of,
    const std::uint32_t* index, const double* u, const double* y, std::size_t n, double* gradients, double* out )
{
    using DD = math::Dual< D17, math::Static< 1 > >;
    const std::size_t t{ blockIdx.x * static_cast< std::size_t >( blockDim.x ) + threadIdx.x };
    const std::size_t i{ t / nn };
    const std::size_t a{ t % nn };
    if ( i >= n )
    {
        return;
    }
    std::array< DD, nn > x;
    for ( std::size_t c{ 0 }; c < nn; ++c )
    {
        const D17 v{ D17::variable( u[nn * i + c], c ) };
        x[c] = c == a ? DD::variable( v, 0 ) : DD{ v };
    }
    const auto r = dynamics::attitude_node( revolutions[of[i]], index[i], suns + 3 * of[i], x );
    const DD phi = y[3 * i] * r.pointing[0] + y[3 * i + 1] * r.pointing[1] + y[3 * i + 2] * r.objective;
    gradients[nn * i + a] = phi.d[0].v;
    for ( std::size_t b{ 0 }; b < nn; ++b )
    {
        out[( nn * i + a ) * nn + b] = phi.d[0].d[b];
    }
}

constexpr std::size_t aligned( std::size_t bytes )
{
    return ( bytes + 255U ) / 256U * 256U;
}

// The device's copy of the blocks, laid out in one buffer, and the outputs' places after it.
struct Layout
{
    std::size_t total{ 0 };

    template< class T >
    std::size_t take( std::size_t count )
    {
        const std::size_t at{ total };
        total += aligned( count * sizeof( T ) );
        return at;
    }
};

struct Placed
{
    dynamics::AttitudeRevolution* revolutions{ nullptr };
    double* suns{ nullptr };
    std::uint32_t* interval_revolution{ nullptr };
    std::uint32_t* interval_index{ nullptr };
    double* interval_u{ nullptr };
    double* interval_y{ nullptr };
    std::uint32_t* node_revolution{ nullptr };
    std::uint32_t* node_index{ nullptr };
    double* node_u{ nullptr };
    double* node_y{ nullptr };
    double* out_a{ nullptr };
    double* out_b{ nullptr };
    double* out_c{ nullptr };
};

// Copies the blocks to the device (the weights where `weighted`) and makes room for outputs of a, b, c doubles.
Status place(
    BlocksWorkspace& ws, const AttitudeBlocksIn& in, bool weighted, std::size_t a, std::size_t b, std::size_t c,
    Placed& out )
{
    Layout l;
    const std::size_t at_rev = l.take< dynamics::AttitudeRevolution >( in.count );
    const std::size_t at_sun = l.take< double >( 3 * in.count );
    const std::size_t at_ir = l.take< std::uint32_t >( in.intervals );
    const std::size_t at_ii = l.take< std::uint32_t >( in.intervals );
    const std::size_t at_iu = l.take< double >( ni * in.intervals );
    const std::size_t at_iy = l.take< double >( weighted ? 14 * in.intervals : 0 );
    const std::size_t at_nr = l.take< std::uint32_t >( in.nodes );
    const std::size_t at_ni = l.take< std::uint32_t >( in.nodes );
    const std::size_t at_nu = l.take< double >( nn * in.nodes );
    const std::size_t at_ny = l.take< double >( weighted ? 3 * in.nodes : 0 );
    const std::size_t at_a = l.take< double >( a );
    const std::size_t at_b = l.take< double >( b );
    const std::size_t at_c = l.take< double >( c );
    if ( l.total > ws.capacity )
    {
        cudaFree( ws.buffer );
        ws.buffer = nullptr;
        ws.capacity = 0;
        if ( const cudaError_t e = cudaMalloc( &ws.buffer, l.total ); e != cudaSuccess )
        {
            return failed( e, "cudaMalloc" );
        }
        ws.capacity = l.total;
    }
    auto* base = static_cast< unsigned char* >( ws.buffer );
    out = Placed{ .revolutions = reinterpret_cast< dynamics::AttitudeRevolution* >( base + at_rev ),
                  .suns = reinterpret_cast< double* >( base + at_sun ),
                  .interval_revolution = reinterpret_cast< std::uint32_t* >( base + at_ir ),
                  .interval_index = reinterpret_cast< std::uint32_t* >( base + at_ii ),
                  .interval_u = reinterpret_cast< double* >( base + at_iu ),
                  .interval_y = reinterpret_cast< double* >( base + at_iy ),
                  .node_revolution = reinterpret_cast< std::uint32_t* >( base + at_nr ),
                  .node_index = reinterpret_cast< std::uint32_t* >( base + at_ni ),
                  .node_u = reinterpret_cast< double* >( base + at_nu ),
                  .node_y = reinterpret_cast< double* >( base + at_ny ),
                  .out_a = reinterpret_cast< double* >( base + at_a ),
                  .out_b = reinterpret_cast< double* >( base + at_b ),
                  .out_c = reinterpret_cast< double* >( base + at_c ) };
    cudaError_t e{ cudaSuccess };
    const auto copy = [&]( void* to, const void* from, std::size_t bytes )
    {
        if ( e == cudaSuccess && bytes > 0 )
        {
            e = cudaMemcpyAsync( to, from, bytes, cudaMemcpyHostToDevice, ws.stream );
        }
    };
    copy( out.revolutions, in.revolutions, in.count * sizeof( dynamics::AttitudeRevolution ) );
    copy( out.suns, in.suns, 3 * in.count * sizeof( double ) );
    copy( out.interval_revolution, in.interval_revolution, in.intervals * sizeof( std::uint32_t ) );
    copy( out.interval_index, in.interval_index, in.intervals * sizeof( std::uint32_t ) );
    copy( out.interval_u, in.interval_u, ni * in.intervals * sizeof( double ) );
    copy( out.node_revolution, in.node_revolution, in.nodes * sizeof( std::uint32_t ) );
    copy( out.node_index, in.node_index, in.nodes * sizeof( std::uint32_t ) );
    copy( out.node_u, in.node_u, nn * in.nodes * sizeof( double ) );
    if ( weighted )
    {
        copy( out.interval_y, in.interval_y, 14 * in.intervals * sizeof( double ) );
        copy( out.node_y, in.node_y, 3 * in.nodes * sizeof( double ) );
    }
    return e == cudaSuccess ? Status{} : failed( e, "copying the blocks" );
}

unsigned grid( std::size_t n )
{
    return static_cast< unsigned >( ( n + threads - 1 ) / threads );
}

// Copies the outputs back and waits.
Status fetch( BlocksWorkspace& ws, double* to, const double* from, std::size_t count, cudaError_t& e )
{
    if ( e == cudaSuccess && count > 0 )
    {
        e = cudaMemcpyAsync( to, from, count * sizeof( double ), cudaMemcpyDeviceToHost, ws.stream );
    }
    return e == cudaSuccess ? Status{} : failed( e, "copying the blocks' partials" );
}

} // namespace

Status create( int device, BlocksWorkspace*& out )
{
    auto* ws = new BlocksWorkspace{ .device = device };
    cudaError_t e = cudaSetDevice( device );
    if ( e == cudaSuccess )
    {
        e = cudaStreamCreateWithFlags( &ws->stream, cudaStreamNonBlocking );
    }
    if ( e == cudaSuccess )
    {
        e = cudaEventCreate( &ws->begin );
    }
    if ( e == cudaSuccess )
    {
        e = cudaEventCreate( &ws->end );
    }
    if ( e != cudaSuccess )
    {
        release( ws );
        return failed( e, "creating the blocks' workspace" );
    }
    out = ws;
    return {};
}

void release( BlocksWorkspace* ws ) noexcept
{
    if ( ws == nullptr )
    {
        return;
    }
    cudaSetDevice( ws->device );
    cudaFree( ws->buffer );
    if ( ws->begin != nullptr )
    {
        cudaEventDestroy( ws->begin );
    }
    if ( ws->end != nullptr )
    {
        cudaEventDestroy( ws->end );
    }
    if ( ws->stream != nullptr )
    {
        cudaStreamDestroy( ws->stream );
    }
    delete ws;
}

Status attitude_jacobians(
    BlocksWorkspace& ws, const AttitudeBlocksIn& in, double* interval_out, double* node_out, float& kernel_ms )
{
    if ( const cudaError_t e = cudaSetDevice( ws.device ); e != cudaSuccess )
    {
        return failed( e, "cudaSetDevice" );
    }
    const std::size_t a{ 14 * ni * in.intervals };
    const std::size_t b{ 3 * nn * in.nodes };
    Placed d;
    if ( const auto s = place( ws, in, false, a, b, 0, d ); !s.ok() )
    {
        return s;
    }
    cudaEventRecord( ws.begin, ws.stream );
    // clang-format off
    if ( in.intervals > 0 )
    {
        interval_jacobian_kernel<<<grid( in.intervals ), threads, 0, ws.stream>>>( d.revolutions, d.interval_revolution, d.interval_index, d.interval_u, in.intervals, d.out_a );
    }
    if ( in.nodes > 0 )
    {
        node_jacobian_kernel<<<grid( in.nodes ), threads, 0, ws.stream>>>( d.revolutions, d.suns, d.node_revolution, d.node_index, d.node_u, in.nodes, d.out_b );
    }
    // clang-format on
    cudaEventRecord( ws.end, ws.stream );
    cudaError_t e = cudaGetLastError();
    if ( e != cudaSuccess )
    {
        return failed( e, "launching the blocks' partials" );
    }
    if ( const auto s = fetch( ws, interval_out, d.out_a, a, e ); !s.ok() )
    {
        return s;
    }
    if ( const auto s = fetch( ws, node_out, d.out_b, b, e ); !s.ok() )
    {
        return s;
    }
    if ( e = cudaStreamSynchronize( ws.stream ); e != cudaSuccess )
    {
        return failed( e, "the blocks' partials" );
    }
    cudaEventElapsedTime( &kernel_ms, ws.begin, ws.end );
    return {};
}

Status attitude_hessians(
    BlocksWorkspace& ws, const AttitudeBlocksIn& in, double* interval_out, double* node_gradients, double* node_out,
    float& kernel_ms )
{
    if ( const cudaError_t e = cudaSetDevice( ws.device ); e != cudaSuccess )
    {
        return failed( e, "cudaSetDevice" );
    }
    const std::size_t a{ ni * ni * in.intervals };
    const std::size_t b{ nn * in.nodes };
    const std::size_t c{ nn * nn * in.nodes };
    Placed d;
    if ( const auto s = place( ws, in, true, a, b, c, d ); !s.ok() )
    {
        return s;
    }
    cudaEventRecord( ws.begin, ws.stream );
    // clang-format off
    if ( in.intervals > 0 )
    {
        interval_hessian_kernel<<<grid( ni * in.intervals ), threads, 0, ws.stream>>>( d.revolutions, d.interval_revolution, d.interval_index, d.interval_u, d.interval_y, in.intervals, d.out_a );
    }
    if ( in.nodes > 0 )
    {
        node_hessian_kernel<<<grid( nn * in.nodes ), threads, 0, ws.stream>>>( d.revolutions, d.suns, d.node_revolution, d.node_index, d.node_u, d.node_y, in.nodes, d.out_b, d.out_c );
    }
    // clang-format on
    cudaEventRecord( ws.end, ws.stream );
    cudaError_t e = cudaGetLastError();
    if ( e != cudaSuccess )
    {
        return failed( e, "launching the blocks' second partials" );
    }
    for ( const auto& [to, from, count] :
          { std::tuple{ interval_out, d.out_a, a }, std::tuple{ node_gradients, d.out_b, b },
            std::tuple{ node_out, d.out_c, c } } )
    {
        if ( const auto s = fetch( ws, to, from, count, e ); !s.ok() )
        {
            return s;
        }
    }
    if ( e = cudaStreamSynchronize( ws.stream ); e != cudaSuccess )
    {
        return failed( e, "the blocks' second partials" );
    }
    cudaEventElapsedTime( &kernel_ms, ws.begin, ws.end );
    return {};
}

} // namespace lunorbit::gpu::detail
