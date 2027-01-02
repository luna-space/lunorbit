// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// The node-Jacobian kernel and the device copy of the model (spec 0009, "Streamed pass 2"; ADR-0018): one thread per
// node evaluates the tier-K model with Dual< double, Static< C > >, from the model's data copied to the device once.
#include <cstddef>
#include <span>
#include <string>
#include <vector>

#include <cuda_runtime.h>

#include "kernels.hpp"

namespace lunorbit::gpu::detail
{

struct DeviceData
{
    std::vector< void* > blocks;
    dynamics::ModelView view{};
    std::size_t bytes{ 0 };
    int device{ 0 };
};

struct Workspace
{
    int device{ 0 };
    cudaStream_t stream{ nullptr };
    cudaEvent_t begin{ nullptr };
    cudaEvent_t end{ nullptr };
    void* buffer{ nullptr }; // parameters, nodes, Jacobians and errors of one batch
    std::size_t capacity{ 0 };
};

namespace
{

constexpr unsigned block_size = 64;

Status failed( cudaError_t e, const char* what )
{
    return Status{ .message = std::string{ what } + ": " + cudaGetErrorString( e ) };
}

// Device allocations of an upload; the first failure is kept.
struct Uploader
{
    DeviceData& data;
    cudaError_t status{ cudaSuccess };

    template< class T >
    std::span< const T > copy( std::span< const T > host )
    {
        if ( host.empty() || status != cudaSuccess )
        {
            return {};
        }
        void* q{ nullptr };
        const std::size_t size{ host.size() * sizeof( T ) };
        status = cudaMalloc( &q, size );
        if ( status == cudaSuccess )
        {
            data.blocks.push_back( q );
            data.bytes += size;
            status = cudaMemcpy( q, host.data(), size, cudaMemcpyHostToDevice );
        }
        return { static_cast< const T* >( q ), host.size() };
    }
};

template< std::size_t C >
__global__ void jacobian_kernel(
    dynamics::ModelDynamics< math::Dual< double, math::Static< C > > > f, const Node* nodes, std::size_t n,
    dynamics::NodeJacobian< C >* out, dynamics::ModelError* errors )
{
    const std::size_t i{ blockIdx.x * static_cast< std::size_t >( blockDim.x ) + threadIdx.x };
    if ( i < n )
    {
        const auto j = dynamics::node_jacobian< C >( f, nodes[i].t_ref, nodes[i].dt, nodes[i].x );
        if ( j )
        {
            out[i] = *j;
            errors[i] = dynamics::ModelError{};
        }
        else
        {
            errors[i] = j.error();
        }
    }
}

constexpr std::size_t aligned( std::size_t bytes ) noexcept
{
    return ( bytes + 255 ) / 256 * 256;
}

} // namespace

Status upload( const dynamics::ModelView& host, int device, DeviceData*& out )
{
    out = nullptr;
    if ( const cudaError_t e = cudaSetDevice( device ); e != cudaSuccess )
    {
        return failed( e, "cudaSetDevice" );
    }
    auto* data = new DeviceData{ .blocks = {}, .view = host, .bytes = 0, .device = device };
    Uploader up{ .data = *data };
    // The DAF images read device copies of their bytes.
    std::vector< time_frames::DafImage > images;
    images.reserve( host.chains.images.size() );
    for ( const time_frames::DafImage& image : host.chains.images )
    {
        images.push_back( image.with_bytes( up.copy( image.bytes() ) ) );
    }
    dynamics::ModelView& d = data->view;
    d.chains.images = up.copy( std::span< const time_frames::DafImage >{ images } );
    d.chains.segments = up.copy( host.chains.segments );
    d.chains.blocks = up.copy( host.chains.blocks );
    d.chains.links = up.copy( host.chains.links );
    d.pairs = up.copy( host.pairs );
    d.terms = up.copy( host.terms );
    std::vector< dynamics::GravityFieldView > fields;
    fields.reserve( host.fields.size() );
    for ( const dynamics::GravityFieldView& f : host.fields )
    {
        dynamics::GravityFieldView g{ f };
        g.alpha = up.copy( f.alpha );
        g.beta = up.copy( f.beta );
        g.acceleration = up.copy( f.acceleration );
        g.gradient = up.copy( f.gradient );
        g.rate_acceleration = up.copy( f.rate_acceleration );
        g.rate_gradient = up.copy( f.rate_gradient );
        fields.push_back( g );
    }
    d.fields = up.copy( std::span< const dynamics::GravityFieldView >{ fields } );
    d.earth_orientation.coefficients = up.copy( host.earth_orientation.coefficients );
    // The centre's axes (spec 0035): the orientation files' images read device copies of their bytes; the IAU model.
    std::vector< time_frames::DafImage > pck_images;
    pck_images.reserve( host.center_axes.pck.images.size() );
    for ( const time_frames::DafImage& image : host.center_axes.pck.images )
    {
        pck_images.push_back( image.with_bytes( up.copy( image.bytes() ) ) );
    }
    d.center_axes.pck.images = up.copy( std::span< const time_frames::DafImage >{ pck_images } );
    d.center_axes.pck.segments = up.copy( host.center_axes.pck.segments );
    if ( host.center_axes.iau != nullptr )
    {
        d.center_axes.iau = up.copy( std::span< const time_frames::IauOrientation >{ host.center_axes.iau, 1 } ).data();
    }
    d.nrlmsise00.parm7 = up.copy( host.nrlmsise00.parm7 );
    d.nrlmsise00.ptm = up.copy( host.nrlmsise00.ptm );
    d.nrlmsise00.pdm = up.copy( host.nrlmsise00.pdm );
    d.nrlmsise00.pavgm = up.copy( host.nrlmsise00.pavgm );
    d.space_weather.rows = up.copy( host.space_weather.rows );
    if ( up.status != cudaSuccess )
    {
        const Status s = failed( up.status, "copying the model to the device" );
        release( data );
        return s;
    }
    out = data;
    return {};
}

void release( DeviceData* data ) noexcept
{
    if ( data != nullptr )
    {
        cudaSetDevice( data->device );
        for ( void* q : data->blocks )
        {
            cudaFree( q );
        }
        delete data;
    }
}

std::size_t bytes( const DeviceData& data ) noexcept
{
    return data.bytes;
}

const dynamics::ModelView& view_of( const DeviceData& data ) noexcept
{
    return data.view;
}

int device_of( const DeviceData& data ) noexcept
{
    return data.device;
}

Status create( int device, Workspace*& out )
{
    out = nullptr;
    if ( const cudaError_t e = cudaSetDevice( device ); e != cudaSuccess )
    {
        return failed( e, "cudaSetDevice" );
    }
    auto* ws = new Workspace{ .device = device };
    cudaError_t e = cudaStreamCreateWithFlags( &ws->stream, cudaStreamNonBlocking );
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
        return failed( e, "creating a stream" );
    }
    out = ws;
    return {};
}

void release( Workspace* ws ) noexcept
{
    if ( ws != nullptr )
    {
        cudaSetDevice( ws->device );
        cudaFree( ws->buffer );
        if ( ws->end != nullptr )
        {
            cudaEventDestroy( ws->end );
        }
        if ( ws->begin != nullptr )
        {
            cudaEventDestroy( ws->begin );
        }
        if ( ws->stream != nullptr )
        {
            cudaStreamDestroy( ws->stream );
        }
        delete ws;
    }
}

template< std::size_t C >
Status jacobians(
    const DeviceData& model, Workspace& ws, const double* p, std::size_t k, const Node* nodes, std::size_t n,
    double* out, dynamics::ModelError* errors, float& kernel_ms )
{
    using Local = math::Dual< double, math::Static< C > >;
    static_assert( sizeof( dynamics::NodeJacobian< C > ) == 3 * C * sizeof( double ), "out: the Jacobians' storage" );
    kernel_ms = 0.0F;
    if ( n == 0 )
    {
        return {};
    }
    if ( const cudaError_t e = cudaSetDevice( ws.device ); e != cudaSuccess )
    {
        return failed( e, "cudaSetDevice" );
    }
    std::vector< Local > p_local;
    p_local.reserve( k );
    for ( std::size_t j{ 0 }; j < k; ++j )
    {
        p_local.push_back( Local::variable( p[j], 6 + j ) );
    }
    // One buffer: parameters, nodes, Jacobians, errors.
    const std::size_t p_bytes{ aligned( k * sizeof( Local ) ) };
    const std::size_t node_bytes{ aligned( n * sizeof( Node ) ) };
    const std::size_t out_bytes{ aligned( n * sizeof( dynamics::NodeJacobian< C > ) ) };
    const std::size_t error_bytes{ aligned( n * sizeof( dynamics::ModelError ) ) };
    const std::size_t total{ p_bytes + node_bytes + out_bytes + error_bytes };
    if ( total > ws.capacity )
    {
        cudaFree( ws.buffer );
        ws.buffer = nullptr;
        ws.capacity = 0;
        if ( const cudaError_t e = cudaMalloc( &ws.buffer, total ); e != cudaSuccess )
        {
            return failed( e, "cudaMalloc" );
        }
        ws.capacity = total;
    }
    auto* base = static_cast< unsigned char* >( ws.buffer );
    auto* p_device = reinterpret_cast< Local* >( base );
    auto* nodes_device = reinterpret_cast< Node* >( base + p_bytes );
    auto* out_device = reinterpret_cast< dynamics::NodeJacobian< C >* >( base + p_bytes + node_bytes );
    auto* errors_device = reinterpret_cast< dynamics::ModelError* >( base + p_bytes + node_bytes + out_bytes );

    cudaError_t e{ cudaSuccess };
    if ( k > 0 )
    {
        e = cudaMemcpyAsync( p_device, p_local.data(), k * sizeof( Local ), cudaMemcpyHostToDevice, ws.stream );
    }
    if ( e == cudaSuccess )
    {
        e = cudaMemcpyAsync( nodes_device, nodes, n * sizeof( Node ), cudaMemcpyHostToDevice, ws.stream );
    }
    if ( e != cudaSuccess )
    {
        return failed( e, "copying the nodes" );
    }
    const dynamics::ModelDynamics< Local > f{ .model = model.view, .p = { p_device, k } };
    const auto grid{ static_cast< unsigned >( ( n + block_size - 1 ) / block_size ) };
    cudaEventRecord( ws.begin, ws.stream );
    // SpacesInAngles would split the launch chevrons.
    // clang-format off
    jacobian_kernel< C ><<<grid, block_size, 0, ws.stream>>>( f, nodes_device, n, out_device, errors_device );
    // clang-format on
    e = cudaGetLastError();
    cudaEventRecord( ws.end, ws.stream );
    if ( e != cudaSuccess )
    {
        return failed( e, "launching the node-Jacobian kernel" );
    }
    e = cudaMemcpyAsync(
        out, out_device, n * sizeof( dynamics::NodeJacobian< C > ), cudaMemcpyDeviceToHost, ws.stream );
    if ( e == cudaSuccess )
    {
        e = cudaMemcpyAsync(
            errors, errors_device, n * sizeof( dynamics::ModelError ), cudaMemcpyDeviceToHost, ws.stream );
    }
    if ( e == cudaSuccess )
    {
        e = cudaStreamSynchronize( ws.stream );
    }
    if ( e != cudaSuccess )
    {
        return failed( e, "the node-Jacobian kernel" );
    }
    cudaEventElapsedTime( &kernel_ms, ws.begin, ws.end );
    return {};
}

template Status jacobians< capacities[0] >(
    const DeviceData&, Workspace&, const double*, std::size_t, const Node*, std::size_t, double*, dynamics::ModelError*,
    float& );
template Status jacobians< capacities[1] >(
    const DeviceData&, Workspace&, const double*, std::size_t, const Node*, std::size_t, double*, dynamics::ModelError*,
    float& );
template Status jacobians< capacities[2] >(
    const DeviceData&, Workspace&, const double*, std::size_t, const Node*, std::size_t, double*, dynamics::ModelError*,
    float& );
template Status jacobians< capacities[3] >(
    const DeviceData&, Workspace&, const double*, std::size_t, const Node*, std::size_t, double*, dynamics::ModelError*,
    float& );

int device_count() noexcept
{
    int n{ 0 };
    return cudaGetDeviceCount( &n ) == cudaSuccess ? n : 0;
}

Status properties( int device, DeviceProperties& out )
{
    cudaDeviceProp p{};
    if ( const cudaError_t e = cudaGetDeviceProperties( &p, device ); e != cudaSuccess )
    {
        return failed( e, "cudaGetDeviceProperties" );
    }
    out = DeviceProperties{ .name = p.name,
                            .multiprocessors = p.multiProcessorCount,
                            .major = p.major,
                            .minor = p.minor,
                            .memory = p.totalGlobalMem };
    return {};
}

} // namespace lunorbit::gpu::detail
