// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// A commanded law flown by many samples on the device (spec 0031 increment 3, the GPU track's G3 and G4): a thread a
// sample, each dynamics::fly_sample (DOP853 with the shadow's contacts, tier K) in the model's dynamics from its device
// copy, turned into the transfer's axes; the host's batch (dynamics::HostSampleFlights) flies the same function. The
// samples' steps differ (adaptive), so a warp's threads diverge: correctness first.
#include <cstddef>
#include <span>
#include <string>
#include <type_traits>

#include <cuda_runtime.h>

#include "kernels.hpp"

namespace lunorbit::gpu::detail
{

struct SamplesWorkspace
{
    int device{ 0 };
    cudaStream_t stream{ nullptr };
    cudaEvent_t begin{ nullptr };
    cudaEvent_t end{ nullptr };
    void* buffer{ nullptr }; // the parameters, the law, the flights, the tables and the ends of one batch
    std::size_t capacity{ 0 };
};

namespace
{

using Tdb = time_frames::Epoch< time_frames::TimeScale::TDB >;
using Outcome = dynamics::SampleEnd< dynamics::ModelError >;

// The batch is copied to and from the device as bytes: epochs, numbers and Eigen's fixed-size vectors, whose values
// are held inline (Eigen gives them copy constructors, so std::is_trivially_copyable does not say so; the node-Jacobian
// batch copies its nodes the same way).
static_assert( std::is_trivially_copyable_v< Tdb > );

constexpr unsigned block_size = 32;

Status failed( cudaError_t e, const char* what )
{
    return Status{ .message = std::string{ what } + ": " + cudaGetErrorString( e ) };
}

constexpr std::size_t aligned( std::size_t bytes ) noexcept
{
    return ( bytes + 255U ) / 256U * 256U;
}

// The batch's arrays on the device (spans over the workspace's buffer).
struct Batch
{
    dynamics::LawView< double > law{};
    double mu{ 0.0 };
    Tdb t0{};
    const dynamics::SampleFlight* flights{ nullptr };
    std::size_t n{ 0 };
    std::span< const Tdb > epochs{};
    std::span< const dynamics::SwitchEntry > entries{};
    dynamics::Dop853Settings settings{};
};

__global__ void samples_kernel( dynamics::ModelDynamics< double > f, Mat3d q, Batch batch, Outcome* out )
{
    const std::size_t i{ blockIdx.x * static_cast< std::size_t >( blockDim.x ) + threadIdx.x };
    if ( i < batch.n )
    {
        const dynamics::Rotated< dynamics::ModelDynamics< double > > turned{ .f = &f, .q = q };
        out[i] = dynamics::fly_sample(
            turned, batch.law, batch.mu, batch.flights[i], batch.epochs, batch.entries, batch.t0, batch.settings );
    }
}

// Lays out a batch's parts in one buffer, each at a 256-byte boundary.
struct Layout
{
    std::size_t total{ 0 };

    template< class T >
    std::size_t place( std::size_t count ) noexcept
    {
        const std::size_t at{ total };
        total += aligned( count * sizeof( T ) );
        return at;
    }
};

// Copies `count` values of T from the host to the buffer at `offset`.
template< class T >
cudaError_t send( SamplesWorkspace& ws, std::size_t offset, const T* from, std::size_t count ) noexcept
{
    if ( count == 0 )
    {
        return cudaSuccess;
    }
    return cudaMemcpyAsync(
        static_cast< unsigned char* >( ws.buffer ) + offset, from, count * sizeof( T ), cudaMemcpyHostToDevice,
        ws.stream );
}

template< class T >
const T* at( const SamplesWorkspace& ws, std::size_t offset ) noexcept
{
    return reinterpret_cast< const T* >( static_cast< const unsigned char* >( ws.buffer ) + offset );
}

} // namespace

Status create( int device, SamplesWorkspace*& out )
{
    out = nullptr;
    auto* ws = new SamplesWorkspace{ .device = device };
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
        return failed( e, "creating the samples' workspace" );
    }
    out = ws;
    return {};
}

void release( SamplesWorkspace* ws ) noexcept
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

Status fly_batch( const DeviceData& model, SamplesWorkspace& ws, const SamplesIn& in, Outcome* out, float& kernel_ms )
{
    kernel_ms = 0.0F;
    if ( in.n == 0 )
    {
        return {};
    }
    if ( const cudaError_t e = cudaSetDevice( ws.device ); e != cudaSuccess )
    {
        return failed( e, "cudaSetDevice" );
    }
    Layout layout;
    const std::size_t p_at{ layout.place< double >( in.k ) };
    const std::size_t epochs_at{ layout.place< Tdb >( in.law_nodes ) };
    const std::size_t values_at{ layout.place< dynamics::Costates< double > >( in.law_nodes ) };
    const std::size_t fractions_at{ layout.place< double >( in.fractions ) };
    const std::size_t flights_at{ layout.place< dynamics::SampleFlight >( in.n ) };
    const std::size_t switch_epochs_at{ layout.place< Tdb >( in.entries ) };
    const std::size_t entries_at{ layout.place< dynamics::SwitchEntry >( in.entries ) };
    const std::size_t out_at{ layout.place< Outcome >( in.n ) };
    if ( layout.total > ws.capacity )
    {
        cudaFree( ws.buffer );
        ws.buffer = nullptr;
        ws.capacity = 0;
        if ( const cudaError_t e = cudaMalloc( &ws.buffer, layout.total ); e != cudaSuccess )
        {
            return failed( e, "cudaMalloc" );
        }
        ws.capacity = layout.total;
    }
    cudaError_t e = send( ws, p_at, in.p, in.k );
    if ( e == cudaSuccess )
    {
        e = send( ws, epochs_at, in.law_epochs, in.law_nodes );
    }
    if ( e == cudaSuccess )
    {
        e = send( ws, values_at, in.law_values, in.law_nodes );
    }
    if ( e == cudaSuccess )
    {
        e = send( ws, fractions_at, in.law_fractions, in.fractions );
    }
    if ( e == cudaSuccess )
    {
        e = send( ws, flights_at, in.flights, in.n );
    }
    if ( e == cudaSuccess )
    {
        e = send( ws, switch_epochs_at, in.switch_epochs, in.entries );
    }
    if ( e == cudaSuccess )
    {
        e = send( ws, entries_at, in.switch_entries, in.entries );
    }
    if ( e != cudaSuccess )
    {
        return failed( e, "copying the samples" );
    }
    const dynamics::ModelDynamics< double > f{ .model = view_of( model ), .p = { at< double >( ws, p_at ), in.k } };
    const Batch batch{ .law =
                           dynamics::LawView< double >{
                               .epochs = { at< Tdb >( ws, epochs_at ), in.law_nodes },
                               .values = { at< dynamics::Costates< double > >( ws, values_at ), in.law_nodes },
                               .fractions = { at< double >( ws, fractions_at ), in.fractions } },
                       .mu = in.mu,
                       .t0 = in.t0,
                       .flights = at< dynamics::SampleFlight >( ws, flights_at ),
                       .n = in.n,
                       .epochs = { at< Tdb >( ws, switch_epochs_at ), in.entries },
                       .entries = { at< dynamics::SwitchEntry >( ws, entries_at ), in.entries },
                       .settings = in.settings };
    auto* out_device = reinterpret_cast< Outcome* >( static_cast< unsigned char* >( ws.buffer ) + out_at );
    const auto grid{ static_cast< unsigned >( ( in.n + block_size - 1 ) / block_size ) };
    cudaEventRecord( ws.begin, ws.stream );
    // clang-format off
    samples_kernel<<<grid, block_size, 0, ws.stream>>>( f, in.q, batch, out_device );
    // clang-format on
    cudaEventRecord( ws.end, ws.stream );
    e = cudaGetLastError();
    if ( e != cudaSuccess )
    {
        return failed( e, "launching the samples' kernel" );
    }
    e = cudaMemcpyAsync( out, out_device, in.n * sizeof( Outcome ), cudaMemcpyDeviceToHost, ws.stream );
    if ( e == cudaSuccess )
    {
        e = cudaStreamSynchronize( ws.stream );
    }
    if ( e != cudaSuccess )
    {
        return failed( e, "the samples' kernel" );
    }
    cudaEventElapsedTime( &kernel_ms, ws.begin, ws.end );
    return {};
}

Status samples_kernel_resources( int device, KernelResources& out )
{
    if ( const cudaError_t e = cudaSetDevice( device ); e != cudaSuccess )
    {
        return failed( e, "cudaSetDevice" );
    }
    cudaFuncAttributes a{};
    if ( const cudaError_t e = cudaFuncGetAttributes( &a, samples_kernel ); e != cudaSuccess )
    {
        return failed( e, "cudaFuncGetAttributes" );
    }
    out =
        KernelResources{ .local_bytes = a.localSizeBytes, .registers = a.numRegs, .max_threads = a.maxThreadsPerBlock };
    return {};
}

} // namespace lunorbit::gpu::detail
