// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// The collocation's points on the device (spec 0029 increment 2, the GPU track's G5): one block per point, its threads
// over the average's samples, each sample's share of the scaled rates by dual numbers of the point's inputs
// (averaged_samples.hpp), summed by the block; the curvature one block per point and input, its duals of the inputs
// nested in a dual of one column along that input (its Hessian's column).
#include <cstddef>

#include <cuda_runtime.h>

#include "lunorbit/dynamics/averaged.hpp"
#include "lunorbit/dynamics/averaged_samples.hpp"
#include "lunorbit/math/roots.hpp"

#include "kernels.hpp"

namespace lunorbit::gpu::detail
{

struct PointsWorkspace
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

constexpr unsigned sample_threads = 128;
constexpr unsigned warps = sample_threads / 32U;
constexpr std::size_t inputs_size = dynamics::point_inputs;

Status failed( cudaError_t e, const char* what )
{
    return Status{ .message = std::string{ what } + ": " + cudaGetErrorString( e ) };
}

// Each warp's sums of the threads' `Count` values into shared[ warp * Count + j ], then a barrier: thread j's sum over
// the warps, in their order, is the block's (block_total).
template< int Count >
__device__ void warp_sums( const double ( &v )[Count], double* shared )
{
    const unsigned lane{ threadIdx.x % 32U };
    const unsigned warp{ threadIdx.x / 32U };
    for ( int j{ 0 }; j < Count; ++j )
    {
        double x{ v[j] };
        for ( unsigned o{ 16U }; o > 0U; o /= 2U )
        {
            x += __shfl_down_sync( 0xffffffffU, x, o );
        }
        if ( lane == 0U )
        {
            shared[warp * static_cast< unsigned >( Count ) + static_cast< unsigned >( j )] = x;
        }
    }
    __syncthreads();
}

template< int Count >
__device__ double block_total( const double* shared, unsigned j )
{
    double s{ 0.0 };
    for ( unsigned w{ 0U }; w < warps; ++w )
    {
        s += shared[w * static_cast< unsigned >( Count ) + j];
    }
    return s;
}

// Point blockIdx.x's d r / d inputs: the rows' N partials into out (its 6 x 13).
template< std::size_t N >
__global__ void partials_kernel( dynamics::AveragedModel m, double p0, double m0, const double* inputs, double* out )
{
    constexpr int width{ static_cast< int >( N ) };
    constexpr int count{ 6 * width };
    __shared__ double shared[warps * static_cast< unsigned >( count )];
    const std::size_t k{ blockIdx.x };
    const auto at = dynamics::seeded< N >( inputs + inputs_size * k, p0, m0 );
    const auto bodies = dynamics::places_at( at, m );
    double v[count]{};
    const auto add = [&]( const dynamics::AveragedState< math::Dual< double, math::Static< N > > >& r )
    {
        for ( int c{ 0 }; c < 6; ++c )
        {
            for ( int j{ 0 }; j < width; ++j )
            {
                v[c * width + j] += r[c].d[static_cast< std::size_t >( j )];
            }
        }
    };
    for ( int i{ static_cast< int >( threadIdx.x ) }; i < m.samples; i += static_cast< int >( sample_threads ) )
    {
        add( dynamics::scaled_share( at, m, p0, m0, i, bodies ) );
    }
    if ( threadIdx.x == 0U )
    {
        add( dynamics::scaled_rest( at, m, p0, m0 ) );
    }
    warp_sums( v, shared );
    for ( unsigned j{ threadIdx.x }; j < static_cast< unsigned >( count ); j += sample_threads )
    {
        const unsigned c{ j / static_cast< unsigned >( width ) };
        const unsigned q{ j % static_cast< unsigned >( width ) };
        out[k * 6 * inputs_size + c * inputs_size + q] = block_total< count >( shared, j );
    }
}

// Point blockIdx.x's gradient of nu^T r along inputs B blockIdx.y to B blockIdx.y + B - 1 and its Hessian's rows
// there (the fraction's row zero: the rates do not depend on it).
template< std::size_t N, std::size_t B >
__global__ void curvature_kernel(
    dynamics::AveragedModel m, double p0, double m0, const double* inputs, const double* nu, double* gradients,
    double* hessians )
{
    constexpr int width{ static_cast< int >( N ) };
    constexpr int count{ static_cast< int >( B ) * ( width + 1 ) };
    using DD = math::Dual< math::Dual< double, math::Static< N > >, math::Static< B > >;
    __shared__ double shared[warps * static_cast< unsigned >( count )];
    const std::size_t k{ blockIdx.x };
    const std::size_t first{ B * blockIdx.y };
    const double* w{ nu + 6 * k };
    double v[count]{};
    const auto at = dynamics::seeded_along< N, B >( inputs + inputs_size * k, p0, m0, first );
    const auto bodies = dynamics::places_at( at, m );
    const auto add = [&]( const dynamics::AveragedState< DD >& r )
    {
        DD psi{ w[0] * r[0] };
        for ( int c{ 1 }; c < 6; ++c )
        {
            psi = psi + w[c] * r[c];
        }
        for ( int a{ 0 }; a < static_cast< int >( B ); ++a )
        {
            const auto& row = psi.d[static_cast< std::size_t >( a )];
            v[a * ( width + 1 )] += row.v;
            for ( int b{ 0 }; b < width; ++b )
            {
                v[a * ( width + 1 ) + 1 + b] += row.d[static_cast< std::size_t >( b )];
            }
        }
    };
    for ( int i{ static_cast< int >( threadIdx.x ) }; i < m.samples; i += static_cast< int >( sample_threads ) )
    {
        add( dynamics::scaled_share( at, m, p0, m0, i, bodies ) );
    }
    if ( threadIdx.x == 0U )
    {
        add( dynamics::scaled_rest( at, m, p0, m0 ) );
    }
    warp_sums( v, shared );
    for ( unsigned j{ threadIdx.x }; j < static_cast< unsigned >( count ); j += sample_threads )
    {
        const unsigned a{ static_cast< unsigned >( first ) + j / static_cast< unsigned >( width + 1 ) };
        const unsigned q{ j % static_cast< unsigned >( width + 1 ) };
        if ( a >= static_cast< unsigned >( width ) || a == 11U )
        {
            continue;
        }
        const double s{ block_total< count >( shared, j ) };
        if ( q == 0U )
        {
            gradients[k * inputs_size + a] = s;
        }
        else
        {
            hessians[k * inputs_size * inputs_size + a * inputs_size + ( q - 1U )] = s;
        }
    }
}

// Spec 0029 increment 5: a fraction below one (the model's, or each point's free one on the fraction's column 11): the
// switched rates' three passes (averaged_samples.hpp), each a sum over the block's samples: the switch's moments and
// the scores' extremes, the threshold by Brent's method (every thread the same steps, each share a block's sum of the
// primal terms its samples keep), the sums at the threshold; the rates from their totals on thread 0.

// The largest number of samples a thread keeps for the threshold's search: models of up to 2048 samples.
constexpr int kept_samples = 16;
constexpr int switched_values = 8 + 4 * 6;

// A double's block sum, minimum and maximum, every thread given the block's.
__device__ double block_sum( double x )
{
    __shared__ double partial[warps];
    for ( unsigned o{ 16U }; o > 0U; o /= 2U )
    {
        x += __shfl_down_sync( 0xffffffffU, x, o );
    }
    if ( threadIdx.x % 32U == 0U )
    {
        partial[threadIdx.x / 32U] = x;
    }
    __syncthreads();
    double s{ 0.0 };
    for ( unsigned w{ 0U }; w < warps; ++w )
    {
        s += partial[w];
    }
    __syncthreads();
    return s;
}

__device__ double block_extreme( double x, bool largest )
{
    __shared__ double partial[warps];
    for ( unsigned o{ 16U }; o > 0U; o /= 2U )
    {
        const double y{ __shfl_down_sync( 0xffffffffU, x, o ) };
        x = largest ? fmax( x, y ) : fmin( x, y );
    }
    if ( threadIdx.x % 32U == 0U )
    {
        partial[threadIdx.x / 32U] = x;
    }
    __syncthreads();
    double e{ partial[0] };
    for ( unsigned w{ 1U }; w < warps; ++w )
    {
        e = largest ? fmax( e, partial[w] ) : fmin( e, partial[w] );
    }
    __syncthreads();
    return e;
}

// A dual's doubles in order (its value, its partials; nested: the inner dual's, then each outer partial's), and back.
template< std::size_t N >
__device__ constexpr int doubles( const math::Dual< double, math::Static< N > >* /*unused*/ )
{
    return static_cast< int >( N ) + 1;
}

template< std::size_t N, std::size_t B >
__device__ constexpr int doubles(
    const math::Dual< math::Dual< double, math::Static< N > >, math::Static< B > >* /*unused*/ )
{
    return ( static_cast< int >( N ) + 1 ) * ( static_cast< int >( B ) + 1 );
}

template< std::size_t N >
__device__ void pack( const math::Dual< double, math::Static< N > >& x, double* out )
{
    out[0] = x.v;
    for ( std::size_t q{ 0 }; q < N; ++q )
    {
        out[1 + q] = x.d[q];
    }
}

template< std::size_t N >
__device__ void unpack( math::Dual< double, math::Static< N > >& x, const double* in )
{
    x.v = in[0];
    for ( std::size_t q{ 0 }; q < N; ++q )
    {
        x.d[q] = in[1 + q];
    }
}

template< std::size_t N, std::size_t B >
__device__ void pack( const math::Dual< math::Dual< double, math::Static< N > >, math::Static< B > >& x, double* out )
{
    pack( x.v, out );
    for ( std::size_t b{ 0 }; b < B; ++b )
    {
        pack( x.d[b], out + ( N + 1 ) * ( b + 1 ) );
    }
}

template< std::size_t N, std::size_t B >
__device__ void unpack( math::Dual< math::Dual< double, math::Static< N > >, math::Static< B > >& x, const double* in )
{
    unpack( x.v, in );
    for ( std::size_t b{ 0 }; b < B; ++b )
    {
        unpack( x.d[b], in + ( N + 1 ) * ( b + 1 ) );
    }
}

// The sums' values in a fixed order: the weights, g0 to g2, l0 to l2, the light, then r0, r1, r2 and the forced (6
// each).
template< class T >
__device__ T& switched_value( dynamics::SwitchedSums< T >& s, int j )
{
    switch ( j )
    {
    case 0:
        return s.weights;
    case 1:
        return s.g0;
    case 2:
        return s.g1;
    case 3:
        return s.g2;
    case 4:
        return s.l0;
    case 5:
        return s.l1;
    case 6:
        return s.l2;
    case 7:
        return s.lights;
    default:
        break;
    }
    const int c{ ( j - 8 ) % 6 };
    switch ( ( j - 8 ) / 6 )
    {
    case 0:
        return s.r0[c];
    case 1:
        return s.r1[c];
    case 2:
        return s.r2[c];
    default:
        return s.forced[c];
    }
}

// The switched rates (unscaled) at a point, on the whole block; their value on thread 0. `shared` holds the block's
// warp sums: warps * Count doubles, Count = switched_values * doubles( T ).
template< class T, int Count >
__device__ dynamics::AveragedState< T > switched_on_block(
    const dynamics::ScaledPoint< T >& at, const dynamics::AveragedModel& m, const T& fraction, double* shared )
{
    constexpr int width{ Count / switched_values };
    // (32): the moments about the first sample's primal score, and the scores' extremes.
    __shared__ double first_score;
    if ( threadIdx.x == 0U )
    {
        first_score = math::primal( dynamics::sample_score( at.x, at.lambda, m, 0 ).score );
    }
    __syncthreads();
    const double shift{ first_score };
    dynamics::SwitchMoments< T > moments;
    double lowest{ shift };
    double highest{ shift };
    for ( int i{ static_cast< int >( threadIdx.x ) }; i < m.samples; i += static_cast< int >( sample_threads ) )
    {
        const auto s = dynamics::sample_score( at.x, at.lambda, m, i );
        moments.add( s, shift );
        lowest = fmin( lowest, math::primal( s.score ) );
        highest = fmax( highest, math::primal( s.score ) );
    }
    {
        double v[3 * width]{};
        pack( moments.weights, v );
        pack( moments.sum, v + width );
        pack( moments.squares, v + 2 * width );
        warp_sums( v, shared );
        double total[3 * width];
        for ( int j{ 0 }; j < 3 * width; ++j )
        {
            total[j] = block_total< 3 * width >( shared, static_cast< unsigned >( j ) );
        }
        __syncthreads();
        unpack( moments.weights, total );
        unpack( moments.sum, total + width );
        unpack( moments.squares, total + 2 * width );
    }
    lowest = block_extreme( lowest, false );
    highest = block_extreme( highest, true );
    const T radius = dynamics::switch_radius( moments, shift, m );
    // (31): the threshold, on the primal terms each thread keeps of its samples.
    const auto xd = dynamics::primal_state( at.x );
    const auto ld = dynamics::primal_costates( at.lambda );
    const auto sun = dynamics::primal_sun( m, at.time );
    const double r{ math::primal( radius ) };
    const double phi{ math::primal( fraction ) };
    dynamics::SamplePrimal kept[kept_samples];
    int mine{ 0 };
    double lit{ 0.0 };
    for ( int i{ static_cast< int >( threadIdx.x ) }; i < m.samples; i += static_cast< int >( sample_threads ) )
    {
        kept[mine] = dynamics::sample_primal( xd, ld, m, i, sun );
        lit += kept[mine].lit;
        ++mine;
    }
    const double available{ block_sum( lit ) };
    const auto share = [&]( double eta )
    {
        double on{ 0.0 };
        for ( int j{ 0 }; j < mine; ++j )
        {
            on += dynamics::switch_on( kept[j], eta, r );
        }
        return block_sum( on ) / available - phi;
    };
    const auto bracket = dynamics::threshold_bracket( lowest, highest, r );
    const double at_low{ share( bracket.low ) };
    const double at_high{ share( bracket.high ) };
    const auto root = math::brent_root( share, bracket.low, bracket.high, at_low, at_high, 1e-13 * r, 200 );
    // (34): the sums at the threshold, totalled on thread 0.
    dynamics::SwitchedSums< T > sums;
    const auto bodies = dynamics::places_at( at, m );
    for ( int i{ static_cast< int >( threadIdx.x ) }; i < m.samples; i += static_cast< int >( sample_threads ) )
    {
        dynamics::add_switched_sample( sums, at.x, at.lambda, m, i, root.x, radius, bodies );
    }
    double v[Count]{};
    for ( int j{ 0 }; j < switched_values; ++j )
    {
        pack( switched_value( sums, j ), v + j * width );
    }
    warp_sums( v, shared );
    dynamics::AveragedState< T > rates;
    if ( threadIdx.x == 0U )
    {
        double value[width];
        for ( int j{ 0 }; j < switched_values; ++j )
        {
            for ( int q{ 0 }; q < width; ++q )
            {
                value[q] = block_total< Count >( shared, static_cast< unsigned >( j * width + q ) );
            }
            unpack( switched_value( sums, j ), value );
        }
        rates = dynamics::switched_finish( sums, at.x, m, fraction, radius );
    }
    return rates;
}

// Point blockIdx.x's d r / d inputs with the switch: the rows' N partials into out (its 6 x 13), the fraction's column
// where it is free.
template< std::size_t N >
__global__ void switched_partials_kernel(
    dynamics::AveragedModel m, double p0, double m0, bool free, const double* inputs, double* out )
{
    using D = math::Dual< double, math::Static< N > >;
    constexpr int count{ switched_values * ( static_cast< int >( N ) + 1 ) };
    __shared__ double shared[warps * static_cast< unsigned >( count )];
    const std::size_t k{ blockIdx.x };
    const double* u{ inputs + inputs_size * k };
    const auto at = dynamics::seeded< N >( u, p0, m0 );
    const D fraction{ free ? D::variable( u[11], 11 ) : D{ m.fraction } };
    const auto r = switched_on_block< D, count >( at, m, fraction, shared );
    if ( threadIdx.x != 0U )
    {
        return;
    }
    for ( int c{ 0 }; c < 6; ++c )
    {
        const double scale{ c == 0 ? p0 : ( c == 5 ? m0 : 1.0 ) };
        for ( std::size_t q{ 0 }; q < N; ++q )
        {
            out[k * 6 * inputs_size + static_cast< std::size_t >( c ) * inputs_size + q] = r[c].d[q] / scale;
        }
    }
}

// Point blockIdx.x's gradient of nu^T r along input blockIdx.y and its Hessian's row there, with the switch.
template< std::size_t N >
__global__ void switched_curvature_kernel(
    dynamics::AveragedModel m, double p0, double m0, bool free, const double* inputs, const double* nu,
    double* gradients, double* hessians )
{
    using D = math::Dual< double, math::Static< N > >;
    using DD = math::Dual< D, math::Static< 1 > >;
    constexpr int count{ switched_values * 2 * ( static_cast< int >( N ) + 1 ) };
    __shared__ double shared[warps * static_cast< unsigned >( count )];
    const std::size_t k{ blockIdx.x };
    const std::size_t first{ blockIdx.y };
    const double* u{ inputs + inputs_size * k };
    const auto at = dynamics::seeded_along< N, 1 >( u, p0, m0, first );
    DD fraction{ D{ m.fraction } };
    if ( free )
    {
        const D inner{ D::variable( u[11], 11 ) };
        fraction = first == 11 ? DD::variable( inner, 0 ) : DD{ inner };
    }
    const auto r = switched_on_block< DD, count >( at, m, fraction, shared );
    if ( threadIdx.x != 0U || ( first == 11 && !free ) )
    {
        return;
    }
    const double* w{ nu + 6 * k };
    DD psi{ w[0] * r[0] / p0 };
    for ( int c{ 1 }; c < 6; ++c )
    {
        psi = psi + w[c] * ( c == 5 ? r[c] / m0 : r[c] );
    }
    const auto& row = psi.d[0];
    gradients[k * inputs_size + first] = row.v;
    for ( std::size_t b{ 0 }; b < N; ++b )
    {
        hessians[k * inputs_size * inputs_size + first * inputs_size + b] = row.d[b];
    }
}

// The curvature's launch with B directions a block.
template< std::size_t N, std::size_t B >
void launch_curvature(
    PointsWorkspace& ws, const dynamics::AveragedModel& m, double p0, double m0, const double* in, const double* nu,
    std::size_t n, double* gradients, double* hessians )
{
    const dim3 grid{ static_cast< unsigned >( n ), static_cast< unsigned >( ( N + B - 1 ) / B ) };
    // clang-format off
    curvature_kernel< N, B ><<<grid, sample_threads, 0, ws.stream>>>( m, p0, m0, in, nu, gradients, hessians );
    // clang-format on
}

constexpr std::size_t aligned( std::size_t bytes )
{
    return ( bytes + 255U ) / 256U * 256U;
}

// The workspace's buffer at least `total` bytes.
Status reserve( PointsWorkspace& ws, std::size_t total )
{
    if ( total <= ws.capacity )
    {
        return {};
    }
    cudaFree( ws.buffer );
    ws.buffer = nullptr;
    ws.capacity = 0;
    if ( const cudaError_t e = cudaMalloc( &ws.buffer, total ); e != cudaSuccess )
    {
        return failed( e, "cudaMalloc" );
    }
    ws.capacity = total;
    return {};
}

// Copies `count` doubles to the device at `to`, zeroes `zeroed` doubles at `cleared`.
Status prepare(
    PointsWorkspace& ws, double* to, const double* from, std::size_t count, double* cleared, std::size_t zeroed )
{
    cudaError_t e = cudaMemcpyAsync( to, from, count * sizeof( double ), cudaMemcpyHostToDevice, ws.stream );
    if ( e == cudaSuccess )
    {
        e = cudaMemsetAsync( cleared, 0, zeroed * sizeof( double ), ws.stream );
    }
    return e == cudaSuccess ? Status{} : failed( e, "copying the points" );
}

// Waits for the stream (the kernel's end recorded after its launch).
Status finish( PointsWorkspace& ws, const char* what, float& kernel_ms )
{
    cudaError_t e = cudaGetLastError();
    if ( e == cudaSuccess )
    {
        e = cudaStreamSynchronize( ws.stream );
    }
    if ( e != cudaSuccess )
    {
        return failed( e, what );
    }
    cudaEventElapsedTime( &kernel_ms, ws.begin, ws.end );
    return {};
}

} // namespace

Status create( int device, PointsWorkspace*& out )
{
    auto* ws = new PointsWorkspace{ .device = device };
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
        return failed( e, "creating the points' workspace" );
    }
    out = ws;
    return {};
}

void release( PointsWorkspace* ws ) noexcept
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

Status averaged_partials(
    PointsWorkspace& ws, const dynamics::AveragedModel& m, double p0, double m0, bool clocked, bool free,
    const double* inputs, std::size_t n, double* jacobians, float& kernel_ms )
{
    if ( n == 0 )
    {
        return {};
    }
    if ( const cudaError_t e = cudaSetDevice( ws.device ); e != cudaSuccess )
    {
        return failed( e, "cudaSetDevice" );
    }
    const std::size_t in_count{ n * inputs_size };
    const std::size_t out_count{ n * 6 * inputs_size };
    if ( const auto s = reserve( ws, aligned( in_count * sizeof( double ) ) + out_count * sizeof( double ) ); !s.ok() )
    {
        return s;
    }
    auto* in_device = static_cast< double* >( ws.buffer );
    auto* out_device = reinterpret_cast< double* >(
        static_cast< unsigned char* >( ws.buffer ) + aligned( in_count * sizeof( double ) ) );
    if ( const auto s = prepare( ws, in_device, inputs, in_count, out_device, out_count ); !s.ok() )
    {
        return s;
    }
    cudaEventRecord( ws.begin, ws.stream );
    const auto grid{ static_cast< unsigned >( n ) };
    const bool switched{ free || m.fraction < 1.0 };
    // clang-format off
    if ( switched && clocked )
    {
        switched_partials_kernel< 13 ><<<grid, sample_threads, 0, ws.stream>>>( m, p0, m0, free, in_device, out_device );
    }
    else if ( switched )
    {
        switched_partials_kernel< 12 ><<<grid, sample_threads, 0, ws.stream>>>( m, p0, m0, free, in_device, out_device );
    }
    else if ( clocked )
    {
        partials_kernel< 13 ><<<grid, sample_threads, 0, ws.stream>>>( m, p0, m0, in_device, out_device );
    }
    else
    {
        partials_kernel< 12 ><<<grid, sample_threads, 0, ws.stream>>>( m, p0, m0, in_device, out_device );
    }
    // clang-format on
    cudaEventRecord( ws.end, ws.stream );
    if ( const cudaError_t e = cudaGetLastError(); e != cudaSuccess )
    {
        return failed( e, "launching the points' partials" );
    }
    if ( const cudaError_t e =
             cudaMemcpyAsync( jacobians, out_device, out_count * sizeof( double ), cudaMemcpyDeviceToHost, ws.stream );
         e != cudaSuccess )
    {
        return failed( e, "copying the partials" );
    }
    return finish( ws, "the points' partials", kernel_ms );
}

Status averaged_curvature(
    PointsWorkspace& ws, const dynamics::AveragedModel& m, double p0, double m0, bool clocked, bool free,
    const double* inputs, const double* nu, std::size_t n, double* gradients, double* hessians, float& kernel_ms )
{
    if ( n == 0 )
    {
        return {};
    }
    if ( const cudaError_t e = cudaSetDevice( ws.device ); e != cudaSuccess )
    {
        return failed( e, "cudaSetDevice" );
    }
    const std::size_t in_count{ n * inputs_size };
    const std::size_t nu_count{ n * 6 };
    const std::size_t out_count{ n * ( inputs_size + inputs_size * inputs_size ) };
    const std::size_t in_bytes{ aligned( in_count * sizeof( double ) ) };
    const std::size_t nu_bytes{ aligned( nu_count * sizeof( double ) ) };
    if ( const auto s = reserve( ws, in_bytes + nu_bytes + out_count * sizeof( double ) ); !s.ok() )
    {
        return s;
    }
    auto* base = static_cast< unsigned char* >( ws.buffer );
    auto* in_device = reinterpret_cast< double* >( base );
    auto* nu_device = reinterpret_cast< double* >( base + in_bytes );
    auto* gradients_device = reinterpret_cast< double* >( base + in_bytes + nu_bytes );
    double* hessians_device = gradients_device + n * inputs_size;
    if ( const auto s = prepare( ws, in_device, inputs, in_count, gradients_device, out_count ); !s.ok() )
    {
        return s;
    }
    if ( const cudaError_t e =
             cudaMemcpyAsync( nu_device, nu, nu_count * sizeof( double ), cudaMemcpyHostToDevice, ws.stream );
         e != cudaSuccess )
    {
        return failed( e, "copying the weights" );
    }
    cudaEventRecord( ws.begin, ws.stream );
    // One input a block (B = 1): blocks of 2 to 13 inputs measured within 15 % of it on an sm_86 device (the kernel
    // bound by its local memory, not by the inner duals computed again), and B = 13 took ptxas 22 GB.
    if ( free || m.fraction < 1.0 )
    {
        const dim3 grid{ static_cast< unsigned >( n ), clocked ? 13U : 12U };
        // clang-format off
        if ( clocked )
        {
            switched_curvature_kernel< 13 ><<<grid, sample_threads, 0, ws.stream>>>(
                m, p0, m0, free, in_device, nu_device, gradients_device, hessians_device );
        }
        else
        {
            switched_curvature_kernel< 12 ><<<grid, sample_threads, 0, ws.stream>>>(
                m, p0, m0, free, in_device, nu_device, gradients_device, hessians_device );
        }
        // clang-format on
    }
    else if ( clocked )
    {
        launch_curvature< 13, 1 >( ws, m, p0, m0, in_device, nu_device, n, gradients_device, hessians_device );
    }
    else
    {
        launch_curvature< 12, 1 >( ws, m, p0, m0, in_device, nu_device, n, gradients_device, hessians_device );
    }
    cudaEventRecord( ws.end, ws.stream );
    if ( const cudaError_t e = cudaGetLastError(); e != cudaSuccess )
    {
        return failed( e, "launching the points' curvature" );
    }
    cudaError_t e = cudaMemcpyAsync(
        gradients, gradients_device, n * inputs_size * sizeof( double ), cudaMemcpyDeviceToHost, ws.stream );
    if ( e == cudaSuccess )
    {
        e = cudaMemcpyAsync(
            hessians, hessians_device, n * inputs_size * inputs_size * sizeof( double ), cudaMemcpyDeviceToHost,
            ws.stream );
    }
    if ( e != cudaSuccess )
    {
        return failed( e, "copying the curvature" );
    }
    return finish( ws, "the points' curvature", kernel_ms );
}

} // namespace lunorbit::gpu::detail
