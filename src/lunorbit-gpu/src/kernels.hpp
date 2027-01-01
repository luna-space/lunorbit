// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The device side of lunorbit-gpu (ADR-0018), shared by kernels.cu (nvcc, C++23) and device.cpp (host compiler): tier-K
// types and the standard library only. The model's data on a device, a workspace (stream, events, buffers) and the
// node-Jacobian kernel for each local capacity (spec 0009, "Streamed pass 2").
#include <array>
#include <cstddef>
#include <cstdint>
#include <string>

#include "lunorbit/dynamics/attitude_revolution.hpp"
#include "lunorbit/dynamics/averaged.hpp"
#include "lunorbit/dynamics/dop853.hpp"
#include "lunorbit/dynamics/lobatto.hpp"
#include "lunorbit/dynamics/model.hpp"
#include "lunorbit/dynamics/sample_flight.hpp"
#include "lunorbit/dynamics/steered_flight.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/epoch.hpp"

namespace lunorbit::gpu::detail
{

using Node = dynamics::LobattoNode< time_frames::TimeScale::TDB >;

// The kernels' local capacities: dynamics::local_capacities (checked in device.cpp; that header is tier H).
inline constexpr std::array< std::size_t, 4 > capacities{ 8, 12, 16, 24 };

// The outcome of a sequence of CUDA calls: the first failure's text, empty when all succeeded.
struct Status
{
    std::string message{}; // NOLINT(readability-redundant-member-init): designated initialisers omit it

    [[nodiscard]] bool ok() const noexcept { return message.empty(); }
};

// Defined in kernels.cu.
struct DeviceData; // the model's data on a device and the ModelView over it
struct Workspace;  // a stream, two events and device buffers that grow to the largest batch

// Copies the model's data to the device (the DAF images, SPK chain tables, point pairs, terms, gravity fields and
// the Earth-orientation table). On success, out owns the copy.
Status upload( const dynamics::ModelView& host, int device, DeviceData*& out );
void release( DeviceData* data ) noexcept;
[[nodiscard]] std::size_t bytes( const DeviceData& data ) noexcept;
// The model's view over its device copy (the samples' kernel, samples.cu).
[[nodiscard]] const dynamics::ModelView& view_of( const DeviceData& data ) noexcept;
[[nodiscard]] int device_of( const DeviceData& data ) noexcept;

Status create( int device, Workspace*& out );
void release( Workspace* ws ) noexcept;

// out[i] = node_jacobian< C >( model with the parameter values p[0 .. k) seeded on columns 6 .., nodes[i] ) and
// errors[i] its error (kind Ok when out[i] is set), on the workspace's stream; kernel_ms: the kernel alone. Returns
// when the results are on the host. Instantiated for each capacity in kernels.cu. `out` is the n NodeJacobian< C >'s
// storage (3 x C doubles each, by columns): Eigen's types stay out of this boundary's templates, whose names nvcc's
// host compiler mangles and the host code's must match (GCC 14 and GCC 16 mangle Eigen's default arguments
// differently).
template< std::size_t C >
Status jacobians(
    const DeviceData& model, Workspace& ws, const double* p, std::size_t k, const Node* nodes, std::size_t n,
    double* out, dynamics::ModelError* errors, float& kernel_ms );

// The collocation's points of continuous thrust (spec 0029 increment 2; averaged.cu): a stream, two events and a buffer
// that grows to the largest batch.
struct PointsWorkspace;

Status create( int device, PointsWorkspace*& out );
void release( PointsWorkspace* ws ) noexcept;

// For n points (inputs n x 13, by points): the scaled rates' partials (n x 78, each point's 6 x 13 by rows), and nu^T
// rates' gradients (n x 13) and second partials (n x 169) with nu n x 6; the time's columns zero where not `clocked`.
// kernel_ms: the kernel alone. Returns when the results are on the host.
Status averaged_partials(
    PointsWorkspace& ws, const dynamics::AveragedModel& m, double p0, double m0, bool clocked, bool free,
    const double* inputs, std::size_t n, double* jacobians, float& kernel_ms );
Status averaged_curvature(
    PointsWorkspace& ws, const dynamics::AveragedModel& m, double p0, double m0, bool clocked, bool free,
    const double* inputs, const double* nu, std::size_t n, double* gradients, double* hessians, float& kernel_ms );

// Option 2's attitude blocks (spec 0029 increment 3; attitude.cu): a stream, two events and a buffer that grows.
struct BlocksWorkspace;

Status create( int device, BlocksWorkspace*& out );
void release( BlocksWorkspace* ws ) noexcept;

// The blocks on the host, packed: the revolutions (count, their Suns 3 each); the intervals (their revolution, their
// index, their inputs 34 each and weights 14 each); the nodes (theirs, inputs 17 and weights 3 each).
struct AttitudeBlocksIn
{
    const dynamics::AttitudeRevolution* revolutions{ nullptr };
    const double* suns{ nullptr };
    std::size_t count{ 0 };
    const std::uint32_t* interval_revolution{ nullptr };
    const std::uint32_t* interval_index{ nullptr };
    const double* interval_u{ nullptr };
    const double* interval_y{ nullptr };
    std::size_t intervals{ 0 };
    const std::uint32_t* node_revolution{ nullptr };
    const std::uint32_t* node_index{ nullptr };
    const double* node_u{ nullptr };
    const double* node_y{ nullptr };
    std::size_t nodes{ 0 };
};

// The intervals' partials (14 x 34 each) and the nodes' (3 x 17); the intervals' weighted second partials (34 x 34)
// and the nodes' (17 x 17) with their gradients (17). Returns when the results are on the host.
Status attitude_jacobians(
    BlocksWorkspace& ws, const AttitudeBlocksIn& in, double* interval_out, double* node_out, float& kernel_ms );
Status attitude_hessians(
    BlocksWorkspace& ws, const AttitudeBlocksIn& in, double* interval_out, double* node_gradients, double* node_out,
    float& kernel_ms );

// A commanded law flown by many samples (spec 0031 increment 3; samples.cu): a stream, two events and a buffer that
// grows to the largest batch.
struct SamplesWorkspace;

Status create( int device, SamplesWorkspace*& out );
void release( SamplesWorkspace* ws ) noexcept;

// A batch on the host: the model's parameter values (k), the transfer's axes q (Rotated's), dynamics::SampleBatch's
// arrays, DOP853's settings.
struct SamplesIn
{
    using Tdb = time_frames::Epoch< time_frames::TimeScale::TDB >;

    const double* p{ nullptr };
    std::size_t k{ 0 };
    Mat3d q{ Mat3d::Identity() };
    const Tdb* law_epochs{ nullptr };
    const dynamics::Costates< double >* law_values{ nullptr };
    std::size_t law_nodes{ 0 };
    const double* law_fractions{ nullptr };
    std::size_t fractions{ 0 };
    double mu{ 0.0 };
    Tdb t0{};
    const dynamics::SampleFlight* flights{ nullptr };
    std::size_t n{ 0 };
    const Tdb* switch_epochs{ nullptr };
    const dynamics::SwitchEntry* switch_entries{ nullptr };
    std::size_t entries{ 0 };
    dynamics::Dop853Settings settings{};
};

// Every sample flown by dynamics::fly_sample, a thread a sample, in the model's dynamics at p turned by q; out: n ends.
// Returns when they are on the host; kernel_ms: the kernel alone.
Status fly_batch(
    const DeviceData& model, SamplesWorkspace& ws, const SamplesIn& in,
    dynamics::SampleEnd< dynamics::ModelError >* out, float& kernel_ms );

// The samples' kernel as compiled for the device (spec 0031 test 3: recorded): a thread's local memory [bytes] (its
// stack), its registers, the most threads a block.
struct KernelResources
{
    std::size_t local_bytes{ 0 };
    int registers{ 0 };
    int max_threads{ 0 };
};

Status samples_kernel_resources( int device, KernelResources& out );

struct DeviceProperties
{
    std::string name{}; // NOLINT(readability-redundant-member-init): designated initialisers omit it
    int multiprocessors{ 0 };
    int major{ 0 };
    int minor{ 0 };
    std::size_t memory{ 0 };
};

[[nodiscard]] int device_count() noexcept;
Status properties( int device, DeviceProperties& out );

} // namespace lunorbit::gpu::detail
