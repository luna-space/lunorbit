// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Spec 0029 increment 3: option 2's attitude blocks on the GPU (DeviceAttitudeBlocks) against the host's threads: the
// joint problem's Jacobian and Hessian on GTO to GEO, the joint solve with the device's blocks, and (hidden) the
// evaluations' times at the benchmark's size, 121 points of 256 nodes (recorded, not performance claims: the
// development GPU's FP64 is weak, ADR-0018 item 9). Skipped without a CUDA device.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <numbers>
#include <print>
#include <string>

#include <Eigen/Core>
#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/low_precision_bodies.hpp"
#include "lunorbit/gpu/host/attitude.hpp"
#include "lunorbit/gpu/host/device.hpp"
#include "lunorbit/problem/host/attitude_transfer.hpp"
#include "lunorbit/problem/host/collocation.hpp"

namespace
{

namespace gpu = lunorbit::gpu;
namespace pr = lunorbit::problem;

constexpr double mu = 398600.4415;
constexpr double radius = 6378.137;
constexpr double deg = std::numbers::pi / 180.0;

// Spec 0029 tests 6 and 7's GTO to GEO: K nodes, N intervals, each point's revolution in M; the slow body.
pr::AttitudeTransferSetup gto_to_geo( std::size_t nodes, std::size_t intervals, std::size_t revolution )
{
    const double rp = radius + 250.0;
    const double ra = radius + 35786.0;
    const double a = 0.5 * ( rp + ra );
    const double e = ( ra - rp ) / ( ra + rp );
    pr::TransferSetup s{ .model = { .mu = mu,
                                    .j2 = 1.0826359e-3,
                                    .radius = radius,
                                    .thrust = 3e-4,
                                    .exhaust = 9.80665e-3 * 1600.0,
                                    .samples = 64 },
                         .target = { .a = 42164.137, .i = 0.0 },
                         .nodes = nodes };
    const double half = std::tan( 3.0 * deg );
    const double perigee = 178.0 * deg;
    s.x0 << a * ( 1.0 - e * e ), e * std::cos( perigee ), e * std::sin( perigee ), half, 0.0, 1000.0;
    const double epoch = 9861.5 * 86400.0;
    return pr::AttitudeTransferSetup{
        .transfer = pr::CollocationSetup{ .transfer = s, .intervals = intervals, .threads = 24 },
        .intervals = revolution,
        .limits = pr::AttitudeLimits{ .rate = 0.04 * deg, .acceleration = 1e-4 * deg },
        .sun = lunorbit::Vec3d{ lunorbit::dynamics::low_precision_sun( epoch / ( 86400.0 * 36525.0 ) ) }
    };
}

template< class F >
double seconds( const F& f )
{
    const auto start = std::chrono::steady_clock::now();
    f();
    return std::chrono::duration< double >( std::chrono::steady_clock::now() - start ).count();
}

double relative( const lunorbit::problem::SparseMatrix& a, const lunorbit::problem::SparseMatrix& b )
{
    const lunorbit::problem::SparseMatrix d = a - b;
    double worst = 0.0;
    for ( Eigen::Index k = 0; k < d.outerSize(); ++k )
    {
        for ( lunorbit::problem::SparseMatrix::InnerIterator it( d, k ); it; ++it )
        {
            worst = std::max( worst, std::fabs( it.value() ) );
        }
    }
    double size = 0.0;
    for ( Eigen::Index k = 0; k < a.outerSize(); ++k )
    {
        for ( lunorbit::problem::SparseMatrix::InnerIterator it( a, k ); it; ++it )
        {
            size = std::max( size, std::fabs( it.value() ) );
        }
    }
    return worst / size;
}

// The joint problem with and without the device's blocks at s's first guess, moved off it; their Jacobians' and
// Hessians' largest difference and their times.
void compare( pr::AttitudeTransferSetup s, gpu::DeviceAttitudeBlocks& batch, const char* label, double tolerance )
{
    const auto alone = pr::collocated_transfer( s.transfer );
    REQUIRE( alone );
    const auto host = pr::attitude_transfer_problem( s, *alone );
    REQUIRE( host );
    s.batch = &batch;
    const auto device = pr::attitude_transfer_problem( s, *alone );
    REQUIRE( device );
    Eigen::VectorXd z = host->z;
    for ( Eigen::Index k = 0; k < z.size(); ++k )
    {
        z[k] += 1e-5 * std::max( 1.0, std::fabs( z[k] ) ) * std::sin( 1.3 * static_cast< double >( k ) );
    }
    Eigen::VectorXd y( static_cast< Eigen::Index >( host->problem.constraints.size() ) );
    for ( Eigen::Index i = 0; i < y.size(); ++i )
    {
        y[i] = 1e-3 * std::cos( 0.9 * static_cast< double >( i ) );
    }
    std::expected< lunorbit::problem::SparseEvaluation, lunorbit::Error > jh = std::unexpected{ lunorbit::Error{} };
    std::expected< lunorbit::problem::SparseEvaluation, lunorbit::Error > jd = std::unexpected{ lunorbit::Error{} };
    std::expected< lunorbit::problem::SparseMatrix, lunorbit::Error > hh = std::unexpected{ lunorbit::Error{} };
    std::expected< lunorbit::problem::SparseMatrix, lunorbit::Error > hd = std::unexpected{ lunorbit::Error{} };
    const double tjh = seconds( [&] { jh = host->problem.derivatives( z ); } );
    const double thh = seconds( [&] { hh = host->problem.hessian( z, 0.7, y ); } );
    batch.reset_stats();
    const double tjd = seconds( [&] { jd = device->problem.derivatives( z ); } );
    const double thd = seconds( [&] { hd = device->problem.hessian( z, 0.7, y ); } );
    INFO( ( jd ? std::string{} : jd.error().message ) );
    REQUIRE( jh );
    REQUIRE( jd );
    REQUIRE( hh );
    REQUIRE( hd );
    const double dj = relative( jh->jacobian, jd->jacobian );
    const double dh = relative( *hh, *hd );
    std::println(
        "{}: {} unknowns; the device's Jacobian within {:.1e}, Hessian {:.1e}; the Jacobian host {:.2f} s (24 "
        "threads), "
        "device {:.2f} s ({:.2f} s its call, {:.2f} s kernels); the Hessian host {:.2f} s, device {:.2f} s ({:.2f} s "
        "its "
        "call, {:.2f} s kernels)",
        label, z.size(), dj, dh, tjh, tjd, batch.jacobian_stats().total_ms / 1000.0,
        batch.jacobian_stats().kernel_ms / 1000.0, thh, thd, batch.hessian_stats().total_ms / 1000.0,
        batch.hessian_stats().kernel_ms / 1000.0 );
    CHECK( dj < tolerance );
    CHECK( dh < tolerance );
}

} // namespace

TEST_CASE( "Option 2's attitude blocks on the device (spec 0029 increment 3)", "[gpu][attitude]" )
{
    if ( gpu::device_count() == 0 )
    {
        SKIP( "no CUDA device" );
    }
    auto batch = gpu::DeviceAttitudeBlocks::create();
    REQUIRE( batch );
    compare( gto_to_geo( 10, 36, 16 ), *batch, "the attitude blocks (73 points, M 16)", 1e-12 );
    // The joint solve with the device's blocks: the host's (test 5's transfer, small for the Debug build).
    auto s = gto_to_geo( 4, 6, 8 );
    const auto host = pr::attitude_transfer( s );
    REQUIRE( host );
    s.batch = &*batch;
    const auto device = pr::attitude_transfer( s );
    INFO( ( device ? std::string{} : device.error().message ) );
    REQUIRE( device );
    std::println(
        "the joint solve: host {} iterations, {:.4f} days; device {} iterations, {:.4f} days", host->sqp.iterations,
        host->transfer.outcome.duration / 86400.0, device->sqp.iterations,
        device->transfer.outcome.duration / 86400.0 );
    CHECK( device->sqp.converged );
    CHECK(
        std::fabs( device->transfer.outcome.duration - host->transfer.outcome.duration ) <
        1e-9 * host->transfer.outcome.duration );
}

TEST_CASE( "Option 2's attitude blocks on the device: the benchmark's size (spec 0029)", "[gpu][attitude][.]" )
{
    if ( gpu::device_count() == 0 )
    {
        SKIP( "no CUDA device" );
    }
    auto batch = gpu::DeviceAttitudeBlocks::create();
    REQUIRE( batch );
    const char* m = std::getenv( "LUNORBIT_ATTITUDE_M" ); // NOLINT(concurrency-mt-unsafe): read once, no threads yet
    compare(
        gto_to_geo( 11, 60, m != nullptr ? std::stoul( m ) : 128 ), *batch, "the benchmark's blocks (121 points)",
        1e-12 );
}
