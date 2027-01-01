// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Spec 0029 increments 2 and 5: the collocation's points on the GPU (DeviceAveragedPoints) against the host's threads:
// the blocks at GTO to GEO's first guess (J2 alone; J2, J3, the Sun, the Moon and eclipses; with coasts: the model's
// fraction, a free one, the zone about the Sun's line), and the transfer solved with the device's blocks against the
// host's; the blocks' times, the host's threads against the device (recorded, not
// performance claims: the development GPU's FP64 is weak, ADR-0018 item 9). Skipped without a CUDA device.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <format>
#include <numbers>
#include <print>
#include <span>
#include <utility>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/averaged.hpp"
#include "lunorbit/dynamics/host/averaged_batch.hpp"
#include "lunorbit/gpu/host/averaged.hpp"
#include "lunorbit/gpu/host/device.hpp"
#include "lunorbit/problem/host/collocation.hpp"

namespace
{

namespace dyn = lunorbit::dynamics;
namespace gpu = lunorbit::gpu;
namespace pr = lunorbit::problem;
namespace ci = lunorbit::problem::detail::collocation_impl;

constexpr double mu = 398600.4415;
constexpr double radius = 6378.137;
constexpr double deg = std::numbers::pi / 180.0;

// Spec 0028 test 23's GTO to GEO (250 x 35786 km, 6 deg; 1000 kg, 300 mN, 1600 s), 256 samples; with `rich` J3, the
// Sun, the Moon (from 2027-01-01) and eclipses.
pr::CollocationSetup gto_to_geo( std::size_t intervals, bool rich )
{
    const double rp = radius + 250.0;
    const double ra = radius + 35786.0;
    const double a = 0.5 * ( rp + ra );
    const double e = ( ra - rp ) / ( ra + rp );
    pr::TransferSetup s{
        .model = { .mu = mu, .j2 = 1.0826359e-3, .radius = radius, .thrust = 3e-4, .exhaust = 9.80665e-3 * 1600.0 },
        .target = { .a = 42164.137, .i = 0.0 },
        .nodes = 10
    };
    if ( rich )
    {
        s.model.j3 = -2.5327e-6;
        s.model.bodies = dyn::AveragedBodies{ .sun = 1.32712440018e11, .moon = 4902.800066, .epoch = 9861.5 * 86400.0 };
        s.model.eclipses = true;
    }
    const double half = std::tan( 3.0 * deg );
    const double perigee = 178.0 * deg;
    s.x0 << a * ( 1.0 - e * e ), e * std::cos( perigee ), e * std::sin( perigee ), half, 0.0, 1000.0;
    return pr::CollocationSetup{ .transfer = s, .intervals = intervals, .threads = 24 };
}

template< class F >
double milliseconds( const F& f, int repeats )
{
    const auto start = std::chrono::steady_clock::now();
    for ( int r = 0; r < repeats; ++r )
    {
        f();
    }
    return std::chrono::duration< double, std::milli >( std::chrono::steady_clock::now() - start ).count() / repeats;
}

} // namespace

// NOLINTBEGIN(readability-function-cognitive-complexity): the blocks compared, then timed
TEST_CASE( "The collocation's points on the device (spec 0029 increment 2)", "[gpu][averaged]" )
{
    if ( gpu::device_count() == 0 )
    {
        SKIP( "no CUDA device" );
    }
    auto batch = gpu::DeviceAveragedPoints::create();
    REQUIRE( batch );
    for ( const bool rich : { false, true } )
    {
        const auto setup = gto_to_geo( 72, rich );
        const auto start = pr::collocation_start( setup );
        REQUIRE( start );
        const ci::Data& d = *start->data;
        const ci::Unpacked u = ci::unpack( d, start->z );
        std::vector< dyn::AveragedState< double > > nu( d.points() );
        std::vector< dyn::AveragedPoint > points( d.points() );
        for ( std::size_t k = 0; k < d.points(); ++k )
        {
            for ( int c = 0; c < 6; ++c )
            {
                nu[k][c] = std::cos( 0.7 * static_cast< double >( k ) + 1.3 * c );
            }
            points[k] = ci::batch_point( d, u, k );
            for ( std::size_t c = 0; c < 6; ++c )
            {
                points[k].nu[c] = nu[k][static_cast< Eigen::Index >( c )];
            }
        }
        std::vector< dyn::AveragedPointPartials > partials( d.points() );
        std::vector< dyn::AveragedPointCurvature > curvature( d.points() );
        const auto& m = setup.transfer.model;
        REQUIRE( batch->partials( m, d.p0, d.m0, d.clocked(), false, points, partials ) );
        REQUIRE( batch->curvature( m, d.p0, d.m0, d.clocked(), false, points, curvature ) );
        double worst_j = 0.0;
        double worst_h = 0.0;
        double worst_g = 0.0;
        for ( std::size_t k = 0; k < d.points(); ++k )
        {
            const auto j = ci::rate_partials( d, u, k );
            const auto q = ci::rate_curvature( d, u, k, nu[k] );
            const double sj = std::max( j.cwiseAbs().maxCoeff(), 1e-300 );
            const double sh = std::max( q.hessian.cwiseAbs().maxCoeff(), 1e-300 );
            const double sg = std::max( q.gradient.cwiseAbs().maxCoeff(), 1e-300 );
            for ( int r = 0; r < 6; ++r )
            {
                for ( int c = 0; c < 13; ++c )
                {
                    worst_j = std::max(
                        worst_j,
                        std::fabs(
                            partials[k]
                                .jacobian[13 * static_cast< std::size_t >( r ) + static_cast< std::size_t >( c )] -
                            j( r, c ) ) /
                            sj );
                }
            }
            for ( int r = 0; r < 13; ++r )
            {
                worst_g = std::max(
                    worst_g, std::fabs( curvature[k].gradient[static_cast< std::size_t >( r )] - q.gradient[r] ) / sg );
                for ( int c = 0; c < 13; ++c )
                {
                    worst_h = std::max(
                        worst_h,
                        std::fabs(
                            curvature[k]
                                .hessian[13 * static_cast< std::size_t >( r ) + static_cast< std::size_t >( c )] -
                            q.hessian( r, c ) ) /
                            sh );
                }
            }
        }
        // The times: the host's points one thread and 24, the device's calls (copies included) and kernels alone.
        constexpr int repeats = 3;
        std::vector< Eigen::Matrix< double, 6, 13 > > host_j( d.points() );
        std::vector< ci::Curvature > host_h( d.points() );
        const double host_j1 = milliseconds(
            [&]
            {
                for ( std::size_t k = 0; k < d.points(); ++k )
                {
                    host_j[k] = ci::rate_partials( d, u, k );
                }
            },
            repeats );
        const double host_j24 = milliseconds(
            [&]
            { ci::for_points( d.points(), 24, [&]( std::size_t k ) { host_j[k] = ci::rate_partials( d, u, k ); } ); },
            repeats );
        const double host_h1 = milliseconds(
            [&]
            {
                for ( std::size_t k = 0; k < d.points(); ++k )
                {
                    host_h[k] = ci::rate_curvature( d, u, k, nu[k] );
                }
            },
            repeats );
        const double host_h24 = milliseconds(
            [&]
            {
                ci::for_points(
                    d.points(), 24, [&]( std::size_t k ) { host_h[k] = ci::rate_curvature( d, u, k, nu[k] ); } );
            },
            repeats );
        batch->reset_stats();
        for ( int r = 0; r < repeats; ++r )
        {
            REQUIRE( batch->partials( m, d.p0, d.m0, d.clocked(), false, points, partials ) );
            REQUIRE( batch->curvature( m, d.p0, d.m0, d.clocked(), false, points, curvature ) );
        }
        const auto& pj = batch->partials_stats();
        const auto& ph = batch->curvature_stats();
        std::println(
            "device points ({}, {} points, {} samples): the partials within {:.1e}, the gradient {:.1e}, the Hessian "
            "{:.1e}; the partials: host {:.1f} ms (1 thread), {:.1f} ms (24), device {:.1f} ms ({:.1f} ms kernel); the "
            "curvature: host {:.1f} ms (1 thread), {:.1f} ms (24), device {:.1f} ms ({:.1f} ms kernel)",
            rich ? "J2, J3, the Sun, the Moon, eclipses" : "J2", d.points(), m.samples, worst_j, worst_g, worst_h,
            host_j1, host_j24, pj.total_ms / repeats, pj.kernel_ms / repeats, host_h1, host_h24, ph.total_ms / repeats,
            ph.kernel_ms / repeats );
        CHECK( worst_j < 1e-11 );
        CHECK( worst_g < 1e-11 );
        CHECK( worst_h < 1e-11 );
    }
}

// NOLINTEND(readability-function-cognitive-complexity)

TEST_CASE( "GTO to GEO solved with the device's blocks (spec 0029 increment 2)", "[gpu][averaged]" )
{
    if ( gpu::device_count() == 0 )
    {
        SKIP( "no CUDA device" );
    }
    auto batch = gpu::DeviceAveragedPoints::create();
    REQUIRE( batch );
    for ( const bool rich : { false, true } )
    {
        auto setup = gto_to_geo( 72, rich );
        const auto clock = std::chrono::steady_clock::now();
        const auto host = pr::collocated_transfer( setup );
        const double host_s = std::chrono::duration< double >( std::chrono::steady_clock::now() - clock ).count();
        REQUIRE( host );
        setup.batch = &*batch;
        batch->reset_stats();
        const auto again = std::chrono::steady_clock::now();
        const auto device = pr::collocated_transfer( setup );
        const double device_s = std::chrono::duration< double >( std::chrono::steady_clock::now() - again ).count();
        INFO( ( device ? std::string{} : device.error().message ) );
        REQUIRE( device );
        const double days = host->outcome.duration / 86400.0;
        std::println(
            "device solve ({}): host {} iterations, {:.3f} days, {:.2f} s (24 threads); device {} iterations, {:.3f} "
            "days, {:.2f} s ({:.2f} s in the partials' calls, {:.2f} s in the curvature's); the durations {:.1e} apart",
            rich ? "J2, J3, the Sun, the Moon, eclipses" : "J2", host->sqp.iterations, days, host_s,
            device->sqp.iterations, device->outcome.duration / 86400.0, device_s,
            batch->partials_stats().total_ms / 1000.0, batch->curvature_stats().total_ms / 1000.0,
            std::fabs( device->outcome.duration - host->outcome.duration ) / host->outcome.duration );
        CHECK( host->sqp.converged );
        CHECK( device->sqp.converged );
        CHECK( std::fabs( device->outcome.duration - host->outcome.duration ) < 1e-8 * host->outcome.duration );
    }
}

namespace
{

// Spec 0029 increment 5: GTO to GEO with coasts: the model's fraction 0.8 (the fastest), with `zone` the engine off
// within 10 deg of the Sun's line; or, `free`, the least propellant in 160 days, a fraction per node.
pr::CollocationSetup coasting( std::size_t intervals, bool free, bool zone )
{
    auto setup = gto_to_geo( intervals, true );
    auto& t = setup.transfer;
    if ( free )
    {
        t.duration = 160.0 * 86400.0;
        t.fraction = pr::FractionForm::PerNode;
    }
    else
    {
        t.model.fraction = 0.8;
    }
    if ( zone )
    {
        t.model.sun_exclusion = 10.0 * deg;
    }
    return setup;
}

// The device's blocks against the host's at the setup's first guess: the partials', the gradient's and the Hessian's
// largest differences relative to each block's largest entry.
std::array< double, 3 > block_differences( gpu::DeviceAveragedPoints& batch, const pr::CollocationSetup& setup )
{
    const auto start = pr::collocation_start( setup );
    REQUIRE( start );
    const ci::Data& d = *start->data;
    const ci::Unpacked u = ci::unpack( d, start->z );
    const bool free = !u.phi.empty();
    std::vector< dyn::AveragedState< double > > nu( d.points() );
    std::vector< dyn::AveragedPoint > points( d.points() );
    for ( std::size_t k = 0; k < d.points(); ++k )
    {
        points[k] = ci::batch_point( d, u, k );
        for ( int c = 0; c < 6; ++c )
        {
            nu[k][c] = std::cos( 0.7 * static_cast< double >( k ) + 1.3 * c );
            points[k].nu[static_cast< std::size_t >( c )] = nu[k][c];
        }
    }
    std::vector< dyn::AveragedPointPartials > partials( d.points() );
    std::vector< dyn::AveragedPointCurvature > curvature( d.points() );
    const auto& m = setup.transfer.model;
    REQUIRE( batch.partials( m, d.p0, d.m0, d.clocked(), free, points, partials ) );
    REQUIRE( batch.curvature( m, d.p0, d.m0, d.clocked(), free, points, curvature ) );
    std::array< double, 3 > worst{ 0.0, 0.0, 0.0 };
    for ( std::size_t k = 0; k < d.points(); ++k )
    {
        const auto j = ci::rate_partials( d, u, k );
        const auto q = ci::rate_curvature( d, u, k, nu[k] );
        const double sj = std::max( j.cwiseAbs().maxCoeff(), 1e-300 );
        const double sg = std::max( q.gradient.cwiseAbs().maxCoeff(), 1e-300 );
        const double sh = std::max( q.hessian.cwiseAbs().maxCoeff(), 1e-300 );
        for ( int r = 0; r < 13; ++r )
        {
            const auto rr = static_cast< std::size_t >( r );
            for ( int c = 0; c < 13; ++c )
            {
                const auto cc = static_cast< std::size_t >( c );
                if ( r < 6 )
                {
                    worst[0] = std::max( worst[0], std::fabs( partials[k].jacobian[13 * rr + cc] - j( r, c ) ) / sj );
                }
                worst[2] =
                    std::max( worst[2], std::fabs( curvature[k].hessian[13 * rr + cc] - q.hessian( r, c ) ) / sh );
            }
            worst[1] = std::max( worst[1], std::fabs( curvature[k].gradient[rr] - q.gradient[r] ) / sg );
        }
    }
    return worst;
}

} // namespace

TEST_CASE( "The collocation's points with coasts on the device (spec 0029 increment 5)", "[gpu][averaged]" )
{
    if ( gpu::device_count() == 0 )
    {
        SKIP( "no CUDA device" );
    }
    auto batch = gpu::DeviceAveragedPoints::create();
    REQUIRE( batch );
    for ( const auto& [free, zone] : { std::pair{ false, false }, std::pair{ false, true }, std::pair{ true, false } } )
    {
        const auto worst = block_differences( *batch, coasting( 36, free, zone ) );
        std::println(
            "device points with coasts ({}{}): the partials within {:.1e}, the gradient {:.1e}, the Hessian {:.1e}",
            free ? "a free fraction" : "the model's fraction 0.8", zone ? ", the zone about the Sun" : "", worst[0],
            worst[1], worst[2] );
        CHECK( worst[0] < 1e-10 );
        CHECK( worst[1] < 1e-10 );
        CHECK( worst[2] < 1e-10 );
    }
}

namespace
{

// Spec 0028 test 32's raise with coasts (500 km at 53 deg to 1000 km at 53.1 deg; 150 kg, 15 mN, 1500 s; J2; 128
// samples; the model's fraction 0.8 at the nodes): the fastest, or with `duration` the least propellant in it, a
// fraction per node within 0.5 to 0.95.
pr::CollocationSetup raise_with_coasts( double duration )
{
    const double t = std::tan( 26.5 * deg );
    pr::TransferSetup s{ .model = { .mu = mu,
                                    .j2 = 1.0826359e-3,
                                    .radius = radius,
                                    .thrust = 1.5e-5,
                                    .exhaust = 9.80665e-3 * 1500.0,
                                    .samples = 128 },
                         .target = { .a = radius + 1000.0, .i = 53.1 * deg },
                         .nodes = 10 };
    s.model.fraction = 0.8;
    s.x0 << radius + 500.0, 0.0, 0.0, t * std::cos( 30.0 * deg ), t * std::sin( 30.0 * deg ), 150.0;
    if ( duration > 0.0 )
    {
        s.duration = duration;
        s.fraction = pr::FractionForm::PerNode;
        s.fraction_min = 0.5;
        s.fraction_max = 0.95;
    }
    return pr::CollocationSetup{ .transfer = s, .intervals = 36, .threads = 24 };
}

} // namespace

TEST_CASE( "A raise with coasts solved with the device's blocks (spec 0029 increment 5)", "[gpu][averaged]" )
{
    if ( gpu::device_count() == 0 )
    {
        SKIP( "no CUDA device" );
    }
    auto batch = gpu::DeviceAveragedPoints::create();
    REQUIRE( batch );
    double fastest = 0.0;
    for ( const bool free : { false, true } )
    {
        auto setup = raise_with_coasts( free ? 1.1 * fastest : 0.0 );
        const auto host = pr::collocated_transfer( setup );
        REQUIRE( host );
        setup.batch = &*batch;
        const auto device = pr::collocated_transfer( setup );
        INFO( ( device ? std::string{} : device.error().message ) );
        REQUIRE( device );
        std::println(
            "device solve with coasts ({}): host {} iterations, {:.4f} days, {:.6f} kg; device {} iterations, "
            "{:.4f} days, {:.6f} kg",
            free ? "the least propellant in 1.1 times, a fraction per node" : "the fastest at 80 %",
            host->sqp.iterations, host->outcome.duration / 86400.0, host->outcome.propellant, device->sqp.iterations,
            device->outcome.duration / 86400.0, device->outcome.propellant );
        CHECK( host->sqp.converged );
        CHECK( device->sqp.converged );
        CHECK( std::fabs( device->outcome.duration - host->outcome.duration ) < 1e-8 * host->outcome.duration );
        CHECK( std::fabs( device->outcome.propellant - host->outcome.propellant ) < 1e-8 * host->outcome.propellant );
        fastest = host->outcome.duration;
    }
}
