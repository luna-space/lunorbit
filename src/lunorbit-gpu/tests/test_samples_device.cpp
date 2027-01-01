// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Spec 0031 increment 3, acceptance test 3: a commanded law flown by many samples on the device (DeviceSamples) against
// the host's batch (HostSampleFlights): the test's small raise with coasts and the Earth's shadow, and on throughout in
// J2. Where the device's elementary functions round as the host's the ends are the same bits (J2 on throughout);
// where they do not (the shadow), the steps about the contacts move and the two flights differ by DOP853's own error,
// so each is measured against the host's flight 100 times tighter: the device's no worse than the host's. The kernel's
// stack and registers and the times recorded (not performance claims: the development GPU's FP64 is weak, ADR-0018
// item 9). Skipped without a CUDA device.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <memory>
#include <numbers>
#include <print>
#include <random>
#include <vector>

#include <Eigen/Geometry>
#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/averaged.hpp"
#include "lunorbit/dynamics/host/averaged.hpp"
#include "lunorbit/dynamics/host/equinoctial_means.hpp"
#include "lunorbit/dynamics/host/integrate.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/sample_batch.hpp"
#include "lunorbit/dynamics/sample_flight.hpp"
#include "lunorbit/dynamics/steered_flight.hpp"
#include "lunorbit/gpu/host/device.hpp"
#include "lunorbit/gpu/host/samples.hpp"
#include "lunorbit/problem/host/collocation.hpp"
#include "lunorbit/problem/host/samples.hpp"
#include "lunorbit/problem/host/transfer.hpp"
#include "lunorbit/time_frames/host/epoch_text.hpp"

namespace
{

namespace dyn = lunorbit::dynamics;
namespace gpu = lunorbit::gpu;
namespace pr = lunorbit::problem;
namespace tf = lunorbit::time_frames;
using Tdb = tf::Epoch< tf::TimeScale::TDB >;

constexpr double mu = 398600.4415;
constexpr double deg = std::numbers::pi / 180.0;
constexpr double radius = 6378.137;
constexpr double earth_j2 = 1.0826359e-3;
constexpr double mass = 150.0; // kg

Tdb flight_start()
{
    return tf::parse_epoch< tf::TimeScale::TDB >( "2026-01-02T00:00:00 TDB" ).value();
}

// As the problem's test (test_samples.cpp): J2, and with `shadow` DE432s's Sun's radiation pressure on a negligible
// area with the Earth its occulter.
dyn::Model flight_model( bool shadow )
{
    const dyn::BodyDescription earth{ .name = "Earth",
                                      .naif_id = 399,
                                      .gm = mu,
                                      .radius = radius,
                                      .j2 = earth_j2,
                                      .shape =
                                          dyn::ShapeDescription{ .equatorial_radius = radius, .flattening = 0.0 } };
    dyn::ModelDescription d;
    d.bodies = { earth };
    d.dynamics = { .name = "flight",
                   .center = "Earth",
                   .forces = { dyn::PointMass{ .body = "Earth" }, dyn::ZonalJ2{ .body = "Earth" } } };
    if ( shadow )
    {
        const dyn::BodyDescription sun{ .name = "Sun",
                                        .naif_id = 10,
                                        .gm = 132712440041.93938,
                                        .shape =
                                            dyn::ShapeDescription{ .equatorial_radius = 695700.0, .flattening = 0.0 } };
        d.ephemerides = { LUNORBIT_DE432S_PATH };
        d.parameters = { { .name = "Cr", .value = 1.0 } };
        d.bodies = { earth, sun };
        d.dynamics.span = dyn::SpanDescription{ .start = flight_start() - tf::Duration::from_days( 1 ),
                                                .end = flight_start() + tf::Duration::from_days( 5 ) };
        d.dynamics.forces = {
            dyn::PointMass{ .body = "Earth" }, dyn::ZonalJ2{ .body = "Earth" },
            dyn::SolarRadiationPressure{
                .body = "Sun", .scale = "Cr", .area = 1e-12, .mass = mass, .cr = 1.0, .occulters = { "Earth" } }
        };
    }
    return dyn::build( std::move( d ) ).value();
}

pr::TransferSetup small_raise( bool coasts )
{
    pr::TransferSetup s{ .model = { .mu = mu,
                                    .j2 = earth_j2,
                                    .radius = radius,
                                    .thrust = 1.5e-5,
                                    .exhaust = 9.80665e-3 * 1500.0,
                                    .samples = 32 },
                         .target = { .a = radius + 501.2, .i = 53.0005 * deg },
                         .nodes = 2 };
    if ( coasts )
    {
        s.model.fraction = 0.8;
        s.model.eclipses = true;
        s.model.bodies = dyn::AveragedBodies{ .epoch = ( flight_start() - dyn::j2000() ).to_seconds() };
    }
    const double t = std::tan( 53.0 * deg / 2.0 );
    s.x0 << radius + 500.0, 0.0, 0.0, t * std::cos( 30.0 * deg ), t * std::sin( 30.0 * deg ), mass;
    return s;
}

// `n` samples about the design's start: 100 m and 0.1 m/s in each axis, 0.1 kg, 1 % of thrust and exhaust velocity,
// 1 mrad of pointing (spec 0031 (1)), every fourth one cut at a share of the law.
std::vector< pr::FlightSample > drawn( const lunorbit::Vec6d& start, std::size_t n, double duration )
{
    std::mt19937_64 rng{ 31 };
    std::normal_distribution< double > normal{ 0.0, 1.0 };
    std::vector< pr::FlightSample > out( n );
    for ( std::size_t k = 0; k < n; ++k )
    {
        pr::FlightSample& s = out[k];
        s.x0 = start;
        for ( int j = 0; j < 3; ++j )
        {
            s.x0[j] += 0.1 * normal( rng );
            s.x0[3 + j] += 1e-4 * normal( rng );
        }
        s.mass = mass + 0.1 * normal( rng );
        s.spacecraft = { .thrust = 1.0 + 0.01 * normal( rng ),
                         .exhaust = 1.0 + 0.01 * normal( rng ),
                         .pointing =
                             lunorbit::Vec3d{ 1e-3 * normal( rng ), 1e-3 * normal( rng ), 1e-3 * normal( rng ) } };
        s.until =
            k % 4 == 3 ? duration * ( 0.25 + 0.5 * static_cast< double >( k ) / static_cast< double >( n ) ) : 0.0;
    }
    return out;
}

void device_against_host( bool coasts, std::size_t n )
{
    const dyn::Model model = flight_model( coasts );
    const pr::TransferSetup s = small_raise( coasts );
    const auto design = pr::collocated_transfer( pr::CollocationSetup{ .transfer = s, .intervals = 4 } );
    REQUIRE( design );
    const double duration = design->outcome.duration;
    const lunorbit::Mat3d q =
        ( Eigen::AngleAxisd( 0.3, lunorbit::Vec3d::UnitX() ) * Eigen::AngleAxisd( -0.2, lunorbit::Vec3d::UnitZ() ) )
            .toRotationMatrix();
    const auto f = model.dynamics();
    const dyn::Rotated< decltype( f ) > turned{ .f = &f, .q = q };
    const auto start =
        dyn::coasting_state( turned, flight_start(), lunorbit::Vec< double, 5 >{ s.x0.head< 5 >() }, 0.0, mu );
    REQUIRE( start );
    const auto samples = drawn( start->x, n, duration );
    const auto batch = pr::sample_batch( model, s, design->nodes, duration, flight_start(), samples );
    REQUIRE( batch );
    const dyn::Dop853Settings settings = dyn::dop853_settings( dyn::Options{ .rtol = 1e-11, .atol = 1e-11 } );

    std::vector< dyn::SampleOutcome > host( n );
    dyn::HostSampleFlights threads{ model, 24 };
    const auto host_start = std::chrono::steady_clock::now();
    REQUIRE( threads.fly( batch->batch, q, settings, host ) );
    const double host_ms =
        std::chrono::duration< double, std::milli >( std::chrono::steady_clock::now() - host_start ).count();
    std::vector< dyn::SampleOutcome > tight( n );
    REQUIRE(
        threads.fly( batch->batch, q, dyn::dop853_settings( dyn::Options{ .rtol = 1e-13, .atol = 1e-13 } ), tight ) );

    const auto uploaded = gpu::DeviceModel::upload( model );
    REQUIRE( uploaded );
    auto flights = gpu::DeviceSamples::create( *uploaded );
    REQUIRE( flights );
    std::vector< dyn::SampleOutcome > device( n );
    REQUIRE( flights->fly( batch->batch, q, settings, device ) );

    // Each end's distance from another, position and velocity apart, over their size; the worst over the samples.
    const auto apart = [&]( const std::vector< dyn::SampleOutcome >& a, const std::vector< dyn::SampleOutcome >& b )
    {
        double worst = 0.0;
        for ( std::size_t k = 0; k < n; ++k )
        {
            const lunorbit::Vec6d d = a[k].x - b[k].x;
            worst = std::max(
                { worst, d.head< 3 >().norm() / b[k].x.head< 3 >().norm(),
                  d.tail< 3 >().norm() / b[k].x.tail< 3 >().norm() } );
        }
        return worst;
    };
    std::int64_t step_difference = 0;
    std::int64_t steps = 0;
    std::size_t same = 0;
    for ( std::size_t k = 0; k < n; ++k )
    {
        REQUIRE( host[k].error.status == dyn::IntegrationStatus::Ok );
        REQUIRE( device[k].error.status == dyn::IntegrationStatus::Ok );
        REQUIRE( tight[k].error.status == dyn::IntegrationStatus::Ok );
        step_difference = std::max( step_difference, std::abs( device[k].steps - host[k].steps ) );
        steps += host[k].steps;
        same += ( device[k].x.array() == host[k].x.array() ).all() ? 1U : 0U;
    }
    const double device_host = apart( device, host );
    const double host_error = apart( host, tight );
    const double device_error = apart( device, tight );
    const auto resources = flights->resources();
    REQUIRE( resources );
    std::println(
        "spec 0031 test 3 ({}): {} samples of {:.2f} h, {} steps a sample on average; the device against the host: "
        "{:.1e} of the state's size at worst, {} of {} the same bits, steps apart at most {}; against the flight at "
        "rtol 1e-13: the host {:.1e}, the device {:.1e}; the kernel {:.0f} ms ({:.0f} ms in all), the host's 24 "
        "threads {:.0f} ms; a thread's stack {} bytes, {} registers",
        coasts ? "coasts and the shadow" : "on throughout, J2", n, duration / 3600.0,
        steps / static_cast< std::int64_t >( n ), device_host, same, n, step_difference, host_error, device_error,
        flights->stats().kernel_ms, flights->stats().total_ms, host_ms, resources->local_bytes, resources->registers );
    if ( coasts )
    {
        CHECK( device_error < 2.0 * host_error + 1e-12 );
    }
    else
    {
        CHECK( same == n );
    }
}

} // namespace

TEST_CASE( "Many samples on the device against the host's batch (spec 0031 test 3)", "[gpu][samples]" )
{
    if ( gpu::device_count() == 0 )
    {
        SKIP( "no CUDA device" );
    }
    SECTION( "coasts and the Earth's shadow" )
    {
        device_against_host( true, 128 );
    }
    SECTION( "on throughout, J2" )
    {
        device_against_host( false, 64 );
    }
}
