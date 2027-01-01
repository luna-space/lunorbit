// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Spec 0031 increment 3: a commanded law's samples as a batch (problem::sample_batch) flown on the host's threads
// (dynamics::HostSampleFlights, each dynamics::fly_sample): every sample's end flown_transfer's to the bit, with
// coasts and the shadow's contacts and without them (acceptance test 2's measure on the batch's path).

#include <cmath>
#include <cstddef>
#include <numbers>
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
#include "lunorbit/problem/host/collocation.hpp"
#include "lunorbit/problem/host/samples.hpp"
#include "lunorbit/problem/host/transfer.hpp"
#include "lunorbit/time_frames/host/epoch_text.hpp"

namespace lunorbit_unity_id
{

namespace dyn = lunorbit::dynamics;
namespace pr = lunorbit::problem;
namespace tf = lunorbit::time_frames;
using Tdb = tf::Epoch< tf::TimeScale::TDB >;

namespace
{

constexpr double mu = 398600.4415;
constexpr double deg = std::numbers::pi / 180.0;
constexpr double radius = 6378.137;
constexpr double earth_j2 = 1.0826359e-3;
constexpr double mass = 150.0; // kg

Tdb flight_start()
{
    return tf::parse_epoch< tf::TimeScale::TDB >( "2026-01-02T00:00:00 TDB" ).value();
}

// J2, and with `shadow` the Sun's radiation pressure on a negligible area with the Earth its occulter (DE432s's Sun):
// its contacts end the steps and its shadow factor switches the flight's thrust (spec 0028 (76)).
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

// The test's small raise (500 km to 501.2 km, 53 deg to 53.0005 deg, the node at 30 deg; 150 kg, 15 mN, 1500 s): at
// 80 % of each revolution with the engine off in the shadow, or on throughout.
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

// Every sample's end through the batch against flown_transfer's, bitwise; the steps and the evaluations the same.
void check_batch( bool coasts )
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
    lunorbit::Vec6d nudge;
    nudge << 0.001, -0.0005, 0.0002, 1e-6, -2e-7, 5e-7;
    const std::vector< pr::FlightSample > samples{
        { .x0 = start->x, .mass = mass },
        { .x0 = start->x + nudge,
          .mass = mass - 0.1,
          .spacecraft = { .thrust = 1.01, .exhaust = 0.99, .pointing = lunorbit::Vec3d{ 0.001, -0.002, 0.0005 } } },
        { .x0 = start->x - nudge, .mass = mass + 0.05, .spacecraft = { .thrust = 0.995 }, .until = 0.5 * duration },
        { .x0 = start->x, .mass = mass, .until = 2.0 * duration }, // refused: its cut after the law's end
    };
    const dyn::EquinoctialMeanOptions options{ .integration = dyn::Options{ .rtol = 1e-11, .atol = 1e-11 } };
    const auto batch = pr::sample_batch( model, s, design->nodes, duration, flight_start(), samples, {}, 2 );
    REQUIRE( batch );
    REQUIRE( batch->batch.flights.size() == samples.size() );
    CHECK( ( batch->batch.switch_entries.empty() ) == !coasts );
    std::vector< dyn::SampleOutcome > ends( samples.size() );
    dyn::HostSampleFlights host{ model, 3 };
    REQUIRE( host.fly( batch->batch, q, dyn::dop853_settings( options.integration ), ends ) );
    for ( std::size_t k = 0; k < samples.size(); ++k )
    {
        const pr::FlightSample& sample = samples[k];
        const auto alone = pr::flown_transfer(
            turned, pr::sample_setup( s, sample ), design->nodes, duration, flight_start(), sample.x0, options, {},
            sample.until );
        if ( k == 3 )
        {
            CHECK( !alone );
            CHECK( batch->refused[k].has_value() );
            continue;
        }
        REQUIRE( alone );
        CHECK( !batch->refused[k].has_value() );
        CHECK( ends[k].error.status == dyn::IntegrationStatus::Ok );
        CHECK( ( ends[k].x.array() == alone->end.array() ).all() );
        CHECK( ends[k].steps == alone->steps );
        CHECK( batch->masses[k] == alone->end_mass );
        CHECK( ends[k].evaluations == alone->evaluations );
    }
    // Their spacecraft and starts make them differ; the threads do not.
    CHECK( ( ends[1].x - ends[0].x ).norm() > 1e-3 );
    std::vector< dyn::SampleOutcome > alone_thread( samples.size() );
    dyn::HostSampleFlights one{ model, 1 };
    REQUIRE( one.fly( batch->batch, q, dyn::dop853_settings( options.integration ), alone_thread ) );
    for ( std::size_t k = 0; k < samples.size(); ++k )
    {
        CHECK( ( alone_thread[k].x.array() == ends[k].x.array() ).all() );
    }
    // The batch's size and its ends' must agree.
    std::vector< dyn::SampleOutcome > short_of( samples.size() - 1 );
    CHECK( !host.fly( batch->batch, q, dyn::dop853_settings( options.integration ), short_of ) );
}

} // namespace

TEST_CASE( "The host's batch is flown_transfer, bitwise, with coasts and the shadow (spec 0031)", "[problem][samples]" )
{
    check_batch( true );
}

TEST_CASE( "The host's batch is flown_transfer, bitwise, thrust on throughout (spec 0031)", "[problem][samples]" )
{
    check_batch( false );
}

} // namespace lunorbit_unity_id
