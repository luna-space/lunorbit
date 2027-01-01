// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// A trajectory's partials with every dynamics' nodes on the device (spec 0032 increment 3.7 (b)): the flight's batch
// a device's node-Jacobian batch unturned, against the host's batch; skipped without a device.
#include <algorithm>
#include <cstddef>
#include <expected>
#include <format>
#include <memory>
#include <numbers>
#include <print>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <Eigen/Core>
#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/state_jacobians.hpp"
#include "lunorbit/dynamics/host/trajectory_description.hpp"
#include "lunorbit/dynamics/host/trajectory_flight.hpp"
#include "lunorbit/dynamics/host/trajectory_variables.hpp"
#include "lunorbit/dynamics/host/universe.hpp"
#include "lunorbit/dynamics/host/universe_config.hpp"
#include "lunorbit/gpu/host/device.hpp"
#include "lunorbit/host/config/adjustable.hpp"
#include "lunorbit/host/config/scalars.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/config.hpp"

namespace
{

namespace dyn = lunorbit::dynamics;
namespace gpu = lunorbit::gpu;
namespace cfg = lunorbit::config;
using Tdb = lunorbit::time_frames::Epoch< lunorbit::time_frames::TimeScale::TDB >;
using Columns = Eigen::Matrix< double, 8, Eigen::Dynamic >;

constexpr double deg = std::numbers::pi / 180.0;
constexpr double hour = 3600.0;

constexpr std::string_view earth = R"(schema_version: 1
kind: universe
name: earth
bodies:
  - name: Earth
    gm: 398600.4415 km^3/s^2
    radius: 6378.1363 km
    j2: 1.0826359e-3
spacecraft:
  - name: sat
    thrusters:
      - name: hall
        thrust: 1 N
        specific_impulse: 1500 s
dynamics:
  - name: j2
    center: Earth
    forces:
      - type: point_mass
        body: Earth
      - type: zonal_j2
        body: Earth
)";

// A device's node-Jacobian batch of a model in the model's own axes, owning its executor.
class DeviceStateJacobians final : public dyn::StateJacobianBatch
{
public:
    DeviceStateJacobians( gpu::DeviceExecutor executor, std::vector< double > p )
        : executor_{ std::move( executor ) }
        , turned_{ executor_, lunorbit::Mat3d::Identity(), std::move( p ) }
    {
    }

    DeviceStateJacobians( const DeviceStateJacobians& ) = delete;
    DeviceStateJacobians& operator=( const DeviceStateJacobians& ) = delete;
    DeviceStateJacobians( DeviceStateJacobians&& ) = delete;
    DeviceStateJacobians& operator=( DeviceStateJacobians&& ) = delete;
    ~DeviceStateJacobians() override = default;

    [[nodiscard]] std::expected< void, lunorbit::Error > evaluate(
        std::span< const Node > nodes, std::span< dyn::StateJacobian > out ) override
    {
        return turned_.evaluate( nodes, out );
    }

private:
    gpu::DeviceExecutor executor_;
    dyn::TurnedStateJacobians turned_;
};

[[nodiscard]] dyn::StateJacobianFactory device_batches()
{
    return []( const dyn::Model& model, std::span< const double > p )
               -> std::expected< std::unique_ptr< dyn::StateJacobianBatch >, lunorbit::Error >
    {
        auto device = gpu::DeviceModel::upload( model );
        if ( !device )
        {
            return std::unexpected{ device.error() };
        }
        auto executor = gpu::DeviceExecutor::create( *device );
        if ( !executor )
        {
            return std::unexpected{ executor.error() };
        }
        return std::make_unique< DeviceStateJacobians >(
            std::move( *executor ), std::vector< double >( p.begin(), p.end() ) );
    };
}

[[nodiscard]] dyn::StateDescription state( double a, double nu, const Tdb& t )
{
    return dyn::StateDescription{ .epoch = { .value = t },
                                  .mass = cfg::fixed( 1000.0 ),
                                  .orbit = dyn::KeplerianOrbit{ .center = { .name = "Earth" },
                                                                .frame = { .name = "icrf" },
                                                                .semi_major_axis = cfg::free( a ),
                                                                .eccentricity = cfg::fixed( 0.01 ),
                                                                .inclination = cfg::fixed( 53.0 * deg ),
                                                                .node = cfg::fixed( 10.0 * deg ),
                                                                .argument_of_perigee = cfg::fixed( 20.0 * deg ),
                                                                .true_anomaly = cfg::free( nu ) } };
}

[[nodiscard]] std::vector< Columns > partials( const dyn::TrajectoryFlight& f )
{
    const std::size_t n = f.variables.size();
    std::vector< Columns > out;
    for ( const dyn::FlownArc& a : f.arcs )
    {
        out.push_back( dyn::dense( a.start_partials, n ) );
        out.push_back( dyn::dense( a.end_partials, n ) );
    }
    for ( const dyn::MeetingGap& m : f.meetings )
    {
        out.push_back( dyn::dense( m.partials, n ) );
    }
    return out;
}

TEST_CASE( "A trajectory's partials with the nodes on the GPU (spec 0032 increment 3.7 (b))", "[gpu]" )
{
    if ( gpu::device_count() == 0 )
    {
        SKIP( "no CUDA device" );
    }
    auto read = dyn::read_universe( earth, "earth.yaml" );
    REQUIRE( read );
    auto universe = dyn::resolve_universe( *read );
    REQUIRE( universe );
    const auto t0 = cfg::Scalar< Tdb >::read( "2030-03-01T00:00:00 TDB" );
    REQUIRE( t0 );
    // Multiple shooting in J2: four legs from control points, the semi-major axes, true anomalies and durations free,
    // two thrusting with a fraction.
    dyn::TrajectoryDescription t{ .name = "t", .spacecraft = { .name = "sat" }, .timeline = {} };
    for ( int k = 0; k < 4; ++k )
    {
        const auto offset = lunorbit::time_frames::Duration::nearest( 1.5 * hour * k );
        REQUIRE( offset );
        t.timeline.push_back(
            dyn::control_point(
                std::format( "at{}", k ), state( 7000.0 + 100.0 * k, 30.0 * k * deg, *t0 + *offset ) ) );
        dyn::TimelineEntry x{ .name = std::format( "leg{}", k ), .dynamics = { .name = "j2" } };
        x.end = dyn::EndCondition{ .duration = cfg::free( 1.5 * hour ) };
        if ( k % 2 == 1 )
        {
            x.thrust = dyn::ArcThrust{ .thruster = { .name = "hall" },
                                       .fraction = cfg::fixed( 0.7 ),
                                       .axes = cfg::Ref< dyn::UniverseAxes >{ .name = "icrf" } };
        }
        t.timeline.push_back( x );
    }
    const dyn::Options tight{ .rtol = 1e-13, .atol = 1e-13 };
    const auto flown = [&]( const dyn::StateJacobianFactory& batch )
    {
        auto f = dyn::fly_trajectory( *universe, t, { .options = tight, .partials = true, .batch = batch } );
        for ( const lunorbit::Error& e : f ? std::vector< lunorbit::Error >{} : f.error() )
        {
            UNSCOPED_INFO( e.path << ": " << e.message );
        }
        REQUIRE( f );
        return partials( *f );
    };
    const std::vector< Columns > host = flown( dyn::host_state_jacobians( 4 ) );
    const std::vector< Columns > device = flown( device_batches() );
    REQUIRE( host.size() == device.size() );
    double worst = 0.0;
    for ( std::size_t e = 0; e < host.size(); ++e )
    {
        const double size = host[e].cwiseAbs().maxCoeff();
        if ( size > 0.0 )
        {
            worst = std::max( worst, ( host[e] - device[e] ).cwiseAbs().maxCoeff() / size );
        }
    }
    std::println( "  the device's partials {:.3e} of the largest from the host's", worst );
    // A point mass and J2 have no transcendental functions: the device's Jacobians are the host's (spec 0009 test 11).
    CHECK( worst == 0.0 );
}

} // namespace
