// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// The node-Jacobian batch on the GPU (spec 0009 tests 11 and 15, spec 0012 test 8): the model's data copied to the
// device once; the device's Jacobians against the host's (bitwise for the slice model, which uses no transcendental
// function); the streamed pass 2 of propagate_two_pass with the device executor against the host. Skipped without
// a CUDA device.
#include <algorithm>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <print>
#include <span>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include <Eigen/Geometry>
#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/host/jacobian_batch.hpp"
#include "lunorbit/dynamics/host/lobatto.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/state_jacobians.hpp"
#include "lunorbit/dynamics/host/steered.hpp"
#include "lunorbit/dynamics/host/trajectory.hpp"
#include "lunorbit/dynamics/host/two_pass.hpp"
#include "lunorbit/dynamics/lobatto.hpp"
#include "lunorbit/gpu/host/device.hpp"
#include "lunorbit/time_frames/duration.hpp"

#include "slice_support.hpp"

namespace dyn = lunorbit::dynamics;
namespace gpu = lunorbit::gpu;
using lunorbit::Vec6d;
using lunorbit::dynamics::test::slice_data;
using lunorbit::dynamics::test::Tdb;
using lunorbit::time_frames::Duration;
using Node = dyn::NodeJacobianBatch::Node;
using Jacobian = dyn::NodeJacobian< 8 >;
using Nominal = dyn::Trajectory< double, 6, lunorbit::time_frames::TimeScale::TDB >;

namespace
{

// The slice model with scales on the Earth's GM and J2 (2 parameters, 8 columns) and, with `bodies`, on the Moon
// and the Sun as well (4 parameters, 12 columns).
dyn::Model scaled_model( bool bodies = false )
{
    dyn::ModelDescription d = dyn::test::slice_description( "J2ThirdBody" );
    d.parameters = { { .name = "earth_gm_scale" }, { .name = "j2_scale" } };
    std::get< dyn::PointMass >( d.dynamics.forces[0] ).scale = "earth_gm_scale";
    std::get< dyn::ZonalJ2 >( d.dynamics.forces[1] ).scale = "j2_scale";
    if ( bodies )
    {
        d.parameters.push_back( { .name = "moon_scale" } );
        d.parameters.push_back( { .name = "sun_scale" } );
        std::get< dyn::ThirdBody >( d.dynamics.forces[2] ).scale = "moon_scale";
        std::get< dyn::ThirdBody >( d.dynamics.forces[3] ).scale = "sun_scale";
    }
    auto m = dyn::build( std::move( d ) );
    REQUIRE( m );
    return std::move( *m );
}

// The drag of spec 0014 test 8.
dyn::Drag stage2_drag()
{
    return dyn::Drag{ .body = "Earth",
                      .area = 1e-6,
                      .mass = 100.0,
                      .cd = 2.2,
                      .atmosphere = dyn::ExponentialAtmosphere{
                          .reference_height = 400.0, .reference_density = 3.725e-3, .scale_height = 58.515 } };
}

// Drag alone, so that its Jacobian is not compared relative to the gravity's.
dyn::Model drag_model()
{
    const std::string tables = LUNORBIT_IERS_TABLES_DIR;
    dyn::ModelDescription d;
    d.bodies = { { .name = "Earth",
                   .naif_id = 399,
                   .gm = 398600.4415,
                   .shape =
                       dyn::ShapeDescription{ .equatorial_radius = 6378.137, .flattening = 1.0 / 298.257223563 } } };
    d.earth_orientation =
        dyn::EarthOrientationDescription{ .precession_nutation = { tables + "/tab5.2a.txt", tables + "/tab5.2b.txt",
                                                                   tables + "/tab5.2d.txt" },
                                          .eop = LUNORBIT_EOP_2026_PATH };
    d.dynamics = { .name = "drag",
                   .center = "Earth",
                   .span = dyn::SpanDescription{ .start = slice_data().t0,
                                                 .end = slice_data().t0 + Duration::from_days( 2 ) },
                   .forces = { stage2_drag() } };
    auto m = dyn::build( std::move( d ) );
    REQUIRE( m );
    return std::move( *m );
}

// Drag alone in NRLMSISE-00 (spec 0016), with the space weather of the dynamics tests.
dyn::Model nrlmsise00_model()
{
    auto d = drag_model().description();
    std::get< dyn::Drag >( d.dynamics.forces[0] ).atmosphere =
        dyn::Nrlmsise00Atmosphere{ .space_weather = LUNORBIT_SPACE_WEATHER_2026_PATH };
    auto m = dyn::build( std::move( d ) );
    REQUIRE( m );
    return std::move( *m );
}

// SRP of spec 0014 test 16, the Earth and the Moon as occulters.
dyn::SolarRadiationPressure stage3_srp()
{
    return dyn::SolarRadiationPressure{
        .body = "Sun", .area = 1e-6, .mass = 100.0, .cr = 1.3, .occulters = { "Earth", "Moon" }
    };
}

void add_shapes( dyn::ModelDescription& d )
{
    d.bodies[0].shape = dyn::ShapeDescription{ .equatorial_radius = 6378.137, .flattening = 1.0 / 298.257223563 };
    d.bodies[1].shape = dyn::ShapeDescription{ .equatorial_radius = 1737.4 };
    d.bodies[2].shape = dyn::ShapeDescription{ .equatorial_radius = 695700.0 };
}

// SRP alone, so that its Jacobian is not compared relative to the gravity's.
dyn::Model srp_model()
{
    dyn::ModelDescription d;
    d.ephemerides = { LUNORBIT_DE432S_PATH };
    d.bodies = { { .name = "Earth", .naif_id = 399, .gm = 398600.4415 },
                 { .name = "Moon", .naif_id = 301, .gm = 4902.800066 },
                 { .name = "Sun", .naif_id = 10, .gm = 132712440041.93938 } };
    add_shapes( d );
    d.dynamics = { .name = "srp",
                   .center = "Earth",
                   .span = dyn::SpanDescription{ .start = slice_data().t0,
                                                 .end = slice_data().t0 + Duration::from_days( 2 ) },
                   .forces = { stage3_srp() } };
    auto m = dyn::build( std::move( d ) );
    REQUIRE( m );
    return std::move( *m );
}

// Point mass, EIGEN-5C 70 x 70 in ITRF, Moon and Sun (spec 0012 test 8), over the first days of 2026; with drag,
// an 8 x 8 field and the drag of spec 0014 test 8 instead; with srp also the SRP of spec 0014 test 16. The span starts
// 60 days earlier, so that the field's yearly rates, followed in time, are above the limits here (spec 0012 test 9).
dyn::Model field_model( int days = 2, bool drag = false, bool srp = false )
{
    const std::string tables = LUNORBIT_IERS_TABLES_DIR;
    dyn::ModelDescription d;
    d.ephemerides = { LUNORBIT_DE432S_PATH };
    d.bodies = { { .name = "Earth", .naif_id = 399, .gm = 398600.4415, .radius = 6378.13646 },
                 { .name = "Moon", .naif_id = 301, .gm = 4902.800066 },
                 { .name = "Sun", .naif_id = 10, .gm = 132712440041.93938 } };
    d.earth_orientation =
        dyn::EarthOrientationDescription{ .precession_nutation = { tables + "/tab5.2a.txt", tables + "/tab5.2b.txt",
                                                                   tables + "/tab5.2d.txt" },
                                          .eop = LUNORBIT_EOP_2026_PATH };
    d.dynamics = { .name = "LEO 70x70",
                   .center = "Earth",
                   .span = dyn::SpanDescription{ .start = slice_data().t0 - Duration::from_days( 60 ),
                                                 .end = slice_data().t0 + Duration::from_days( days ) },
                   .forces = { dyn::PointMass{ .body = "Earth" },
                               dyn::SphericalHarmonics{
                                   .body = "Earth", .field = LUNORBIT_EIGEN5C_PATH, .degree = 70, .order = 70 },
                               dyn::ThirdBody{ .body = "Moon" }, dyn::ThirdBody{ .body = "Sun" } } };
    if ( drag )
    {
        d.bodies[0].shape = dyn::ShapeDescription{ .equatorial_radius = 6378.137, .flattening = 1.0 / 298.257223563 };
        std::get< dyn::SphericalHarmonics >( d.dynamics.forces[1] ).degree = 8;
        std::get< dyn::SphericalHarmonics >( d.dynamics.forces[1] ).order = 8;
        d.dynamics.forces.emplace_back( stage2_drag() );
    }
    if ( srp )
    {
        add_shapes( d );
        d.dynamics.forces.emplace_back( stage3_srp() );
    }
    auto m = dyn::build( std::move( d ) );
    REQUIRE( m );
    return std::move( *m );
}

Vec6d leo()
{
    return dyn::test::vec6( slice_data().reference["scenarios"][0]["x0_km_kms"] );
}

Nominal pass1( const dyn::Model& model, std::span< const double > p, const Tdb& t1 )
{
    const dyn::Dop853Settings settings{ .rtol = 1e-13, .atol = 1e-13 };
    auto nominal = dyn::propagate( model.dynamics( p ).value(), settings, slice_data().t0, leo(), t1 );
    REQUIRE( nominal );
    return std::move( *nominal );
}

// The nodes of all steps: the first step's start, then nodes 1 .. s - 1 of every step, so that step i's nodes are
// nodes[ i ( s - 1 ) .. i ( s - 1 ) + s ).
std::vector< Node > all_nodes( const dyn::LobattoTableau& tableau, const Nominal& nominal )
{
    const auto& segments = nominal.segments;
    std::vector< Node > nodes;
    nodes.reserve( 1 + segments.size() * ( tableau.nodes - 1 ) );
    for ( std::size_t i = 0; i < segments.size(); ++i )
    {
        const Vec6d& x_end = i + 1 < segments.size() ? segments[i + 1].r[0] : nominal.end.x;
        for ( std::size_t j = i == 0 ? 0 : 1; j < tableau.nodes; ++j )
        {
            nodes.push_back( dyn::lobatto_node( tableau, segments[i], x_end, j ) );
        }
    }
    return nodes;
}

gpu::DeviceExecutor executor( const dyn::Model& model )
{
    auto device = gpu::DeviceModel::upload( model );
    INFO( ( device ? "" : device.error().message ) );
    REQUIRE( device );
    auto e = gpu::DeviceExecutor::create( *device );
    REQUIRE( e );
    return std::move( *e );
}

bool identical( const Eigen::MatrixXd& a, const Eigen::MatrixXd& b )
{
    if ( a.rows() != b.rows() || a.cols() != b.cols() )
    {
        return false;
    }
    for ( Eigen::Index i = 0; i < a.size(); ++i )
    {
        if ( std::bit_cast< std::uint64_t >( a.data()[i] ) != std::bit_cast< std::uint64_t >( b.data()[i] ) )
        {
            return false;
        }
    }
    return true;
}

double relative( const Eigen::MatrixXd& a, const Eigen::MatrixXd& b )
{
    return ( a - b ).cwiseAbs().maxCoeff() / b.cwiseAbs().maxCoeff();
}

struct Difference
{
    std::size_t elements{ 0 };
    double largest{ 0.0 };  // relative to the largest element of the host's Jacobian
    double absolute{ 0.0 }; // the largest difference
};

Difference compare( std::span< const Jacobian > host, std::span< const Jacobian > device )
{
    Difference d;
    for ( std::size_t i = 0; i < host.size(); ++i )
    {
        const double scale = host[i].cwiseAbs().maxCoeff();
        for ( Eigen::Index k = 0; k < host[i].size(); ++k )
        {
            const double a = host[i].data()[k];
            const double b = device[i].data()[k];
            if ( std::bit_cast< std::uint64_t >( a ) != std::bit_cast< std::uint64_t >( b ) )
            {
                ++d.elements;
                d.largest = std::max( d.largest, std::abs( a - b ) / scale );
                d.absolute = std::max( d.absolute, std::abs( a - b ) );
            }
        }
    }
    return d;
}

} // namespace

TEST_CASE( "GPU node-Jacobian batch equals the host bitwise (spec 0009 test 11)", "[gpu]" )
{
    if ( gpu::device_count() == 0 )
    {
        SKIP( "no CUDA device" );
    }
    const dyn::Model model = scaled_model();
    const Tdb t1 = slice_data().t0 + Duration::from_days( 1 );
    const std::vector< double > p{ 1.0, 1.0 };
    const Nominal nominal = pass1( model, p, t1 );
    const auto tableau = dyn::lobatto_tableau( 6 ).value();
    const std::vector< Node > nodes = all_nodes( tableau, nominal );
    std::vector< Jacobian > host( nodes.size() );
    REQUIRE( dyn::HostJacobianBatch{ model }.evaluate( p, nodes, std::span< Jacobian >{ host } ) );
    gpu::DeviceExecutor device_batch = executor( model );
    std::vector< Jacobian > device( nodes.size() );
    const auto ok = device_batch.evaluate( p, nodes, std::span< Jacobian >{ device } );
    INFO( ( ok ? "" : ok.error().message ) );
    REQUIRE( ok );
    const Difference d = compare( host, device );
    UNSCOPED_INFO( nodes.size() << " nodes; " << d.elements << " elements differ, largest " << d.largest );
    CHECK( d.elements == 0 );
    CHECK( device_batch.stats().launches == 1 );
    CHECK( device_batch.stats().nodes == nodes.size() );

    // Lobatto steps from the device Jacobians: the host's two-pass derivatives, bitwise.
    const std::size_t s = tableau.nodes;
    dyn::StepTangent< 8 > l = dyn::StepTangent< 8 >::Identity();
    for ( std::size_t i = 0; i < nominal.segments.size(); ++i )
    {
        dyn::LobattoStep< 8 > step;
        const std::span< const Jacobian > jac{ device.data() + i * ( s - 1 ), s };
        REQUIRE( dyn::lobatto_solve< 8 >( tableau, nominal.segments[i].h, jac, step ) );
        l = dyn::compose_step< 8 >( step.y, l );
    }
    const dyn::TwoPassOptions options{ .state = { .rtol = 1e-13, .atol = 1e-13 }, .threads = 1 };
    const auto two = dyn::propagate_two_pass( model, slice_data().t0, leo(), p, t1, options );
    REQUIRE( two );
    CHECK( identical( l.leftCols( 8 ), two->local( t1 ).value().all ) );
}

TEST_CASE( "GPU node-Jacobian batch with empirical accelerations equals the host bitwise (spec 0014 test 24)", "[gpu]" )
{
    if ( gpu::device_count() == 0 )
    {
        SKIP( "no CUDA device" );
    }
    // The slice model with along-track and cross-track components (8 columns): square roots and divisions only, so
    // the device rounds as the host does.
    dyn::ModelDescription d = dyn::test::slice_description( "J2ThirdBody" );
    d.parameters = { { .name = "aT", .value = 3e-9 }, { .name = "aN", .value = -2e-9 } };
    d.dynamics.forces.emplace_back( dyn::Empirical{ .body = "Earth", .along_track = "aT", .cross_track = "aN" } );
    auto model = dyn::build( std::move( d ) );
    REQUIRE( model );
    const Tdb t1 = slice_data().t0 + Duration::from_days( 1 );
    const std::vector< double > p{ 3e-9, -2e-9 };
    const Nominal nominal = pass1( *model, p, t1 );
    const std::vector< Node > nodes = all_nodes( dyn::lobatto_tableau( 6 ).value(), nominal );
    std::vector< Jacobian > host( nodes.size() );
    REQUIRE( dyn::HostJacobianBatch{ *model }.evaluate( p, nodes, std::span< Jacobian >{ host } ) );
    gpu::DeviceExecutor device_batch = executor( *model );
    std::vector< Jacobian > device( nodes.size() );
    const auto ok = device_batch.evaluate( p, nodes, std::span< Jacobian >{ device } );
    INFO( ( ok ? "" : ok.error().message ) );
    REQUIRE( ok );
    const Difference diff = compare( host, device );
    UNSCOPED_INFO( nodes.size() << " nodes; " << diff.elements << " elements differ, largest " << diff.largest );
    CHECK( diff.elements == 0 );
}

TEST_CASE( "GPU node-Jacobian batch with a 70 x 70 field against the host (spec 0012 test 8)", "[gpu]" )
{
    if ( gpu::device_count() == 0 )
    {
        SKIP( "no CUDA device" );
    }
    const dyn::Model model = field_model();
    const Tdb t1 = slice_data().t0 + Duration::from_hours( 6 );
    const Nominal nominal = pass1( model, {}, t1 );
    const auto tableau = dyn::lobatto_tableau( 6 ).value();
    const std::vector< Node > nodes = all_nodes( tableau, nominal );
    std::vector< Jacobian > host( nodes.size() );
    REQUIRE( dyn::HostJacobianBatch{ model }.evaluate( {}, nodes, std::span< Jacobian >{ host } ) );
    gpu::DeviceExecutor device_batch = executor( model );
    std::vector< Jacobian > device( nodes.size() );
    const auto ok = device_batch.evaluate( {}, nodes, std::span< Jacobian >{ device } );
    INFO( ( ok ? "" : ok.error().message ) );
    REQUIRE( ok );
    const Difference d = compare( host, device );
    UNSCOPED_INFO(
        nodes.size() << " nodes; " << d.elements << " elements differ, largest " << d.largest
                     << " of the largest element" );
    CHECK( d.largest <= 1e-14 );
}

TEST_CASE( "GPU node-Jacobian batch with drag against the host (spec 0014 test 7)", "[gpu]" )
{
    if ( gpu::device_count() == 0 )
    {
        SKIP( "no CUDA device" );
    }
    const dyn::Model model = field_model( 2, true );
    const Tdb t1 = slice_data().t0 + Duration::from_hours( 6 );
    const Nominal nominal = pass1( model, {}, t1 );
    const auto tableau = dyn::lobatto_tableau( 6 ).value();
    const std::vector< Node > nodes = all_nodes( tableau, nominal );
    // The whole model, and drag alone at the same nodes.
    const dyn::Model alone = drag_model();
    for ( const dyn::Model* m : { &model, &alone } )
    {
        std::vector< Jacobian > host( nodes.size() );
        REQUIRE( dyn::HostJacobianBatch{ *m }.evaluate( {}, nodes, std::span< Jacobian >{ host } ) );
        gpu::DeviceExecutor device_batch = executor( *m );
        std::vector< Jacobian > device( nodes.size() );
        const auto ok = device_batch.evaluate( {}, nodes, std::span< Jacobian >{ device } );
        INFO( ( ok ? "" : ok.error().message ) );
        REQUIRE( ok );
        const Difference d = compare( host, device );
        UNSCOPED_INFO(
            ( m == &alone ? "drag alone: " : "8 x 8, Moon, Sun and drag: " )
            << nodes.size() << " nodes; " << d.elements << " elements differ, largest " << d.largest
            << " of the largest element" );
        // CUDA's sine, cosine and exponential are not glibc's; the density turns their last-bit differences
        // into |r| / H, about 120, ulps of drag (spec 0014 test 2).
        CHECK( d.largest <= ( m == &alone ? 1e-13 : 1e-14 ) );
    }
}

TEST_CASE( "GPU node-Jacobian batch with drag in NRLMSISE-00 against the host (spec 0016 test 11)", "[gpu]" )
{
    if ( gpu::device_count() == 0 )
    {
        SKIP( "no CUDA device" );
    }
    const dyn::Model model = field_model( 2, true );
    const Tdb t1 = slice_data().t0 + Duration::from_hours( 6 );
    const Nominal nominal = pass1( model, {}, t1 );
    const auto tableau = dyn::lobatto_tableau( 6 ).value();
    const std::vector< Node > nodes = all_nodes( tableau, nominal );
    const dyn::Model msis = nrlmsise00_model();
    std::vector< Jacobian > host( nodes.size() );
    REQUIRE( dyn::HostJacobianBatch{ msis }.evaluate( {}, nodes, std::span< Jacobian >{ host } ) );
    gpu::DeviceExecutor device_batch = executor( msis );
    std::vector< Jacobian > device( nodes.size() );
    const auto ok = device_batch.evaluate( {}, nodes, std::span< Jacobian >{ device } );
    INFO( ( ok ? "" : ok.error().message ) );
    REQUIRE( ok );
    const Difference d = compare( host, device );
    UNSCOPED_INFO(
        nodes.size() << " nodes; " << d.elements << " elements differ, largest " << d.largest
                     << " of the largest element" );
    // CUDA's exp, log, pow, sin and cos are not glibc's; NRLMSISE-00 chains a few hundred of them (measured 3.6e-14).
    CHECK( d.largest <= 1e-13 );
}

TEST_CASE(
    "GPU node-Jacobian batch of the CR3BP and the bicircular model against the host (spec 0032 increment 6.14)",
    "[gpu][three_body]" )
{
    if ( gpu::device_count() == 0 )
    {
        SKIP( "no CUDA device" );
    }
    // The Earth and the Moon about their barycentre (DE440's gm, JPL's distance), near L2 out of the plane for two
    // days; the bodies' epoch at the flight's start.
    const Tdb t0 = slice_data().t0;
    const Vec6d x0{ 455952.51, 0.0, 11691.09, 0.0, 1.0175520563066605, 0.010175520563066608 };
    for ( const bool sun : { false, true } )
    {
        dyn::ModelDescription d;
        d.bodies = { { .name = "EMB", .naif_id = 3, .gm = 4.0350323562548019e05 },
                     { .name = "Earth", .naif_id = 399, .gm = 3.9860043550702266e05 },
                     { .name = "Moon", .naif_id = 301, .gm = 4.9028001184575496e03 },
                     { .name = "Sun", .naif_id = 10, .gm = 1.3271244004127942e11 } };
        d.dynamics = { .name = "three-body", .center = "EMB" };
        if ( sun )
        {
            d.dynamics.forces = { dyn::Bicircular{ .body = "Earth",
                                                   .secondary = "Moon",
                                                   .distance = 389703.0,
                                                   .epoch = t0,
                                                   .sun = "Sun",
                                                   .sun_distance = 149597870.7,
                                                   .sun_angle = 0.7 } };
        }
        else
        {
            d.dynamics.forces = { dyn::CircularThreeBody{
                .body = "Earth", .secondary = "Moon", .distance = 389703.0, .epoch = t0 } };
        }
        auto model = dyn::build( std::move( d ) );
        REQUIRE( model );
        const dyn::Dop853Settings settings{ .rtol = 1e-13, .atol = 1e-13 };
        const auto nominal = dyn::propagate( model->dynamics(), settings, t0, x0, t0 + Duration::from_days( 2 ) );
        REQUIRE( nominal );
        const std::vector< Node > nodes = all_nodes( dyn::lobatto_tableau( 6 ).value(), *nominal );
        std::vector< Jacobian > host( nodes.size() );
        REQUIRE( dyn::HostJacobianBatch{ *model }.evaluate( {}, nodes, std::span< Jacobian >{ host } ) );
        gpu::DeviceExecutor device_batch = executor( *model );
        std::vector< Jacobian > device( nodes.size() );
        const auto ok = device_batch.evaluate( {}, nodes, std::span< Jacobian >{ device } );
        INFO( ( ok ? "" : ok.error().message ) );
        REQUIRE( ok );
        const Difference diff = compare( host, device );
        UNSCOPED_INFO(
            ( sun ? "bicircular: " : "CR3BP: " )
            << nodes.size() << " nodes; " << diff.elements << " elements differ, largest " << diff.largest );
        // The bodies' cosine and sine: CUDA's differ from glibc's in the last bit.
        CHECK( diff.largest <= 1e-14 );
    }
}

TEST_CASE(
    "GPU node-Jacobian batch of the Moon's field in PA, ME and IAU against the host (spec 0035 test 4)", "[gpu][moon]" )
{
    if ( gpu::device_count() == 0 )
    {
        SKIP( "no CUDA device" );
    }
    // A polar orbit 100 km above the Moon for two hours in its point mass and GL1800F 20 x 20, the field turned by
    // the orientation files (the device's copies) or the IAU model.
    const Tdb t0 = slice_data().t0;
    const Vec6d x0{ 1838.0, 0.0, 0.0, 0.0, 0.3, 1.6055 };
    for ( const dyn::AxesModel axes : { dyn::AxesModel::Pa, dyn::AxesModel::Me, dyn::AxesModel::Iau } )
    {
        dyn::ModelDescription d;
        d.bodies = { { .name = "Moon", .naif_id = 301, .gm = 4.9028001184575496e03, .radius = 1737.4 } };
        d.orientations = { LUNORBIT_MOON_PA_BPC_PATH };
        d.constants = { LUNORBIT_MOON_FK_PATH, LUNORBIT_PCK_PATH };
        d.dynamics = {
            .name = "lunar",
            .center = "Moon",
            .forces = { dyn::PointMass{ .body = "Moon" },
                        dyn::SphericalHarmonics{
                            .body = "Moon", .field = LUNORBIT_GL1800F_PATH, .degree = 20, .order = 20, .model = axes } }
        };
        auto model = dyn::build( std::move( d ) );
        INFO( ( model ? std::string{} : model.error().message ) );
        REQUIRE( model );
        const dyn::Dop853Settings settings{ .rtol = 1e-13, .atol = 1e-13 };
        const auto nominal = dyn::propagate( model->dynamics(), settings, t0, x0, t0 + Duration::from_hours( 2 ) );
        REQUIRE( nominal );
        const std::vector< Node > nodes = all_nodes( dyn::lobatto_tableau( 6 ).value(), *nominal );
        std::vector< Jacobian > host( nodes.size() );
        REQUIRE( dyn::HostJacobianBatch{ *model }.evaluate( {}, nodes, std::span< Jacobian >{ host } ) );
        gpu::DeviceExecutor device_batch = executor( *model );
        std::vector< Jacobian > device( nodes.size() );
        const auto ok = device_batch.evaluate( {}, nodes, std::span< Jacobian >{ device } );
        INFO( ( ok ? "" : ok.error().message ) );
        REQUIRE( ok );
        const Difference diff = compare( host, device );
        UNSCOPED_INFO(
            static_cast< int >( axes ) << ": " << nodes.size() << " nodes; " << diff.elements
                                       << " elements differ, largest " << diff.largest );
        // The angles' cosines and sines: CUDA's differ from glibc's in the last bit.
        CHECK( diff.largest <= 1e-14 );
    }
}

TEST_CASE( "GPU node-Jacobian batch with SRP against the host (spec 0014 test 15)", "[gpu]" )
{
    if ( gpu::device_count() == 0 )
    {
        SKIP( "no CUDA device" );
    }
    // Six hours in LEO with four passes through the Earth's shadow; the steps end at the contacts.
    const dyn::Model model = field_model( 2, true, true );
    const Tdb t1 = slice_data().t0 + Duration::from_hours( 6 );
    const Nominal nominal = pass1( model, {}, t1 );
    const auto tableau = dyn::lobatto_tableau( 6 ).value();
    const std::vector< Node > nodes = all_nodes( tableau, nominal );
    const dyn::Model alone = srp_model();
    for ( const dyn::Model* m : { &model, &alone } )
    {
        std::vector< Jacobian > host( nodes.size() );
        REQUIRE( dyn::HostJacobianBatch{ *m }.evaluate( {}, nodes, std::span< Jacobian >{ host } ) );
        gpu::DeviceExecutor device_batch = executor( *m );
        std::vector< Jacobian > device( nodes.size() );
        const auto ok = device_batch.evaluate( {}, nodes, std::span< Jacobian >{ device } );
        INFO( ( ok ? "" : ok.error().message ) );
        REQUIRE( ok );
        const Difference d = compare( host, device );
        // The scale of the shadow's part of the Jacobian (spec 0014 test 10): the unshadowed magnitude over the
        // penumbra's width a |r|.
        constexpr double unshadowed = 1.3e-8 * 4.56e-3; // c_R A / m P at 1 AU [km/s^2]
        const double scale = unshadowed / ( 4.65e-3 * leo().head< 3 >().norm() );
        UNSCOPED_INFO(
            ( m == &alone ? "SRP alone: " : "8 x 8, Moon, Sun, drag and SRP: " )
            << nodes.size() << " nodes; " << d.elements << " elements differ, largest " << d.largest
            << " of the largest element, " << d.absolute / scale << " of the shadow's scale" );
        // Steps end at the contacts, where the shadow's gradient goes to zero as the square root of the distance
        // to the contact: CUDA's asin and atan2 differ from glibc's in the last bit, a large part of that distance
        // at the nodes on the contacts (spec 0014, results). Against the shadow's scale this stays small: how small is
        // where the nodes happen to fall, over 300 orbits a micrometre apart up to 4.5e-7 and 5e-13 here.
        if ( m == &alone )
        {
            CHECK( d.absolute <= 1e-6 * scale );
        }
        else
        {
            CHECK( d.largest <= 1e-12 );
        }
    }
}

TEST_CASE( "Streamed pass 2 on the GPU equals the host (spec 0009 test 15)", "[gpu][two_pass]" )
{
    if ( gpu::device_count() == 0 )
    {
        SKIP( "no CUDA device" );
    }
    const Tdb t0 = slice_data().t0;
    const Tdb t1 = t0 + Duration::from_days( 1 );
    const Tdb mid = t0 + Duration::from_seconds( 40'000 );
    for ( const bool bodies : { false, true } )
    {
        // 8 and 12 local columns.
        const dyn::Model model = scaled_model( bodies );
        const std::vector< double > p( model.parameters().size(), 1.0 );
        const dyn::TwoPassOptions options{ .state = { .rtol = 1e-13, .atol = 1e-13 }, .threads = 1 };
        const auto host = dyn::propagate_two_pass( model, t0, leo(), p, t1, options );
        REQUIRE( host );
        gpu::DeviceExecutor device_batch = executor( model );
        for ( const std::size_t steps : { 1U, 7U, 256U, 0U } )
        {
            dyn::TwoPassOptions o = options;
            o.batch = &device_batch;
            o.batch_steps = steps;
            device_batch.reset_stats();
            const auto streamed = dyn::propagate_two_pass( model, t0, leo(), p, t1, o );
            INFO( ( streamed ? "" : streamed.error().message ) );
            REQUIRE( streamed );
            INFO( p.size() << " parameters, chunks of " << steps << " steps" );
            CHECK( streamed->nominal.segments.size() == host->nominal.segments.size() );
            CHECK( streamed->nominal.end.x == host->nominal.end.x );
            CHECK( identical( streamed->local( t1 ).value().all, host->local( t1 ).value().all ) );
            CHECK( identical( streamed->local( mid ).value().all, host->local( mid ).value().all ) );
            const Tdb boundary = host->nominal.segments[100].t;
            CHECK( identical( streamed->local( boundary ).value().all, host->local( boundary ).value().all ) );
            const std::size_t n = host->nominal.segments.size();
            const std::size_t chunks = steps == 0 ? 1 : ( n + steps - 1 ) / steps;
            CHECK( device_batch.stats().launches == chunks );
            CHECK( device_batch.stats().nodes == n * 5 + chunks );
        }
    }

    // With a 70 x 70 field: the device's sine and cosine differ from the host's in the last bit.
    const dyn::Model model = field_model();
    const Tdb t6 = t0 + Duration::from_hours( 6 );
    const dyn::TwoPassOptions options{ .state = { .rtol = 1e-13, .atol = 1e-13 }, .threads = 1 };
    const auto host = dyn::propagate_two_pass( model, t0, leo(), {}, t6, options );
    REQUIRE( host );
    gpu::DeviceExecutor device_batch = executor( model );
    dyn::TwoPassOptions o = options;
    o.batch = &device_batch;
    const auto streamed = dyn::propagate_two_pass( model, t0, leo(), {}, t6, o );
    REQUIRE( streamed );
    const double e = relative( streamed->local( t6 ).value().all, host->local( t6 ).value().all );
    UNSCOPED_INFO( "70 x 70 field, 6 h: STM against the host " << e );
    CHECK( e <= 1e-13 );
    CHECK( streamed->nominal.end.x == host->nominal.end.x );
}

TEST_CASE( "The model's node Jacobians on the GPU, turned to a transfer's axes (spec 0030 increment 5)", "[gpu]" )
{
    if ( gpu::device_count() == 0 )
    {
        SKIP( "no CUDA device" );
    }
    // Six hours in LEO in an 8 x 8 field with the Moon, the Sun, drag and radiation pressure, the states turned to
    // other axes: TurnedStateJacobians on the device against the turned dynamics' own on the host.
    const dyn::Model model = field_model( 2, true, true );
    const Tdb t1 = slice_data().t0 + Duration::from_hours( 6 );
    const Nominal nominal = pass1( model, {}, t1 );
    const auto tableau = dyn::lobatto_tableau( 4 ).value();
    std::vector< Node > nodes = all_nodes( tableau, nominal );
    const lunorbit::Mat3d q =
        ( Eigen::AngleAxisd( 0.7, Eigen::Vector3d::UnitZ() ) * Eigen::AngleAxisd( -0.4, Eigen::Vector3d::UnitX() ) )
            .toRotationMatrix()
            .transpose();
    for ( Node& node : nodes )
    {
        const lunorbit::Vec3d r = q * node.x.head< 3 >();
        const lunorbit::Vec3d v = q * node.x.tail< 3 >();
        node.x << r, v;
    }
    const auto f = model.dynamics();
    const dyn::Rotated< std::remove_cvref_t< decltype( f ) > > turned_f{ .f = &f, .q = q };
    dyn::HostStateJacobians< decltype( turned_f ) > host{ turned_f, 4 };
    gpu::DeviceExecutor device_batch = executor( model );
    const std::vector< double > nominal_p( model.parameters().begin(), model.parameters().end() );
    dyn::TurnedStateJacobians device{ device_batch, q, nominal_p, 1000 };
    std::vector< dyn::StateJacobian > a( nodes.size() );
    std::vector< dyn::StateJacobian > b( nodes.size() );
    REQUIRE( host.evaluate( nodes, a ) );
    const auto ok = device.evaluate( nodes, b );
    INFO( ( ok ? "" : ok.error().message ) );
    REQUIRE( ok );
    double worst = 0.0;
    for ( std::size_t i = 0; i < nodes.size(); ++i )
    {
        worst = std::max( worst, ( a[i] - b[i] ).cwiseAbs().maxCoeff() / a[i].cwiseAbs().maxCoeff() );
    }
    UNSCOPED_INFO( nodes.size() << " nodes in chunks of 1000; the device's within " << worst << " of the host's" );
    CHECK( device_batch.stats().launches == ( nodes.size() + 999 ) / 1000 );
    // In the model's frame 1e-13 (test 15 of spec 0014: CUDA's asin and atan2 in the last bit at the shadow's
    // contacts); the turn spreads those columns over the three axes: 1.2e-13 measured.
    CHECK( worst <= 2e-13 );
}

TEST_CASE( "GPU node-Jacobian batch: errors", "[gpu]" )
{
    if ( gpu::device_count() == 0 )
    {
        SKIP( "no CUDA device" );
    }
    const dyn::Model model = scaled_model();
    const dyn::Model other = scaled_model();
    gpu::DeviceExecutor device_batch = executor( model );
    const std::vector< double > p{ 1.0, 1.0 };
    const Tdb t1 = slice_data().t0 + Duration::from_hours( 2 );

    // A batch made for another model, and with the DOP853 method.
    const dyn::TwoPassOptions for_other{ .batch = &device_batch };
    const auto a = dyn::propagate_two_pass( other, slice_data().t0, leo(), p, t1, for_other );
    REQUIRE( !a );
    CHECK( a.error().message.contains( "another model" ) );
    const dyn::TwoPassOptions dop{ .method = dyn::TwoPassMethod::Dop853, .batch = &device_batch };
    const auto b = dyn::propagate_two_pass( model, slice_data().t0, leo(), p, t1, dop );
    REQUIRE( !b );
    CHECK( b.error().message.contains( "Lobatto" ) );

    // Sizes and parameter counts.
    const Node inside{ .t_ref = slice_data().t0, .dt = 0.0, .x = leo() };
    std::vector< Jacobian > one( 1 );
    CHECK( !device_batch.evaluate( p, std::vector< Node >( 2, inside ), std::span< Jacobian >{ one } ) );
    CHECK( !device_batch.evaluate(
        std::vector< double >{ 1.0 }, std::vector< Node >( 1, inside ), std::span< Jacobian >{ one } ) );

    // A node outside the ephemeris: the device's model error, with the node.
    const Node outside{ .t_ref = slice_data().t0 + Duration::from_days( 365 * 200 ), .dt = 0.0, .x = leo() };
    const std::vector< Node > nodes{ inside, outside };
    std::vector< Jacobian > out( 2 );
    const auto c = device_batch.evaluate( p, nodes, std::span< Jacobian >{ out } );
    REQUIRE( !c );
    CHECK( c.error().message.starts_with( "node 1 " ) );
}

TEST_CASE( "GPU node-Jacobian batch: cost (spec 0009, recorded)", "[.][benchmark][gpu]" )
{
    if ( gpu::device_count() == 0 )
    {
        SKIP( "no CUDA device" );
    }
    const auto info = gpu::device_info().value();
    // The GPU of the reference machine has weak FP64: timings are recorded, not performance claims (ADR-0018).
#ifdef __OPTIMIZE__
    constexpr const char* host_build = "optimised";
#else
    constexpr const char* host_build = "unoptimised: compare with the release benchmark";
#endif
    std::println(
        "\nNode Jacobians of the Lobatto pass 2 (6 nodes, Dual< double, Static< 8 > >), host ({}) against {} "
        "({} SMs)",
        host_build, info.name, info.multiprocessors );
    const auto tableau = dyn::lobatto_tableau( 6 ).value();
    const auto measure = [&]( const char* name, const dyn::Model& model, std::span< const double > p, int days )
    {
        const Tdb t1 = slice_data().t0 + Duration::from_days( days );
        const Nominal nominal = pass1( model, p, t1 );
        const std::vector< Node > nodes = all_nodes( tableau, nominal );
        std::vector< Jacobian > out( nodes.size() );
        const auto host_ms = [&]( std::size_t threads )
        {
            dyn::HostJacobianBatch batch{ model, threads };
            const auto start = std::chrono::steady_clock::now();
            REQUIRE( batch.evaluate( p, nodes, std::span< Jacobian >{ out } ) );
            return std::chrono::duration< double, std::milli >( std::chrono::steady_clock::now() - start ).count();
        };
        const double one = host_ms( 1 );
        const double sixteen = host_ms( 16 );
        const auto t_upload = std::chrono::steady_clock::now();
        const auto device = gpu::DeviceModel::upload( model ).value();
        const double upload_ms =
            std::chrono::duration< double, std::milli >( std::chrono::steady_clock::now() - t_upload ).count();
        auto e = gpu::DeviceExecutor::create( device ).value();
        gpu::BatchStats best{ .kernel_ms = 1e300, .total_ms = 1e300 };
        for ( int k = 0; k < 3; ++k ) // the first launch includes the module load
        {
            e.reset_stats();
            REQUIRE( e.evaluate( p, nodes, std::span< Jacobian >{ out } ) );
            best.kernel_ms = std::min( best.kernel_ms, e.stats().kernel_ms );
            best.total_ms = std::min( best.total_ms, e.stats().total_ms );
        }
        std::println(
            "  {:<12} {:2} d {:6} nodes  host 1 thread {:8.1f} ms, 16 threads {:7.1f} ms   GPU kernel {:7.2f} ms, "
            "with copies {:7.2f} ms ({:.2f} us per node); model upload {:.0f} ms, {:.1f} MB",
            name, days, nodes.size(), one, sixteen, best.kernel_ms, best.total_ms,
            1e3 * best.kernel_ms / static_cast< double >( nodes.size() ), upload_ms,
            static_cast< double >( device->bytes() ) / 1e6 );
    };
    const dyn::Model slice = scaled_model();
    const std::vector< double > p{ 1.0, 1.0 };
    measure( "slice", slice, p, 1 );
    measure( "slice", slice, p, 10 );
    const dyn::Model field = field_model( 8 );
    measure( "70 x 70", field, {}, 1 );
    measure( "70 x 70", field, {}, 7 );
}
