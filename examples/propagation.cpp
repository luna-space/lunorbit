// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Integration and orbit propagation with lunorbit::integrate: the program behind docs/guide/propagation.md.
//
//   build/<preset>/examples/example_propagation oracle/cache/de432s.bsp examples/earth_orbit.yaml
//       examples/leo_drag.yaml
#include <array>
#include <cmath>
#include <cstdio>
#include <exception>
#include <filesystem>
#include <print>
#include <span>
#include <string_view>
#include <utility>
#include <variant>
#include <vector>

#include "lunorbit/dynamics/host/format.hpp"
#include "lunorbit/dynamics/host/integrate.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/model_boundary.hpp"
#include "lunorbit/dynamics/host/model_config.hpp"
#include "lunorbit/dynamics/host/segments.hpp"
#include "lunorbit/dynamics/host/trajectory.hpp"
#include "lunorbit/dynamics/host/two_pass.hpp"
#include "lunorbit/dynamics/slice_dynamics.hpp"
#include "lunorbit/dynamics/stormer_cowell.hpp"
#include "lunorbit/host/config/yaml.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/host/ad.hpp"
#include "lunorbit/math/host/format.hpp"
#include "lunorbit/math/host/variables.hpp"
#include "lunorbit/math/real.hpp"
#include "lunorbit/math/vector_ops.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/epoch_text.hpp"
#include "lunorbit/time_frames/host/format.hpp"

namespace dyn = lunorbit::dynamics;
namespace tf = lunorbit::time_frames;
using lunorbit::Crossing;
using lunorbit::Mat6d;
using lunorbit::Vec;
using lunorbit::Vec3;
using lunorbit::Vec6;
using lunorbit::Vec6d;
using Tdb = tf::Epoch< tf::TimeScale::TDB >;
using namespace lunorbit::time_frames::literals;

namespace
{

// [print-state]
// Vectors, epochs and durations format with std::format (lunorbit/.../host/format.hpp); the spec applies to each
// element.
void print_state( std::string_view label, const Vec6d& x )
{
    std::println( "{:<24} r = {:12.6f} km, v = {:9.6f} km/s", label, x.head< 3 >(), x.tail< 3 >() );
}
// [print-state]

int run( const char* kernel_path, const char* model_path, const char* drag_path, const char* srp_path )
{
    // [ode]
    // Any ODE: x'' = -x as x = ( position, velocity ), written for any scalar type.
    const auto oscillator = []( const auto& x )
    {
        using T = lunorbit::ScalarOf< decltype( x ) >;
        return Vec< T, 2 >{ x[1], -x[0] };
    };
    const auto sol = lunorbit::integrate( oscillator, 0.0, Vec< double, 2 >{ 1.0, 0.0 }, 10.0 ).value();
    std::println( "x(10) = {:.12f} (cos 10 = {:.12f})", sol.end.x[0], std::cos( 10.0 ) );
    std::println( "x(2.5) = {:.12f} from the dense output", sol.state( 2.5 ).value()[0] );
    // [ode]

    // [setup]
    // Epochs are exact (attoseconds); text input in any supported time scale.
    const Tdb t0 = tf::parse_epoch< tf::TimeScale::TDB >( "2026-01-01T00:00:00 TDB" ).value();
    const Tdb t1 = t0 + 1_day;

    // Earth point mass and J2 (spec 0001).
    const dyn::EarthField earth{ .mu = 398600.4415, .radius = 6378.1363, .j2 = 1.0826359e-3 };
    const dyn::SliceDynamics two_body_j2{ .earth = earth };

    // Initial state in km and km/s (Earth-centred ICRF): a 400 km orbit, 51.6 deg inclination, at its
    // ascending node.
    Vec6d x0;
    x0 << 6778.137, 0.0, 0.0, 0.0, 4.766, 6.009;
    // [setup]

    // [propagate]
    const auto traj = lunorbit::integrate( two_body_j2, t0, x0, t1 );
    if ( !traj )
    {
        std::println( stderr, "propagation failed: {}", traj.error() );
        return 1;
    }
    print_state( "x(t1), point mass + J2", traj->end.x );
    std::println( "steps: {} accepted, {} rejected", traj->steps, traj->rejected );
    print_state( "x(t0 + 12 h)", traj->state( t0 + 12_h ).value() ); // dense output
    // [propagate]

    // [own-dynamics]
    // Two-body dynamics written by hand: x' = ( v, -mu r / |r|^3 ), for any scalar type.
    const auto two_body = [mu = earth.mu]( const auto& x )
    {
        using T = lunorbit::ScalarOf< decltype( x ) >;
        const Vec3< T > r = x.template head< 3 >();
        const T r2 = lunorbit::squared_norm( r );
        Vec6< T > xdot;
        xdot.template head< 3 >() = x.template tail< 3 >();
        xdot.template tail< 3 >() = -mu / ( r2 * lunorbit::sqrt( r2 ) ) * r;
        return xdot;
    };
    print_state( "x(t1), point mass only", lunorbit::integrate( two_body, t0, x0, t1 ).value().end.x );
    // [own-dynamics]

    // [third-bodies]
    // Moon and Sun from a JPL ephemeris file (SPK), in a model built from a description. The build checks it, loads
    // the file and resolves the ephemeris chains once. Forces are summed in the order written.
    dyn::ModelDescription description{
        .ephemerides = { kernel_path },
        .bodies = { { .name = "Earth", .naif_id = 399, .gm = earth.mu, .radius = earth.radius, .j2 = earth.j2 },
                    { .name = "Moon", .naif_id = 301, .gm = 4902.800066 },
                    { .name = "Sun", .naif_id = 10, .gm = 132712440041.93938 } },
        .dynamics = { .center = "Earth",
                      .span = dyn::SpanDescription{ .start = t0, .end = t1 },
                      .forces = { dyn::PointMass{ .body = "Earth" }, dyn::ZonalJ2{ .body = "Earth" },
                                  dyn::ThirdBody{ .body = "Moon", .indirect_oblateness = true },
                                  dyn::ThirdBody{ .body = "Sun", .indirect_oblateness = true } } }
    };
    const auto model = dyn::build( std::move( description ) );
    if ( !model )
    {
        std::println( stderr, "{}", model.error() );
        return 1;
    }
    const auto full = model->dynamics();

    const auto perturbed = lunorbit::integrate( full, t0, x0, t1 ).value();
    print_state( "x(t1), with Moon and Sun", perturbed.end.x );
    // [third-bodies]

    // [model-file]
    // The same model from a file. Files and C++ use the same description types: read the file, change fields in
    // code if needed (here the ephemeris path, from the command line), then build. dyn::load_model( path ) reads
    // and builds in one call, with ephemeris paths relative to the file.
    auto from_file = dyn::read_model( lunorbit::config::read_file( model_path ).value(), model_path ).value();
    from_file.ephemerides = { kernel_path };
    const auto file_model = dyn::build( std::move( from_file ) ).value();
    const auto again = lunorbit::integrate( file_model.dynamics(), t0, x0, t1 ).value();
    std::println( "the model from the file gives the same state: {}", again.end.x == perturbed.end.x );
    // [model-file]

    // [stm]
    // The state transition matrix: the derivative of the end state with respect to x0, in one call.
    const auto [x1, phi] = lunorbit::ad::jacobian(
        [&]( const auto& x ) { return lunorbit::integrate( full, t0, x, t1 ).value().end.x; }, x0 );
    std::println( "STM row 0: {:.3f}", phi.row( 0 ) );
    // [stm]

    // [parameters]
    // Derivatives with respect to a model parameter, by name: here a parameter that scales the Moon's pull.
    // lunorbit::ad::Variables names the derivative columns; the arc itself carries columns for x0 and the model's
    // parameters only, whatever the number of variables.
    dyn::ModelDescription scaled = model->description();
    scaled.parameters = { { .name = "moon_scale" } };
    std::get< dyn::ThirdBody >( scaled.dynamics.forces[2] ).scale = "moon_scale";
    const auto scaled_model = dyn::build( std::move( scaled ) ).value();

    lunorbit::ad::Variables vars;
    const auto x0_var = vars.add( "x0", x0 );
    vars.add( "moon_scale", 1.0 ); // the model parameter of that name
    const auto p = dyn::parameter_values( scaled_model, vars ).value();
    const auto boundary = dyn::propagate_boundary( scaled_model, t0, x0_var, p, t1 ).value();
    const auto x_end = boundary.state( t1 ).value();
    const Mat6d stm = vars.at( x_end, "x0" ).value();
    const Vec6d dx_dmoon = vars.at( x_end, "moon_scale" ).value();
    std::println( "d r(t1) / d moon_scale = {:.6f} km", dx_dmoon.head< 3 >() );
    // [parameters]
    std::println( "the arc's STM equals the one-call STM: {}", ( stm - phi ).cwiseAbs().maxCoeff() < 1e-9 );
    std::println( "the STM run's state equals the double run: {}", x1 == perturbed.end.x );

    // [stormer-cowell]
    // The same arc with Stormer-Cowell: one evaluation per step at a fixed step, instead of DOP853's tolerance. The
    // step rule chooses the step from the orbit and the force model unless the settings give one.
    const auto sc = dyn::propagate_boundary( scaled_model, t0, x0_var, p, t1, dyn::StormerCowellSettings{} ).value();
    const Vec6d dx_dmoon_sc = vars.at( sc.state( t1 ).value(), "moon_scale" ).value();
    std::println( "d r(t1) / d moon_scale = {:.6f} km (Stormer-Cowell)", dx_dmoon_sc.head< 3 >() );
    std::println(
        "step {} s; evaluations: {} against DOP853's {}", dyn::stormer_cowell_step( scaled_model, x0 ).value(),
        sc.evaluations(), boundary.evaluations() );
    // [stormer-cowell]

    // [event]
    // Stop at the next ascending node (z = 0, rising). The root at the initial epoch does not count, so the arc
    // ends one revolution later.
    const auto z = []( const auto& x ) { return x[2]; };
    const auto arc = lunorbit::integrate( full, t0, x0, t1, {}, lunorbit::stop_at( z, Crossing::Rising ) ).value();
    std::println( "next ascending node: {:.6} ({:.3} after t0)", arc.end.t, arc.end.t - t0 );
    print_state( "x at the node", arc.end.x );
    // [event]

    // [find-events]
    // Events that do not change the integration are found afterwards on the solution: apoapsis passages, where
    // r . v changes from positive to negative.
    const auto radial_rate = []( const auto& x )
    { return lunorbit::dot( x.template head< 3 >(), x.template tail< 3 >() ); };
    const auto apoapses = lunorbit::find_events( perturbed, radial_rate, Crossing::Falling ).value();
    std::println( "{} apoapsis passages, the first at {:.3}", apoapses.size(), apoapses.front().t );
    // [find-events]

    // [drag]
    // Drag: the model file adds an atmosphere to the Earth (spec 0014); c_D is the parameter Cd. One day from the
    // same 400 km orbit, with the derivatives with respect to x0 and Cd by the two-pass method.
    const auto drag_model = dyn::load_model( drag_path ).value();
    const auto with_drag = dyn::propagate( drag_model.dynamics(), {}, t0, x0, t1 ).value();
    const std::array< double, 1 > no_drag{ 0.0 }; // Cd = 0
    const auto f_no_drag = drag_model.dynamics( std::span< const double >{ no_drag } ).value();
    const auto without = dyn::propagate( f_no_drag, {}, t0, x0, t1 ).value();
    std::println(
        "drag moves the satellite by {:.3f} km in a day", ( with_drag.end.x - without.end.x ).head< 3 >().norm() );
    const auto two = dyn::propagate_two_pass( drag_model, t0, x0, drag_model.parameters(), t1 ).value();
    std::println( "d r(t1) / d Cd = {:.3f} km", two.local( t1 ).value().psi.col( 0 ).head< 3 >() );
    // [drag]

    // [srp]
    // Solar radiation pressure with the Earth's and the Moon's shadows (spec 0014); c_R is the parameter Cr. The same
    // model without occulters shows the shadow's effect.
    auto srp_description = dyn::read_model( lunorbit::config::read_file( srp_path ).value(), srp_path ).value();
    srp_description.ephemerides = { kernel_path };
    auto sunlit_description = srp_description;
    std::get< dyn::SolarRadiationPressure >( sunlit_description.dynamics.forces[2] ).occulters.clear();
    const auto srp_model = dyn::build( std::move( srp_description ) ).value();
    const auto sunlit_model = dyn::build( std::move( sunlit_description ) ).value();
    const auto in_shadow = dyn::propagate( srp_model.dynamics(), {}, t0, x0, t1 ).value();
    const auto in_sunlight = dyn::propagate( sunlit_model.dynamics(), {}, t0, x0, t1 ).value();
    std::println(
        "the shadow moves the satellite by {:.3f} m in a day",
        1e3 * ( in_shadow.end.x - in_sunlight.end.x ).head< 3 >().norm() );
    const dyn::StormerCowellSettings multistep{ .step = dyn::stormer_cowell_step( srp_model, x0 ).value() };
    const auto sc_srp = dyn::propagate_stormer_cowell( srp_model.dynamics(), multistep, t0, x0, t1 ).value();
    std::println(
        "Stormer-Cowell restarts {} times at the shadow's contacts; {:.2f} mm from DOP853", sc_srp.restarts.size(),
        1e6 * ( sc_srp.x_end - in_shadow.end.x ).head< 3 >().norm() );
    // [srp]

    // [empirical]
    // Empirical accelerations (spec 0014): constant radial, along-track and cross-track components, each a parameter
    // in km/s^2. The drag model with an along-track component that takes a value in each of 16 segments of 90 minutes;
    // the derivatives with respect to x0, Cd and the component of every segment.
    auto empirical = dyn::read_model( lunorbit::config::read_file( drag_path ).value(), drag_path ).value();
    empirical.parameters.push_back( { .name = "aT", .value = 0.0 } );
    empirical.dynamics.forces.emplace_back( dyn::Empirical{ .body = "Earth", .along_track = "aT" } );
    const auto empirical_model =
        dyn::build( std::move( empirical ), { .base_directory = std::filesystem::path{ drag_path }.parent_path() } )
            .value();

    std::vector< Tdb > boundaries;
    for ( int k = 1; k < 16; ++k )
    {
        boundaries.push_back( t0 + 90_min * k );
    }
    lunorbit::ad::Variables segment_vars;
    const auto x0_segments = segment_vars.add( "x0", x0 );
    segment_vars.add( "Cd", 2.2 );                              // one value for the arc
    segment_vars.add( "aT", std::vector< double >( 16, 0.0 ) ); // one value per segment
    const auto p_segments = dyn::segment_parameter_values( empirical_model, segment_vars, 16 ).value();
    const auto segmented =
        dyn::propagate_segments( empirical_model, t0, x0_segments, p_segments, boundaries, t1 ).value();
    const Eigen::MatrixXd d_at = segment_vars.at( segmented.state( t1 ).value(), "aT" ).value(); // 6 x 16
    std::println(
        "1 um/s^2 along-track moves the satellite at t1 by {:.3f} km in the first segment, {:.3f} km in the last",
        1e-9 * d_at.col( 0 ).head< 3 >().norm(), 1e-9 * d_at.col( 15 ).head< 3 >().norm() );
    // [empirical]
    return 0;
}

} // namespace

int main( int argc, char** argv )
{
    try
    {
        if ( argc < 5 )
        {
            std::println( stderr, "usage: {} <de432s.bsp> <earth_orbit.yaml> <leo_drag.yaml> <leo_srp.yaml>", argv[0] );
            return 2;
        }
        return run( argv[1], argv[2], argv[3], argv[4] );
    }
    catch ( const std::exception& e ) // .value() on a failed result, output errors
    {
        std::fputs( e.what(), stderr );
        std::fputc( '\n', stderr );
        return 1;
    }
}
