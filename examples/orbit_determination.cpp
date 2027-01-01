// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Orbit determination from GNSS navigation fixes: the program behind docs/guide/orbit-determination.md.
//
//   build/<preset>/examples/example_orbit_determination examples/leo_drag.yaml
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <filesystem>
#include <print>
#include <string>
#include <utility>
#include <variant>
#include <vector>

#include "lunorbit/dynamics/dop853.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/model_config.hpp"
#include "lunorbit/dynamics/host/trajectory.hpp"
#include "lunorbit/estimation/host/fixes.hpp"
#include "lunorbit/estimation/host/od.hpp"
#include "lunorbit/estimation/host/prediction.hpp"
#include "lunorbit/estimation/host/products.hpp"
#include "lunorbit/estimation/host/run.hpp"
#include "lunorbit/host/config/yaml.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/epoch_text.hpp"
#include "lunorbit/time_frames/host/oem.hpp"

namespace dyn = lunorbit::dynamics;
namespace est = lunorbit::estimation;
namespace tf = lunorbit::time_frames;
using lunorbit::Mat6d;
using lunorbit::Vec3d;
using lunorbit::Vec6d;
using Tdb = tf::Epoch< tf::TimeScale::TDB >;
using Gps = tf::Epoch< tf::TimeScale::GPS >;
using namespace lunorbit::time_frames::literals;

namespace
{

int run( const std::filesystem::path& drag_path )
{
    const auto read = [&]
    { return dyn::read_model( lunorbit::config::read_file( drag_path ).value(), drag_path.string() ).value(); };
    const dyn::BuildOptions options{ .base_directory = drag_path.parent_path() };

    // [models]
    // The estimation model: the drag model of the propagation guide with empirical accelerations. The truth: Cd 2.6
    // instead of 2.2, in an atmosphere 20 % denser at 400 km whose density falls faster with height (scale height 52 km
    // instead of 58.5 km), which Cd alone does not absorb.
    auto description = read();
    for ( const char* name : { "aR", "aT", "aN" } )
    {
        description.parameters.push_back( { .name = name, .value = 0.0 } );
    }
    description.dynamics.forces.emplace_back(
        dyn::Empirical{ .body = "Earth", .radial = "aR", .along_track = "aT", .cross_track = "aN" } );
    const auto model = dyn::build( std::move( description ), options ).value();

    auto truth_description = read();
    truth_description.parameters[0].value = 2.6; // Cd
    auto& drag = std::get< dyn::Drag >( truth_description.dynamics.forces[2] );
    auto& atmosphere = std::get< dyn::ExponentialAtmosphere >( drag.atmosphere );
    atmosphere.reference_density *= 1.2;
    atmosphere.scale_height = 52.0;
    const auto truth = dyn::build( std::move( truth_description ), options ).value();
    // [models]

    // [simulate]
    // Fixes every 30 s for 12 hours: ITRF positions with 2 m of noise per axis, 1 % of them 100 m off. Fixes carry GPS
    // epochs; the arc runs in TDB.
    const Tdb t0 = tf::parse_epoch< tf::TimeScale::TDB >( "2026-01-01T00:00:00 TDB" ).value();
    const Tdb t1 = t0 + 12_h;
    Vec6d x_true;
    x_true << 6778.137, 0.0, 0.0, 0.0, 4.766, 6.009;
    std::vector< Gps > epochs;
    for ( Gps t = tf::parse_epoch< tf::TimeScale::GPS >( "2026-01-01T00:00:00 GPS" ).value();
          !( t1 < est::tdb_of( t ) ); t = t + 30_s )
    {
        epochs.push_back( t );
    }
    const est::Noise noise{ .sigma_r = 2e-3, .velocities = false, .outlier_fraction = 0.01, .outlier_size = 0.1 };
    const est::FixSet fixes = est::simulate_fixes( truth, t0, x_true, epochs, noise, 42 ).value();
    // [simulate]

    // [initial-state]
    // A first state at t0 from the fixes: a polynomial through those of the first 10 minutes, refined by fitting the
    // state alone on the model to those of the first 30 minutes.
    const Vec6d x0 = est::initial_state( model, fixes, t0 ).value();
    std::println(
        "initial state from the fixes: {:.1f} m and {:.1f} mm/s off", 1e3 * ( x0 - x_true ).head< 3 >().norm(),
        1e6 * ( x0 - x_true ).tail< 3 >().norm() );
    // [initial-state]

    // [estimate]
    // The state at t0, Cd for the arc, and the empirical components per 90 minutes with an a priori sigma of 1e-8
    // km/s^2 (10 um/s^2).
    const est::OdProblem problem{ .model = &model,
                                  .t0 = t0,
                                  .t1 = t1,
                                  .boundaries = est::segment_boundaries( t0, t1, 90_min ),
                                  .x0 = x0,
                                  .estimated = { { .name = "Cd" },
                                                 { .name = "aR", .per_segment = true, .sigma = 1e-8 },
                                                 { .name = "aT", .per_segment = true, .sigma = 1e-8 },
                                                 { .name = "aN", .per_segment = true, .sigma = 1e-8 } },
                                  .fixes = fixes };
    const est::OdResult od = est::estimate( problem ).value();
    for ( const auto& it : od.history )
    {
        std::println( "  rms {:9.3f}, {:3} fixes edited, step {:9.3g} sigma", it.rms, it.edited, it.step );
    }
    const auto cd = std::ranges::find( od.columns, std::string{ "Cd" } ) - od.columns.begin();
    std::println(
        "{} iterations, {} of {} fixes edited, rms {:.3f}; Cd = {:.3f} +- {:.3f}", od.iterations, od.edited,
        fixes.epochs.size(), od.rms, od.parameters.at( "Cd" )[0], std::sqrt( od.covariance( cd, cd ) ) );
    // [estimate]

    // [check]
    // The estimated orbit against the truth every 5 minutes, and the residuals of the fixes used in the radial,
    // along-track and cross-track directions.
    const auto reference = dyn::propagate( truth.dynamics(), { .rtol = 1e-13, .atol = 1e-13 }, t0, x_true, t1 ).value();
    double sum = 0.0;
    int n = 0;
    for ( Tdb t = t0; !( t1 < t ); t = t + 5_min )
    {
        const Vec6d x = od.arc.values( t ).value();
        sum += ( x.head< 3 >() - reference.state( t ).value().head< 3 >() ).squaredNorm();
        ++n;
    }
    std::println( "position error against the truth: {:.2f} m RMS", 1e3 * std::sqrt( sum / n ) );
    Vec3d squares = Vec3d::Zero();
    std::size_t used = 0;
    for ( std::size_t i = 0; i < od.residuals_rtn.size(); ++i )
    {
        if ( od.used[i] )
        {
            squares += od.residuals_rtn[i].cwiseAbs2();
            ++used;
        }
    }
    const Vec3d rms = ( squares / static_cast< double >( used ) ).cwiseSqrt() * 1e3;
    std::println(
        "residuals: radial {:.2f} m, along-track {:.2f} m, cross-track {:.2f} m RMS", rms[0], rms[1], rms[2] );
    // [check]

    // [products]
    // The orbit predicted 6 hours past the arc: Cd from the fit, the empirical accelerations 0, a consider sigma of 0.3
    // on Cd for the density's error. As a CCSDS OEM: a state every minute (UTC) in GCRF, the covariance in RTN every 5
    // minutes.
    const auto prediction = est::predict(
                                model, od,
                                { .to = t1 + 6_h,
                                  .values = { { "aR", 0.0 }, { "aT", 0.0 }, { "aN", 0.0 } },
                                  .consider = { { "Cd", 0.3 } } } )
                                .value();
    const auto oem = est::oem_product(
                         prediction, { .start = t1,
                                       .stop = t1 + 6_h,
                                       .object_name = "EXAMPLE",
                                       .originator = "LUNORBIT",
                                       .creation_date = tf::parse_time_tag( "2026-01-01T12:00:00" ).value() } )
                         .value();
    const std::string text = tf::format_oem( oem ).value(); // or tf::write_oem( path, oem )
    const auto& segment = oem.segments[0];
    std::println(
        "OEM: {} states from {}, {} covariances, {} lines", segment.states.size(),
        tf::format_time_tag( segment.metadata.start_time, 0 ), segment.covariances.size(),
        std::ranges::count( text, '\n' ) );
    const Mat6d& c = segment.covariances.back().matrix;
    std::println(
        "at {}: sigma radial {:.1f} m, along-track {:.1f} m, cross-track {:.1f} m",
        tf::format_time_tag( segment.covariances.back().epoch, 0 ), 1e3 * std::sqrt( c( 0, 0 ) ),
        1e3 * std::sqrt( c( 1, 1 ) ), 1e3 * std::sqrt( c( 2, 2 ) ) );
    // [products]

    // [run]
    // The same OD from a run file (spec 0018): the model with the empirical term (leo_empirical.yaml), the fixes as a
    // file (leo_fixes.csv, the ones simulated above), what is estimated, the prediction and the products; the
    // products' directory overridden here. `lunorbit-od examples/leo_od.yaml` does the same from the command line.
    const auto run =
        est::run_file(
            drag_path.parent_path() / "leo_od.yaml", std::filesystem::temp_directory_path() / "lunorbit_leo_od" )
            .value();
    const est::RunDocument& document = run.document;
    std::println(
        "run {}: {} iterations, {} of {} fixes used, rms {:.3f}, Cd = {:.3f}", document.name,
        document.statistics.iterations, document.fixes.used, document.fixes.count, document.statistics.rms,
        document.estimate.parameters[0].values[0] );
    std::println(
        "products: {}, {}, {}", document.products.result.filename().string(),
        document.products.residuals.filename().string(), document.products.oem.filename().string() );
    std::println(
        "inputs: {} files with their SHA-256, the first {}", document.inputs.size(), document.inputs[0].role );
    // [run]
    return 0;
}

} // namespace

int main( int argc, char** argv )
{
    try
    {
        if ( argc < 2 )
        {
            std::println( stderr, "usage: {} <leo_drag.yaml>", argv[0] );
            return 2;
        }
        return run( argv[1] );
    }
    catch ( const std::exception& e ) // .value() on a failed result, output errors
    {
        std::fputs( e.what(), stderr );
        std::fputc( '\n', stderr );
        return 1;
    }
}
