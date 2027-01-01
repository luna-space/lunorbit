// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Spec 0021 increment 1, test 4 (run by hand): the analytical mean elements (Eckstein-Ustinov, J2) against the
// numerical average over each nodal period, on the full Swarm model (EIGEN-5C 70 x 70, Sun and Moon, NRLMSISE-00
// drag, radiation pressure, solid tides) at 500 and 800 km, over two days of October 2026: how far apart the two
// definitions are, how evenly each runs (the residuals from a straight line, since drag lowers a), the average
// over 15 revolutions as a third reference, and the cost of each.
//
//     lunorbit_mean_elements_comparison MODEL.yaml
//
// The analytical theory needs the elements against the Earth's equator of date: the state is turned into the axes
// of ITRF at that instant (inertial velocity, the Earth's pole as z). The numerical average runs on the ICRF
// solution, whose equator is 0.1 to 0.4 degrees off; a and |e| do not depend on the axes, i does, so i is compared
// only between instants of the same definition.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <filesystem>
#include <numbers>
#include <print>
#include <string>
#include <vector>

#include "lunorbit/dynamics/eckstein_ustinov.hpp"
#include "lunorbit/dynamics/elements.hpp"
#include "lunorbit/dynamics/host/gravity_field.hpp"
#include "lunorbit/dynamics/host/integrate.hpp"
#include "lunorbit/dynamics/host/mean_elements.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/model_config.hpp"
#include "lunorbit/host/config/yaml.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/earth_orientation.hpp"
#include "lunorbit/time_frames/host/epoch_text.hpp"

namespace
{

namespace dyn = lunorbit::dynamics;
namespace tf = lunorbit::time_frames;
using lunorbit::Mat3d;
using lunorbit::Vec6d;
using Tdb = tf::Epoch< tf::TimeScale::TDB >;
using Clock = std::chrono::steady_clock;
using namespace lunorbit::time_frames::literals;

constexpr double pi = std::numbers::pi;

// The largest residual of a straight line fitted to ( t, y ).
double line_residual( const std::vector< double >& t, const std::vector< double >& y )
{
    const auto n = static_cast< double >( t.size() );
    double st = 0.0;
    double sy = 0.0;
    double stt = 0.0;
    double sty = 0.0;
    for ( std::size_t k = 0; k < t.size(); ++k )
    {
        st += t[k];
        sy += y[k];
        stt += t[k] * t[k];
        sty += t[k] * y[k];
    }
    const double slope = ( n * sty - st * sy ) / ( n * stt - st * st );
    const double offset = ( sy - slope * st ) / n;
    double worst = 0.0;
    for ( std::size_t k = 0; k < t.size(); ++k )
    {
        worst = std::max( worst, std::fabs( y[k] - offset - slope * t[k] ) );
    }
    return worst;
}

double mean_of( const std::vector< double >& y )
{
    double s = 0.0;
    for ( const double v : y )
    {
        s += v;
    }
    return s / static_cast< double >( y.size() );
}

int run( int argc, char** argv )
{
    if ( argc != 2 )
    {
        std::println( stderr, "usage: {} MODEL.yaml", argv[0] );
        return 2;
    }
    const std::filesystem::path model_path = argv[1];
    const Tdb t0 = tf::parse_epoch< tf::TimeScale::TDB >( "2026-10-01T00:00:00 TDB" ).value();
    const Tdb t1 = t0 + 2_day;

    auto description =
        dyn::read_model( lunorbit::config::read_file( model_path ).value(), model_path.string() ).value();
    description.dynamics.span = dyn::SpanDescription{ .start = t0 - 1_h, .end = t1 + 1_h };
    const auto model =
        dyn::build( std::move( description ), dyn::BuildOptions{ .base_directory = model_path.parent_path() } );
    if ( !model )
    {
        std::println( stderr, "{}", model.error() );
        return 1;
    }
    const double gm = 398600.4415;
    // J2 and the reference radius of the model's field: J2 = -sqrt( 5 ) C20 (fully normalised).
    const auto field_file = dyn::read_icgem( model_path.parent_path() / "../cache/EIGEN-5C.gfc" );
    if ( !field_file )
    {
        std::println( stderr, "{}", field_file.error() );
        return 1;
    }
    const dyn::ZonalJ2Field field{ .j2 = -std::sqrt( 5.0 ) * field_file->coefficients[3].c,
                                   .radius = field_file->radius };
    std::println( "J2 {:.9e}, R {} km (EIGEN-5C)", field.j2, field.radius );
    const auto orientation = model->earth_orientation();

    for ( const double altitude : { 500.0, 800.0 } )
    {
        const double a0 = 6378.137 + altitude;
        // Sun-synchronous at that height: cos i from the J2 node rate equal to the Sun's mean motion.
        const double sun_rate = 2.0 * pi / ( 365.2422 * 86400.0 );
        const double n0 = std::sqrt( gm / ( a0 * a0 * a0 ) );
        const double cos_i = -sun_rate / ( 1.5 * n0 * field.j2 * ( field.radius / a0 ) * ( field.radius / a0 ) );
        const Vec6d x0 = dyn::state(
            dyn::Elements< double >{ .a = a0, .ex = 0.0, .ey = 0.001, .i = std::acos( cos_i ), .raan = 0.6, .u = 0.0 },
            gm );
        const auto sol = lunorbit::integrate( model->dynamics(), t0, x0, t1 );
        if ( !sol )
        {
            std::println( stderr, "propagation failed" );
            return 1;
        }

        // The equator of date: the inertial state in the axes of ITRF at its instant.
        const auto of_date = [&]( double seconds )
        {
            const Vec6d x = sol->state( seconds ).value();
            const Mat3d r = tf::icrf_from_itrf( orientation, t0, seconds ).value();
            Vec6d y;
            y.head< 3 >() = r.transpose() * x.head< 3 >();
            y.tail< 3 >() = r.transpose() * x.tail< 3 >();
            return y;
        };

        const auto nodes =
            lunorbit::find_events( *sol, []( const auto& x ) { return x[2]; }, lunorbit::Crossing::Rising );
        std::vector< double > t_mid;
        std::vector< double > numerical_a;
        std::vector< double > analytical_a;
        std::vector< double > numerical_e;
        std::vector< double > analytical_e;
        std::vector< double > analytical_i;
        double numerical_seconds = 0.0;
        double analytical_seconds = 0.0;
        for ( std::size_t k = 0; k + 1 < nodes->size(); ++k )
        {
            const auto start = Clock::now();
            const auto numerical = dyn::mean_elements( *sol, gm, ( *nodes )[k].t ).value();
            numerical_seconds += std::chrono::duration< double >( Clock::now() - start ).count();
            const double middle = ( numerical.epoch - t0 ).to_seconds();
            const Vec6d x = of_date( middle );
            const auto start_analytical = Clock::now();
            const auto analytical = dyn::analytical_mean_elements( x, gm, field );
            analytical_seconds += std::chrono::duration< double >( Clock::now() - start_analytical ).count();
            t_mid.push_back( middle );
            numerical_a.push_back( numerical.elements.a );
            analytical_a.push_back( analytical.a );
            numerical_e.push_back( std::hypot( numerical.elements.ex, numerical.elements.ey ) );
            analytical_e.push_back( std::hypot( analytical.ex, analytical.ey ) );
            analytical_i.push_back( analytical.i );
        }
        // The analytical mean elements every minute, not only at the middle of each period: how evenly they run.
        std::vector< double > t_dense;
        std::vector< double > dense_a;
        std::vector< double > dense_i;
        std::vector< double > dense_e;
        for ( int minute = 0; minute < 2 * 1440; ++minute )
        {
            const double s = 60.0 * minute;
            const auto m = dyn::analytical_mean_elements( of_date( s ), gm, field );
            t_dense.push_back( s );
            dense_a.push_back( m.a );
            dense_i.push_back( m.i );
            dense_e.push_back( std::hypot( m.ex, m.ey ) );
        }
        // The average of the osculating a over the first 15 nodal periods.
        const std::size_t revolutions = std::min< std::size_t >( 15, nodes->size() - 1 );
        const double span = ( ( *nodes )[revolutions].t - ( *nodes )[0].t ).to_seconds();
        const double first = ( ( *nodes )[0].t - t0 ).to_seconds();
        double long_average = 0.0;
        const int samples = 20000;
        for ( int k = 0; k < samples; ++k )
        {
            const double s = first + span * ( k + 0.5 ) / samples;
            long_average += dyn::elements( sol->state( s ).value(), gm ).a / samples;
        }
        double worst_a = 0.0;
        double worst_e = 0.0;
        for ( std::size_t k = 0; k < t_mid.size(); ++k )
        {
            worst_a = std::max( worst_a, std::fabs( analytical_a[k] - numerical_a[k] ) );
            worst_e = std::max( worst_e, std::fabs( analytical_e[k] - numerical_e[k] ) );
        }
        const std::vector< double > first_numerical(
            numerical_a.begin(), numerical_a.begin() + static_cast< std::ptrdiff_t >( revolutions ) );
        const std::vector< double > first_analytical(
            analytical_a.begin(), analytical_a.begin() + static_cast< std::ptrdiff_t >( revolutions ) );
        std::println(
            "\n{} km, i {:.3f} deg, {} nodal periods over two days", altitude, std::acos( cos_i ) * 180.0 / pi,
            t_mid.size() );
        std::println(
            "  a: analytical - numerical: largest {:.3f} m, mean {:.3f} m", worst_a * 1e3,
            ( mean_of( analytical_a ) - mean_of( numerical_a ) ) * 1e3 );
        std::println(
            "  a off a straight line: numerical per period {:.3f} m, analytical per period {:.3f} m, "
            "analytical every minute {:.3f} m",
            line_residual( t_mid, numerical_a ) * 1e3, line_residual( t_mid, analytical_a ) * 1e3,
            line_residual( t_dense, dense_a ) * 1e3 );
        std::println(
            "  a over the first 15 periods: the osculating average {:.4f} km; numerical {:+.3f} m, "
            "analytical {:+.3f} m from it",
            long_average, ( mean_of( first_numerical ) - long_average ) * 1e3,
            ( mean_of( first_analytical ) - long_average ) * 1e3 );
        std::println(
            "  |e|: analytical - numerical largest {:.2e}; off a line: numerical {:.2e}, analytical "
            "{:.2e}, every minute {:.2e}",
            worst_e, line_residual( t_mid, numerical_e ), line_residual( t_mid, analytical_e ),
            line_residual( t_dense, dense_e ) );
        std::println(
            "  i (equator of date): analytical off a line {:.2e} rad per period, {:.2e} rad every minute",
            line_residual( t_mid, analytical_i ), line_residual( t_dense, dense_i ) );
        std::println(
            "  cost: numerical {:.3f} ms per period, analytical {:.2f} us per state",
            numerical_seconds / static_cast< double >( t_mid.size() ) * 1e3,
            analytical_seconds / static_cast< double >( t_mid.size() ) * 1e6 );
    }
    return 0;
}

} // namespace

int main( int argc, char** argv )
{
    try
    {
        return run( argc, argv );
    }
    catch ( const std::exception& e )
    {
        std::fputs( "lunorbit_mean_elements_comparison: ", stderr );
        std::fputs( e.what(), stderr );
        std::fputs( "\n", stderr );
        return 1;
    }
}
