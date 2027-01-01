// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// The fix model and the simulator (spec 0015 test 2): eqs. (2), (3) against the rotation applied by hand and the
// ITRF velocity against the time derivative of the ITRF position; the partials through the global columns against
// central differences; the simulator's noise, outliers and reproducibility; the initial state from fixes (test 9);
// fixes from SP3 and within an arc.
#include <cmath>
#include <cstddef>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/dop853.hpp"
#include "lunorbit/dynamics/host/model_boundary.hpp"
#include "lunorbit/dynamics/host/trajectory.hpp"
#include "lunorbit/estimation/host/fixes.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/host/variables.hpp"
#include "lunorbit/time_frames/earth_orientation.hpp"
#include "lunorbit/time_frames/host/sp3.hpp"

#include "od_test_models.hpp"

namespace lunorbit_unity_id
{

namespace
{

using namespace lunorbit::estimation;
using namespace lunorbit::estimation::test;
using lunorbit::Mat3d;
using lunorbit::Vec3d;
using lunorbit::Vec6d;
using Global = lunorbit::math::Dual< double, lunorbit::math::Dynamic >;

const dyn::Model& model()
{
    static const dyn::Model m = leo_model();
    return m;
}

} // namespace

TEST_CASE( "Fix model against the rotation and the ITRF position's derivative (spec 0015 test 2)", "[estimation]" )
{
    const auto& m = model();
    const Tdb t0 = tdb( "2026-01-02T00:00:00 TDB" );
    const Tdb t1 = t0 + tf::Duration::from_hours( 2 );
    const auto path = dyn::propagate( m.dynamics(), { .rtol = 1e-13, .atol = 1e-13 }, t0, leo400(), t1 ).value();
    const auto table = m.earth_orientation();
    REQUIRE( table.count > 0 );
    double e_rotation = 0.0;
    double e_rate = 0.0;
    for ( int minute = 5; minute < 120; minute += 23 )
    {
        const Tdb t = t0 + tf::Duration::from_minutes( minute );
        const Vec6d x = path.state( t ).value();
        const ItrfMap map = itrf_map( table, t ).value();
        const Vec6d h = to_itrf( map, x );
        // By hand: R^T r and R^T ( v - R_dot R^T r ).
        const auto rot = tf::itrf_to_icrf( table, t ).value();
        const Vec3d r = rot.r.transpose() * x.head< 3 >();
        const Vec3d v = rot.r.transpose() * ( Vec3d{ x.tail< 3 >() } - rot.r_dot * r );
        e_rotation = std::max( e_rotation, ( h.head< 3 >() - r ).norm() / r.norm() );
        e_rotation = std::max( e_rotation, ( h.tail< 3 >() - v ).norm() / v.norm() );
        // The ITRF velocity is the derivative of the ITRF position along the orbit: central differences over 0.5 s
        // (truncation ( n h )^2 / 6 = 1e-8 of the velocity).
        const auto h_t = [&]( const Tdb& e )
        { return Vec3d{ to_itrf( itrf_map( table, e ).value(), path.state( e ).value() ).head< 3 >() }; };
        const auto dt = tf::Duration::from_milliseconds( 250 );
        const Vec3d derivative = ( h_t( t + dt ) - h_t( t - dt ) ) / 0.5;
        e_rate = std::max( e_rate, ( h.tail< 3 >() - derivative ).norm() / derivative.norm() );
    }
    UNSCOPED_INFO( "rotation " << e_rotation << ", rate " << e_rate );
    CHECK( e_rotation <= 1e-15 );
    CHECK( e_rate <= 1e-7 );

    // GPS -> TDB: TDB - GPS = 19 s + 32.184 s + ( TDB - TT ), with |TDB - TT| < 2 ms.
    const Gps g = gps( "2026-01-02T00:00:00 GPS" );
    const double offset = ( tdb_of( g ) - tdb( "2026-01-02T00:00:00 TDB" ) ).to_seconds();
    CHECK( std::abs( offset - 51.184 ) < 2e-3 );
}

TEST_CASE( "Fix partials through the global columns against central differences (spec 0015 test 2)", "[estimation]" )
{
    const auto& m = model();
    const Tdb t0 = tdb( "2026-01-02T00:00:00 TDB" );
    const Tdb t = t0 + tf::Duration::from_minutes( 75 );
    const ItrfMap map = itrf_map( m.earth_orientation(), t ).value();
    lunorbit::ad::Variables vars;
    const auto x0 = vars.add( "x0", leo400() );
    vars.add( "Cd", 2.2 );
    const auto p = dyn::parameter_values( m, vars ).value();
    const dyn::Options options{ .rtol = 1e-13, .atol = 1e-13 };
    const auto arc = dyn::propagate_boundary( m, t0, x0, p, t, options ).value();
    const auto h = to_itrf( map, arc.state( t ).value() );
    const Eigen::MatrixXd d_x0 = vars.at( h, "x0" ).value();
    const Eigen::MatrixXd d_cd = vars.at( h, "Cd" ).value();
    // The fix of a plain propagation with x0 and Cd changed, at fixed 20 s steps (no step is rejected at these
    // tolerances), so that the runs of a difference take the same steps.
    const auto fix = [&]( const Vec6d& y, double cd )
    {
        const std::vector< double > values{ 0.0, cd, 0.0, 0.0 };
        const auto f = m.dynamics( std::span< const double >{ values } ).value();
        const dyn::Dop853Settings fixed{ .rtol = 1.0, .atol = 1.0, .h_max = 20.0, .h_initial = 20.0 };
        return to_itrf( map, dyn::propagate( f, fixed, t0, y, t ).value().end.x );
    };
    // Each x0 column against the largest of its block (positions, velocities): the columns of y0 and z0 are 25 times
    // smaller than that of x0 here and carry the propagation's errors of the block's scale. The steps move the fix by
    // about 0.1 km (truncation ( 0.1 / 7000 )^2); Cd's by 10 m, since the density changes by 0.2 % per 100 m.
    double e = 0.0;
    for ( int c = 0; c < 6; ++c )
    {
        const double step = 0.1 / d_x0.col( c ).norm();
        Vec6d plus = leo400();
        Vec6d minus = leo400();
        plus[c] += step;
        minus[c] -= step;
        const Vec6d fd = ( fix( plus, 2.2 ) - fix( minus, 2.2 ) ) / ( 2.0 * step );
        const Eigen::MatrixXd block = c < 3 ? d_x0.leftCols( 3 ) : d_x0.rightCols( 3 );
        e = std::max( e, ( d_x0.col( c ) - fd ).norm() / block.colwise().norm().maxCoeff() );
    }
    const double step = 0.01 / d_cd.col( 0 ).norm();
    const Vec6d fd = ( fix( leo400(), 2.2 + step ) - fix( leo400(), 2.2 - step ) ) / ( 2.0 * step );
    e = std::max( e, ( d_cd.col( 0 ) - fd ).norm() / d_cd.col( 0 ).norm() );
    UNSCOPED_INFO( "partials " << e );
    CHECK( e <= 1e-8 );
}

TEST_CASE( "The antenna's offset in the fix model, and its partials (spec 0015 test 11)", "[estimation]" )
{
    const auto& m = model();
    const Tdb t = tdb( "2026-01-02T01:15:00 TDB" );
    const ItrfMap map = itrf_map( m.earth_orientation(), t ).value();
    Vec6d x = leo400();
    x[5] += 0.3; // not circular, not in a plane of the axes
    const Vec3d o{ 0.15e-3, 0.30e-3, -0.10e-3 };
    const Vec6d h = to_itrf( map, with_offset( x, o ) );
    // Back in ICRF, the move of the position along axes built here.
    const Vec3d r = x.head< 3 >();
    const Vec3d v = x.tail< 3 >();
    const Vec3d e_r = r.normalized();
    const Vec3d e_n = Vec3d{ lunorbit::cross( r, v ) }.normalized();
    const Vec3d e_t = lunorbit::cross( e_n, e_r );
    const Vec3d d = map.r * h.head< 3 >() - r;
    CHECK( std::abs( d.dot( e_r ) - o[0] ) <= 1e-11 );
    CHECK( std::abs( d.dot( e_t ) - o[1] ) <= 1e-11 );
    CHECK( std::abs( d.dot( e_n ) - o[2] ) <= 1e-11 );
    // The velocity in ICRF is the state's: in ITRF it differs only by the Earth's rotation at the moved position.
    const Vec6d h0 = to_itrf( map, x );
    CHECK( ( h.tail< 3 >() - h0.tail< 3 >() ).norm() <= 1e-4 * 1e-3 * o.norm() * 1e3 );
    // Partials through the global columns against central differences.
    lunorbit::ad::Variables vars;
    const auto xv = vars.add( "x0", x );
    const auto ov = vars.add( "antenna", o );
    const auto hv = to_itrf( map, with_offset( xv, ov ) );
    const Eigen::MatrixXd d_x = vars.at( hv, "x0" ).value();
    const Eigen::MatrixXd d_o = vars.at( hv, "antenna" ).value();
    double e = 0.0;
    for ( int c = 0; c < 3; ++c )
    {
        Vec3d up = o;
        Vec3d down = o;
        up[c] += 1.0; // linear in o: a large step, against the round-off of a 7000 km position
        down[c] -= 1.0;
        const Vec6d fd = ( to_itrf( map, with_offset( x, up ) ) - to_itrf( map, with_offset( x, down ) ) ) / 2.0;
        e = std::max( e, ( d_o.col( c ) - fd ).norm() );
    }
    for ( int c = 0; c < 6; ++c )
    {
        const double step = c < 3 ? 1.0 : 1e-2; // round-off: an offset of 0.3 m on a position of 7000 km
        Vec6d up = x;
        Vec6d down = x;
        up[c] += step;
        down[c] -= step;
        const Vec6d fd =
            ( to_itrf( map, with_offset( up, o ) ) - to_itrf( map, with_offset( down, o ) ) ) / ( 2.0 * step );
        e = std::max( e, ( d_x.col( c ) - fd ).norm() / d_x.col( c ).norm() );
    }
    UNSCOPED_INFO( "partials " << e );
    CHECK( e <= 1e-9 );
}

TEST_CASE( "Simulated fixes: noise, outliers, reproducibility (spec 0015)", "[estimation]" )
{
    const auto& m = model();
    const Tdb t0 = tdb( "2026-01-02T00:00:00 TDB" );
    const auto epochs = fix_epochs( t0, t0 + tf::Duration::from_hours( 3 ), tf::Duration::from_seconds( 10 ) );
    REQUIRE( epochs.size() > 1000 );
    const auto exact = simulate_fixes( m, t0, leo400(), epochs, {}, 1 ).value();
    const Noise noise{ .sigma_r = 5e-3, .sigma_v = 5e-5 };
    const auto noisy = simulate_fixes( m, t0, leo400(), epochs, noise, 42 ).value();
    const auto again = simulate_fixes( m, t0, leo400(), epochs, noise, 42 ).value();
    const auto other = simulate_fixes( m, t0, leo400(), epochs, noise, 43 ).value();
    CHECK( noisy.positions == again.positions );
    CHECK( noisy.velocities == again.velocities );
    CHECK( noisy.positions != other.positions );
    CHECK( noisy.sigma_r == 5e-3 );
    // The noise's mean and standard deviation per component (3 x 1081 samples: 3 % of sigma is 1.3 standard errors
    // of the standard deviation).
    double sum = 0.0;
    double squares = 0.0;
    double sum_v = 0.0;
    double squares_v = 0.0;
    std::size_t n = 0;
    for ( std::size_t i = 0; i < epochs.size(); ++i )
    {
        for ( int k = 0; k < 3; ++k )
        {
            const double e = noisy.positions[i][k] - exact.positions[i][k];
            const double ev = noisy.velocities[i][k] - exact.velocities[i][k];
            sum += e;
            squares += e * e;
            sum_v += ev;
            squares_v += ev * ev;
            ++n;
        }
    }
    const auto count = static_cast< double >( n );
    CHECK( std::abs( sum / count ) < 4.0 * 5e-3 / std::sqrt( count ) );
    CHECK( std::abs( std::sqrt( squares / count ) / 5e-3 - 1.0 ) < 0.05 );
    CHECK( std::abs( sum_v / count ) < 4.0 * 5e-5 / std::sqrt( count ) );
    CHECK( std::abs( std::sqrt( squares_v / count ) / 5e-5 - 1.0 ) < 0.05 );
    // Outliers: about the given fraction, of the given size.
    const auto outliers =
        simulate_fixes(
            m, t0, leo400(), epochs, { .velocities = false, .outlier_fraction = 0.1, .outlier_size = 1.0 }, 7 )
            .value();
    CHECK( outliers.velocities.empty() );
    std::size_t moved = 0;
    for ( std::size_t i = 0; i < epochs.size(); ++i )
    {
        const double d = ( outliers.positions[i] - exact.positions[i] ).norm();
        if ( d > 0.0 )
        {
            CHECK( std::abs( d - 1.0 ) < 1e-12 );
            ++moved;
        }
    }
    CHECK( moved > 80 );
    CHECK( moved < 140 );
    // Errors.
    CHECK( !simulate_fixes( m, t0, leo400(), std::vector< Gps >{}, {}, 1 ) );
    const std::vector< Gps > early{ gps( "2026-01-01T00:00:00 GPS" ) };
    CHECK( !simulate_fixes( m, t0, leo400(), early, {}, 1 ) );
}

TEST_CASE( "Polynomial state from fixes (spec 0015 test 9)", "[estimation]" )
{
    // Fixes every 30 s from t0; the degree-8 polynomial over the 10 minutes after t0 against the truth at t0.
    const auto& m = model();
    const Tdb t0 = tdb( "2026-01-02T00:00:00 TDB" );
    const auto epochs = fix_epochs( t0, t0 + tf::Duration::from_hours( 1 ), tf::Duration::from_seconds( 30 ) );
    const auto exact = simulate_fixes( m, t0, leo400(), epochs, {}, 1 ).value();
    const auto noisy = simulate_fixes( m, t0, leo400(), epochs, { .sigma_r = 2e-3, .velocities = false }, 3 ).value();
    const auto error = [&]( const FixSet& fixes )
    {
        const Vec6d x = polynomial_state( m, fixes, t0 ).value();
        return Vec6d{ x - leo400() };
    };
    const Vec6d e_exact = error( exact );
    const Vec6d e_noisy = error( noisy );
    UNSCOPED_INFO(
        "polynomial state: noise-free " << 1e3 * e_exact.head< 3 >().norm() << " m, "
                                        << 1e3 * e_exact.tail< 3 >().norm() << " m/s; 2 m noise "
                                        << 1e3 * e_noisy.head< 3 >().norm() << " m, "
                                        << 1e3 * e_noisy.tail< 3 >().norm() << " m/s" );
    // The polynomial alone (noise-free), and with 2 m noise on the 20 fixes of the window: at the end of the data, a
    // fit of degree 8 has standard deviations of about 9 sigma / sqrt( n ) in the value and 416 sigma / ( sqrt( n ) T )
    // in the rate (T = 600 s of data): 4 m and 0.3 m/s.
    CHECK( e_exact.head< 3 >().norm() < 1e-3 );
    CHECK( e_exact.tail< 3 >().norm() < 1e-5 );
    CHECK( e_noisy.head< 3 >().norm() < 20e-3 );
    CHECK( e_noisy.tail< 3 >().norm() < 1.5e-3 );
    // Errors.
    const auto few = fixes_within( exact, t0, t0 + tf::Duration::from_seconds( 150 ) );
    CHECK( few.epochs.size() == 5 );
    CHECK(
        polynomial_state( m, few, t0 ).error().message ==
        "5 fixes within 600 s of 2026-01-02T00:00:00.000000000 TDB; the polynomial needs at least 6" );
}

TEST_CASE( "Fixes from SP3 and within an arc (spec 0015)", "[estimation]" )
{
    tf::Sp3Satellite satellite{ .id = "L47", .records = {} };
    for ( int i = 0; i < 4; ++i )
    {
        satellite.records.push_back(
            { .t = gps( "2026-01-02T00:00:00 GPS" ) + tf::Duration::from_seconds( 10 * i ),
              .r = Vec3d{ 7000.0 + i, 0.0, 0.0 },
              .v = Vec3d{ 0.0, 7.5, 0.0 } } );
    }
    const FixSet both = fixes_from_sp3( satellite, 1e-3, 1e-6 );
    CHECK( both.epochs.size() == 4 );
    CHECK( both.positions[3] == Vec3d{ 7003.0, 0.0, 0.0 } );
    CHECK( both.velocities.size() == 4 );
    CHECK( both.sigma_r == 1e-3 );
    CHECK( both.sigma_v == 1e-6 );
    satellite.records[2].v.reset();
    CHECK( fixes_from_sp3( satellite, 1e-3, 0.0 ).velocities.empty() );
    // The TDB epoch of a GPS epoch reads 51.184 s (19 s + 32.184 s) and under 2 ms later: records 1 and 2.
    const Tdb start = tdb( "2026-01-02T00:01:01 TDB" );
    const FixSet within = fixes_within( both, start, start + tf::Duration::from_seconds( 15 ) );
    REQUIRE( within.epochs.size() == 2 );
    CHECK( within.epochs[0] == satellite.records[1].t );
    CHECK( within.velocities.size() == 2 );
}

} // namespace lunorbit_unity_id
