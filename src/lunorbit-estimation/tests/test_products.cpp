// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// The predicted orbit, its covariance and the OEM product (spec 0017 tests 8 to 11): the columns of eq. (2) against
// central differences of the arc replayed in double, eq. (4) against a Monte Carlo, the frames of eqs. (5) and (6),
// the grids of the time systems and the product read back and interpolated.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <random>
#include <span>
#include <string>
#include <vector>

#include <Eigen/Cholesky>
#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/dop853.hpp"
#include "lunorbit/dynamics/empirical.hpp"
#include "lunorbit/dynamics/host/trajectory.hpp"
#include "lunorbit/estimation/host/fixes.hpp"
#include "lunorbit/estimation/host/od.hpp"
#include "lunorbit/estimation/host/prediction.hpp"
#include "lunorbit/estimation/host/products.hpp"
#include "lunorbit/math/vector_dual.hpp"
#include "lunorbit/time_frames/host/oem.hpp"

#include "od_test_models.hpp"

namespace lunorbit_unity_id
{

namespace
{

using namespace lunorbit::estimation;
using namespace lunorbit::estimation::test;
using lunorbit::Mat6d;
using lunorbit::Vec3d;
using lunorbit::Vec6d;

const dyn::Model& model()
{
    static const dyn::Model m = leo_model();
    return m;
}

// An OD of three hours of fixes (1 m, every 60 s, positions only) of the nominal model: x0, Cd and aT per 90-minute
// segment (aT with an a priori sigma). Columns: x0[0..5], Cd[0], Cd[1], aT[0], aT[1].
struct Fit
{
    Tdb t0;
    Tdb t1;
    std::vector< Tdb > boundaries;
    OdResult od;
};

const Fit& fit()
{
    static const Fit f = []
    {
        const auto& m = model();
        const Tdb t0 = tdb( "2026-01-02T00:00:00 TDB" );
        const Tdb t1 = t0 + tf::Duration::from_hours( 3 );
        auto boundaries = segment_boundaries( t0, t1, tf::Duration::from_minutes( 90 ) );
        const auto epochs = fix_epochs( t0, t1, tf::Duration::from_seconds( 60 ) );
        const auto fixes = simulate_fixes( m, t0, leo400(), epochs, { .sigma_r = 1e-3, .velocities = false }, 7 );
        const OdProblem problem{ .model = &m,
                                 .t0 = t0,
                                 .t1 = t1,
                                 .boundaries = boundaries,
                                 .x0 = leo400(),
                                 .x0_sigma = Vec6d::Zero(),
                                 .estimated = { { .name = "Cd", .per_segment = true },
                                                { .name = "aT", .per_segment = true, .sigma = 1e-9 } },
                                 .fixes = fixes.value() };
        return Fit{ .t0 = t0, .t1 = t1, .boundaries = std::move( boundaries ), .od = estimate( problem ).value() };
    }();
    return f;
}

// t_p half an hour before the arc's end; Cd of the prediction the mean over the last hour (segment 1 alone), aT 0,
// a consider sigma of 0.2 on Cd.
PredictionSettings settings( double hours )
{
    const Fit& f = fit();
    return { .from = f.t1 - tf::Duration::from_minutes( 30 ),
             .to = f.t1 + tf::Duration::from_minutes( static_cast< std::int64_t >( 60.0 * hours ) ),
             .values = { { "aT", 0.0 } },
             .mean_over = tf::Duration::from_hours( 1 ),
             .consider = { { "Cd", 0.2 } } };
}

// Eq. (2) in double: the OD's arc from q (aN and aR nominal, Cd and aT per segment) up to t_p, then the prediction
// with Cd = q[Cd[1]] + c and aT = 0; the states at the increasing epochs `at`.
std::vector< Vec6d > replay(
    const Eigen::VectorXd& q, double c, const Tdb& from, std::span< const Tdb > at, double rtol = 1e-13 )
{
    const Fit& f = fit();
    std::vector< Tdb > ends = f.boundaries;
    ends.push_back( from );
    std::vector< std::vector< double > > p;
    p.reserve( ends.size() + 1 );
    for ( std::size_t k = 0; k < ends.size(); ++k )
    {
        p.push_back( { 0.0, q[static_cast< Eigen::Index >( 6 + k )], 0.0, q[static_cast< Eigen::Index >( 8 + k )] } );
    }
    p.push_back( { 0.0, q[7] + c, 0.0, 0.0 } );
    ends.push_back( at.back() );
    std::vector< Vec6d > out;
    Vec6d x = q.head< 6 >();
    Tdb start = f.t0;
    std::size_t next = 0;
    for ( std::size_t k = 0; k < ends.size(); ++k )
    {
        if ( !( start < ends[k] ) )
        {
            continue;
        }
        const auto dynamics = model().dynamics( std::span< const double >{ p[k] } ).value();
        const auto path = dyn::propagate( dynamics, { .rtol = rtol, .atol = rtol }, start, x, ends[k] ).value();
        for ( ; next < at.size() && !( ends[k] < at[next] ); ++next )
        {
            out.push_back( path.state( at[next] ).value() );
        }
        x = path.end.x;
        start = ends[k];
    }
    return out;
}

Eigen::MatrixXd columns( const Prediction& p, const Tdb& t )
{
    const auto x = p.state_columns( t ).value();
    Eigen::MatrixXd j( 6, p.covariance.rows() );
    for ( int i = 0; i < 6; ++i )
    {
        for ( Eigen::Index c = 0; c < j.cols(); ++c )
        {
            j( i, c ) = x[i].d.get( static_cast< std::size_t >( c ) );
        }
    }
    return j;
}

// Eq. (6)'s axes as rows.
lunorbit::Mat3d rtn( const Vec6d& x )
{
    const auto axes = dyn::rtn_axes( Vec3d{ x.head< 3 >() }, Vec3d{ x.tail< 3 >() } ).axes;
    lunorbit::Mat3d q;
    for ( int i = 0; i < 3; ++i )
    {
        q.row( i ) = axes[static_cast< std::size_t >( i )].transpose();
    }
    return q;
}

OemProductSettings product_settings( const Prediction& p )
{
    return { .start = p.from,
             .stop = p.to,
             .object_name = "TEST SAT",
             .object_id = "2026-001A",
             .originator = "LUNORBIT",
             .creation_date = tf::parse_time_tag( "2026-11-13T12:00:00" ).value() };
}

} // namespace

TEST_CASE( "Prediction: the columns against central differences (spec 0017 test 8)", "[estimation][products]" )
{
    const Fit& f = fit();
    const auto s = settings( 6.0 );
    const Tdb from = s.from.value_or( f.t1 );
    const auto p = predict( model(), f.od, s );
    INFO( ( p ? "" : p.error().message ) );
    REQUIRE( p );
    REQUIRE( f.od.columns.size() == 10 );
    CHECK( f.od.columns[7] == "Cd[1]" );
    CHECK( p->columns.size() == 11 );
    CHECK( p->columns.back() == "consider:Cd" );
    CHECK( p->parameters.at( "Cd" ) == f.od.q[7] );
    CHECK( p->parameters.at( "aT" ) == 0.0 );
    CHECK( p->parameters.at( "aR" ) == 0.0 );
    // The states in the fit, at t_p and at the end of the prediction.
    const std::array< Tdb, 3 > at{ f.t0 + tf::Duration::from_hours( 1 ), from, s.to };
    // Steps large enough that the integration's noise (1e-13 of 7000 km) stays below 1e-7 of each column: Cd and c
    // enter the acceleration linearly.
    const std::array< double, 11 > h{ 1e-3, 1e-3, 1e-3, 1e-6, 1e-6, 1e-6, 0.1, 0.1, 1e-10, 1e-10, 0.1 };
    std::vector< Eigen::MatrixXd > differences( at.size(), Eigen::MatrixXd::Zero( 6, 11 ) );
    for ( Eigen::Index j = 0; j < 11; ++j )
    {
        Eigen::VectorXd plus = f.od.q;
        Eigen::VectorXd minus = f.od.q;
        const double hj = h[static_cast< std::size_t >( j )];
        double c = 0.0;
        if ( j < 10 )
        {
            plus[j] += hj;
            minus[j] -= hj;
        }
        else
        {
            c = hj;
        }
        const auto a = replay( plus, c, from, at );
        const auto b = replay( minus, -c, from, at );
        for ( std::size_t k = 0; k < at.size(); ++k )
        {
            differences[k].col( j ) = ( a[k] - b[k] ) / ( 2.0 * hj );
        }
    }
    for ( std::size_t k = 0; k < at.size(); ++k )
    {
        const Eigen::MatrixXd j = columns( *p, at[k] );
        double worst = 0.0;
        for ( Eigen::Index c = 0; c < 11; ++c )
        {
            const double scale = differences[k].col( c ).norm();
            worst = std::max( worst, ( j.col( c ) - differences[k].col( c ) ).norm() / ( scale + 1e-6 ) );
        }
        UNSCOPED_INFO( "epoch " << k << ": the largest relative difference of a column " << worst );
        CHECK( worst < 1e-6 );
    }
    // In the fit, no consider column and none of segment 1.
    CHECK( columns( *p, at[0] ).col( 10 ).norm() == 0.0 );
    CHECK( columns( *p, at[0] ).col( 7 ).norm() == 0.0 );
}

TEST_CASE( "Prediction: the covariance against a Monte Carlo (spec 0017 test 9)", "[estimation][products]" )
{
    const Fit& f = fit();
    const auto s = settings( 3.0 );
    const Tdb from = s.from.value_or( f.t1 );
    const auto p = predict( model(), f.od, s ).value();
    const std::array< Tdb, 2 > at{ from, s.to };
    const auto nominal = replay( f.od.q, 0.0, from, at, 1e-10 );
    const Eigen::MatrixXd l = f.od.covariance.llt().matrixL();
    std::mt19937_64 rng{ 17 };
    std::normal_distribution< double > normal;
    constexpr int draws = 250;
    std::array< Vec3d, 2 > sum_squares{ Vec3d::Zero(), Vec3d::Zero() };
    for ( int d = 0; d < draws; ++d )
    {
        Eigen::VectorXd z( f.od.q.size() );
        for ( double& zi : z )
        {
            zi = normal( rng );
        }
        const double c = 0.2 * normal( rng );
        const auto x = replay( f.od.q + l * z, c, from, at, 1e-10 );
        for ( std::size_t k = 0; k < at.size(); ++k )
        {
            const Vec3d e = rtn( nominal[k] ) * ( x[k] - nominal[k] ).head< 3 >();
            sum_squares[k] += e.cwiseProduct( e );
        }
    }
    for ( std::size_t k = 0; k < at.size(); ++k )
    {
        const Mat6d c = p.state_covariance( at[k] ).value();
        const lunorbit::Mat3d q = rtn( p.state( at[k] ).value() );
        const Vec3d formal = ( q * c.topLeftCorner< 3, 3 >() * q.transpose() ).diagonal().cwiseSqrt();
        const Vec3d sampled = ( sum_squares[k] / draws ).cwiseSqrt();
        UNSCOPED_INFO(
            "epoch " << k << ": sigma R, T, N [m] " << 1e3 * formal.transpose() << ", sampled "
                     << 1e3 * sampled.transpose() );
        // 250 draws: the sampled sigma within 4.5 % (one sigma) of the true one; 15 % is 3.3 sigma.
        CHECK( ( sampled - formal ).cwiseQuotient( formal ).cwiseAbs().maxCoeff() < 0.15 );
    }
    // Continuity at t_p (J_c( t_p ) = 0): over the millisecond after t_p the covariance changes as over the one before.
    const auto position = [&]( const Tdb& t ) -> lunorbit::Mat3d
    { return p.state_covariance( t ).value().topLeftCorner< 3, 3 >(); };
    const auto ms = tf::Duration::from_milliseconds( 1 );
    const double before = ( position( from ) - position( from - ms ) ).norm();
    const double after = ( position( from + ms ) - position( from ) ).norm();
    UNSCOPED_INFO( "change of the position covariance over 1 ms before t_p " << before << ", after " << after );
    CHECK( after < 1.5 * before );
}

TEST_CASE( "OEM product: the frames (spec 0017 test 10)", "[estimation][products]" )
{
    const auto p = predict( model(), fit().od, settings( 1.0 ) ).value();
    auto s = product_settings( p );
    s.frame = OemFrame::Itrf;
    s.covariance_frame = CovarianceFrame::Reference;
    const auto itrf = oem_product( p, s );
    INFO( ( itrf ? "" : itrf.error().message ) );
    REQUIRE( itrf );
    const auto& g = itrf->segments[0];
    CHECK( g.metadata.ref_frame == "ITRF2000" );
    REQUIRE( g.covariances.size() >= 2 );
    for ( std::size_t i = 0; i < g.covariances.size(); ++i )
    {
        const auto& cov = g.covariances[i];
        const Tdb t = tf::oem_epoch( cov.epoch, "UTC" ).value();
        const auto map = itrf_map( model().earth_orientation(), t ).value();
        // The state as spec 0015's fix model gives it; the covariance through its columns (to_itrf on the duals).
        const auto x = p.state_columns( t ).value();
        const auto y = to_itrf( map, x );
        const Vec6d fix = lunorbit::math::values( y );
        CHECK( ( g.states[5 * i].x - fix ).norm() < 1e-12 );
        Eigen::MatrixXd j( 6, p.covariance.rows() );
        for ( int r = 0; r < 6; ++r )
        {
            for ( Eigen::Index c = 0; c < j.cols(); ++c )
            {
                j( r, c ) = y[r].d.get( static_cast< std::size_t >( c ) );
            }
        }
        const Mat6d expected = j * p.covariance * j.transpose();
        CHECK( ( cov.matrix - expected ).norm() < 1e-10 * expected.norm() );
        CHECK( cov.frame.empty() );
    }
    // RTN: the variances of the projections of the GCRF covariance on the axes of the state.
    const auto gcrf = oem_product( p, product_settings( p ) ).value();
    for ( const auto& cov : gcrf.segments[0].covariances )
    {
        const Tdb t = tf::oem_epoch( cov.epoch, "UTC" ).value();
        const Vec6d x = p.state( t ).value();
        const Mat6d c = p.state_covariance( t ).value();
        const auto axes = dyn::rtn_axes( Vec3d{ x.head< 3 >() }, Vec3d{ x.tail< 3 >() } ).axes;
        for ( int a = 0; a < 3; ++a )
        {
            const Vec3d e = axes[static_cast< std::size_t >( a )];
            const double position = e.dot( c.topLeftCorner< 3, 3 >() * e );
            const double velocity = e.dot( c.bottomRightCorner< 3, 3 >() * e );
            CHECK( std::abs( cov.matrix( a, a ) - position ) < 1e-12 * position );
            CHECK( std::abs( cov.matrix( a + 3, a + 3 ) - velocity ) < 1e-12 * velocity );
        }
        CHECK( cov.frame == "RTN" );
    }
}

TEST_CASE( "OEM product: grids of the time systems (spec 0017 test 11)", "[estimation][products]" )
{
    using detail::products_impl::grid;
    const auto utc = []( std::string_view text )
    { return tf::oem_epoch( tf::parse_time_tag( text ).value(), "UTC" ).value(); };
    // UTC across the leap second of 2016-12-31: labels every minute, 61 s between 23:59:00 and 00:00:00.
    OemProductSettings s{ .start = utc( "2016-12-31T23:58:00" ), .stop = utc( "2017-01-01T00:02:00" ) };
    const auto g = grid( s ).value();
    REQUIRE( g.size() == 5 );
    std::vector< Tdb > t;
    t.reserve( g.size() );
    for ( const auto label : g )
    {
        t.push_back(
            tf::oem_epoch( tf::detail::calendar_from_offset( tf::Duration::from_seconds( label ) ), "UTC" ).value() );
    }
    CHECK( t.front() == s.start );
    // In TDB, to the rate of TDB - TT (3e-10).
    CHECK( std::abs( ( t[2] - t[1] ).to_seconds() - 61.0 ) < 1e-7 );
    CHECK( std::abs( ( t[1] - t[0] ).to_seconds() - 60.0 ) < 1e-7 );
    CHECK( std::abs( ( t[3] - t[2] ).to_seconds() - 60.0 ) < 1e-7 );
    // GPS: the first tag the next whole minute; the last at or before stop.
    s = { .start = tdb_of( gps( "2026-01-02T00:00:30.5 GPS" ) ),
          .stop = tdb_of( gps( "2026-01-02T00:03:59 GPS" ) ),
          .time_system = "GPS" };
    const auto h = grid( s ).value();
    REQUIRE( h.size() == 3 );
    CHECK(
        tf::detail::calendar_from_offset( tf::Duration::from_seconds( h[0] ) ) ==
        tf::parse_time_tag( "2026-01-02T00:01:00" ).value() );
    // TDB: start on the grid is the first tag.
    s = { .start = tdb( "2026-01-02T00:00:00 TDB" ), .stop = tdb( "2026-01-02T00:10:00 TDB" ), .time_system = "TDB" };
    CHECK( grid( s ).value().size() == 11 );
    s.step = 0;
    CHECK_FALSE( grid( s ) );
}

TEST_CASE( "OEM product: the message read back and interpolated (spec 0017 test 11)", "[estimation][products]" )
{
    const auto p = predict( model(), fit().od, settings( 6.0 ) ).value();
    const auto oem = oem_product( p, product_settings( p ) );
    INFO( ( oem ? "" : oem.error().message ) );
    REQUIRE( oem );
    const auto& g = oem->segments[0];
    CHECK( g.metadata.center_name == "EARTH" );
    CHECK( g.metadata.ref_frame == "GCRF" );
    CHECK( g.metadata.time_system == "UTC" );
    CHECK( g.metadata.interpolation == "LAGRANGE" );
    CHECK( g.metadata.interpolation_degree == 8 );
    CHECK( g.metadata.start_time == g.states.front().epoch );
    CHECK( g.metadata.stop_time == g.states.back().epoch );
    // t_p = 02:30:00 TDB is 02:28:50.8 UTC: the first tag 02:29:00; 6.5 hours of minutes.
    CHECK( g.states.front().epoch == tf::parse_time_tag( "2026-01-02T02:29:00" ).value() );
    CHECK( g.states.size() == 390 );
    CHECK( g.covariances.size() == 78 );
    CHECK( g.covariances[1].epoch == g.states[5].epoch );
    REQUIRE( g.covariance_comments.size() == 1 );
    CHECK( g.covariance_comments[0].find( "consider sigmas Cd 0.2" ) != std::string::npos );
    const auto text = tf::format_oem( *oem );
    REQUIRE( text );
    const auto back = tf::parse_oem( *text );
    REQUIRE( back );
    const auto& b = back->segments[0];
    double worst = 0.0;
    for ( std::size_t i = 0; i + 1 < b.states.size(); i += 7 )
    {
        const auto mid = tf::detail::calendar_from_offset(
            tf::detail::calendar_offset( b.states[i].epoch ) + tf::Duration::from_seconds( 30 ) );
        const Vec6d x = tf::interpolate( b, mid ).value();
        const Vec6d truth = p.state( tf::oem_epoch( mid, "UTC" ).value() ).value();
        worst = std::max( worst, ( x - truth ).head< 3 >().norm() );
    }
    UNSCOPED_INFO( "interpolated at the midpoints: " << 1e6 * worst << " mm" );
    CHECK( worst < 1e-6 );
    // Errors: outside the prediction; no originator.
    auto s = product_settings( p );
    s.stop = p.to + tf::Duration::from_seconds( 1 );
    CHECK_FALSE( oem_product( p, s ) );
    s = product_settings( p );
    s.originator.clear();
    CHECK_FALSE( oem_product( p, s ) );
    auto bad = settings( 1.0 );
    bad.values["Cx"] = 1.0;
    CHECK_FALSE( predict( model(), fit().od, bad ) );
    bad = settings( 1.0 );
    bad.from = fit().t1 + tf::Duration::from_seconds( 1 );
    CHECK_FALSE( predict( model(), fit().od, bad ) );
}

TEST_CASE(
    "Prediction from a state: the OD's prediction again, the parameters pinned (spec 0021 revision 3)",
    "[estimation][products]" )
{
    // With every estimated parameter given a value, the OD's columns reach the prediction through the state at t_p
    // alone: a prediction from that state and its covariance is the same orbit with the same covariance.
    const Fit& f = fit();
    auto s = settings( 3.0 );
    s.values = { { "Cd", 1.1 }, { "aT", 0.0 } };
    s.covariance_scale = 1.0;
    const Tdb from = s.from.value_or( f.t1 );
    const auto by_od = predict( model(), f.od, s ).value();
    const StateStart start{ .epoch = from,
                            .x = by_od.state( from ).value(),
                            .covariance = by_od.state_covariance( from ).value() };
    const auto by_state = predict_from_state( model(), start, s ).value();
    CHECK( by_state.od == nullptr );
    for ( const Tdb t : { from + tf::Duration::from_hours( 1 ), s.to } )
    {
        const Vec6d a = by_od.state( t ).value();
        const Vec6d b = by_state.state( t ).value();
        CHECK( ( a - b ).cwiseAbs().maxCoeff() < 1e-9 );
        const Mat6d ca = by_od.state_covariance( t ).value();
        const Mat6d cb = by_state.state_covariance( t ).value();
        CHECK( ( ca - cb ).cwiseAbs().maxCoeff() < 1e-9 * ca.cwiseAbs().maxCoeff() );
    }
    // The start's epoch is the prediction's.
    auto other = s;
    other.from = from + tf::Duration::from_minutes( 1 );
    CHECK_FALSE( predict_from_state( model(), start, other ) );
}

TEST_CASE( "Prediction: a parameter in steps of its own (spec 0015 test 18)", "[estimation][products][steps]" )
{
    // Four hours in half-hour segments, Cd in two-hour steps: two values of four segments each.
    const auto& m = model();
    const Tdb t0 = tdb( "2026-01-02T00:00:00 TDB" );
    const Tdb t1 = t0 + tf::Duration::from_hours( 4 );
    const auto boundaries = segment_boundaries( t0, t1, tf::Duration::from_minutes( 30 ) );
    const auto epochs = fix_epochs( t0, t1, tf::Duration::from_seconds( 60 ) );
    const auto fixes = simulate_fixes( m, t0, leo400(), epochs, { .sigma_r = 1e-3, .velocities = false }, 7 );
    const OdProblem problem{ .model = &m,
                             .t0 = t0,
                             .t1 = t1,
                             .boundaries = boundaries,
                             .x0 = leo400(),
                             .x0_sigma = Vec6d::Zero(),
                             .estimated = { { .name = "Cd", .per_segment = true, .step = 7200.0 } },
                             .fixes = fixes.value() };
    const auto od = estimate( problem ).value();
    const std::vector< double >& cd = od.parameters.at( "Cd" );
    REQUIRE( cd.size() == 2 );
    REQUIRE( std::abs( cd[0] - cd[1] ) > 1e-6 ); // the noise's: the two differ

    // Eq. (3): the mean over the segments whose middle lies in the last three hours: two of the first step, four of
    // the second.
    PredictionSettings s{ .from = t1, .to = t1 + tf::Duration::from_hours( 1 ) };
    s.mean_over = tf::Duration::from_hours( 3 );
    const auto three = predict( m, od, s ).value();
    CHECK( std::abs( three.parameters.at( "Cd" ) - ( 2.0 * cd[0] + 4.0 * cd[1] ) / 6.0 ) <= 1e-14 );
    // The last hour: the second step alone. The whole arc: both alike.
    s.mean_over = tf::Duration::from_hours( 1 );
    CHECK( predict( m, od, s ).value().parameters.at( "Cd" ) == cd[1] );
    s.mean_over = tf::Duration::from_hours( 4 );
    CHECK( std::abs( predict( m, od, s ).value().parameters.at( "Cd" ) - 0.5 * ( cd[0] + cd[1] ) ) <= 1e-14 );
}

TEST_CASE( "Prediction: a consider sigma relative to the value (spec 0017 revision 2)", "[estimation][products]" )
{
    const auto& m = model();
    const Fit& f = fit();
    const PredictionSettings absolute = settings( 6.0 );
    const auto by_sigma = predict( m, f.od, absolute ).value();
    const double cd = by_sigma.parameters.at( "Cd" );
    // The same consider sigma given as a share of the prediction's Cd.
    PredictionSettings relative = absolute;
    relative.consider.clear();
    relative.consider_relative = { { "Cd", 0.2 / cd } };
    const auto by_share = predict( m, f.od, relative ).value();
    CHECK( std::abs( by_share.consider.at( "Cd" ) - 0.2 ) <= 1e-14 );
    CHECK( by_share.columns == by_sigma.columns );
    const Tdb at = absolute.to;
    const Mat6d a = by_sigma.state_covariance( at ).value();
    const Mat6d b = by_share.state_covariance( at ).value();
    CHECK( ( a - b ).cwiseAbs().maxCoeff() <= 1e-12 * a.cwiseAbs().maxCoeff() );
    // Twice the share, twice the consider sigma.
    relative.consider_relative = { { "Cd", 0.4 / cd } };
    CHECK( std::abs( predict( m, f.od, relative ).value().consider.at( "Cd" ) - 0.4 ) <= 1e-14 );
    // One or the other; not negative.
    relative.consider = { { "Cd", 0.2 } };
    const auto both = predict( m, f.od, relative );
    REQUIRE( !both );
    CHECK( both.error().message == "consider 'Cd': a sigma or a relative one, not both" );
    relative.consider.clear();
    relative.consider_relative = { { "Cd", -0.1 } };
    CHECK_FALSE( predict( m, f.od, relative ) );
}

TEST_CASE(
    "OEM of states: a prediction's states at the grid's tags give its product (spec 0042 section 4.5 part 4, test 1)",
    "[estimation][products]" )
{
    const auto p = predict( model(), fit().od, settings( 1.0 ) ).value();
    const std::string center = model().description().dynamics.center;
    for ( const OemFrame frame : { OemFrame::Gcrf, OemFrame::Itrf } )
    {
        auto s = product_settings( p );
        s.frame = frame;
        s.covariance_every = 0;
        s.comments = { "a comment" };
        // A break between two tags: a manoeuvre's.
        s.breaks = { p.from + tf::Duration::from_seconds( 1000 ) + tf::Duration::from_microseconds( 500000 ) };
        const auto product = oem_product( p, s ).value();
        const auto tags = oem_tags( s ).value();
        std::vector< Vec6d > states;
        for ( const OemTag& tag : tags )
        {
            CHECK( tf::oem_epoch( tag.tag, s.time_system ).value() == tag.epoch );
            const Tdb t = std::clamp( tag.epoch, p.t0, p.to );
            Vec6d x = p.state( t ).value();
            if ( frame == OemFrame::Itrf )
            {
                x = detail::products_impl::itrf_transform( itrf_map( model().earth_orientation(), t ).value() ) * x;
            }
            states.push_back( x );
        }
        const auto made = states_oem( s, states, center );
        INFO( ( made ? std::string{} : made.error().message ) );
        REQUIRE( made );
        REQUIRE( product.segments.size() == 2 );
        REQUIRE( made->segments.size() == 2 );
        for ( std::size_t k = 0; k < 2; ++k )
        {
            const auto& ours = made->segments[k];
            const auto& theirs = product.segments[k];
            REQUIRE( ours.states.size() == theirs.states.size() );
            for ( std::size_t i = 0; i < ours.states.size(); ++i )
            {
                CHECK( ours.states[i].x == theirs.states[i].x ); // to the bit
            }
            CHECK( ours.covariances.empty() );
        }
        // The message is the product's, character by character: the header, the metadata, the tags.
        CHECK( tf::format_oem( *made ).value() == tf::format_oem( product ).value() );
    }

    // A break at a tag: the product keeps the tag in the earlier segment (spec 0019: the state there is the one
    // before the manoeuvre), a flight's states start the new segment with it (its state there is the one after).
    auto s = product_settings( p );
    s.covariance_every = 0;
    const auto tags = oem_tags( s ).value();
    REQUIRE( tags.size() > 20 );
    s.breaks = { tags[10].epoch };
    const std::vector< Vec6d > zeros( tags.size(), Vec6d{ Vec6d::Zero() } );
    const auto product = oem_product( p, s ).value();
    const auto made = states_oem( s, zeros, center ).value();
    REQUIRE( product.segments.size() == 2 );
    REQUIRE( made.segments.size() == 2 );
    CHECK( product.segments[0].states.size() == 11 );
    CHECK( made.segments[0].states.size() == 10 );
    CHECK( made.segments[1].metadata.center_name == "EARTH" );
    // A short segment keeps a lower degree (spec 0019), as the product's.
    s.breaks = { tags[3].epoch };
    CHECK( states_oem( s, zeros, center ).value().segments[0].metadata.interpolation_degree == 2 );

    // The states are one a tag; the standard's required fields.
    const std::vector< Vec6d > fewer( tags.size() - 1, Vec6d{ Vec6d::Zero() } );
    const auto short_of = states_oem( s, fewer, center );
    REQUIRE( !short_of );
    CHECK( short_of.error().message.contains( "time tags" ) );
    auto nameless = s;
    nameless.object_name.clear();
    CHECK_FALSE( states_oem( nameless, zeros, center ) );
    CHECK_FALSE( states_oem( s, zeros, "" ) );
}

} // namespace lunorbit_unity_id
