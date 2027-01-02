// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Orbit determination from ground stations' tracking (spec 0043 tests 3 to 6): an orbit and its drag recovered without
// noise; the estimation error against the formal covariance over many seeds; a station's bias; tracking and fixes
// together; outliers of one kind; the prediction of an estimate with biases; errors.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <string>
#include <utility>
#include <vector>

#include <Eigen/LU>
#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/host/trajectory.hpp"
#include "lunorbit/estimation/host/fixes.hpp"
#include "lunorbit/estimation/host/od.hpp"
#include "lunorbit/estimation/host/prediction.hpp"
#include "lunorbit/estimation/host/tracking.hpp"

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

constexpr double deg = std::numbers::pi / 180.0;
constexpr double true_cd = 2.5;

const dyn::Model& tracked_model()
{
    static const dyn::Model m = leo_model();
    return m;
}

Tdb arc_start()
{
    return tdb( "2026-01-02T00:00:00 TDB" );
}

Tdb arc_end()
{
    return arc_start() + tf::Duration::from_hours( 6 );
}

// The truth: the estimation model with another drag coefficient.
StateAt true_states()
{
    static const auto path = []
    {
        const std::vector< double > p{ 0.0, true_cd, 0.0, 0.0 }; // aN, Cd, aR, aT
        const auto f = tracked_model().dynamics( std::span< const double >{ p } ).value();
        return dyn::propagate( f, { .rtol = 1e-13, .atol = 1e-13 }, arc_start(), leo400(), arc_end() ).value();
    }();
    return []( const Tdb& t ) { return path.state( t ); };
}

std::vector< TrackingStation > three_stations()
{
    std::vector< TrackingStation > out{
        tracking_station( "weilheim", { .latitude = 47.88 * deg, .longitude = 11.08 * deg, .height = 0.66 } ),
        tracking_station( "hawaii", { .latitude = 19.014 * deg, .longitude = -155.663 * deg, .height = 0.37 } ),
        tracking_station( "perth", { .latitude = -31.803 * deg, .longitude = 115.885 * deg, .height = 0.03 } )
    };
    for ( TrackingStation& s : out )
    {
        s.mask = 5.0 * deg;
    }
    return out;
}

// Six hours of range (5 m), range rate over 5 s (1 mm/s) and angles (0.01 deg), every 20 s.
Tracking campaign( std::uint64_t seed, bool troposphere = false )
{
    std::vector< Tdb > epochs;
    for ( Tdb t = arc_start(); !( arc_end() < t ); t = t + tf::Duration::from_seconds( 20 ) )
    {
        epochs.push_back( t );
    }
    TrackingNoise noise{ .count = 5.0, .troposphere = troposphere };
    noise.sigma = { 5e-3, 0.0, 1e-6, 0.01 * deg, 0.01 * deg };
    return simulate_tracking(
               three_stations(), epochs, tracked_model().earth_orientation(), arc_start(), true_states(), noise, seed )
        .value();
}

// The same without its noise, the sigmas kept.
Tracking exact( Tracking t )
{
    for ( std::size_t i = 0; i < t.measurements.size(); ++i )
    {
        t.measurements[i].value =
            tracking_value( t, i, tracked_model().earth_orientation(), true_states() ).value().value;
    }
    return t;
}

OdProblem tracked_problem( Tracking t )
{
    return { .model = &tracked_model(),
             .t0 = arc_start(),
             .t1 = arc_end(),
             .x0 = leo400(),
             .estimated = { { .name = "Cd" } },
             .tracking = std::move( t ) };
}

} // namespace

TEST_CASE( "Tracking: an orbit and its drag from the stations alone, without noise", "[estimation][od][tracking]" )
{
    const Tracking t = exact( campaign( 1 ) );
    INFO( t.measurements.size() << " measurements" );
    REQUIRE( t.measurements.size() > 300 );
    for ( std::size_t s = 0; s < 3; ++s )
    {
        REQUIRE( std::ranges::count( t.measurements, s, &TrackingMeasurement::station ) > 50 );
    }
    OdProblem p = tracked_problem( t );
    p.x0.head< 3 >() += Vec3d{ 0.6, -0.5, 0.6 }; // 1 km and 1 m/s off
    p.x0.tail< 3 >() += Vec3d{ -0.6e-3, 0.5e-3, 0.6e-3 };
    const auto od = estimate( p, { .integrator = dyn::Options{ .rtol = 1e-13, .atol = 1e-13 } } );
    INFO( ( od ? "" : od.error().message ) );
    REQUIRE( od );
    CHECK( od->converged );
    CHECK( ( od->x0 - leo400() ).head< 3 >().norm() < 1e-8 ); // km
    CHECK( ( od->x0 - leo400() ).tail< 3 >().norm() < 1e-11 );
    CHECK( std::fabs( od->parameters.at( "Cd" )[0] - true_cd ) < 1e-6 );
    CHECK( od->measurements == t.measurements.size() );
    REQUIRE( od->tracking.size() == t.measurements.size() );
    CHECK( od->edited == 0 );
    CHECK( od->rms < 1e-4 );
    CHECK( od->residuals.empty() );
    CHECK(
        std::ranges::all_of(
            od->tracking, []( const TrackingResidual& r ) { return r.used && r.elevation > 4.9 * deg; } ) );
}

TEST_CASE( "Tracking: the estimation error against the formal covariance", "[estimation][od][tracking]" )
{
    Eigen::VectorXd truth( 7 );
    truth << leo400(), true_cd;
    constexpr int seeds = 30;
    double sum = 0.0;
    double variance = 0.0;
    for ( int seed = 1; seed <= seeds; ++seed )
    {
        const auto od = estimate( tracked_problem( campaign( static_cast< std::uint64_t >( seed ) ) ) ).value();
        const Eigen::VectorXd e = od.q - truth;
        sum += e.dot( od.covariance.ldlt().solve( e ) );
        variance += od.variance_factor;
    }
    // chi squared of 7: a mean of 7, its own deviation over 30 seeds 0.68.
    INFO( "mean chi squared " << sum / seeds << ", mean variance factor " << variance / seeds );
    CHECK( std::fabs( sum / seeds - 7.0 ) < 2.1 );
    CHECK( std::fabs( variance / seeds - 1.0 ) < 0.05 );
}

TEST_CASE( "Tracking: a station's bias estimated, known, or left in its residuals", "[estimation][od][tracking]" )
{
    Tracking t = campaign( 3 );
    constexpr double bias = 0.05; // km, ten times the noise
    for ( TrackingMeasurement& m : t.measurements )
    {
        if ( m.station == 1 && m.kind == TrackingKind::Range )
        {
            m.value += bias;
        }
    }
    OdProblem p = tracked_problem( t );
    const auto without = estimate( p, { .edit = 0.0 } ).value();
    CHECK( without.rms > 1.5 );
    p.biases = { { .station = 1, .kind = TrackingKind::Range, .sigma = 0.1 },
                 { .station = 0, .kind = TrackingKind::RangeRate } };
    const auto od = estimate( p ).value();
    REQUIRE( od.columns.size() == 9 );
    CHECK( od.columns[7] == "bias[hawaii.range]" );
    CHECK( od.columns[8] == "bias[weilheim.range_rate]" );
    REQUIRE( od.biases.size() == 2 );
    CHECK( od.biases[0].station == "hawaii" );
    INFO(
        "bias " << od.biases[0].value << " +- " << od.biases[0].sigma << " km; rms " << od.rms << " for "
                << without.rms );
    CHECK( od.biases[0].sigma > 0.0 );
    CHECK( od.biases[0].sigma < 5e-3 );
    CHECK( std::fabs( od.biases[0].value - bias ) < 4.0 * od.biases[0].sigma );
    CHECK( std::fabs( od.biases[1].value ) < 4.0 * od.biases[1].sigma );
    CHECK( std::fabs( od.rms - 1.0 ) < 0.1 );
    // As known: not a column, and the same fit as with the bias taken off the measurements.
    p.biases = { { .station = 1, .kind = TrackingKind::Range, .value = bias, .estimated = false } };
    const auto known = estimate( p ).value();
    CHECK( known.columns.size() == 7 );
    CHECK( known.biases[0].value == bias );
    CHECK( known.biases[0].sigma == 0.0 );
    const auto clean = estimate( tracked_problem( campaign( 3 ) ) ).value();
    CHECK( ( known.x0 - clean.x0 ).head< 3 >().norm() < 1e-8 );

    // The prediction maps the covariance of the columns the orbit has; a bias is none of them.
    const auto later = predict( tracked_model(), od, { .to = arc_end() + tf::Duration::from_hours( 2 ) } );
    INFO( ( later ? "" : later.error().message ) );
    REQUIRE( later );
    const auto x = od.arc.state( arc_end() ).value();
    Eigen::MatrixXd j = Eigen::MatrixXd::Zero( 6, od.q.size() );
    for ( int c = 0; c < 6; ++c )
    {
        for ( std::size_t k = 0; k < x[c].columns(); ++k )
        {
            j( c, static_cast< Eigen::Index >( k ) ) = x[c].d[k];
        }
    }
    const Mat6d mapped = j * od.covariance * j.transpose();
    const Mat6d predicted = later->state_covariance( arc_end() ).value();
    CHECK( ( predicted - mapped ).cwiseAbs().maxCoeff() < 1e-9 * mapped.cwiseAbs().maxCoeff() );
}

TEST_CASE( "Tracking: with fixes beside it the information of both", "[estimation][od][tracking]" )
{
    const Tracking t = campaign( 5 );
    const auto epochs = fix_epochs( arc_start(), arc_end(), tf::Duration::from_minutes( 5 ) );
    FixSet fixes{ .epochs = epochs, .positions = {}, .velocities = {}, .sigma_r = 0.01, .sigma_v = 0.0 };
    Gaussian noise{ 11 };
    for ( const Gps& e : epochs )
    {
        const Tdb tau = tdb_of( e );
        Vec3d r = to_itrf( itrf_map( tracked_model().earth_orientation(), tau ).value(), true_states()( tau ).value() )
                      .head< 3 >();
        for ( int i = 0; i < 3; ++i )
        {
            r[i] += fixes.sigma_r * noise();
        }
        fixes.positions.push_back( r );
    }
    OdProblem p = tracked_problem( t );
    const auto stations = estimate( p ).value();
    p.fixes = fixes;
    const auto both = estimate( p ).value();
    p.tracking = {};
    const auto receiver = estimate( p ).value();
    CHECK( both.measurements == stations.measurements + receiver.measurements );
    CHECK( both.used.size() == fixes.epochs.size() );
    CHECK( both.tracking.size() == t.measurements.size() );
    // In units of the combined sigmas, as the columns' sizes differ by 1e9.
    const Eigen::VectorXd s = both.covariance.diagonal().cwiseSqrt();
    const auto information = [&]( const Eigen::MatrixXd& c )
    {
        return Eigen::MatrixXd{ s.asDiagonal() *
                                Eigen::MatrixXd{
                                    ( s.cwiseInverse().asDiagonal() * c * s.cwiseInverse().asDiagonal() ).inverse() } *
                                s.cwiseInverse().asDiagonal() };
    };
    const Eigen::MatrixXd sum = information( stations.covariance ) + information( receiver.covariance );
    const Eigen::MatrixXd total = information( both.covariance );
    for ( Eigen::Index i = 0; i < 7; ++i )
    {
        INFO( "column " << i << ": " << sum( i, i ) << " against " << total( i, i ) );
        CHECK( std::fabs( sum( i, i ) / total( i, i ) - 1.0 ) < 1e-3 );
    }
}

TEST_CASE( "Tracking: outliers of one kind are edited in that kind", "[estimation][od][tracking]" )
{
    Tracking t = campaign( 7 );
    std::vector< std::size_t > wrong;
    std::size_t k = 0;
    for ( std::size_t i = 0; i < t.measurements.size(); ++i )
    {
        TrackingMeasurement& m = t.measurements[i];
        if ( m.kind == TrackingKind::RangeRate && ++k % 12 == 0 )
        {
            m.value += ( k % 24 == 0 ? 1.0 : -1.0 ) * 1e-4; // 100 sigma
            wrong.push_back( i );
        }
    }
    REQUIRE( wrong.size() > 3 );
    const auto od = estimate( tracked_problem( t ) ).value();
    CHECK( od.converged );
    for ( const std::size_t i : wrong )
    {
        CHECK_FALSE( od.tracking[i].used );
    }
    std::size_t edited = 0;
    for ( std::size_t i = 0; i < t.measurements.size(); ++i )
    {
        edited += od.tracking[i].used ? 0U : 1U;
    }
    CHECK( od.edited == edited );
    CHECK( edited < wrong.size() + 4 ); // beyond four sigma by chance: 6e-5 of the measurements
    CHECK( std::isinf( od.tracking_thresholds[static_cast< std::size_t >( TrackingKind::RangeOneWay )] ) );
    CHECK( od.tracking_thresholds[static_cast< std::size_t >( TrackingKind::Range )] < 6.0 );
}

TEST_CASE( "Tracking: from a first state twenty kilometres off", "[estimation][od][tracking]" )
{
    // 20 km and 20 m/s, an along-track error of some 2000 km at the arc's end: whole steps lead away, parts of them do
    // not.
    const Tracking t = campaign( 11 );
    const auto near = estimate( tracked_problem( t ) ).value();
    const double sigma = std::sqrt( near.covariance.topLeftCorner( 3, 3 ).trace() );
    for ( const double sign : { 1.0, -1.0 } )
    {
        OdProblem p = tracked_problem( t );
        p.x0.head< 3 >() += sign * Vec3d{ 13.0, -7.0, 13.0 };
        p.x0.tail< 3 >() += sign * Vec3d{ -0.007, 0.013, 0.013 };
        const auto far = estimate( p );
        INFO( ( far ? "" : far.error().message ) );
        REQUIRE( far );
        INFO( far->iterations << " iterations, rms " << far->rms );
        CHECK( far->converged );
        CHECK( ( far->x0 - near.x0 ).head< 3 >().norm() < 0.05 * sigma );
    }
    // Most of an orbit behind at the end: not found, and said so.
    OdProblem p = tracked_problem( t );
    p.x0.tail< 3 >() *= 1.03;
    const auto lost = estimate( p );
    INFO( ( lost ? std::format( "rms {}", lost->rms ) : lost.error().message ) );
    CHECK( ( lost ? !lost->converged : lost.error().message.contains( "the first state is too far off" ) ) );
}

TEST_CASE(
    "Tracking: a first state far off edits nothing that belongs to the orbit found", "[estimation][od][tracking]" )
{
    const Tracking t = campaign( 11 );
    OdProblem p = tracked_problem( t );
    p.x0.head< 3 >() += Vec3d{ 3.0, -4.0, 3.0 };
    p.x0.tail< 3 >() += Vec3d{ -3e-3, 4e-3, 3e-3 };
    const auto far = estimate( p ).value();
    const auto near = estimate( tracked_problem( t ) ).value();
    INFO( far.edited << " edited from afar in " << far.iterations << " iterations, " << near.edited << " from near" );
    CHECK( far.converged );
    CHECK( far.edited == near.edited );
    CHECK(
        ( far.x0 - near.x0 ).head< 3 >().norm() < 0.05 * std::sqrt( near.covariance.topLeftCorner( 3, 3 ).trace() ) );
}

TEST_CASE( "Tracking: an orbit through the air, and what leaving the air out does", "[estimation][od][tracking]" )
{
    OdProblem p = tracked_problem( campaign( 13, true ) );
    REQUIRE( p.tracking.troposphere );
    const auto through = estimate( p ).value();
    CHECK( through.converged );
    CHECK( std::fabs( through.rms - 1.0 ) < 0.05 );
    const Vec3d off = ( through.x0 - leo400() ).head< 3 >();
    CHECK( off.norm() < 5.0 * std::sqrt( through.covariance.topLeftCorner( 3, 3 ).trace() ) );
    p.tracking.troposphere = false;
    const auto without = estimate( p, { .max_iterations = 20 } ).value();
    INFO( "rms " << through.rms << " through the air, " << without.rms << " without" );
    CHECK( without.rms > 1.3 );
}

TEST_CASE( "Tracking: what cannot be estimated is said", "[estimation][od][tracking]" )
{
    const auto message = []( const OdProblem& p )
    {
        const auto od = estimate( p );
        return od ? std::string{} : od.error().message;
    };
    CHECK( message( tracked_problem( {} ) ).contains( "neither fixes nor tracking" ) );
    const Tracking all = campaign( 9 );
    OdProblem p = tracked_problem( all );
    p.biases = { { .station = 3 } };
    CHECK( message( p ).contains( "station 3 of 3" ) );
    p.biases = { { .station = 0 }, { .station = 0 } };
    CHECK( message( p ).contains( "weilheim.range given twice" ) );
    p.biases = { { .station = 0, .sigma = -1.0 } };
    CHECK( message( p ).contains( "sigma" ) );
    // A shorter arc: what lies outside it is named, and the campaign within it is fitted.
    p = tracked_problem( all );
    p.t1 = arc_start() + tf::Duration::from_hours( 3 );
    CHECK( message( p ).contains( "tracking.within" ) );
    p.tracking = tracking_within( all, p.t0, p.t1 );
    REQUIRE( p.tracking.measurements.size() > 50 );
    REQUIRE( p.tracking.measurements.size() < all.measurements.size() );
    CHECK( message( p ).empty() );
}

} // namespace lunorbit_unity_id
