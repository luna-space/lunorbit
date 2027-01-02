// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Orbit determination from fixes (spec 0015 tests 4 to 9): noise-free closed loop, the statistics of the estimation
// error against the formal covariance, a truth richer than the estimation model, errors, data editing, and a day from
// the fixes alone.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <format>
#include <random>
#include <span>
#include <string>
#include <utility>
#include <vector>

#include <Eigen/LU>
#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/dop853.hpp"
#include "lunorbit/dynamics/host/trajectory.hpp"
#include "lunorbit/estimation/host/fixes.hpp"
#include "lunorbit/estimation/host/od.hpp"
#include "lunorbit/estimation/host/prediction.hpp"
#include "lunorbit/math/vector_dual.hpp"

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

// The truth's parameter values: Cd 2.5 instead of 2.2, empirical components per 90-minute segment, aT zero.
struct Truth
{
    double cd{ 2.5 };
    std::vector< double > radial;
    std::vector< double > cross_track;
    std::vector< double > drag; // Cd per segment; empty: cd in all
};

Truth truth_values( std::size_t segments )
{
    Truth t;
    for ( std::size_t k = 0; k < segments; ++k )
    {
        t.radial.push_back( 2e-9 * std::sin( 0.7 * static_cast< double >( k ) + 0.3 ) );
        t.cross_track.push_back( 1.5e-9 * std::cos( 1.3 * static_cast< double >( k ) ) );
    }
    return t;
}

// Fixes of a truth that is the estimation model with the given values per segment: the arc propagated piece by piece
// in double (plain DOP853 at 1e-13), as the simulator would on one model.
FixSet chained_fixes(
    const dyn::Model& model, const Tdb& t0, const Vec6d& x0, const std::vector< Tdb >& boundaries, const Truth& truth,
    const std::vector< Gps >& epochs )
{
    std::vector< Tdb > ends = boundaries;
    const Tdb t1 = tdb_of( epochs.back() );
    ends.push_back( t1 );
    FixSet out{ .epochs = epochs, .positions = {}, .velocities = {}, .sigma_r = 1e-3, .sigma_v = 1e-6 };
    Vec6d x = x0;
    Tdb start = t0;
    std::size_t next = 0;
    for ( std::size_t k = 0; k < ends.size(); ++k )
    {
        const double cd = truth.drag.empty() ? truth.cd : truth.drag[k];
        const std::vector< double > p{ truth.cross_track[k], cd, truth.radial[k], 0.0 }; // aN, Cd, aR, aT
        const auto f = model.dynamics( std::span< const double >{ p } ).value();
        const auto path = dyn::propagate( f, { .rtol = 1e-13, .atol = 1e-13 }, start, x, ends[k] ).value();
        for ( ; next < epochs.size() && !( ends[k] < tdb_of( epochs[next] ) ); ++next )
        {
            const Tdb tau = tdb_of( epochs[next] );
            const Vec6d fix = to_itrf( itrf_map( model.earth_orientation(), tau ).value(), path.state( tau ).value() );
            out.positions.emplace_back( fix.head< 3 >() );
            out.velocities.emplace_back( fix.tail< 3 >() );
        }
        x = path.end.x;
        start = ends[k];
    }
    return out;
}

const dyn::Model& model()
{
    static const dyn::Model m = leo_model();
    return m;
}

} // namespace

TEST_CASE( "Orbit determination: noise-free closed loop (spec 0015 test 4)", "[estimation][od]" )
{
    const auto& m = model();
    const Tdb t0 = tdb( "2026-01-02T00:00:00 TDB" );
    const Tdb t1 = t0 + tf::Duration::from_hours( 12 );
    const auto boundaries = segment_boundaries( t0, t1, tf::Duration::from_minutes( 90 ) );
    REQUIRE( boundaries.size() == 7 );
    const Truth truth = truth_values( boundaries.size() + 1 );
    const auto epochs = fix_epochs( t0, t1, tf::Duration::from_seconds( 30 ) );
    const FixSet fixes = chained_fixes( m, t0, leo400(), boundaries, truth, epochs );

    // From a start 1 km and 1 m/s off, Cd and the components at their nominal values; aT (truly zero) with an a priori
    // sigma, since a constant along-track push per segment and Cd are nearly the same signal.
    Vec6d guess = leo400();
    guess.head< 3 >() += Vec3d{ 0.6, -0.5, 0.6 };
    guess.tail< 3 >() += Vec3d{ -0.6e-3, 0.5e-3, 0.6e-3 };
    const OdProblem problem{ .model = &m,
                             .t0 = t0,
                             .t1 = t1,
                             .boundaries = boundaries,
                             .x0 = guess,
                             .x0_sigma = Vec6d::Zero(),
                             .estimated = { { .name = "Cd" },
                                            { .name = "aR", .per_segment = true },
                                            { .name = "aT", .per_segment = true, .sigma = 1e-9 },
                                            { .name = "aN", .per_segment = true } },
                             .fixes = fixes };
    const auto od = estimate( problem, { .integrator = dyn::Options{ .rtol = 1e-13, .atol = 1e-13 } } );
    INFO( ( od ? "" : od.error().message ) );
    REQUIRE( od );
    CHECK( od->columns.size() == 6 + 1 + 3 * 8 );
    // In the model's order of the parameters: aN, Cd, aR, aT.
    CHECK( od->columns[6] == "aN[0]" );
    CHECK( od->columns[14] == "Cd" );
    CHECK( od->columns[15] == "aR[0]" );
    double e_state = 0.0;
    for ( std::size_t i = 0; i < epochs.size(); i += 10 )
    {
        const Tdb tau = tdb_of( epochs[i] );
        const Vec6d x = lunorbit::math::values( od->arc.state( tau ).value() );
        const Vec6d fix = to_itrf( itrf_map( m.earth_orientation(), tau ).value(), x );
        e_state = std::max( e_state, ( fix.head< 3 >() - fixes.positions[i] ).norm() );
    }
    double e_parameters = std::abs( od->parameters.at( "Cd" )[0] - truth.cd ) / truth.cd;
    for ( std::size_t k = 0; k < truth.radial.size(); ++k )
    {
        e_parameters = std::max( e_parameters, std::abs( od->parameters.at( "aR" )[k] - truth.radial[k] ) / 2e-9 );
        e_parameters = std::max( e_parameters, std::abs( od->parameters.at( "aN" )[k] - truth.cross_track[k] ) / 2e-9 );
        e_parameters = std::max( e_parameters, std::abs( od->parameters.at( "aT" )[k] ) / 2e-9 );
    }
    std::string steps;
    for ( const auto& it : od->history )
    {
        steps += std::format( " {:.3g}", it.step );
    }
    UNSCOPED_INFO(
        od->iterations << " iterations (steps in sigma:" << steps << "), state " << e_state << " km, parameters "
                       << e_parameters << ", rms " << od->rms );
    CHECK( od->iterations <= 6 );
    CHECK( e_state <= 1e-6 );
    CHECK( e_parameters <= 1e-6 );
}

TEST_CASE( "Orbit determination: the error against the formal covariance (spec 0015 test 5)", "[estimation][od]" )
{
    // Positions and velocities with sigma_r = 5 m and sigma_v = 5 cm/s every 60 s for three hours; x0, Cd and aT in two
    // segments; the normalised estimation error squared over 20 seeds against chi^2.
    const auto& m = model();
    const Tdb t0 = tdb( "2026-01-02T00:00:00 TDB" );
    const Tdb t1 = t0 + tf::Duration::from_hours( 3 );
    const auto boundaries = segment_boundaries( t0, t1, tf::Duration::from_minutes( 90 ) );
    const auto epochs = fix_epochs( t0, t1, tf::Duration::from_seconds( 60 ) );
    const Noise noise{ .sigma_r = 5e-3, .sigma_v = 5e-5 };
    constexpr int runs = 20;
    double nees = 0.0;
    double variance = 0.0;
    Eigen::Index n = 0;
    for ( int seed = 1; seed <= runs; ++seed )
    {
        // The truth is the nominal model (Cd 2.2, no empirical acceleration), so the simulator gives its fixes.
        const auto fixes =
            simulate_fixes( m, t0, leo400(), epochs, noise, static_cast< std::uint64_t >( seed ) ).value();
        const OdProblem problem{ .model = &m,
                                 .t0 = t0,
                                 .t1 = t1,
                                 .boundaries = boundaries,
                                 .x0 = leo400(),
                                 .x0_sigma = Vec6d::Zero(),
                                 .estimated = { { .name = "Cd" }, { .name = "aT", .per_segment = true } },
                                 .fixes = fixes };
        const auto od = estimate( problem, { .use_velocities = true } );
        INFO( ( od ? "" : od.error().message ) );
        REQUIRE( od );
        Eigen::VectorXd truth = od->q;
        truth.head< 6 >() = leo400();
        truth[6] = 2.2;
        truth.tail( 2 ).setZero();
        const Eigen::VectorXd e = od->q - truth;
        nees += e.dot( od->covariance.ldlt().solve( e ) );
        variance += od->variance_factor;
        n = e.size();
    }
    const auto k = static_cast< double >( runs * n );
    // The 99 % interval of chi^2( k ) / k (Wilson-Hilferty).
    const double s = std::sqrt( 2.0 / ( 9.0 * k ) );
    const double low = std::pow( 1.0 - 2.0 / ( 9.0 * k ) - 2.576 * s, 3 );
    const double high = std::pow( 1.0 - 2.0 / ( 9.0 * k ) + 2.576 * s, 3 );
    const double mean_nees = nees / k;
    UNSCOPED_INFO(
        "mean NEES / n " << mean_nees << " in [" << low << ", " << high << "], mean variance factor "
                         << variance / runs );
    CHECK( n == 9 );
    CHECK( mean_nees >= low );
    CHECK( mean_nees <= high );
    CHECK( std::abs( variance / runs - 1.0 ) < 0.05 );
}

TEST_CASE( "Orbit determination: a truth richer than the model (spec 0015 test 6)", "[estimation][od]" )
{
    // The truth: EIGEN-5C 20 x 20, the Moon and the Sun, SRP with the Earth's shadow, drag in an atmosphere 30 % denser
    // with a scale height of 55 km. The estimation model: the same gravity, drag with Cd, no SRP, empirical
    // accelerations per orbit. Empirical accelerations stand in for the non-gravitational forces: a truncated field
    // varies n times per orbit at degree n, and the tides of the Moon and the Sun push the orbit cross-track once per
    // revolution, at resonance; each leaves metres after constant accelerations per orbit (spec 0015, results).
    const auto field = [&]( int degree )
    {
        return dyn::SphericalHarmonics{
            .body = "Earth", .field = LUNORBIT_EIGEN5C_PATH, .degree = degree, .order = degree
        };
    };
    dyn::ModelDescription t;
    t.ephemerides = { LUNORBIT_DE432S_PATH };
    t.bodies = { earth(),
                 { .name = "Moon", .naif_id = 301, .gm = 4902.800066 },
                 { .name = "Sun",
                   .naif_id = 10,
                   .gm = 132712440041.93938,
                   .shape = dyn::ShapeDescription{ .equatorial_radius = 695700.0 } } };
    t.parameters = { { .name = "Cd", .value = 2.2 } };
    t.earth_orientation = orientation();
    t.dynamics = { .name = "truth",
                   .center = "Earth",
                   .span = week(),
                   .forces = {
                       dyn::PointMass{ .body = "Earth" }, field( 20 ), dyn::ThirdBody{ .body = "Moon" },
                       dyn::ThirdBody{ .body = "Sun" }, drag( 1.3 * 3.725e-3, 55.0 ),
                       dyn::SolarRadiationPressure{
                           .body = "Sun", .area = 1e-6, .mass = 100.0, .cr = 1.3, .occulters = { "Earth" } } } };
    const auto truth = dyn::build( std::move( t ) ).value();
    dyn::ModelDescription e;
    e.ephemerides = { LUNORBIT_DE432S_PATH };
    e.bodies = { earth(),
                 { .name = "Moon", .naif_id = 301, .gm = 4902.800066 },
                 { .name = "Sun", .naif_id = 10, .gm = 132712440041.93938 } };
    e.parameters = { { .name = "Cd", .value = 2.2 },
                     { .name = "aR", .value = 0.0 },
                     { .name = "aT", .value = 0.0 },
                     { .name = "aN", .value = 0.0 } };
    e.earth_orientation = orientation();
    e.dynamics = { .name = "estimation",
                   .center = "Earth",
                   .span = week(),
                   .forces = {
                       dyn::PointMass{ .body = "Earth" }, field( 20 ), dyn::ThirdBody{ .body = "Moon" },
                       dyn::ThirdBody{ .body = "Sun" }, drag(),
                       dyn::Empirical{ .body = "Earth", .radial = "aR", .along_track = "aT", .cross_track = "aN" } } };
    const auto model = dyn::build( std::move( e ) ).value();

    const Tdb t0 = tdb( "2026-01-02T00:00:00 TDB" );
    const Tdb t1 = t0 + tf::Duration::from_hours( 12 );
    const auto epochs = fix_epochs( t0, t1, tf::Duration::from_seconds( 30 ) );
    const auto fixes =
        simulate_fixes( truth, t0, leo400(), epochs, { .sigma_r = 2e-3, .velocities = false }, 5 ).value();
    const auto reference =
        dyn::propagate( truth.dynamics(), { .rtol = 1e-13, .atol = 1e-13 }, t0, leo400(), t1 ).value();
    // The 3D position RMS of an estimated orbit against the truth, every 5 minutes.
    const auto rms = [&]( const OdResult& od )
    {
        double sum = 0.0;
        int n = 0;
        for ( Tdb at = t0; !( t1 < at ); at = at + tf::Duration::from_minutes( 5 ) )
        {
            const Vec6d x = lunorbit::math::values( od.arc.state( at ).value() );
            sum += ( x.head< 3 >() - reference.state( at ).value().head< 3 >() ).squaredNorm();
            ++n;
        }
        return std::sqrt( sum / n );
    };
    OdProblem problem{ .model = &model,
                       .t0 = t0,
                       .t1 = t1,
                       .boundaries = segment_boundaries( t0, t1, tf::Duration::from_minutes( 92 ) ),
                       .x0 = leo400(),
                       .x0_sigma = Vec6d::Zero(),
                       .estimated = { { .name = "Cd" },
                                      { .name = "aR", .per_segment = true, .sigma = 1e-8 },
                                      { .name = "aT", .per_segment = true, .sigma = 1e-8 },
                                      { .name = "aN", .per_segment = true, .sigma = 1e-8 } },
                       .fixes = fixes };
    const auto with = estimate( problem );
    INFO( ( with ? "" : with.error().message ) );
    REQUIRE( with );
    problem.estimated = { { .name = "Cd" } };
    problem.boundaries.clear();
    const auto without = estimate( problem );
    REQUIRE( without );
    const double e_with = rms( *with );
    const double e_without = rms( *without );
    UNSCOPED_INFO(
        "position RMS against the truth: " << 1e3 * e_with << " m with empirical accelerations (" << with->iterations
                                           << " iterations, rms " << with->rms << "), " << 1e3 * e_without
                                           << " m without (rms " << without->rms << ")" );
    CHECK( e_with < 0.5e-3 );
    CHECK( e_without > 0.5e-3 );
}

TEST_CASE( "Orbit determination: errors (spec 0015 test 7)", "[estimation][od]" )
{
    const auto& m = model();
    const Tdb t0 = tdb( "2026-01-02T00:00:00 TDB" );
    const Tdb t1 = t0 + tf::Duration::from_hours( 2 );
    const auto epochs = fix_epochs( t0, t0 + tf::Duration::from_hours( 1 ), tf::Duration::from_seconds( 60 ) );
    const auto fixes = simulate_fixes( m, t0, leo400(), epochs, { .sigma_r = 5e-3 }, 1 ).value();
    const OdProblem base{ .model = &m, .t0 = t0, .t1 = t1, .x0 = leo400(), .fixes = fixes };
    REQUIRE( estimate( base ) );
    const auto message = []( const OdProblem& p, const OdSettings& s = {} )
    { return estimate( p, s ).error().message; };
    {
        OdProblem p = base;
        p.t1 = t0 + tf::Duration::from_minutes( 30 );
        CHECK(
            message( p ) ==
            "fix 30 at 2026-01-02T00:30:00.000000000 GPS is outside the arc, 2026-01-02T00:00:00.000000000 TDB "
            "to 2026-01-02T00:30:00.000000000 TDB; keep those inside it (fixes_within; in Python, "
            "fixes.within( start, end ))" );
    }
    {
        OdProblem p = base;
        p.estimated = { { .name = "Cx" } };
        CHECK( message( p ) == "'Cx' is not a parameter of the model" );
        p.estimated = { { .name = "Cd" }, { .name = "Cd" } };
        CHECK( message( p ) == "parameter 'Cd' estimated twice" );
    }
    {
        // The fixes end after one hour: aT of the second segment is not determined without an a priori sigma.
        OdProblem p = base;
        p.boundaries = { t0 + tf::Duration::from_minutes( 90 ) };
        p.estimated = { { .name = "aT", .per_segment = true } };
        CHECK(
            message( p ) ==
            "rank deficient: 'aT[1]' is not determined by the measurements (a segment without any needs an "
            "a priori sigma)" );
        p.estimated = { { .name = "aT", .per_segment = true, .sigma = 1e-9 } };
        CHECK( estimate( p ) );
    }
    {
        // Spec 0015 revision 8: after max_iterations the last iterate is the result, not converged.
        OdProblem p = base;
        p.x0.head< 3 >() += Vec3d{ 10.0, 0.0, 0.0 };
        const auto once = estimate( p, { .max_iterations = 1 } );
        REQUIRE( once );
        CHECK( !once->converged );
        CHECK( once->iterations == 1 );
        CHECK( estimate( p ).value().converged );
    }
    {
        OdProblem p = base;
        p.fixes.sigma_r = 0.0;
        CHECK( message( p ) == "sigma_r (and, fitting velocities, the velocities and sigma_v) must be given" );
    }
    {
        dyn::ModelDescription d = m.description();
        d.earth_orientation.reset();
        d.dynamics.forces.erase( d.dynamics.forces.begin() + 2 ); // drag needs the orientation
        const auto plain = dyn::build( std::move( d ) ).value();
        OdProblem p = base;
        p.model = &plain;
        CHECK( message( p ) == "the model needs earth_orientation for fixes in ITRF" );
    }
}

TEST_CASE( "Segment boundaries (spec 0015)", "[estimation][od]" )
{
    const Tdb t0 = tdb( "2026-01-02T00:00:00 TDB" );
    const auto h = tf::Duration::from_hours( 1 );
    CHECK( segment_boundaries( t0, t0 + h * 3, h ) == std::vector< Tdb >{ t0 + h, t0 + h * 2 } );
    // A last piece shorter than half the length joins the segment before it, one of half the length or more stays.
    CHECK( segment_boundaries( t0, t0 + h * 3 + tf::Duration::from_microseconds( 3 ), h ).size() == 2 );
    CHECK( segment_boundaries( t0, t0 + h * 3 + tf::Duration::from_minutes( 29 ), h ).size() == 2 );
    CHECK( segment_boundaries( t0, t0 + h * 3 + tf::Duration::from_minutes( 31 ), h ).size() == 3 );
    CHECK( segment_boundaries( t0, t0 + tf::Duration::from_minutes( 100 ), h ).size() == 1 );
    CHECK( segment_boundaries( t0, t0 + tf::Duration::from_minutes( 80 ), h ).empty() );
}

TEST_CASE( "Orbit determination: data editing (spec 0015 test 8)", "[estimation][od]" )
{
    // Six hours of positions every 30 s with sigma_r = 2 m, 3 % of them 50 m off in a random direction, from a start
    // 100 m and 0.1 m/s off (kilometres after six hours). The fixes edited are the outliers, and the solution is that
    // of the fixes without them.
    const auto& m = model();
    const Tdb t0 = tdb( "2026-01-02T00:00:00 TDB" );
    const Tdb t1 = t0 + tf::Duration::from_hours( 6 );
    const auto epochs = fix_epochs( t0, t1, tf::Duration::from_seconds( 30 ) );
    const auto exact = simulate_fixes( m, t0, leo400(), epochs, { .velocities = false }, 1 ).value();
    const Noise noise{ .sigma_r = 2e-3, .velocities = false, .outlier_fraction = 0.03, .outlier_size = 0.05 };
    const auto fixes = simulate_fixes( m, t0, leo400(), epochs, noise, 11 ).value();
    std::vector< bool > good;
    FixSet clean{ .epochs = {}, .positions = {}, .velocities = {}, .sigma_r = 2e-3, .sigma_v = 0.0 };
    for ( std::size_t i = 0; i < epochs.size(); ++i )
    {
        good.push_back( ( fixes.positions[i] - exact.positions[i] ).norm() < 0.03 );
        if ( good.back() )
        {
            clean.epochs.push_back( epochs[i] );
            clean.positions.push_back( fixes.positions[i] );
        }
    }
    const std::size_t outliers = epochs.size() - clean.epochs.size();
    REQUIRE( outliers > 10 );
    Vec6d guess = leo400();
    guess.head< 3 >() += Vec3d{ 0.06, -0.05, 0.06 };
    guess.tail< 3 >() += Vec3d{ -0.06e-3, 0.05e-3, 0.06e-3 };
    OdProblem problem{
        .model = &m, .t0 = t0, .t1 = t1, .x0 = guess, .estimated = { { .name = "Cd" } }, .fixes = fixes
    };
    const auto od = estimate( problem );
    INFO( ( od ? "" : od.error().message ) );
    REQUIRE( od );
    CHECK( od->used == good );
    CHECK( od->edited == outliers );
    CHECK( od->edit_threshold >= 4.0 );
    CHECK( od->edit_threshold < 4.5 );
    problem.fixes = clean;
    const auto reference = estimate( problem, { .edit = 0.0 } ).value();
    CHECK( reference.edited == 0 );
    double e = 0.0;
    for ( Eigen::Index j = 0; j < od->q.size(); ++j )
    {
        e = std::max( e, std::abs( od->q[j] - reference.q[j] ) / std::sqrt( reference.covariance( j, j ) ) );
    }
    problem.fixes = fixes;
    const auto unedited = estimate( problem, { .edit = 0.0 } ).value();
    std::string edits;
    for ( const auto& it : od->history )
    {
        edits += std::format( " {}", it.edited );
    }
    UNSCOPED_INFO(
        outliers << " outliers of " << epochs.size() << "; edited per iteration:" << edits
                 << "; against the clean fixes " << e << " sigma; rms " << od->rms << ", without editing "
                 << unedited.rms );
    CHECK( e < 0.01 );
    CHECK( unedited.rms > 2.0 );
}

TEST_CASE( "Orbit determination: a day from the fixes alone (spec 0015 test 9)", "[estimation][od]" )
{
    // The truth: the model with Cd 2.8 instead of the nominal 2.2. Positions every 60 s for 24 hours with sigma_r = 2
    // m. From the initial state of the fixes and the nominal Cd, the first orbit is kilometres off by the end of the
    // day, where a fixed editing distance would edit the fixes; eq. (8) edits none. The polynomial alone is metres and
    // metres per second off with 60 s fixes; the refined state (30 minutes, x0 alone) a metre and a few mm/s.
    dyn::ModelDescription d = model().description();
    d.parameters[1].value = 2.8; // Cd
    const auto built = dyn::build( std::move( d ) );
    INFO( ( built ? "" : built.error().message ) );
    REQUIRE( built );
    const Tdb t0 = tdb( "2026-01-02T00:00:00 TDB" );
    const Tdb t1 = t0 + tf::Duration::from_hours( 24 );
    const auto epochs = fix_epochs( t0, t1, tf::Duration::from_seconds( 60 ) );
    const auto simulated = simulate_fixes( *built, t0, leo400(), epochs, { .sigma_r = 2e-3, .velocities = false }, 21 );
    INFO( ( simulated ? "" : simulated.error().message ) );
    REQUIRE( simulated );
    const FixSet& fixes = *simulated;
    const auto start = initial_state( model(), fixes, t0 );
    INFO( ( start ? "" : start.error().message ) );
    REQUIRE( start );
    const Vec6d x0 = *start;
    const Vec6d polynomial = polynomial_state( model(), fixes, t0 ).value();
    CHECK( ( x0 - leo400() ).head< 3 >().norm() < 5e-3 );
    CHECK( ( x0 - leo400() ).tail< 3 >().norm() < 1e-5 );
    const OdProblem problem{
        .model = &model(), .t0 = t0, .t1 = t1, .x0 = x0, .estimated = { { .name = "Cd" } }, .fixes = fixes
    };
    const auto od = estimate( problem );
    INFO( ( od ? "" : od.error().message ) );
    REQUIRE( od );
    Eigen::VectorXd e( 7 );
    e.head< 6 >() = od->x0 - leo400();
    e[6] = od->parameters.at( "Cd" )[0] - 2.8;
    const Eigen::VectorXd normalised = e.cwiseQuotient( od->covariance.diagonal().cwiseSqrt() );
    std::string history;
    for ( const auto& it : od->history )
    {
        history += std::format( " ({:.3g} km, {} edited)", it.rms * 2e-3, it.edited );
    }
    UNSCOPED_INFO(
        "polynomial state " << 1e3 * ( polynomial - leo400() ).head< 3 >().norm() << " m, "
                            << 1e3 * ( polynomial - leo400() ).tail< 3 >().norm() << " m/s off, refined "
                            << 1e3 * ( x0 - leo400() ).head< 3 >().norm() << " m, "
                            << 1e3 * ( x0 - leo400() ).tail< 3 >().norm() << " m/s; rms per iteration:" << history
                            << "; error " << normalised.cwiseAbs().maxCoeff() << " sigma" );
    CHECK( od->edited == 0 );
    CHECK( od->iterations <= 8 );
    CHECK( normalised.cwiseAbs().maxCoeff() < 4.0 );
}

TEST_CASE( "Orbit determination: the antenna's offset, noise-free (spec 0015 test 12)", "[estimation][od]" )
{
    const auto& m = model();
    const Tdb t0 = tdb( "2026-01-02T00:00:00 TDB" );
    const Tdb t1 = t0 + tf::Duration::from_hours( 12 );
    const auto epochs = fix_epochs( t0, t1, tf::Duration::from_seconds( 30 ) );
    const Vec3d o{ 0.15e-3, 0.30e-3, -0.10e-3 };
    FixSet fixes = simulate_fixes( m, t0, leo400(), epochs, { .velocities = false, .antenna = o }, 1 ).value();
    fixes.sigma_r = 1e-3;
    Vec6d guess = leo400();
    guess.head< 3 >() += Vec3d{ 0.3, -0.2, 0.1 };
    OdProblem problem{ .model = &m,
                       .t0 = t0,
                       .t1 = t1,
                       .x0 = guess,
                       .estimated = { { .name = "Cd" } },
                       .fixes = fixes,
                       .antenna = { .estimated = { true, true, true } } };
    const OdSettings settings{ .integrator = dyn::Options{ .rtol = 1e-13, .atol = 1e-13 } };
    const auto orbit_error = [&]( const OdResult& od )
    {
        double e = 0.0;
        for ( std::size_t i = 0; i < epochs.size(); i += 10 )
        {
            const Tdb tau = tdb_of( epochs[i] );
            const Vec6d x = lunorbit::math::values( od.arc.state( tau ).value() );
            const Vec6d fix = to_itrf( itrf_map( m.earth_orientation(), tau ).value(), with_offset( x, o ) );
            e = std::max( e, ( fix.head< 3 >() - fixes.positions[i] ).norm() );
        }
        return e;
    };
    // All three components: exact data determine them, though the along-track one barely (a phase of the orbit).
    const auto od = estimate( problem, settings );
    INFO( ( od ? "" : od.error().message ) );
    REQUIRE( od );
    CHECK( od->columns.size() == 6 + 1 + 3 );
    CHECK( od->columns[7] == "antenna[R]" );
    CHECK( od->columns[9] == "antenna[N]" );
    CHECK( od->parameters.at( "antenna" ).size() == 3 );
    const Vec3d e_o = ( od->antenna - o ).cwiseAbs();
    const Vec3d sigma_o = od->covariance.diagonal().segment< 3 >( 7 ).cwiseSqrt();
    UNSCOPED_INFO(
        "R, T, N estimated: offset errors " << e_o.transpose() * 1e3 << " m; formal sigmas (1 m fixes) "
                                            << sigma_o.transpose() * 1e3 << " m; orbit " << orbit_error( *od ) * 1e3
                                            << " m" );
    CHECK( e_o.maxCoeff() <= 1e-8 );
    CHECK( orbit_error( *od ) <= 1e-6 );
    CHECK( sigma_o[1] >= 100.0 * std::max( sigma_o[0], sigma_o[2] ) );

    // R and N estimated, T known.
    problem.antenna = { .rtn = Vec3d{ 0.0, o[1], 0.0 }, .estimated = { true, false, true } };
    const auto radial_normal = estimate( problem, settings ).value();
    CHECK( radial_normal.columns.size() == 6 + 1 + 2 );
    CHECK( radial_normal.columns[8] == "antenna[N]" );
    CHECK( ( radial_normal.antenna - o ).cwiseAbs().maxCoeff() <= 1e-9 );
    CHECK( orbit_error( radial_normal ) <= 1e-6 );

    // A known offset gives the orbit as well; leaving it out does not.
    problem.antenna = { .rtn = o };
    const auto known = estimate( problem, settings ).value();
    CHECK( known.columns.size() == 7 );
    CHECK( known.antenna == o );
    CHECK( known.parameters.count( "antenna" ) == 0 );
    CHECK( orbit_error( known ) <= 1e-6 );
    problem.antenna = {};
    const auto without = estimate( problem, settings ).value();
    UNSCOPED_INFO(
        "known offset: orbit " << orbit_error( known ) * 1e3 << " m; without it: " << orbit_error( without ) * 1e3
                               << " m" );
    CHECK( orbit_error( without ) >= 1e-4 );

    // A negative sigma is an error.
    problem.antenna = { .estimated = { true, false, true }, .sigma = Vec3d{ 1e-3, -1e-3, 1e-3 } };
    CHECK( estimate( problem, settings ).error().message.contains( "antenna" ) );
}

TEST_CASE( "Orbit determination: the antenna's offset with noise (spec 0015 test 13)", "[estimation][od]" )
{
    // Fixes with 1 m per axis every 30 s for a day; x0, Cd and the offset estimated: the radial and cross-track
    // components (the along-track one known) against their formal sigmas, and the orbit; with all three free the
    // along-track component wanders by its large sigma and takes the orbit's phase along; an a priori sigma holds it.
    const auto& m = model();
    const Tdb t0 = tdb( "2026-01-02T00:00:00 TDB" );
    const Tdb t1 = t0 + tf::Duration::from_hours( 24 );
    const auto epochs = fix_epochs( t0, t1, tf::Duration::from_seconds( 30 ) );
    const Vec3d o{ 0.15e-3, 0.30e-3, -0.10e-3 };
    const auto fixes =
        simulate_fixes( m, t0, leo400(), epochs, { .sigma_r = 1e-3, .velocities = false, .antenna = o }, 7 ).value();
    const auto truth =
        dyn::propagate( m.dynamics(), dyn::Dop853Settings{ .rtol = 1e-13, .atol = 1e-13 }, t0, leo400(), t1 ).value();
    const auto orbit_error = [&]( const OdResult& od )
    {
        double e = 0.0;
        for ( std::size_t i = 0; i < epochs.size(); i += 20 )
        {
            const Tdb tau = tdb_of( epochs[i] );
            e = std::max(
                e, ( lunorbit::math::values( od.arc.state( tau ).value() ) - truth.state( tau ).value() )
                       .head< 3 >()
                       .norm() );
        }
        return e;
    };
    OdProblem problem{ .model = &m,
                       .t0 = t0,
                       .t1 = t1,
                       .x0 = leo400(),
                       .estimated = { { .name = "Cd" } },
                       .fixes = fixes,
                       .antenna = { .rtn = Vec3d{ 0.0, o[1], 0.0 }, .estimated = { true, false, true } } };
    const auto radial_normal = estimate( problem ).value();
    // The same noise without an offset, and nothing estimated for it: the orbit error of these fixes.
    problem.fixes = simulate_fixes( m, t0, leo400(), epochs, { .sigma_r = 1e-3, .velocities = false }, 7 ).value();
    problem.antenna = {};
    const auto baseline = estimate( problem ).value();
    problem.fixes = fixes;
    const Eigen::Vector2d sigma{ std::sqrt( radial_normal.covariance( 7, 7 ) ),
                                 std::sqrt( radial_normal.covariance( 8, 8 ) ) };
    const Eigen::Vector2d z{ ( radial_normal.antenna[0] - o[0] ) / sigma[0],
                             ( radial_normal.antenna[2] - o[2] ) / sigma[1] };
    problem.antenna = { .estimated = { true, true, true } };
    const auto free = estimate( problem ).value();
    problem.antenna.sigma = Vec3d{ 0.0, 1e-3, 0.0 }; // 1 m on T, from 0
    const auto prior = estimate( problem ).value();
    UNSCOPED_INFO(
        "R, N: offset " << radial_normal.antenna.transpose() * 1e3 << " m, sigma " << sigma.transpose() * 1e3
                        << " m, normalised errors " << z.transpose() << ", orbit " << orbit_error( radial_normal ) * 1e3
                        << " m (without an offset " << orbit_error( baseline ) * 1e3 << " m); all free: offset "
                        << free.antenna.transpose() * 1e3 << " m, orbit " << orbit_error( free ) * 1e3
                        << " m; T a priori 1 m: offset " << prior.antenna.transpose() * 1e3 << " m, orbit "
                        << orbit_error( prior ) * 1e3 << " m" );
    CHECK( z.cwiseAbs().maxCoeff() <= 3.0 );
    CHECK( orbit_error( radial_normal ) <= 1.2 * orbit_error( baseline ) );
    CHECK( std::abs( prior.antenna[1] ) <= 1.5e-3 );
    CHECK( orbit_error( prior ) <= 1.5e-3 );
}

TEST_CASE( "Orbit determination: a full a priori covariance of x0 (spec 0018 test 12)", "[estimation][od]" )
{
    // Noise-free fixes of the nominal model, x0 at the truth: every run converges to the same q, so the information
    // adds: P^-1 = P0^-1 + Pa^-1.
    const auto& m = model();
    const Tdb t0 = tdb( "2026-01-02T00:00:00 TDB" );
    const Tdb t1 = t0 + tf::Duration::from_hours( 2 );
    const auto epochs = fix_epochs( t0, t1, tf::Duration::from_seconds( 60 ) );
    auto fixes = simulate_fixes( m, t0, leo400(), epochs, { .velocities = false }, 1 ).value();
    fixes.sigma_r = 5e-3;
    const auto solve = [&]( const OdProblem& problem ) { return estimate( problem, { .edit = 0.0 } ).value(); };
    OdProblem problem{
        .model = &m, .t0 = t0, .t1 = t1, .x0 = leo400(), .estimated = { { .name = "Cd" } }, .fixes = fixes
    };
    const OdResult plain = solve( problem );
    // A diagonal P_a against the same sigmas.
    const Vec6d sigma{ 0.2, 0.2, 0.2, 2e-4, 2e-4, 2e-4 };
    problem.x0_sigma = sigma;
    const OdResult diagonal = solve( problem );
    problem.x0_sigma = Vec6d::Zero();
    problem.x0_covariance = Mat6d{ sigma.cwiseAbs2().asDiagonal() };
    const OdResult full = solve( problem );
    CHECK( ( full.q - diagonal.q ).cwiseAbs().maxCoeff() < 1e-10 * ( 1.0 + diagonal.q.cwiseAbs().maxCoeff() ) );
    CHECK(
        ( full.covariance - diagonal.covariance ).cwiseAbs().maxCoeff() <
        1e-10 * diagonal.covariance.cwiseAbs().maxCoeff() );
    CHECK( full.variance_factor == diagonal.variance_factor );
    // A correlated P_a: the information adds.
    Mat6d pa = Mat6d{ sigma.cwiseAbs2().asDiagonal() };
    pa( 0, 3 ) = pa( 3, 0 ) = 0.5 * sigma[0] * sigma[3];
    pa( 1, 2 ) = pa( 2, 1 ) = -0.3 * sigma[1] * sigma[2];
    problem.x0_covariance = pa;
    const OdResult correlated = solve( problem );
    const Eigen::MatrixXd plain_information = plain.covariance.inverse();
    Eigen::MatrixXd expected = plain_information;
    expected.topLeftCorner< 6, 6 >() += pa.inverse();
    const Eigen::MatrixXd information = correlated.covariance.inverse();
    CHECK( ( information - expected ).cwiseAbs().maxCoeff() < 1e-8 * expected.cwiseAbs().maxCoeff() );
    CHECK( ( correlated.q - plain.q ).cwiseAbs().maxCoeff() < 1e-6 );
    // Errors.
    problem.x0_sigma = sigma;
    CHECK_FALSE( estimate( problem ) );
    problem.x0_sigma = Vec6d::Zero();
    problem.x0_covariance = Mat6d{ -pa };
    CHECK_FALSE( estimate( problem ) );
}

// --- Impulsive manoeuvres (spec 0019, increment 2) -------------------------------------------------------------------

namespace
{

// Fixes of the nominal model (Cd 2.2, no empirical acceleration) with an impulse dv (RTN) at `jump`: two plain DOP853
// propagations in double (1e-13), the velocity changed between them; Gaussian noise of `sigma` per axis (0: none).
// With `lighter`, the propagation after the burn is that model's: the spacecraft after a mass change.
FixSet fixes_with_impulse(
    const dyn::Model& model, const Tdb& t0, const Vec6d& x0, const Tdb& jump, const Vec3d& dv,
    const std::vector< Gps >& epochs, double sigma, std::uint64_t seed, const dyn::Model* lighter = nullptr )
{
    const std::vector< double > p{ 0.0, 2.2, 0.0, 0.0 }; // aN, Cd, aR, aT
    const auto f = model.dynamics( std::span< const double >{ p } ).value();
    const auto f_after = ( lighter != nullptr ? *lighter : model ).dynamics( std::span< const double >{ p } ).value();
    const dyn::Dop853Settings settings{ .rtol = 1e-13, .atol = 1e-13 };
    const Tdb t1 = tdb_of( epochs.back() );
    const auto before = dyn::propagate( f, settings, t0, x0, jump ).value();
    Vec6d x = before.end.x;
    const auto axes = dyn::rtn_axes( Vec3d{ x.head< 3 >() }, Vec3d{ x.tail< 3 >() } ).axes;
    x.tail< 3 >() += axes[0] * dv[0] + axes[1] * dv[1] + axes[2] * dv[2];
    const auto after = dyn::propagate( f_after, settings, jump, x, t1 ).value();
    std::mt19937_64 rng{ seed };
    std::normal_distribution< double > normal;
    FixSet out{ .epochs = epochs, .positions = {}, .velocities = {}, .sigma_r = sigma > 0.0 ? sigma : 1e-3 };
    for ( const Gps& e : epochs )
    {
        const Tdb tau = tdb_of( e );
        const Vec6d state = tau < jump || tau == jump ? before.state( tau ).value() : after.state( tau ).value();
        Vec6d fix = to_itrf( itrf_map( model.earth_orientation(), tau ).value(), state );
        for ( int i = 0; i < 3; ++i )
        {
            fix[i] += sigma * normal( rng );
        }
        out.positions.emplace_back( fix.head< 3 >() );
    }
    return out;
}

} // namespace

TEST_CASE( "Orbit determination: an impulsive manoeuvre, noise-free (spec 0019 test 4)", "[estimation][od][manoeuvre]" )
{
    const auto& m = model();
    const Tdb t0 = tdb( "2026-01-02T00:00:00 TDB" );
    const Tdb t1 = t0 + tf::Duration::from_hours( 12 );
    const Tdb jump = t0 + tf::Duration::from_hours( 6 );
    const Vec3d dv{ 1e-5, -3e-5, 0.5e-5 }; // 1, -3, 0.5 cm/s
    const auto epochs = fix_epochs( t0, t1, tf::Duration::from_seconds( 30 ) );
    const FixSet fixes = fixes_with_impulse( m, t0, leo400(), jump, dv, epochs, 0.0, 1 );
    Vec6d guess = leo400();
    guess.head< 3 >() += Vec3d{ 0.3, -0.2, 0.1 };
    const OdProblem problem{ .model = &m,
                             .t0 = t0,
                             .t1 = t1,
                             .x0 = guess,
                             .estimated = { { .name = "Cd" } },
                             .fixes = fixes,
                             .manoeuvres = { { .epoch = jump } } };
    const auto od = estimate( problem, { .integrator = dyn::Options{ .rtol = 1e-13, .atol = 1e-13 }, .edit = 0.0 } );
    INFO( ( od ? "" : od.error().message ) );
    REQUIRE( od );
    REQUIRE( od->manoeuvres.size() == 1 );
    CHECK( od->columns.back() == "dv[0][N]" );
    CHECK( od->boundaries == std::vector< Tdb >{ jump } );
    CHECK( ( od->manoeuvres[0].delta_v - dv ).cwiseAbs().maxCoeff() < 1e-9 );
    CHECK( std::abs( od->parameters.at( "Cd" )[0] - 2.2 ) < 1e-6 );
    CHECK( ( od->x0 - leo400() ).head< 3 >().norm() < 1e-6 );
    REQUIRE( od->segments.size() == 2 );
    CHECK( od->segments[0].end == jump );
    CHECK( od->segments[0].residual_rms_rtn.maxCoeff() < 1e-7 );
    CHECK( od->segments[1].residual_rms_rtn.maxCoeff() < 1e-7 );
    // Known: applied as given, the same orbit.
    OdProblem known = problem;
    known.manoeuvres = { { .epoch = jump, .delta_v = dv, .estimated = false } };
    const auto k =
        estimate( known, { .integrator = dyn::Options{ .rtol = 1e-13, .atol = 1e-13 }, .edit = 0.0 } ).value();
    CHECK( k.columns.size() == 7 );
    CHECK( !k.manoeuvres[0].estimated );
    CHECK( k.manoeuvres[0].delta_v == dv );
    CHECK( ( k.x0 - leo400() ).head< 3 >().norm() < 1e-6 );
}

TEST_CASE(
    "Orbit determination: manoeuvres with noise, and their detection (spec 0019 tests 5 and 6)",
    "[estimation][od][manoeuvre]" )
{
    const auto& m = model();
    const Tdb t0 = tdb( "2026-01-02T00:00:00 TDB" );
    const Tdb t1 = t0 + tf::Duration::from_hours( 12 );
    const Tdb jump = t0 + tf::Duration::from_hours( 6 );
    const Vec3d dv{ 1e-5, -3e-5, 0.5e-5 };
    const auto epochs = fix_epochs( t0, t1, tf::Duration::from_seconds( 30 ) );
    const FixSet fixes = fixes_with_impulse( m, t0, leo400(), jump, dv, epochs, 1e-3, 3 );
    const auto boundaries = segment_boundaries( t0, t1, tf::Duration::from_hours( 3 ) );
    const OdProblem problem{ .model = &m,
                             .t0 = t0,
                             .t1 = t1,
                             .boundaries = boundaries,
                             .x0 = leo400(),
                             .estimated = { { .name = "Cd" } },
                             .fixes = fixes,
                             .manoeuvres = { { .epoch = jump } } };
    const auto od = estimate( problem );
    INFO( ( od ? "" : od.error().message ) );
    REQUIRE( od );
    const ManoeuvreResult& r = od->manoeuvres[0];
    const Vec3d z = ( r.delta_v - dv ).cwiseQuotient( r.sigma );
    UNSCOPED_INFO(
        "dv - truth in sigmas " << z.transpose() << ", sigma [mm/s] " << 1e6 * r.sigma.transpose() << ", significance "
                                << r.significance.transpose() );
    CHECK( z.cwiseAbs().maxCoeff() < 3.5 );
    CHECK( r.sigma.maxCoeff() < 5e-7 ); // below 0.5 mm/s
    CHECK( r.significance[1] > 20.0 );
    CHECK( od->boundaries.size() == 3 ); // 3 of 3 hours; the jump at 6 h is one of them, so it adds none
    CHECK( od->segments.size() == 4 );
    // Detection: without the manoeuvre, the residuals of the segments after it grow to tens of metres.
    OdProblem blind = problem;
    blind.manoeuvres.clear();
    // Spec 0015 revision 8: with editing on, the edits are frozen and the fit converges on them.
    const auto edited = estimate( blind );
    INFO( ( edited ? "" : edited.error().message ) );
    REQUIRE( edited );
    CHECK( edited->converged );
    UNSCOPED_INFO(
        "without the manoeuvre, editing on: " << edited->iterations << " iterations, " << edited->edited << " of "
                                              << blind.fixes.epochs.size() << " edited" );
    CHECK( edited->edited <= blind.fixes.epochs.size() / 10 );
    const auto b = estimate( blind, { .edit = 0.0 } );
    INFO( ( b ? "" : b.error().message ) );
    REQUIRE( b );
    REQUIRE( b->segments.size() == 4 );
    double worst = 0.0;
    for ( const auto& s : b->segments )
    {
        worst = std::max( worst, s.residual_rms_rtn.norm() );
    }
    UNSCOPED_INFO( "without the manoeuvre: the worst segment's residual RMS " << 1e3 * worst << " m" );
    CHECK( worst > 0.01 ); // more than 10 m
    for ( const auto& s : od->segments )
    {
        CHECK( s.residual_rms_rtn.norm() < 2.5e-3 ); // at the noise
    }
}

// --- Manoeuvres close to a segment boundary (found in operational runs) ---------------------------------------------

TEST_CASE(
    "Orbit determination: a manoeuvre at or close to a segment boundary (spec 0019 test 11)",
    "[estimation][od][manoeuvre]" )
{
    const auto& m = model();
    // As operational arcs: fixes on a 10 s grid of GPS time, the arc and its 30-minute segments from 2 s before a
    // fix. A burn at a round GPS epoch is then at a boundary, to within the periodic part of TDB - TT.
    const Gps first = gps( "2026-01-02T00:00:00 GPS" );
    const Tdb t0 = tdb_of( first ) - tf::Duration::from_seconds( 2 );
    const Tdb t1 = t0 + tf::Duration::from_hours( 6 );
    const Vec3d dv{ 0.0, 2e-5, 0.0 }; // 2 cm/s along-track
    const auto boundaries = segment_boundaries( t0, t1, tf::Duration::from_minutes( 30 ) );
    const auto epochs = fix_epochs( t0, t1, tf::Duration::from_seconds( 10 ) );
    REQUIRE( epochs.front() == first );
    // The manoeuvre's distance from the boundary at 3 h [ns]: 93 ns is what 2026-10-05 gave (a first step below the
    // step quantum for the next piece), 15 us what January gives; then segments of seconds, without a fix and with one.
    for ( const std::int64_t after_ns : { 93LL, -93LL, 15'000LL, 400'000LL, 1'000'000'000LL, 3'000'000'000LL } )
    {
        const Tdb jump = boundaries[5] + tf::Duration::from_nanoseconds( after_ns );
        const FixSet fixes = fixes_with_impulse( m, t0, leo400(), jump, dv, epochs, 1e-3, 7 );
        const OdProblem problem{ .model = &m,
                                 .t0 = t0,
                                 .t1 = t1,
                                 .boundaries = boundaries,
                                 .x0 = leo400(),
                                 .estimated = { { .name = "Cd" },
                                                { .name = "aT", .per_segment = true, .sigma = 1e-10 },
                                                { .name = "aN", .per_segment = true, .sigma = 1e-9 } },
                                 .fixes = fixes,
                                 .manoeuvres = {
                                     { .epoch = jump, .delta_v = dv, .sigma = Vec3d{ 2e-6, 2e-6, 2e-6 } } } };
        const auto od = estimate( problem, { .integrator = dyn::Options{ .rtol = 1e-11, .atol = 1e-11 } } );
        INFO( after_ns << " ns after the boundary: " << ( od ? "" : od.error().message ) );
        REQUIRE( od );
        CHECK( od->iterations <= 3 );
        CHECK( std::abs( od->manoeuvres[0].delta_v[1] - dv[1] ) < 3.0 * od->manoeuvres[0].sigma[1] );
        // Within a millisecond the boundary is the manoeuvre's: no segment of its own, and the epoch stays exact.
        const bool merged = std::abs( after_ns ) <= 1'000'000;
        CHECK( od->boundaries.size() == boundaries.size() + ( merged ? 0 : 1 ) );
        CHECK( std::ranges::find( od->boundaries, jump ) != od->boundaries.end() );
        CHECK( od->manoeuvres[0].epoch == jump );
    }
}

TEST_CASE(
    "Orbit determination: a manoeuvre reported wrongly is still determined (spec 0019 test 12)",
    "[estimation][od][manoeuvre]" )
{
    // An operator's question: a burn of 10 cm/s reported as 8 cm/s with a sigma of 10 % of the report,
    // so wrong by 2.5 sigmas. The fixes hold the burn; the a priori only starts the estimate.
    const auto& m = model();
    const Tdb t0 = tdb( "2026-01-02T00:00:00 TDB" );
    const Tdb t1 = t0 + tf::Duration::from_hours( 12 );
    const Tdb jump = t0 + tf::Duration::from_minutes( 372 ); // 12 minutes into a segment
    const auto epochs = fix_epochs( t0, t1, tf::Duration::from_seconds( 10 ) );
    const auto boundaries = segment_boundaries( t0, t1, tf::Duration::from_minutes( 30 ) );
    for ( const double size : { 1e-4, 1e-3 } ) // 10 cm/s, 1 m/s
    {
        const Vec3d dv{ 0.0, size, 0.0 };
        const FixSet fixes = fixes_with_impulse( m, t0, leo400(), jump, dv, epochs, 1e-3, 11 );
        const OdProblem problem{
            .model = &m,
            .t0 = t0,
            .t1 = t1,
            .boundaries = boundaries,
            .x0 = leo400(),
            .estimated = { { .name = "Cd" },
                           { .name = "aT", .per_segment = true, .sigma = 1e-10 },
                           { .name = "aN", .per_segment = true, .sigma = 1e-9 } },
            .fixes = fixes,
            .manoeuvres = { { .epoch = jump, .delta_v = 0.8 * dv, .sigma = Vec3d::Constant( 0.08 * size ) } }
        };
        const auto od = estimate( problem );
        INFO( 1e6 * size << " mm/s: " << ( od ? "" : od.error().message ) );
        REQUIRE( od );
        CHECK( od->iterations <= 6 );
        CHECK( std::abs( od->manoeuvres[0].delta_v[1] - size ) < 3.5 * od->manoeuvres[0].sigma[1] );
    }
}

// --- The mass change of a burn (spec 0019, revision 4) ---------------------------------------------------------------

namespace
{

using Global = lunorbit::math::Dual< double, lunorbit::math::Dynamic >;

// A burn of 20 cm/s along the track at 6 h of 12 that spends a fifth of the 100 kg: the fixes of the model of 100 kg
// up to it and of the model of 80 kg after it, noise-free.
struct MassCase
{
    Tdb t0{ tdb( "2026-01-02T00:00:00 TDB" ) };
    Tdb t1{ t0 + tf::Duration::from_hours( 12 ) };
    Tdb jump{ t0 + tf::Duration::from_hours( 6 ) };
    Vec3d dv{ 0.0, 2e-4, 0.0 };
    dyn::Model lighter{ leo_model( 80.0 ) };
    FixSet fixes{ fixes_with_impulse(
        model(), t0, leo400(), jump, dv, fix_epochs( t0, t1, tf::Duration::from_seconds( 30 ) ), 0.0, 1, &lighter ) };

    [[nodiscard]] OdProblem problem( Manoeuvre burn ) const
    {
        Vec6d guess = leo400();
        guess.head< 3 >() += Vec3d{ 0.3, -0.2, 0.1 };
        burn.epoch = jump;
        return OdProblem{ .model = &model(),
                          .t0 = t0,
                          .t1 = t1,
                          .x0 = guess,
                          .estimated = { { .name = "Cd" } },
                          .fixes = fixes,
                          .manoeuvres = { burn } };
    }
};

const MassCase& mass_case()
{
    static const MassCase c;
    return c;
}

OdSettings tight()
{
    return { .integrator = dyn::Options{ .rtol = 1e-13, .atol = 1e-13 }, .edit = 0.0 };
}

// The state at `to` from x at `from` with the model in double (1e-13), Cd as given.
Vec6d propagated( const dyn::Model& m, const Tdb& from, const Vec6d& x, double cd, const Tdb& to )
{
    const std::vector< double > p{ 0.0, cd, 0.0, 0.0 }; // aN, Cd, aR, aT
    const auto f = m.dynamics( std::span< const double >{ p } ).value();
    return dyn::propagate( f, dyn::Dop853Settings{ .rtol = 1e-13, .atol = 1e-13 }, from, x, to ).value().end.x;
}

} // namespace

TEST_CASE( "The mass ratio of a burn (spec 0019 (3), (4))", "[estimation][od][manoeuvre][mass]" )
{
    using lunorbit::Vec3;
    const auto column = []( double value, std::size_t j )
    {
        Global g{ value };
        g.d.resize( j + 1 );
        g.d[j] = 1.0;
        return g;
    };
    const Vec3d dv{ 1e-3, 5e-3, -2e-3 };
    const Vec3< Global > dvv{ column( dv[0], 0 ), column( dv[1], 1 ), column( dv[2], 2 ) };
    const Global mass = column( 100.0, 3 );
    // (4): the rocket equation and its partials with respect to dv; the mass before does not enter.
    const Manoeuvre rocket{ .specific_impulse = 1.0 };
    const Global ratio = mass_ratio( rocket, dvv, mass ).value();
    const double expected = std::exp( -dv.norm() / standard_gravity );
    CHECK( std::abs( ratio.v - expected ) < 1e-15 );
    for ( std::size_t i = 0; i < 3; ++i )
    {
        const double partial = -expected * dv[static_cast< Eigen::Index >( i )] / ( standard_gravity * dv.norm() );
        CHECK( std::abs( ratio.d.get( i ) - partial ) < 1e-14 * std::abs( partial ) );
    }
    CHECK( ratio.d.get( 3 ) == 0.0 );
    // At dv = 0 nothing is spent, and the derivative is taken as 0.
    const Vec3< Global > zero{ column( 0.0, 0 ), column( 0.0, 1 ), column( 0.0, 2 ) };
    const Global none = mass_ratio( rocket, zero, mass ).value();
    CHECK( none.v == 1.0 );
    CHECK( none.d.get( 0 ) == 0.0 );
    // (3): the report, whatever dv; its partial with respect to the mass before.
    const Manoeuvre report{ .delta_mass = -20.0 };
    const Global given = mass_ratio( report, dvv, mass ).value();
    CHECK( given.v == 0.8 );
    CHECK( given.d.get( 0 ) == 0.0 );
    CHECK( std::abs( given.d.get( 3 ) - 20.0 / 1e4 ) < 1e-18 );
    CHECK( !mass_ratio( Manoeuvre{ .delta_mass = -100.0 }, dvv, mass ).has_value() );
    // What may be given.
    CHECK( !mass_change_problem( rocket ).has_value() );
    CHECK( !mass_change_problem( report ).has_value() );
    CHECK( !mass_change_problem( Manoeuvre{} ).has_value() );
    CHECK( mass_change_problem( Manoeuvre{ .delta_mass = 1.0 } ).has_value() );
    CHECK( mass_change_problem( Manoeuvre{ .specific_impulse = -1.0 } ).has_value() );
    CHECK( mass_change_problem( Manoeuvre{ .delta_mass = -1.0, .specific_impulse = 220.0 } ).has_value() );
}

TEST_CASE(
    "Orbit determination: a burn that changes the mass (spec 0019 test 16)", "[estimation][od][manoeuvre][mass]" )
{
    const MassCase& c = mass_case();
    // (3): the mass change as reported.
    const auto reported = estimate( c.problem( { .delta_mass = -20.0 } ), tight() );
    INFO( ( reported ? "" : reported.error().message ) );
    REQUIRE( reported );
    CHECK( ( reported->manoeuvres[0].delta_v - c.dv ).cwiseAbs().maxCoeff() < 1e-9 );
    CHECK( std::abs( reported->parameters.at( "Cd" )[0] - 2.2 ) < 1e-6 );
    CHECK( ( reported->x0 - leo400() ).head< 3 >().norm() < 1e-6 );
    CHECK( reported->manoeuvres[0].delta_mass == -20.0 ); // as reported, to the bit
    CHECK( reported->manoeuvres[0].mass == 80.0 );
    CHECK( reported->segments[1].residual_rms_rtn.maxCoeff() < 1e-7 );
    REQUIRE( reported->arc.mass_ratio.size() == 2 );
    CHECK( reported->arc.mass_ratio[1].v == 0.8 );

    // (4): the specific impulse that spends a fifth of the mass at the true dv; the mass follows the estimate.
    const double isp = c.dv.norm() / ( standard_gravity * std::log( 1.25 ) );
    const auto rocket = estimate( c.problem( { .specific_impulse = isp } ), tight() );
    INFO( ( rocket ? "" : rocket.error().message ) );
    REQUIRE( rocket );
    UNSCOPED_INFO( "the rocket equation: " << rocket->iterations << " iterations" );
    CHECK( ( rocket->manoeuvres[0].delta_v - c.dv ).cwiseAbs().maxCoeff() < 1e-9 );
    CHECK( std::abs( rocket->parameters.at( "Cd" )[0] - 2.2 ) < 1e-6 );
    CHECK( std::abs( rocket->manoeuvres[0].mass - 80.0 ) < 1e-3 );
    CHECK( std::abs( rocket->manoeuvres[0].delta_mass + 20.0 ) < 1e-3 );
    // The mass ratio carries the columns of the estimated dv.
    const auto t = static_cast< std::size_t >(
        std::ranges::find( rocket->columns, std::string{ "dv[0][T]" } ) - rocket->columns.begin() );
    const double partial = -0.8 / ( standard_gravity * isp );
    CHECK( std::abs( rocket->arc.mass_ratio[1].d.get( t ) - partial ) < 1e-6 * std::abs( partial ) );

    // Without the mass change in the model the lighter spacecraft's drag is not met: the residuals show it.
    const auto without = estimate( c.problem( {} ), tight() );
    REQUIRE( without );
    CHECK( without->manoeuvres[0].mass == 0.0 );
    CHECK( without->arc.mass_ratio.empty() );
    UNSCOPED_INFO(
        "without the mass change: residual RMS " << without->segments[1].residual_rms_rtn.maxCoeff() * 1e3 << " m, Cd "
                                                 << without->parameters.at( "Cd" )[0] );
    CHECK( without->segments[1].residual_rms_rtn.maxCoeff() > 1e-3 );
    CHECK( std::abs( without->parameters.at( "Cd" )[0] - 2.2 ) > 0.05 );

    // Errors.
    const auto message = []( const OdProblem& problem )
    {
        const auto od = estimate( problem, tight() );
        return od ? std::string{} : od.error().message;
    };
    CHECK( message( c.problem( { .delta_mass = -1.0, .specific_impulse = 220.0 } ) ).contains( "not both" ) );
    CHECK( message( c.problem( { .delta_mass = 1.0 } ) ).contains( "negative" ) );
    CHECK( message( c.problem( { .delta_mass = -100.0 } ) ).contains( "from a mass of 100 kg" ) );
    const dyn::Model unscaled = leo_model( 100.0, false );
    OdProblem no_scale = c.problem( { .delta_mass = -20.0 } );
    no_scale.model = &unscaled;
    no_scale.estimated.clear();
    CHECK( message( no_scale ).contains( "has no scale parameter" ) );
}

TEST_CASE(
    "Prediction: the mass the arc ends with, and a planned burn's (spec 0019 test 17)",
    "[estimation][od][manoeuvre][mass]" )
{
    const MassCase& c = mass_case();
    const OdResult od = estimate( c.problem( { .delta_mass = -20.0 } ), tight() ).value();
    const double cd = od.parameters.at( "Cd" )[0];
    const Tdb planned = c.t1 + tf::Duration::from_hours( 2 );
    const Tdb to = c.t1 + tf::Duration::from_hours( 6 );
    const Vec3d dv{ 0.0, 1e-4, 0.0 };
    const PredictionSettings settings{ .to = to,
                                       .integrator = dyn::Options{ .rtol = 1e-13, .atol = 1e-13 },
                                       .manoeuvres = { { .epoch = planned, .delta_v = dv, .delta_mass = -8.0 } } };
    const auto prediction = predict( model(), od, settings );
    INFO( ( prediction ? "" : prediction.error().message ) );
    REQUIRE( prediction );
    CHECK( std::abs( prediction->mass - 80.0 ) < 1e-12 );
    REQUIRE( prediction->masses.size() == 1 );
    CHECK( prediction->masses[0].delta_mass == -8.0 ); // as reported, to the bit
    CHECK( prediction->masses[0].mass == 72.0 );
    CHECK( prediction->parameters.at( "Cd" ) == cd ); // the coefficient itself, not the scale over the mass ratio

    // By hand: with the model of 80 kg to the planned burn, the jump, with the model of 72 kg after it.
    const Vec6d at_end = od.arc.values( c.t1 ).value();
    const Tdb before = c.t1 + tf::Duration::from_hours( 1 );
    const Tdb after = c.t1 + tf::Duration::from_hours( 5 );
    const Vec6d expected_before = propagated( c.lighter, c.t1, at_end, cd, before );
    CHECK( ( prediction->state( before ).value() - expected_before ).head< 3 >().norm() < 1e-9 );
    Vec6d x = propagated( c.lighter, c.t1, at_end, cd, planned );
    const auto axes = dyn::rtn_axes( Vec3d{ x.head< 3 >() }, Vec3d{ x.tail< 3 >() } ).axes;
    x.tail< 3 >() += axes[1] * dv[1];
    const dyn::Model lightest = leo_model( 72.0 );
    const Vec6d expected_after = propagated( lightest, planned, x, cd, after );
    CHECK( ( prediction->state( after ).value() - expected_after ).head< 3 >().norm() < 1e-9 );
    // The mass matters there: the model's 100 kg gives another orbit.
    const Vec6d heavy = propagated( model(), c.t1, at_end, cd, before );
    CHECK( ( heavy - expected_before ).head< 3 >().norm() > 1e-4 );

    // From a state: the mass given with it; without it, the model's.
    const StateStart start{ .epoch = c.t1,
                            .x = at_end,
                            .covariance = Mat6d{ Mat6d::Identity() * 1e-8 },
                            .parameters = { { "Cd", cd } },
                            .mass = 80.0 };
    const auto from_state = predict_from_state( model(), start, settings ).value();
    CHECK( ( from_state.state( after ).value() - expected_after ).head< 3 >().norm() < 1e-9 );
    CHECK( std::abs( from_state.masses[0].mass - 72.0 ) < 1e-12 );
    StateStart heavier = start;
    heavier.mass = 0.0;
    const auto of_the_model = predict_from_state( model(), heavier, settings ).value();
    CHECK( std::abs( of_the_model.masses[0].mass - 92.0 ) < 1e-12 );
    CHECK( ( of_the_model.state( before ).value() - heavy ).head< 3 >().norm() < 1e-9 );
    // A planned burn that asks for both forms, and a start with a mass on a model without one.
    PredictionSettings both = settings;
    both.manoeuvres[0].specific_impulse = 220.0;
    CHECK( !predict( model(), od, both ).has_value() );
    StateStart negative = start;
    negative.mass = -1.0;
    CHECK( !predict_from_state( model(), negative, settings ).has_value() );
}

TEST_CASE(
    "Orbit determination: a drag coefficient in steps of its own (spec 0015 test 17)", "[estimation][od][steps]" )
{
    const auto& m = model();
    const Tdb t0 = tdb( "2026-01-02T00:00:00 TDB" );
    const Tdb t1 = t0 + tf::Duration::from_hours( 12 );
    const auto boundaries = segment_boundaries( t0, t1, tf::Duration::from_minutes( 30 ) );
    REQUIRE( boundaries.size() == 23 );
    // The truth's Cd changes every three hours; its empirical components are zero.
    const std::vector< double > three_hours{ 2.5, 2.1, 2.8, 2.3 };
    Truth truth{ .radial = std::vector< double >( 24, 0.0 ),
                 .cross_track = std::vector< double >( 24, 0.0 ),
                 .drag = {} };
    for ( std::size_t k = 0; k < 24; ++k )
    {
        truth.drag.push_back( three_hours[k / 6] );
    }
    const auto epochs = fix_epochs( t0, t1, tf::Duration::from_seconds( 30 ) );
    const FixSet fixes = chained_fixes( m, t0, leo400(), boundaries, truth, epochs );
    Vec6d guess = leo400();
    guess.head< 3 >() += Vec3d{ 0.6, -0.5, 0.6 };
    guess.tail< 3 >() += Vec3d{ -0.6e-3, 0.5e-3, 0.6e-3 };
    OdProblem problem{ .model = &m,
                       .t0 = t0,
                       .t1 = t1,
                       .boundaries = boundaries,
                       .x0 = guess,
                       .x0_sigma = Vec6d::Zero(),
                       .estimated = { { .name = "Cd", .per_segment = true, .step = 3.0 * 3600.0 } },
                       .fixes = fixes };
    const OdSettings settings{ .integrator = dyn::Options{ .rtol = 1e-13, .atol = 1e-13 } };
    const auto state_error = [&]( const OdResult& od )
    {
        double e = 0.0;
        for ( std::size_t i = 0; i < epochs.size(); i += 10 )
        {
            const Tdb tau = tdb_of( epochs[i] );
            const Vec6d x = lunorbit::math::values( od.arc.state( tau ).value() );
            const Vec6d fix = to_itrf( itrf_map( m.earth_orientation(), tau ).value(), x );
            e = std::max( e, ( fix.head< 3 >() - fixes.positions[i] ).norm() );
        }
        return e;
    };

    // Four values in twenty-four segments.
    const auto od = estimate( problem, settings );
    INFO( ( od ? "" : od.error().message ) );
    REQUIRE( od );
    REQUIRE( od->columns.size() == 6 + 4 );
    CHECK( od->columns[6] == "Cd[0]" );
    CHECK( od->columns[9] == "Cd[3]" );
    REQUIRE( od->steps.at( "Cd" ).size() == 24 );
    CHECK( od->steps.at( "Cd" )[5] == 0 );
    CHECK( od->steps.at( "Cd" )[6] == 1 );
    CHECK( od->steps.at( "Cd" )[23] == 3 );
    double e_cd = 0.0;
    for ( std::size_t j = 0; j < 4; ++j )
    {
        e_cd = std::max( e_cd, std::abs( od->parameters.at( "Cd" )[j] - three_hours[j] ) / three_hours[j] );
    }
    UNSCOPED_INFO( od->iterations << " iterations, state " << state_error( *od ) << " km, Cd " << e_cd );
    CHECK( e_cd <= 1e-6 );
    CHECK( state_error( *od ) <= 1e-6 );

    // Beside along-track accelerations per segment held near zero (a hundredth of the drag: a constant along-track
    // push over a step and its Cd are nearly one signal, and the a priori sigma is what tells them apart): full
    // rank, the same orbit.
    problem.estimated.push_back( { .name = "aT", .per_segment = true, .sigma = 1e-11 } );
    const auto both = estimate( problem, settings );
    INFO( ( both ? "" : both.error().message ) );
    REQUIRE( both );
    CHECK( both->columns.size() == 6 + 4 + 24 );
    CHECK( both->steps.count( "aT" ) == 0 );
    UNSCOPED_INFO( "with aT per segment: state " << state_error( *both ) << " km" );
    CHECK( state_error( *both ) <= 1e-5 );

    // A step needs per_segment, and is not negative.
    problem.estimated = { { .name = "Cd", .step = 3600.0 } };
    const auto alone = estimate( problem, settings );
    REQUIRE( !alone );
    CHECK(
        alone.error().message ==
        "parameter 'Cd': a step is a positive time and needs per_segment (a value per step of the segments)" );
    problem.estimated = { { .name = "Cd", .per_segment = true, .step = -1.0 } };
    CHECK_FALSE( estimate( problem, settings ) );
}

TEST_CASE( "Orbit determination: the mass as a parameter (spec 0026 test 4)", "[estimation][od][mass][spec0026]" )
{
    // The truth 5 % lighter than the model's 100 kg; noise-free fixes every 30 s over 12 hours.
    const dyn::Model truth = leo_model( 100.0, true, 95.0 );
    const dyn::Model m = leo_model( 100.0, true, 100.0 );
    const Tdb t0 = tdb( "2026-01-02T00:00:00 TDB" );
    const Tdb t1 = t0 + tf::Duration::from_hours( 12 );
    const auto epochs = fix_epochs( t0, t1, tf::Duration::from_seconds( 30 ) );
    FixSet fixes = simulate_fixes( truth, t0, leo400(), epochs, { .sigma_r = 0.0, .velocities = false }, 1 ).value();
    fixes.sigma_r = 1e-3;
    OdProblem problem{ .model = &m,
                       .t0 = t0,
                       .t1 = t1,
                       .boundaries = {},
                       .x0 = leo400(),
                       .x0_sigma = Vec6d::Zero(),
                       .estimated = { { .name = "mass" } },
                       .fixes = fixes };
    const OdSettings settings{ .integrator = dyn::Options{ .rtol = 1e-13, .atol = 1e-13 } };
    const auto od = estimate( problem, settings );
    INFO( ( od ? "" : od.error().message ) );
    REQUIRE( od );
    UNSCOPED_INFO( "mass " << od->parameters.at( "mass" )[0] << " kg in " << od->iterations << " iterations" );
    CHECK( std::abs( od->parameters.at( "mass" )[0] - 95.0 ) < 1e-6 );

    // Cd and the mass act as one: Cd A / m. Together they cannot be estimated.
    problem.estimated = { { .name = "Cd" }, { .name = "mass" } };
    const auto both = estimate( problem, settings );
    REQUIRE( !both );
    CHECK( both.error().message.contains( "rank deficient" ) );

    // As a consider parameter of the prediction, 5 % of the mass widens the orbit as 5 % of Cd does.
    problem.estimated = {};
    FixSet own = simulate_fixes( m, t0, leo400(), epochs, { .sigma_r = 0.0, .velocities = false }, 1 ).value();
    own.sigma_r = 1e-3;
    problem.fixes = own;
    const auto fit = estimate( problem, settings ).value();
    const Tdb t_e = t1 + tf::Duration::from_hours( 6 );
    const auto by_mass = predict( m, fit, { .to = t_e, .consider = { { "mass", 5.0 } } } ).value();
    const auto by_cd = predict( m, fit, { .to = t_e, .consider = { { "Cd", 0.11 } } } ).value();
    const Mat6d a = by_mass.state_covariance( t_e ).value();
    const Mat6d b = by_cd.state_covariance( t_e ).value();
    UNSCOPED_INFO( "relative difference " << ( a - b ).cwiseAbs().maxCoeff() / b.cwiseAbs().maxCoeff() );
    CHECK( ( a - b ).cwiseAbs().maxCoeff() <= 1e-9 * b.cwiseAbs().maxCoeff() );
}

TEST_CASE( "Orbit determination: the editing's cap (spec 0015 revision 8, test 22)", "[estimation][od]" )
{
    const auto& m = model();
    const Tdb t0 = tdb( "2026-01-02T00:00:00 TDB" );
    const Tdb t1 = t0 + tf::Duration::from_hours( 6 );
    const auto epochs = fix_epochs( t0, t1, tf::Duration::from_seconds( 60 ) );
    // 30 % of the fixes 200 m off.
    const FixSet fixes = simulate_fixes(
                             m, t0, leo400(), epochs,
                             { .sigma_r = 1e-3, .velocities = false, .outlier_fraction = 0.3, .outlier_size = 0.2 }, 3 )
                             .value();
    const OdProblem problem{ .model = &m,
                             .t0 = t0,
                             .t1 = t1,
                             .boundaries = {},
                             .x0 = leo400(),
                             .x0_sigma = Vec6d::Zero(),
                             .estimated = { { .name = "Cd" } },
                             .fixes = fixes };
    const auto capped = estimate( problem );
    INFO( ( capped ? "" : capped.error().message ) );
    REQUIRE( capped );
    const auto most = static_cast< std::size_t >( 0.1 * static_cast< double >( epochs.size() ) );
    CHECK( capped->edited == most );
    // Those edited are among the largest residuals: outliers of 200 m (decided on an earlier linearisation, so
    // their order among the outliers' equal sizes is not the final residuals').
    for ( std::size_t i = 0; i < epochs.size(); ++i )
    {
        if ( !capped->used[i] )
        {
            CHECK( capped->residuals[i].head< 3 >().norm() > 0.1 );
        }
    }
    const auto uncapped = estimate( problem, { .edit_cap = 0.0 } ).value();
    UNSCOPED_INFO( "edited with the cap " << capped->edited << ", without " << uncapped.edited );
    CHECK( uncapped.edited > most );
}

// ------------------------------------------------------------------------------------------------------------------
// Spec 0027 increment 3b: a finite burn determined from the fixes.

namespace
{

using Global = lunorbit::math::Dual< double, lunorbit::math::Dynamic >;

// The tests' LEO model with a spacecraft of 120 kg, its mass the parameter "mass" (the drag's), and a thrust term in
// RTN through the parameters FR, FT, FN (zero: the burns set them), Isp 220 s.
const dyn::Model& burn_model()
{
    static const dyn::Model m = []
    {
        dyn::ModelDescription d;
        d.bodies = { earth() };
        d.parameters = { { .name = "Cd", .value = 2.2 },
                         { .name = "FR", .value = 0.0 },
                         { .name = "FT", .value = 0.0 },
                         { .name = "FN", .value = 0.0 },
                         { .name = "mass", .value = 120.0 } };
        d.earth_orientation = orientation();
        dyn::Drag friction = drag();
        friction.mass = 120.0;
        friction.mass_parameter = "mass";
        d.dynamics = { .name = "LEO with a thruster",
                       .center = "Earth",
                       .span = week(),
                       .forces = { dyn::PointMass{ .body = "Earth" }, dyn::ZonalJ2{ .body = "Earth" }, friction,
                                   dyn::Thrust{ .body = "Earth",
                                                .radial = "FR",
                                                .along_track = "FT",
                                                .cross_track = "FN",
                                                .specific_impulse = 220.0,
                                                .mass = 120.0,
                                                .mass_parameter = "mass" } } };
        return dyn::build( std::move( d ) ).value();
    }();
    return m;
}

std::array< std::size_t, 3 > thrust_parameters( const dyn::Model& m )
{
    return { m.parameter_index( "FR" ).value_or( 0 ), m.parameter_index( "FT" ).value_or( 0 ),
             m.parameter_index( "FN" ).value_or( 0 ) };
}

// Fixes of the truth: x0 at t0, a burn of thrust f [kN] over [on, off] (its segment), Gaussian noise of sigma [km].
FixSet fixes_with_burn(
    const dyn::Model& m, const Tdb& t0, const Vec6d& x0, const Tdb& on, const Tdb& off, const Vec3d& f,
    std::span< const Gps > epochs, double sigma, std::uint64_t seed )
{
    std::vector< std::vector< Global > > p( 3 );
    for ( std::size_t i = 0; i < 3; ++i )
    {
        for ( const double v : m.parameters() )
        {
            p[i].emplace_back( v );
        }
    }
    const auto idx = thrust_parameters( m );
    for ( std::size_t c = 0; c < 3; ++c )
    {
        p[1][idx[c]] = Global{ f[static_cast< Eigen::Index >( c )] };
    }
    lunorbit::Vec< Global, 6 > x;
    for ( int i = 0; i < 6; ++i )
    {
        x[i] = Global{ x0[i] };
    }
    const std::vector< Tdb > boundaries{ on, off };
    const auto arc =
        dyn::propagate_segments(
            m, t0, x, p, boundaries, tdb_of( epochs.back() ), dyn::Options{ .rtol = 1e-13, .atol = 1e-13 } )
            .value();
    std::mt19937_64 rng{ seed };
    std::normal_distribution< double > normal;
    FixSet out{ .epochs = { epochs.begin(), epochs.end() }, .positions = {}, .velocities = {}, .sigma_r = sigma };
    for ( const Gps& e : epochs )
    {
        const Tdb tau = tdb_of( e );
        Vec6d fix = to_itrf( itrf_map( m.earth_orientation(), tau ).value(), arc.values( tau ).value() );
        for ( int i = 0; i < 3; ++i )
        {
            fix[i] += sigma * normal( rng );
        }
        out.positions.emplace_back( fix.head< 3 >() );
    }
    return out;
}

} // namespace

TEST_CASE( "Orbit determination: a finite burn determined (spec 0027 test 8)", "[estimation][od][burn][spec0027]" )
{
    const dyn::Model& m = burn_model();
    const Tdb t0 = tdb( "2026-01-02T00:00:00 TDB" );
    const Tdb t1 = t0 + tf::Duration::from_hours( 12 );
    const Tdb on = t0 + tf::Duration::from_hours( 6 );
    const Tdb off = on + tf::Duration::from_minutes( 10 );
    const Vec3d truth{ 0.0, 1e-3, 0.0 }; // 1 N along-track
    const auto epochs = fix_epochs( t0, t1, tf::Duration::from_seconds( 30 ) );
    const FixSet fixes = fixes_with_burn( m, t0, leo400(), on, off, truth, epochs, 1e-3, 8 );
    const OdProblem problem{ .model = &m,
                             .t0 = t0,
                             .t1 = t1,
                             .boundaries = segment_boundaries( t0, t1, tf::Duration::from_hours( 3 ) ),
                             .x0 = leo400(),
                             .estimated = { { .name = "Cd" } },
                             .fixes = fixes,
                             .burns = { { .start = on,
                                          .end = off,
                                          .parameters = thrust_parameters( m ),
                                          .thrust = Vec3d{ 0.0, 1.2e-3, 0.0 }, // 20 % off
                                          .sigma = Vec3d::Constant( 2e-4 ) } } };
    const auto od = estimate( problem );
    INFO( ( od ? "" : od.error().message ) );
    REQUIRE( od );
    REQUIRE( od->burns.size() == 1 );
    const BurnResult& b = od->burns[0];
    const Vec3d z = ( b.thrust - truth ).cwiseQuotient( b.sigma );
    const double position = ( od->x0 - leo400() ).head< 3 >().norm() * 1e3;
    double worst = 0.0;
    for ( const auto& segment : od->segments )
    {
        worst = std::max( worst, segment.residual_rms_rtn.maxCoeff() * 1e3 );
    }
    UNSCOPED_INFO(
        "thrust - truth in sigmas " << z.transpose() << ", sigma [mN] " << 1e6 * b.sigma.transpose() << ", x0 "
                                    << position << " m, largest segment RMS " << worst << " m, dv " << b.delta_v * 1e3
                                    << " m/s, propellant " << b.propellant << " kg" );
    CHECK( z.cwiseAbs().maxCoeff() < 3.0 );
    CHECK( b.sigma.maxCoeff() < 1e-5 ); // within 10 mN
    CHECK( position < 5.0 );
    CHECK( worst < 1.5 ); // the fixes' noise: 1 m
    CHECK( std::abs( b.mass_before - 120.0 ) < 1e-12 );
    const double spent = b.thrust.norm() * 600.0 / ( 9.80665e-3 * 220.0 );
    CHECK( std::abs( b.propellant - spent ) < 1e-9 );
    CHECK( std::abs( b.delta_v - 9.80665e-3 * 220.0 * std::log( 120.0 / ( 120.0 - spent ) ) ) < 1e-15 );
    CHECK( od->columns[7] == "burn[0][R]" ); // after x0 and Cd

    // The same arc with the burn as an impulse at its middle: its segment's residuals carry the burn's shape.
    OdProblem impulse = problem;
    impulse.burns.clear();
    impulse.manoeuvres = { { .epoch = on + tf::Duration::from_minutes( 5 ),
                             .delta_v = Vec3d{ 0.0, 5e-3, 0.0 },
                             .sigma = Vec3d::Constant( 1e-3 ) } };
    const auto as_impulse = estimate( impulse );
    REQUIRE( as_impulse );
    double impulse_worst = 0.0;
    for ( const auto& segment : as_impulse->segments )
    {
        impulse_worst = std::max( impulse_worst, segment.residual_rms_rtn.maxCoeff() * 1e3 );
    }
    UNSCOPED_INFO( "as an impulse: largest segment RMS " << impulse_worst << " m" );
    CHECK( impulse_worst > 5.0 * worst );

    // Applied as given, at the truth: the same orbit.
    OdProblem applied = problem;
    applied.burns[0].thrust = truth;
    applied.burns[0].estimated = false;
    const auto known = estimate( applied ).value();
    CHECK( known.columns.size() == 7 );
    CHECK( ( known.x0 - leo400() ).head< 3 >().norm() * 1e3 < 5.0 );
}

TEST_CASE( "Prediction: a planned finite burn (spec 0027 increment 3)", "[estimation][od][burn][spec0027]" )
{
    const dyn::Model& m = burn_model();
    const Tdb t0 = tdb( "2026-01-02T00:00:00 TDB" );
    const Tdb on = t0 + tf::Duration::from_hours( 2 );
    const Tdb half = on + tf::Duration::from_minutes( 4 );
    const Tdb off = on + tf::Duration::from_minutes( 10 );
    const Tdb to = t0 + tf::Duration::from_hours( 6 );
    const Vec3d f{ 1e-4, 1e-3, -2e-4 };
    const StateStart start{
        .epoch = t0, .x = leo400(), .covariance = Mat6d{ Mat6d::Identity() * 1e-8 }, .mass = 110.0
    };
    const PredictionSettings settings{
        .to = to,
        .integrator = dyn::Options{ .rtol = 1e-13, .atol = 1e-13 },
        .burns = { { .start = on,
                     .end = off,
                     .parameters = thrust_parameters( m ),
                     .levels = { { .until = half, .level = 0.5 }, { .until = off, .level = 1.0 } },
                     .thrust = f,
                     .sigma = Vec3d{ 1e-5, 1e-4, 0.0 } } }
    };
    const auto prediction = predict_from_state( m, start, settings );
    INFO( ( prediction ? "" : prediction.error().message ) );
    REQUIRE( prediction );

    // By hand: the pieces [t0, on), [on, half) at half the thrust, [half, off) at full thrust, then coasting, on the
    // spacecraft of 110 kg.
    const auto by_hand = [&]( const Vec3d& thrust )
    {
        std::vector< std::vector< Global > > p( 4 );
        const auto idx = thrust_parameters( m );
        for ( auto& piece : p )
        {
            for ( std::size_t k = 0; k < m.parameters().size(); ++k )
            {
                piece.emplace_back( m.description().parameters[k].name == "mass" ? 110.0 : m.parameters()[k] );
            }
        }
        for ( std::size_t c = 0; c < 3; ++c )
        {
            p[1][idx[c]] = Global{ 0.5 * thrust[static_cast< Eigen::Index >( c )] };
            p[2][idx[c]] = Global{ thrust[static_cast< Eigen::Index >( c )] };
        }
        lunorbit::Vec< Global, 6 > x;
        for ( int i = 0; i < 6; ++i )
        {
            x[i] = Global{ leo400()[i] };
        }
        const std::vector< Tdb > boundaries{ on, half, off };
        return dyn::propagate_segments( m, t0, x, p, boundaries, to, dyn::Options{ .rtol = 1e-13, .atol = 1e-13 } )
            .value();
    };
    const auto expected = by_hand( f );
    for ( const Tdb& t : { half, off, to } )
    {
        CHECK( ( prediction->state( t ).value() - expected.values( t ).value() ).head< 3 >().norm() < 1e-9 );
    }
    // The burn moved the orbit.
    const Vec6d coasting = by_hand( Vec3d::Zero() ).values( to ).value();
    CHECK( ( coasting - expected.values( to ).value() ).head< 3 >().norm() > 1.0 );

    // Its mass: 110 kg before, |f| (2 min at half the thrust, 6 min at full) over g0 Isp spent.
    REQUIRE( prediction->burns.size() == 1 );
    const BurnResult& b = prediction->burns[0];
    const double spent = f.norm() * ( 0.5 * 240.0 + 360.0 ) / ( 9.80665e-3 * 220.0 );
    CHECK( std::abs( b.mass_before - 110.0 ) < 1e-12 );
    CHECK( std::abs( b.propellant - spent ) < 1e-12 );
    CHECK( std::abs( b.mass_after - ( 110.0 - spent ) ) < 1e-12 );
    CHECK( std::abs( b.delta_v - 9.80665e-3 * 220.0 * std::log( 110.0 / ( 110.0 - spent ) ) ) < 1e-15 );
    CHECK( b.thrust == f );
    CHECK_FALSE( b.estimated );
    CHECK( std::abs( prediction->arc.relative_mass_at( to ).v * 110.0 - b.mass_after ) < 1e-12 );

    // The execution's sigmas as consider columns after the start's six; the component without one has none.
    REQUIRE( prediction->columns.size() == 8 );
    CHECK( prediction->columns[6] == "plan:burn[0][R]" );
    CHECK( prediction->columns[7] == "plan:burn[0][T]" );
    // The columns against central differences (1 mN, the thrust's h^2 terms below the integrator's error).
    const auto x_to = prediction->state_columns( to ).value();
    for ( int c = 0; c < 2; ++c )
    {
        Vec3d step = Vec3d::Zero();
        step[c] = 1e-6;
        const Vec6d diff =
            ( by_hand( f + step ).values( to ).value() - by_hand( f - step ).values( to ).value() ) / 2e-6;
        for ( int i = 0; i < 3; ++i )
        {
            const double column = x_to[i].d.get( 6 + static_cast< std::size_t >( c ) );
            CHECK( std::abs( column - diff[i] ) < 1e-6 * diff.head< 3 >().norm() + 1e-6 );
        }
    }
    // The execution's uncertainty grows the covariance after the burn, not before it.
    const Tdb before = on - tf::Duration::from_minutes( 1 );
    PredictionSettings exact = settings;
    exact.burns[0].sigma = Vec3d::Zero();
    const auto without = predict_from_state( m, start, exact ).value();
    CHECK( without.columns.size() == 6 );
    CHECK(
        std::abs(
            prediction->state_covariance( before ).value().trace() -
            without.state_covariance( before ).value().trace() ) < 1e-15 );
    CHECK( prediction->state_covariance( to ).value().trace() > 1.5 * without.state_covariance( to ).value().trace() );

    // What is refused: a burn before t_p (one at t_p is applied from there, spec 0027 increment 3d), past t_e, burns
    // out of order or overlapping, an impulse inside one, parameters of no thrust term, a continued burn without an OD.
    const auto refused = [&]( const PredictionSettings& s )
    {
        const auto r = predict_from_state( m, start, s );
        UNSCOPED_INFO( ( r ? std::string{ "accepted" } : r.error().message ) );
        return !r.has_value();
    };
    PredictionSettings bad = exact;
    bad.burns[0].start = t0 - tf::Duration::from_seconds( 1 );
    CHECK( refused( bad ) );
    bad = exact;
    bad.burns[0].continues = 0;
    CHECK( refused( bad ) );
    bad = exact;
    bad.burns[0].end = to + tf::Duration::from_minutes( 1 );
    bad.burns[0].levels.clear();
    CHECK( refused( bad ) );
    bad = exact;
    bad.burns.push_back( exact.burns[0] );
    CHECK( refused( bad ) );
    bad = exact;
    bad.manoeuvres = { { .epoch = half, .delta_v = Vec3d{ 0.0, 1e-4, 0.0 } } };
    CHECK( refused( bad ) );
    bad = exact;
    bad.burns[0].parameters = { 0, 1, 2 };
    CHECK( refused( bad ) );
}

TEST_CASE( "Finite burns: what is refused (spec 0027 test 8)", "[estimation][od][burn][spec0027]" )
{
    const dyn::Model& m = burn_model();
    const Tdb t0 = tdb( "2026-01-02T00:00:00 TDB" );
    const Tdb t1 = t0 + tf::Duration::from_hours( 12 );
    const Tdb on = t0 + tf::Duration::from_hours( 6 );
    const auto epochs = fix_epochs( t0, t1, tf::Duration::from_minutes( 5 ) );
    const OdProblem base{ .model = &m,
                          .t0 = t0,
                          .t1 = t1,
                          .x0 = leo400(),
                          .fixes = fixes_with_burn(
                              m, t0, leo400(), on, on + tf::Duration::from_minutes( 10 ), Vec3d::Zero(), epochs, 1e-3,
                              1 ),
                          .burns = { { .start = on,
                                       .end = on + tf::Duration::from_minutes( 10 ),
                                       .parameters = thrust_parameters( m ),
                                       .thrust = Vec3d{ 0.0, 1e-3, 0.0 } } } };
    const auto message = [&]( const OdProblem& p )
    {
        const auto od = estimate( p );
        REQUIRE( !od );
        return od.error().message;
    };
    {
        auto p = base;
        p.burns[0].end = t1 + tf::Duration::from_minutes( 1 );
        CHECK( message( p ).contains( "inside the arc" ) );
    }
    {
        auto p = base;
        p.burns[0].parameters = { 0, 1, 2 };
        CHECK( message( p ).contains( "not a thrust term's three" ) );
    }
    {
        auto p = base;
        p.estimated = { { .name = "FT" } };
        CHECK( message( p ).contains( "nominal zero, not estimated" ) );
    }
    {
        auto p = base;
        p.manoeuvres = { { .epoch = on + tf::Duration::from_minutes( 5 ) } };
        CHECK( message( p ).contains( "an impulse inside it" ) );
    }
    {
        auto p = base;
        p.burns[0].levels = { { .until = on + tf::Duration::from_minutes( 3 ), .level = 0.5 } };
        CHECK( message( p ).contains( "last level must run to its end" ) );
    }
}

} // namespace lunorbit_unity_id
