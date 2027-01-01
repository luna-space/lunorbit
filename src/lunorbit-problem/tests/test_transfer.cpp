// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Spec 0028 increment 2: the fastest low-thrust transfer on the averaged dynamics (tests 7 to 11): circle to circle
// without J2 against Edelbaum and the small-angle limit of the optimal law, case 1 with J2 against the node's drift
// integrated alone, the problem's partials against central differences, the cost by the number of nodes, and the
// optimum's costates against their own differential equations. Increment 3 (tests 12 to 14): the law flown in the
// full dynamics.

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <format>
#include <limits>
#include <numbers>
#include <print>
#include <random>
#include <string>
#include <utility>
#include <vector>

#include <Eigen/Core>
#include <Eigen/Geometry>
#include <Eigen/SparseCore>
#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/averaged.hpp"
#include "lunorbit/dynamics/eckstein_ustinov.hpp"
#include "lunorbit/dynamics/elements.hpp"
#include "lunorbit/dynamics/equinoctial.hpp"
#include "lunorbit/dynamics/host/integrate.hpp"
#include "lunorbit/dynamics/host/mean_elements.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/low_precision_bodies.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/problem/host/collocation.hpp"
#include "lunorbit/problem/host/derivative_check.hpp"
#include "lunorbit/problem/host/hybrid.hpp"
#include "lunorbit/problem/host/phases.hpp"
#include "lunorbit/problem/host/shooting.hpp"
#include "lunorbit/problem/host/sqp_diagnosis.hpp"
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
constexpr double pi = std::numbers::pi;
constexpr double deg = pi / 180.0;
constexpr double radius = 6378.137;
constexpr double earth_j2 = 1.0826359e-3;
constexpr double thrust = 1.5e-5;               // kN: 15 mN
constexpr double exhaust = 9.80665e-3 * 1500.0; // km/s
constexpr double mass = 150.0;                  // kg

// Case 1's reference satellite from a circular orbit at `altitude` and `inclination` (the node at 30 degrees) to
// `target_altitude` and `target_inclination`, circular; with J2 or without. On circles the averages' integrands
// are smooth in the longitude, and 64 points hold them (spec 0028 test 4).
pr::TransferSetup circle_to_circle(
    double altitude, double inclination, double target_altitude, double target_inclination, double j2,
    std::size_t nodes = 10 )
{
    const double t = std::tan( inclination / 2.0 );
    pr::TransferSetup s{
        .model = { .mu = mu, .j2 = j2, .radius = radius, .thrust = thrust, .exhaust = exhaust, .samples = 64 },
        .target = { .a = radius + target_altitude, .i = target_inclination },
        .nodes = nodes
    };
    s.x0 << radius + altitude, 0.0, 0.0, t * std::cos( 30.0 * deg ), t * std::sin( 30.0 * deg ), mass;
    return s;
}

// The mean semi-major axis and inclination of an averaged state.
double semi_major_axis( const dyn::AveragedState< double >& x )
{
    return x[0] / ( 1.0 - x[1] * x[1] - x[2] * x[2] );
}

double inclination( const dyn::AveragedState< double >& x )
{
    return 2.0 * std::atan( std::hypot( x[3], x[4] ) );
}

// The fastest transfer of `s`, timed and printed.
pr::TransferResult solved( const pr::TransferSetup& s, const std::string& label )
{
    const auto clock = std::chrono::steady_clock::now();
    auto r = pr::fastest_transfer( s );
    const double seconds = std::chrono::duration< double >( std::chrono::steady_clock::now() - clock ).count();
    INFO( ( r ? std::string{} : r.error().message ) );
    REQUIRE( r );
    const auto& o = r->outcome;
    std::println(
        "{}: dv {:.4f} m/s, {:.3f} days, {:.4f} kg; {} iterations, {} evaluations, stationarity {:.1e}, {:.1f} s; "
        "a {:+.1e} m, e {:.1e}, i {:+.1e} rad off",
        label, o.delta_v * 1e3, o.duration / 86400.0, o.propellant, r->sqp.iterations, r->sqp.evaluations,
        r->sqp.stationarity, seconds, ( semi_major_axis( o.end ) - s.target.a ) * 1e3, std::hypot( o.end[1], o.end[2] ),
        inclination( o.end ) - s.target.i );
    CHECK( r->sqp.converged );
    CHECK( r->sqp.met );
    // Constant thrust and specific impulse: the duration is the rocket equation's for the Δv.
    // The rocket equation over the time thrusting (the fraction's share of the duration; a free fraction's varies).
    if ( s.fraction == pr::FractionForm::Given )
    {
        const double c = s.model.exhaust;
        const double thrusting = s.x0[5] * c * ( 1.0 - std::exp( -o.delta_v / c ) ) / s.model.thrust;
        CHECK( std::fabs( s.model.fraction * o.duration - thrusting ) < 1e-9 * o.duration );
    }
    return std::move( *r );
}

// Spec 0028 increment 4: the transfer by collocation on the sparse SQP, printed and checked as `solved` does.
pr::CollocationResult collocated(
    const pr::TransferSetup& s, std::size_t intervals, const std::string& label, unsigned threads = 0 )
{
    const auto clock = std::chrono::steady_clock::now();
    auto r =
        pr::collocated_transfer( pr::CollocationSetup{ .transfer = s, .intervals = intervals, .threads = threads } );
    const double seconds = std::chrono::duration< double >( std::chrono::steady_clock::now() - clock ).count();
    INFO( ( r ? std::string{} : r.error().message ) );
    REQUIRE( r );
    const auto& o = r->outcome;
    std::println(
        "{}: dv {:.4f} m/s, {:.3f} days, {:.4f} kg; {} iterations, {} evaluations, stationarity {:.1e}, {:.2f} s; "
        "a {:+.1e} m, e {:.1e}, i {:+.1e} rad off",
        label, o.delta_v * 1e3, o.duration / 86400.0, o.propellant, r->sqp.iterations, r->sqp.evaluations,
        r->sqp.stationarity, seconds, ( semi_major_axis( o.end ) - s.target.a ) * 1e3, std::hypot( o.end[1], o.end[2] ),
        inclination( o.end ) - s.target.i );
    CHECK( r->sqp.converged );
    CHECK( r->sqp.met );
    // The rocket equation over the time thrusting (the fraction's share of the duration; a free fraction's varies).
    if ( s.fraction == pr::FractionForm::Given )
    {
        const double c = s.model.exhaust;
        const double thrusting = s.x0[5] * c * ( 1.0 - std::exp( -o.delta_v / c ) ) / s.model.thrust;
        CHECK( std::fabs( s.model.fraction * o.duration - thrusting ) < 1e-9 * o.duration );
    }
    return std::move( *r );
}

// Tangential thrust between circles: v0 - v1.
double raising( double a0, double a1 )
{
    return std::sqrt( mu / a0 ) - std::sqrt( mu / a1 );
}

// The node's drift by J2 under tangential thrust on a circle, integrated alone: da/dt = 2 a^(3/2) F / ( m sqrt( mu ) )
// with m = m0 - F t / c, dOmega/dt = -3/2 n J2 ( R / a )^2 cos i.
double node_drift( double a0, double i, double duration )
{
    const auto rates = [i]( double t, const lunorbit::Vec< double, 2 >& y )
    {
        const double a = y[0];
        const double m = mass - thrust / exhaust * t;
        const double n = std::sqrt( mu / ( a * a * a ) );
        return lunorbit::Vec< double, 2 >{ 2.0 * a * std::sqrt( a / mu ) * thrust / m,
                                           -1.5 * n * earth_j2 * ( radius / a ) * ( radius / a ) * std::cos( i ) };
    };
    const auto arc = lunorbit::integrate(
        rates, 0.0, lunorbit::Vec< double, 2 >{ a0, 0.0 }, duration, dyn::Options{ .rtol = 1e-12, .atol = 1e-12 } );
    REQUIRE( arc );
    return arc->end.x[1];
}

// Spec 0028 (4): the averaged state and the costates of ( ln p, f, g, h, k ) together, in normalised time: the
// costates' rates are -dH/dy of H = lambda . dy/dt over y = ( ln p, f, g, h, k ) at fixed costates and mass, by dual
// numbers (d/d ln p = p d/dp).
struct Extremal
{
    const dyn::AveragedModel* model{ nullptr };
    double duration{ 0.0 };

    [[nodiscard]] lunorbit::Vec< double, 11 > operator()( double /*s*/, const lunorbit::Vec< double, 11 >& z ) const
    {
        using D = lunorbit::math::Dual< double, lunorbit::math::Static< 5 > >;
        dyn::AveragedState< D > x;
        dyn::Costates< D > lambda;
        for ( int j = 0; j < 6; ++j )
        {
            x[j] = D{ z[j] };
        }
        x[0].d[0] = z[0];
        for ( int j = 1; j < 5; ++j )
        {
            x[j].d[static_cast< std::size_t >( j )] = 1.0;
        }
        for ( int j = 0; j < 5; ++j )
        {
            lambda[j] = D{ z[6 + j] };
        }
        const auto rates = dyn::averaged_rates( x, lambda, *model );
        D hamiltonian = lambda[0] * rates[0] / x[0];
        for ( int j = 1; j < 5; ++j )
        {
            hamiltonian = hamiltonian + lambda[j] * rates[j];
        }
        lunorbit::Vec< double, 11 > out;
        for ( int j = 0; j < 6; ++j )
        {
            out[j] = rates[j].v * duration;
        }
        for ( int j = 0; j < 5; ++j )
        {
            out[6 + j] = -hamiltonian.d[static_cast< std::size_t >( j )] * duration;
        }
        return out;
    }
};

// Increment 3's start: 2026-01-02, the averaged model's own forces (point mass and J2) or the full model.
Tdb flight_start()
{
    return tf::parse_epoch< tf::TimeScale::TDB >( "2026-01-02T00:00:00 TDB" ).value();
}

const dyn::Model& j2_model()
{
    static const dyn::Model m = []
    {
        dyn::ModelDescription d;
        d.bodies = { { .name = "Earth", .naif_id = 399, .gm = mu, .radius = radius, .j2 = earth_j2 } };
        d.dynamics = { .name = "J2",
                       .center = "Earth",
                       .forces = { dyn::PointMass{ .body = "Earth" }, dyn::ZonalJ2{ .body = "Earth" } } };
        return dyn::build( std::move( d ) ).value();
    }();
    return m;
}

// Every force of the precise OD's model, for the reference satellite (1 m^2, Cd 2.2, Cr 1.3): EIGEN-5C 70 x 70, the
// Sun and the Moon, drag in an exponential atmosphere (500 km, 63.8 km), the Sun's radiation pressure with the Earth's
// shadow, solid tides; a term left out by name.
dyn::Model full_model( const std::string& without = {}, double days = 60.0, double kg = mass )
{
    const std::string tables = LUNORBIT_IERS_TABLES_DIR;
    dyn::ModelDescription d;
    d.ephemerides = { LUNORBIT_DE432S_PATH };
    d.parameters = { { .name = "Cd", .value = 2.2 }, { .name = "Cr", .value = 1.3 } };
    d.bodies = { { .name = "Earth",
                   .naif_id = 399,
                   .gm = mu,
                   .radius = 6378.1363,
                   .shape = dyn::ShapeDescription{ .equatorial_radius = radius, .flattening = 1.0 / 298.257223563 } },
                 { .name = "Moon", .naif_id = 301, .gm = 4902.800066 },
                 { .name = "Sun",
                   .naif_id = 10,
                   .gm = 132712440041.93938,
                   .shape = dyn::ShapeDescription{ .equatorial_radius = 695700.0, .flattening = 0.0 } } };
    d.earth_orientation =
        dyn::EarthOrientationDescription{ .precession_nutation = { tables + "/tab5.2a.txt", tables + "/tab5.2b.txt",
                                                                   tables + "/tab5.2d.txt" },
                                          .eop = LUNORBIT_EOP_2026_PATH };
    std::vector< dyn::ForceDescription > forces{ dyn::PointMass{ .body = "Earth" } };
    const auto add = [&]( const std::string& name, dyn::ForceDescription force )
    {
        if ( name != without )
        {
            forces.push_back( std::move( force ) );
        }
    };
    add( "harmonics",
         dyn::SphericalHarmonics{ .body = "Earth", .field = LUNORBIT_EIGEN5C_PATH, .degree = 70, .order = 70 } );
    add( "moon", dyn::ThirdBody{ .body = "Moon" } );
    add( "sun", dyn::ThirdBody{ .body = "Sun" } );
    add( "drag", dyn::Drag{ .body = "Earth",
                            .scale = "Cd",
                            .area = 1e-6,
                            .mass = kg,
                            .cd = 1.0,
                            .atmosphere = dyn::ExponentialAtmosphere{
                                .reference_height = 500.0, .reference_density = 6.967e-4, .scale_height = 63.822 } } );
    add( "radiation",
         dyn::SolarRadiationPressure{
             .body = "Sun", .scale = "Cr", .area = 1e-6, .mass = kg, .cr = 1.0, .occulters = { "Earth" } } );
    add( "tides", dyn::SolidTides{ .body = "Earth", .bodies = { "Moon", "Sun" } } );
    d.dynamics = { .name = "full",
                   .center = "Earth",
                   .span =
                       dyn::SpanDescription{ .start = flight_start() - tf::Duration::from_days( 1 ),
                                             .end = flight_start() + tf::Duration::nearest( days * 86400.0 ).value() },
                   .forces = std::move( forces ) };
    return dyn::build( std::move( d ) ).value();
}

// Case 1 from the osculating state of mean elements circular at 500 km and 53 degrees (the node at 30 degrees), to
// 1000 km and 53.5 degrees: the start and the transfer solved from its averaged start.
struct Flight
{
    lunorbit::Vec6d x0;
    pr::TransferSetup setup;
    pr::TransferResult result;
};

Flight case_one()
{
    const dyn::ZonalJ2Field field{ .j2 = earth_j2, .radius = radius };
    const dyn::NonsingularElements< double > mean{
        .a = radius + 500.0, .ex = 0.0, .ey = 0.0, .i = 53.0 * deg, .raan = 30.0 * deg, .lambda = 0.0
    };
    Flight out{ .x0 = dyn::analytical_mean_state( mean, mu, field ),
                .setup = circle_to_circle( 500.0, 53.0 * deg, 1000.0, 53.5 * deg, earth_j2 ),
                .result = {} };
    out.setup.x0 = pr::averaged_start( out.x0, mass, out.setup.model );
    out.result = solved( out.setup, "13: case 1 from its averaged start" );
    return out;
}

// The flight's mean elements over the nodal period from `after` against the averaged arc at its middle: the
// differences in a [m], e, i [deg] and the node [deg], and the averaged arc's a, i and node.
struct Arrival
{
    double days{ 0.0 };
    std::array< double, 4 > difference{};
    std::array< double, 3 > averaged{};
};

template< class Sol >
Arrival arrival( const Sol& flight, const dyn::AveragedArc< double >& averaged, const Tdb& t0, const Tdb& after )
{
    const auto m = dyn::mean_elements( flight, mu, after ).value();
    const auto x = averaged.state( m.epoch ).value();
    const double a = semi_major_axis( x );
    const double i = inclination( x );
    const double node = std::atan2( x[4], x[3] );
    const auto& el = m.elements;
    return Arrival{ .days = ( m.epoch - t0 ).to_seconds() / 86400.0,
                    .difference = { ( el.a - a ) * 1e3, std::hypot( el.ex, el.ey ) - std::hypot( x[1], x[2] ),
                                    ( el.i - i ) / deg, std::remainder( el.raan - node, 2.0 * pi ) / deg },
                    .averaged = { a, i, node } };
}

// Test 12: Gauss's equations by dual numbers of the elements (5) in the velocity: the rates of p, f, g, h, k under the
// flown direction against the rows of (7) on (8)'s direction, the integrand that (9) averages, turned by the model's
// pointing (41) where there is one (revision 20); the worst relative to the rows' scale.
double flown_rates_error(
    const lunorbit::Vec6d& x, const dyn::Costates< double >& lambda, const dyn::AveragedModel* pointing = nullptr )
{
    using D = lunorbit::math::Dual< double, lunorbit::math::Static< 3 > >;
    const auto direction = dyn::steered_direction( x, lambda, mu, pointing );
    lunorbit::Vec< D, 6 > xd;
    for ( int k = 0; k < 6; ++k )
    {
        xd[k] = D{ x[k] };
    }
    for ( int k = 0; k < 3; ++k )
    {
        xd[3 + k].d[static_cast< std::size_t >( k )] = 1.0;
    }
    const auto ed = dyn::equinoctial( xd, mu );
    const std::array< D, 5 > rows{ ed.p, ed.f, ed.g, ed.h, ed.k };
    const auto eq = dyn::equinoctial( x, mu );
    const auto gauss = dyn::gauss_equations( eq, mu );
    const auto law = dyn::steering( gauss, lambda, eq.p );
    double worst = 0.0;
    for ( std::size_t j = 0; j < 5; ++j )
    {
        double by_duals = 0.0;
        for ( std::size_t k = 0; k < 3; ++k )
        {
            by_duals += rows[j].d[k] * direction[static_cast< int >( k )];
        }
        const double scale = j == 0 ? eq.p * std::sqrt( eq.p / mu ) : std::sqrt( eq.p / mu );
        const auto executed =
            pointing == nullptr ? law.direction : dyn::detail::averaged_impl::pointed( law.direction, *pointing );
        worst = std::max( worst, std::fabs( by_duals - lunorbit::dot( gauss.b[j], executed ) ) / scale );
    }
    return worst;
}

} // namespace

TEST_CASE( "The fastest transfer against Edelbaum (spec 0028 test 7)", "[problem][transfer][regression]" )
{
    // The optimal law's extra Δv for a plane change over Edelbaum's: with small yaw angles, the modulated yaw
    // k cos( L - Omega ) turns the plane as fast as Edelbaum's constant yaw b switched at the antinodes when
    // k = 4 b / pi, and costs k^2 / 4 = ( 8 / pi^2 ) b^2 / 2 per Δv against his b^2 / 2: the ratio of the extra Δv
    // over the raise alone tends to 8 / pi^2 as the yaw goes to zero, for any profile of b along the transfer.
    const double limit = 8.0 / ( pi * pi );
    std::vector< double > gaps;
    std::vector< double > yaws;
    for ( const double di : { 0.0, 0.1, 0.5 } )
    {
        const auto s = circle_to_circle( 500.0, 53.0 * deg, 1000.0, ( 53.0 + di ) * deg, 0.0 );
        const auto r = solved( s, std::format( "7: di {:3.1f} deg", di ) );
        const auto& o = r.outcome;
        // Against the orbit reached, within the target's tolerances.
        const double a0 = s.x0[0];
        const double a1 = semi_major_axis( o.end );
        const double raise = raising( a0, a1 );
        const double turned = inclination( o.end ) - 53.0 * deg;
        const auto e = pr::edelbaum( mu, a0, a1, turned );
        std::println(
            "7: Edelbaum's {:.4f} m/s, the raise alone {:.4f} m/s, his first yaw {:.2f} deg", e.delta_v * 1e3,
            raise * 1e3, e.yaw / deg );
        CHECK( o.delta_v <= e.delta_v * ( 1.0 + 1e-9 ) );
        if ( di == 0.0 )
        {
            CHECK( std::fabs( o.delta_v / raise - 1.0 ) < 1e-6 );
            continue;
        }
        const double ratio = ( o.delta_v - raise ) / ( e.delta_v - raise );
        std::println(
            "7: the extra Δv {:.6f} of Edelbaum's (8 / pi^2 = {:.6f}, {:+.2e})", ratio, limit, ratio - limit );
        gaps.push_back( ratio - limit );
        yaws.push_back( e.yaw );
        CHECK( ratio > limit );
        CHECK( ratio < 1.0 );
    }
    // The limit's next term goes as the yaw squared: from 0.1 to 0.5 degrees the gap grows as Edelbaum's first yaw
    // squared.
    REQUIRE( gaps.size() == 2 );
    const double growth = gaps[1] / gaps[0];
    const double squared = ( yaws[1] / yaws[0] ) * ( yaws[1] / yaws[0] );
    std::println( "7: the gap grows {:.2f} times, the first yaw squared {:.2f} times", growth, squared );
    CHECK( gaps[0] < 1e-3 );
    CHECK( std::fabs( growth / squared - 1.0 ) < 0.05 );
}

TEST_CASE( "Case 1 with J2: the fastest transfer and the node's drift (spec 0028 test 8)", "[problem][transfer]" )
{
    const auto s = circle_to_circle( 500.0, 53.0 * deg, 1000.0, 53.0 * deg, earth_j2 );
    const auto r = solved( s, "8: case 1" );
    const auto& o = r.outcome;
    // J2's first-order secular rates turn the node and the perigee only: the optimum is tangential thrust.
    CHECK( std::fabs( o.delta_v / raising( s.x0[0], semi_major_axis( o.end ) ) - 1.0 ) < 1e-6 );
    const double drift = std::remainder( std::atan2( o.end[4], o.end[3] ) - 30.0 * deg, 2.0 * pi );
    const double expected = std::remainder( node_drift( s.x0[0], 53.0 * deg, o.duration ), 2.0 * pi );
    std::println(
        "8: the node's drift {:.6f} deg against {:.6f} deg integrated alone ({:+.1e} rad)", drift / deg, expected / deg,
        drift - expected );
    CHECK( std::fabs( std::remainder( drift - expected, 2.0 * pi ) ) < 1e-6 );
}

TEST_CASE( "The transfer's partials (spec 0028 test 9)", "[problem][transfer]" )
{
    const auto s = circle_to_circle( 500.0, 53.0 * deg, 1000.0, 53.5 * deg, earth_j2, 5 );
    const auto p = pr::transfer_problem( s );
    Eigen::VectorXd z = pr::transfer_guess( s );
    // Away from tangential thrust, so that every column moves.
    for ( Eigen::Index j = 0; j + 1 < z.size(); ++j )
    {
        z[j] = 0.3 * std::sin( 1.7 * static_cast< double >( j ) + 0.4 );
    }
    const auto check = pr::check_derivatives( p, z, pr::CheckOptions{ .step = 1e-3, .tolerance = 1e-6 } );
    INFO( ( check ? std::string{} : check.error().message ) );
    REQUIRE( check );
    std::println(
        "9: the worst entry: row {} column {}, {:.6e} against {:.6e} ({:.1e} of its row)", check->worst.row,
        check->worst.column, check->worst.given, check->worst.difference, check->worst.error );
    CHECK( check->passed() );
}

// Run by hand on the Release preset (spec 0028 test 10): 5 degrees, a larger plane change, by the number of nodes.
TEST_CASE( "The transfer's cost by the number of nodes (spec 0028 test 10)", "[problem][transfer][.]" )
{
    for ( const std::size_t nodes : { std::size_t{ 5 }, std::size_t{ 10 }, std::size_t{ 20 } } )
    {
        const auto s = circle_to_circle( 500.0, 53.0 * deg, 1000.0, 58.0 * deg, 0.0, nodes );
        const auto r = solved( s, std::format( "10: {:2} nodes", nodes ) );
        const auto e = pr::edelbaum( mu, s.x0[0], s.target.a, 5.0 * deg );
        std::println( "10: {:2} nodes: dv {:+.3e} of Edelbaum's", nodes, r.outcome.delta_v / e.delta_v - 1.0 );
    }
}

TEST_CASE( "The optimum's costates follow their own equations (spec 0028 test 11)", "[problem][transfer][regression]" )
{
    std::vector< double > mismatch;
    for ( const std::size_t nodes : { std::size_t{ 5 }, std::size_t{ 10 } } )
    {
        const auto s = circle_to_circle( 500.0, 53.0 * deg, 1000.0, 53.5 * deg, 0.0, nodes );
        const auto r = solved( s, std::format( "11: {:2} nodes", nodes ) );
        const Eigen::VectorXd& z = r.sqp.z;
        // The extremal from the start's state and the first node's costates, normalised at each node by the costate of
        // ln p (the solution's gauge) and compared with the node's.
        lunorbit::Vec< double, 11 > y;
        y.head< 6 >() = s.x0;
        y[6] = s.gauge;
        for ( int c = 0; c < 4; ++c )
        {
            y[7 + c] = z[c];
        }
        const Extremal extremal{ .model = &s.model, .duration = z[z.size() - 1] };
        double worst = 0.0;
        double size = 0.0;
        const auto last = static_cast< double >( nodes - 1 );
        for ( std::size_t j = 1; j < nodes; ++j )
        {
            const auto arc = lunorbit::integrate(
                extremal, static_cast< double >( j - 1 ) / last, y, static_cast< double >( j ) / last,
                dyn::Options{ .rtol = 1e-12, .atol = 1e-12 } );
            REQUIRE( arc );
            y = arc->end.x;
            for ( int c = 0; c < 4; ++c )
            {
                const double node = z[static_cast< Eigen::Index >( 4 * j ) + c];
                worst = std::max( worst, std::fabs( y[7 + c] / y[6] - node ) );
                size = std::max( size, std::fabs( node ) );
            }
        }
        const double off_a = y[0] / ( 1.0 - y[1] * y[1] - y[2] * y[2] ) - s.target.a;
        const double off_i = 2.0 * std::atan( std::hypot( y[3], y[4] ) ) - s.target.i;
        std::println(
            "11: {:2} nodes: the extremal's costates within {:.2e} of the nodes' (the largest {:.3f}); "
            "it reaches a {:+.2e} km, i {:+.2e} rad off the target",
            nodes, worst, size, off_a, off_i );
        // The necessary conditions: the extremal follows the nodes, and flown alone it reaches the target.
        CHECK( worst < 2e-3 * size );
        CHECK( std::fabs( off_a ) < 0.05 );
        CHECK( std::fabs( off_i ) < 1e-5 );
        mismatch.push_back( worst );
    }
    // More nodes, closer.
    CHECK( mismatch[1] < mismatch[0] );
}

TEST_CASE( "The law flown: its direction and its element rates (spec 0028 test 12)", "[problem][transfer]" )
{
    const std::array< dyn::Costates< double >, 3 > laws{ dyn::Costates< double >{ 1.0, 0.0, 0.0, 0.0, 0.0 },
                                                         dyn::Costates< double >{ 1.0, 0.4, -0.3, 2.0, 1.1 },
                                                         dyn::Costates< double >{ -0.2, 1.5, 0.7, -3.0, 0.5 } };
    dyn::AveragedModel pointed{ .mu = mu };
    pointed.pointing_r = 0.5 * deg;
    pointed.pointing_t = -0.3 * deg;
    pointed.pointing_n = 0.4 * deg;
    const dyn::AveragedModel straight{ .mu = mu };
    double worst = 0.0;
    double turn = 0.0;
    bool same = true;
    for ( const double e : { 0.0, 0.1, 0.6 } )
    {
        for ( const double u : { 0.0, 1.3, 4.0 } )
        {
            const dyn::Elements< double > el{ .a = radius + 800.0,
                                              .ex = e * std::cos( 0.7 ),
                                              .ey = e * std::sin( 0.7 ),
                                              .i = 63.0 * deg,
                                              .raan = -40.0 * deg,
                                              .u = u };
            for ( const auto& lambda : laws )
            {
                const lunorbit::Vec6d x = dyn::state( el, mu );
                worst = std::max( worst, flown_rates_error( x, lambda ) );
                worst = std::max( worst, flown_rates_error( x, lambda, &pointed ) );
                // Revision 20: no pointing error, the same bits as no model.
                const auto none = dyn::steered_direction( x, lambda, mu, &straight );
                const auto plain = dyn::steered_direction( x, lambda, mu );
                same = same && none[0] == plain[0] && none[1] == plain[1] && none[2] == plain[2];
                const auto turned = dyn::steered_direction( x, lambda, mu, &pointed );
                turn = std::max( turn, std::acos( std::min( 1.0, lunorbit::dot( turned, plain ) ) ) / deg );
            }
        }
    }
    std::println(
        "12: the flown direction's element rates against (7) on (8), turned by (41) or not: {:.1e} of the rows' scale; "
        "the turn up to {:.3f} deg",
        worst, turn );
    CHECK( worst < 1e-14 );
    CHECK( same );
    // The rotation's angle bounds the turn of any direction.
    CHECK( turn > 0.1 );
    CHECK( turn <= std::sqrt( 0.5 * 0.5 + 0.3 * 0.3 + 0.4 * 0.4 ) + 1e-9 );
}

TEST_CASE( "Case 1 flown on J2 (spec 0028 test 13)", "[problem][transfer][regression]" )
{
    const Flight c = case_one();
    const Tdb t0 = flight_start();
    const auto averaged = pr::transfer_arc( c.setup, c.result.sqp.z, t0 );
    REQUIRE( averaged );
    const auto flight = pr::fly_transfer(
        j2_model().dynamics(), c.setup, c.result.sqp.z, t0, c.x0, dyn::Options{ .rtol = 1e-12, .atol = 1e-12 } );
    INFO( ( flight ? std::string{} : flight.error().message ) );
    REQUIRE( flight );
    const Tdb end = flight->end.t;
    const double raise = c.setup.target.a - semi_major_axis( c.setup.x0 );
    const double turn = c.setup.target.i - inclination( c.setup.x0 );
    // a and i relative to their changes; e's difference from the first period's: the two definitions of the mean
    // elements, the analytical theory's of the start and the nodal period's average, differ by about 2e-5 there.
    std::array< double, 3 > worst{};
    double first_e = 0.0;
    for ( const double days : { 0.0, 10.0, 20.0, -1.0 } )
    {
        const Tdb after =
            days < 0.0 ? end - tf::Duration::from_hours( 5 ) : t0 + tf::Duration::nearest( days * 86400.0 ).value();
        const Arrival r = arrival( *flight, *averaged, t0, after );
        std::println(
            "13: day {:5.2f}: flown - averaged: a {:+8.2f} m, e {:+.1e}, i {:+.2e} deg, node {:+.4f} deg", r.days,
            r.difference[0], r.difference[1], r.difference[2], r.difference[3] );
        worst[0] = std::max( worst[0], std::fabs( r.difference[0] ) * 1e-3 / raise );
        first_e = days == 0.0 ? r.difference[1] : first_e;
        worst[1] = std::max( worst[1], std::fabs( r.difference[1] - first_e ) );
        worst[2] = std::max( worst[2], std::fabs( r.difference[2] ) * deg / turn );
    }
    std::println(
        "13: relative to the changes: a {:.1e}, i {:.1e}; e from the first period's {:+.1e}: {:.1e}", worst[0],
        worst[2], first_e, worst[1] );
    CHECK( worst[0] < 1e-3 );
    CHECK( worst[1] < 1e-5 );
    CHECK( worst[2] < 1e-3 );
    CHECK( std::fabs( first_e ) < 1e-4 );
}

// Run by hand on the Release preset (spec 0028 test 14): case 1 in every force of the precise OD's model, in the axes
// of the Earth's equator at the start (18) and in ICRF's, and each force's share by leaving it out.
TEST_CASE( "Case 1 flown in the full model (spec 0028 test 14)", "[problem][transfer][.]" )
{
    const Flight c = case_one();
    const Tdb t0 = flight_start();
    const auto averaged = pr::transfer_arc( c.setup, c.result.sqp.z, t0 );
    REQUIRE( averaged );
    for ( const std::string without : { "", "icrf", "harmonics", "moon", "sun", "drag", "radiation", "tides" } )
    {
        const dyn::Model model = full_model( without );
        const auto f = model.dynamics();
        const auto axes = pr::equator_axes( model.earth_orientation(), t0 );
        REQUIRE( axes );
        const dyn::Rotated< decltype( f ) > turned{ .f = &f,
                                                    .q = without == "icrf" ? lunorbit::Mat3d::Identity() : *axes };
        const auto clock = std::chrono::steady_clock::now();
        const auto flight =
            pr::fly_transfer( turned, c.setup, c.result.sqp.z, t0, c.x0, dyn::Options{ .rtol = 1e-11, .atol = 1e-11 } );
        const double seconds = std::chrono::duration< double >( std::chrono::steady_clock::now() - clock ).count();
        INFO( ( flight ? std::string{} : flight.error().message ) );
        REQUIRE( flight );
        const Arrival r = arrival( *flight, *averaged, t0, flight->end.t - tf::Duration::from_hours( 5 ) );
        std::string label = "no " + without;
        if ( without.empty() || without == "icrf" )
        {
            label = without.empty() ? "all" : "icrf axes";
        }
        std::println(
            "14: {:>12}: day {:5.2f}: flown - averaged: a {:+9.1f} m, e {:+.2e}, i {:+.2e} deg, node "
            "{:+.4f} deg; {:.1f} s",
            label, r.days, r.difference[0], r.difference[1], r.difference[2], r.difference[3], seconds );
    }
    const auto axes = pr::equator_axes( full_model().earth_orientation(), t0 );
    REQUIRE( axes );
    std::println(
        "14: the pole of the equator's axes is {:.4f} deg from ICRF's z", std::acos( ( *axes )( 2, 2 ) ) / deg );
}

TEST_CASE( "Increment 2's optima by collocation (spec 0028 test 17)", "[problem][transfer][collocation][regression]" )
{
    const double limit = 8.0 / ( pi * pi );
    for ( const double di : { 0.0, 0.1, 0.5 } )
    {
        const auto s = circle_to_circle( 500.0, 53.0 * deg, 1000.0, ( 53.0 + di ) * deg, 0.0 );
        const auto c = collocated( s, 36, std::format( "17: di {:3.1f} deg, collocation", di ) );
        const double a0 = s.x0[0];
        const double raise = raising( a0, semi_major_axis( c.outcome.end ) );
        if ( di == 0.0 )
        {
            CHECK( std::fabs( c.outcome.delta_v / raise - 1.0 ) < 1e-6 );
            continue;
        }
        const double turned = inclination( c.outcome.end ) - 53.0 * deg;
        const auto e = pr::edelbaum( mu, a0, semi_major_axis( c.outcome.end ), turned );
        const double ratio = ( c.outcome.delta_v - raise ) / ( e.delta_v - raise );
        std::println( "17: the extra Δv {:.6f} of Edelbaum's ({:+.2e} from 8 / pi^2)", ratio, ratio - limit );
        if ( di == 0.1 )
        {
            CHECK( std::fabs( ratio - limit ) < 1e-3 );
            continue;
        }
        const auto shooting = solved( s, "17: di 0.5 deg, single shooting" );
        std::println(
            "17: collocation against single shooting {:+.2e}", c.outcome.delta_v / shooting.outcome.delta_v - 1.0 );
        CHECK( std::fabs( c.outcome.delta_v / shooting.outcome.delta_v - 1.0 ) < 1e-4 );
        // The points are evaluated over threads, each into its own place: one thread gives the same bits.
        const auto alone = collocated( s, 36, "17: di 0.5 deg, collocation on one thread", 1 );
        CHECK( alone.sqp.z == c.sqp.z );
    }
    // Case 1 with J2: tangential thrust.
    const auto s = circle_to_circle( 500.0, 53.0 * deg, 1000.0, 53.0 * deg, earth_j2 );
    const auto c = collocated( s, 36, "17: case 1 with J2, collocation" );
    CHECK( std::fabs( c.outcome.delta_v / raising( s.x0[0], semi_major_axis( c.outcome.end ) ) - 1.0 ) < 1e-6 );
}

TEST_CASE( "The collocation's accuracy: its law flown (spec 0028 test 18)", "[problem][transfer][collocation]" )
{
    auto s = circle_to_circle( 500.0, 53.0 * deg, 1000.0, 53.5 * deg, earth_j2, 11 );
    std::vector< double > misses;
    for ( const std::size_t n : { 10U, 20U, 40U } )
    {
        const auto c = collocated( s, n, std::format( "18: {} intervals", n ) );
        auto flown_setup = s;
        flown_setup.integration = dyn::Options{ .rtol = 1e-13, .atol = 1e-13 };
        const auto flown = pr::law_end( flown_setup, c.nodes, c.outcome.duration );
        REQUIRE( flown );
        const auto& y = c.outcome.end;
        const double da = ( semi_major_axis( *flown ) - semi_major_axis( y ) ) * 1e3;
        const double di = inclination( *flown ) - inclination( y );
        const double de = std::hypot( ( *flown )[1] - y[1], ( *flown )[2] - y[2] );
        const double change = ( semi_major_axis( y ) - s.x0[0] ) * 1e3;
        std::println(
            "18: {} intervals: flown a {:+.3e} m ({:.1e} of the change), i {:+.2e} rad, e {:.1e}", n, da,
            std::fabs( da ) / change, di, de );
        misses.push_back( std::fabs( da ) / change );
    }
    CHECK( misses.back() < 1e-6 );
    // Fourth order: halving the step divides the miss by about 16.
    std::println( "18: the miss falls by {:.1f} and {:.1f}", misses[0] / misses[1], misses[1] / misses[2] );
    CHECK( misses[0] / misses[1] > 8.0 );
    CHECK( misses[1] / misses[2] > 8.0 );
}

TEST_CASE( "The collocation's partials (spec 0028 test 19)", "[problem][transfer][collocation]" )
{
    const auto s = circle_to_circle( 500.0, 53.0 * deg, 1000.0, 53.5 * deg, earth_j2, 3 );
    const auto start = pr::collocation_start( pr::CollocationSetup{ .transfer = s, .intervals = 4 } );
    REQUIRE( start );
    const pr::SparseProblem p = pr::collocation_problem( start->data );
    // Away from the guess: the nodes turned, the states moved.
    std::mt19937_64 rng{ 19 };
    std::uniform_real_distribution< double > u{ -1.0, 1.0 };
    Eigen::VectorXd z = start->z;
    for ( Eigen::Index k = 0; k < z.size() - 1; ++k )
    {
        z[k] += 1e-3 * u( rng );
    }
    for ( std::size_t j = 0; j < s.nodes; ++j )
    {
        for ( int c = 0; c < 4; ++c )
        {
            z[start->data->w( j ) + c] = 0.3 * u( rng );
        }
    }
    const auto e = p.derivatives( z );
    REQUIRE( e );
    const Eigen::MatrixXd j = Eigen::MatrixXd( e->jacobian );
    double worst_j = 0.0;
    for ( Eigen::Index k = 0; k < z.size(); ++k )
    {
        const double h = 1e-6 * std::max( 1.0, std::fabs( z[k] ) );
        Eigen::VectorXd plus = z;
        Eigen::VectorXd minus = z;
        plus[k] += h;
        minus[k] -= h;
        const auto gp = p.values( plus );
        const auto gm = p.values( minus );
        REQUIRE( gp );
        REQUIRE( gm );
        const Eigen::VectorXd column = ( *gp - *gm ) / ( 2.0 * h );
        for ( Eigen::Index i = 0; i < j.rows(); ++i )
        {
            const double size = std::max( j.row( i ).cwiseAbs().maxCoeff(), 1e-12 );
            worst_j = std::max( worst_j, std::fabs( column[i] - j( i, k ) ) / size );
        }
    }
    // The Hessian against central differences of J^T y.
    Eigen::VectorXd y( p.equations() );
    for ( double& v : y )
    {
        v = u( rng );
    }
    const auto w = p.hessian( z, 1.0, y );
    REQUIRE( w );
    const Eigen::MatrixXd lower = Eigen::MatrixXd( *w );
    const Eigen::MatrixXd full = Eigen::MatrixXd( lower.selfadjointView< Eigen::Lower >() );
    double worst_w = 0.0;
    for ( Eigen::Index k = 0; k < z.size(); ++k )
    {
        const double h = 1e-6 * std::max( 1.0, std::fabs( z[k] ) );
        Eigen::VectorXd plus = z;
        Eigen::VectorXd minus = z;
        plus[k] += h;
        minus[k] -= h;
        const auto ep = p.derivatives( plus );
        const auto em = p.derivatives( minus );
        REQUIRE( ep );
        REQUIRE( em );
        const Eigen::VectorXd column = ( ep->jacobian.transpose() * y - em->jacobian.transpose() * y ) / ( 2.0 * h );
        worst_w = std::max( worst_w, ( column - full.col( k ) ).cwiseAbs().maxCoeff() );
    }
    worst_w /= full.cwiseAbs().maxCoeff();
    std::println(
        "19: {} unknowns, {} constraints: the Jacobian within {:.1e} of its rows, the Hessian {:.1e}", z.size(),
        y.size(), worst_j, worst_w );
    CHECK( worst_j < 1e-6 );
    CHECK( worst_w < 1e-6 );
}

TEST_CASE( "The 5 degree plane change by collocation (spec 0028 test 20)", "[problem][transfer][collocation]" )
{
    // Test 10's case, which single shooting does not converge in 200 iterations (1044.62 to 1044.72 m/s by 5 to 20
    // nodes, still falling).
    const auto s = circle_to_circle( 500.0, 53.0 * deg, 1000.0, 58.0 * deg, 0.0, 10 );
    const auto c = collocated( s, 36, "20: 5 deg, 10 nodes, 36 intervals" );
    const double a1 = semi_major_axis( c.outcome.end );
    const auto e = pr::edelbaum( mu, s.x0[0], a1, inclination( c.outcome.end ) - 53.0 * deg );
    std::println(
        "20: {:.4f} m/s, {:+.2f} % against Edelbaum's {:.4f}", c.outcome.delta_v * 1e3,
        100.0 * ( c.outcome.delta_v / e.delta_v - 1.0 ), e.delta_v * 1e3 );
    CHECK( c.outcome.delta_v * 1e3 < 1044.62 );
    CHECK( c.sqp.iterations < 50 );
}

TEST_CASE(
    "Large plane changes by collocation: nodes and sizes (spec 0028 test 20)", "[problem][transfer][collocation][.]" )
{
    for ( const std::size_t nodes : { 5U, 10U, 20U } )
    {
        const auto s = circle_to_circle( 500.0, 53.0 * deg, 1000.0, 58.0 * deg, 0.0, nodes );
        const std::size_t intervals = 4 * ( nodes - 1 );
        (void)collocated( s, intervals, std::format( "20: 5 deg, {} nodes, {} intervals", nodes, intervals ) );
    }
    for ( const double di : { 10.0, 20.0, 30.0 } )
    {
        const auto s = circle_to_circle( 500.0, 53.0 * deg, 1000.0, ( 53.0 + di ) * deg, 0.0, 10 );
        const std::size_t intervals = di < 25.0 ? 72 : 108;
        (void)collocated( s, intervals, std::format( "20: {:.0f} deg, 10 nodes, {} intervals", di, intervals ) );
    }
}

namespace
{

// A transfer between mean orbits given by their elements (spec 0028 (25), (26)).
dyn::AveragedState< double > averaged( double a, double e, double i, double raan, double aop, double m )
{
    const double t = std::tan( i / 2.0 );
    dyn::AveragedState< double > x;
    x << a * ( 1.0 - e * e ), e * std::cos( aop + raan ), e * std::sin( aop + raan ), t * std::cos( raan ),
        t * std::sin( raan ), m;
    return x;
}

// The mean argument of perigee of an averaged state.
double argument_of_perigee( const dyn::AveragedState< double >& x )
{
    return std::remainder( std::atan2( x[2], x[1] ) - std::atan2( x[4], x[3] ), 2.0 * pi );
}

} // namespace

TEST_CASE( "The target's forms (spec 0028 test 22)", "[problem][transfer][eccentric]" )
{
    const double nan = std::numeric_limits< double >::quiet_NaN();
    const auto names = []( const pr::TransferTarget& t )
    {
        std::string out;
        for ( const auto& c : pr::target_constraints( t ) )
        {
            out += c.name + " ";
        }
        return out;
    };
    const pr::TransferTarget circular{ .a = 7378.0, .i = 0.9 };
    const pr::TransferTarget size{ .a = 7378.0, .e = 0.1, .i = 0.9 };
    const pr::TransferTarget rotated{ .a = 7378.0, .e = 0.1, .i = 0.9, .aop = 1.0 };
    const pr::TransferTarget fixed{ .a = 7378.0, .e = 0.1, .i = 0.9, .aop = 1.0, .raan = 0.5 };
    const pr::TransferTarget equatorial{ .a = 42164.0, .e = 0.1, .i = 0.0, .aop = 1.0, .raan = nan };
    CHECK( names( circular ) == "a tan2_half_i f g " );
    CHECK( names( size ) == "a tan2_half_i e2 " );
    CHECK( names( rotated ) == "a tan2_half_i e_cos_aop e_sin_aop " );
    CHECK( names( fixed ) == "a h k f g " );
    CHECK( names( equatorial ) == "a h k f g " );
    // The rotated form gives e cos( omega ), e sin( omega ) whatever the node; each form meets its own targets on a
    // state of the target's elements.
    for ( const double raan : { 0.0, 1.0, 2.5, -2.0 } )
    {
        const auto x = averaged( 7378.0, 0.1, 0.9, raan, 1.0, 150.0 );
        const auto g = pr::transfer_targets( rotated, x );
        CHECK( std::fabs( g[2] - 0.1 * std::cos( 1.0 ) ) < 1e-15 );
        CHECK( std::fabs( g[3] - 0.1 * std::sin( 1.0 ) ) < 1e-15 );
    }
    for ( const auto& [target, x] : { std::pair{ circular, averaged( 7378.0, 0.0, 0.9, 0.3, 0.0, 150.0 ) },
                                      std::pair{ size, averaged( 7378.0, 0.1, 0.9, 0.3, 2.0, 150.0 ) },
                                      std::pair{ rotated, averaged( 7378.0, 0.1, 0.9, 0.3, 1.0, 150.0 ) },
                                      std::pair{ fixed, averaged( 7378.0, 0.1, 0.9, 0.5, 1.0, 150.0 ) },
                                      std::pair{ equatorial, averaged( 42164.0, 0.1, 0.0, 0.0, 1.0, 150.0 ) } } )
    {
        const auto constraints = pr::target_constraints( target );
        const auto g = pr::transfer_targets( target, x );
        REQUIRE( g.size() == constraints.size() );
        for ( std::size_t r = 0; r < g.size(); ++r )
        {
            INFO( names( target ) << constraints[r].name );
            CHECK( std::fabs( g[r] - constraints[r].target ) < 1e-3 * constraints[r].tolerance );
        }
        // The partials by dual numbers against central differences.
        using D6 = lunorbit::math::Dual< double, lunorbit::math::Static< 6 > >;
        dyn::AveragedState< D6 > xd;
        for ( int c = 0; c < 6; ++c )
        {
            xd[c] = D6::variable( x[c], static_cast< std::size_t >( c ) );
        }
        const auto gd = pr::transfer_targets( target, xd );
        for ( int c = 0; c < 6; ++c )
        {
            const double h = 1e-7 * std::max( 1.0, std::fabs( x[c] ) );
            auto plus = x;
            auto minus = x;
            plus[c] += h;
            minus[c] -= h;
            const auto gp = pr::transfer_targets( target, plus );
            const auto gm = pr::transfer_targets( target, minus );
            for ( std::size_t r = 0; r < g.size(); ++r )
            {
                const double fd = ( gp[r] - gm[r] ) / ( 2.0 * h );
                CHECK( std::fabs( gd[r].d[static_cast< std::size_t >( c )] - fd ) < 1e-6 * ( 1.0 + std::fabs( fd ) ) );
            }
        }
    }
}

TEST_CASE( "Eccentric transfers by collocation (spec 0028 test 23)", "[problem][transfer][eccentric][regression]" )
{
    const auto solve = []( const pr::TransferSetup& s, std::size_t intervals, const std::string& label )
    {
        const auto clock = std::chrono::steady_clock::now();
        auto r = pr::collocated_transfer( pr::CollocationSetup{ .transfer = s, .intervals = intervals } );
        const double seconds = std::chrono::duration< double >( std::chrono::steady_clock::now() - clock ).count();
        INFO( ( r ? std::string{} : r.error().message ) );
        REQUIRE( r );
        const auto& x = r->outcome.end;
        const auto flown = pr::law_end( s, r->nodes, r->outcome.duration );
        REQUIRE( flown );
        const double miss = ( semi_major_axis( *flown ) - semi_major_axis( x ) ) * 1e3;
        std::println(
            "23: {}: dv {:.2f} m/s, {:.3f} days; {} iterations, {} evaluations, {:.2f} s; end e {:.6f}, aop "
            "{:.4f} deg; the law flown misses a by {:.3g} m",
            label, r->outcome.delta_v * 1e3, r->outcome.duration / 86400.0, r->sqp.iterations, r->sqp.evaluations,
            seconds, std::hypot( x[1], x[2] ), argument_of_perigee( x ) / deg, miss );
        CHECK( r->sqp.met );
        return std::pair{ std::move( *r ), miss };
    };
    const dyn::AveragedModel leo{
        .mu = mu, .j2 = earth_j2, .radius = radius, .thrust = thrust, .exhaust = exhaust, .samples = 64
    };

    // GTO (250 x 35786 km, 6 degrees, the apogee on the equator) to GEO, 1000 kg, 300 mN at 1600 s.
    {
        const double rp = radius + 250.0;
        const double ra = radius + 35786.0;
        pr::TransferSetup s{ .model = { .mu = mu,
                                        .j2 = earth_j2,
                                        .radius = radius,
                                        .thrust = 3e-4,
                                        .exhaust = 9.80665e-3 * 1600.0,
                                        .samples = 64 },
                             .target = { .a = 42164.137, .i = 0.0 },
                             .nodes = 10 };
        s.x0 = averaged( 0.5 * ( rp + ra ), ( ra - rp ) / ( ra + rp ), 6.0 * deg, 0.0, 178.0 * deg, 1000.0 );
        const auto [r, miss] = solve( s, 72, "GTO to GEO" );
        CHECK( r.sqp.converged );
        CHECK( std::hypot( r.outcome.end[1], r.outcome.end[2] ) < 1e-6 );
        CHECK( std::fabs( miss ) < 1.0 );
    }
    // A circle at 500 km to an ellipse of a 1000 km mean altitude, e 0.05, the perigee at 90 degrees, the node free:
    // J2 turns the node and the perigee on the way, and the target holds the perigee in the plane.
    pr::TransferSetup ellipse{ .model = leo,
                               .target = { .a = radius + 1000.0, .e = 0.05, .i = 53.0 * deg, .aop = 90.0 * deg },
                               .nodes = 10 };
    ellipse.x0 = averaged( radius + 500.0, 0.0, 53.0 * deg, 30.0 * deg, 0.0, mass );
    const auto [given, given_miss] = solve( ellipse, 36, "circle to ellipse, the perigee given" );
    CHECK( given.sqp.converged );
    CHECK( std::fabs( argument_of_perigee( given.outcome.end ) - 90.0 * deg ) < 1e-5 );
    CHECK( std::fabs( given_miss ) < 1.0 );
    // An ellipse (300 x 1500 km, 98 degrees) to a circle at 1000 km.
    {
        pr::TransferSetup s{ .model = leo, .target = { .a = radius + 1000.0, .i = 98.0 * deg }, .nodes = 10 };
        const double rp = radius + 300.0;
        const double ra = radius + 1500.0;
        s.x0 = averaged( 0.5 * ( rp + ra ), ( ra - rp ) / ( ra + rp ), 98.0 * deg, 30.0 * deg, 45.0 * deg, mass );
        const auto [r, miss] = solve( s, 36, "ellipse to circle" );
        CHECK( r.sqp.converged );
        CHECK( std::fabs( miss ) < 1.0 );
    }
}

TEST_CASE( "An eccentric target with the perigee free (spec 0028 test 23)", "[problem][transfer][eccentric][.]" )
{
    // From a circle, J2 turns every perigee alike, so every perigee costs the same and the optimum is not a point: the
    // solver meets the target at the cost of the perigee given, and its stationarity need not fall (200 iterations).
    const dyn::AveragedModel leo{
        .mu = mu, .j2 = earth_j2, .radius = radius, .thrust = thrust, .exhaust = exhaust, .samples = 64
    };
    pr::TransferSetup s{ .model = leo,
                         .target = { .a = radius + 1000.0, .e = 0.05, .i = 53.0 * deg, .aop = 90.0 * deg },
                         .nodes = 10 };
    s.x0 = averaged( radius + 500.0, 0.0, 53.0 * deg, 30.0 * deg, 0.0, mass );
    const auto given = pr::collocated_transfer( pr::CollocationSetup{ .transfer = s, .intervals = 36 } );
    s.target.aop = std::numeric_limits< double >::quiet_NaN();
    const auto any = pr::collocated_transfer( pr::CollocationSetup{ .transfer = s, .intervals = 36 } );
    REQUIRE( given );
    REQUIRE( any );
    std::println(
        "23: the perigee free: dv {:.4f} m/s against {:.4f} m/s given; {} iterations; the perigee at {:.2f} deg",
        any->outcome.delta_v * 1e3, given->outcome.delta_v * 1e3, any->sqp.iterations,
        argument_of_perigee( any->outcome.end ) / deg );
    CHECK( any->sqp.met );
    CHECK( std::fabs( any->outcome.delta_v / given->outcome.delta_v - 1.0 ) < 1e-6 );
}

namespace
{

// Spec 0028 test 25: a transfer by collocation flown on the model f from the osculating state of its mean start (28)
// at the true longitude 0: the revolutions' means (27) against the design, and the orbit reached (the coasting mean
// at the end) against the designed end. The differences in a [m], e and i [deg], the largest over the revolutions and
// at the arrival.
struct FlownCheck
{
    std::array< double, 3 > worst{};
    std::array< double, 3 > last{};
    std::array< double, 3 > reached{};
    std::size_t revolutions{ 0 };
};

std::array< double, 3 > differences( const lunorbit::Vec< double, 5 >& flown, const dyn::AveragedState< double >& x )
{
    dyn::AveragedState< double > y = x;
    y.head< 5 >() = flown;
    return { ( semi_major_axis( y ) - semi_major_axis( x ) ) * 1e3, std::hypot( y[1], y[2] ) - std::hypot( x[1], x[2] ),
             ( inclination( y ) - inclination( x ) ) / deg };
}

// A transfer by collocation, converged and met.
pr::CollocationResult collocated_any( const pr::TransferSetup& s, std::size_t intervals, const std::string& label )
{
    auto r = pr::collocated_transfer( pr::CollocationSetup{ .transfer = s, .intervals = intervals } );
    INFO( ( r ? std::string{} : r.error().message ) );
    REQUIRE( r );
    std::println(
        "{}: dv {:.4f} m/s, {:.3f} days, {} iterations", label, r->outcome.delta_v * 1e3, r->outcome.duration / 86400.0,
        r->sqp.iterations );
    CHECK( r->sqp.converged );
    CHECK( r->sqp.met );
    return std::move( *r );
}

template< class F >
FlownCheck flown_check(
    const F& f, const pr::TransferSetup& s, const pr::CollocationResult& r, const std::string& label,
    int iterations = 6 )
{
    const Tdb t0 = flight_start();
    const auto clock = std::chrono::steady_clock::now();
    const auto start = dyn::coasting_state( f, t0, lunorbit::Vec< double, 5 >{ s.x0.head< 5 >() }, 0.0, mu );
    INFO( ( start ? std::string{} : start.error().message ) );
    REQUIRE( start );
    CHECK( start->iterations <= iterations );
    const auto flight = pr::flown_transfer( f, s, r.nodes, r.outcome.duration, t0, start->x );
    INFO( ( flight ? std::string{} : flight.error().message ) );
    REQUIRE( flight );
    const auto reached = dyn::coasting_mean( f, flight->end_epoch, flight->end, mu );
    INFO( ( reached ? std::string{} : reached.error().message ) );
    REQUIRE( reached );
    const double seconds = std::chrono::duration< double >( std::chrono::steady_clock::now() - clock ).count();
    FlownCheck out{ .revolutions = flight->revolutions.size() };
    REQUIRE( out.revolutions > 2 );
    const std::size_t count = flight->revolutions.size();
    for ( std::size_t j = 0; j < count; ++j )
    {
        const auto& rev = flight->revolutions[j];
        const auto d = differences( rev.flown, rev.designed );
        for ( std::size_t c = 0; c < 3; ++c )
        {
            out.worst[c] = std::max( out.worst[c], std::fabs( d[c] ) );
        }
        if ( j == 0 || j == count / 4 || j == count / 2 || j == 3 * count / 4 || j + 1 == count )
        {
            std::println(
                "25: {}: day {:7.3f}: flown - designed: a {:+10.2f} m, e {:+.2e}, i {:+.2e} deg", label,
                ( rev.epoch - t0 ).to_seconds() / 86400.0, d[0], d[1], d[2] );
        }
    }
    out.last = differences( flight->revolutions.back().flown, flight->revolutions.back().designed );
    out.reached = differences( reached->elements, flight->designed_end );
    std::println(
        "25: {}: {} revolutions; the start in {} iterations; the orbit reached - the designed end: a {:+.2f} m, e "
        "{:+.2e}, i {:+.2e} deg; {} steps, {:.2f} s",
        label, count, start->iterations, out.reached[0], out.reached[1], out.reached[2], flight->steps, seconds );
    return out;
}

} // namespace

TEST_CASE( "Transfers flown from their numerical mean start (spec 0028 test 25)", "[problem][transfer][flown]" )
{
    const auto f = j2_model().dynamics();
    // Case 1: 500 km to 1000 km, 53 to 53.5 degrees.
    {
        const auto s = circle_to_circle( 500.0, 53.0 * deg, 1000.0, 53.5 * deg, earth_j2 );
        const auto r = collocated( s, 36, "25: case 1" );
        const auto c = flown_check( f, s, r, "case 1" );
        // The averaged dynamics' error: about 3.5 m of a a day (the law on the osculating elements, test 13); the
        // thrust's own short-period terms: started at L = 0, its forced eccentricity 2 F / ( m n v ) = 2.4e-5.
        CHECK( c.worst[0] < 1e-3 * 500e3 );
        CHECK( c.worst[1] < 5e-5 );
        CHECK( c.worst[2] < 1e-3 * 0.5 );
        CHECK( std::fabs( c.reached[0] - c.last[0] ) < 50.0 );
    }
    // GTO to GEO.
    {
        const double rp = radius + 250.0;
        const double ra = radius + 35786.0;
        pr::TransferSetup s{ .model = { .mu = mu,
                                        .j2 = earth_j2,
                                        .radius = radius,
                                        .thrust = 3e-4,
                                        .exhaust = 9.80665e-3 * 1600.0,
                                        .samples = 64 },
                             .target = { .a = 42164.137, .i = 0.0 },
                             .nodes = 10 };
        s.x0 = averaged( 0.5 * ( rp + ra ), ( ra - rp ) / ( ra + rp ), 6.0 * deg, 0.0, 178.0 * deg, 1000.0 );
        const auto r = collocated_any( s, 180, "25: GTO to GEO" );
        const auto c = flown_check( f, s, r, "GTO to GEO" );
        // Within 1e-3 of the raise (17768 km) and of the turn; the orbit reached carries the thrust's short-period
        // terms where it stops: tens of km of a and 1e-3 of e at GEO with 300 mN on a tonne.
        CHECK( c.worst[0] < 1e-3 * 17768e3 );
        CHECK( c.worst[1] < 2e-4 );
        CHECK( c.worst[2] < 1e-3 * 6.0 );
        CHECK( std::fabs( c.reached[0] ) < 130e3 );
        CHECK( std::fabs( c.reached[1] ) < 3e-3 );
    }
    // A circle at 500 km to an ellipse, e 0.05, the perigee at 90 degrees.
    {
        pr::TransferSetup s{ .model = { .mu = mu,
                                        .j2 = earth_j2,
                                        .radius = radius,
                                        .thrust = thrust,
                                        .exhaust = exhaust,
                                        .samples = 64 },
                             .target = { .a = radius + 1000.0, .e = 0.05, .i = 53.0 * deg, .aop = 90.0 * deg },
                             .nodes = 10 };
        s.x0 = averaged( radius + 500.0, 0.0, 53.0 * deg, 30.0 * deg, 0.0, mass );
        const auto r = collocated_any( s, 36, "25: circle to ellipse" );
        const auto c = flown_check( f, s, r, "circle to ellipse" );
        CHECK( c.worst[0] < 1e-3 * 500e3 );
        CHECK( c.worst[1] < 5e-5 );
        CHECK( c.worst[2] < 1e-3 );
    }
}

// Run by hand on the Release preset (spec 0028 test 25): the three transfers flown in every force of the precise OD's
// model, in the axes of the Earth's equator at the start (18), from the osculating state of their mean start in it.
TEST_CASE( "Transfers flown in the full model (spec 0028 test 25)", "[problem][transfer][flown][.]" )
{
    const auto axes = pr::equator_axes( full_model().earth_orientation(), flight_start() );
    REQUIRE( axes );
    // The drag at a GTO's perigee slows the start's fixed point: 10 iterations allowed.
    const auto in_full = [&]( const std::string& without, double kg, const pr::TransferSetup& s,
                              const pr::CollocationResult& r, const std::string& label )
    {
        const dyn::Model model = full_model( without, 85.0, kg );
        const auto f = model.dynamics();
        const dyn::Rotated< decltype( f ) > turned{ .f = &f, .q = *axes };
        static_cast< void >( flown_check( turned, s, r, label, 10 ) );
    };
    {
        const auto s = circle_to_circle( 500.0, 53.0 * deg, 1000.0, 53.5 * deg, earth_j2 );
        const auto r = collocated( s, 36, "25: case 1" );
        in_full( "", mass, s, r, "case 1, full model" );
    }
    {
        const double rp = radius + 250.0;
        const double ra = radius + 35786.0;
        pr::TransferSetup s{ .model = { .mu = mu,
                                        .j2 = earth_j2,
                                        .radius = radius,
                                        .thrust = 3e-4,
                                        .exhaust = 9.80665e-3 * 1600.0,
                                        .samples = 64 },
                             .target = { .a = 42164.137, .i = 0.0 },
                             .nodes = 10 };
        s.x0 = averaged( 0.5 * ( rp + ra ), ( ra - rp ) / ( ra + rp ), 6.0 * deg, 0.0, 178.0 * deg, 1000.0 );
        const auto r = collocated_any( s, 180, "25: GTO to GEO" );
        for ( const std::string without : { "", "harmonics", "moon", "sun", "drag", "radiation", "tides" } )
        {
            in_full( without, 1000.0, s, r, without.empty() ? "GTO to GEO, full model" : "GTO to GEO, no " + without );
        }
    }
}

TEST_CASE(
    "The fastest transfer with a thrust fraction (spec 0028 test 30)", "[problem][transfer][coasting][regression]" )
{
    const auto f = j2_model().dynamics();
    for ( const double turn : { 0.1, 0.5 } )
    {
        const std::string label = std::format( "30: {} deg", turn );
        auto s = circle_to_circle( 500.0, 53.0 * deg, 1000.0, ( 53.0 + turn ) * deg, earth_j2 );
        s.model.samples = 256;
        const auto full = collocated( s, 36, label + ", on throughout" );
        s.model.fraction = 0.8; // the coasts at the antinodes (the placement Nodes)
        const auto coasting = collocated( s, 36, label + ", 80 %" );
        CHECK( coasting.sqp.iterations <= 20 );
        // The time thrusting against the continuous transfer's: the coasts where the turn gains least.
        const double thrusting = 0.8 * coasting.outcome.duration / full.outcome.duration;
        std::println(
            "{}: 80 % takes {:.4f} of the time on throughout, thrusting {:.5f} of its time, Δv {:+.4f} m/s", label,
            coasting.outcome.duration / full.outcome.duration, thrusting,
            ( coasting.outcome.delta_v - full.outcome.delta_v ) * 1e3 );
        CHECK( thrusting <= 1.0 + 1e-9 );
        CHECK( thrusting > 0.98 );
        // The same flow while thrusting: the propellant goes as the time thrusting.
        CHECK( std::fabs( coasting.outcome.propellant / full.outcome.propellant - thrusting ) < 1e-9 );
        // The law flown on J2 with the design's switch (35).
        const auto c = flown_check( f, s, coasting, label + ", 80 %" );
        CHECK( c.worst[0] < 1e-3 * 500e3 );
        CHECK( c.worst[1] < 5e-5 );
        // Absolute, not with the turn (2.0e-4 deg at 0.1 deg, 1.2e-4 at 0.5; 0.8e-4 on throughout, test 25): J2's
        // short-period wobble of the plane meets the switch's half-revolution window, which the average leaves out.
        CHECK( c.worst[2] < 3e-4 );
    }
}

TEST_CASE( "The coasts placed by the effectivity (spec 0028 test 30)", "[problem][transfer][coasting][.]" )
{
    // The effectivity's placement is optimal but ill-conditioned near circles: the eccentricity's costates move the
    // coasts (recorded: the 0.1 degree turn does not converge in 200 iterations, the 0.5 degree one in 136).
    auto s = circle_to_circle( 500.0, 53.0 * deg, 1000.0, 53.5 * deg, earth_j2 );
    s.model.samples = 128;
    s.model.fraction = 0.8;
    const auto nodes = collocated( s, 36, "30: 0.5 deg, 80 %, nodes" );
    s.model.placement = dyn::Placement::Effectivity;
    const auto best = collocated( s, 36, "30: 0.5 deg, 80 %, effectivity" );
    std::println(
        "30: the node's placement costs {:+.4f} m/s over the effectivity's optimum",
        ( nodes.outcome.delta_v - best.outcome.delta_v ) * 1e3 );
    CHECK( nodes.outcome.delta_v >= best.outcome.delta_v - 1e-9 );
}

namespace
{

// The node and the argument of perigee of an averaged state (rad).
double node_of( const dyn::AveragedState< double >& x )
{
    return std::atan2( x[4], x[3] );
}

// Test 33: a problem's Jacobian and Hessian against central differences at z (test 19's measure).
std::pair< double, double > problem_partials(
    const pr::SparseProblem& p, const Eigen::VectorXd& z, std::uint64_t seed, double relative = 1e-6 )
{
    std::mt19937_64 rng{ seed };
    std::uniform_real_distribution< double > u{ -1.0, 1.0 };
    const auto e = p.derivatives( z );
    REQUIRE( e );
    const Eigen::MatrixXd j = Eigen::MatrixXd( e->jacobian );
    const auto step = [&]( Eigen::Index k ) { return relative * std::max( 1.0, std::fabs( z[k] ) ); };
    double worst_j = 0.0;
    for ( Eigen::Index k = 0; k < z.size(); ++k )
    {
        Eigen::VectorXd plus = z;
        Eigen::VectorXd minus = z;
        plus[k] += step( k );
        minus[k] -= step( k );
        const auto gp = p.values( plus );
        const auto gm = p.values( minus );
        REQUIRE( gp );
        REQUIRE( gm );
        const Eigen::VectorXd column = ( *gp - *gm ) / ( 2.0 * step( k ) );
        for ( Eigen::Index i = 0; i < j.rows(); ++i )
        {
            const double size = std::max( j.row( i ).cwiseAbs().maxCoeff(), 1e-12 );
            worst_j = std::max( worst_j, std::fabs( column[i] - j( i, k ) ) / size );
        }
    }
    Eigen::VectorXd y( p.equations() );
    for ( double& v : y )
    {
        v = u( rng );
    }
    const auto w = p.hessian( z, 1.0, y );
    REQUIRE( w );
    const Eigen::MatrixXd lower = Eigen::MatrixXd( *w );
    const Eigen::MatrixXd full = Eigen::MatrixXd( lower.selfadjointView< Eigen::Lower >() );
    double worst_w = 0.0;
    for ( Eigen::Index k = 0; k < z.size(); ++k )
    {
        Eigen::VectorXd plus = z;
        Eigen::VectorXd minus = z;
        plus[k] += step( k );
        minus[k] -= step( k );
        const auto ep = p.derivatives( plus );
        const auto em = p.derivatives( minus );
        REQUIRE( ep );
        REQUIRE( em );
        const Eigen::VectorXd column =
            ( ep->jacobian.transpose() * y - em->jacobian.transpose() * y ) / ( 2.0 * step( k ) );
        worst_w = std::max( worst_w, ( column - full.col( k ) ).cwiseAbs().maxCoeff() );
    }
    return { worst_j, worst_w / full.cwiseAbs().maxCoeff() };
}

} // namespace

TEST_CASE( "A target that drifts with J2 (spec 0028 test 31)", "[problem][transfer][drift]" )
{
    // The rates (39) against the averaged dynamics' own (11): an orbit coasting (no thrust).
    auto s = circle_to_circle( 500.0, 53.0 * deg, 1000.0, 53.5 * deg, earth_j2 );
    {
        dyn::AveragedModel coast = s.model;
        coast.thrust = 0.0;
        const double a = radius + 1000.0;
        const double e = 0.01;
        const double i = 53.5 * deg;
        const double t = std::tan( i / 2.0 );
        dyn::AveragedState< double > x;
        x << a * ( 1.0 - e * e ), e * std::cos( 0.7 ), e * std::sin( 0.7 ), t * std::cos( 0.2 ), t * std::sin( 0.2 ),
            150.0;
        const auto r = dyn::averaged_rates( x, dyn::Costates< double >{ 1.0, 0.0, 0.0, 0.0, 0.0 }, coast );
        const double node = ( x[3] * r[4] - x[4] * r[3] ) / ( x[3] * x[3] + x[4] * x[4] );
        const double perigee = ( x[1] * r[2] - x[2] * r[1] ) / ( x[1] * x[1] + x[2] * x[2] ) - node;
        const auto j2 = pr::j2_rates( s.model, a, e, i );
        std::println(
            "31: the node's rate {:.6e} rad/s ({:.4f} deg/day), the perigee's {:.6e}", j2.node, j2.node / deg * 86400.0,
            j2.perigee );
        CHECK( std::fabs( j2.node / node - 1.0 ) < 1e-12 );
        CHECK( std::fabs( j2.perigee / perigee - 1.0 ) < 1e-12 );
    }
    // Case 1 with its node free, then given where that transfer arrives and drifting back to the start: the same. On
    // 18 intervals: each comparison is of two solves on the same mesh.
    const auto free = collocated( s, 18, "31: case 1, the node free" );
    const auto rates = pr::j2_rates( s.model, s.target.a, 0.0, s.target.i );
    pr::TransferSetup drifting = s;
    drifting.target.raan = node_of( free.outcome.end ) - rates.node * free.outcome.duration;
    drifting.target.node_rate = rates.node;
    const auto same = collocated( drifting, 18, "31: case 1, the node given, drifting" );
    std::println(
        "31: the drifting target from the free transfer's end: {:+.3e} days, {:+.3e} m/s",
        ( same.outcome.duration - free.outcome.duration ) / 86400.0,
        ( same.outcome.delta_v - free.outcome.delta_v ) * 1e3 );
    CHECK( std::fabs( same.outcome.duration - free.outcome.duration ) < 1e-6 * free.outcome.duration );
    // The end's node is the target's at the arrival.
    const double arrival = drifting.target.raan + rates.node * same.outcome.duration;
    CHECK( std::fabs( std::remainder( node_of( same.outcome.end ) - arrival, 2.0 * pi ) ) < 2e-6 );
    // A slower engine arrives later, where the plane has gone further: the drifting target costs more than a free node.
    pr::TransferSetup slow = drifting;
    slow.model.thrust *= 0.9;
    pr::TransferSetup slow_free = s;
    slow_free.model.thrust *= 0.9;
    const auto late = collocated( slow, 18, "31: 90 % thrust, the node given, drifting" );
    const auto late_free = collocated( slow_free, 18, "31: 90 % thrust, the node free" );
    std::println(
        "31: 90 % thrust: {:.3f} days, {:.4f} m/s to the drifting plane; {:.3f} days, {:.4f} m/s to a free "
        "node",
        late.outcome.duration / 86400.0, late.outcome.delta_v * 1e3, late_free.outcome.duration / 86400.0,
        late_free.outcome.delta_v * 1e3 );
    CHECK( late.outcome.delta_v > late_free.outcome.delta_v );
}

TEST_CASE(
    "The least propellant for a given duration (spec 0028 test 32)", "[problem][transfer][coasting][regression]" )
{
    auto s = circle_to_circle( 500.0, 53.0 * deg, 1000.0, 53.1 * deg, earth_j2 );
    s.model.samples = 128;
    s.model.fraction = 0.8;
    const auto fastest = collocated( s, 36, "32: 0.1 deg, the fastest at 80 %" );
    pr::TransferSetup timed = s;
    timed.duration = fastest.outcome.duration;
    timed.fraction = pr::FractionForm::One;
    timed.fraction_min = 0.5;
    timed.fraction_max = 0.95;
    const auto one = collocated( timed, 36, "32: the same duration, one fraction free" );
    REQUIRE( one.fractions.size() == 1 );
    std::println(
        "32: at the fastest's duration one fraction {:.8f}, propellant {:+.2e} kg against the fastest's",
        one.fractions[0], one.outcome.propellant - fastest.outcome.propellant );
    CHECK( std::fabs( one.fractions[0] - 0.8 ) < 1e-6 );
    CHECK( std::fabs( one.outcome.propellant - fastest.outcome.propellant ) < 1e-8 * fastest.outcome.propellant );
    timed.fraction = pr::FractionForm::PerNode;
    const auto nodes = collocated( timed, 36, "32: the same duration, a fraction per node" );
    CHECK( nodes.outcome.propellant <= fastest.outcome.propellant * ( 1.0 + 1e-9 ) );
    // 10 % longer: less thrust, as little propellant as the time allows.
    timed.duration = 1.1 * fastest.outcome.duration;
    timed.fraction = pr::FractionForm::One;
    const auto longer = collocated( timed, 36, "32: 1.1 times, one fraction" );
    timed.fraction = pr::FractionForm::PerNode;
    const auto longer_nodes = collocated( timed, 36, "32: 1.1 times, a fraction per node" );
    std::string profile;
    for ( const double f : longer_nodes.fractions )
    {
        profile += std::format( " {:.3f}", f );
    }
    std::println(
        "32: 1.1 times: one fraction {:.5f} (0.8 / 1.1 = {:.5f}), {:.4f} kg; per node{}, {:.4f} kg; the "
        "fastest {:.4f} kg",
        longer.fractions[0], 0.8 / 1.1, longer.outcome.propellant, profile, longer_nodes.outcome.propellant,
        fastest.outcome.propellant );
    CHECK( std::fabs( longer.fractions[0] - 0.8 / 1.1 ) < 0.01 );
    // Within the solves' optimality (1e-6): since revision 26 the fraction per node ends 1.7e-7 above.
    CHECK( longer_nodes.outcome.propellant <= longer.outcome.propellant * ( 1.0 + 1e-6 ) );
}

TEST_CASE(
    "The partials with the fraction free and a drifting target (spec 0028 test 33)", "[problem][transfer][coasting]" )
{
    auto s = circle_to_circle( 500.0, 53.0 * deg, 1000.0, 53.5 * deg, earth_j2, 3 );
    s.model.samples = 64;
    s.target.raan = 30.0 * deg;
    const auto rates = pr::j2_rates( s.model, s.target.a, 0.0, s.target.i );
    s.target.node_rate = rates.node;
    struct Mode
    {
        const char* name;
        double fraction;
        pr::FractionForm form;
        bool timed;
    };
    for ( const Mode mode :
          { Mode{ .name = "the fastest at 80 %, drifting",
                  .fraction = 0.8,
                  .form = pr::FractionForm::Given,
                  .timed = false },
            Mode{ .name = "one fraction, timed", .fraction = 1.0, .form = pr::FractionForm::One, .timed = true },
            Mode{ .name = "a fraction per node, timed",
                  .fraction = 1.0,
                  .form = pr::FractionForm::PerNode,
                  .timed = true } } )
    {
        pr::TransferSetup t = s;
        t.model.fraction = mode.fraction;
        t.fraction = mode.form;
        t.duration = mode.timed ? 30.0 * 86400.0 : 0.0;
        const auto start = pr::collocation_start( pr::CollocationSetup{ .transfer = t, .intervals = 4 } );
        INFO( ( start ? std::string{} : start.error().message ) );
        REQUIRE( start );
        const pr::SparseProblem p = pr::collocation_problem( start->data );
        std::mt19937_64 rng{ 33 };
        std::uniform_real_distribution< double > u{ -1.0, 1.0 };
        Eigen::VectorXd z = start->z;
        for ( Eigen::Index k = 0; k < z.size() - 1; ++k )
        {
            z[k] += 1e-3 * u( rng );
        }
        for ( std::size_t j = 0; j < t.nodes; ++j )
        {
            for ( int c = 0; c < 4; ++c )
            {
                z[start->data->w( j ) + c] = 0.3 * u( rng );
            }
        }
        const auto [jacobian, hessian] = problem_partials( p, z, 33 );
        std::println(
            "33: {}: {} unknowns: the Jacobian within {:.1e}, the Hessian {:.1e}", mode.name, z.size(), jacobian,
            hessian );
        CHECK( jacobian < 1e-6 );
        CHECK( hessian < 1e-6 );
    }
}

TEST_CASE( "The states along a law, and the warm start (spec 0028 tests 36, 37)", "[problem][transfer][coasting]" )
{
    auto s = circle_to_circle( 500.0, 53.0 * deg, 1000.0, 53.1 * deg, earth_j2 );
    s.model.samples = 128;
    s.model.fraction = 0.8;
    const auto r = collocated( s, 36, "36: 0.1 deg at 80 %" );
    const double t = r.outcome.duration;
    // Test 36: the law's end by law_states is law_end's; a week from the state at day 7 is the same as from the start.
    const auto end = pr::law_end( s, r.nodes, t );
    REQUIRE( end );
    const double week = 7.0 * 86400.0;
    const auto along = pr::law_states( s, r.nodes, t, 0.0, { week, 2.0 * week, t } );
    REQUIRE( along );
    CHECK( ( ( *along )[2] - *end ).cwiseAbs().maxCoeff() < 1e-9 * end->cwiseAbs().maxCoeff() );
    pr::TransferSetup from_week = s;
    from_week.x0 = ( *along )[0];
    const auto continued = pr::law_states( from_week, r.nodes, t, week, { 2.0 * week } );
    REQUIRE( continued );
    const double jump = ( ( *continued )[0] - ( *along )[1] ).cwiseAbs().maxCoeff();
    std::println(
        "36: a week continued from day 7 against from the start: {:.1e} of p's {:.0f} km", jump, ( *along )[1][0] );
    CHECK( jump < 1e-8 );
    // Test 37: warm-started from its own law, the collocation is at its optimum at once.
    const auto warm = pr::collocated_transfer(
        pr::CollocationSetup{ .transfer = s, .intervals = 36, .guess_nodes = r.nodes, .guess_duration = t } );
    REQUIRE( warm );
    std::println(
        "37: warm-started from its own law: {} iterations, {:+.2e} days", warm->sqp.iterations,
        ( warm->outcome.duration - t ) / 86400.0 );
    CHECK( warm->sqp.converged );
    CHECK( warm->sqp.iterations <= 3 );
    CHECK( std::fabs( warm->outcome.duration - t ) < 1e-6 * t );
}

namespace
{

// Test 38: the optimum re-solved with parameter q moved by h, warm-started from it, to the tight tolerances.
pr::CollocationResult moved_optimum( const pr::CollocationSetup& base, const pr::CollocationResult& r, int q, double h )
{
    pr::CollocationSetup s = base;
    if ( q < 6 )
    {
        s.transfer.x0[q] += h;
    }
    else
    {
        s.transfer.model.thrust *= std::exp( h );
    }
    s.guess_nodes = r.nodes;
    s.guess_duration = r.outcome.duration;
    s.guess_fractions = r.fractions;
    auto out = pr::collocated_transfer( s, { .optimality = 1e-9 } );
    REQUIRE( out );
    // Met, and converged or stopped where no step lowers the penalty: the fixed arrival's objective is flat in the law
    // (10 % more time saves 0.4 g, test 32), so a re-solve may end short of the stationarity asked for while its
    // fraction and final mass are settled.
    INFO(
        std::format(
            "q{} h {:.0e}: {} iterations, stationarity {:.1e}", q, h, out->sqp.iterations, out->sqp.stationarity ) );
    REQUIRE( out->sqp.met );
    return std::move( *out );
}

// The setup solved to the tight tolerances, warm-started from the fastest's law.
std::pair< pr::CollocationSetup, pr::CollocationResult > tight( pr::TransferSetup s, const pr::CollocationResult& from )
{
    s.target.tolerance_a *= 1e-3;
    s.target.tolerance_e *= 1e-3;
    s.target.tolerance_i *= 1e-3;
    const pr::CollocationSetup base{ .transfer = s,
                                     .intervals = 36,
                                     .guess_nodes = from.nodes,
                                     .guess_duration = from.outcome.duration,
                                     .guess_fractions = s.fraction == pr::FractionForm::Given
                                                            ? std::vector< double >{}
                                                            : std::vector< double >{ s.model.fraction } };
    auto r = pr::collocated_transfer( base, { .optimality = 1e-9 } );
    REQUIRE( r );
    INFO(
        std::format(
            "{} iterations, stationarity {:.1e}, met {}", r->sqp.iterations, r->sqp.stationarity, r->sqp.met ) );
    REQUIRE( r->sqp.converged );
    return { base, std::move( *r ) };
}

} // namespace

TEST_CASE( "The optimum's sensitivity (spec 0028 test 38)", "[problem][transfer][sensitivity][regression]" )
{
    auto s = circle_to_circle( 500.0, 53.0 * deg, 1000.0, 53.1 * deg, earth_j2 );
    s.model.samples = 128;
    s.model.fraction = 0.8;
    const auto fastest = collocated( s, 36, "38: 0.1 deg at 80 %" );
    SECTION( "The arrival fixed: against re-solves" )
    {
        pr::TransferSetup timed = s;
        timed.duration = fastest.outcome.duration;
        timed.fraction = pr::FractionForm::One;
        timed.fraction_min = 0.5;
        const auto [base, r] = tight( timed, fastest );
        const auto clock = std::chrono::steady_clock::now();
        const auto sens = pr::collocation_sensitivity( base, r );
        const double seconds = std::chrono::duration< double >( std::chrono::steady_clock::now() - clock ).count();
        REQUIRE( sens );
        std::println(
            "38: the fixed arrival's sensitivity in {:.2f} s, the KKT system's residual {:.1e}", seconds,
            sens->residual );
        CHECK( sens->residual < 1e-8 );
        CHECK( sens->duration.cwiseAbs().maxCoeff() == 0.0 );
        const std::array< std::pair< int, double >, 4 > moves{ { { 0, 0.05 }, { 3, 1e-5 }, { 5, 0.01 }, { 6, 1e-4 } } };
        for ( const auto& [q, h] : moves )
        {
            const auto up = moved_optimum( base, r, q, h );
            const auto down = moved_optimum( base, r, q, -h );
            const double fraction = ( up.fractions[0] - down.fractions[0] ) / ( 2.0 * h );
            const double final_mass = ( up.outcome.end[5] - down.outcome.end[5] ) / ( 2.0 * h );
            std::println(
                "38: q{}: d fraction {:+.7e} (re-solves {:+.7e}), d mass {:+.7e} kg (re-solves {:+.7e})", q,
                sens->fractions[0][q], fraction, sens->states.back()( 5, q ), final_mass );
            CHECK( std::fabs( sens->fractions[0][q] - fraction ) < 1e-5 * std::fabs( fraction ) + 1e-9 );
            CHECK( std::fabs( sens->states.back()( 5, q ) - final_mass ) < 1e-5 * std::fabs( final_mass ) + 1e-9 );
        }
    }
    SECTION( "The slot: the thrust's partial is the limit of the re-solves'" )
    {
        pr::TransferSetup slot = s;
        const auto rates = pr::j2_rates( s.model, s.target.a, 0.0, s.target.i );
        slot.target.node_rate = rates.node;
        slot.target.raan = node_of( fastest.outcome.end ) - rates.node * fastest.outcome.duration;
        const auto [base, r] = tight( slot, fastest );
        const auto sens = pr::collocation_sensitivity( base, r );
        REQUIRE( sens );
        CHECK( sens->residual < 1e-8 );
        double previous = std::numeric_limits< double >::infinity();
        for ( const double h : { 1e-3, 1e-4, 1e-5 } )
        {
            const auto up = moved_optimum( base, r, 6, h );
            const auto down = moved_optimum( base, r, 6, -h );
            const double central = ( up.outcome.duration - down.outcome.duration ) / ( 2.0 * h );
            const double off = std::fabs( central / sens->duration[6] - 1.0 );
            std::println(
                "38: the slot's d T / d ln F {:+.7e} s, re-solves at {:.0e}: {:+.7e} ({:.1e} off)", sens->duration[6],
                h, central, off );
            CHECK( off < previous );
            previous = off;
        }
        CHECK( previous < 1e-5 );
    }
}

TEST_CASE( "The warm solve (spec 0028 test 39)", "[problem][transfer][sensitivity]" )
{
    auto s = circle_to_circle( 500.0, 53.0 * deg, 1000.0, 53.1 * deg, earth_j2 );
    s.model.samples = 128;
    s.model.fraction = 0.8;
    const auto r = collocated( s, 18, "39: 0.1 deg at 80 %" );
    pr::TransferSetup off = s;
    off.model.thrust *= 0.99;
    const pr::CollocationSetup replan{
        .transfer = off, .intervals = 18, .guess_nodes = r.nodes, .guess_duration = r.outcome.duration
    };
    std::array< double, 2 > duration{};
    std::array< int, 2 > hessians{};
    for ( const bool warm : { false, true } )
    {
        const auto start = pr::collocation_start( replan );
        REQUIRE( start );
        pr::SparseProblem p = pr::collocation_problem( start->data );
        int& count = hessians[warm ? 1 : 0];
        p.hessian = [h = p.hessian, &count]( const Eigen::VectorXd& z, double sigma, const Eigen::VectorXd& y )
        {
            ++count;
            return h( z, sigma, y );
        };
        const auto sqp = pr::minimise_sparse( p, start->z, { .warm = warm } );
        REQUIRE( sqp );
        CHECK( sqp->converged );
        duration[warm ? 1 : 0] = sqp->z[sqp->z.size() - 1];
        std::println(
            "39: the thrust 1 % low from the law of the reference, {}: {} iterations, {} Hessians, {:.9f} days",
            warm ? "warm" : "not warm", sqp->iterations, count, duration[warm ? 1 : 0] / 86400.0 );
    }
    CHECK( std::fabs( duration[1] - duration[0] ) < 1e-8 * duration[0] );
    CHECK( hessians[1] == 1 );
    CHECK( hessians[0] > 1 );
}

namespace
{

// Test 40: a phase from Edelbaum's first guess of s (transfer_guess), as collocation_start takes it.
pr::PhaseSetup guessed_phase( const pr::TransferSetup& s, std::size_t intervals )
{
    const Eigen::VectorXd guess = pr::transfer_guess( s );
    pr::PhaseSetup out{
        .model = s.model, .nodes = s.nodes, .intervals = intervals, .guess_duration = guess[guess.size() - 1]
    };
    for ( std::size_t j = 0; j < s.nodes; ++j )
    {
        const auto at = static_cast< Eigen::Index >( 4 * j );
        dyn::Costates< double > c;
        c << s.gauge, guess[at], guess[at + 1], guess[at + 2], guess[at + 3];
        out.guess_nodes.push_back( c );
    }
    return out;
}

// A phased transfer, solved, timed and printed.
pr::PhasedResult phased( const pr::PhasedSetup& s, const std::string& label, const pr::SqpOptions& options = {} )
{
    const auto clock = std::chrono::steady_clock::now();
    auto r = pr::collocated_phases( s, options );
    const double seconds = std::chrono::duration< double >( std::chrono::steady_clock::now() - clock ).count();
    INFO( ( r ? std::string{} : r.error().message ) );
    REQUIRE( r );
    double top = 0.0;
    std::string phases;
    for ( const auto& p : r->phases )
    {
        for ( const auto& x : p.states )
        {
            top = std::max( top, semi_major_axis( x ) );
        }
        phases += std::format( " {:.3f}", p.outcome.duration / 86400.0 );
    }
    std::println(
        "{}: {:.3f} days ({} days), {:.4f} kg, the top {:.1f} km above the target; {} iterations, {:.2f} s", label,
        r->outcome.duration / 86400.0, phases, r->outcome.propellant, top - s.target.a, r->sqp.iterations, seconds );
    return std::move( *r );
}

} // namespace

TEST_CASE( "A transfer of phases (spec 0028 test 40)", "[problem][transfer][phases][regression]" )
{
    // One phase is the lone transfer: the same unknowns, the same first guess, the same optimum to the bit.
    {
        auto s = circle_to_circle( 500.0, 53.0 * deg, 1000.0, 53.1 * deg, earth_j2 );
        s.model.samples = 128;
        s.model.fraction = 0.8;
        const auto lone = pr::collocated_transfer( pr::CollocationSetup{ .transfer = s, .intervals = 18 } );
        REQUIRE( lone );
        const pr::PhasedSetup one{
            .x0 = s.x0, .target = s.target, .phases = { guessed_phase( s, 18 ) }, .integration = s.integration
        };
        const auto r = phased( one, "40: one phase, 0.1 deg at 80 %" );
        REQUIRE( r.sqp.z.size() == lone->sqp.z.size() );
        const double apart = ( r.sqp.z - lone->sqp.z ).cwiseAbs().maxCoeff();
        std::println(
            "40: one phase against the lone transfer: {} unknowns, {} and {} iterations, apart by {:.1e}",
            r.sqp.z.size(), r.sqp.iterations, lone->sqp.iterations, apart );
        CHECK( apart == 0.0 );
        CHECK( r.sqp.iterations == lone->sqp.iterations );
    }
    // The partials (test 33's measure): a thrust phase with one fraction free, a coast, a thrust phase down, the total
    // given and the target drifting; and two thrust phases, the least time.
    auto s = circle_to_circle( 500.0, 53.0 * deg, 1000.0, 53.5 * deg, earth_j2, 3 );
    s.model.samples = 64;
    s.model.fraction = 0.8;
    s.target.raan = 30.0 * deg;
    s.target.node_rate = pr::j2_rates( s.model, s.target.a, 0.0, s.target.i ).node;
    const dyn::Costates< double > up{ 1.0, 0.0, 0.0, 0.1, 0.1 };
    const dyn::Costates< double > down{ -1.0, 0.0, 0.0, 0.05, 0.05 };
    pr::PhaseSetup rising{
        .model = s.model, .nodes = 3, .intervals = 4, .guess_nodes = { up, up, up }, .guess_duration = 20.0 * 86400.0
    };
    pr::PhaseSetup coast{ .model = s.model, .nodes = 0, .intervals = 3, .guess_duration = 3.0 * 86400.0 };
    pr::PhaseSetup falling{ .model = s.model,
                            .nodes = 3,
                            .intervals = 4,
                            .guess_nodes = { down, down, down },
                            .guess_duration = 5.0 * 86400.0 };
    pr::PhaseSetup free = rising;
    free.fraction = pr::FractionForm::One;
    free.fraction_min = 0.5;
    struct Mode
    {
        const char* name{ nullptr };
        pr::PhasedSetup setup{};
    };
    for ( const Mode& mode : { Mode{ .name = "up with one fraction free, a coast, down; the total given",
                                     .setup = { .x0 = s.x0,
                                                .target = s.target,
                                                .phases = { free, coast, falling },
                                                .duration = 30.0 * 86400.0 } },
                               Mode{ .name = "up, down; the least time",
                                     .setup = { .x0 = s.x0, .target = s.target, .phases = { rising, falling } } } } )
    {
        const auto data = pr::detail::phases_impl::phased_of( mode.setup );
        REQUIRE( data );
        const auto start = pr::detail::phases_impl::start( **data );
        REQUIRE( start );
        const pr::SparseProblem p = pr::phased_problem( *data );
        std::mt19937_64 rng{ 40 };
        std::uniform_real_distribution< double > u{ -1.0, 1.0 };
        Eigen::VectorXd z = *start;
        const auto durations = ( *data )->durations();
        for ( Eigen::Index k = 0; k < z.size(); ++k )
        {
            if ( std::ranges::find( durations, k ) == durations.end() )
            {
                z[k] += 1e-3 * u( rng );
            }
        }
        for ( const auto& d : ( *data )->phases )
        {
            for ( std::size_t j = 0; j < d.nodes(); ++j )
            {
                for ( int c = 0; c < 4; ++c )
                {
                    z[d.w( j ) + c] = 0.3 * u( rng );
                }
            }
        }
        const auto [jacobian, hessian] = problem_partials( p, z, 40 );
        std::println(
            "40: {}: {} unknowns: the Jacobian within {:.1e}, the Hessian {:.1e}", mode.name, z.size(), jacobian,
            hessian );
        CHECK( jacobian < 1e-6 );
        CHECK( hessian < 1e-6 );
    }
}

TEST_CASE( "A missed plane recovered from above (spec 0028 test 41)", "[problem][transfer][phases][regression]" )
{
    // From 680 km (sample 36 of the analysis's slot with outages, 2026-11-21, at its replan of day 18.7) to 1000 km and
    // 53.1 deg at 80 %. The direct transfer with the node free gives where an in-plane raise arrives.
    auto s = circle_to_circle( 680.0, 53.0 * deg, 1000.0, 53.1 * deg, earth_j2 );
    s.model.samples = 128;
    s.model.fraction = 0.8;
    const auto rates = pr::j2_rates( s.model, s.target.a, 0.0, s.target.i );
    const auto free = collocated( s, 27, "41: from 680 km, the node free", 4 );
    const double arrival = node_of( free.outcome.end ) - rates.node * free.outcome.duration; // at the start
    s.target.node_rate = rates.node;
    // (49)'s arithmetic against it: the plane given where the free transfer arrives, then 2.5 deg ahead of it.
    for ( const double ahead : { 0.0, 2.5 } )
    {
        pr::TransferSetup t = s;
        t.target.raan = arrival + ahead * deg;
        const auto miss = pr::node_miss( t );
        REQUIRE( miss );
        std::println(
            "41: the plane {:.1f} deg ahead of the in-plane arrival: the arithmetic's miss {:+.4f} deg", ahead,
            *miss / deg );
        CHECK( std::fabs( *miss + ahead * deg ) < 0.05 * deg );
        if ( ahead == 0.0 )
        {
            continue;
        }
        const auto o = pr::overshoot( t );
        REQUIRE( o );
        CHECK( o->miss == *miss );
        // The direct transfer to the drifting plane from its own first guess: the node bought out of the plane.
        const auto direct =
            pr::collocated_transfer( pr::CollocationSetup{ .transfer = t, .intervals = 27, .threads = 4 } );
        REQUIRE( direct );
        std::println(
            "41: the direct transfer: converged {}, met {}, {:.3f} days, {:.4f} kg, {} iterations",
            direct->sqp.converged, direct->sqp.met, direct->outcome.duration / 86400.0, direct->outcome.propellant,
            direct->sqp.iterations );
        // The overshoot at the least time: one law up and down, faster than the direct.
        pr::PhasedSetup fastest = o->setup;
        fastest.threads = 4;
        const auto r = phased( fastest, "41: the overshoot, the least time" );
        CHECK( r.sqp.converged );
        CHECK( r.sqp.met );
        CHECK( r.phases.size() == 1 );
        // Since revision 26 the direct transfer, its one law free to go up and down, finds the overshoot itself (43.189
        // days, as the overshoot's 43.190); before, it stopped unmet (the inertia correction held its steps short).
        if ( direct->sqp.met )
        {
            CHECK( r.outcome.duration < direct->outcome.duration * ( 1.0 + 1e-4 ) );
        }
        double top = 0.0;
        for ( const auto& x : r.phases.front().states )
        {
            top = std::max( top, semi_major_axis( x ) );
        }
        CHECK( std::fabs( ( top - t.target.a ) / ( o->top - t.target.a ) - 1.0 ) < 0.4 );
        // The law flown by the integrator reaches the collocation's end.
        const auto flown = pr::law_end( t, r.phases.front().nodes, r.outcome.duration );
        REQUIRE( flown );
        const double off = std::fabs( semi_major_axis( *flown ) - semi_major_axis( r.outcome.end ) );
        std::println( "41: the overshoot's law flown: a within {:.1f} m of the collocation's", off * 1e3 );
        CHECK( off < 0.5 );
        // A week and two later: a coast at the top, less propellant the longer it may take.
        double before = r.outcome.propellant;
        for ( const double later : { 7.0, 14.0 } )
        {
            const auto held = pr::overshoot( t, 6, 86400.0, r.outcome.duration + later * 86400.0 );
            REQUIRE( held );
            pr::PhasedSetup h = held->setup;
            h.threads = 4;
            const auto q = phased(
                h,
                std::format( "41: {:.0f} days later, a coast of {:.2f} days guessed", later, held->hold / 86400.0 ) );
            CHECK( q.sqp.converged );
            CHECK( q.sqp.met );
            REQUIRE( q.phases.size() == 3 );
            CHECK( q.phases[1].outcome.duration > 86400.0 );
            CHECK( q.outcome.propellant < before );
            before = q.outcome.propellant;
        }
    }
}

namespace
{

// Tests 42 to 44: case 1's 0.1 deg at 80 %, the target's plane given where its transfer arrives, drifting.
pr::TransferSetup drifting_case( std::size_t nodes, int samples )
{
    auto s = circle_to_circle( 500.0, 53.0 * deg, 1000.0, 53.1 * deg, earth_j2, nodes );
    s.model.samples = samples;
    s.model.fraction = 0.8;
    s.target.raan = 11.5538 * deg;
    s.target.node_rate = pr::j2_rates( s.model, s.target.a, 0.0, s.target.i ).node;
    return s;
}

} // namespace

TEST_CASE( "Multiple shooting (spec 0028 test 42)", "[problem][transfer][shooting][regression]" )
{
    // The partials on a fixed step sequence (tolerances of 1, every step h_max): the frozen steps' derivatives are then
    // the map's own (with adaptive steps the sequence moves with the inputs, and differences see that).
    auto fixed = drifting_case( 4, 64 );
    fixed.integration = { .rtol = 1.0, .atol = 1.0, .h_max = 1.0 / 96.0, .h_initial = 1.0 / 96.0 };
    auto start = pr::shooting_start( pr::ShootingSetup{ .transfer = fixed, .segments = 2, .threads = 6 } );
    REQUIRE( start );
    const pr::SparseProblem p = pr::shooting_problem( start->data );
    std::mt19937_64 rng{ 42 };
    std::uniform_real_distribution< double > u{ -1.0, 1.0 };
    Eigen::VectorXd z = start->z;
    for ( Eigen::Index k = 0; k < z.size() - 1; ++k )
    {
        z[k] += 1e-3 * u( rng );
    }
    for ( std::size_t j = 0; j < 4; ++j )
    {
        for ( int c = 0; c < 4; ++c )
        {
            z[pr::detail::shooting_impl::Data::w( j ) + c] = 0.3 * u( rng );
        }
    }
    const auto [jacobian, hessian] = problem_partials( p, z, 42 );
    std::println(
        "42: fixed steps, {} unknowns: the Jacobian within {:.1e}, the Hessian {:.1e}", z.size(), jacobian, hessian );
    CHECK( jacobian < 1e-8 );
    CHECK( hessian < 1e-6 );
    // The same optimum as the collocation's, to its transcription's error.
    const auto s = drifting_case( 10, 128 );
    const auto c = collocated( s, 36, "42: the collocation", 8 );
    const auto clock = std::chrono::steady_clock::now();
    const auto m = pr::shot_transfer( pr::ShootingSetup{ .transfer = s, .segments = 1, .threads = 9 } );
    REQUIRE( m );
    std::println(
        "42: multiple shooting, 9 segments: {:.9f} days ({:+.1e} of the collocation's), {} iterations, {:.1f} s",
        m->outcome.duration / 86400.0, m->outcome.duration / c.outcome.duration - 1.0, m->sqp.iterations,
        std::chrono::duration< double >( std::chrono::steady_clock::now() - clock ).count() );
    CHECK( m->sqp.converged );
    CHECK( m->sqp.met );
    CHECK( std::fabs( m->outcome.duration / c.outcome.duration - 1.0 ) < 1e-6 );
}

TEST_CASE(
    "The SQP's report and the warm solve's Hessian (spec 0028 test 43)", "[problem][transfer][report][regression]" )
{
    const auto s = drifting_case( 10, 128 );
    std::vector< pr::SqpIteration > heard;
    const pr::SqpOptions options{ .optimality = 1e-6,
                                  .progress = [&heard]( const pr::SqpIteration& it ) { heard.push_back( it ); } };
    const auto cold =
        pr::collocated_transfer( pr::CollocationSetup{ .transfer = s, .intervals = 36, .threads = 8 }, options );
    REQUIRE( cold );
    std::println( "43: the cold solve's report\n{}", pr::sqp_heading() );
    for ( const auto& it : cold->sqp.history )
    {
        std::println( "{}", pr::sqp_line( it ) );
    }
    // A row an iteration and one for the point it ends at; the callback heard every one; the last row the optimum's.
    REQUIRE( cold->sqp.converged );
    REQUIRE( cold->sqp.history.size() == static_cast< std::size_t >( cold->sqp.iterations ) + 1 );
    CHECK( heard.size() == cold->sqp.history.size() );
    const auto& last = cold->sqp.history.back();
    CHECK( last.alpha == 0.0 );
    CHECK( last.infeasibility <= 1.0 );
    CHECK( last.stationarity <= 1e-6 );
    CHECK( last.objective == cold->outcome.duration );
    for ( std::size_t k = 1; k < cold->sqp.history.size(); ++k )
    {
        CHECK( cold->sqp.history[k].iteration == static_cast< int >( k ) );
        CHECK( cold->sqp.history[k].evaluations >= cold->sqp.history[k - 1].evaluations );
    }
    // The warm solve (45) keeps its Hessian over a full step only while the stationarity falls twofold an iteration:
    // the thrust 1 % low from the law of the full thrust stalled with a Hessian kept stale (36 iterations, not
    // converged) and converges now.
    pr::TransferSetup low = s;
    low.model.thrust *= 0.99;
    const auto warm = pr::collocated_transfer(
        pr::CollocationSetup{ .transfer = low,
                              .intervals = 36,
                              .threads = 8,
                              .guess_nodes = cold->nodes,
                              .guess_duration = cold->outcome.duration },
        pr::SqpOptions{ .optimality = 1e-6, .warm = true } );
    const auto again =
        pr::collocated_transfer( pr::CollocationSetup{ .transfer = low, .intervals = 36, .threads = 8 }, {} );
    REQUIRE( warm );
    REQUIRE( again );
    std::println(
        "43: the thrust 1 % low, warm: converged {} in {} iterations ({} Hessians), {:.9f} days; cold {:.9f} days",
        warm->sqp.converged, warm->sqp.iterations,
        std::ranges::count_if( warm->sqp.history, []( const pr::SqpIteration& it ) { return it.hessian; } ),
        warm->outcome.duration / 86400.0, again->outcome.duration / 86400.0 );
    CHECK( warm->sqp.converged );
    CHECK( warm->sqp.iterations <= 20 );
    CHECK( std::fabs( warm->outcome.duration / again->outcome.duration - 1.0 ) < 1e-8 );
}

TEST_CASE( "What holds an optimisation back (spec 0028 test 44)", "[problem][transfer][report][regression]" )
{
    const auto s = drifting_case( 10, 128 );
    const auto start = pr::collocation_start( pr::CollocationSetup{ .transfer = s, .intervals = 27, .threads = 8 } );
    REQUIRE( start );
    const pr::SparseProblem p = pr::collocation_problem( start->data );
    const auto r = pr::minimise_sparse( p, start->z, { .optimality = 1e-9 } );
    REQUIRE( r );
    REQUIRE( r->converged );
    const auto d = pr::diagnose( p, *r );
    REQUIRE( d );
    std::print( "44: the optimum's diagnosis\n{}", pr::describe( *d ) );
    CHECK( d->violated.empty() );
    CHECK( d->rank == d->constraints );
    CHECK( d->dependent.empty() );
    CHECK( d->unused.empty() );
    CHECK( !d->least_squares );
    // The targets are priced highest, and a target's multiplier is the duration's change per unit of it: the target's
    // a 100 m higher, re-solved, against -lambda_a x 0.1 km.
    const auto priced = []( const pr::SqpDiagnosis& x, const std::string& name )
    { return std::ranges::find( x.priced, name, &pr::SqpConstraintReport::name ); };
    REQUIRE( priced( *d, "a" ) != d->priced.end() );
    REQUIRE( priced( *d, "h" ) != d->priced.end() );
    const double per_km = priced( *d, "a" )->multiplier;
    pr::TransferSetup higher = s;
    higher.target.a += 0.1;
    const auto moved = pr::collocated_transfer(
        pr::CollocationSetup{ .transfer = higher, .intervals = 27, .threads = 8 }, { .optimality = 1e-9 } );
    REQUIRE( moved );
    const double change = moved->outcome.duration - r->z[r->z.size() - 1];
    std::println( "44: the target's a 100 m higher: {:.3f} s longer; its price says {:.3f} s", change, 0.1 * per_km );
    CHECK( std::fabs( change / ( 0.1 * per_km ) - 1.0 ) < 1e-2 );
    // A solve that stops: the transfer from 680 km to a plane passed by 2.5 deg (test 41) held at the free node's
    // duration, the fraction free: the plane out of reach in that time, the dynamics and the plane violated. (Without
    // the duration held, the direct transfer to it was this test's stuck solve until revision 26's inertia correction
    // found it: 43.2 days, 301.6 m/s.)
    auto from = circle_to_circle( 680.0, 53.0 * deg, 1000.0, 53.1 * deg, earth_j2 );
    from.model.samples = 128;
    from.model.fraction = 0.8;
    const auto free = collocated( from, 27, "44: from 680 km, the node free", 8 );
    const double rate = pr::j2_rates( from.model, from.target.a, 0.0, from.target.i ).node;
    from.target.raan = node_of( free.outcome.end ) - rate * free.outcome.duration + 2.5 * deg;
    from.target.node_rate = rate;
    from.duration = free.outcome.duration;
    from.fraction = pr::FractionForm::One;
    const auto stuck = pr::collocation_start( pr::CollocationSetup{ .transfer = from, .intervals = 27, .threads = 8 } );
    REQUIRE( stuck );
    const pr::SparseProblem q = pr::collocation_problem( stuck->data );
    const auto stopped = pr::minimise_sparse( q, stuck->z, {} );
    REQUIRE( stopped );
    const auto why = pr::diagnose( q, *stopped );
    REQUIRE( why );
    std::print( "44: the stopped solve's diagnosis\n{}", pr::describe( *why ) );
    CHECK( !stopped->met );
    CHECK( !why->violated.empty() );
    // LUNOPT 0.3.0 (ADR-0030): its feasibility restoration lowers the violation within the duration held, the plane met
    // and the dynamics broken at the start, and the solve stops there. (Before it, the solve stalled with the plane
    // missed: "h" violated by more than its tolerance.)
    std::println(
        "44: the stopped solve: {} after {} iterations, {} restorations", pr::stop_name( stopped->stop ),
        stopped->iterations, stopped->counters.restorations );
    CHECK( stopped->stop != pr::SqpStop::Converged );
    CHECK( stopped->counters.restorations >= 1 );
    const auto family = [&]( const std::string& name )
    { return std::ranges::find( why->constraint_families, name, &pr::SqpConstraintFamily::family ); };
    REQUIRE( family( "simpson" ) != why->constraint_families.end() );
    CHECK( std::fabs( family( "simpson" )->violation ) > 1.0 );
}

TEST_CASE(
    "A flat direction: the second-order corrections (spec 0028 test 45)", "[problem][transfer][report][regression]" )
{
    // A LEO raise with a turn of the plane: 450 km at 59.8 deg to 1220 km at 60 deg, e 0.0016, the node given 90 deg
    // away and drifting; 1042 kg, 46 mN, 1300 s, 80 %. The first node's law has a direction along which the
    // constraints' curvatures cancel in the Lagrangian: Newton's step there is long (0.36), one second-order correction
    // left its violation second order, the merit refused it, and the trust region cycled between two levels ten times
    // apart (a level skipped on the way up): 73 iterations, the steps a tenth of Newton's.
    pr::TransferSetup s{ .model = { .mu = 398600.4415,
                                    .j2 = 0.0010826359,
                                    .radius = 6378.137,
                                    .thrust = 4.6e-5,
                                    .exhaust = 1300.0 * 9.80665e-3,
                                    .samples = 256,
                                    .fraction = 0.8 },
                         .target = { .a = 7598.137, .e = 0.0016, .i = 60.0 * deg, .aop = 0.0, .raan = -90.0 * deg },
                         .nodes = 10 };
    s.target.node_rate = pr::j2_rates( s.model, s.target.a, s.target.e, s.target.i ).node;
    s.x0 << 6828.137, 0.0, 0.0, std::tan( 29.9 * deg ), 0.0, 1042.0;
    const auto r = pr::collocated_transfer(
        pr::CollocationSetup{ .transfer = s, .intervals = 27, .threads = 0 },
        pr::SqpOptions{ .max_iterations = 200, .optimality = 1e-6 } );
    REQUIRE( r );
    std::println(
        "45: the LEO raise at 27 intervals: {:.9f} days, {} iterations, converged {}, met {}",
        r->outcome.duration / 86400.0, r->sqp.iterations, r->sqp.converged, r->sqp.met );
    CHECK( r->sqp.converged );
    CHECK( r->sqp.met );
    CHECK( r->sqp.iterations <= 35 );
    // Newton's convergence at the end: the stationarity falls from 1e-3 to the optimality in at most four iterations.
    const auto& h = r->sqp.history;
    const auto late = std::ranges::find_if( h, []( const pr::SqpIteration& it ) { return it.stationarity < 1e-3; } );
    REQUIRE( late != h.end() );
    CHECK( std::distance( late, h.end() ) <= 5 );
}

TEST_CASE( "A start given by its elements, its node free (spec 0028 test 46)", "[problem][transfer][regression]" )
{
    // (56): the start's elements as constraints, point 0's state among the unknowns. The drifting case's target plane
    // was given where a start at 30 deg arrives, at 80 % (tests 42 to 44).
    const auto s = drifting_case( 10, 128 );
    const dyn::AveragedState< double >& x0 = s.x0;
    const pr::TransferTarget elements{ .a = x0[0],
                                       .e = 0.0,
                                       .i = 2.0 * std::atan( std::hypot( x0[3], x0[4] ) ),
                                       .raan = node_of( x0 ),
                                       .tolerance_a = 1e-6,
                                       .tolerance_e = 1e-9,
                                       .tolerance_i = 1e-9 };
    const auto fixed = pr::collocated_transfer( pr::CollocationSetup{ .transfer = s, .intervals = 36, .threads = 8 } );
    REQUIRE( fixed );
    // Every element given, the node too: the fixed start's optimum.
    pr::TransferSetup given = s;
    given.start = elements;
    const auto via =
        pr::collocated_transfer( pr::CollocationSetup{ .transfer = given, .intervals = 36, .threads = 8 } );
    REQUIRE( via );
    CHECK( via->sqp.converged );
    CHECK( std::fabs( via->outcome.duration / fixed->outcome.duration - 1.0 ) < 1e-9 );
    CHECK( ( via->states.front() - x0 ).cwiseAbs().maxCoeff() < 1e-6 );
    // The partials of the free node's problem at its first guess (test 33's measure).
    pr::TransferSetup free = s;
    free.start = elements;
    free.start->raan = std::numeric_limits< double >::quiet_NaN();
    const auto st = pr::collocation_start( pr::CollocationSetup{ .transfer = free, .intervals = 9, .threads = 8 } );
    REQUIRE( st );
    const auto [jacobian, hessian] = problem_partials( pr::collocation_problem( st->data ), st->z, 46 );
    std::println(
        "46: the free start node's problem: the Jacobian within {:.1e}, the Hessian {:.1e}", jacobian, hessian );
    CHECK( jacobian < 1e-6 );
    CHECK( hessian < 1e-6 );
    // The start's node found where the transfer meets the drifting plane: 30 deg, the fixed start's duration.
    const auto found =
        pr::collocated_transfer( pr::CollocationSetup{ .transfer = free, .intervals = 36, .threads = 8 } );
    REQUIRE( found );
    const double node = node_of( found->states.front() ) / deg;
    std::println(
        "46: the start's node free: {:.6f} deg, {:.9f} days (fixed at 30 deg: {:.9f}), {} iterations", node,
        found->outcome.duration / 86400.0, fixed->outcome.duration / 86400.0, found->sqp.iterations );
    CHECK( found->sqp.converged );
    CHECK( found->sqp.met );
    CHECK( std::fabs( node - 30.0 ) < 1e-3 );
    CHECK( found->outcome.duration <= fixed->outcome.duration * ( 1.0 + 1e-9 ) );
    CHECK( std::fabs( found->outcome.duration / fixed->outcome.duration - 1.0 ) < 1e-6 );
    // Both nodes free: every start node is as good, refused.
    pr::TransferSetup both = free;
    both.target.raan = std::numeric_limits< double >::quiet_NaN();
    CHECK( !pr::collocated_transfer( pr::CollocationSetup{ .transfer = both, .intervals = 36, .threads = 8 } ) );
}

TEST_CASE(
    "The boundaries in general: free and ranged elements (spec 0028 test 47)", "[problem][transfer][regression]" )
{
    // (58): a, e and i each given, free or within a range at either end; the node's and the perigee's directions where
    // their sizes are not given.
    constexpr double nan = std::numeric_limits< double >::quiet_NaN();
    const auto solve = []( const pr::TransferSetup& s, std::size_t intervals, const char* what )
    {
        const auto r =
            pr::collocated_transfer( pr::CollocationSetup{ .transfer = s, .intervals = intervals, .threads = 8 } );
        REQUIRE( r );
        const auto& x = r->outcome.end;
        const double e = std::hypot( x[1], x[2] );
        std::println(
            "47: {}: {:.6f} days, a {:.3f} km, e {:.6f}, i {:.5f} deg; {} iterations, converged {}, met {}", what,
            r->outcome.duration / 86400.0, x[0] / ( 1.0 - e * e ), e, 2.0 * std::atan( std::hypot( x[3], x[4] ) ) / deg,
            r->sqp.iterations, r->sqp.converged, r->sqp.met );
        CHECK( r->sqp.converged );
        CHECK( r->sqp.met );
        return *r;
    };
    const auto inclination = []( const pr::CollocationResult& r )
    { return 2.0 * std::atan( std::hypot( r.outcome.end[3], r.outcome.end[4] ) ); };
    // An inclination within a range that holds the start's: the raise alone.
    const auto alone = solve( circle_to_circle( 500.0, 53.0 * deg, 1000.0, 53.0 * deg, earth_j2 ), 36, "i given 53" );
    auto ranged = circle_to_circle( 500.0, 53.0 * deg, 1000.0, 53.0 * deg, earth_j2 );
    ranged.target.i = nan;
    ranged.target.i_min = 52.9 * deg;
    ranged.target.i_max = 53.2 * deg;
    const auto within = solve( ranged, 36, "i within 52.9 to 53.2" );
    CHECK( within.outcome.duration <= alone.outcome.duration * ( 1.0 + 1e-9 ) );
    CHECK( std::fabs( within.outcome.duration / alone.outcome.duration - 1.0 ) < 1e-6 );
    // A range out of the start's reach: the turn to its nearer edge, as that inclination given.
    ranged.target.i_min = 53.2 * deg;
    ranged.target.i_max = 53.4 * deg;
    const auto edge = solve( ranged, 36, "i within 53.2 to 53.4" );
    const auto given = solve( circle_to_circle( 500.0, 53.0 * deg, 1000.0, 53.2 * deg, earth_j2 ), 36, "i given 53.2" );
    CHECK( std::fabs( edge.outcome.duration / given.outcome.duration - 1.0 ) < 1e-6 );
    CHECK( std::fabs( inclination( edge ) - 53.2 * deg ) < 1e-6 );
    // The semi-major axis free: an ellipse of e 0.05 circularised no slower than with its a held. (A pure plane change
    // at a held is not a case: Edelbaum's first guess raises or lowers by construction.)
    auto round = circle_to_circle( 1000.0, 53.0 * deg, 1000.0, 53.0 * deg, earth_j2 );
    round.x0 = averaged( radius + 1000.0, 0.05, 53.0 * deg, 30.0 * deg, 90.0 * deg, mass );
    const auto held = solve( round, 36, "a held, e 0.05 to 0" );
    round.target.a = nan;
    const auto loose = solve( round, 36, "a free, e 0.05 to 0" );
    CHECK( loose.outcome.duration <= held.outcome.duration * ( 1.0 + 1e-9 ) );
    // An eccentricity of at most 0.05 at GEO from a GTO: faster than a circle, at the range's edge.
    const double rp = radius + 250.0;
    const double ra = radius + 35786.0;
    pr::TransferSetup gto{ .model = { .mu = mu,
                                      .j2 = earth_j2,
                                      .radius = radius,
                                      .thrust = 3e-4,
                                      .exhaust = 9.80665e-3 * 1600.0,
                                      .samples = 64 },
                           .target = { .a = 42164.137, .i = 0.0 },
                           .nodes = 10 };
    gto.x0 = averaged( 0.5 * ( rp + ra ), ( ra - rp ) / ( ra + rp ), 6.0 * deg, 0.0, 178.0 * deg, 1000.0 );
    const auto circle = solve( gto, 72, "GTO to GEO, e given 0" );
    gto.target.e = nan;
    gto.target.e_max = 0.05;
    const auto near = solve( gto, 72, "GTO to GEO, e at most 0.05" );
    CHECK( near.outcome.duration < circle.outcome.duration );
    CHECK( std::fabs( std::hypot( near.outcome.end[1], near.outcome.end[2] ) - 0.05 ) < 1e-6 );
    // The node given, the inclination free: the plane's direction alone, drifting.
    auto plane = drifting_case( 10, 64 );
    plane.target.i = nan;
    const auto direction = solve( plane, 36, "the node given, i free" );
    const double turned = node_of( direction.outcome.end ) - plane.target.node_rate * direction.outcome.duration;
    CHECK( std::fabs( std::remainder( turned - plane.target.raan, 2.0 * std::numbers::pi ) ) < 1e-6 );
    // The partials at the first guess (test 33's measure): a free, i within a range with the node given, e within a
    // range with the perigee given; then the node free and e free with the perigee given (its direction turned back by
    // the node), and a start whose e is free.
    auto rows = circle_to_circle( 500.0, 53.0 * deg, 1000.0, 53.5 * deg, earth_j2 );
    rows.target = pr::TransferTarget{ .a = nan,
                                      .e = nan,
                                      .i = nan,
                                      .aop = 90.0 * deg,
                                      .raan = 20.0 * deg,
                                      .a_min = nan,
                                      .a_max = nan,
                                      .e_min = 0.01,
                                      .e_max = 0.05,
                                      .i_min = 52.0 * deg,
                                      .i_max = 54.0 * deg };
    auto turned_rows = circle_to_circle( 500.0, 53.0 * deg, 1000.0, 53.5 * deg, earth_j2 );
    turned_rows.target.e = nan;
    turned_rows.target.aop = 90.0 * deg;
    turned_rows.x0 = averaged( radius + 600.0, 0.01, 53.0 * deg, 30.0 * deg, 40.0 * deg, mass );
    turned_rows.start = pr::TransferTarget{ .a = radius + 600.0, .e = nan, .i = 53.0 * deg, .raan = 30.0 * deg };
    for ( const auto& s : { rows, turned_rows } )
    {
        const auto st = pr::collocation_start( pr::CollocationSetup{ .transfer = s, .intervals = 9, .threads = 8 } );
        REQUIRE( st );
        const auto [jacobian, hessian] = problem_partials( pr::collocation_problem( st->data ), st->z, 47 );
        std::println( "47: the partials: the Jacobian within {:.1e}, the Hessian {:.1e}", jacobian, hessian );
        CHECK( jacobian < 1e-6 );
        CHECK( hessian < 1e-6 );
    }
    // A range is the collocation's: the dense SQP refuses it.
    CHECK( !pr::fastest_transfer( ranged ) );
}

TEST_CASE( "The hybrid transfer by iteration (spec 0028 test 48)", "[problem][transfer][hybrid][regression]" )
{
    // (60), (61): the eor-simple case (500 to 1000 km, 53 to 53.1 deg at 80 %) from the osculating state of its mean
    // start, the first week flown on point mass and J2: each solve corrects the averaged week's rates by the flight's
    // difference, until the averaged week ends where the flight does.
    const auto f = j2_model().dynamics();
    auto s = circle_to_circle( 500.0, 53.0 * deg, 1000.0, 53.1 * deg, earth_j2 );
    s.model.fraction = 0.8;
    s.model.samples = 128;
    const Tdb t0 = flight_start();
    const auto start = dyn::coasting_state( f, t0, lunorbit::Vec< double, 5 >{ s.x0.head< 5 >() }, 0.0, mu );
    REQUIRE( start );
    const auto clock = std::chrono::steady_clock::now();
    const auto h = pr::hybrid_transfer(
        f, pr::HybridSetup{ .transfer = s, .epoch = t0, .x0 = start->x, .intervals = 36, .threads = 8 } );
    INFO( ( h ? std::string{} : h.error().message ) );
    REQUIRE( h );
    const double seconds = std::chrono::duration< double >( std::chrono::steady_clock::now() - clock ).count();
    for ( const auto& step : h->steps )
    {
        std::println(
            "48: solve {}: {:.6f} days, {:.4f} kg; the week's end flown - averaged: a {:+.3f} m (p {:+.3f} m), "
            "f {:+.2e}, g {:+.2e}, h {:+.2e}, k {:+.2e}; agreement {:.1e}; {} iterations, converged {}, met {}",
            step.solve, step.duration / 86400.0, step.propellant, step.mismatch[0] * 1e3, step.mismatch[0] * 1e3,
            step.mismatch[1], step.mismatch[2], step.mismatch[3], step.mismatch[4], step.agreement, step.iterations,
            step.converged, step.met );
    }
    std::println(
        "48: agreed {} in {} solves, {:.1f} s; the rate correction p {:+.3e} km/day, f {:+.2e}, g {:+.2e}, "
        "h {:+.2e}, k {:+.2e} /day",
        h->agreed, h->steps.size(), seconds, h->bias[0] * 86400.0, h->bias[1] * 86400.0, h->bias[2] * 86400.0,
        h->bias[3] * 86400.0, h->bias[4] * 86400.0 );
    CHECK( h->agreed );
    CHECK( h->design.sqp.converged );
    CHECK( h->design.sqp.met );
    CHECK( h->steps.back().agreement <= 1e-7 );
}

TEST_CASE(
    "The joint hybrid transfer against the iterated (spec 0028 test 49)", "[problem][transfer][hybrid][regression]" )
{
    // (62): test 48's case solved as one problem, the week's law in the full dynamics (point mass and J2) joined to the
    // averaged rest by the mean conversion; option 1 its first guess. It meets the join and the target, and its
    // duration is option 1's or less (option 1's week optimal for the averaged dynamics corrected, not for the flight).
    const auto f = j2_model().dynamics();
    auto s = circle_to_circle( 500.0, 53.0 * deg, 1000.0, 53.1 * deg, earth_j2 );
    s.model.fraction = 0.8;
    s.model.samples = 128;
    const Tdb t0 = flight_start();
    const auto start = dyn::coasting_state( f, t0, lunorbit::Vec< double, 5 >{ s.x0.head< 5 >() }, 0.0, mu );
    REQUIRE( start );
    pr::SqpOptions options{ .optimality = 1e-6 };
    options.progress = []( const pr::SqpIteration& it ) { std::println( "49: {}", pr::sqp_line( it ) ); };
    const auto clock = std::chrono::steady_clock::now();
    const auto joint = pr::joint_transfer(
        f, pr::HybridSetup{ .transfer = s, .epoch = t0, .x0 = start->x, .intervals = 36, .threads = 8 }, options );
    INFO( ( joint ? std::string{} : joint.error().message ) );
    REQUIRE( joint );
    const double seconds = std::chrono::duration< double >( std::chrono::steady_clock::now() - clock ).count();
    const double first = joint->first.design.outcome.duration;
    std::println(
        "49: option 1 {:.9f} days ({} solves), option 2 {:.9f} days, {:+.3f} s; {} iterations, converged {}, "
        "met {}; both {:.1f} s",
        first / 86400.0, joint->first.steps.size(), joint->duration / 86400.0, joint->duration - first,
        joint->sqp.iterations, joint->sqp.converged, joint->sqp.met, seconds );
    CHECK( joint->sqp.converged );
    CHECK( joint->sqp.met );
    CHECK( joint->duration <= first + 1.0 );
    // The join's partials (the flight's by duals, the mean's by differences, on fixed steps) against central
    // differences of the join's values on w, at option 1's point.
    const pr::HybridSetup hs{ .transfer = s, .epoch = t0, .x0 = start->x, .intervals = 36, .threads = 8 };
    const auto jp = pr::joint_problem( f, hs, joint->first );
    REQUIRE( jp );
    const auto e = jp->problem.derivatives( jp->z );
    REQUIRE( e );
    const Eigen::MatrixXd jac = Eigen::MatrixXd( e->jacobian );
    double worst = 0.0;
    for ( Eigen::Index k = 0; k < jp->data->horizon_unknowns(); ++k )
    {
        Eigen::VectorXd plus = jp->z;
        Eigen::VectorXd minus = jp->z;
        plus[k] += 3e-4;
        minus[k] -= 3e-4;
        const auto gp = jp->problem.values( plus );
        const auto gm = jp->problem.values( minus );
        REQUIRE( gp );
        REQUIRE( gm );
        const Eigen::VectorXd column = ( *gp - *gm ).head< 6 >() / 6e-4;
        worst = std::max(
            worst, ( column - jac.col( k ).head< 6 >() ).cwiseAbs().maxCoeff() /
                       std::max( jac.col( k ).head< 6 >().cwiseAbs().maxCoeff(), 1e-12 ) );
    }
    std::println( "49: the join's partials within {:.1e} of central differences", worst );
    CHECK( worst < 1e-5 );
}

TEST_CASE(
    "The hybrid warm and for a given arrival; a flight cut short (spec 0028 test 50)",
    "[problem][transfer][hybrid][regression]" )
{
    // Revision 20, for the analysis's operations simulator: test 48's case (a) warm from its averaged law, the same
    // optimum; (b) at a tenth more than its duration with the fraction free, the most final mass, the duration given;
    // (c) the commanded week's flight cut after three days: the same steps up to there, the mass the design's.
    const auto f = j2_model().dynamics();
    auto s = circle_to_circle( 500.0, 53.0 * deg, 1000.0, 53.1 * deg, earth_j2 );
    s.model.fraction = 0.8;
    s.model.samples = 128;
    const Tdb t0 = flight_start();
    const auto start = dyn::coasting_state( f, t0, lunorbit::Vec< double, 5 >{ s.x0.head< 5 >() }, 0.0, mu );
    REQUIRE( start );
    const pr::HybridSetup cold{ .transfer = s, .epoch = t0, .x0 = start->x, .intervals = 36, .threads = 8 };
    auto clock = std::chrono::steady_clock::now();
    const auto fastest = pr::hybrid_transfer( f, cold );
    const double cold_seconds = std::chrono::duration< double >( std::chrono::steady_clock::now() - clock ).count();
    INFO( ( fastest ? std::string{} : fastest.error().message ) );
    REQUIRE( fastest );
    REQUIRE( fastest->agreed );
    const double total = fastest->design.outcome.duration;
    // (a) The averaged law from the start's mean as a previous plan's.
    pr::TransferSetup mean_setup = s;
    mean_setup.x0.head< 5 >() = fastest->start.head< 5 >();
    const auto whole = pr::collocated_transfer( pr::CollocationSetup{ .transfer = mean_setup, .intervals = 36 } );
    REQUIRE( whole );
    pr::HybridSetup warm = cold;
    warm.guess_nodes = whole->nodes;
    warm.guess_duration = whole->outcome.duration;
    clock = std::chrono::steady_clock::now();
    const auto again = pr::hybrid_transfer( f, warm );
    const double warm_seconds = std::chrono::duration< double >( std::chrono::steady_clock::now() - clock ).count();
    INFO( ( again ? std::string{} : again.error().message ) );
    REQUIRE( again );
    std::println(
        "50: (a) cold {:.6f} days in {} solves, {:.1f} s; warm {:.6f} days in {} solves, {:.1f} s; {:+.3f} s apart",
        total / 86400.0, fastest->steps.size(), cold_seconds, again->design.outcome.duration / 86400.0,
        again->steps.size(), warm_seconds, again->design.outcome.duration - total );
    CHECK( again->agreed );
    CHECK( std::fabs( again->design.outcome.duration - total ) < 1.0 );
    // (b) A given arrival, a tenth later: the fraction free (one per phase), the most final mass.
    pr::HybridSetup timed = cold;
    timed.transfer.duration = 1.1 * total;
    timed.transfer.fraction = pr::FractionForm::One;
    timed.transfer.fraction_min = 0.05;
    timed.transfer.fraction_max = 0.95;
    const auto given = pr::hybrid_transfer( f, timed );
    INFO( ( given ? std::string{} : given.error().message ) );
    REQUIRE( given );
    const auto& phases = given->design.phases;
    std::println(
        "50: (b) given {:.6f} days: {:.6f} days, {:.4f} kg against the fastest's {:.4f} kg; fractions {:.4f} and "
        "{:.4f}; agreed {} in {} solves",
        timed.transfer.duration / 86400.0, given->design.outcome.duration / 86400.0, given->design.outcome.propellant,
        fastest->design.outcome.propellant, phases[0].fractions.front(), phases[1].fractions.front(), given->agreed,
        given->steps.size() );
    CHECK( given->agreed );
    CHECK( given->design.sqp.met );
    CHECK( std::fabs( given->design.outcome.duration - timed.transfer.duration ) < 1e-3 );
    CHECK( given->design.outcome.propellant < fastest->design.outcome.propellant );
    CHECK( phases[0].fractions.front() < 0.8 );
    // Revision 21: one fraction for the horizon and the rest.
    CHECK( std::fabs( phases[0].fractions.front() - phases[1].fractions.front() ) < 1e-9 );
    // (c) The commanded week cut after three days.
    pr::TransferSetup week = s;
    week.x0 = fastest->start;
    week.nodes = cold.horizon_nodes;
    const auto& law = fastest->design.phases[0].nodes;
    const auto full = pr::flown_transfer( f, week, law, cold.horizon, t0, start->x );
    const auto cut = pr::flown_transfer( f, week, law, cold.horizon, t0, start->x, {}, {}, 3.0 * 86400.0 );
    REQUIRE( full );
    REQUIRE( cut );
    const double flow = 0.8 * s.model.thrust / s.model.exhaust;
    double first_mean = 0.0;
    for ( int j = 0; j < 5; ++j )
    {
        first_mean =
            std::max( first_mean, std::fabs( cut->revolutions.front().flown[j] - full->revolutions.front().flown[j] ) );
    }
    std::println(
        "50: (c) cut after {:.3f} days, {} revolutions of {}; the first revolution's mean the full flight's to {:.1e}; "
        "the mass {:+.1e} kg off the design's",
        ( cut->end_epoch - t0 ).to_seconds() / 86400.0, cut->revolutions.size(), full->revolutions.size(), first_mean,
        cut->end_mass - ( fastest->start[5] - flow * 3.0 * 86400.0 ) );
    CHECK( cut->end_epoch == t0 + tf::Duration::from_hours( 72 ) );
    CHECK( first_mean < 1e-12 );
    CHECK( std::fabs( cut->end_mass - ( fastest->start[5] - flow * 3.0 * 86400.0 ) ) < 1e-9 );
    CHECK( cut->revolutions.size() < full->revolutions.size() );
    CHECK( !pr::flown_transfer( f, week, law, cold.horizon, t0, start->x, {}, {}, 8.0 * 86400.0 ) );
}

namespace
{

// Revision 22 (test 54): EIGEN-5C to degree 3 and order 0 (J2 and J3 about the pole), with drag in the full model's
// exponential atmosphere (c_D 2.2, 1 m^2, 150 kg) where asked; the Earth's orientation of the 2026 EOP.
dyn::Model zonal_model( bool drag )
{
    const std::string tables = LUNORBIT_IERS_TABLES_DIR;
    dyn::ModelDescription d;
    d.bodies = { { .name = "Earth",
                   .naif_id = 399,
                   .gm = mu,
                   .radius = 6378.13646,
                   .shape = dyn::ShapeDescription{ .equatorial_radius = radius, .flattening = 1.0 / 298.257223563 } } };
    d.earth_orientation =
        dyn::EarthOrientationDescription{ .precession_nutation = { tables + "/tab5.2a.txt", tables + "/tab5.2b.txt",
                                                                   tables + "/tab5.2d.txt" },
                                          .eop = LUNORBIT_EOP_2026_PATH };
    std::vector< dyn::ForceDescription > forces{
        dyn::PointMass{ .body = "Earth" },
        dyn::SphericalHarmonics{ .body = "Earth", .field = LUNORBIT_EIGEN5C_PATH, .degree = 3, .order = 0 }
    };
    if ( drag )
    {
        forces.emplace_back(
            dyn::Drag{ .body = "Earth",
                       .area = 1e-6,
                       .mass = mass,
                       .cd = 2.2,
                       .atmosphere = dyn::ExponentialAtmosphere{
                           .reference_height = 500.0, .reference_density = 6.967e-4, .scale_height = 63.822 } } );
    }
    d.dynamics = { .name = "zonal",
                   .center = "Earth",
                   .span = dyn::SpanDescription{ .start = flight_start() - tf::Duration::from_days( 1 ),
                                                 .end = flight_start() + tf::Duration::from_days( 10 ) },
                   .forces = std::move( forces ) };
    return dyn::build( std::move( d ) ).value();
}

// The averaged model of the same field (EIGEN-5C's J2 and J3 at its radius) and atmosphere (rotating at the Earth's
// rate about the equator's pole, the WGS 84 flattening), coasting.
dyn::AveragedModel zonal_average( bool j3, bool drag )
{
    dyn::AveragedModel m{ .mu = mu, .j2 = 1.0826253e-3, .radius = 6378.13646, .thrust = 0.0, .exhaust = exhaust };
    m.samples = 256;
    m.j3 = j3 ? -2.532543e-6 : 0.0;
    if ( drag )
    {
        m.drag = dyn::AveragedDrag{ .cd_area = 2.2e-6,
                                    .reference_height = 500.0,
                                    .reference_density = 6.967e-4,
                                    .scale_height = 63.822,
                                    .rotation = 7.292115e-5,
                                    .flattening = 1.0 / 298.257223563 };
    }
    return m;
}

} // namespace

TEST_CASE( "J3 and drag averaged against a coast's flight (spec 0028 test 54)", "[problem][transfer][forces]" )
{
    // 500 km, e 1e-3 with the perigee at 40 deg, 53 deg, the node at 30 deg: five days coasting in the field to degree
    // 3 (and drag), the flight's coasting mean (27) each day against the averaged arc from its first.
    const Tdb t0 = flight_start();
    const auto mean0 = [&]
    {
        const double a = radius + 500.0;
        const double e = 1e-3;
        const double w = 40.0 * deg + 30.0 * deg;
        const double t = std::tan( 53.0 * deg / 2.0 );
        return lunorbit::Vec< double, 5 >{ a * ( 1.0 - e * e ), e * std::cos( w ), e * std::sin( w ),
                                           t * std::cos( 30.0 * deg ), t * std::sin( 30.0 * deg ) };
    }();
    const dyn::AdjointNodes< double > law{ .epochs = { t0 }, .values = { { 1.0, 0.0, 0.0, 0.0, 0.0 } } };
    for ( const bool drag : { false, true } )
    {
        const dyn::Model model = zonal_model( drag );
        const auto f = model.dynamics();
        const auto axes = pr::equator_axes( model.earth_orientation(), t0 );
        REQUIRE( axes );
        const dyn::Rotated< decltype( f ) > turned{ .f = &f, .q = *axes };
        const auto start = dyn::coasting_state( turned, t0, mean0, 0.0, mu );
        REQUIRE( start );
        const auto first = dyn::coasting_mean( turned, t0, start->x, mu );
        REQUIRE( first );
        dyn::AveragedState< double > x0;
        x0 << first->elements, mass;
        // The flight day by day, and the averaged arcs with and without J3.
        lunorbit::Vec6d x = start->x;
        Tdb t = t0;
        std::array< double, 2 > worst_a{};
        std::array< double, 2 > worst_e{};
        double decay = 0.0;
        double moved = 0.0;
        for ( int day = 1; day <= 5; ++day )
        {
            const Tdb next = t0 + tf::Duration::from_days( day );
            const auto leg = dyn::integrate( turned, t, x, next, dyn::Options{ .rtol = 1e-12, .atol = 1e-12 } );
            REQUIRE( leg );
            x = leg->end.x;
            t = next;
            const auto flown = dyn::coasting_mean( turned, t, x, mu );
            REQUIRE( flown );
            const auto& el = flown->elements;
            const double a_flown = el[0] / ( 1.0 - el[1] * el[1] - el[2] * el[2] );
            const double a0 = x0[0] / ( 1.0 - x0[1] * x0[1] - x0[2] * x0[2] );
            decay = a_flown - a0;
            moved = std::hypot( el[1] - x0[1], el[2] - x0[2] );
            for ( std::size_t j = 0; j < 2; ++j )
            {
                const auto arc = dyn::propagate_averaged( zonal_average( j == 1, drag ), law, t0, x0, t );
                REQUIRE( arc );
                const auto y = arc->end();
                const double a_avg = y[0] / ( 1.0 - y[1] * y[1] - y[2] * y[2] );
                worst_a[j] = std::max( worst_a[j], std::fabs( a_avg - a_flown ) );
                worst_e[j] = std::max( worst_e[j], std::hypot( y[1] - el[1], y[2] - el[2] ) );
            }
        }
        std::println(
            "54: {}: five days: a {:+.1f} m, the eccentricity vector moved {:.2e}; averaged - flown, without J3: a "
            "{:.2f} m, e {:.2e}; with J3: a {:.2f} m, e {:.2e}",
            drag ? "J2, J3 and drag" : "J2 and J3", decay * 1e3, moved, worst_a[0] * 1e3, worst_e[0], worst_a[1] * 1e3,
            worst_e[1] );
        // J3 carries the eccentricity's forcing; drag the decay, within 2 % of it.
        CHECK( worst_e[1] < 0.2 * worst_e[0] );
        CHECK( worst_e[1] < 0.05 * moved );
        if ( drag )
        {
            CHECK( decay < -0.15 );
            CHECK( worst_a[1] < 0.02 * std::fabs( decay ) );
        }
    }
}

namespace
{

// Revision 23: the bodies of the averaged model (the series' Sun and Moon) at the flights' start, in ICRF's axes.
dyn::AveragedBodies bodies_at_start()
{
    return dyn::AveragedBodies{ .sun = 132712440041.93938,
                                .moon = 4902.800066,
                                .epoch = ( flight_start() - dyn::j2000() ).to_seconds() };
}

// The Jacobian's columns and the Lagrangian's Hessian's rows of the given unknowns (the durations) against central
// differences, each relative to its own largest entry (test 33's measure sees them against the defects' identity).
std::pair< double, double > column_partials(
    const pr::SparseProblem& p, const Eigen::VectorXd& z, const std::vector< Eigen::Index >& columns )
{
    const auto e = p.derivatives( z );
    REQUIRE( e );
    const Eigen::MatrixXd j = Eigen::MatrixXd( e->jacobian );
    std::mt19937_64 rng{ 57 };
    std::uniform_real_distribution< double > u{ -1.0, 1.0 };
    Eigen::VectorXd y( p.equations() );
    for ( double& v : y )
    {
        v = u( rng );
    }
    const auto w = p.hessian( z, 1.0, y );
    REQUIRE( w );
    const Eigen::MatrixXd full = Eigen::MatrixXd( Eigen::MatrixXd( *w ).selfadjointView< Eigen::Lower >() );
    double worst_j = 0.0;
    double worst_w = 0.0;
    for ( const Eigen::Index k : columns )
    {
        const double step = 1e-6 * std::max( 1.0, std::fabs( z[k] ) );
        Eigen::VectorXd plus = z;
        Eigen::VectorXd minus = z;
        plus[k] += step;
        minus[k] -= step;
        const auto gp = p.values( plus );
        const auto gm = p.values( minus );
        const auto ep = p.derivatives( plus );
        const auto em = p.derivatives( minus );
        REQUIRE( gp );
        REQUIRE( gm );
        REQUIRE( ep );
        REQUIRE( em );
        const Eigen::VectorXd column = ( *gp - *gm ) / ( 2.0 * step );
        worst_j = std::max(
            worst_j,
            ( column - j.col( k ) ).cwiseAbs().maxCoeff() / std::max( j.col( k ).cwiseAbs().maxCoeff(), 1e-300 ) );
        const Eigen::VectorXd row = ( ep->jacobian.transpose() * y - em->jacobian.transpose() * y ) / ( 2.0 * step );
        worst_w = std::max(
            worst_w,
            ( row - full.col( k ) ).cwiseAbs().maxCoeff() / std::max( full.col( k ).cwiseAbs().maxCoeff(), 1e-300 ) );
    }
    return { worst_j, worst_w };
}

// J2 and DE432s's Sun and Moon, in ICRF's axes (as the averaged model's bodies are), from a day before the flights'
// start for 150 days.
const dyn::Model& lunisolar_model()
{
    static const dyn::Model m = []
    {
        dyn::ModelDescription d;
        d.ephemerides = { LUNORBIT_DE432S_PATH };
        d.bodies = { { .name = "Earth", .naif_id = 399, .gm = mu, .radius = radius, .j2 = earth_j2 },
                     { .name = "Moon", .naif_id = 301, .gm = 4902.800066 },
                     { .name = "Sun", .naif_id = 10, .gm = 132712440041.93938 } };
        d.dynamics = { .name = "lunisolar",
                       .center = "Earth",
                       .span = dyn::SpanDescription{ .start = flight_start() - tf::Duration::from_days( 1 ),
                                                     .end = flight_start() + tf::Duration::from_days( 150 ) },
                       .forces = { dyn::PointMass{ .body = "Earth" }, dyn::ZonalJ2{ .body = "Earth" },
                                   dyn::ThirdBody{ .body = "Moon" }, dyn::ThirdBody{ .body = "Sun" } } };
        return dyn::build( std::move( d ) ).value();
    }();
    return m;
}

} // namespace

TEST_CASE( "The time's partials with the Sun and the Moon (spec 0028 test 57)", "[problem][transfer][bodies]" )
{
    // Near GEO, where the Sun and the Moon pull a few per cent of the thrust: a raise from 30000 km to 35786 km and
    // from 10 to 5 deg, a lone transfer and two phases (up, then up again; the least time), the rates in time. Test
    // 33's measure on everything; the durations' columns and rows against their own size.
    auto s = circle_to_circle( 30000.0, 10.0 * deg, 35786.0, 5.0 * deg, earth_j2, 3 );
    s.model.samples = 64;
    s.model.bodies = bodies_at_start();
    const dyn::Costates< double > up{ 1.0, 0.0, 0.0, -0.3, -0.3 };
    pr::PhaseSetup first{
        .model = s.model, .nodes = 3, .intervals = 4, .guess_nodes = { up, up, up }, .guess_duration = 15.0 * 86400.0
    };
    pr::PhaseSetup second = first;
    second.guess_duration = 20.0 * 86400.0;
    const pr::PhasedSetup two{ .x0 = s.x0, .target = s.target, .phases = { first, second } };
    const auto data = pr::detail::phases_impl::phased_of( two );
    REQUIRE( data );
    const auto z = pr::detail::phases_impl::start( **data );
    REQUIRE( z );
    const pr::SparseProblem p = pr::phased_problem( *data );
    const auto [all_j, all_w] = problem_partials( p, *z, 57 );
    const auto [time_j, time_w] = column_partials( p, *z, ( **data ).durations() );
    std::println(
        "57: two phases with the bodies: the Jacobian {:.1e}, the Hessian {:.1e} (test 33's measure); the durations' "
        "columns {:.1e} and rows {:.1e} of their own size",
        all_j, all_w, time_j, time_w );
    CHECK( all_j < 1e-6 );
    CHECK( all_w < 1e-5 );
    CHECK( time_j < 1e-5 );
    CHECK( time_w < 1e-4 );
    // Without the time's partials the durations' columns are wrong by the bodies' share: the check sees it.
    auto off = two;
    for ( auto& phase : off.phases )
    {
        phase.model.bodies = dyn::AveragedBodies{};
    }
    const auto plain = pr::detail::phases_impl::phased_of( off );
    REQUIRE( plain );
    const pr::SparseProblem q = pr::phased_problem( *plain );
    const auto before = q.derivatives( *z );
    const auto after = p.derivatives( *z );
    REQUIRE( before );
    REQUIRE( after );
    const Eigen::Index t1 = ( **data ).durations().front();
    const double moved =
        ( Eigen::MatrixXd( after->jacobian ).col( t1 ) - Eigen::MatrixXd( before->jacobian ).col( t1 ) )
            .cwiseAbs()
            .maxCoeff() /
        Eigen::MatrixXd( after->jacobian ).col( t1 ).cwiseAbs().maxCoeff();
    std::println( "57: the bodies move the first duration's column by {:.1e} of its size", moved );
    CHECK( moved > 1e-3 );
}

TEST_CASE( "GTO to GEO with the Sun and the Moon (spec 0028 test 58)", "[problem][transfer][bodies]" )
{
    // Test 23's GTO to GEO (1000 kg, 300 mN, 1600 s) designed with and without the series' bodies, each law flown in J2
    // and DE432s's Sun and Moon: the design with the bodies follows the flight, revolution by revolution. (The orbit
    // reached after the engine stops carries the thrust's own short-period terms, at GEO about 130 km of a and 1.5e-3
    // of e: where in its last revolution the transfer ends, which the average does not place; test 25's finding.)
    const double rp = radius + 250.0;
    const double ra = radius + 35786.0;
    pr::TransferSetup s{ .model = { .mu = mu,
                                    .j2 = earth_j2,
                                    .radius = radius,
                                    .thrust = 3e-4,
                                    .exhaust = 9.80665e-3 * 1600.0,
                                    .samples = 64 },
                         .target = { .a = 42164.137, .i = 0.0 },
                         .nodes = 10 };
    s.x0 = averaged( 0.5 * ( rp + ra ), ( ra - rp ) / ( ra + rp ), 6.0 * deg, 0.0, 178.0 * deg, 1000.0 );
    pr::TransferSetup with = s;
    with.model.bodies = bodies_at_start();
    const auto designed = collocated_any( with, 72, "58: with the bodies" );
    const auto plain = collocated_any( s, 72, "58: without" );
    const auto f = lunisolar_model().dynamics();
    const FlownCheck a = flown_check( f, with, designed, "58: with the bodies", 8 );
    const FlownCheck b = flown_check( f, s, plain, "58: without", 8 );
    std::println(
        "58: the flight against its design, the worst over the revolutions: with the bodies a {:.0f} m, e {:.1e}, i "
        "{:.4f} deg; without a {:.0f} m, e {:.1e}, i {:.4f} deg; {:+.3f} days for the bodies",
        a.worst[0], a.worst[1], a.worst[2], b.worst[0], b.worst[1], b.worst[2],
        ( designed.outcome.duration - plain.outcome.duration ) / 86400.0 );
    CHECK( a.worst[2] < 0.2 * b.worst[2] );
    CHECK( a.worst[1] < 0.5 * b.worst[1] );
}

TEST_CASE(
    "The optimum's sensitivity with the Sun and the Moon (spec 0028 test 57)",
    "[problem][transfer][bodies][regression]" )
{
    // Test 38's fixed arrival near GEO with the bodies (the rates in time): the sensitivity by the KKT system against
    // central differences of re-solves.
    auto s = circle_to_circle( 30000.0, 10.0 * deg, 35786.0, 5.0 * deg, earth_j2, 4 );
    s.model.samples = 64;
    s.model.fraction = 0.8;
    s.model.bodies = bodies_at_start();
    const auto fastest = collocated( s, 12, "57: near GEO with the bodies" );
    pr::TransferSetup timed = s;
    timed.duration = fastest.outcome.duration;
    timed.fraction = pr::FractionForm::One;
    timed.fraction_min = 0.5;
    const auto [base, r] = tight( timed, fastest );
    const auto sens = pr::collocation_sensitivity( base, r );
    INFO( ( sens ? std::string{} : sens.error().message ) );
    REQUIRE( sens );
    std::println( "57: the sensitivity's KKT residual {:.1e}", sens->residual );
    CHECK( sens->residual < 1e-8 );
    const std::array< std::pair< int, double >, 3 > moves{ { { 0, 0.5 }, { 3, 1e-5 }, { 6, 1e-4 } } };
    for ( const auto& [q, h] : moves )
    {
        const auto up = moved_optimum( base, r, q, h );
        const auto down = moved_optimum( base, r, q, -h );
        const double fraction = ( up.fractions[0] - down.fractions[0] ) / ( 2.0 * h );
        const double final_mass = ( up.outcome.end[5] - down.outcome.end[5] ) / ( 2.0 * h );
        std::println(
            "57: q{}: d fraction {:+.7e} (re-solves {:+.7e}), d mass {:+.7e} kg (re-solves {:+.7e})", q,
            sens->fractions[0][q], fraction, sens->states.back()( 5, q ), final_mass );
        CHECK( std::fabs( sens->fractions[0][q] - fraction ) < 1e-4 * std::fabs( fraction ) + 1e-9 );
        CHECK( std::fabs( sens->states.back()( 5, q ) - final_mass ) < 1e-4 * std::fabs( final_mass ) + 1e-9 );
    }
}

namespace
{

// J2 with the Earth's shadow (spec 0028 test 61): the Sun's radiation pressure on a negligible area (1 mm^2 on 150 kg:
// 3e-14 km/s^2), the Earth its occulter, DE432s's Sun; its contacts end the steps and its shadow factor switches the
// flight's thrust (76).
const dyn::Model& shadow_model()
{
    static const dyn::Model m = []
    {
        dyn::ModelDescription d;
        d.ephemerides = { LUNORBIT_DE432S_PATH };
        d.parameters = { { .name = "Cr", .value = 1.0 } };
        d.bodies = { { .name = "Earth",
                       .naif_id = 399,
                       .gm = mu,
                       .radius = radius,
                       .j2 = earth_j2,
                       .shape = dyn::ShapeDescription{ .equatorial_radius = radius, .flattening = 0.0 } },
                     { .name = "Sun",
                       .naif_id = 10,
                       .gm = 132712440041.93938,
                       .shape = dyn::ShapeDescription{ .equatorial_radius = 695700.0, .flattening = 0.0 } } };
        d.dynamics = { .name = "shadow",
                       .center = "Earth",
                       .span = dyn::SpanDescription{ .start = flight_start() - tf::Duration::from_days( 1 ),
                                                     .end = flight_start() + tf::Duration::from_days( 60 ) },
                       .forces = { dyn::PointMass{ .body = "Earth" }, dyn::ZonalJ2{ .body = "Earth" },
                                   dyn::SolarRadiationPressure{ .body = "Sun",
                                                                .scale = "Cr",
                                                                .area = 1e-12,
                                                                .mass = mass,
                                                                .cr = 1.0,
                                                                .occulters = { "Earth" } } } };
        return dyn::build( std::move( d ) ).value();
    }();
    return m;
}

// The Sun's place for the averaged model's eclipses: its epoch at the flights' start, no pull.
dyn::AveragedBodies sun_place()
{
    return dyn::AveragedBodies{ .epoch = ( flight_start() - dyn::j2000() ).to_seconds() };
}

} // namespace

TEST_CASE( "The partials with eclipses (spec 0028 test 60)", "[problem][transfer][shadow]" )
{
    // Case 1's raise in two phases (up, then up again; the least time) with eclipses on 2026-01-02 (the Sun 27 deg from
    // the plane: a third of each revolution in the shadow): test 33's measure on everything; the durations' columns and
    // rows against their own size.
    auto s = circle_to_circle( 500.0, 53.0 * deg, 1000.0, 53.5 * deg, earth_j2, 3 );
    s.model.bodies = sun_place();
    s.model.eclipses = true;
    const dyn::Costates< double > up{ 1.0, 0.0, 0.0, 0.1, 0.1 };
    pr::PhaseSetup first{
        .model = s.model, .nodes = 3, .intervals = 4, .guess_nodes = { up, up, up }, .guess_duration = 10.0 * 86400.0
    };
    pr::PhaseSetup second = first;
    second.guess_duration = 15.0 * 86400.0;
    const pr::PhasedSetup two{ .x0 = s.x0, .target = s.target, .phases = { first, second } };
    const auto data = pr::detail::phases_impl::phased_of( two );
    REQUIRE( data );
    const auto z = pr::detail::phases_impl::start( **data );
    REQUIRE( z );
    const pr::SparseProblem p = pr::phased_problem( *data );
    const auto [all_j, all_w] = problem_partials( p, *z, 60 );
    const auto [time_j, time_w] = column_partials( p, *z, ( **data ).durations() );
    std::println(
        "60: two phases with eclipses: the Jacobian {:.1e}, the Hessian {:.1e} (test 33's measure); the durations' "
        "columns {:.1e} and rows {:.1e} of their own size",
        all_j, all_w, time_j, time_w );
    CHECK( all_j < 1e-6 );
    CHECK( all_w < 1e-5 );
    CHECK( time_j < 1e-5 );
    CHECK( time_w < 1e-4 );
}

TEST_CASE(
    "Case 1 with eclipses, flown in the Earth's shadow (spec 0028 test 61)", "[problem][transfer][shadow][regression]" )
{
    // Test 25's case 1 from 2026-01-02 (the Sun 27 deg from the plane at the start), the fastest transfer designed with
    // and without eclipses at 256 points a revolution, each law flown in J2 with the Earth's shadow: the design with
    // eclipses follows its flight; the design without them, flown with the engine off in the shadow, falls behind.
    auto s = circle_to_circle( 500.0, 53.0 * deg, 1000.0, 53.5 * deg, earth_j2 );
    s.model.samples = 256;
    pr::TransferSetup with = s;
    with.model.bodies = sun_place();
    with.model.eclipses = true;
    const auto designed = collocated_any( with, 36, "61: with eclipses" );
    const auto plain = collocated_any( s, 36, "61: without" );
    const auto f = shadow_model().dynamics();
    const FlownCheck a = flown_check( f, with, designed, "61: with eclipses" );
    // The design without eclipses flown with the engine off in the shadow (its law under a model with eclipses).
    pr::TransferSetup plain_shadowed = s;
    plain_shadowed.model.bodies = sun_place();
    plain_shadowed.model.eclipses = true;
    const auto start =
        dyn::coasting_state( f, flight_start(), lunorbit::Vec< double, 5 >{ s.x0.head< 5 >() }, 0.0, mu );
    REQUIRE( start );
    const auto flight =
        pr::flown_transfer( f, plain_shadowed, plain.nodes, plain.outcome.duration, flight_start(), start->x );
    REQUIRE( flight );
    const auto reached = dyn::coasting_mean( f, flight->end_epoch, flight->end, mu );
    REQUIRE( reached );
    dyn::AveragedState< double > end = plain.outcome.end;
    end.head< 5 >() = reached->elements;
    const double short_of = semi_major_axis( plain.outcome.end ) - semi_major_axis( end );
    std::println(
        "61: the design with eclipses against its flight, the worst: a {:.0f} m, e {:.1e}, i {:.4f} deg; {:.3f} days "
        "against {:.3f} without (x {:.3f}); the design without them flown in the shadow ends {:.1f} km of a short",
        a.worst[0], a.worst[1], a.worst[2], designed.outcome.duration / 86400.0, plain.outcome.duration / 86400.0,
        designed.outcome.duration / plain.outcome.duration, short_of );
    CHECK( a.worst[0] < 0.1 * short_of * 1e3 );
    CHECK( designed.outcome.duration > 1.2 * plain.outcome.duration );
    // A design with eclipses refuses a flight without the shadow.
    const auto refused = pr::flown_transfer(
        j2_model().dynamics(), with, designed.nodes, designed.outcome.duration, flight_start(), s.x0.head< 6 >() );
    REQUIRE( !refused );
    CHECK( refused.error().message.find( "shadow" ) != std::string::npos );
}

TEST_CASE(
    "Coasts and eclipses with every averaged force (spec 0028 test 62)", "[problem][transfer][shadow][regression]" )
{
    // The analysis's simple raise (500 km to 1000 km, 53 to 53.1 deg, the node at 30 deg; 150 kg, 15 mN, 1500 s) at 80
    // % of each revolution, the coasts at the antinodes, with J3, drag (c_D A 10 m^2 in the full model's exponential
    // atmosphere), the Sun and the Moon from 2027-01-01, and the engine off in the shadow: from the cold first guess at
    // 36 intervals. Found by the analysis (0.37.0): the guess's duration without the light, a third short, did not
    // converge (53 iterations to 51.3 days); 120 iterations at 72 intervals.
    const Tdb epoch = tf::parse_epoch< tf::TimeScale::TDB >( "2027-01-01T00:00:00 TDB" ).value();
    auto s = circle_to_circle( 500.0, 53.0 * deg, 1000.0, 53.1 * deg, earth_j2 );
    s.model.samples = 256;
    s.model.fraction = 0.8;
    s.model.j3 = -2.53254e-6;
    s.model.drag = dyn::AveragedDrag{ .cd_area = 1e-5,
                                      .reference_height = 500.0,
                                      .reference_density = 6.967e-4,
                                      .scale_height = 63.822,
                                      .rotation = 7.292115e-5,
                                      .flattening = 1.0 / 298.257223563 };
    s.model.bodies = dyn::AveragedBodies{ .sun = 132712440041.93938,
                                          .moon = 4902.800066,
                                          .epoch = ( epoch - dyn::j2000() ).to_seconds() };
    s.model.eclipses = true;
    const double light = pr::detail::transfer_impl::light_share( s );
    const auto r = collocated_any( s, 36, "62: coasts and eclipses" );
    std::println(
        "62: the start's share in the light {:.4f}; {:.3f} days in {} iterations", light, r.outcome.duration / 86400.0,
        r.sqp.iterations );
    CHECK( light < 0.8 );
    CHECK( r.sqp.iterations < 100 );
}

TEST_CASE( "GTO to GEO over 360 days: the long steps (spec 0028 test 64)", "[problem][transfer][report][regression]" )
{
    // The case: GTO (250 km by 35786 km, 6 deg, the perigee at 178 deg) to GEO, 1000 kg, 100 mN,
    // 1600 s, the least propellant over 360 days, one fraction free from 60 %, the coasts where the thrust is least
    // effective, 256 points, 72 intervals. Before revision 26: 55 iterations, the trust region cycling between two
    // levels for 28 of them (the longer step's violation, 0.06 to 0.12, cut by a third a correction).
    const double rp = radius + 250.0;
    const double ra = radius + 35786.0;
    pr::TransferSetup s{ .model = { .mu = mu,
                                    .j2 = earth_j2,
                                    .radius = radius,
                                    .thrust = 1e-4,
                                    .exhaust = 9.80665e-3 * 1600.0,
                                    .samples = 256,
                                    .fraction = 0.6,
                                    .placement = dyn::Placement::Effectivity },
                         .target = { .a = 42164.137,
                                     .e = 0.0,
                                     .i = 0.0,
                                     .tolerance_a = 0.05,
                                     .tolerance_e = 1e-4,
                                     .tolerance_i = 1e-3 * deg },
                         .nodes = 10,
                         .duration = 360.0 * 86400.0,
                         .fraction = pr::FractionForm::One };
    s.x0 = averaged( 0.5 * ( rp + ra ), ( ra - rp ) / ( ra + rp ), 6.0 * deg, 0.0, 178.0 * deg, 1000.0 );
    const auto r = collocated_any( s, 72, "64: GTO to GEO over 360 days" );
    std::println(
        "64: the final mass {:.4f} kg, the fraction {:.4f}, {} iterations", 1000.0 - r.outcome.propellant,
        r.fractions.front(), r.sqp.iterations );
    CHECK( r.sqp.iterations < 30 );
}

namespace
{

// Test 23's GTO to GEO (250 km by 35786 km, 6 deg, the perigee at 178 deg; 1000 kg, 300 mN, 1600 s) with path
// constraints.
pr::TransferSetup gto_to_geo( std::vector< pr::PathConstraint > path )
{
    const double rp = radius + 250.0;
    const double ra = radius + 35786.0;
    pr::TransferSetup s{ .model = { .mu = mu,
                                    .j2 = earth_j2,
                                    .radius = radius,
                                    .thrust = 3e-4,
                                    .exhaust = 9.80665e-3 * 1600.0,
                                    .samples = 64 },
                         .target = { .a = 42164.137, .i = 0.0 },
                         .nodes = 10,
                         .path = std::move( path ) };
    s.x0 = averaged( 0.5 * ( rp + ra ), ( ra - rp ) / ( ra + rp ), 6.0 * deg, 0.0, 178.0 * deg, 1000.0 );
    return s;
}

// The lowest perigee and the highest apogee radius over a transfer's points [km].
std::pair< double, double > radii_reached( const pr::CollocationResult& r )
{
    double low = std::numeric_limits< double >::infinity();
    double high = 0.0;
    for ( const auto& x : r.states )
    {
        const double e = std::hypot( x[1], x[2] );
        low = std::min( low, x[0] / ( 1.0 + e ) );
        high = std::max( high, x[0] / ( 1.0 - e ) );
    }
    return { low, high };
}

} // namespace

TEST_CASE(
    "Path constraints: inactive, and a ceiling that binds (spec 0028 tests 65, 66)",
    "[problem][transfer][path][regression]" )
{
    const auto solve = []( const pr::TransferSetup& s, const char* label )
    {
        auto r = pr::collocated_transfer( pr::CollocationSetup{ .transfer = s, .intervals = 72, .threads = 8 } );
        INFO( ( r ? std::string{} : r.error().message ) );
        REQUIRE( r );
        const auto [low, high] = radii_reached( *r );
        std::println(
            "{}: {:.6f} days in {} iterations; the perigee at least {:.3f} km, the apogee at most {:.3f} km "
            "(altitudes)",
            label, r->outcome.duration / 86400.0, r->sqp.iterations, low - radius, high - radius );
        CHECK( r->sqp.converged );
        CHECK( r->sqp.met );
        return std::move( *r );
    };
    const auto free = solve( gto_to_geo( {} ), "65: no path constraints" );
    const auto [low, high] = radii_reached( free );
    CHECK( free.path_excursions.empty() );

    // 65: a floor below the lowest perigee and a ceiling above the highest apogee: the same optimum.
    const auto inside = solve(
        gto_to_geo(
            { pr::PathConstraint{ .function = pr::PathFunction::PerigeeRadius, .min = radius + 200.0 },
              pr::PathConstraint{ .function = pr::PathFunction::ApogeeRadius, .max = high + 500.0 } } ),
        "65: a floor and a ceiling not reached" );
    CHECK( std::fabs( inside.outcome.duration - free.outcome.duration ) < 1e-7 * free.outcome.duration );
    REQUIRE( inside.path_excursions.size() == 2 );
    CHECK( inside.path_excursions[0] == 0.0 );
    CHECK( inside.path_excursions[1] == 0.0 );

    // 66: the apogee held 3500 km below the highest the optimum reaches: every point within it, the transfer longer.
    const double ceiling = high - 3500.0;
    const auto held = solve(
        gto_to_geo(
            { pr::PathConstraint{ .function = pr::PathFunction::PerigeeRadius, .min = radius + 250.0 },
              pr::PathConstraint{ .function = pr::PathFunction::ApogeeRadius, .max = ceiling } } ),
        "66: the apogee held" );
    const auto [held_low, held_high] = radii_reached( held );
    // The smoothed eccentricity (82) puts r_a above the true one: the ceiling held with a margin, to the rows'
    // tolerance of 1 m.
    CHECK( held_high < ceiling + 1e-3 );
    CHECK( held_low > radius + 250.0 - 1e-3 );
    CHECK( held.outcome.duration > free.outcome.duration * ( 1.0 + 1e-4 ) );
    CHECK( held_high > ceiling - 1.0 ); // the ceiling binds
    // The binding rows' multipliers are not zero; the floor's, never reached but at the fixed start, all zero.
    double ceiling_price = 0.0;
    const auto st = pr::collocation_start(
        pr::CollocationSetup{
            .transfer = gto_to_geo(
                { pr::PathConstraint{ .function = pr::PathFunction::PerigeeRadius, .min = radius + 250.0 },
                  pr::PathConstraint{ .function = pr::PathFunction::ApogeeRadius, .max = ceiling } } ),
            .intervals = 72 } );
    REQUIRE( st );
    const auto problem = pr::collocation_problem( st->data );
    for ( std::size_t r = 0; r < problem.constraints.size(); ++r )
    {
        if ( problem.constraints[r].name.starts_with( "path.apogee_radius" ) )
        {
            ceiling_price =
                std::max( ceiling_price, std::fabs( held.sqp.multipliers[static_cast< Eigen::Index >( r )] ) );
        }
    }
    std::println(
        "66: {:.6f} days ({:+.4f} days); the ceiling's largest multiplier {:.3g}; between the points {:.3g} km below "
        "the floor, {:.3g} km above the ceiling",
        held.outcome.duration / 86400.0, ( held.outcome.duration - free.outcome.duration ) / 86400.0, ceiling_price,
        held.path_excursions[0], held.path_excursions[1] );
    CHECK( ceiling_price > 0.0 );
    CHECK( held.path_excursions[1] < 5.0 );

    // The other methods refuse path constraints.
    CHECK( !pr::fastest_transfer( gto_to_geo( { pr::PathConstraint{ .min = radius + 200.0 } } ) ) );
    // A fixed start outside a range, and a constraint without bounds, are refused.
    CHECK( !pr::collocated_transfer(
        pr::CollocationSetup{ .transfer = gto_to_geo( { pr::PathConstraint{ .min = radius + 300.0 } } ),
                              .intervals = 72 } ) );
    CHECK( !pr::collocated_transfer(
        pr::CollocationSetup{ .transfer =
                                  gto_to_geo( { pr::PathConstraint{ .function = pr::PathFunction::Eccentricity } } ),
                              .intervals = 72 } ) );
}

TEST_CASE( "Path constraints: the partials (spec 0028 test 67)", "[problem][transfer][path]" )
{
    // Every function at GTO to GEO's first guess, each range wide enough to leave its slack inside.
    const auto s = gto_to_geo(
        {
            pr::PathConstraint{ .function = pr::PathFunction::PerigeeRadius, .min = radius + 100.0 },
            pr::PathConstraint{ .function = pr::PathFunction::ApogeeRadius, .max = radius + 80000.0 },
            pr::PathConstraint{ .function = pr::PathFunction::SemiMajorAxis, .min = 20000.0, .max = 50000.0 },
            pr::PathConstraint{ .function = pr::PathFunction::Eccentricity, .max = 0.8 },
            pr::PathConstraint{ .function = pr::PathFunction::Inclination, .max = 10.0 * deg },
        } );
    const auto st = pr::collocation_start( pr::CollocationSetup{ .transfer = s, .intervals = 9, .threads = 8 } );
    REQUIRE( st );
    const auto [jacobian, hessian] = problem_partials( pr::collocation_problem( st->data ), st->z, 67 );
    std::println(
        "67: the partials with path constraints: the Jacobian within {:.1e}, the Hessian {:.1e}", jacobian, hessian );
    CHECK( jacobian < 1e-6 );
    CHECK( hessian < 1e-6 );
    // At the circle and near it, where differences cannot resolve the smoothing (its curvature 1 / ε): the radii's dual
    // partials against their closed form, d r / d f = -+ p f / ( ( 1 +- ẽ )^2 ẽ ), ẽ = sqrt( e^2 + ε^2 ); the margin of
    // the smoothing, r_p below the true one by at most p ε.
    using D6 = lunorbit::math::Dual< double, lunorbit::math::Static< 6 > >;
    for ( const double e : { 0.0, 1e-9, 1e-3, 0.5 } )
    {
        dyn::AveragedState< double > x;
        x << 7000.0, e * 0.6, e * 0.8, 0.2, 0.3, 150.0;
        dyn::AveragedState< D6 > xd;
        for ( int c = 0; c < 6; ++c )
        {
            xd[c] = D6::variable( x[c], static_cast< std::size_t >( c ) );
        }
        const double smoothed = std::sqrt( e * e + 1e-12 );
        for ( const double sign : { 1.0, -1.0 } )
        {
            const auto f = sign > 0.0 ? pr::PathFunction::PerigeeRadius : pr::PathFunction::ApogeeRadius;
            const D6 v = pr::path_value( f, xd );
            const double r = 7000.0 / ( 1.0 + sign * smoothed );
            CHECK( std::fabs( v.v - r ) < 1e-12 * r );
            CHECK( sign * ( 7000.0 / ( 1.0 + sign * e ) - v.v ) <= 7000.0 * 1e-6 * ( 1.0 + 1e-5 ) ); // p ε / ( 1 -+ ε )
            CHECK( sign * ( 7000.0 / ( 1.0 + sign * e ) - v.v ) >= 0.0 );
            for ( int c = 1; c < 3; ++c )
            {
                const double closed =
                    -sign * 7000.0 * x[c] / ( ( 1.0 + sign * smoothed ) * ( 1.0 + sign * smoothed ) * smoothed );
                INFO( "e " << e << ", component " << c );
                CHECK(
                    std::fabs( v.d[static_cast< std::size_t >( c )] - closed ) <
                    1e-12 * ( 1.0 + std::fabs( closed ) ) );
            }
        }
    }
}

namespace
{

// Spec 0028 (85): an orbit's elements h, k with its normal beta off the plane across the Sun's direction `sun` (its
// normal cos beta u + sin beta s, u across s).
std::pair< double, double > plane_at( const lunorbit::Vec3d& sun, double beta )
{
    const lunorbit::Vec3d s = sun.normalized();
    const lunorbit::Vec3d u = s.cross( lunorbit::Vec3d::UnitZ() ).cross( s ).normalized();
    const lunorbit::Vec3d n = std::cos( beta ) * u + std::sin( beta ) * s;
    const double i = std::acos( n[2] );
    const double node = std::atan2( n[0], -n[1] );
    return { std::tan( 0.5 * i ) * std::cos( node ), std::tan( 0.5 * i ) * std::sin( node ) };
}

// The share of a revolution's time the zone takes from the thrust: 1 - <zeta>, from the mass's rate with the thrust
// on throughout and no eclipses ((86): -( F / c ) sum_i w_i zeta_i).
double zone_share(
    const dyn::AveragedModel& m, const dyn::AveragedState< double >& x, const dyn::Costates< double >& l )
{
    const auto rates = dyn::averaged_rates( x, l, m, dyn::At< double >{ 0.0 } );
    return 1.0 + rates[5] * m.exhaust / m.thrust;
}

// The same share sharply: the time-weighted share of 10^6 points of the eccentric longitude where the thrust's line is
// within the zone (its argument (85) below 0).
double sharp_share(
    const dyn::AveragedModel& m, const dyn::AveragedState< double >& x, const dyn::Costates< double >& l )
{
    constexpr int n = 1'000'000;
    double inside = 0.0;
    double total = 0.0;
    for ( int j = 0; j < n; ++j )
    {
        const double big_f = 2.0 * std::numbers::pi * j / n;
        const double weight = 1.0 - x[1] * std::cos( big_f ) - x[2] * std::sin( big_f );
        const double longitude = dyn::true_longitude( x[1], x[2], big_f );
        total += weight;
        inside += dyn::exclusion_argument_at( x, l, longitude, m ) < 0.0 ? weight : 0.0;
    }
    return inside / total;
}

} // namespace

TEST_CASE( "The zone about the Sun's line averaged (spec 0028 test 68)", "[problem][transfer][zone]" )
{
    // A circle at 500 km under the tangential law, the Sun beta off its plane (the low-precision Sun at 2026-01-02):
    // the thrust's line within alpha = 10 deg of the Sun's line for ( 2 / pi ) acos( cos alpha / cos beta ) of the time
    // (twice a revolution, towards the Sun and away); the averaged share against it at 256 and 1024 points. As with the
    // shadow (test 59), near grazing (beta 9 deg, a degree inside) the share rises like a square root, which no smooth
    // zone follows closely; at 256 points the edge (1.4 deg wide) still takes thrust from an orbit 2 deg outside.
    const dyn::Costates< double > tangential{ 1.0, 0.0, 0.0, 0.0, 0.0 };
    dyn::AveragedModel m{ .mu = mu, .radius = radius, .thrust = thrust, .exhaust = exhaust };
    m.bodies = sun_place();
    m.sun_exclusion = 10.0 * deg;
    const auto place = dyn::detail::averaged_impl::places( m, 0.0 ).sun;
    const lunorbit::Vec3d sun{ place[0], place[1], place[2] };
    for ( const double beta : { 0.0, 5.0, 9.0, 12.0 } )
    {
        const auto [h, k] = plane_at( sun, beta * deg );
        dyn::AveragedState< double > x;
        x << radius + 500.0, 0.0, 0.0, h, k, mass;
        const double cosine = std::cos( 10.0 * deg ) / std::cos( beta * deg );
        const double exact = cosine < 1.0 ? 2.0 / std::numbers::pi * std::acos( cosine ) : 0.0;
        m.samples = 256;
        const double at_256 = zone_share( m, x, tangential );
        m.samples = 1024;
        const double at_1024 = zone_share( m, x, tangential );
        std::println(
            "68: a circle, beta {} deg: the share in the zone {:.5f} (the closed form), at 256 points {:.5f}, at 1024 "
            "{:.5f}",
            beta, exact, at_256, at_1024 );
        const bool grazing = std::fabs( beta - 10.0 ) < 2.0;
        CHECK( std::fabs( at_1024 - exact ) < ( grazing ? 5e-3 : 3e-4 ) );
        CHECK( std::fabs( at_256 - exact ) < ( grazing ? 5e-3 : 1.5e-2 ) );
    }
    // A GTO (e 0.73), its plane 3 deg from the Sun, its line of apsides across the Sun's projection on it (3 deg off),
    // so that the velocity at the perigee and the apogee, the law's fastest turns, lies near the Sun's line: the
    // average against the sharp share.
    const double rp = radius + 250.0;
    const double ra = radius + 35786.0;
    const double e = ( ra - rp ) / ( ra + rp );
    const auto [gh, gk] = plane_at( sun, 3.0 * deg );
    const double s2 = 1.0 + gh * gh + gk * gk;
    const auto f_axis = dyn::detail::averaged_impl::radial( gh, gk, s2, 1.0, 0.0 );
    const auto g_axis = dyn::detail::averaged_impl::radial( gh, gk, s2, 0.0, 1.0 );
    const lunorbit::Vec3d fa{ f_axis[0], f_axis[1], f_axis[2] };
    const lunorbit::Vec3d ga{ g_axis[0], g_axis[1], g_axis[2] };
    const double towards = std::atan2( sun.dot( ga ), sun.dot( fa ) );
    const double perigee = towards + 93.0 * deg;
    dyn::AveragedState< double > gto;
    gto << 0.5 * ( rp + ra ) * ( 1.0 - e * e ), e * std::cos( perigee ), e * std::sin( perigee ), gh, gk, 1000.0;
    for ( const int samples : { 256, 1024, 4096 } )
    {
        m.samples = samples;
        const double averaged_share = zone_share( m, gto, tangential );
        const double sharp = sharp_share( m, gto, tangential );
        std::println(
            "68: the GTO at {} points: the share in the zone {:.5f}, sharply {:.5f}", samples, averaged_share, sharp );
        CHECK( std::fabs( averaged_share - sharp ) < ( samples >= 1024 ? 5e-4 : 5e-3 ) );
    }
}

TEST_CASE(
    "The partials with the zone about the Sun's line (spec 0028 test 69)", "[problem][transfer][zone][regression]" )
{
    // Test 60's two phases with the zone in place of the eclipses, 40 deg wide so that the tangential law (the Sun 27
    // deg from the plane) passes through it twice a revolution: test 33's measure.
    auto s = circle_to_circle( 500.0, 53.0 * deg, 1000.0, 53.5 * deg, earth_j2, 3 );
    s.model.bodies = sun_place();
    s.model.sun_exclusion = 40.0 * deg;
    const dyn::Costates< double > up{ 1.0, 0.0, 0.0, 0.1, 0.1 };
    pr::PhaseSetup first{
        .model = s.model, .nodes = 3, .intervals = 4, .guess_nodes = { up, up, up }, .guess_duration = 10.0 * 86400.0
    };
    pr::PhaseSetup second = first;
    second.guess_duration = 15.0 * 86400.0;
    const pr::PhasedSetup two{ .x0 = s.x0, .target = s.target, .phases = { first, second } };
    const auto data = pr::detail::phases_impl::phased_of( two );
    REQUIRE( data );
    const auto z = pr::detail::phases_impl::start( **data );
    REQUIRE( z );
    const pr::SparseProblem p = pr::phased_problem( *data );
    const auto [all_j, all_w] = problem_partials( p, *z, 69 );
    const auto [time_j, time_w] = column_partials( p, *z, ( **data ).durations() );
    std::println(
        "69: two phases with the zone: the Jacobian {:.1e}, the Hessian {:.1e} (test 33's measure); the durations' "
        "columns {:.1e} and rows {:.1e} of their own size",
        all_j, all_w, time_j, time_w );
    CHECK( all_j < 1e-6 );
    CHECK( all_w < 1e-5 );
    CHECK( time_j < 1e-5 );
    CHECK( time_w < 1e-4 );
    // The fraction's switch in the time available (86): with a fraction below one too.
    s.model.fraction = 0.8;
    first.model = s.model;
    second.model = s.model;
    const pr::PhasedSetup switched{ .x0 = s.x0, .target = s.target, .phases = { first, second } };
    const auto data2 = pr::detail::phases_impl::phased_of( switched );
    REQUIRE( data2 );
    const auto z2 = pr::detail::phases_impl::start( **data2 );
    REQUIRE( z2 );
    const auto [switched_j, switched_w] = problem_partials( pr::phased_problem( *data2 ), *z2, 70 );
    std::println( "69: with a fraction 0.8 too: the Jacobian {:.1e}, the Hessian {:.1e}", switched_j, switched_w );
    CHECK( switched_j < 1e-6 );
    CHECK( switched_w < 1e-5 );
}

namespace
{

// The share of the transfer's time (a mean over its points' revolutions) a model's zone takes from a design's law.
std::pair< double, double > zone_share_of( const dyn::AveragedModel& model, const pr::CollocationResult& r )
{
    double share = 0.0;
    double worst = 0.0;
    for ( std::size_t k = 0; k < r.states.size(); ++k )
    {
        const double sk = static_cast< double >( k ) / static_cast< double >( r.states.size() - 1 );
        const auto nodes = static_cast< double >( r.nodes.size() - 1 );
        const auto j = std::min( static_cast< std::size_t >( sk * nodes ), r.nodes.size() - 2 );
        const double theta = sk * nodes - static_cast< double >( j );
        const dyn::Costates< double > l = ( 1.0 - theta ) * r.nodes[j] + theta * r.nodes[j + 1];
        dyn::AveragedModel at = model;
        at.bodies.epoch += sk * r.outcome.duration;
        const double here = zone_share( at, r.states[k], l );
        share += here / static_cast< double >( r.states.size() );
        worst = std::max( worst, here );
    }
    return { share, worst };
}

} // namespace

TEST_CASE(
    "GTO to GEO with the zone about the Sun's line (spec 0028 test 70)", "[problem][transfer][zone][regression]" )
{
    // Test 23's GTO to GEO from 2026-01-02 with the engine off within 10 deg of the Sun's line, 512 points a
    // revolution: converged and longer than without the zone. The design steers its law off the Sun's line where that
    // costs less than coasting: the zone takes less of the time from its law than it would from the law designed
    // without it. The law flown in the average (law_end) has the zone; the flight in dynamics refuses it (87).
    auto s = gto_to_geo( {} );
    s.model.samples = 512;
    s.model.bodies = sun_place();
    const auto without = pr::collocated_transfer( pr::CollocationSetup{ .transfer = s, .intervals = 36 } );
    REQUIRE( without );
    s.model.sun_exclusion = 10.0 * deg;
    const auto clock = std::chrono::steady_clock::now();
    const auto with = pr::collocated_transfer( pr::CollocationSetup{ .transfer = s, .intervals = 36 } );
    const double seconds = std::chrono::duration< double >( std::chrono::steady_clock::now() - clock ).count();
    INFO( ( with ? std::string{} : with.error().message ) );
    REQUIRE( with );
    CHECK( with->sqp.converged );
    const auto [share, worst] = zone_share_of( s.model, *with );
    const auto [share_without, worst_without] = zone_share_of( s.model, *without );
    const auto flown = pr::law_end( s, with->nodes, with->outcome.duration );
    REQUIRE( flown );
    const double miss = ( semi_major_axis( *flown ) - semi_major_axis( with->outcome.end ) ) * 1e3;
    std::println(
        "70: GTO to GEO with the zone: {:.4f} days against {:.4f} without (+{:.1f} min), {} iterations, {:.1f} s; the "
        "zone takes {:.5f} of the time from its law ({:.4f} of a revolution at most), {:.5f} from the law designed "
        "without it ({:.4f}); the law flown misses a by {:.3g} m",
        with->outcome.duration / 86400.0, without->outcome.duration / 86400.0,
        ( with->outcome.duration - without->outcome.duration ) / 60.0, with->sqp.iterations, seconds, share, worst,
        share_without, worst_without, miss );
    CHECK( with->outcome.duration > without->outcome.duration );
    CHECK( share_without > 1e-3 );
    CHECK( share < share_without );
    CHECK( std::fabs( miss ) < 1e3 );
    // The flight in dynamics refuses the zone (87).
    const auto start = dyn::coasting_state(
        j2_model().dynamics(), flight_start(), lunorbit::Vec< double, 5 >{ s.x0.head< 5 >() }, 0.0, mu );
    REQUIRE( start );
    CHECK( !pr::flown_transfer(
        j2_model().dynamics(), s, with->nodes, with->outcome.duration, flight_start(), start->x ) );
}

namespace
{

// The Sun's direction at the flights' start (sun_place's epoch), in the transfer's frame (ICRF's axes here).
lunorbit::Vec3d sun_direction()
{
    const lunorbit::Vec3d sun = dyn::low_precision_sun( sun_place().epoch / ( 86400.0 * 36525.0 ) );
    return sun / sun.norm();
}

// (88): the largest alignment over a point's samples, as the aggregate with a rho so large that its margin vanishes.
double largest_alignment(
    const dyn::AveragedState< double >& x, const dyn::Costates< double >& l, const dyn::AveragedModel& m,
    bool switched )
{
    return dyn::sun_alignment( x, l, m, m.fraction, switched, dyn::At< double >{ 0.0 }, 1e9 );
}

// The least angle between the thrust's line and the Sun's over every point of a design [rad] (each point's revolution
// at its time; the costates linear between the nodes).
double least_sun_angle( const dyn::AveragedModel& model, const pr::CollocationResult& r )
{
    double least = std::numbers::pi;
    for ( std::size_t k = 0; k < r.states.size(); ++k )
    {
        const double sk = static_cast< double >( k ) / static_cast< double >( r.states.size() - 1 );
        const auto nodes = static_cast< double >( r.nodes.size() - 1 );
        const auto j = std::min( static_cast< std::size_t >( sk * nodes ), r.nodes.size() - 2 );
        const double theta = sk * nodes - static_cast< double >( j );
        const dyn::Costates< double > l = ( 1.0 - theta ) * r.nodes[j] + theta * r.nodes[j + 1];
        dyn::AveragedModel at = model;
        at.bodies.epoch += sk * r.outcome.duration;
        const double c = largest_alignment( r.states[k], l, at, at.fraction < 1.0 );
        least = std::min( least, std::acos( std::sqrt( std::clamp( c, 0.0, 1.0 ) ) ) );
    }
    return least;
}

} // namespace

TEST_CASE(
    "The Sun's line as a path constraint: the aggregate and the partials (spec 0028 test 71)",
    "[problem][transfer][sun]" )
{
    // (89): on a GTO at 80 % with eclipses, the aggregate at the default margin lies between the samples' largest
    // alignment and that plus ( ln N ) / rho.
    dyn::AveragedModel m{ .mu = mu,
                          .j2 = earth_j2,
                          .radius = radius,
                          .thrust = 3e-4,
                          .exhaust = 9.80665e-3 * 1600.0,
                          .samples = 256,
                          .fraction = 0.8 };
    m.bodies = sun_place();
    m.eclipses = true;
    const dyn::AveragedState< double > x =
        averaged( 0.5 * ( 2.0 * radius + 250.0 + 35786.0 ), 0.73, 6.0 * deg, 0.3, 178.0 * deg, 1000.0 );
    const dyn::Costates< double > l{ 1.0, 0.2, -0.1, 0.05, 0.02 };
    const double rho = dyn::sun_alignment_rho( m.samples, 10.0 * deg, 0.5 * deg );
    const double g = dyn::sun_alignment( x, l, m, m.fraction, true, dyn::At< double >{ 0.0 }, rho );
    const double largest = largest_alignment( x, l, m, true );
    std::println(
        "71: the aggregate {:.6f} over the samples' largest {:.6f} by {:.2e} (at most ln N / rho = {:.2e}, rho {:.0f})",
        g, largest, g - largest, std::log( 256.0 ) / rho, rho );
    CHECK( g >= largest - 1e-12 );
    CHECK( g - largest <= std::log( 256.0 ) / rho + 1e-12 );
    // (90): the rows' Jacobian and the Lagrangian's Hessian against central differences at GTO to GEO's first guess,
    // the line held 10 deg off the Sun's (a 5 deg margin, rho 186). On throughout: test 33's measure. With the thrust
    // switched (a fraction 0.8): near GEO's small inclination the switch's score cos^2( L - node ) turns fast with h
    // and k, and a step of 1e-6 cannot follow it (on one entry the partial -7.710012, the differences -7.711040 at
    // 1e-6, -7.7100124 at 1e-8 and 1e-9), so the step is 1e-8. With the engine off in the shadow too, whose edges the
    // interior rows read through the rates: at 1e-8 too, no worse than the problem without the constraint. A short
    // mesh (4 law nodes, 3 intervals: every kind of row and column, a sixth of the unknowns of 10 nodes and 9
    // intervals, which took a minute here and six under the thread sanitizer).
    const auto measured = []( const pr::TransferSetup& setup, double relative )
    {
        const auto st =
            pr::collocation_start( pr::CollocationSetup{ .transfer = setup, .intervals = 3, .threads = 8 } );
        REQUIRE( st );
        return problem_partials( pr::collocation_problem( st->data ), st->z, 71, relative );
    };
    auto s = gto_to_geo(
        { pr::PathConstraint{ .function = pr::PathFunction::SunAngle, .min = 10.0 * deg, .margin = 5.0 * deg } } );
    s.model.bodies = sun_place();
    s.nodes = 4;
    const auto [on_j, on_w] = measured( s, 1e-6 );
    s.model.fraction = 0.8;
    const auto [switched_j, switched_w] = measured( s, 1e-8 );
    s.model.eclipses = true;
    auto bare = s;
    bare.path.clear();
    const auto [shaded_j, shaded_w] = measured( s, 1e-8 );
    const auto [bare_j, bare_w] = measured( bare, 1e-8 );
    std::println(
        "71: the partials with the Sun's line: on throughout the Jacobian {:.1e}, the Hessian {:.1e}; switched {:.1e}, "
        "{:.1e}; with eclipses too {:.1e}, {:.1e} (without the constraint {:.1e}, {:.1e})",
        on_j, on_w, switched_j, switched_w, shaded_j, shaded_w, bare_j, bare_w );
    CHECK( on_j < 1e-7 );
    CHECK( on_w < 1e-7 );
    CHECK( switched_j < 1e-6 );
    CHECK( switched_w < 1e-5 );
    CHECK( shaded_j < 3.0 * bare_j + 1e-7 ); // both the differences' noise at a step of 1e-8
    CHECK( shaded_w < 3.0 * bare_w + 1e-6 );
    // A min alone, within ( 0, pi / 2 ).
    CHECK( !pr::path_range( pr::PathConstraint{ .function = pr::PathFunction::SunAngle, .max = 0.1 }, 1.0 ) );
    CHECK( !pr::path_range( pr::PathConstraint{ .function = pr::PathFunction::SunAngle, .min = 2.0 }, 1.0 ) );
}

TEST_CASE(
    "The Sun's line held off a circle's plane-crossing thrust (spec 0028 test 72)",
    "[problem][transfer][sun][regression]" )
{
    // The simple raise (500 to 1000 km at 53 deg) with its node set so that the Sun lies 3 deg off the plane: the
    // tangential law's line meets the Sun's twice a revolution. With the line held 10 deg off it the design tilts its
    // thrust out of the plane where it passes the Sun: converged, every point's line at least 10 deg off the Sun's at
    // every sample (the aggregate lies above the largest alignment); its cost against the coast form (85) and against
    // no zone recorded.
    const lunorbit::Vec3d sun = sun_direction();
    const double i = 53.0 * deg;
    double node = 0.0;
    double best = 1.0;
    for ( int n = 0; n < 36000; ++n )
    {
        const double o = 0.01 * deg * n;
        const lunorbit::Vec3d normal{ std::sin( i ) * std::sin( o ), -std::sin( i ) * std::cos( o ), std::cos( i ) };
        const double off = std::fabs( std::asin( normal.dot( sun ) ) - 3.0 * deg );
        if ( off < best )
        {
            best = off;
            node = o;
        }
    }
    auto s = circle_to_circle( 500.0, i, 1000.0, i, earth_j2, 6 );
    s.model.samples = 128; // 256 until 2026-12-12 (the full gate's time): 23 iterations and 32 s against 36 and 21 s
    s.model.bodies = sun_place();
    s.x0 = averaged( radius + 500.0, 0.0, i, node, 0.0, mass );
    const auto plain = pr::collocated_transfer( pr::CollocationSetup{ .transfer = s, .intervals = 30 } );
    REQUIRE( plain );
    pr::TransferSetup held = s;
    held.path = { pr::PathConstraint{ .function = pr::PathFunction::SunAngle, .min = 10.0 * deg } };
    const auto clock = std::chrono::steady_clock::now();
    const auto with = pr::collocated_transfer( pr::CollocationSetup{ .transfer = held, .intervals = 30 } );
    const double seconds = std::chrono::duration< double >( std::chrono::steady_clock::now() - clock ).count();
    INFO( ( with ? std::string{} : with.error().message ) );
    REQUIRE( with );
    pr::TransferSetup coasting = s;
    coasting.model.sun_exclusion = 10.0 * deg;
    coasting.model.samples = 1024;
    const auto coast = pr::collocated_transfer( pr::CollocationSetup{ .transfer = coasting, .intervals = 30 } );
    REQUIRE( coast );
    const double least = least_sun_angle( s.model, *with );
    const double least_plain = least_sun_angle( s.model, *plain );
    std::println(
        "72: the Sun {:.2f} deg off the plane: no zone {:.4f} days (its line {:.2f} deg off the Sun's at least); the "
        "line held 10 deg off {:.4f} days, {} iterations, {:.1f} s, its least {:.2f} deg, the excursion between points "
        "{:.2e} rad; the coast form {:.4f} days",
        3.0, plain->outcome.duration / 86400.0, least_plain / deg, with->outcome.duration / 86400.0,
        with->sqp.iterations, seconds, least / deg, with->path_excursions.front(), coast->outcome.duration / 86400.0 );
    CHECK( with->sqp.converged );
    CHECK( least_plain < 5.0 * deg );
    CHECK( least >= 10.0 * deg - 1e-6 );
    CHECK( with->outcome.duration >= plain->outcome.duration );
}

TEST_CASE( "GTO to GEO with the Sun's line held off (spec 0028 test 73)", "[problem][transfer][sun][regression]" )
{
    // Test 70's case with the line held 10 deg off the Sun's in place of the coasting zone, the interior rows too: the
    // law needs nodes to turn its near-radial stretch around the Sun's line near day 38 (10 nodes stall; 19 take 169
    // iterations, 25 63), so 37 nodes at 36 intervals (72 until 2026-12-12, the full gate's time: 33 iterations and
    // 112 s against 45 and 73 s), warm from the design without the constraint: converged, the line at least 10 deg off
    // at every point's samples, its excursion between the interior places recorded, and the law flown in dynamics (the
    // zone's flight was refused, (87)).
    auto s = gto_to_geo( {} );
    s.nodes = 37;
    s.model.samples = 256;
    s.model.bodies = sun_place();
    const auto without = pr::collocated_transfer( pr::CollocationSetup{ .transfer = s, .intervals = 36 } );
    REQUIRE( without );
    s.path = { pr::PathConstraint{ .function = pr::PathFunction::SunAngle, .min = 10.0 * deg } };
    const auto clock = std::chrono::steady_clock::now();
    const auto with = pr::collocated_transfer(
        pr::CollocationSetup{ .transfer = s,
                              .intervals = 36,
                              .guess_nodes = without->nodes,
                              .guess_duration = without->outcome.duration } );
    const double seconds = std::chrono::duration< double >( std::chrono::steady_clock::now() - clock ).count();
    INFO( ( with ? std::string{} : with.error().message ) );
    REQUIRE( with );
    CHECK( with->sqp.converged );
    const double least = least_sun_angle( s.model, *with );
    const auto start = dyn::coasting_state(
        j2_model().dynamics(), flight_start(), lunorbit::Vec< double, 5 >{ s.x0.head< 5 >() }, 0.0, mu );
    REQUIRE( start );
    const auto flight =
        pr::flown_transfer( j2_model().dynamics(), s, with->nodes, with->outcome.duration, flight_start(), start->x );
    INFO( ( flight ? std::string{} : flight.error().message ) );
    REQUIRE( flight );
    const auto reached = dyn::coasting_mean( j2_model().dynamics(), flight->end_epoch, flight->end, mu );
    REQUIRE( reached );
    dyn::AveragedState< double > end = with->outcome.end;
    end.head< 5 >() = reached->elements;
    const double miss = ( semi_major_axis( end ) - semi_major_axis( with->outcome.end ) ) * 1e3;
    std::println(
        "73: GTO to GEO with the line held 10 deg off the Sun's (37 nodes, 36 intervals): {:.4f} days against {:.4f} "
        "without (+{:.1f} min), {} iterations, {:.1f} s; its least angle at the points {:.2f} deg (without the "
        "constraint {:.2f}), between the interior places {:.2f} deg less at worst; flown in J2, a {:.3g} m off the "
        "design at the arrival",
        with->outcome.duration / 86400.0, without->outcome.duration / 86400.0,
        ( with->outcome.duration - without->outcome.duration ) / 60.0, with->sqp.iterations, seconds, least / deg,
        least_sun_angle( s.model, *without ) / deg, with->path_excursions.front() / deg, miss );
    CHECK( least >= 10.0 * deg - 1e-6 );
    CHECK( with->outcome.duration >= without->outcome.duration );
}

TEST_CASE( "Path constraints at places of their own: the partials (spec 0028 test 74)", "[problem][transfer][path]" )
{
    // (91): at GTO to GEO's first guess on 9 intervals, a perigee's floor and the Sun's line held at the same shares:
    // the start (the floor's dropped: a function of the state at the given start), a midpoint (1 / 18), places inside
    // intervals (0.13, 0.77), a mesh point (0.5) and the end. The rows where they belong, named by their function, and
    // the Jacobian and the Lagrangian's Hessian against central differences as tests 67 and 71.
    const std::vector< double > shares{ 0.77, 0.0, 1.0 / 18.0, 0.13, 0.5, 1.0, 0.13 }; // unsorted, a repeat
    auto s = gto_to_geo(
        { pr::PathConstraint{ .function = pr::PathFunction::PerigeeRadius, .min = radius + 100.0, .places = shares },
          pr::PathConstraint{
              .function = pr::PathFunction::SunAngle, .min = 10.0 * deg, .margin = 5.0 * deg, .places = shares } } );
    s.model.bodies = sun_place();
    const auto st = pr::collocation_start( pr::CollocationSetup{ .transfer = s, .intervals = 9, .threads = 8 } );
    REQUIRE( st );
    const auto problem = pr::collocation_problem( st->data );
    std::vector< std::string > rows;
    for ( const auto& c : problem.constraints )
    {
        if ( c.name.starts_with( "path." ) )
        {
            rows.push_back( c.name );
        }
    }
    const std::vector< std::string > expected{
        "path.perigee_radius[1]", "path.perigee_radius[9]", "path.perigee_radius[18]", "path.sun_angle[0]",
        "path.sun_angle[1]",      "path.sun_angle[9]",      "path.sun_angle[18]",
    };
    REQUIRE( rows.size() == expected.size() + 4 );
    for ( std::size_t r = 0; r < expected.size(); ++r )
    {
        CHECK( rows[r] == expected[r] );
    }
    CHECK( rows[7].starts_with( "path.perigee_radius[1+" ) ); // 0.13 * 9 = 1.17
    CHECK( rows[8].starts_with( "path.perigee_radius[6+" ) ); // 0.77 * 9 = 6.93
    CHECK( rows[9].starts_with( "path.sun_angle[1+" ) );
    CHECK( rows[10].starts_with( "path.sun_angle[6+" ) );
    const auto [jacobian, hessian] = problem_partials( problem, st->z, 74 );
    std::println(
        "74: the partials with places of their own: the Jacobian within {:.1e}, the Hessian {:.1e}", jacobian,
        hessian );
    CHECK( jacobian < 1e-7 );
    CHECK( hessian < 1e-7 );
    // A place outside the transfer's time is refused.
    auto outside = gto_to_geo(
        { pr::PathConstraint{
            .function = pr::PathFunction::PerigeeRadius, .min = radius + 100.0, .places = { 1.5 } } } );
    CHECK( !pr::collocation_start( pr::CollocationSetup{ .transfer = outside, .intervals = 9 } ) );
}

TEST_CASE( "The Sun's default layout given as places (spec 0028 test 75)", "[problem][transfer][path][sun]" )
{
    // (91): the Sun's line at every point's share and at (90)'s six places a interval, on 8 intervals (shares exact in
    // binary): the same rows in the same order, the same first guess, values, Jacobian and Hessian, to the bit.
    auto s = gto_to_geo( { pr::PathConstraint{ .function = pr::PathFunction::SunAngle, .min = 10.0 * deg } } );
    s.nodes = 5;
    s.model.bodies = sun_place();
    s.model.fraction = 0.8;
    auto placed = s;
    constexpr std::size_t intervals = 8;
    for ( std::size_t sixteenth = 0; sixteenth <= 16 * intervals; ++sixteenth )
    {
        if ( sixteenth % 2 == 0 ) // the points (every eighth of an interval) and the six
        {
            placed.path.front().places.push_back(
                static_cast< double >( sixteenth ) / static_cast< double >( 16 * intervals ) );
        }
    }
    const auto a = pr::collocation_start( pr::CollocationSetup{ .transfer = s, .intervals = intervals } );
    const auto b = pr::collocation_start( pr::CollocationSetup{ .transfer = placed, .intervals = intervals } );
    REQUIRE( a );
    REQUIRE( b );
    REQUIRE( a->z.size() == b->z.size() );
    CHECK( a->z == b->z );
    const auto pa = pr::collocation_problem( a->data );
    const auto pb = pr::collocation_problem( b->data );
    REQUIRE( pa.constraints.size() == pb.constraints.size() );
    for ( std::size_t r = 0; r < pa.constraints.size(); ++r )
    {
        INFO( pa.constraints[r].name );
        CHECK( pa.constraints[r].name == pb.constraints[r].name );
    }
    const auto ea = pa.derivatives( a->z );
    const auto eb = pb.derivatives( b->z );
    REQUIRE( ea );
    REQUIRE( eb );
    CHECK( ea->g == eb->g );
    CHECK( ( Eigen::MatrixXd( ea->jacobian ) - Eigen::MatrixXd( eb->jacobian ) ).cwiseAbs().maxCoeff() == 0.0 );
    const Eigen::VectorXd y = Eigen::VectorXd::LinSpaced( ea->g.size(), -1.0, 1.0 );
    const auto ha = pa.hessian( a->z, 1.0, y );
    const auto hb = pb.hessian( b->z, 1.0, y );
    REQUIRE( ha );
    REQUIRE( hb );
    CHECK( ( Eigen::MatrixXd( *ha ) - Eigen::MatrixXd( *hb ) ).cwiseAbs().maxCoeff() == 0.0 );
}

TEST_CASE( "Places refined where a ceiling is left between them (spec 0028 test 76)", "[problem][transfer][path]" )
{
    // (92): GTO to GEO's apogee held 3500 km below the highest the free design reaches (test 66's ceiling), on 18
    // intervals: at every point (82), and at the node intervals' ends alone (10 places) refined in rounds. The rounds
    // add places where the apogee rises above the ceiling between them until none is left beyond the row's tolerance
    // at the sixteenths; the transcription's unknowns as many; the optimum close to the points' (more places where it
    // binds, fewer where it does not).
    const auto solve = []( const pr::CollocationSetup& setup )
    {
        auto r = pr::collocated_transfer( setup );
        INFO( ( r ? std::string{} : r.error().message ) );
        REQUIRE( r );
        CHECK( r->sqp.converged );
        return std::move( *r );
    };
    const auto free = solve( pr::CollocationSetup{ .transfer = gto_to_geo( {} ), .intervals = 18, .threads = 8 } );
    const double ceiling = radii_reached( free ).second - 3500.0;
    const auto at_points = solve(
        pr::CollocationSetup{
            .transfer =
                gto_to_geo( { pr::PathConstraint{ .function = pr::PathFunction::ApogeeRadius, .max = ceiling } } ),
            .intervals = 18,
            .threads = 8 } );
    std::vector< double > ends;
    for ( int j = 0; j <= 9; ++j )
    {
        ends.push_back( j / 9.0 );
    }
    const auto clock = std::chrono::steady_clock::now();
    const auto refined = solve(
        pr::CollocationSetup{
            .transfer = gto_to_geo(
                { pr::PathConstraint{ .function = pr::PathFunction::ApogeeRadius, .max = ceiling, .places = ends } } ),
            .intervals = 18,
            .threads = 8,
            .place_rounds = 6 } );
    const double seconds = std::chrono::duration< double >( std::chrono::steady_clock::now() - clock ).count();
    REQUIRE( refined.places.size() == 1 );
    std::println(
        "76: the apogee held below {:.1f} km: at every point (37) {:.6f} days, {} iterations, {:.3g} km above it "
        "between them; at 10 places refined in {} rounds to {} places, {:.6f} days ({:+.2e}), {} iterations, {:.2f} "
        "s, {:.3g} km above it between them",
        ceiling - radius, at_points.outcome.duration / 86400.0, at_points.sqp.iterations,
        at_points.path_excursions.front(), refined.place_rounds, refined.places.front().size(),
        refined.outcome.duration / 86400.0,
        ( refined.outcome.duration - at_points.outcome.duration ) / at_points.outcome.duration, refined.sqp.iterations,
        seconds, refined.path_excursions.front() );
    CHECK( refined.place_rounds > 0 );
    CHECK( refined.place_rounds < 6 ); // ended by a round that added none
    CHECK( refined.places.front().size() > ends.size() );
    // The transcription's unknowns as many: a slack a place (the start's dropped, as point 0's).
    CHECK(
        refined.sqp.z.size() - static_cast< Eigen::Index >( refined.places.front().size() ) ==
        at_points.sqp.z.size() - 37 );
    CHECK( refined.path_excursions.front() < 2e-3 ); // the row's tolerance, 1 m, at the sixteenths
    CHECK( std::fabs( refined.outcome.duration - at_points.outcome.duration ) < 1e-3 * at_points.outcome.duration );
}

TEST_CASE( "Lifted places: the rows and their partials (spec 0029 test 19)", "[problem][transfer][lifted]" )
{
    // Spec 0029 (35): GTO to GEO's first guess on 9 intervals with places lifted inside intervals (0.13, 0.77), at a
    // midpoint (1 / 18) and at a mesh point (0.5): the thrust on throughout, and switched with a free fraction a node
    // (a given arrival). The transcription's unknowns as without the lifts, the lifts their interpolants (the rows
    // zero), named, and the Jacobian and the Lagrangian's Hessian against central differences.
    const std::vector< double > shares{ 0.13, 0.77, 1.0 / 18.0, 0.5 };
    const auto on = gto_to_geo( {} );
    const auto fastest = pr::collocation_start( pr::CollocationSetup{ .transfer = on, .intervals = 9 } );
    REQUIRE( fastest );
    auto switched = on;
    switched.duration = 1.2 * fastest->z[fastest->data->duration()];
    switched.fraction = pr::FractionForm::PerNode;
    // The coasts where the thrust is least effective: at the nodes, towards the equator, the switch is too stiff for
    // differences (spec 0029 test 13).
    switched.model.placement = lunorbit::dynamics::Placement::Effectivity;
    for ( const auto& [name, transfer] :
          { std::pair{ "on throughout", on }, std::pair{ "a free fraction", switched } } )
    {
        INFO( name );
        const pr::CollocationSetup plain{ .transfer = transfer, .intervals = 9, .threads = 8 };
        pr::CollocationSetup lifted = plain;
        lifted.lifted = shares;
        const auto a = pr::collocation_start( plain );
        const auto b = pr::collocation_start( lifted );
        REQUIRE( a );
        REQUIRE( b );
        const auto& d = *b->data;
        REQUIRE( d.lifts.size() == 4 );
        CHECK( d.lift_width() == ( transfer.fraction == pr::FractionForm::Given ? 10U : 11U ) );
        CHECK( ( !d.lifts[0].at_point() && d.lifts[0].interval == 1 && std::fabs( d.lifts[0].tau - 0.17 ) < 1e-12 ) );
        CHECK( ( !d.lifts[1].at_point() && d.lifts[1].interval == 6 ) );
        CHECK( ( d.lifts[2].at_point() && d.lifts[2].point == 1 ) );
        CHECK( ( d.lifts[3].at_point() && d.lifts[3].point == 9 ) );
        REQUIRE( b->z.size() == a->z.size() + d.lifted() );
        CHECK( b->z.head( a->z.size() ) == a->z );
        const auto problem = pr::collocation_problem( b->data );
        CHECK( problem.variables[static_cast< std::size_t >( d.lift( 1 ) + 5 )].name == "lift[1].lambda.p" );
        CHECK( problem.constraints[static_cast< std::size_t >( d.lift_row( 3 ) )].name == "lift[3].p" );
        const auto g = problem.values( b->z );
        REQUIRE( g );
        CHECK( g->segment( d.lift_row( 0 ), d.lifted() ).cwiseAbs().maxCoeff() == 0.0 );
        const auto [jacobian, hessian] = problem_partials( problem, b->z, 19 );
        std::println(
            "0029 test 19, {}: the lifted rows' partials: the Jacobian within {:.1e}, the Hessian {:.1e}", name,
            jacobian, hessian );
        CHECK( jacobian < 1e-7 );
        CHECK( hessian < 1e-7 );
    }
    // A share outside the transfer's time is refused.
    CHECK( !pr::collocation_start( pr::CollocationSetup{ .transfer = on, .intervals = 9, .lifted = { -0.1 } } ) );
}

// Spec 0041 test 14 (revision 6): a spiral down that turns its plane, from where the analysis's capture ended (5 760
// km, 6.8 deg from the Moon's equator) to a 100 km polar circle at 0.39 mm/s^2, the Moon's J2 alone. (15)'s first guess
// flown in the average ends near the target (Edelbaum's, which climbs first, took p through the Moon until the steps
// ran out), and the design converges; a spiral down that keeps its plane takes Edelbaum's guess to the bit (16).
TEST_CASE( "A spiral down that turns its plane (spec 0041 test 14)", "[problem][transfer]" )
{
    constexpr double gm_moon = 4902.800118;
    const double t = std::tan( 6.766 * deg / 2.0 );
    const double node = 292.8 * deg;
    pr::TransferSetup s{ .model = { .mu = gm_moon,
                                    .j2 = 2.0321e-4,
                                    .radius = 1738.0,
                                    .thrust = 2.942e-4,
                                    .exhaust = 9.80665e-3 * 1600.0,
                                    .samples = 64 },
                         .target = { .a = 1837.4, .i = 90.0 * deg },
                         .gauge = -1.0 };
    s.x0 << 5760.28, 0.0, 0.0, t * std::cos( node ), t * std::sin( node ), 759.8;
    const auto law_of = [&]( const pr::TransferSetup& setup, const Eigen::VectorXd& z )
    {
        std::vector< dyn::Costates< double > > nodes;
        for ( std::size_t j = 0; j < setup.nodes; ++j )
        {
            const auto at = static_cast< Eigen::Index >( 4 * j );
            dyn::Costates< double > c;
            c << setup.gauge, z[at], z[at + 1], z[at + 2], z[at + 3];
            nodes.push_back( c );
        }
        return nodes;
    };
    const Eigen::VectorXd z = pr::transfer_guess( s );
    const double duration = z[z.size() - 1];
    const auto end = pr::law_end( s, law_of( s, z ), duration );
    INFO( ( end ? std::string{} : end.error().message ) );
    REQUIRE( end );
    std::println(
        "the guess: {:.2f} days; a {:.1f} km, i {:.2f} deg at its end", duration / 86400.0, semi_major_axis( *end ),
        inclination( *end ) / deg );
    CHECK( std::fabs( semi_major_axis( *end ) - s.target.a ) < 0.02 * s.target.a );
    CHECK( std::fabs( inclination( *end ) - s.target.i ) < 2.0 * deg );
    collocated( s, 36, "a spiral down turning its plane by 83 deg" );

    // (16): the plane kept, Edelbaum's guess to the bit.
    pr::TransferSetup flat = s;
    flat.target.i = inclination( s.x0 );
    const Eigen::VectorXd kept = pr::transfer_guess( flat );
    const auto e = pr::edelbaum( gm_moon, s.x0[0], flat.target.a, 0.0 );
    const double size = 4.0 * std::tan( e.yaw ) / ( 1.0 + t * t ) * flat.gauge;
    CHECK( kept[2] == size * std::cos( std::atan2( s.x0[4], s.x0[3] ) ) );
    CHECK( kept[3] == size * std::sin( std::atan2( s.x0[4], s.x0[3] ) ) );
    const double thrusting =
        s.x0[5] * s.model.exhaust * ( 1.0 - std::exp( -e.delta_v / s.model.exhaust ) ) / s.model.thrust;
    CHECK( kept[kept.size() - 1] == thrusting );
}

} // namespace lunorbit_unity_id
