// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Analytical mean elements (spec 0021, increment 1, test 3 and the J2 part of test 4): the mean argument of
// latitude against Kepler's equation in classical elements and its inverse through e = 0; on a day of a J2 orbit,
// the Eckstein-Ustinov mean elements constant (a, i, |e|) or linear in time (the node, lambda); the round trip
// mean -> osculating -> mean; the partials against central differences; the analytical mean against the numerical
// average over each nodal period.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <print>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/eckstein_ustinov.hpp"
#include "lunorbit/dynamics/elements.hpp"
#include "lunorbit/dynamics/host/integrate.hpp"
#include "lunorbit/dynamics/host/mean_elements.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/host/ad.hpp"
#include "lunorbit/time_frames/duration.hpp"

#include "slice_support.hpp"

namespace lunorbit_unity_id
{

namespace
{

namespace dyn = lunorbit::dynamics;
using lunorbit::Crossing;
using lunorbit::Vec;
using lunorbit::Vec6d;
using lunorbit::dynamics::test::slice_data;
using lunorbit::dynamics::test::Tdb;
using namespace lunorbit::time_frames::literals;

constexpr double pi = std::numbers::pi;

double angle_between( double a, double b )
{
    return std::remainder( a - b, 2.0 * pi );
}

template< class T >
Vec< T, 6 > as_vector( const dyn::NonsingularElements< T >& el )
{
    return Vec< T, 6 >{ el.a, el.ex, el.ey, el.i, el.raan, el.lambda };
}

// The largest residual of a straight line fitted by least squares to ( t, y ).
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

// An angle sampled in time, made continuous (no jumps of a turn).
std::vector< double > unwrapped( const std::vector< double >& angles )
{
    std::vector< double > out{ angles.front() };
    for ( std::size_t k = 1; k < angles.size(); ++k )
    {
        out.push_back( out.back() + angle_between( angles[k], angles[k - 1] ) );
    }
    return out;
}

} // namespace

TEST_CASE( "Eckstein-Ustinov: the mean argument of latitude and back (spec 0021 (5e), (5f))", "[elements][analytical]" )
{
    for ( const double e : { 0.0, 1e-8, 0.001, 0.01, 0.05, 0.1 } )
    {
        for ( const double omega : { 0.0, 0.7, 2.5, -1.9 } )
        {
            for ( const double nu : { 0.0, 0.4, 1.6, 3.1, -2.2 } )
            {
                // Kepler's equation in classical elements: lambda = omega + M.
                const double ecc = 2.0 * std::atan( std::sqrt( ( 1.0 - e ) / ( 1.0 + e ) ) * std::tan( nu / 2.0 ) );
                const double m = ecc - e * std::sin( ecc );
                const dyn::Elements< double > el{ .a = 7000.0,
                                                  .ex = e * std::cos( omega ),
                                                  .ey = e * std::sin( omega ),
                                                  .i = 1.0,
                                                  .raan = 0.2,
                                                  .u = std::remainder( omega + nu, 2.0 * pi ) };
                const double lambda = dyn::mean_argument_of_latitude( el );
                INFO( "e " << e << " omega " << omega << " nu " << nu );
                CHECK( std::fabs( angle_between( lambda, omega + m ) ) < 1e-14 );
                const double u = dyn::true_argument_of_latitude( lambda, el.ex, el.ey );
                CHECK( std::fabs( angle_between( u, el.u ) ) < 2e-15 );
            }
        }
    }
}

TEST_CASE( "Eckstein-Ustinov: the mean elements on a J2 orbit (spec 0021 test 3)", "[elements][analytical]" )
{
    const auto f = slice_data().dynamics( "TwoBodyJ2" );
    const double gm = f.earth.mu;
    const dyn::ZonalJ2Field field{ .j2 = f.earth.j2, .radius = f.earth.radius };
    const Tdb t0 = slice_data().t0;
    for ( const double altitude : { 500.0, 800.0 } )
    {
        for ( const double inclination : { 97.4, 87.4, 51.6 } )
        {
            const Vec6d x0 = dyn::state(
                dyn::Elements< double >{ .a = f.earth.radius + altitude,
                                         .ex = 0.0004,
                                         .ey = 0.0009,
                                         .i = inclination * pi / 180.0,
                                         .raan = 0.6,
                                         .u = 0.3 },
                gm );
            const auto sol = lunorbit::integrate( f, t0, x0, t0 + 1_day );
            REQUIRE( sol );
            std::vector< double > t;
            std::vector< double > a;
            std::vector< double > i;
            std::vector< double > e;
            std::vector< double > raan;
            std::vector< double > lambda;
            double round_trip = 0.0;
            double osculating_a_low = 1e9;
            double osculating_a_high = 0.0;
            for ( int k = 0; k <= 1440; ++k )
            {
                const Vec6d x = sol->state( 60.0 * k ).value();
                const auto mean = dyn::analytical_mean_elements( x, gm, field );
                t.push_back( 60.0 * k );
                a.push_back( mean.a );
                i.push_back( mean.i );
                e.push_back( std::hypot( mean.ex, mean.ey ) );
                raan.push_back( mean.raan );
                lambda.push_back( mean.lambda );
                const double osc_a = dyn::elements( x, gm ).a;
                osculating_a_low = std::min( osculating_a_low, osc_a );
                osculating_a_high = std::max( osculating_a_high, osc_a );
                // The state of the mean elements is the state they came from, to the fixed point's precision.
                const Vec6d back = dyn::analytical_mean_state( mean, gm, field );
                round_trip = std::max( round_trip, ( back - x ).head< 3 >().cwiseAbs().maxCoeff() );
            }
            const auto spread = []( const std::vector< double >& y )
            {
                const auto [low, high] = std::ranges::minmax( y );
                return high - low;
            };
            const double a_spread = spread( a );
            const double i_spread = spread( i );
            const double e_spread = spread( e );
            const double raan_line = line_residual( t, unwrapped( raan ) );
            const double lambda_line = line_residual( t, unwrapped( lambda ) );
            std::println(
                "J2 orbit {} km, {} deg: osculating a swings {:.3f} km; mean a spread {:.3f} m, i {:.2e} "
                "rad, |e| {:.2e}, node off a line {:.2e} rad, lambda off a line {:.2e} rad ({:.2f} m); "
                "state round trip {:.1e} km",
                altitude, inclination, osculating_a_high - osculating_a_low, a_spread * 1e3, i_spread, e_spread,
                raan_line, lambda_line, lambda_line * ( f.earth.radius + altitude ) * 1e3, round_trip );
            INFO( altitude << " km, " << inclination << " deg" );
            CHECK( a_spread < 1e-3 ); // under a metre, where the osculating a swings by 11 to 19 km
            CHECK( i_spread < 2e-6 ); // 1e-3 of the short-period term
            CHECK(
                e_spread < 1.5e-5 ); // 1 % of the short-period term in e (1.3e-3): the J2^2 terms the theory leaves out
            CHECK( raan_line < 2e-6 );   // the node drifts evenly
            CHECK( lambda_line < 5e-6 ); // the phase runs evenly: tens of metres along the orbit
            CHECK( round_trip < 1e-9 );  // 1 micrometre
        }
    }
}

TEST_CASE(
    "Eckstein-Ustinov: mean -> osculating -> mean, and the partials (spec 0021 test 3)", "[elements][analytical]" )
{
    const dyn::ZonalJ2Field field{ .j2 = 1.0826e-3, .radius = 6378.137 };
    const double gm = 398600.4415;
    const dyn::NonsingularElements< double > mean{
        .a = 6878.0, .ex = 0.0002, .ey = 0.0011, .i = 1.7, .raan = 0.6, .lambda = 2.3
    };
    const auto osc = dyn::eckstein_ustinov_osculating( mean, field );
    const auto again = dyn::eckstein_ustinov_mean( osc, field );
    CHECK( ( as_vector( again ) - as_vector( mean ) ).cwiseAbs().maxCoeff() < 1e-11 );

    // Partials of the mean elements to the state, through the fixed point and Kepler's equation.
    const Vec6d x0 = dyn::analytical_mean_state( mean, gm, field );
    const auto [value, jac] = lunorbit::ad::jacobian(
        [&]( const auto& x ) { return as_vector( dyn::analytical_mean_elements( x, gm, field ) ); }, x0 );
    CHECK( value == as_vector( dyn::analytical_mean_elements( x0, gm, field ) ) );
    for ( int j = 0; j < 6; ++j )
    {
        const double h = j < 3 ? 1e-3 : 1e-6;
        Vec6d plus = x0;
        Vec6d minus = x0;
        plus[j] += h;
        minus[j] -= h;
        const Vec6d fd = ( as_vector( dyn::analytical_mean_elements( plus, gm, field ) ) -
                           as_vector( dyn::analytical_mean_elements( minus, gm, field ) ) ) /
                         ( 2.0 * h );
        for ( int k = 0; k < 6; ++k )
        {
            INFO( "d" << k << "/dx" << j << ": " << jac( k, j ) << " against " << fd[k] );
            CHECK( std::fabs( jac( k, j ) - fd[k] ) <= 1e-6 * std::max( 1.0, std::fabs( jac( k, j ) ) ) );
        }
    }
}

TEST_CASE( "Eckstein-Ustinov against the numerical average on a J2 orbit (spec 0021 test 4)", "[elements][analytical]" )
{
    const auto f = slice_data().dynamics( "TwoBodyJ2" );
    const double gm = f.earth.mu;
    const dyn::ZonalJ2Field field{ .j2 = f.earth.j2, .radius = f.earth.radius };
    const Tdb t0 = slice_data().t0;
    for ( const double altitude : { 500.0, 800.0 } )
    {
        const Vec6d x0 = dyn::state(
            dyn::Elements< double >{ .a = f.earth.radius + altitude,
                                     .ex = 0.0004,
                                     .ey = 0.0009,
                                     .i = 97.4 * pi / 180.0,
                                     .raan = 0.6,
                                     .u = 0.3 },
            gm );
        const auto sol = lunorbit::integrate( f, t0, x0, t0 + 1_day );
        REQUIRE( sol );
        const auto nodes = lunorbit::find_events( *sol, []( const auto& x ) { return x[2]; }, Crossing::Rising );
        REQUIRE( nodes );
        double worst_a = 0.0;
        double worst_i = 0.0;
        double worst_e = 0.0;
        for ( std::size_t k = 0; k + 1 < nodes->size(); ++k )
        {
            const auto numerical = dyn::mean_elements( *sol, gm, ( *nodes )[k].t ).value();
            // The analytical mean elements at the middle of the period, where the average is placed.
            const double middle =
                ( numerical.start - t0 ).to_seconds() + ( numerical.end - numerical.start ).to_seconds() / 2.0;
            const auto analytical = dyn::analytical_mean_elements( sol->state( middle ).value(), gm, field );
            worst_a = std::max( worst_a, std::fabs( analytical.a - numerical.elements.a ) );
            worst_i = std::max( worst_i, std::fabs( analytical.i - numerical.elements.i ) );
            worst_e = std::max(
                worst_e, std::hypot( analytical.ex - numerical.elements.ex, analytical.ey - numerical.elements.ey ) );
        }
        std::println(
            "J2 orbit {} km: analytical against averaged mean elements: a {:.3f} m, i {:.2e} rad, e "
            "vector {:.2e}",
            altitude, worst_a * 1e3, worst_i, worst_e );
        CHECK( worst_a < 0.05 ); // tens of metres at most: the two definitions differ at the second order
    }
}

} // namespace lunorbit_unity_id
