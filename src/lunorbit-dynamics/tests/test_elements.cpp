// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Orbital elements and mean elements by numerical averaging (spec 0021, increment 1, tests 1 and 2): the
// elements against a Keplerian orbit built from classical elements, the round trip through e = 0, their partials
// against central differences; the average over a nodal period on a J2 orbit against the first-order theory (the
// nodal period, the size of the short-period term it removes) and its partials against central differences.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <vector>

#include <catch2/catch_test_macros.hpp>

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
using lunorbit::Vec3d;
using lunorbit::Vec6;
using lunorbit::Vec6d;
using lunorbit::dynamics::test::slice_data;
using lunorbit::dynamics::test::Tdb;
using namespace lunorbit::time_frames::literals;

constexpr double mu = 398600.4415;
constexpr double pi = std::numbers::pi;

// A state from classical elements, by the perifocal frame and three rotations (Montenbruck and Gill, Satellite
// Orbits, section 2.2.3): independent of elements.hpp's own inverse.
Vec6d classical_state( double a, double e, double i, double raan, double omega, double nu )
{
    const double p = a * ( 1.0 - e * e );
    const double r = p / ( 1.0 + e * std::cos( nu ) );
    const Vec3d r_pf{ r * std::cos( nu ), r * std::sin( nu ), 0.0 };
    const Vec3d v_pf{ -std::sqrt( mu / p ) * std::sin( nu ), std::sqrt( mu / p ) * ( e + std::cos( nu ) ), 0.0 };
    const auto rotate = [&]( const Vec3d& w )
    {
        const double co = std::cos( omega );
        const double so = std::sin( omega );
        const Vec3d in_plane{ co * w[0] - so * w[1], so * w[0] + co * w[1], 0.0 };
        const Vec3d tilted{ in_plane[0], std::cos( i ) * in_plane[1], std::sin( i ) * in_plane[1] };
        return Vec3d{ std::cos( raan ) * tilted[0] - std::sin( raan ) * tilted[1],
                      std::sin( raan ) * tilted[0] + std::cos( raan ) * tilted[1], tilted[2] };
    };
    Vec6d x;
    x.head< 3 >() = rotate( r_pf );
    x.tail< 3 >() = rotate( v_pf );
    return x;
}

// The difference of two angles, in ( -pi, pi ].
double angle_between( double a, double b )
{
    return std::remainder( a - b, 2.0 * pi );
}

template< class T >
Vec< T, 6 > as_vector( const dyn::Elements< T >& el )
{
    return Vec< T, 6 >{ el.a, el.ex, el.ey, el.i, el.raan, el.u };
}

// A near-circular Sun-synchronous orbit at 500 km as a state.
Vec6d leo_state()
{
    return dyn::state(
        dyn::Elements< double >{
            .a = 6878.0, .ex = 0.0004, .ey = 0.0009, .i = 97.4 * pi / 180.0, .raan = 0.6, .u = 0.3 },
        mu );
}

} // namespace

TEST_CASE( "elements: a Keplerian orbit with known classical elements (spec 0021 test 1)", "[elements]" )
{
    for ( const double e : { 0.1, 0.01, 1e-4, 1e-9 } )
    {
        for ( const double nu : { 0.0, 1.1, 3.0, -2.2 } )
        {
            const double a = 7000.0;
            const double i = 1.2;
            const double raan = -2.5;
            const double omega = 0.7;
            const auto el = dyn::elements( classical_state( a, e, i, raan, omega, nu ), mu );
            CHECK( std::fabs( el.a - a ) < 1e-12 * a );
            CHECK( std::fabs( el.ex - e * std::cos( omega ) ) < 1e-12 );
            CHECK( std::fabs( el.ey - e * std::sin( omega ) ) < 1e-12 );
            CHECK( std::fabs( el.i - i ) < 1e-12 );
            CHECK( std::fabs( angle_between( el.raan, raan ) ) < 1e-12 );
            CHECK( std::fabs( angle_between( el.u, omega + nu ) ) < 1e-12 );
        }
    }
}

TEST_CASE( "elements: the round trip, through e = 0 and for retrograde orbits (spec 0021 test 1)", "[elements]" )
{
    for ( const double e : { 0.0, 1e-6, 0.03, 0.1 } )
    {
        for ( const double i : { 0.4, 1.5, 1.7, 3.0 } )
        {
            for ( const double u : { -3.0, -0.2, 0.0, 2.9 } )
            {
                const dyn::Elements< double > el{
                    .a = 6900.0, .ex = e * 0.6, .ey = -e * 0.8, .i = i, .raan = 2.8, .u = u
                };
                const auto back = dyn::elements( dyn::state( el, mu ), mu );
                CHECK( std::fabs( back.a - el.a ) < 1e-12 * el.a );
                CHECK( std::fabs( back.ex - el.ex ) < 1e-12 );
                CHECK( std::fabs( back.ey - el.ey ) < 1e-12 );
                CHECK( std::fabs( back.i - el.i ) < 1e-12 );
                CHECK( std::fabs( angle_between( back.raan, el.raan ) ) < 1e-12 );
                CHECK( std::fabs( angle_between( back.u, el.u ) ) < 1e-12 );
            }
        }
    }
}

TEST_CASE( "elements: partials against central differences (spec 0021 test 1)", "[elements][ad]" )
{
    const Vec6d x0 = leo_state();
    const auto [value, jacobian] =
        lunorbit::ad::jacobian( [&]( const auto& x ) { return as_vector( dyn::elements( x, mu ) ); }, x0 );
    CHECK( value == as_vector( dyn::elements( x0, mu ) ) ); // values as without derivatives
    for ( int column = 0; column < 6; ++column )
    {
        const double h = column < 3 ? 1e-3 : 1e-6;
        Vec6d plus = x0;
        Vec6d minus = x0;
        plus[column] += h;
        minus[column] -= h;
        const Vec6d difference =
            ( as_vector( dyn::elements( plus, mu ) ) - as_vector( dyn::elements( minus, mu ) ) ) / ( 2.0 * h );
        const double scale = jacobian.col( column ).cwiseAbs().maxCoeff();
        for ( int row = 0; row < 6; ++row )
        {
            CHECK( std::fabs( jacobian( row, column ) - difference[row] ) < 1e-7 * scale );
        }
    }
}

TEST_CASE( "mean elements: the average over a nodal period on a J2 orbit (spec 0021 test 2)", "[elements][mean]" )
{
    const auto f = slice_data().dynamics( "TwoBodyJ2" );
    const double gm = f.earth.mu;
    const Tdb t0 = slice_data().t0;
    const Vec6d x0 = dyn::state( dyn::elements( leo_state(), mu ), gm );
    const auto sol = lunorbit::integrate( f, t0, x0, t0 + 1_day );
    REQUIRE( sol );
    const auto nodes = lunorbit::find_events( *sol, []( const auto& x ) { return x[2]; }, Crossing::Rising );
    REQUIRE( nodes );
    REQUIRE( nodes->size() >= 14 );

    // The osculating semi-major axis swings by kilometres within a revolution, eq. (6).
    double lowest = 1e9;
    double highest = 0.0;
    for ( int k = 0; k <= 200; ++k )
    {
        const double a = dyn::elements( sol->state( 30.0 * k ).value(), gm ).a;
        lowest = std::min( lowest, a );
        highest = std::max( highest, a );
    }
    const double sin_i = std::sin( 97.4 * pi / 180.0 );
    const double swing =
        3.0 * f.earth.j2 * f.earth.radius * f.earth.radius / 6878.0 * sin_i * sin_i; // twice (6)'s amplitude
    CHECK( std::fabs( ( highest - lowest ) - swing ) < 0.02 * swing );

    // The average is the same from any ascending node.
    std::vector< dyn::MeanElements< double, lunorbit::time_frames::TimeScale::TDB > > means;
    for ( std::size_t k = 0; k + 1 < nodes->size(); ++k )
    {
        const auto mean = dyn::mean_elements( *sol, gm, ( *nodes )[k].t );
        REQUIRE( mean );
        CHECK( mean->start == ( *nodes )[k].t );
        CHECK( mean->end == ( *nodes )[k + 1].t );
        means.push_back( *mean );
    }
    const auto [a_min, a_max] = std::ranges::minmax( means, {}, []( const auto& m ) { return m.elements.a; } );
    CHECK( a_max.elements.a - a_min.elements.a < 1e-6 ); // 1 mm over a day
    const auto [i_min, i_max] = std::ranges::minmax( means, {}, []( const auto& m ) { return m.elements.i; } );
    CHECK( i_max.elements.i - i_min.elements.i < 1e-9 );
    // The argument of latitude's average is half a turn, at the middle of the period, to the order of the
    // eccentricity (0.001 here: the true argument of latitude does not run evenly).
    CHECK( std::fabs( means.front().elements.u - pi ) < 3e-3 );

    // The nodal period against the first-order theory: n ( 1 + 3/2 J2 ( R / a )^2 ( 4 cos^2 i - 1 ) ) with the
    // mean semi-major axis and inclination.
    const double a = means.front().elements.a;
    const double cos_i = std::cos( means.front().elements.i );
    const double rate =
        std::sqrt( gm / ( a * a * a ) ) *
        ( 1.0 + 1.5 * f.earth.j2 * ( f.earth.radius / a ) * ( f.earth.radius / a ) * ( 4.0 * cos_i * cos_i - 1.0 ) );
    CHECK( std::fabs( means.front().period - 2.0 * pi / rate ) < 0.02 );
    // The node drifts at the first-order rate -3/2 n J2 ( R / a )^2 cos i.
    const double node_rate =
        -1.5 * std::sqrt( gm / ( a * a * a ) ) * f.earth.j2 * ( f.earth.radius / a ) * ( f.earth.radius / a ) * cos_i;
    const double drift = ( means.back().elements.raan - means.front().elements.raan ) /
                         ( means.back().epoch - means.front().epoch ).to_seconds();
    CHECK( std::fabs( drift - node_rate ) < 2e-3 * std::fabs( node_rate ) );

    // More panels change nothing: the quadrature has converged.
    const auto fine = dyn::mean_elements( *sol, gm, dyn::MeanOptions{ .panels = 384 } );
    REQUIRE( fine );
    CHECK( std::fabs( fine->elements.a - means.front().elements.a ) < 1e-9 );
    CHECK( std::fabs( fine->elements.ex - means.front().elements.ex ) < 1e-12 );

    // No full period from the epoch on: an error, not a number.
    const auto late = dyn::mean_elements( *sol, gm, t0 + 23_h );
    REQUIRE_FALSE( late );
    CHECK( late.error().component == "dynamics.mean_elements" );
}

TEST_CASE(
    "mean elements: partials against central differences, the nodes moving (spec 0021 test 2)", "[elements][mean][ad]" )
{
    const auto f = slice_data().dynamics( "TwoBodyJ2" );
    const double gm = f.earth.mu;
    const Tdb t0 = slice_data().t0;
    const Vec6d x0 = leo_state();
    const auto mean_of = [&]( const auto& x )
    {
        using T = lunorbit::ScalarOf< decltype( x ) >;
        const auto sol = lunorbit::integrate( f, t0, x, t0 + 4_h ).value();
        const auto mean = dyn::mean_elements( sol, gm ).value();
        return Vec< T, 7 >{ mean.elements.a,    mean.elements.ex, mean.elements.ey, mean.elements.i,
                            mean.elements.raan, mean.elements.u,  mean.period };
    };
    const auto [value, jacobian] = lunorbit::ad::jacobian( mean_of, x0 );
    const Vec< double, 7 > plain = mean_of( x0 );
    for ( int row = 0; row < 7; ++row )
    {
        CHECK( value[row] == plain[row] ); // values as without derivatives
    }
    for ( int column = 0; column < 6; ++column )
    {
        const double h = column < 3 ? 1e-2 : 1e-5;
        Vec6d plus = x0;
        Vec6d minus = x0;
        plus[column] += h;
        minus[column] -= h;
        const Vec< double, 7 > difference = ( mean_of( plus ) - mean_of( minus ) ) / ( 2.0 * h );
        for ( int row = 0; row < 7; ++row )
        {
            const double scale =
                std::max( std::fabs( jacobian( row, column ) ), 1e-6 * jacobian.row( row ).cwiseAbs().maxCoeff() );
            INFO(
                "row " << row << ", column " << column << ": " << jacobian( row, column ) << " against "
                       << difference[row] );
            CHECK( std::fabs( jacobian( row, column ) - difference[row] ) < 1e-5 * scale );
        }
    }
}

} // namespace lunorbit_unity_id
