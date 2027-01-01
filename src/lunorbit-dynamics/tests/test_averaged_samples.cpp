// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Spec 0029 increment 2: the averaged rates split by the average's samples (averaged_samples.hpp), the shares summed
// and the rest added against averaged_rates, values and partials, on GTO-like and LEO-like points with every
// perturbation.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <print>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/averaged.hpp"
#include "lunorbit/dynamics/averaged_samples.hpp"
#include "lunorbit/math/dual.hpp"

namespace lunorbit_unity_id
{

namespace
{

namespace dyn = lunorbit::dynamics;
using D13 = lunorbit::math::Dual< double, lunorbit::math::Static< 13 > >;
using DD13 = lunorbit::math::Dual< D13, lunorbit::math::Static< 13 > >;

constexpr double mu = 398600.4415;
constexpr double radius = 6378.137;
constexpr double p0 = 7000.0;
constexpr double m0 = 1000.0;

// The model of a GTO to GEO raise with every term the average has: J2, J3, drag, the Sun and the Moon, and with
// `eclipses` the engine off in the shadow.
dyn::AveragedModel model( bool eclipses )
{
    dyn::AveragedModel m{
        .mu = mu, .j2 = 1.0826359e-3, .radius = radius, .thrust = 3e-4, .exhaust = 9.80665e-3 * 1600.0
    };
    m.j3 = -2.5327e-6;
    m.drag = dyn::AveragedDrag{ .cd_area = 2.2 * 10.0e-6,
                                .reference_height = 500.0,
                                .reference_density = 3.0e-12 * 1e9,
                                .scale_height = 60.0,
                                .rotation = 7.292115e-5,
                                .flattening = 1.0 / 298.257 };
    m.bodies = dyn::AveragedBodies{ .sun = 1.32712440018e11, .moon = 4902.800066, .epoch = 9861.5 * 86400.0 };
    m.eclipses = eclipses;
    return m;
}

// A point's inputs: the scaled state of an orbit (a, e, i), the costates, the fraction (unused), the time.
std::array< double, 13 > inputs( double a, double e, double i, double t )
{
    const double perigee = 2.3;
    const double node = 0.4;
    const double half = std::tan( 0.5 * i );
    std::array< double, 13 > u{};
    u[0] = a * ( 1.0 - e * e ) / p0;
    u[1] = e * std::cos( perigee + node );
    u[2] = e * std::sin( perigee + node );
    u[3] = half * std::cos( node );
    u[4] = half * std::sin( node );
    u[5] = 0.93;
    const std::array< double, 5 > lambda{ 0.81, -0.32, 0.27, 0.35, -0.21 };
    for ( std::size_t c = 0; c < 5; ++c )
    {
        u[6 + c] = lambda[c];
    }
    u[12] = t;
    return u;
}

template< class T >
dyn::AveragedState< T > scaled_rates( const dyn::ScaledPoint< T >& at, const dyn::AveragedModel& m )
{
    auto r = dyn::averaged_rates( at.x, at.lambda, m, dyn::At< T >{ at.time } );
    r[0] = r[0] / p0;
    r[5] = r[5] / m0;
    return r;
}

} // namespace

// NOLINTBEGIN(readability-function-cognitive-complexity): the values, the partials and the Hessian checked in turn
TEST_CASE( "The averaged rates split by samples (spec 0029 increment 2)", "[dynamics][averaged][samples]" )
{
    for ( const bool eclipses : { false, true } )
    {
        const auto m = model( eclipses );
        for ( const auto& u : { inputs( 24396.0, 0.7283, 0.1047, 3.0e5 ), inputs( 42164.0, 0.001, 0.001, 6.8e6 ),
                                inputs( 6878.0, 0.0012, 0.925, 1.0e5 ) } )
        {
            // The values and the first partials: the shares summed and the rest against the rates, of duals of 13.
            const auto at = dyn::seeded< 13 >( u.data(), p0, m0 );
            auto sum = dyn::scaled_rest( at, m, p0, m0 );
            const auto bodies = dyn::places_at( at, m );
            for ( int i = 0; i < m.samples; ++i )
            {
                sum += dyn::scaled_share( at, m, p0, m0, i, bodies );
            }
            const auto whole = scaled_rates( at, m );
            double worst_value = 0.0;
            double worst_partial = 0.0;
            for ( int c = 0; c < 6; ++c )
            {
                const double size = std::max( std::fabs( whole[c].v ), 1e-300 );
                worst_value = std::max( worst_value, std::fabs( sum[c].v - whole[c].v ) / size );
                double row = 1e-300;
                for ( std::size_t k = 0; k < 13; ++k )
                {
                    row = std::max( row, std::fabs( whole[c].d[k] ) );
                }
                for ( std::size_t k = 0; k < 13; ++k )
                {
                    worst_partial = std::max( worst_partial, std::fabs( sum[c].d[k] - whole[c].d[k] ) / row );
                }
                CHECK( sum[c].d[11] == 0.0 );
            }
            // The Hessian of nu^T r a column at a time (a dual of one column over the duals of 13) against the nested
            // duals of 13.
            const std::array< double, 6 > nu{ 0.7, -1.3, 0.4, 2.1, -0.6, 0.9 };
            dyn::ScaledPoint< DD13 > nested;
            for ( int c = 0; c < 6; ++c )
            {
                nested.x[c] = DD13::variable(
                    D13::variable( u[static_cast< std::size_t >( c )], static_cast< std::size_t >( c ) ),
                    static_cast< std::size_t >( c ) );
            }
            nested.x[0] = nested.x[0] * p0;
            nested.x[5] = nested.x[5] * m0;
            for ( int c = 0; c < 5; ++c )
            {
                const auto k = 6 + static_cast< std::size_t >( c );
                nested.lambda[c] = DD13::variable( D13::variable( u[k], k ), k );
            }
            nested.time = DD13::variable( D13::variable( u[12], 12 ), 12 );
            const auto rates = scaled_rates( nested, m );
            DD13 phi{ 0.0 };
            for ( int c = 0; c < 6; ++c )
            {
                phi = phi + nu[static_cast< std::size_t >( c )] * rates[c];
            }
            double worst_hessian = 0.0;
            double size = 1e-300;
            for ( std::size_t a = 0; a < 13; ++a )
            {
                for ( std::size_t b = 0; b < 13; ++b )
                {
                    size = std::max( size, std::fabs( phi.d[a].d[b] ) );
                }
            }
            for ( std::size_t a = 0; a < 13; ++a )
            {
                if ( a == 11 )
                {
                    continue;
                }
                const auto along = dyn::seeded_along< 13 >( u.data(), p0, m0, a );
                auto column = dyn::scaled_rest( along, m, p0, m0 );
                const auto around = dyn::places_at( along, m );
                for ( int i = 0; i < m.samples; ++i )
                {
                    column += dyn::scaled_share( along, m, p0, m0, i, around );
                }
                using Column = decltype( column )::Scalar;
                Column psi{ 0.0 };
                for ( int c = 0; c < 6; ++c )
                {
                    psi = psi + nu[static_cast< std::size_t >( c )] * column[c];
                }
                for ( std::size_t b = 0; b < 13; ++b )
                {
                    worst_hessian = std::max( worst_hessian, std::fabs( psi.d[0].d[b] - phi.d[a].d[b] ) / size );
                }
                CHECK( std::fabs( psi.d[0].v - phi.v.d[a] ) <= 1e-12 * std::max( std::fabs( phi.v.d[a] ), size ) );
            }
            std::println(
                "samples (eclipses {}): the values within {:.1e}, the partials {:.1e}, the Hessian {:.1e}", eclipses,
                worst_value, worst_partial, worst_hessian );
            CHECK( worst_value < 1e-13 );
            CHECK( worst_partial < 1e-12 );
            CHECK( worst_hessian < 1e-12 );
        }
    }
}
// NOLINTEND(readability-function-cognitive-complexity)

namespace
{

// The largest difference between two states' values and first partials, relative to each entry.
double state_difference( const dyn::AveragedState< D13 >& a, const dyn::AveragedState< D13 >& b )
{
    double worst = 0.0;
    for ( int c = 0; c < 6; ++c )
    {
        worst = std::max( worst, std::fabs( a[c].v - b[c].v ) / std::max( std::fabs( b[c].v ), 1e-300 ) );
        for ( std::size_t k = 0; k < 13; ++k )
        {
            worst = std::max( worst, std::fabs( a[c].d[k] - b[c].d[k] ) / std::max( std::fabs( b[c].d[k] ), 1e-300 ) );
        }
    }
    return worst;
}

// Nested duals of 13 over a point's inputs, the fraction free (its column 11).
dyn::ScaledPoint< DD13 > nested_point( const std::array< double, 13 >& u )
{
    dyn::ScaledPoint< DD13 > out;
    for ( int c = 0; c < 6; ++c )
    {
        const auto k = static_cast< std::size_t >( c );
        out.x[c] = DD13::variable( D13::variable( u[k], k ), k );
    }
    for ( int c = 0; c < 5; ++c )
    {
        const auto k = 6 + static_cast< std::size_t >( c );
        out.lambda[c] = DD13::variable( D13::variable( u[k], k ), k );
    }
    out.x[0] = out.x[0] * p0;
    out.x[5] = out.x[5] * m0;
    out.time = DD13::variable( D13::variable( u[12], 12 ), 12 );
    return out;
}

} // namespace

// NOLINTBEGIN(readability-function-cognitive-complexity): the models' variants, the values and both partials in turn
TEST_CASE( "The switched rates split by samples (spec 0029 increment 5)", "[dynamics][averaged][samples]" )
{
    // A fraction below one (the model's 0.8, or a free one of 0.7 on the fraction's column), the coasts at the nodes or
    // by the effectivity, eclipses, the zone about the Sun's line: the samples summed in their order are
    // switched_rates to the bit, the values, the first partials and the nested duals' second partials.
    for ( const bool eclipses : { false, true } )
    {
        for ( const double exclusion : { 0.0, 0.17 } )
        {
            for ( const auto placement : { dyn::Placement::Nodes, dyn::Placement::Effectivity } )
            {
                auto m = model( eclipses );
                m.fraction = 0.8;
                m.sun_exclusion = exclusion;
                m.placement = placement;
                for ( const auto& u :
                      { inputs( 24396.0, 0.7283, 0.1047, 3.0e5 ), inputs( 6878.0, 0.0012, 0.925, 1.0e5 ) } )
                {
                    INFO(
                        "eclipses " << eclipses << ", exclusion " << exclusion << ", nodes "
                                    << ( placement == dyn::Placement::Nodes ) << ", p " << u[0] );
                    const auto at = dyn::seeded< 13 >( u.data(), p0, m0 );
                    const dyn::At< D13 > when{ at.time };
                    for ( const D13& fraction : { D13{ 0.8 }, D13::variable( 0.7, 11 ) } )
                    {
                        const auto whole = dyn::switched_rates( at.x, at.lambda, m, fraction, when );
                        const auto split = dyn::switched_by_samples( at.x, at.lambda, m, fraction, when );
                        CHECK( state_difference( split, whole ) == 0.0 );
                    }
                    const auto nested = nested_point( u );
                    const DD13 free = DD13::variable( D13::variable( 0.7, 11 ), 11 );
                    const dyn::At< DD13 > then{ nested.time };
                    const auto whole = dyn::switched_rates( nested.x, nested.lambda, m, free, then );
                    const auto split = dyn::switched_by_samples( nested.x, nested.lambda, m, free, then );
                    double worst = 0.0;
                    for ( int c = 0; c < 6; ++c )
                    {
                        for ( std::size_t a = 0; a < 13; ++a )
                        {
                            for ( std::size_t b = 0; b < 13; ++b )
                            {
                                worst = std::max( worst, std::fabs( split[c].d[a].d[b] - whole[c].d[a].d[b] ) );
                            }
                        }
                    }
                    CHECK( worst == 0.0 );
                }
            }
        }
    }
}
// NOLINTEND(readability-function-cognitive-complexity)

} // namespace lunorbit_unity_id
