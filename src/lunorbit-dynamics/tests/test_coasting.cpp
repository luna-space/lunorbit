// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Spec 0028 increment 7, first part (revision 9): a thrust fraction per revolution, the coasts where the thrust is
// least effective (tests 26 to 29): the switch's duty and placement, its partials against central differences, the
// smoothing's bias against a sharp switch, and the quadrature's convergence.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <print>
#include <tuple>
#include <utility>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/averaged.hpp"
#include "lunorbit/dynamics/equinoctial.hpp"
#include "lunorbit/math/dual.hpp"

namespace lunorbit_unity_id
{

namespace dyn = lunorbit::dynamics;

namespace
{

constexpr double mu = 398600.4415;
constexpr double pi = std::numbers::pi;
constexpr double deg = pi / 180.0;

using State = dyn::AveragedState< double >;
using Lambda = dyn::Costates< double >;

dyn::AveragedModel model(
    double fraction, int samples = 256, double width = 0.05, dyn::Placement placement = dyn::Placement::Nodes )
{
    return dyn::AveragedModel{ .mu = mu,
                               .j2 = 1.08262668e-3,
                               .radius = 6378.137,
                               .thrust = 15e-6,
                               .exhaust = 1500.0 * 9.80665e-3,
                               .samples = samples,
                               .fraction = fraction,
                               .switch_width = width,
                               .placement = placement };
}

dyn::AveragedModel effective( double fraction, int samples = 256, double width = 0.05 )
{
    return model( fraction, samples, width, dyn::Placement::Effectivity );
}

// The averaged state of a, e, i, the node, the argument of perigee [rad] and the mass.
State state_of( double a, double e, double i, double raan, double argp, double mass = 150.0 )
{
    const double t = std::tan( i / 2.0 );
    State x;
    x << a * ( 1.0 - e * e ), e * std::cos( argp + raan ), e * std::sin( argp + raan ), t * std::cos( raan ),
        t * std::sin( raan ), mass;
    return x;
}

// A raise with a turn: the costates of h and k along the node's direction (Edelbaum's steering, spec 0028 (8)).
Lambda turning( const State& x, double size )
{
    const double node = std::atan2( x[4], x[3] );
    Lambda l;
    l << 1.0, 0.0, 0.0, size * std::cos( node ), size * std::sin( node );
    return l;
}

// The time average of the switch over the revolution's points (31), as the rates weigh them.
double duty( const State& x, const Lambda& l, const dyn::AveragedModel& m )
{
    const auto sw = dyn::thrust_switch( x, l, m );
    double w = 0.0;
    double on = 0.0;
    for ( int i = 0; i < m.samples; ++i )
    {
        const auto pt = dyn::detail::averaged_impl::point( x, m, i );
        const double e =
            dyn::detail::averaged_impl::score( x, pt.longitude, dyn::steering( pt.gauss, l, x[0] ).effectivity, m );
        w += pt.weight;
        on += pt.weight * dyn::throttle( e, sw );
    }
    return on / w;
}

// The thrust's rates alone (the averaged rates less J2's, the thrust on as the switch says) with a sharp switch: on
// where the effectivity is at least the quantile that leaves the fraction's share of the time, on N points.
State sharp_rates( const State& x, const Lambda& l, const dyn::AveragedModel& m )
{
    struct Point
    {
        double e;
        double weight;
        State c;
    };
    std::vector< Point > points;
    points.reserve( static_cast< std::size_t >( m.samples ) );
    for ( int i = 0; i < m.samples; ++i )
    {
        const auto pt = dyn::detail::averaged_impl::point( x, m, i );
        const auto law = dyn::steering( pt.gauss, l, x[0] );
        State c = State::Zero();
        for ( int j = 0; j < 5; ++j )
        {
            c[j] = pt.weight * m.thrust / x[5] * pt.gauss.b[static_cast< std::size_t >( j )].dot( law.direction );
        }
        points.push_back(
            Point{ .e = dyn::detail::averaged_impl::score( x, pt.longitude, law.effectivity, m ),
                   .weight = pt.weight,
                   .c = c } );
    }
    std::ranges::sort( points, []( const Point& a, const Point& b ) { return a.e > b.e; } );
    double total = 0.0;
    for ( const auto& p : points )
    {
        total += p.weight;
    }
    State out = State::Zero();
    double taken = 0.0;
    for ( const auto& p : points )
    {
        const double share = std::clamp( ( m.fraction * total - taken ) / p.weight, 0.0, 1.0 );
        out += share * p.c;
        taken += share * p.weight;
    }
    return out;
}

// The thrust's part of the switched rates (the J2 rates of the same state taken out).
State thrust_rates( const State& x, const Lambda& l, const dyn::AveragedModel& m )
{
    State zero = State::Zero();
    dyn::AveragedModel off = m;
    off.thrust = 0.0;
    off.fraction = 1.0;
    const State j2 = dyn::averaged_rates( x, l, off );
    State out = dyn::averaged_rates( x, l, m ) - j2;
    out[5] = zero[5];
    return out;
}

double relative( const State& a, const State& b )
{
    return ( a - b ).head< 5 >().cwiseAbs().maxCoeff() / b.head< 5 >().cwiseAbs().maxCoeff();
}

} // namespace

TEST_CASE( "The switch: its duty, its coasts and its flat limit (spec 0028 test 26)", "[dynamics][averaged][coasting]" )
{
    const State circle = state_of( 6878.137, 0.0, 53.0 * deg, 0.5, 0.0 );
    const State ellipse = state_of( 24000.0, 0.7, 7.0 * deg, 1.2, 2.3 );
    Lambda mixed;
    mixed << 1.0, 0.3, -0.2, 0.15, 0.05;
    double worst = 0.0;
    for ( const double fraction : { 0.5, 0.8, 0.95 } )
    {
        for ( const auto& [x, l] : { std::pair{ circle, turning( circle, 0.1 ) }, std::pair{ ellipse, mixed } } )
        {
            worst = std::max( worst, std::fabs( duty( x, l, model( fraction ) ) - fraction ) );
            worst = std::max( worst, std::fabs( duty( x, l, effective( fraction ) ) - fraction ) );
        }
    }
    std::println( "test 26: the duty within {:.1e} of the fraction", worst );
    CHECK( worst < 1e-11 ); // the threshold's rounding over the radius

    // A turn on a circle: the least thrust at the antinodes, two arcs centred on the nodes, by either placement.
    const Lambda l = turning( circle, 0.1 );
    const double node = std::atan2( circle[4], circle[3] );
    for ( const auto& m : { model( 0.8 ), effective( 0.8 ) } )
    {
        const auto sw = dyn::thrust_switch( circle, l, m );
        std::vector< double > on;
        for ( int j = 0; j < 3600; ++j )
        {
            const double u = 2.0 * pi * j / 3600.0;
            on.push_back( dyn::throttle( dyn::switch_score( circle, l, node + u, m ), sw ) );
        }
        int arcs = 0;
        for ( std::size_t j = 0; j < on.size(); ++j )
        {
            arcs += ( on[j] < 0.5 && on[( j + 1 ) % on.size()] >= 0.5 ) ? 1 : 0;
        }
        const auto least = [&]( std::size_t from, std::size_t to )
        {
            const auto it = std::min_element(
                on.begin() + static_cast< std::ptrdiff_t >( from ), on.begin() + static_cast< std::ptrdiff_t >( to ) );
            return static_cast< double >( it - on.begin() ) / 10.0;
        };
        const double first = least( 0, 1800 );
        const double second = least( 1800, 3600 );
        const auto half = std::ranges::count_if( on, []( double v ) { return v >= 0.5; } );
        std::println(
            "test 26: a turn on a circle ({}): {} arcs, the least thrust at {:.1f} and {:.1f} deg of argument "
            "of latitude; on {:.3f} at the nodes, {:.2e} at the antinodes; on above one half {:.1f} % of the "
            "revolution",
            m.placement == dyn::Placement::Nodes ? "nodes" : "effectivity", arcs, first, second, on[0], on[900],
            static_cast< double >( half ) / 36.0 );
        CHECK( arcs == 2 );
        CHECK( std::fabs( first - 90.0 ) < 0.2 );
        CHECK( std::fabs( second - 270.0 ) < 0.2 );
        CHECK( on[0] > 0.999 );
        CHECK( on[900] < 1e-2 );
    }

    // Tangential thrust on a circle, the effectivity's placement: the effectivity is flat, the switch a uniform
    // throttle.
    Lambda tangential;
    tangential << 1.0, 0.0, 0.0, 0.0, 0.0;
    const auto m = effective( 0.8 );
    const auto flat = dyn::thrust_switch( circle, tangential, m );
    double spread = 0.0;
    for ( int j = 0; j < 360; ++j )
    {
        spread = std::max(
            spread,
            std::fabs(
                dyn::throttle( dyn::switch_score( circle, tangential, 2.0 * pi * j / 360.0, m ), flat ) - 0.8 ) );
    }
    std::println(
        "test 26: tangential on a circle, by the effectivity: the throttle within {:.1e} of the fraction", spread );
    CHECK( spread < 1e-6 );

    // A fraction of one: the unswitched rates; the mass falls by the fraction's share of the flow.
    const State full = dyn::averaged_rates( circle, l, model( 1.0 ) );
    const State switched = dyn::averaged_rates( circle, l, model( 0.8 ) );
    CHECK( full[5] == -15e-6 / ( 1500.0 * 9.80665e-3 ) );
    CHECK( switched[5] == -0.8 * 15e-6 / ( 1500.0 * 9.80665e-3 ) );
    // Coasting at the antinodes keeps more than the fraction's share of the turn (its thrust is where the turn is
    // made).
    const double turn_kept = std::hypot( switched[3], switched[4] ) / std::hypot( full[3], full[4] );
    std::println(
        "test 26: at 80 %, {:.4f} of the raise's rate and {:.4f} of the turn's; e's rate {:.1e} of a's",
        switched[0] / full[0], turn_kept,
        std::hypot( switched[1], switched[2] ) * circle[0] / std::fabs( switched[0] ) );
    CHECK( turn_kept > 0.8 );
    CHECK( std::hypot( switched[1], switched[2] ) * circle[0] / std::fabs( switched[0] ) < 1e-12 );
}

namespace
{

using D11 = lunorbit::math::Dual< double, lunorbit::math::Static< 11 > >;
using DD11 = lunorbit::math::Dual< D11, lunorbit::math::Static< 11 > >;

// Test 27's point: the state and the costates, eleven inputs.
struct Inputs
{
    State x;
    Lambda l;
};

// The inputs' scales for the differences: p and the mass in their units, the others 1.
double scale_of( const Inputs& p, int c )
{
    if ( c == 0 )
    {
        return p.x[0];
    }
    if ( c == 5 )
    {
        return p.x[5];
    }
    return 1.0;
}

Inputs moved( Inputs p, int c, double delta )
{
    if ( c < 6 )
    {
        p.x[c] += delta;
    }
    else
    {
        p.l[c - 6] += delta;
    }
    return p;
}

State rates_of( const Inputs& p, const dyn::AveragedModel& m )
{
    return dyn::averaged_rates( p.x, p.l, m );
}

// The rates with the eleven inputs as dual variables, each made by `variable( value, index )`.
template< class D, class Make >
lunorbit::Vec< D, 6 > dual_rates( const Inputs& p, const dyn::AveragedModel& m, const Make& variable )
{
    lunorbit::Vec< D, 6 > x;
    lunorbit::Vec< D, 5 > l;
    for ( int c = 0; c < 6; ++c )
    {
        x[c] = variable( p.x[c], static_cast< std::size_t >( c ) );
    }
    for ( int c = 0; c < 5; ++c )
    {
        l[c] = variable( p.l[c], 6 + static_cast< std::size_t >( c ) );
    }
    return dyn::averaged_rates( x, l, m );
}

// The first partials against central differences: each against the best of three steps (the differences' truncation
// and rounding balance at a step that depends on the switch's curvature: the effectivity's at 1e-5, 4.6e-8; 5.9e-7 at
// 1e-6).
double first_partials_error( const Inputs& p, const dyn::AveragedModel& m )
{
    const auto rd = dual_rates< D11 >( p, m, []( double v, std::size_t k ) { return D11::variable( v, k ); } );
    double worst = 0.0;
    for ( int c = 0; c < 11; ++c )
    {
        const double scale = scale_of( p, c );
        std::array< State, 3 > diffs;
        for ( std::size_t k = 0; k < 3; ++k )
        {
            const double h = std::pow( 10.0, -4.0 - static_cast< double >( k ) ) * scale;
            diffs[k] = ( rates_of( moved( p, c, h ), m ) - rates_of( moved( p, c, -h ), m ) ) / ( 2.0 * h );
        }
        for ( int j = 0; j < 5; ++j )
        {
            double best = 1e300;
            for ( const State& diff : diffs )
            {
                const double size = std::max( std::fabs( diff[j] ), 1e-3 * std::fabs( rd[j].v ) / scale );
                best = std::min( best, std::fabs( rd[j].d[static_cast< std::size_t >( c )] - diff[j] ) / size );
            }
            worst = std::max( worst, best );
        }
    }
    return worst;
}

// A weighted sum of the rates (the collocation's Hessian is of such a sum), with its inputs as dual variables; the
// weights constants (of the base point, 1 / p for p's rate).
template< class D, class Make >
D weighted( const Inputs& p, const dyn::AveragedModel& m, const Make& variable, const std::array< double, 5 >& weights )
{
    const auto r = dual_rates< D >( p, m, variable );
    D sum{ 0.0 };
    for ( int j = 0; j < 5; ++j )
    {
        sum = sum + weights[static_cast< std::size_t >( j )] * r[j];
    }
    return sum;
}

// The second partials (nested duals) against central differences of the first, relative to the largest.
double second_partials_error( const Inputs& p, const dyn::AveragedModel& m )
{
    const auto first = []( double v, std::size_t k ) { return D11::variable( v, k ); };
    const auto nested = []( double v, std::size_t k ) { return DD11::variable( D11::variable( v, k ), k ); };
    const std::array< double, 5 > weights{ 1.0 / p.x[0], 1.0, 1.0, 1.0, 1.0 };
    const DD11 phi = weighted< DD11 >( p, m, nested, weights );
    double largest = 0.0;
    for ( int a = 0; a < 11; ++a )
    {
        for ( int b = 0; b < 11; ++b )
        {
            const double value = phi.d[static_cast< std::size_t >( a )].d[static_cast< std::size_t >( b )];
            largest = std::max( largest, std::fabs( value ) * scale_of( p, a ) * scale_of( p, b ) );
        }
    }
    double worst = 0.0;
    for ( int b = 0; b < 11; ++b )
    {
        const double h = 1e-5 * scale_of( p, b );
        const D11 up = weighted< D11 >( moved( p, b, h ), m, first, weights );
        const D11 down = weighted< D11 >( moved( p, b, -h ), m, first, weights );
        for ( int a = 0; a < 11; ++a )
        {
            const auto ia = static_cast< std::size_t >( a );
            const double diff = ( up.d[ia] - down.d[ia] ) / ( 2.0 * h );
            const double exact = phi.d[ia].d[static_cast< std::size_t >( b )];
            worst = std::max( worst, std::fabs( exact - diff ) * scale_of( p, a ) * scale_of( p, b ) / largest );
        }
    }
    return worst;
}

} // namespace

TEST_CASE( "The switched rates' partials (spec 0028 test 27)", "[dynamics][averaged][coasting]" )
{
    const State x0 = state_of( 7100.0, 0.02, 53.2 * deg, 0.5, 1.0 );
    Lambda l0 = turning( x0, 0.12 );
    l0[1] = 0.05;
    l0[2] = -0.03;
    const Inputs p{ .x = x0, .l = l0 };
    for ( const auto& m : { model( 0.8 ), effective( 0.8 ) } )
    {
        const double first = first_partials_error( p, m );
        const double second = second_partials_error( p, m );
        std::println(
            "test 27 ({}): the first partials within {:.1e}, the second within {:.1e} (of the largest)",
            m.placement == dyn::Placement::Nodes ? "nodes" : "effectivity", first, second );
        CHECK( first < 1e-7 );
        CHECK( second < 1e-6 );
    }
}

TEST_CASE(
    "The smoothing against a sharp switch, and the quadrature (spec 0028 tests 28, 29)",
    "[dynamics][averaged][coasting]" )
{
    const State circle = state_of( 6878.137, 0.0, 53.0 * deg, 0.5, 0.0 );
    const State ellipse = state_of( 24000.0, 0.7, 7.0 * deg, 1.2, 2.3, 1000.0 );
    Lambda mixed;
    mixed << 1.0, 0.3, -0.2, 0.15, 0.05;
    for ( const auto& [name, x, l] :
          { std::tuple{ "a 0.1 deg turn", circle, turning( circle, 0.05 ) },
            std::tuple{ "a 5 deg turn", circle, turning( circle, 0.5 ) }, std::tuple{ "e 0.7", ellipse, mixed } } )
    {
        const bool eccentric = x[1] != 0.0;
        for ( const auto placement : { dyn::Placement::Nodes, dyn::Placement::Effectivity } )
        {
            const char* by = placement == dyn::Placement::Nodes ? "nodes" : "effectivity";
            const State sharp = sharp_rates( x, l, model( 0.8, 1 << 20, 0.05, placement ) );
            for ( const double width : { 0.1, 0.05, 0.02 } )
            {
                const double bias = relative( thrust_rates( x, l, model( 0.8, 4096, width, placement ) ), sharp );
                std::println(
                    "test 28: {} ({}), width {}: the smoothed rates within {:.2e} of the sharp switch's", name, by,
                    width, bias );
                // The node's placement on an eccentric orbit switches fast at perigee: recorded, looser.
                const double limit = eccentric && placement == dyn::Placement::Nodes ? 5e-3 : 2e-3;
                CHECK( bias < limit );
            }
            const State fine = thrust_rates( x, l, model( 0.8, 4096, 0.05, placement ) );
            for ( const int samples : { 64, 128, 256, 512 } )
            {
                const double error = relative( thrust_rates( x, l, model( 0.8, samples, 0.05, placement ) ), fine );
                std::println( "test 29: {} ({}), {} points: within {:.2e} of 4096", name, by, samples, error );
                if ( eccentric && placement == dyn::Placement::Nodes )
                {
                    CHECK( ( samples < 512 || error < 1e-10 ) );
                }
                else if ( samples >= 256 )
                {
                    CHECK( error < 1e-12 );
                }
            }
        }
    }
}

TEST_CASE( "The pointing error and the coast (spec 0028 tests 34, 35)", "[dynamics][averaged][coasting]" )
{
    // Tangential thrust on a circle: turned within the plane (about N) or out of it (about R) by an angle, the raise's
    // rate falls as its cosine, and the radial or normal part averages out over the revolution.
    const State circle = state_of( 6878.137, 0.0, 53.0 * deg, 0.5, 0.0 );
    Lambda tangential;
    tangential << 1.0, 0.0, 0.0, 0.0, 0.0;
    const double angle = 2.0 * deg;
    double worst = 0.0;
    for ( const double fraction : { 1.0, 0.8 } )
    {
        const auto m = model( fraction );
        const State nominal = dyn::averaged_rates( circle, tangential, m );
        for ( int axis = 0; axis < 2; ++axis )
        {
            auto turned = m;
            ( axis == 0 ? turned.pointing_n : turned.pointing_r ) = angle;
            const State r = dyn::averaged_rates( circle, tangential, turned );
            worst = std::max( worst, std::fabs( r[0] / nominal[0] - std::cos( angle ) ) );
            worst = std::max( worst, std::hypot( r[1], r[2] ) * circle[0] / std::fabs( nominal[0] ) );
            CHECK( r[5] == nominal[5] ); // the flow does not depend on the direction
        }
    }
    std::println( "test 34: turned 2 deg: the raise's rate within {:.1e} of cos( 2 deg ) of it", worst );
    CHECK( worst < 1e-12 );
    // No pointing error: the same bits.
    auto zero = model( 0.8 );
    zero.pointing_r = 0.0;
    CHECK(
        dyn::averaged_rates( circle, turning( circle, 0.1 ), zero ) ==
        dyn::averaged_rates( circle, turning( circle, 0.1 ), model( 0.8 ) ) );
    // Test 35: no thrust: J2's rates alone, the mass constant.
    auto coast = model( 1.0 );
    coast.thrust = 0.0;
    const State r = dyn::averaged_rates( circle, tangential, coast );
    CHECK( r[0] == 0.0 );
    CHECK( r[5] == 0.0 );
    CHECK( r[3] != 0.0 ); // the node turns
}

} // namespace lunorbit_unity_id
