// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Spec 0028 test 24: the mean equinoctial elements by numerical averaging (27) and the osculating state of mean
// elements (28): on a Keplerian orbit the mean is the osculating; on J2 the round trip closes in a few iterations at
// any eccentricity and inclination (a GTO, GEO, a Molniya orbit, a circle at 500 km), the mean turns at the averaged
// dynamics' J2 rates (11), and it is the analytical theory's mean (spec 0021 (5)) to second order.

#include <array>
#include <chrono>
#include <cmath>
#include <numbers>
#include <print>
#include <string>
#include <utility>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/eckstein_ustinov.hpp"
#include "lunorbit/dynamics/elements.hpp"
#include "lunorbit/dynamics/equinoctial.hpp"
#include "lunorbit/dynamics/host/equinoctial_means.hpp"
#include "lunorbit/dynamics/host/integrate.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/time_frames/host/epoch_text.hpp"

namespace lunorbit_unity_id
{

namespace dyn = lunorbit::dynamics;
namespace tf = lunorbit::time_frames;
using lunorbit::Vec6d;
using Mean = lunorbit::Vec< double, 5 >;
using Tdb = tf::Epoch< tf::TimeScale::TDB >;

namespace
{

constexpr double mu = 398600.4415;
constexpr double pi = std::numbers::pi;
constexpr double deg = pi / 180.0;
constexpr double radius = 6378.137;
constexpr double earth_j2 = 1.0826359e-3;

Tdb epoch0()
{
    return tf::parse_epoch< tf::TimeScale::TDB >( "2026-01-02T00:00:00 TDB" ).value();
}

dyn::Model model_of( bool j2 )
{
    dyn::ModelDescription d;
    d.bodies = { { .name = "Earth", .naif_id = 399, .gm = mu, .radius = radius, .j2 = earth_j2 } };
    d.dynamics = { .name = j2 ? "J2" : "Kepler", .center = "Earth", .forces = { dyn::PointMass{ .body = "Earth" } } };
    if ( j2 )
    {
        d.dynamics.forces.emplace_back( dyn::ZonalJ2{ .body = "Earth" } );
    }
    return dyn::build( std::move( d ) ).value();
}

// ( p, f, g, h, k ) of a, e, i, the node and the argument of perigee.
Mean elements( double a, double e, double i, double raan, double argp )
{
    const double t = std::tan( i / 2.0 );
    return Mean{ a * ( 1.0 - e * e ), e * std::cos( argp + raan ), e * std::sin( argp + raan ), t * std::cos( raan ),
                 t * std::sin( raan ) };
}

// p's relative difference and the largest of the others'.
double difference( const Mean& a, const Mean& b )
{
    return std::max( std::fabs( a[0] - b[0] ) / b[0], ( a.tail< 4 >() - b.tail< 4 >() ).cwiseAbs().maxCoeff() );
}

struct Orbit
{
    std::string name;
    Mean mean;
};

std::vector< Orbit > orbits()
{
    const double rp = radius + 250.0;
    const double ra = radius + 35786.0;
    return {
        { .name = "circle 500 km 53 deg", .mean = elements( radius + 500.0, 0.0, 53.0 * deg, 30.0 * deg, 0.0 ) },
        { .name = "GTO 250 x 35786 km 6 deg",
          .mean = elements( 0.5 * ( rp + ra ), ( ra - rp ) / ( ra + rp ), 6.0 * deg, 0.0, 178.0 * deg ) },
        { .name = "GEO", .mean = elements( 42164.137, 0.0, 0.0, 0.0, 0.0 ) },
        { .name = "Molniya e 0.74 63.4 deg", .mean = elements( 26560.0, 0.74, 63.4 * deg, 40.0 * deg, 270.0 * deg ) },
        { .name = "ellipse 300 x 1500 km 98 deg",
          .mean = elements( radius + 900.0, 600.0 / ( 2.0 * radius + 1800.0 ), 98.0 * deg, 30.0 * deg, 45.0 * deg ) }
    };
}

} // namespace

TEST_CASE( "On a Keplerian orbit the mean is the osculating (spec 0028 test 24)", "[dynamics][means]" )
{
    const dyn::Model kepler = model_of( false );
    const auto f = kepler.dynamics();
    for ( const auto& o : orbits() )
    {
        for ( const double longitude : { 0.3, 2.5, 4.4 } )
        {
            const Vec6d x = dyn::state(
                dyn::Equinoctial< double >{
                    .p = o.mean[0], .f = o.mean[1], .g = o.mean[2], .h = o.mean[3], .k = o.mean[4], .L = longitude },
                mu );
            const auto m = dyn::coasting_mean( f, epoch0(), x, mu );
            INFO( ( m ? std::string{} : m.error().message ) );
            REQUIRE( m );
            const double d = difference( m->elements, o.mean );
            // The mean longitude the osculating one, the longitude of perigee plus the mean anomaly (spec 0032
            // section 7.4): the triangle takes out the equation of the centre, up to 1.6 rad on the Molniya orbit.
            const double perigee = std::atan2( o.mean[2], o.mean[1] );
            const double e = std::hypot( o.mean[1], o.mean[2] );
            const double nu = longitude - perigee;
            const double eccentric = std::atan2( std::sqrt( 1.0 - e * e ) * std::sin( nu ), e + std::cos( nu ) );
            const double lambda =
                std::remainder( perigee + eccentric - e * std::sin( eccentric ) - m->longitude, 2.0 * pi );
            std::println(
                "24: Kepler, {}, L {:.1f}: mean - osculating {:.1e}, the mean longitude's {:.1e} rad", o.name,
                longitude, d, lambda );
            CHECK( d < 5e-11 ); // the integrator's 1e-11
            CHECK( std::fabs( lambda ) < 1e-9 );
            CHECK( m->epoch == epoch0() );
        }
    }
}

TEST_CASE( "The osculating state of mean elements on J2 (spec 0028 test 24)", "[dynamics][means]" )
{
    const dyn::Model j2 = model_of( true );
    const auto f = j2.dynamics();
    for ( const auto& o : orbits() )
    {
        for ( const double longitude : { 0.0, 3.0 } )
        {
            const auto clock = std::chrono::steady_clock::now();
            const auto s = dyn::coasting_state( f, epoch0(), o.mean, longitude, mu );
            const double seconds = std::chrono::duration< double >( std::chrono::steady_clock::now() - clock ).count();
            INFO( ( s ? std::string{} : s.error().message ) );
            REQUIRE( s );
            // The osculating elements' distance from the mean: J2's short-period terms where the state is.
            const auto e = dyn::equinoctial( s->x, mu );
            const Mean osculating{ e.p, e.f, e.g, e.h, e.k };
            const double a_osc = e.p / ( 1.0 - e.f * e.f - e.g * e.g );
            const double a_mean = o.mean[0] / ( 1.0 - o.mean[1] * o.mean[1] - o.mean[2] * o.mean[2] );
            std::println(
                "24: J2, {}, L {:.1f}: {} iterations, residual {:.1e}, {:.3f} s; osculating - mean: a {:+.3f} km, the "
                "others {:.1e}",
                o.name, longitude, s->iterations, s->residual, seconds, a_osc - a_mean,
                ( osculating.tail< 4 >() - o.mean.tail< 4 >() ).cwiseAbs().maxCoeff() );
            CHECK( s->iterations <= 6 );
            CHECK( s->residual <= 1e-10 );
            // The mean of the state found, again.
            const auto back = dyn::coasting_mean( f, epoch0(), s->x, mu );
            REQUIRE( back );
            CHECK( difference( back->elements, o.mean ) <= 1e-10 );
        }
    }
}

TEST_CASE( "The mean turns at the averaged dynamics' J2 rates (spec 0028 test 24)", "[dynamics][means]" )
{
    const dyn::Model j2 = model_of( true );
    const auto f = j2.dynamics();
    for ( const auto& o : orbits() )
    {
        const auto start = dyn::coasting_state( f, epoch0(), o.mean, 1.0, mu );
        REQUIRE( start );
        // Twenty revolutions on, by the same dynamics.
        const double a = o.mean[0] / ( 1.0 - o.mean[1] * o.mean[1] - o.mean[2] * o.mean[2] );
        const double span = 20.0 * 2.0 * pi * std::sqrt( a * a * a / mu );
        const Tdb t1 = epoch0() + tf::Duration::nearest( span ).value();
        const auto flight =
            lunorbit::integrate( f, epoch0(), start->x, t1, dyn::Options{ .rtol = 1e-12, .atol = 1e-12 } );
        REQUIRE( flight );
        const auto later = dyn::coasting_mean( f, t1, Vec6d{ flight->end.x }, mu );
        REQUIRE( later );
        const Mean& m0 = o.mean;
        const Mean& m1 = later->elements;
        // (11): the node at -1.5 c, the longitude of perigee at 0.75 ( 5 c^2 - 1 ) - 1.5 c, of n J2 ( R / p )^2.
        const double t2 = m0[3] * m0[3] + m0[4] * m0[4];
        const double c = ( 1.0 - t2 ) / ( 1.0 + t2 );
        const double factor = std::sqrt( mu / ( a * a * a ) ) * earth_j2 * ( radius / m0[0] ) * ( radius / m0[0] );
        const double node_rate = -1.5 * factor * c;
        const double longitude_rate = 0.75 * factor * ( 5.0 * c * c - 1.0 ) + node_rate;
        const auto turned = [&]( double x0, double y0, double x1, double y1, double rate )
        {
            const double expected = rate * span;
            const double size = std::hypot( x0, y0 );
            if ( size < 1e-9 )
            {
                return std::pair{ std::hypot( x1, y1 ), 0.0 };
            }
            const double angle = std::remainder( std::atan2( y1, x1 ) - std::atan2( y0, x0 ), 2.0 * pi );
            return std::pair{ ( angle - expected ) * size, std::fabs( angle / expected - 1.0 ) };
        };
        const auto [node_off, node_relative] = turned( m0[3], m0[4], m1[3], m1[4], node_rate );
        const auto [perigee_off, perigee_relative] = turned( m0[1], m0[2], m1[1], m1[2], longitude_rate );
        const double dp = ( m1[0] - m0[0] ) / m0[0];
        const double de = std::hypot( m1[1], m1[2] ) - std::hypot( m0[1], m0[2] );
        const double dt = std::hypot( m1[3], m1[4] ) - std::hypot( m0[3], m0[4] );
        std::println(
            "24: J2, {}: 20 revolutions: the node's turn {:+.1e} ({:.1e} of it), the perigee's {:+.1e} ({:.1e} of it); "
            "p {:+.1e}, e {:+.1e}, tan(i/2) {:+.1e}",
            o.name, node_off, node_relative, perigee_off, perigee_relative, dp, de, dt );
        // What (11) leaves out is second order: of the first-order turn, J2 ( R / p )^2 (about 1e-3); a, e and i stay
        // to J2 squared.
        CHECK( node_relative < 3e-3 );
        CHECK( perigee_relative < 3e-3 );
        CHECK( std::fabs( dp ) < 3e-6 );
        CHECK( std::fabs( de ) < 3e-6 );
        CHECK( std::fabs( dt ) < 3e-6 );
    }
}

TEST_CASE( "The numerical mean against the analytical theory's (spec 0028 test 24)", "[dynamics][means]" )
{
    // Near-circular orbits, the analytical theory's domain (spec 0021 (5)): the two first-order means differ in the
    // second order.
    const dyn::Model j2 = model_of( true );
    const auto f = j2.dynamics();
    const dyn::ZonalJ2Field field{ .j2 = earth_j2, .radius = radius };
    for ( const double inclination : { 0.0, 53.0, 98.0 } )
    {
        const Mean mean = elements( radius + 500.0, 1e-3, inclination * deg, 30.0 * deg, 60.0 * deg );
        const auto s = dyn::coasting_state( f, epoch0(), mean, 0.7, mu );
        REQUIRE( s );
        const auto analytical = dyn::analytical_mean_elements( s->x, mu, field );
        const double e2 = analytical.ex * analytical.ex + analytical.ey * analytical.ey;
        const double t = std::tan( analytical.i / 2.0 );
        const double cn = std::cos( analytical.raan );
        const double sn = std::sin( analytical.raan );
        const Mean theirs{ analytical.a * ( 1.0 - e2 ), analytical.ex * cn - analytical.ey * sn,
                           analytical.ex * sn + analytical.ey * cn, t * cn, t * sn };
        const auto e = dyn::equinoctial( s->x, mu );
        const Mean osculating{ e.p, e.f, e.g, e.h, e.k };
        std::println(
            "24: {:4.1f} deg: numerical - analytical: p {:+.3f} m, f {:+.1e}, g {:+.1e}, h {:+.1e}, k {:+.1e}; the "
            "short-period terms {:.1e}",
            inclination, ( mean[0] - theirs[0] ) * 1e3, mean[1] - theirs[1], mean[2] - theirs[2], mean[3] - theirs[3],
            mean[4] - theirs[4], difference( osculating, mean ) );
        CHECK( difference( mean, theirs ) < 0.05 * difference( osculating, mean ) );
        // The mean longitude (spec 0032 section 7.4) against the theory's node plus its mean argument of latitude
        // omega + M, both against the osculating one's ( the short-period terms of the longitude ).
        const auto ours = dyn::coasting_mean( f, epoch0(), s->x, mu );
        REQUIRE( ours );
        const double theirs_longitude = analytical.raan + analytical.lambda;
        const auto osculating_elements = dyn::elements( s->x, mu );
        const double osculating_longitude =
            osculating_elements.raan + dyn::mean_argument_of_latitude( osculating_elements );
        const double apart = std::fabs( std::remainder( ours->longitude - theirs_longitude, 2.0 * pi ) );
        const double short_period = std::fabs( std::remainder( osculating_longitude - theirs_longitude, 2.0 * pi ) );
        std::println(
            "24: {:4.1f} deg: the mean longitude, numerical - analytical {:.1e} rad; the short-period terms {:.1e}",
            inclination, apart, short_period );
        CHECK( apart < 0.05 * short_period );
    }
}

} // namespace lunorbit_unity_id
