// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Spec 0028 increment 1: the equinoctial elements, Gauss's equations, the averaged dynamics under the costates' law
// (tests 1 to 6): the elements' round trips, Gauss's equations against dual numbers through the Cartesian
// conversion, the law's rates and their average against an independent mpmath evaluation
// (oracle/independent/gen_averaged_reference.py), the quadrature's convergence in its number of points, ten days
// against the full dynamics' mean elements, the partials against central differences, and the cost of a month.

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <numbers>
#include <print>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/averaged.hpp"
#include "lunorbit/dynamics/elements.hpp"
#include "lunorbit/dynamics/empirical.hpp"
#include "lunorbit/dynamics/equinoctial.hpp"
#include "lunorbit/dynamics/host/averaged.hpp"
#include "lunorbit/dynamics/host/equinoctial_means.hpp"
#include "lunorbit/dynamics/host/integrate.hpp"
#include "lunorbit/dynamics/host/mean_elements.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/low_precision_bodies.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/host/dynamic.hpp"
#include "lunorbit/time_frames/host/epoch_text.hpp"

#include "averaged_support.hpp"

namespace lunorbit_unity_id
{

namespace dyn = lunorbit::dynamics;
namespace tf = lunorbit::time_frames;
using lunorbit::Vec3d;
using lunorbit::Vec6d;
using Tdb = tf::Epoch< tf::TimeScale::TDB >;
using namespace tf::literals;

namespace
{

constexpr double mu = 398600.4415;
constexpr double pi = std::numbers::pi;
constexpr double deg = pi / 180.0;

[[maybe_unused]] Tdb epoch0()
{
    return tf::parse_epoch< tf::TimeScale::TDB >( "2026-01-01T00:00:00 TDB" ).value();
}

// A state from spec 0021's elements (a, e cos omega, e sin omega, i, the node, the argument of latitude).
Vec6d state_of( double a, double e, double i, double raan, double argp, double nu )
{
    return dyn::state(
        dyn::Elements< double >{
            .a = a, .ex = e * std::cos( argp ), .ey = e * std::sin( argp ), .i = i, .raan = raan, .u = argp + nu },
        mu );
}

double wrapped( double angle )
{
    return std::remainder( angle, 2.0 * pi );
}

// Test 1 on one orbit: the round trip's relative error, and (5) against spec 0021's elements by its relations,
// f + i g = e exp( i ( omega + Omega ) ), h + i k = tan( i / 2 ) exp( i Omega ), L = Omega + u.
std::pair< double, double > round_trip( double e, double i_deg, double nu )
{
    const double a = 7000.0 / ( 1.0 - e );
    const double raan = 0.7;
    const double argp = 2.1;
    const Vec6d x = state_of( a, e, i_deg * deg, raan, argp, nu );
    const auto el = dyn::equinoctial( x, mu );
    const Vec6d back = dyn::state( el, mu );
    const double trip = std::max(
        ( back.head< 3 >() - x.head< 3 >() ).norm() / x.head< 3 >().norm(),
        ( back.tail< 3 >() - x.tail< 3 >() ).norm() / x.tail< 3 >().norm() );
    const double t = std::tan( i_deg * deg / 2.0 );
    const std::array< double, 4 > expected{ e * std::cos( argp + raan ), e * std::sin( argp + raan ),
                                            t * std::cos( raan ), t * std::sin( raan ) };
    const std::array< double, 4 > got{ el.f, el.g, el.h, el.k };
    double relation = std::fabs( el.p - a * ( 1.0 - e * e ) ) / el.p;
    for ( std::size_t j = 0; j < 4; ++j )
    {
        relation = std::max( relation, std::fabs( got[j] - expected[j] ) / std::max( 1.0, std::fabs( t ) ) );
    }
    return { trip, std::max( relation, std::fabs( wrapped( el.L - ( raan + argp + nu ) ) ) ) };
}

// Test 2 on one orbit: Gauss's rows against d( elements ) / d( velocity ) by dual numbers turned into the RTN axes
// (each row against its largest entry), and L's rate against the Keplerian motion through the same partials.
std::pair< double, double > gauss_errors( double e, double i_deg, double nu )
{
    using D6 = lunorbit::math::Dual< double, lunorbit::math::Static< 6 > >;
    const Vec6d x = state_of( 7500.0 / ( 1.0 - e ), e, i_deg * deg, -1.1, 0.4, nu );
    lunorbit::Vec< D6, 6 > xd;
    for ( int c = 0; c < 6; ++c )
    {
        xd[c] = D6{ x[c] };
        xd[c].d[static_cast< std::size_t >( c )] = 1.0;
    }
    const auto eld = dyn::equinoctial( xd, mu );
    const std::array< D6, 6 > rows{ eld.p, eld.f, eld.g, eld.h, eld.k, eld.L };
    const auto gauss = dyn::gauss_equations( dyn::equinoctial( x, mu ), mu );
    const auto [axes] = dyn::rtn_axes( Vec3d{ x.head< 3 >() }, Vec3d{ x.tail< 3 >() } );
    // The velocity's columns of each row, as a vector.
    const auto velocity_columns = [&]( std::size_t j ) { return Vec3d{ rows[j].d[3], rows[j].d[4], rows[j].d[5] }; };
    double worst_b = 0.0;
    for ( std::size_t j = 0; j < 6; ++j )
    {
        const Vec3d jv = velocity_columns( j );
        const Vec3d by_ad{ jv.dot( axes[0] ), jv.dot( axes[1] ), jv.dot( axes[2] ) };
        worst_b = std::max( worst_b, ( gauss.b[j] - by_ad ).cwiseAbs().maxCoeff() / by_ad.cwiseAbs().maxCoeff() );
    }
    const double r = x.head< 3 >().norm();
    const Vec3d gravity = -mu / ( r * r * r ) * x.head< 3 >();
    const Vec3d jr{ rows[5].d[0], rows[5].d[1], rows[5].d[2] };
    const double l_rate = jr.dot( x.tail< 3 >() ) + velocity_columns( 5 ).dot( gravity );
    return { worst_b, std::fabs( gauss.l_rate - l_rate ) / l_rate };
}

} // namespace

TEST_CASE( "Equinoctial elements: to and from Cartesian (spec 0028 test 1)", "[dynamics][averaged]" )
{
    double worst = 0.0;
    double worst_relation = 0.0;
    for ( const double e : { 0.0, 1e-4, 0.1, 0.5, 0.9 } )
    {
        for ( const double i : { 0.01, 28.5, 53.0, 97.4, 120.0, 179.0 } )
        {
            for ( const double nu : { 0.0, 1.3, 3.1, 5.0 } )
            {
                const auto [trip, relation] = round_trip( e, i, nu );
                worst = std::max( worst, trip );
                worst_relation = std::max( worst_relation, relation );
            }
        }
    }
    std::println(
        "1: the round trip within {:.1e} relative, the relations of (5) within {:.1e}", worst, worst_relation );
    CHECK( worst < 1e-13 );
    CHECK( worst_relation < 1e-12 );
}

TEST_CASE( "Gauss's equations against dual numbers through the conversion (spec 0028 test 2)", "[dynamics][averaged]" )
{
    double worst_b = 0.0;
    double worst_l = 0.0;
    for ( const double e : { 0.0, 0.01, 0.3, 0.7 } )
    {
        for ( const double i : { 0.5, 53.0, 97.4, 150.0 } )
        {
            for ( const double nu : { 0.2, 2.5, 4.4 } )
            {
                const auto [b, l] = gauss_errors( e, i, nu );
                worst_b = std::max( worst_b, b );
                worst_l = std::max( worst_l, l );
            }
        }
    }
    std::println( "2: B within {:.1e} of each row's largest, L's Keplerian rate within {:.1e}", worst_b, worst_l );
    CHECK( worst_b < 1e-12 );
    CHECK( worst_l < 1e-13 );
}

namespace
{

// The law's rates at a point and their average against a reference file's (averaged_support.hpp's check_law_rates).
void law_rates_against( const dyn::test::LawReference& reference, double instant_limit, double average_limit )
{
    double worst_instant = 0.0;
    const auto& instant = reference.data["instant"];
    for ( std::size_t c = 0; c < instant.size(); ++c )
    {
        worst_instant = std::max( worst_instant, reference.instant_error( instant[c] ) );
    }
    // The average against the time average of the reference's instantaneous rates (the smooth laws).
    double worst_average = 0.0;
    const auto& averages = reference.data["time_averages"];
    for ( std::size_t c = 0; c < averages.size(); ++c )
    {
        const auto [x, lambda] = dyn::test::LawReference::state_and_law( averages[c] );
        const auto ours = dyn::averaged_rates( x, lambda, reference.model( 0.0, 1024 ) );
        worst_average = std::max(
            worst_average,
            reference.error( x, ours, dyn::test::LawReference::vector_of( averages[c]["time_average"], 7 ) ) );
    }
    std::println( "3: the instantaneous rates within {:.1e} of the reference's", worst_instant );
    std::println(
        "3: the average within {:.1e} of the time average of the reference's instantaneous rates", worst_average );
    CHECK( worst_instant < instant_limit );
    CHECK( worst_average < average_limit );
}

} // namespace

TEST_CASE( "The law at a point and the average against the reference (spec 0028 test 3)", "[dynamics][averaged]" )
{
    // Measured 1.1e-15 at the points and 1.9e-14 for the averages.
    law_rates_against( dyn::test::LawReference{ LUNORBIT_AVERAGED_REFERENCE_PATH }, 1e-14, 1e-13 );
}

namespace
{

// Test 3's orbits, from a circle to a GTO-like ellipse (a [km], e, i, the node and the longitude of perigee [deg]),
// and its laws: tangential, in the plane, mixed, out of the plane.
constexpr std::array< std::array< double, 5 >, 5 > law_orbits{ { { 6878.137, 0.0, 53.0, 30.0, 0.0 },
                                                                 { 6878.137, 0.001, 97.4, -60.0, 40.0 },
                                                                 { 7378.137, 0.05, 0.5, 120.0, -100.0 },
                                                                 { 12000.0, 0.3, 28.5, 10.0, 200.0 },
                                                                 { 24400.0, 0.7, 7.0, 45.0, 180.0 } } };
constexpr std::array< std::array< double, 5 >, 4 > laws{ { { 1.0, 0.0, 0.0, 0.0, 0.0 },
                                                           { 1e-3, 1.0, -0.5, 0.0, 0.0 },
                                                           { 1e-3, 0.3, 0.2, 20.0, -10.0 },
                                                           { 0.0, 0.0, 0.0, 1.0, 2.0 } } };

// The orbit's averaged state with a mass of 150 kg.
dyn::AveragedState< double > law_state( const std::array< double, 5 >& orbit )
{
    const double perigee = orbit[4] * deg;
    const double t = std::tan( orbit[2] * deg / 2.0 );
    dyn::AveragedState< double > x;
    x << orbit[0] * ( 1.0 - orbit[1] * orbit[1] ), orbit[1] * std::cos( perigee ), orbit[1] * std::sin( perigee ),
        t * std::cos( orbit[3] * deg ), t * std::sin( orbit[3] * deg ), 150.0;
    return x;
}

// 15 mN at 1500 s, no J2.
dyn::AveragedModel law_model( int samples )
{
    return {
        .mu = mu, .j2 = 0.0, .radius = 6378.137, .thrust = 1.5e-5, .exhaust = 9.80665e-3 * 1500.0, .samples = samples
    };
}

// The error in units of the rates' own scale: ( T / m ) sqrt( p / mu ) for f, g, h, k, twice p times it for p, and
// the mass's rate.
double rate_error(
    const dyn::AveragedState< double >& x, const dyn::AveragedState< double >& ours,
    const dyn::AveragedState< double >& reference, const dyn::AveragedModel& m )
{
    const double scale = m.thrust / x[5] * std::sqrt( x[0] / mu );
    double e = std::fabs( ours[0] - reference[0] ) / ( 2.0 * x[0] * scale );
    for ( int j = 1; j < 5; ++j )
    {
        e = std::max( e, std::fabs( ours[j] - reference[j] ) / scale );
    }
    return std::max( e, std::fabs( ours[5] - reference[5] ) / ( m.thrust / m.exhaust ) );
}

} // namespace

TEST_CASE( "The quadrature's convergence in the number of points (spec 0028 test 3)", "[dynamics][averaged]" )
{
    // Against 16384 points: the smooth laws (tangential, in the plane), the steep one (mixed: the direction turns fast
    // where the in-plane part is small), and the thrust that flips across the plane twice a revolution (out of it).
    const std::array< int, 6 > points{ 16, 32, 64, 128, 256, 1024 };
    std::array< std::array< double, 4 >, 6 > by_law{};
    for ( const auto& orbit : law_orbits )
    {
        const auto x = law_state( orbit );
        for ( std::size_t law = 0; law < laws.size(); ++law )
        {
            dyn::Costates< double > lambda;
            lambda << laws[law][0], laws[law][1], laws[law][2], laws[law][3], laws[law][4];
            const auto truth = dyn::averaged_rates( x, lambda, law_model( 16384 ) );
            for ( std::size_t n = 0; n < points.size(); ++n )
            {
                const dyn::AveragedModel m = law_model( points[n] );
                by_law[n][law] =
                    std::max( by_law[n][law], rate_error( x, dyn::averaged_rates( x, lambda, m ), truth, m ) );
            }
        }
    }
    for ( std::size_t n = 0; n < points.size(); ++n )
    {
        std::println(
            "3: {:5} points: tangential {:.1e}, in plane {:.1e}, mixed {:.1e}, out of plane {:.1e}", points[n],
            by_law[n][0], by_law[n][1], by_law[n][2], by_law[n][3] );
    }
    CHECK( by_law[2][0] < 1e-12 ); // 64 points: the smooth laws converged
    CHECK( by_law[2][1] < 1e-12 );
    CHECK( by_law[4][2] < 1e-4 ); // 256 points: the steep law
    CHECK( by_law[5][2] < 1e-12 );
    CHECK( by_law[5][3] < 3e-3 ); // the flip: 1 / N
}

namespace
{

// Spec 0028 test 4's satellite (case 1's reference): 150 kg, 15 mN at 1500 s, from 500 km at 53 degrees.
constexpr double thrust_kn = 1.5e-5;
constexpr double exhaust = 9.80665e-3 * 1500.0;
constexpr double mass0 = 150.0;
constexpr double j2_earth = 1.0826359e-3;
constexpr double radius_earth = 6378.1363;

const dyn::Model& j2_model()
{
    static const dyn::Model m = []
    {
        dyn::ModelDescription d;
        d.bodies = { { .name = "Earth", .naif_id = 399, .gm = mu, .radius = radius_earth, .j2 = j2_earth } };
        d.dynamics = { .name = "J2",
                       .center = "Earth",
                       .forces = { dyn::PointMass{ .body = "Earth" }, dyn::ZonalJ2{ .body = "Earth" } } };
        return dyn::build( std::move( d ) ).value();
    }();
    return m;
}

// The averaged state of spec 0021's mean elements and the mass.
dyn::AveragedState< double > averaged_of( const dyn::Elements< double >& el, double mass )
{
    const double e2 = el.ex * el.ex + el.ey * el.ey;
    const double t = std::tan( el.i / 2.0 );
    dyn::AveragedState< double > x;
    x << el.a * ( 1.0 - e2 ), el.ex * std::cos( el.raan ) - el.ey * std::sin( el.raan ),
        el.ex * std::sin( el.raan ) + el.ey * std::cos( el.raan ), t * std::cos( el.raan ), t * std::sin( el.raan ),
        mass;
    return x;
}

// a, e, i and the node of an averaged state.
std::array< double, 4 > classical( const dyn::AveragedState< double >& x )
{
    const double e2 = x[1] * x[1] + x[2] * x[2];
    return { x[0] / ( 1.0 - e2 ), std::sqrt( e2 ), 2.0 * std::atan( std::hypot( x[3], x[4] ) ),
             std::atan2( x[4], x[3] ) };
}

} // namespace

TEST_CASE( "Averaged against the full dynamics over ten days (spec 0028 test 4)", "[dynamics][averaged]" )
{
    const Tdb t0 = epoch0();
    const double flow = thrust_kn / exhaust;
    const Vec6d x0 = state_of( radius_earth + 500.0, 1e-3, 53.0 * deg, 30.0 * deg, 40.0 * deg, 0.0 );
    const dyn::AveragedModel model{
        .mu = mu, .j2 = j2_earth, .radius = radius_earth, .thrust = thrust_kn, .exhaust = exhaust
    };
    // Tangential thrust, and a law that turns the plane as it raises (the costates of h and k along the node's
    // direction, sized so that the out-of-plane part is comparable to the in-plane one).
    const std::array< std::pair< const char*, dyn::Costates< double > >, 2 > laws{
        std::pair{ "tangential", dyn::Costates< double >{ 1.0, 0.0, 0.0, 0.0, 0.0 } },
        std::pair{ "raise and turn", dyn::Costates< double >{ 1.0, 0.0, 0.0, 6.0 * std::cos( 30.0 * deg ),
                                                              6.0 * std::sin( 30.0 * deg ) } }
    };
    for ( const auto& [name, lambda] : laws )
    {
        // The full dynamics with the law flown on the osculating state.
        const auto gravity = j2_model().dynamics();
        const auto flown = [&]( const Tdb& t_ref, double dt, const Vec6d& x ) -> decltype( gravity( t_ref, dt, x ) )
        {
            auto xdot = gravity( t_ref, dt, x );
            if ( !xdot )
            {
                return xdot;
            }
            const auto el = dyn::equinoctial( x, mu );
            const auto law = dyn::steering( dyn::gauss_equations( el, mu ), lambda, el.p );
            const auto [axes] = dyn::rtn_axes( Vec3d{ x.head< 3 >() }, Vec3d{ x.tail< 3 >() } );
            const double m = mass0 - flow * ( ( t_ref - t0 ).to_seconds() + dt );
            for ( int k = 0; k < 3; ++k )
            {
                ( *xdot )[3 + k] +=
                    thrust_kn / m *
                    ( axes[0][k] * law.direction[0] + axes[1][k] * law.direction[1] + axes[2][k] * law.direction[2] );
            }
            return xdot;
        };
        const auto full =
            lunorbit::integrate( flown, t0, x0, t0 + 11_day, dyn::Options{ .rtol = 1e-12, .atol = 1e-12 } );
        REQUIRE( full );
        // The averaged propagation from the mean elements of the first nodal period.
        const auto first = dyn::mean_elements( *full, mu, t0 ).value();
        const auto mass_at = [&]( const Tdb& t ) { return mass0 - flow * ( t - t0 ).to_seconds(); };
        const dyn::AdjointNodes< double > adjoint{ .epochs = { first.epoch }, .values = { lambda } };
        const auto start = averaged_of( first.elements, mass_at( first.epoch ) );
        const auto c0 = classical( start );
        std::println( "4: {}:", name );
        std::array< double, 4 > worst{};
        for ( const double days : { 2.5, 5.0, 7.5, 10.0 } )
        {
            const auto mean =
                dyn::mean_elements( *full, mu, t0 + tf::Duration::nearest( days * 86400.0 ).value() ).value();
            const auto averaged = dyn::propagate_averaged( model, adjoint, first.epoch, start, mean.epoch ).value();
            const auto ours = classical( averaged.end() );
            const auto theirs = classical( averaged_of( mean.elements, mass_at( mean.epoch ) ) );
            const std::array< double, 4 > d{ ( ours[0] - theirs[0] ) * 1e3, ours[1] - theirs[1],
                                             ( ours[2] - theirs[2] ) / deg, wrapped( ours[3] - theirs[3] ) / deg };
            std::println(
                "   day {:4.1f}: a {:+.0f} km, i {:+.4f} deg, node {:+.2f} deg; averaged - full: a {:+8.2f} m, e "
                "{:+.2e}, "
                "i {:+.5f} deg, node {:+.5f} deg",
                days, theirs[0] - c0[0], ( theirs[2] - c0[2] ) / deg, wrapped( theirs[3] - c0[3] ) / deg, d[0], d[1],
                d[2], d[3] );
            for ( std::size_t j = 0; j < 4; ++j )
            {
                worst[j] = std::max( worst[j], std::fabs( d[j] ) );
            }
        }
        std::println(
            "4: {}: worst a {:.2f} m, e {:.1e}, i {:.5f} deg, node {:.5f} deg", name, worst[0], worst[1], worst[2],
            worst[3] );
        // First-order averaging: the errors a small share of what the thrust and J2 change (the node's mostly J2's
        // second-order secular rate, 4.9e-4 of its regression here, not in (11)).
        const auto last =
            classical( averaged_of( dyn::mean_elements( *full, mu, t0 + 10_day ).value().elements, mass0 ) );
        CHECK( worst[0] < 1e-3 * std::fabs( last[0] - c0[0] ) * 1e3 );
        CHECK( worst[1] < 1e-6 );
        CHECK( worst[2] < std::max( 1e-3 * std::fabs( last[2] - c0[2] ) / deg, 1e-6 ) );
        CHECK( worst[3] < 1e-3 * std::fabs( wrapped( last[3] - c0[3] ) ) / deg );
    }
}

TEST_CASE( "The averaged propagation's partials (spec 0028 test 5)", "[dynamics][averaged]" )
{
    using D = lunorbit::math::Dual< double, lunorbit::math::Dynamic >;
    constexpr std::size_t columns = 16; // the start's six, two nodes' five costates
    const Tdb t0 = epoch0();
    const Tdb t1 = t0 + 10_day;
    const dyn::AveragedModel model{
        .mu = mu, .j2 = j2_earth, .radius = radius_earth, .thrust = thrust_kn, .exhaust = exhaust
    };
    dyn::AveragedState< double > x0;
    x0 << 6900.0, 1e-3, -5e-4, 0.4, 0.25, mass0;
    const std::array< dyn::Costates< double >, 2 > nodes{ dyn::Costates< double >{ 1.0, 0.05, -0.02, 5.0, 3.0 },
                                                          dyn::Costates< double >{ 1.0, -0.03, 0.04, 4.0, 2.0 } };
    const auto seeded = []( double v, std::size_t j )
    {
        D out{ v };
        out.d.resize( columns );
        out.d[j] = 1.0;
        return out;
    };
    dyn::AveragedState< D > xd;
    for ( int c = 0; c < 6; ++c )
    {
        xd[c] = seeded( x0[c], static_cast< std::size_t >( c ) );
    }
    dyn::AdjointNodes< D > adjoint{ .epochs = { t0, t0 + 5_day } };
    for ( std::size_t n = 0; n < 2; ++n )
    {
        dyn::Costates< D > v;
        for ( int j = 0; j < 5; ++j )
        {
            v[j] = seeded( nodes[n][j], 6 + 5 * n + static_cast< std::size_t >( j ) );
        }
        adjoint.values.push_back( v );
    }
    const dyn::Options tight{ .rtol = 1e-13, .atol = 1e-13 };
    const auto end = dyn::propagate_averaged( model, adjoint, t0, xd, t1, tight ).value().end();
    // Central differences of the same propagation in doubles.
    const auto run = [&]( std::size_t column, double h )
    {
        dyn::AveragedState< double > x = x0;
        std::array< dyn::Costates< double >, 2 > values = nodes;
        if ( column < 6 )
        {
            x[static_cast< Eigen::Index >( column )] += h;
        }
        else
        {
            values[( column - 6 ) / 5][static_cast< Eigen::Index >( ( column - 6 ) % 5 )] += h;
        }
        const dyn::AdjointNodes< double > a{ .epochs = { t0, t0 + 5_day }, .values = { values[0], values[1] } };
        return dyn::propagate_averaged( model, a, t0, x, t1, tight ).value().end();
    };
    const std::array< double, 6 > steps{ 1e-3, 1e-7, 1e-7, 1e-7, 1e-7, 1e-3 };
    double worst = 0.0;
    for ( std::size_t column = 0; column < columns; ++column )
    {
        const double h = column < 6 ? steps[column] : 1e-5;
        const dyn::AveragedState< double > plus = run( column, h );
        const dyn::AveragedState< double > minus = run( column, -h );
        const dyn::AveragedState< double > difference = ( plus - minus ) / ( 2.0 * h );
        for ( int i = 0; i < 6; ++i )
        {
            // Each element's row against its largest partial.
            double row = 0.0;
            for ( std::size_t j = 0; j < columns; ++j )
            {
                row = std::max( row, std::fabs( end[i].d.get( j ) ) * ( j < 6 ? steps[j] : 1e-5 ) );
            }
            const double scaled = std::fabs( end[i].d.get( column ) - difference[i] ) * h;
            worst = std::max( worst, row > 0.0 ? scaled / row : 0.0 );
        }
    }
    std::println( "5: the partials within {:.1e} of each row's largest (in units of the steps)", worst );
    CHECK( worst < 1e-6 );
}

TEST_CASE( "The cost of a month averaged (spec 0028 test 6)", "[dynamics][averaged]" )
{
    const Tdb t0 = epoch0();
    const dyn::AveragedModel model{
        .mu = mu, .j2 = j2_earth, .radius = radius_earth, .thrust = thrust_kn, .exhaust = exhaust
    };
    dyn::AveragedState< double > x0;
    x0 << radius_earth + 500.0, 0.0, 0.0, std::tan( 26.5 * deg ), 0.0, mass0;
    const dyn::AdjointNodes< double > tangential{ .epochs = { t0 },
                                                  .values = { dyn::Costates< double >{ 1.0, 0.0, 0.0, 0.0, 0.0 } } };
    const auto clock = std::chrono::steady_clock::now();
    const auto arc = dyn::propagate_averaged( model, tangential, t0, x0, t0 + 30_day ).value();
    const double seconds = std::chrono::duration< double >( std::chrono::steady_clock::now() - clock ).count();
    const auto end = classical( arc.end() );
    std::println(
        "6: 30 days at 256 points: {:.1f} ms, {} steps, {} evaluations; a {:.1f} km higher, {:.3f} kg spent",
        seconds * 1e3, arc.pieces.front().steps, arc.pieces.front().evaluations, end[0] - x0[0], mass0 - arc.end()[5] );
    CHECK( arc.end()[0] > x0[0] );
}

namespace
{

// Revision 22: the eccentricity, the argument of perigee and their rates, and the inclination's rate, of an averaged
// state and its rates (f + i g = e exp( i ( omega + Omega ) ), h + i k = tan( i / 2 ) exp( i Omega )).
struct Apsides
{
    double e;
    double omega;
    double e_rate;
    double omega_rate;
    double i_rate;
};

Apsides apsides( const dyn::AveragedState< double >& x, const dyn::AveragedState< double >& r )
{
    const double f = x[1];
    const double g = x[2];
    const double h = x[3];
    const double k = x[4];
    const double e = std::hypot( f, g );
    const double t2 = h * h + k * k;
    const double node_rate = ( h * r[4] - k * r[3] ) / t2;
    const double t = std::sqrt( t2 );
    return { .e = e,
             .omega = wrapped( std::atan2( g, f ) - std::atan2( k, h ) ),
             .e_rate = e > 0.0 ? ( f * r[1] + g * r[2] ) / e : std::hypot( r[1], r[2] ),
             .omega_rate = e > 0.0 ? ( f * r[2] - g * r[1] ) / ( e * e ) - node_rate : 0.0,
             .i_rate = 2.0 / ( 1.0 + t2 ) * ( h * r[3] + k * r[4] ) / t };
}

// EIGEN-5C's J3 (-C30 sqrt( 7 )), and a coast's model of J2 and J3 at 256 points.
constexpr double j3_earth = -2.53254e-6;

dyn::AveragedModel zonal_coast( double j3 )
{
    return dyn::AveragedModel{
        .mu = mu, .j2 = j2_earth, .radius = radius_earth, .thrust = 0.0, .exhaust = exhaust, .samples = 256, .j3 = j3
    };
}

} // namespace

TEST_CASE( "J3's forcing and the frozen eccentricity (spec 0028 test 51)", "[dynamics][averaged][forces]" )
{
    // 1000 km and 53.1 deg: the first-order frozen eccentricity e_f = -J3 / ( 2 J2 ) ( R / a ) sin i at omega = 90
    // deg, where J2's turn of the eccentricity vector balances J3's forcing.
    const double a = radius_earth + 1000.0;
    const double i = 53.1 * deg;
    const double frozen = -j3_earth / ( 2.0 * j2_earth ) * ( radius_earth / a ) * std::sin( i );
    const dyn::Costates< double > lambda{ 1.0, 0.0, 0.0, 0.0, 0.0 };
    const auto at = [&]( double e, double omega, double j3 )
    {
        const auto x = averaged_of(
            dyn::Elements< double >{ .a = a,
                                     .ex = e * std::cos( omega ),
                                     .ey = e * std::sin( omega ),
                                     .i = i,
                                     .raan = 30.0 * deg,
                                     .u = 0.0 },
            mass0 );
        return std::pair{ x, dyn::averaged_rates( x, lambda, zonal_coast( j3 ) ) };
    };
    const auto [x2, r2] = at( frozen, 90.0 * deg, 0.0 );
    const double turn = apsides( x2, r2 ).omega_rate; // J2's apsidal rate
    const auto [xf, rf] = at( frozen, 90.0 * deg, j3_earth );
    const Apsides still = apsides( xf, rf );
    // At e = 0: J3 alone forces the eccentricity vector, along omega = 0 (the node's direction in f, g).
    const auto [x0, r0] = at( 0.0, 0.0, j3_earth );
    const double forcing = std::hypot( r0[1], r0[2] );
    const double direction = wrapped( std::atan2( r0[2], r0[1] ) - 30.0 * deg );
    std::println(
        "51: e_f {:.4e}; J2's apsidal rate {:.4f} deg/day; at e_f, omega 90 deg: e rate {:+.2e} of e_f's turn, omega "
        "rate {:+.2e} of J2's; at e = 0 the forcing {:.4e}/day ({:.5f} of e_f's turn) along {:+.4f} deg from the node",
        frozen, turn * 86400.0 / deg, still.e_rate / ( frozen * turn ), still.omega_rate / turn, forcing * 86400.0,
        forcing / ( frozen * turn ), direction / deg );
    CHECK( frozen > 7e-4 );
    CHECK( std::fabs( still.e_rate ) < 0.01 * frozen * std::fabs( turn ) );
    CHECK( std::fabs( still.omega_rate ) < 0.01 * std::fabs( turn ) );
    CHECK( std::fabs( forcing / ( frozen * turn ) - 1.0 ) < 0.01 );
    CHECK( std::fabs( direction ) < 0.5 * deg );
    // J3 alone adds nothing to a or i (its potential is the latitude's, averaged: no secular a, and i's long-period
    // rate vanishes with e).
    CHECK( std::fabs( r0[0] ) < 1e-15 * a );
    CHECK( std::fabs( apsides( x0, r0 ).i_rate ) < 1e-20 );
}

TEST_CASE( "The frozen orbit kept, the free one circulating (spec 0028 test 52)", "[dynamics][averaged][forces]" )
{
    const double a = radius_earth + 1000.0;
    const double i = 53.1 * deg;
    const double frozen = -j3_earth / ( 2.0 * j2_earth ) * ( radius_earth / a ) * std::sin( i );
    const Tdb t0 = epoch0();
    const dyn::AdjointNodes< double > law{ .epochs = { t0 }, .values = { { 1.0, 0.0, 0.0, 0.0, 0.0 } } };
    const auto start = [&]( double e )
    {
        return averaged_of(
            dyn::Elements< double >{ .a = a, .ex = 0.0, .ey = e, .i = i, .raan = 30.0 * deg, .u = 0.0 }, mass0 );
    };
    const auto kept = dyn::propagate_averaged( zonal_coast( j3_earth ), law, t0, start( frozen ), t0 + 100_day );
    const auto free = dyn::propagate_averaged( zonal_coast( j3_earth ), law, t0, start( 1e-9 ), t0 + 100_day );
    REQUIRE( kept );
    REQUIRE( free );
    double e_off = 0.0;
    double omega_off = 0.0;
    double e_most = 0.0;
    const dyn::AveragedState< double > zero = dyn::AveragedState< double >::Zero();
    for ( int day = 0; day <= 100; ++day )
    {
        const Tdb t = t0 + tf::Duration::from_days( day );
        const Apsides k = apsides( kept->state( t ).value(), zero );
        e_off = std::max( e_off, std::fabs( k.e - frozen ) / frozen );
        omega_off = std::max( omega_off, std::fabs( wrapped( k.omega - 90.0 * deg ) ) );
        e_most = std::max( e_most, apsides( free->state( t ).value(), zero ).e );
    }
    std::println(
        "52: 100 days from e_f: e within {:.2e} of it, omega within {:.3f} deg of 90; from e = 0, e up to {:.4f} of 2 "
        "e_f",
        e_off, omega_off / deg, e_most / ( 2.0 * frozen ) );
    CHECK( e_off < 0.02 );
    CHECK( omega_off < 2.0 * deg );
    CHECK( std::fabs( e_most / ( 2.0 * frozen ) - 1.0 ) < 0.03 );
}

TEST_CASE( "Drag on a circle (spec 0028 test 53)", "[dynamics][averaged][forces]" )
{
    // 500 km, 53 deg, 150 kg, c_D A 2.2 m^2: the atmosphere at rest and a sphere, then rotating and flattened.
    const double a = radius_earth + 500.0;
    const double i = 53.0 * deg;
    const dyn::AveragedDrag still{ .cd_area = 2.2e-6,
                                   .reference_height = 500.0,
                                   .reference_density = 6.967e-4,
                                   .scale_height = 63.822,
                                   .rotation = 0.0,
                                   .flattening = 0.0 };
    const auto model = [&]( const dyn::AveragedDrag& d )
    {
        return dyn::AveragedModel{
            .mu = mu, .radius = radius_earth, .thrust = 0.0, .exhaust = exhaust, .samples = 256, .drag = d
        };
    };
    const auto x = averaged_of(
        dyn::Elements< double >{ .a = a, .ex = 0.0, .ey = 0.0, .i = i, .raan = 30.0 * deg, .u = 0.0 }, mass0 );
    const dyn::Costates< double > lambda{ 1.0, 0.0, 0.0, 0.0, 0.0 };
    const auto r = dyn::averaged_rates( x, lambda, model( still ) );
    const double expected = -still.reference_density * still.cd_area / mass0 * std::sqrt( mu * a );
    // The rotating, flattened atmosphere by a quadrature over the argument of latitude of the circle's own RTN
    // velocity: d a / d t = 2 sqrt( a^3 / mu ) a_T, d i / d t = r cos u a_N / h.
    dyn::AveragedDrag turning = still;
    turning.rotation = 7.292115e-5;
    turning.flattening = 1.0 / 298.257223563;
    const auto rt = dyn::averaged_rates( x, lambda, model( turning ) );
    const int n = 20000;
    const double v = std::sqrt( mu / a );
    double a_rate = 0.0;
    double i_rate = 0.0;
    for ( int k = 0; k < n; ++k )
    {
        const double u = 2.0 * pi * k / n;
        const double s = std::sin( i ) * std::sin( u );
        const double height = a - radius_earth * ( 1.0 - turning.flattening * s * s );
        const double rho =
            turning.reference_density * std::exp( -( height - turning.reference_height ) / turning.scale_height );
        const double vt = v - turning.rotation * a * std::cos( i );
        const double vn = turning.rotation * a * std::sin( i ) * std::cos( u );
        const double c = -0.5 * rho * turning.cd_area / mass0 * std::hypot( vt, vn );
        a_rate += 2.0 * std::sqrt( a * a * a / mu ) * c * vt / n;
        i_rate += a * std::cos( u ) * c * vn / std::sqrt( mu * a ) / n;
    }
    const Apsides at_rest = apsides( x, r );
    const Apsides turned = apsides( x, rt );
    std::println(
        "53: at rest: a rate {:.6e} km/s against {:.6e} ({:.1e}); e and i rates {:.1e}, {:.1e}. Rotating and "
        "flattened: a rate {:.6e} against the quadrature's {:.6e} ({:.1e}), i rate {:.6e} against {:.6e} ({:.1e}) "
        "deg/day",
        r[0], expected, std::fabs( r[0] / expected - 1.0 ), at_rest.e_rate, at_rest.i_rate, rt[0], a_rate,
        std::fabs( rt[0] / a_rate - 1.0 ), turned.i_rate * 86400.0 / deg, i_rate * 86400.0 / deg,
        std::fabs( turned.i_rate / i_rate - 1.0 ) );
    CHECK( std::fabs( r[0] / expected - 1.0 ) < 1e-10 );
    CHECK( std::fabs( at_rest.e_rate ) < 1e-12 * std::fabs( expected ) / a );
    CHECK( std::fabs( at_rest.i_rate ) < 1e-12 * std::fabs( expected ) / a );
    CHECK( std::fabs( rt[0] / a_rate - 1.0 ) < 1e-9 );
    CHECK( std::fabs( turned.i_rate / i_rate - 1.0 ) < 1e-9 );
    CHECK( turned.i_rate < 0.0 ); // the rotating atmosphere lowers a prograde orbit's inclination
    // Without J3 or drag the rates are the bits they were.
    const dyn::AveragedModel plain{ .mu = mu, .radius = radius_earth, .thrust = 0.0, .exhaust = exhaust };
    dyn::AveragedModel off = plain;
    off.drag.reference_density = 1.0; // drag's numbers without its area: no drag
    const auto r_plain = dyn::averaged_rates( x, lambda, plain );
    const auto r_off = dyn::averaged_rates( x, lambda, off );
    for ( int j = 0; j < 6; ++j )
    {
        CHECK( r_plain[j] == r_off[j] );
    }
}

TEST_CASE( "The low-precision Sun and Moon against DE432s (spec 0028 test 55)", "[dynamics][averaged][bodies]" )
{
    // Every 2.5 days of 2026 to 2028: the series' places against SPICE's from DE432s (oracle/independent/
    // gen_bodies_reference.py), geocentric in EME2000.
    std::ifstream in{ LUNORBIT_BODIES_REFERENCE_PATH };
    REQUIRE( in );
    std::string line;
    std::array< double, 4 > worst{}; // the Sun's direction [deg] and relative distance, the Moon's direction and km
    int rows = 0;
    const auto angle = []( const Vec3d& a, const Vec3d& b )
    { return std::acos( std::min( 1.0, a.normalized().dot( b.normalized() ) ) ) / deg; };
    while ( std::getline( in, line ) )
    {
        if ( line.empty() || line[0] == '#' )
        {
            continue;
        }
        std::istringstream s{ line };
        double et = 0.0;
        Vec3d sun;
        Vec3d moon;
        s >> et >> sun[0] >> sun[1] >> sun[2] >> moon[0] >> moon[1] >> moon[2];
        const double centuries = et / ( 86400.0 * 36525.0 );
        const Vec3d ours_sun = dyn::low_precision_sun( centuries );
        const Vec3d ours_moon = dyn::low_precision_moon( centuries );
        worst[0] = std::max( worst[0], angle( ours_sun, sun ) );
        worst[1] = std::max( worst[1], std::fabs( ours_sun.norm() / sun.norm() - 1.0 ) );
        worst[2] = std::max( worst[2], angle( ours_moon, moon ) );
        worst[3] = std::max( worst[3], std::fabs( ours_moon.norm() - moon.norm() ) );
        ++rows;
    }
    std::println(
        "55: {} epochs: the Sun's direction within {:.4f} deg and distance {:.1e}; the Moon's direction within {:.4f} "
        "deg and distance {:.0f} km",
        rows, worst[0], worst[1], worst[2], worst[3] );
    CHECK( rows > 400 );
    CHECK( worst[0] < 0.02 );
    CHECK( worst[1] < 5e-4 );
    CHECK( worst[2] < 0.3 );
    CHECK( worst[3] < 1000.0 );
}

TEST_CASE(
    "The Sun and the Moon averaged against a coast's flight (spec 0028 test 56)", "[dynamics][averaged][bodies]" )
{
    // A GTO (250 km by 35786 km, 6 deg, the perigee at 178 deg) coasting 30 days from 2026-01-01 in J2 and DE432s's Sun
    // and Moon, in ICRF's axes: the flight's coasting mean against the averaged arcs with and without the series'
    // bodies (the same axes: EME2000).
    const Tdb t0 = epoch0();
    dyn::ModelDescription d;
    d.ephemerides = { LUNORBIT_DE432S_PATH };
    d.bodies = { { .name = "Earth", .naif_id = 399, .gm = mu, .radius = radius_earth, .j2 = j2_earth },
                 { .name = "Moon", .naif_id = 301, .gm = 4902.800066 },
                 { .name = "Sun", .naif_id = 10, .gm = 132712440041.93938 } };
    d.dynamics = { .name = "lunisolar",
                   .center = "Earth",
                   .span = dyn::SpanDescription{ .start = t0 - 2_day, .end = t0 + 35_day },
                   .forces = { dyn::PointMass{ .body = "Earth" }, dyn::ZonalJ2{ .body = "Earth" },
                               dyn::ThirdBody{ .body = "Moon" }, dyn::ThirdBody{ .body = "Sun" } } };
    const dyn::Model model = dyn::build( std::move( d ) ).value();
    const auto f = model.dynamics();
    const double rp = radius_earth + 250.0;
    const double ra = radius_earth + 35786.0;
    const double a = 0.5 * ( rp + ra );
    const double e = ( ra - rp ) / ( ra + rp );
    const auto mean0 = averaged_of(
        dyn::Elements< double >{ .a = a,
                                 .ex = e * std::cos( 178.0 * deg ),
                                 .ey = e * std::sin( 178.0 * deg ),
                                 .i = 6.0 * deg,
                                 .raan = 0.0,
                                 .u = 0.0 },
        1000.0 );
    const auto start = dyn::coasting_state( f, t0, lunorbit::Vec< double, 5 >{ mean0.head< 5 >() }, 0.0, mu );
    REQUIRE( start );
    const auto first = dyn::coasting_mean( f, t0, start->x, mu );
    REQUIRE( first );
    dyn::AveragedState< double > x0;
    x0 << first->elements, 1000.0;
    const dyn::AdjointNodes< double > law{ .epochs = { t0 }, .values = { { 1.0, 0.0, 0.0, 0.0, 0.0 } } };
    const dyn::AveragedModel plain{
        .mu = mu, .j2 = j2_earth, .radius = radius_earth, .thrust = 0.0, .exhaust = exhaust, .samples = 256
    };
    dyn::AveragedModel bodies = plain;
    bodies.bodies = dyn::AveragedBodies{ .sun = 132712440041.93938,
                                         .moon = 4902.800066,
                                         .epoch = ( t0 - dyn::j2000() ).to_seconds() };
    // i, e and the perigee's height of a mean state.
    const auto shape = []( const dyn::AveragedState< double >& s )
    {
        const auto c = classical( s );
        return std::array< double, 3 >{ c[2] / deg, c[1], c[0] * ( 1.0 - c[1] ) - radius_earth };
    };
    const Tdb end = t0 + 30_day;
    const auto leg = dyn::integrate( f, t0, start->x, end, dyn::Options{ .rtol = 1e-12, .atol = 1e-12 } );
    REQUIRE( leg );
    const auto last = dyn::coasting_mean( f, end, leg->end.x, mu );
    REQUIRE( last );
    dyn::AveragedState< double > flown;
    flown << last->elements, 1000.0;
    const auto with = dyn::propagate_averaged( bodies, law, t0, x0, end );
    const auto without = dyn::propagate_averaged( plain, law, t0, x0, end );
    REQUIRE( with );
    REQUIRE( without );
    const auto s0 = shape( x0 );
    const auto sf = shape( flown );
    const auto sw = shape( with->end() );
    const auto so = shape( without->end() );
    std::println(
        "56: 30 days: flown - start: i {:+.5f} deg, e {:+.2e}, perigee {:+.3f} km; averaged - flown with the bodies: "
        "i {:+.5f}, e {:+.2e}, perigee {:+.3f}; without: i {:+.5f}, e {:+.2e}, perigee {:+.3f}",
        sf[0] - s0[0], sf[1] - s0[1], sf[2] - s0[2], sw[0] - sf[0], sw[1] - sf[1], sw[2] - sf[2], so[0] - sf[0],
        so[1] - sf[1], so[2] - sf[2] );
    // The bodies' share of each change: what the J2-only arc misses. With them, within a tenth of it.
    for ( std::size_t j = 0; j < 3; ++j )
    {
        CHECK( std::fabs( sw[j] - sf[j] ) < 0.1 * std::fabs( so[j] - sf[j] ) );
    }
}

namespace
{

// Spec 0028 (74), (75): the shadow's share of the revolution of the averaged state x by the model's light, from the
// mass's rate (the thrust on throughout: the flow times the share in the light).
double shadow_share( const dyn::AveragedState< double >& x, const dyn::AveragedModel& m )
{
    const dyn::Costates< double > lambda{ 1.0, 0.0, 0.0, 0.0, 0.0 };
    const auto rates = dyn::averaged_rates( x, lambda, m );
    return 1.0 + rates[5] * m.exhaust / m.thrust;
}

// The equinoctial frame's first two axes (f along the line of nodes rotated by the node, g 90 degrees ahead in the
// plane) from h and k: the orbit's plane, independently of the averaged code.
std::pair< Vec3d, Vec3d > plane_axes( double h, double k )
{
    const double s2 = 1.0 + h * h + k * k;
    return { Vec3d{ 1.0 - k * k + h * h, 2.0 * h * k, -2.0 * k } / s2,
             Vec3d{ 2.0 * h * k, 1.0 + k * k - h * h, 2.0 * h } / s2 };
}

// The sharp cylinder's share of the revolution: n points uniform in the eccentric longitude, each weighted by its time.
double sharp_share( const dyn::AveragedState< double >& x, const Vec3d& sun, double radius, int n )
{
    const double f = x[1];
    const double g = x[2];
    const auto [fhat, ghat] = plane_axes( x[3], x[4] );
    const Vec3d s = sun.normalized();
    double shade = 0.0;
    double total = 0.0;
    for ( int i = 0; i < n; ++i )
    {
        const double big_f = 2.0 * pi * i / n;
        const double w = 1.0 - f * std::cos( big_f ) - g * std::sin( big_f );
        const double l = dyn::true_longitude( f, g, big_f );
        const double r = x[0] / ( 1.0 + f * std::cos( l ) + g * std::sin( l ) );
        const Vec3d position = r * ( std::cos( l ) * fhat + std::sin( l ) * ghat );
        total += w;
        if ( position.dot( s ) < -std::sqrt( r * r - radius * radius ) )
        {
            shade += w;
        }
    }
    return shade / total;
}

// A circular or eccentric orbit whose plane makes the angle beta with the Sun's direction s, its eccentricity vector at
// the angle `perigee` from the Sun's projection on the plane.
dyn::AveragedState< double > orbit_to_sun( const Vec3d& sun, double a, double e, double beta, double perigee )
{
    const Vec3d s = sun.normalized();
    const Vec3d across = Vec3d{ s[1], -s[0], 0.0 }.normalized(); // s x z
    const Vec3d n = std::cos( beta ) * across + std::sin( beta ) * s;
    const double i = std::acos( n[2] );
    const double node = std::atan2( n[0], -n[1] );
    const double h = std::tan( 0.5 * i ) * std::cos( node );
    const double k = std::tan( 0.5 * i ) * std::sin( node );
    const auto [fhat, ghat] = plane_axes( h, k );
    const double toward = std::atan2( s.dot( ghat ), s.dot( fhat ) ) + perigee;
    dyn::AveragedState< double > x;
    x << a * ( 1.0 - e * e ), e * std::cos( toward ), e * std::sin( toward ), h, k, mass0;
    return x;
}

} // namespace

namespace
{

// Test 59's circles: the averaged shadow's share against the cylinder's closed form at 500 and 1000 km, beta every 5
// deg up to 2 deg before grazing and around it; the worst away from grazing and within 2 deg of it.
std::pair< double, double > circle_errors( const dyn::AveragedModel& m, const Vec3d& sun, bool print )
{
    double worst = 0.0;
    double worst_near = 0.0;
    for ( const double altitude : { 500.0, 1000.0 } )
    {
        const double r = radius_earth + altitude;
        const double grazing = std::asin( radius_earth / r );
        std::vector< double > betas;
        for ( int j = 0; 5.0 * j < grazing / deg - 2.0; ++j )
        {
            betas.push_back( 5.0 * j * deg );
        }
        for ( const double before : { -2.0, -1.0, -0.5, 0.0, 0.5, 1.0, 2.0, 5.0 } )
        {
            betas.push_back( grazing + before * deg );
        }
        for ( const double beta : betas )
        {
            const auto x = orbit_to_sun( sun, r, 0.0, beta, 0.0 );
            const double c = std::sqrt( 1.0 - ( radius_earth / r ) * ( radius_earth / r ) ) / std::cos( beta );
            const double closed = c < 1.0 ? std::acos( c ) / pi : 0.0;
            const double averaged = shadow_share( x, m );
            const double error = std::fabs( averaged - closed );
            double& kept = std::fabs( beta - grazing ) < 2.0 * deg ? worst_near : worst;
            kept = std::max( kept, error );
            if ( print && altitude == 500.0 && ( beta == 0.0 || beta == 60.0 * deg || beta == grazing ) )
            {
                std::println(
                    "59: 500 km, beta {:.2f} deg: the shadow's share {:.6f} averaged, {:.6f} closed", beta / deg,
                    averaged, closed );
            }
        }
    }
    return { worst, worst_near };
}

} // namespace

TEST_CASE( "The light averaged against the cylinder's shadow (spec 0028 test 59)", "[dynamics][averaged][shadow]" )
{
    // Circles at 500 and 1000 km with the Sun at beta from 0 to past the grazing angle asin( R / r ), against the
    // closed form; a GTO (250 km by 35786 km) with the shadow at its apogee and at its perigee, against 10^6 sharp
    // points; at 256 and 64 points a revolution. The Sun's place: the series at 2026-01-01 (EME2000, the identity
    // frame). Within 2 deg of grazing the closed form rises from 0 like a square root (0.066 half a degree before it at
    // 500 km), which no smooth light follows closely.
    const Tdb t0 = epoch0();
    const Vec3d sun = dyn::low_precision_sun( ( t0 - dyn::j2000() ).to_seconds() / ( 86400.0 * 36525.0 ) );
    dyn::AveragedModel m{ .mu = mu, .radius = radius_earth, .thrust = thrust_kn, .exhaust = exhaust };
    m.bodies = dyn::AveragedBodies{ .epoch = ( t0 - dyn::j2000() ).to_seconds() };
    m.eclipses = true;
    for ( const int samples : { 256, 64 } )
    {
        m.samples = samples;
        const auto [worst, worst_near] = circle_errors( m, sun, samples == 256 );
        const double rp = radius_earth + 250.0;
        const double ra = radius_earth + 35786.0;
        double worst_gto = 0.0;
        for ( const double perigee : { 0.0, pi } )
        {
            const auto x = orbit_to_sun( sun, 0.5 * ( rp + ra ), ( ra - rp ) / ( ra + rp ), 0.0, perigee );
            const double averaged = shadow_share( x, m );
            const double sharp = sharp_share( x, sun, radius_earth, 1000000 );
            worst_gto = std::max( worst_gto, std::fabs( averaged - sharp ) );
            std::println(
                "59: GTO, {} points, the shadow at its {}: {:.6f} averaged, {:.6f} sharp", samples,
                perigee == 0.0 ? "apogee" : "perigee", averaged, sharp );
        }
        std::println(
            "59: {} points: the circles within {:.1e} of a revolution ({:.1e} within 2 deg of grazing), the "
            "GTO within {:.1e}",
            samples, worst, worst_near, worst_gto );
        // 64 points resolve the edge ten times more coarsely: a design with eclipses wants 256.
        const double scale = samples == 256 ? 1.0 : 10.0;
        CHECK( worst < 2e-3 * scale );
        CHECK( worst_near < 2e-2 * scale );
        CHECK( worst_gto < 1e-3 * scale );
    }
}

TEST_CASE( "The thrust fraction of the time in the light (spec 0028 test 63)", "[dynamics][averaged][shadow]" )
{
    // A circle at 500 km with the Sun 20 deg from its plane (a third of the revolution in the shadow), 80 % thrust, the
    // coasts at the antinodes: with eclipses (78) the thrust is on for 80 % of the time in the light, the coasts in the
    // light too; the mass falls at 0.8 of the light's share exactly (the threshold's primal root).
    const Tdb t0 = epoch0();
    const Vec3d sun = dyn::low_precision_sun( ( t0 - dyn::j2000() ).to_seconds() / ( 86400.0 * 36525.0 ) );
    dyn::AveragedModel m{
        .mu = mu, .radius = radius_earth, .thrust = thrust_kn, .exhaust = exhaust, .samples = 256, .fraction = 0.8
    };
    m.bodies = dyn::AveragedBodies{ .epoch = ( t0 - dyn::j2000() ).to_seconds() };
    m.eclipses = true;
    const auto x = orbit_to_sun( sun, radius_earth + 500.0, 0.0, 20.0 * deg, 0.0 );
    const dyn::Costates< double > lambda{ 1.0, 0.0, 0.0, 0.05, 0.05 };
    dyn::AveragedModel full = m;
    full.fraction = 1.0;
    const double light = -dyn::averaged_rates( x, lambda, full )[5] * exhaust / thrust_kn;
    const double share = -dyn::averaged_rates( x, lambda, m )[5] * exhaust / thrust_kn;
    // Over the revolution, uniform in time on a circle: the thrust's share of the light and the coasts' in the shadow.
    const auto sw = dyn::thrust_switch( x, lambda, m );
    constexpr int points = 36000;
    double lit = 0.0;
    double thrust = 0.0;
    for ( int j = 0; j < points; ++j )
    {
        const double l = 2.0 * pi * j / points;
        const double nu = dyn::light_at( x, l, m );
        const double on = dyn::throttle( dyn::switch_score( x, lambda, l, m ), sw );
        lit += nu;
        thrust += on * nu;
    }
    std::println(
        "63: the light {:.4f} of the revolution; the mass's rate {:.6f} of the flow ({:.9f} of the light); "
        "the thrust {:.4f} of the light",
        light, share, share / light, thrust / lit );
    CHECK( std::fabs( share / light - 0.8 ) < 1e-9 );
    CHECK( std::fabs( thrust / lit - 0.8 ) < 2e-3 );
    CHECK( light < 0.7 );
}

} // namespace lunorbit_unity_id

void lunorbit::dynamics::test::check_law_rates(
    const LawReference& reference, double instant_limit, double average_limit )
{
    lunorbit_unity_id::law_rates_against( reference, instant_limit, average_limit );
}
