// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// The averaged dynamics about the Moon (spec 0041 section 3): the Sun's and the Earth's places about the Moon by the
// low-precision series (test 7) and the averaged rates against a flight in a model of the Moon's J2, the Earth and the
// Sun (test 8).
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <numbers>
#include <print>
#include <sstream>
#include <string>
#include <utility>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/averaged.hpp"
#include "lunorbit/dynamics/elements.hpp"
#include "lunorbit/dynamics/host/averaged.hpp"
#include "lunorbit/dynamics/host/equinoctial_means.hpp"
#include "lunorbit/dynamics/host/integrate.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/low_precision_bodies.hpp"
#include "lunorbit/time_frames/host/epoch_text.hpp"

namespace lunorbit_unity_id
{

namespace dyn = lunorbit::dynamics;
namespace tf = lunorbit::time_frames;
using lunorbit::Vec3d;
using Tdb = tf::Epoch< tf::TimeScale::TDB >;
using namespace tf::literals;

namespace
{

constexpr double deg = std::numbers::pi / 180.0;
// DE440's gm (gm_de440.tpc) and GL1800F's J2 and reference radius (spec 0041 section 3.1).
constexpr double gm_moon = 4902.800118;
constexpr double gm_earth = 398600.435507;
constexpr double gm_sun = 132712440041.279419;
constexpr double j2_moon = 2.0321e-4;
constexpr double radius_moon = 1738.0;

// The averaged state of mean elements (a, e cos w, e sin w, i, the node) and the mass.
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

// p, e, i [deg] and the node [deg] of an averaged state.
std::array< double, 4 > shape_of( const dyn::AveragedState< double >& x )
{
    const double e2 = x[1] * x[1] + x[2] * x[2];
    return { x[0], std::sqrt( e2 ), 2.0 * std::atan( std::hypot( x[3], x[4] ) ) / deg, std::atan2( x[4], x[3] ) / deg };
}

} // namespace

TEST_CASE(
    "The Sun and the Earth about the Moon by the low-precision series (spec 0041 test 7)",
    "[dynamics][averaged][bodies][moon]" )
{
    // Spec 0028 test 55's reference, SPICE's geocentric Sun and Moon from DE432s every 2.5 days of 2026 to 2028: about
    // the Moon the Sun is their difference and the Earth the Moon's opposite. The places of a model about the Moon, in
    // ICRF's axes with the rates' time from J2000.0.
    std::ifstream in{ LUNORBIT_BODIES_REFERENCE_PATH };
    REQUIRE( in );
    const dyn::AveragedModel m{ .mu = gm_moon,
                                .bodies = dyn::AveragedBodies{
                                    .sun = gm_sun, .center = dyn::AveragedCenter::Moon, .earth = gm_earth } };
    std::string line;
    std::array< double, 4 > worst{}; // the Sun's direction [deg] and relative distance, the Earth's direction and km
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
        const auto places = dyn::detail::averaged_impl::places( m, et );
        const Vec3d ours_sun{ places.sun[0], places.sun[1], places.sun[2] };
        const Vec3d ours_earth{ places.earth[0], places.earth[1], places.earth[2] };
        CHECK( places.moon.isZero( 0.0 ) );
        // The shared helper is the places' Sun to the bit.
        CHECK( dyn::sun_place( m.bodies, et ) == places.sun );
        const Vec3d sun_moon = sun - moon;
        worst[0] = std::max( worst[0], angle( ours_sun, sun_moon ) );
        worst[1] = std::max( worst[1], std::fabs( ours_sun.norm() / sun_moon.norm() - 1.0 ) );
        worst[2] = std::max( worst[2], angle( ours_earth, -moon ) );
        worst[3] = std::max( worst[3], std::fabs( ours_earth.norm() - moon.norm() ) );
        ++rows;
    }
    std::println(
        "7: {} epochs: the Sun about the Moon within {:.4f} deg and distance {:.1e}; the Earth within {:.4f} deg and "
        "{:.0f} km",
        rows, worst[0], worst[1], worst[2], worst[3] );
    // Spec 0028 test 55's bounds: the Sun's carries the Moon's error over an astronomical unit.
    CHECK( rows > 400 );
    CHECK( worst[0] < 0.02 );
    CHECK( worst[1] < 5e-4 );
    CHECK( worst[2] < 0.3 );
    CHECK( worst[3] < 1000.0 );

    // About the Earth the Moon's gm is the Moon's pull and the Earth's is not read; about the Moon the reverse.
    const dyn::AveragedBodies about_earth{ .sun = gm_sun, .moon = gm_moon, .earth = gm_earth };
    CHECK( dyn::detail::averaged_impl::lunar_pull( about_earth ) );
    CHECK( !dyn::detail::averaged_impl::lunar_pull(
        dyn::AveragedBodies{ .sun = gm_sun, .center = dyn::AveragedCenter::Moon } ) );
    const dyn::AveragedModel earth_model{ .mu = 398600.4415, .bodies = about_earth };
    const double et = 9000.0 * 86400.0;
    const auto at_earth = dyn::detail::averaged_impl::places( earth_model, et );
    CHECK( at_earth.earth.isZero( 0.0 ) );
    CHECK( Vec3d{ at_earth.moon } == Vec3d{ dyn::low_precision_moon( et / ( 86400.0 * 36525.0 ) ) } );
    CHECK( Vec3d{ at_earth.sun } == Vec3d{ dyn::low_precision_sun( et / ( 86400.0 * 36525.0 ) ) } );
}

TEST_CASE(
    "The averaged rates about the Moon against a coast's flight (spec 0041 test 8)",
    "[dynamics][averaged][bodies][moon]" )
{
    // A polar orbit of 5 000 km (e 0.1, the perigee at 30 deg, the node at 40 deg) coasting ten days from 2026-06-01
    // about the Moon in the Moon's J2 (about ICRF's z) and DE440's Earth and Sun, in ICRF's axes: the flight's coasting
    // mean against the averaged arcs with the Sun and the Earth by the series and without them (J2 alone). At 5 000 km
    // the Earth's tide is forty times the Moon's J2: it drives e, i and the node.
    const Tdb t0 = tf::parse_epoch< tf::TimeScale::TDB >( "2026-06-01T00:00:00 TDB" ).value();
    dyn::ModelDescription d;
    d.ephemerides = { LUNORBIT_DE440S_PATH };
    d.bodies = { { .name = "Moon", .naif_id = 301, .gm = gm_moon, .radius = radius_moon, .j2 = j2_moon },
                 { .name = "Earth", .naif_id = 399, .gm = gm_earth },
                 { .name = "Sun", .naif_id = 10, .gm = gm_sun } };
    d.dynamics = { .name = "moon",
                   .center = "Moon",
                   .span = dyn::SpanDescription{ .start = t0 - 2_day, .end = t0 + 14_day },
                   .forces = { dyn::PointMass{ .body = "Moon" }, dyn::ZonalJ2{ .body = "Moon" },
                               dyn::ThirdBody{ .body = "Earth" }, dyn::ThirdBody{ .body = "Sun" } } };
    const dyn::Model model = dyn::build( std::move( d ) ).value();
    const auto f = model.dynamics();
    const double e = 0.1;
    const auto mean0 = averaged_of(
        dyn::Elements< double >{ .a = 5000.0,
                                 .ex = e * std::cos( 30.0 * deg ),
                                 .ey = e * std::sin( 30.0 * deg ),
                                 .i = 90.0 * deg,
                                 .raan = 40.0 * deg,
                                 .u = 0.0 },
        1000.0 );
    const auto start = dyn::coasting_state( f, t0, lunorbit::Vec< double, 5 >{ mean0.head< 5 >() }, 0.0, gm_moon );
    REQUIRE( start );
    const auto first = dyn::coasting_mean( f, t0, start->x, gm_moon );
    REQUIRE( first );
    dyn::AveragedState< double > x0;
    x0 << first->elements, 1000.0;
    const dyn::AdjointNodes< double > law{ .epochs = { t0 }, .values = { { 1.0, 0.0, 0.0, 0.0, 0.0 } } };
    const dyn::AveragedModel plain{
        .mu = gm_moon, .j2 = j2_moon, .radius = radius_moon, .thrust = 0.0, .exhaust = 20.0, .samples = 256
    };
    dyn::AveragedModel bodies = plain;
    bodies.bodies = dyn::AveragedBodies{ .sun = gm_sun,
                                         .epoch = ( t0 - dyn::j2000() ).to_seconds(),
                                         .center = dyn::AveragedCenter::Moon,
                                         .earth = gm_earth };
    const Tdb end = t0 + 10_day;
    const auto leg = dyn::integrate( f, t0, start->x, end, dyn::Options{ .rtol = 1e-12, .atol = 1e-12 } );
    REQUIRE( leg );
    const auto last = dyn::coasting_mean( f, end, leg->end.x, gm_moon );
    REQUIRE( last );
    dyn::AveragedState< double > flown;
    flown << last->elements, 1000.0;
    const auto with = dyn::propagate_averaged( bodies, law, t0, x0, end );
    const auto without = dyn::propagate_averaged( plain, law, t0, x0, end );
    REQUIRE( with );
    REQUIRE( without );
    const auto s0 = shape_of( x0 );
    const auto sf = shape_of( flown );
    const auto sw = shape_of( with->end() );
    const auto so = shape_of( without->end() );
    std::println(
        "8: ten days: flown - start: p {:+.3f} km, e {:+.5f}, i {:+.4f} deg, node {:+.4f} deg", sf[0] - s0[0],
        sf[1] - s0[1], sf[2] - s0[2], sf[3] - s0[3] );
    std::println(
        "8: averaged with the Sun and the Earth - flown: p {:+.3f}, e {:+.2e}, i {:+.5f}, node {:+.5f}", sw[0] - sf[0],
        sw[1] - sf[1], sw[2] - sf[2], sw[3] - sf[3] );
    std::println(
        "8: averaged with J2 alone - flown: p {:+.3f}, e {:+.2e}, i {:+.5f}, node {:+.5f}", so[0] - sf[0],
        so[1] - sf[1], so[2] - sf[2], so[3] - sf[3] );
    // The bodies' share of each change of e, i and the node: what the J2-only arc misses. With them, within a tenth of
    // it (spec 0028 test 56's bound). The mean p has no secular change in a coast: its miss is reported.
    for ( std::size_t j = 1; j < 4; ++j )
    {
        CHECK( std::fabs( sw[j] - sf[j] ) < 0.1 * std::fabs( so[j] - sf[j] ) );
    }
}

} // namespace lunorbit_unity_id
