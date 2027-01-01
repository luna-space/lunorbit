// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Arcs about different centres (spec 0036 section 5, test 4): a flight cut into an arc about the Earth and one about
// the Moon (the same forces, each about its own body), the state carried into the next arc's centre, x_B = x_A +
// x_A/B( t ), against DE432s read apart; a meeting whose sides are about the two centres, its gap within the
// integrators' tolerance, its earlier side about the later's centre; an impulse between the two, its RTN axes the
// Moon's; every end's and the meeting's partials against central differences of the flight; the errors. The lunar
// work runs on the host and the GPU alone (spec 0032 section 10): the on-board cross build leaves this file out.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <format>
#include <functional>
#include <print>
#include <span>
#include <string>
#include <string_view>
#include <vector>

#include <Eigen/Core>
#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/host/trajectory_description.hpp"
#include "lunorbit/dynamics/host/trajectory_flight.hpp"
#include "lunorbit/dynamics/host/trajectory_variables.hpp"
#include "lunorbit/dynamics/host/universe.hpp"
#include "lunorbit/dynamics/host/universe_config.hpp"
#include "lunorbit/host/config/adjustable.hpp"
#include "lunorbit/host/config/scalars.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/config.hpp"
#include "lunorbit/time_frames/host/spk_kernels.hpp"

namespace lunorbit_unity_id
{
namespace
{

namespace dyn = lunorbit::dynamics;
namespace cfg = lunorbit::config;
using Tdb = lunorbit::time_frames::Epoch< lunorbit::time_frames::TimeScale::TDB >;
using lunorbit::Vec3d;
using lunorbit::Vec6d;
using Rows = Eigen::Matrix< double, 8, 1 >;
using Columns = Eigen::Matrix< double, 8, Eigen::Dynamic >;

constexpr double hour = 3600.0;

// The Earth, the Moon and the Sun from DE432s; a dynamics about the Earth and one about the Moon, each with the other
// two bodies' pull. With `ephemerides` false, neither has a body's motion: point masses alone.
[[nodiscard]] std::string universe_text( bool ephemerides )
{
    const std::string kernels = ephemerides ? std::format( "ephemerides:\n  - {}\n", LUNORBIT_DE432S_PATH ) : "";
    const std::string third = ephemerides ? R"(      - type: third_body
        body: {}
      - type: third_body
        body: Sun
)"
                                          : "";
    return std::format(
        R"(schema_version: 1
kind: universe
name: earth-moon
{}bodies:
  - name: Earth
    gm: 398600.4415 km^3/s^2
  - name: Moon
    gm: 4902.800066 km^3/s^2
  - name: Sun
    gm: 132712440041.9394 km^3/s^2
spacecraft:
  - name: sat
    thrusters:
      - name: chem
        thrust: 400 N
        specific_impulse: 320 s
dynamics:
  - name: geo
    center: Earth
    span:
      start: 2026-01-01T00:00:00 TDB
      end: 2026-01-15T00:00:00 TDB
    forces:
      - type: point_mass
        body: Earth
{}  - name: seleno
    center: Moon
    span:
      start: 2026-01-01T00:00:00 TDB
      end: 2026-01-15T00:00:00 TDB
    forces:
      - type: point_mass
        body: Moon
{})",
        kernels, std::vformat( third, std::make_format_args( "Moon" ) ),
        std::vformat( third, std::make_format_args( "Earth" ) ) );
}

[[nodiscard]] dyn::UniverseDescription read_universe( bool ephemerides )
{
    auto r = dyn::read_universe( universe_text( ephemerides ), "earth-moon.yaml" );
    REQUIRE( r );
    auto resolved = dyn::resolve_universe( *r );
    REQUIRE( resolved );
    return resolved.value_or( dyn::UniverseDescription{} );
}

[[nodiscard]] const dyn::UniverseDescription& universe()
{
    static const dyn::UniverseDescription u = read_universe( true );
    return u;
}

[[nodiscard]] Tdb epoch0()
{
    auto e = cfg::Scalar< Tdb >::read( "2026-01-05T00:00:00 TDB" );
    REQUIRE( e );
    return *e;
}

[[nodiscard]] Tdb moved( const Tdb& t, double seconds )
{
    const auto d = lunorbit::time_frames::Duration::nearest( seconds );
    REQUIRE( d );
    return t + *d;
}

// The Moon about the Earth from DE432s, read apart from the flight's chains.
[[nodiscard]] Vec6d moon_at( const Tdb& t )
{
    static const lunorbit::time_frames::SpkKernels kernels = []
    {
        lunorbit::time_frames::SpkKernels k;
        REQUIRE( k.load_file( LUNORBIT_DE432S_PATH ) );
        return k;
    }();
    const auto s = kernels.state( 301, 399, t, 0.0 );
    REQUIRE( s );
    Vec6d out;
    for ( int i = 0; i < 6; ++i )
    {
        out[i] = ( *s )[static_cast< std::size_t >( i )];
    }
    return out;
}

// A value fixed, or free and moved by its delta.
[[nodiscard]] cfg::Adjustable<> value( double v, const double* delta )
{
    return delta != nullptr ? cfg::free( v + *delta ) : cfg::fixed( v );
}

// A Cartesian state in ICRF's axes about `center`, its epoch free where `epoch` is given and its components where
// `components` has their deltas (x to vz).
[[nodiscard]] dyn::StateDescription state(
    std::string center, const Vec6d& x, const Tdb& t, const double* epoch, std::span< const double > components )
{
    const auto at = [&]( std::size_t i ) { return components.size() > i ? &components[i] : nullptr; };
    return dyn::StateDescription{ .epoch = { .value = epoch != nullptr ? moved( t, *epoch ) : t,
                                             .free = epoch != nullptr },
                                  .mass = cfg::fixed( 1000.0 ),
                                  .orbit = dyn::CartesianOrbit{ .center = { .name = std::move( center ) },
                                                                .frame = { .name = "icrf" },
                                                                .x = value( x[0], at( 0 ) ),
                                                                .y = value( x[1], at( 1 ) ),
                                                                .z = value( x[2], at( 2 ) ),
                                                                .vx = value( x[3], at( 3 ) ),
                                                                .vy = value( x[4], at( 4 ) ),
                                                                .vz = value( x[5], at( 5 ) ) } };
}

// The flyby's start about the Earth: 21 000 km from the Moon, moving away from it at 0.36 km/s.
[[nodiscard]] Vec6d start_state()
{
    Vec6d x = moon_at( epoch0() );
    x.head< 3 >() += Vec3d{ 20000.0, 5000.0, 3000.0 };
    x.tail< 3 >() += Vec3d{ 0.2, 0.3, 0.0 };
    return x;
}

constexpr double out_duration = 6.0 * hour;
constexpr double in_duration = 12.0 * hour;

[[nodiscard]] dyn::TimelineEntry flight_arc( std::string name, std::string dynamics, double duration, const double* d )
{
    return dyn::TimelineEntry{ .name = std::move( name ),
                               .dynamics = { .name = std::move( dynamics ) },
                               .end = dyn::EndCondition{ .duration = value( duration, d ) } };
}

// The chain: the control point `start` about the Earth, `out` from it, then `in` about the Moon; with `impulse`, an
// impulse `loi` between them along the RTN axes' T. Deltas in the variables' order (the timeline's): the start's epoch
// and six components, `out`'s end, the impulse's delta_v, `in`'s end.
[[nodiscard]] dyn::TrajectoryDescription chain( std::span< const double > delta, bool impulse = false )
{
    dyn::TrajectoryDescription t{ .name = "flyby", .spacecraft = { .name = "sat" } };
    const auto at = [&]( std::size_t i ) { return delta.size() > i ? &delta[i] : nullptr; };
    const auto components = delta.size() >= 7 ? delta.subspan( 1, 6 ) : std::span< const double >{};
    t.timeline.push_back(
        dyn::control_point( "start", state( "Earth", start_state(), epoch0(), at( 0 ), components ) ) );
    t.timeline.push_back( flight_arc( "out", "geo", out_duration, at( 7 ) ) );
    std::size_t next = 8;
    if ( impulse )
    {
        t.timeline.push_back(
            dyn::TimelineEntry{ .name = "loi",
                                .type = dyn::EntryType::Impulse,
                                .delta_v = value( 0.05, at( next++ ) ),
                                .law = dyn::ThrustLaw{ dyn::AlongTrackLaw{} },
                                .thruster = cfg::Ref< dyn::UniverseThruster >{ "chem" } } );
    }
    t.timeline.push_back( flight_arc( "in", "seleno", in_duration, at( next ) ) );
    return t;
}

// The meeting: `out` forward from the start, `in` backward from the control point `arrival` at `end` about the Moon
// (a match `meet` between them), its components free after the chain's deltas.
[[nodiscard]] dyn::TrajectoryDescription meeting( std::span< const double > delta, const dyn::FlightEnd& end )
{
    dyn::TrajectoryDescription t = chain( delta.size() >= 9 ? delta.first( 9 ) : delta );
    t.timeline.insert( t.timeline.begin() + 2, dyn::match_point( "meet" ) );
    const auto components = delta.size() >= 15 ? delta.subspan( 9, 6 ) : std::span< const double >{};
    t.timeline.push_back( dyn::control_point( "arrival", state( "Moon", end.x, end.epoch, nullptr, components ) ) );
    return t;
}

const dyn::Options tight{ .rtol = 1e-13, .atol = 1e-13 };

[[nodiscard]] dyn::TrajectoryFlight fly(
    const dyn::UniverseDescription& u, const dyn::TrajectoryDescription& t, bool partials )
{
    auto f = dyn::fly_trajectory( u, t, { .options = tight, .partials = partials } );
    if ( !f )
    {
        for ( const lunorbit::Error& e : f.error() )
        {
            UNSCOPED_INFO( e.path << ": " << e.message );
        }
    }
    REQUIRE( f );
    return f.value_or( dyn::TrajectoryFlight{} );
}

[[nodiscard]] Rows rows( const dyn::FlightEnd& e )
{
    Rows r;
    r << e.x, e.mass, ( e.epoch - epoch0() ).to_seconds();
    return r;
}

// Every arc's start and end, then each meeting's gaps and its earlier side.
[[nodiscard]] std::vector< Rows > ends( const dyn::TrajectoryFlight& f )
{
    std::vector< Rows > out;
    for ( const dyn::FlownArc& a : f.arcs )
    {
        out.push_back( rows( a.start ) );
        out.push_back( rows( a.end ) );
    }
    for ( const dyn::MeetingGap& m : f.meetings )
    {
        Rows r;
        r << m.position, m.velocity, m.mass, m.epoch;
        out.push_back( r );
        out.push_back( rows( m.earlier ) );
    }
    return out;
}

[[nodiscard]] std::vector< Columns > partials( const dyn::TrajectoryFlight& f, std::size_t n )
{
    std::vector< Columns > out;
    for ( const dyn::FlownArc& a : f.arcs )
    {
        out.push_back( dyn::dense( a.start_partials, n ) );
        out.push_back( dyn::dense( a.end_partials, n ) );
    }
    for ( const dyn::MeetingGap& m : f.meetings )
    {
        out.push_back( dyn::dense( m.partials, n ) );
        out.push_back( dyn::dense( m.earlier_partials, n ) );
    }
    return out;
}

// The rows weighed: positions in km, velocities times 1000 s, the mass in kg, the epoch in s.
[[nodiscard]] double weighed( const Rows& r )
{
    Rows w;
    w << 1.0, 1.0, 1.0, 1e3, 1e3, 1e3, 1.0, 1.0;
    return r.cwiseProduct( w ).norm();
}

// The flights' own noise in the weighed rows: rtol 1e-13 of 400 000 km.
constexpr double noise = 1e-7;

using Build = std::function< dyn::TrajectoryDescription( std::span< const double > ) >;

// The partials of every end by each variable against central differences with steps h: each column's error within
// 1e-6 of its largest partial plus the differences' noise, noise / h; the worst error over its allowance returned.
double check_partials( const Build& build, std::span< const double > h, std::span< const std::string_view > paths )
{
    const std::size_t n = h.size();
    std::vector< double > delta( n, 0.0 );
    const dyn::TrajectoryFlight flight = fly( universe(), build( delta ), true );
    REQUIRE( flight.variables.size() == n );
    for ( std::size_t j = 0; j < n; ++j )
    {
        CHECK( flight.variables[j].path == paths[j] );
    }
    const std::vector< Rows > values = ends( flight );
    const std::vector< Rows > plain = ends( fly( universe(), build( delta ), false ) );
    REQUIRE( values.size() == plain.size() );
    for ( std::size_t e = 0; e < values.size(); ++e )
    {
        CHECK( values[e] == plain[e] );
    }
    const std::vector< Columns > analytic = partials( flight, n );
    double worst = 0.0;
    for ( std::size_t j = 0; j < n; ++j )
    {
        delta[j] = h[j];
        const std::vector< Rows > plus = ends( fly( universe(), build( delta ), false ) );
        delta[j] = -h[j];
        const std::vector< Rows > minus = ends( fly( universe(), build( delta ), false ) );
        delta[j] = 0.0;
        double error = 0.0;
        double size = 0.0;
        for ( std::size_t e = 0; e < values.size(); ++e )
        {
            const Rows fd = ( plus[e] - minus[e] ) / ( 2.0 * h[j] );
            const Rows an = analytic[e].col( static_cast< Eigen::Index >( j ) );
            error = std::max( error, weighed( fd - an ) );
            size = std::max( size, weighed( an ) );
        }
        const double allowed = 1e-6 * size + noise / h[j];
        std::println(
            "  {:<40} {:.3e} of {:.3e}, {:.3f} of its allowance", paths[j], error / size, size, error / allowed );
        worst = std::max( worst, error / allowed );
    }
    return worst;
}

} // namespace

TEST_CASE(
    "Across centres: a chain carries its state into the next arc's centre (spec 0036 test 4)", "[trajectory][lunar]" )
{
    const dyn::TrajectoryFlight f = fly( universe(), chain( {} ), false );
    REQUIRE( f.arcs.size() == 2 );
    const dyn::FlownArc& out = f.arcs[0];
    const dyn::FlownArc& in = f.arcs[1];
    CHECK( in.start.epoch == out.end.epoch );
    CHECK( in.start.mass == out.end.mass );
    // x about the Moon = x about the Earth less the Moon about the Earth, DE432s read apart.
    const Vec6d expected = out.end.x - moon_at( out.end.epoch );
    std::println(
        "  the state carried: {:.3e} km, {:.3e} km/s", ( in.start.x - expected ).head< 3 >().norm(),
        ( in.start.x - expected ).tail< 3 >().norm() );
    CHECK( ( in.start.x - expected ).head< 3 >().norm() < 1e-9 );
    CHECK( ( in.start.x - expected ).tail< 3 >().norm() < 1e-14 );

    // The same forces about either body: the flight about the Earth throughout against the cut one, apart by what the
    // ephemerides' own motion of the Moon holds beyond the three bodies' pull.
    dyn::TrajectoryDescription whole = chain( {} );
    whole.timeline[2].dynamics.name = "geo";
    const dyn::TrajectoryFlight g = fly( universe(), whole, false );
    const Vec6d about_earth = f.arcs[1].end.x + moon_at( f.arcs[1].end.epoch );
    const Vec6d apart = about_earth - g.arcs[1].end.x;
    std::println(
        "  about the Earth throughout against the cut flight after {} h: {:.3e} km, {:.3e} km/s",
        ( out_duration + in_duration ) / hour, apart.head< 3 >().norm(), apart.tail< 3 >().norm() );
    CHECK( apart.head< 3 >().norm() < 2e-3 );
}

TEST_CASE( "Across centres: a meeting's sides about the Earth and the Moon (spec 0036 test 4)", "[trajectory][lunar]" )
{
    // The meeting: `out` forward from the start, `in` backward from the chain's end about the Moon.
    const dyn::TrajectoryFlight f = fly( universe(), chain( {} ), false );
    const dyn::FlightEnd end = f.arcs[1].end;
    const dyn::TrajectoryFlight m = fly( universe(), meeting( {}, end ), false );
    REQUIRE( m.meetings.size() == 1 );
    const dyn::MeetingGap& gap = m.meetings.front();
    CHECK( gap.boundary == 1 );
    // The earlier side about the later's centre.
    const Vec6d expected = m.arcs[0].end.x - moon_at( m.arcs[0].end.epoch );
    CHECK( ( Vec6d{ gap.earlier.x } - expected ).head< 3 >().norm() < 1e-9 );
    CHECK( ( Vec6d{ gap.earlier.x } - expected ).tail< 3 >().norm() < 1e-14 );
    CHECK( gap.earlier.epoch == m.arcs[0].end.epoch );
    // The gap: the backward flight's error over 12 hours.
    std::println( "  the gap: {:.3e} km, {:.3e} km/s, {} s", gap.position.norm(), gap.velocity.norm(), gap.epoch );
    CHECK( gap.position.norm() < 1e-6 );
    CHECK( gap.velocity.norm() < 1e-11 );
    CHECK( gap.epoch == 0.0 );
    CHECK( gap.mass == 0.0 );
}

TEST_CASE(
    "Across centres: an impulse between them in the later arc's centre (spec 0036 section 5)", "[trajectory][lunar]" )
{
    const dyn::TrajectoryFlight f = fly( universe(), chain( {}, true ), false );
    REQUIRE( f.arcs.size() == 3 );
    const dyn::FlownArc& out = f.arcs[0];
    const dyn::FlownArc& loi = f.arcs[1];
    const Vec6d expected = out.end.x - moon_at( out.end.epoch );
    CHECK( ( loi.start.x - expected ).head< 3 >().norm() < 1e-9 );
    // Along the Moon's RTN axes' T: N = r x v / | r x v |, T = N x R.
    const Vec3d r = loi.start.x.head< 3 >();
    const Vec3d v = loi.start.x.tail< 3 >();
    const Vec3d n = r.cross( v ).normalized();
    const Vec3d along = n.cross( r.normalized() );
    const Vec3d dv = loi.end.x.tail< 3 >() - v;
    CHECK( ( dv - 0.05 * along ).norm() < 1e-15 );
    CHECK( ( loi.end.x.head< 3 >() - r ).norm() == 0.0 );
    CHECK( f.arcs[2].start.x == loi.end.x );
}

TEST_CASE( "Across centres: the partials (spec 0036 test 4)", "[trajectory][lunar]" )
{
    // Steps: 1 s, 1 km, 1 mm/s.
    constexpr std::array< std::string_view, 9 > chain_paths{ "timeline.start.epoch",    "timeline.start.orbit.x",
                                                             "timeline.start.orbit.y",  "timeline.start.orbit.z",
                                                             "timeline.start.orbit.vx", "timeline.start.orbit.vy",
                                                             "timeline.start.orbit.vz", "timeline.out.end",
                                                             "timeline.in.end" };
    constexpr std::array< double, 9 > h{ 1.0, 1.0, 1.0, 1.0, 1e-6, 1e-6, 1e-6, 1.0, 1.0 };
    SECTION( "a chain" )
    {
        CHECK( check_partials( []( std::span< const double > d ) { return chain( d ); }, h, chain_paths ) < 1.0 );
    }
    SECTION( "an impulse between the centres" )
    {
        constexpr std::array< std::string_view, 10 > paths{ "timeline.start.epoch",    "timeline.start.orbit.x",
                                                            "timeline.start.orbit.y",  "timeline.start.orbit.z",
                                                            "timeline.start.orbit.vx", "timeline.start.orbit.vy",
                                                            "timeline.start.orbit.vz", "timeline.out.end",
                                                            "timeline.loi.delta_v",    "timeline.in.end" };
        constexpr std::array< double, 10 > hi{ 1.0, 1.0, 1.0, 1.0, 1e-6, 1e-6, 1e-6, 1.0, 1e-6, 1.0 };
        CHECK( check_partials( []( std::span< const double > d ) { return chain( d, true ); }, hi, paths ) < 1.0 );
    }
    SECTION( "a meeting" )
    {
        const dyn::TrajectoryFlight f = fly( universe(), chain( {} ), false );
        const dyn::FlightEnd end = f.arcs[1].end;
        const auto build = [end]( std::span< const double > d ) { return meeting( d, end ); };
        constexpr std::array< std::string_view, 15 > paths{
            "timeline.start.epoch",      "timeline.start.orbit.x",    "timeline.start.orbit.y",
            "timeline.start.orbit.z",    "timeline.start.orbit.vx",   "timeline.start.orbit.vy",
            "timeline.start.orbit.vz",   "timeline.out.end",          "timeline.in.end",
            "timeline.arrival.orbit.x",  "timeline.arrival.orbit.y",  "timeline.arrival.orbit.z",
            "timeline.arrival.orbit.vx", "timeline.arrival.orbit.vy", "timeline.arrival.orbit.vz"
        };
        constexpr std::array< double, 15 > hm{ 1.0, 1.0, 1.0, 1.0, 1e-6, 1e-6, 1e-6, 1.0,
                                               1.0, 1.0, 1.0, 1.0, 1e-6, 1e-6, 1e-6 };
        CHECK( check_partials( build, hm, paths ) < 1.0 );
    }
}

TEST_CASE( "Across centres: the errors (spec 0036 section 5)", "[trajectory][lunar]" )
{
    // Without ephemerides the Moon's motion about the Earth is nowhere: the change of centre is refused at the later
    // arc.
    const dyn::UniverseDescription bare = read_universe( false );
    const auto f = dyn::fly_trajectory( bare, chain( {} ), { .options = tight } );
    REQUIRE( !f );
    REQUIRE( f.error().size() == 1 );
    CHECK( f.error().front().path == "timeline.in" );
    CHECK( f.error().front().message.contains( "Earth" ) );
}

} // namespace lunorbit_unity_id
