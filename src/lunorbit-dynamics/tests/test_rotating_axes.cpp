// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Axes that turn with two bodies (lunorbit/dynamics/orbit_axes.hpp's PoleSource::Rotating, the universe's `type:
// rotating`; spec 0032 section 10.3, increment 6.8): the Earth and the Moon's rows against DE432s's Moon by hand and
// their rate; a Cartesian state in them (the Moon itself, the transport term's check) flown and given back; elements
// and a node event in them; the errors. A barycentre (section 10.4, increment 6.9): its gm from DE440's file, a state
// about it flown about the Earth and about the Moon, a dynamics about it refused. The lunar work runs on the host and
// the GPU alone (spec 0032 section 10): the on-board cross build leaves this file out.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <format>
#include <numbers>
#include <optional>
#include <print>
#include <string>
#include <string_view>
#include <variant>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/elements.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/trajectory_config.hpp"
#include "lunorbit/dynamics/host/trajectory_description.hpp"
#include "lunorbit/dynamics/host/trajectory_flight.hpp"
#include "lunorbit/dynamics/host/trajectory_variables.hpp"
#include "lunorbit/dynamics/host/universe.hpp"
#include "lunorbit/dynamics/host/universe_config.hpp"
#include "lunorbit/dynamics/orbit_axes.hpp"
#include "lunorbit/host/config/adjustable.hpp"
#include "lunorbit/host/config/scalars.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/config.hpp"
#include "lunorbit/time_frames/host/spk_kernels.hpp"
#include "lunorbit/time_frames/time_error.hpp"

namespace lunorbit_unity_id
{
namespace
{

namespace dyn = lunorbit::dynamics;
namespace cfg = lunorbit::config;
using Tdb = lunorbit::time_frames::Epoch< lunorbit::time_frames::TimeScale::TDB >;
using lunorbit::Mat3d;
using lunorbit::Vec3d;
using lunorbit::Vec6d;

constexpr double deg = std::numbers::pi / 180.0;
constexpr double gm = 398600.4415;

// The Earth and the Moon from DE432s, Mars (whose barycentre alone DE432s holds), the Earth-Moon barycentre (its gm
// from DE440's file), the Earth and the Moon's axes of date and fixed at 2026-01-02, the Earth and Mars's, and two
// dynamics: about the Earth with the Moon's pull, about the Moon with the Earth's.
[[nodiscard]] std::string universe_text( std::string_view axes )
{
    return std::format(
        R"(schema_version: 1
kind: universe
name: earth-moon
constants:
  - {2}
ephemerides:
  - {0}
bodies:
  - name: Earth
    gm: 398600.4415 km^3/s^2
  - name: Moon
    gm: 4902.800066 km^3/s^2
  - name: Mars
    gm: 42828.375214 km^3/s^2
  - name: EMB
    naif_id: 3
spacecraft:
  - name: sat
    thrusters:
      - name: hall
        thrust: 1 N
        specific_impulse: 1500 s
dynamics:
  - name: lunar
    center: Earth
    span:
      start: 2026-01-01T00:00:00 TDB
      end: 2026-01-15T00:00:00 TDB
    forces:
      - type: point_mass
        body: Earth
      - type: third_body
        body: Moon
  - name: selene
    center: Moon
    span:
      start: 2026-01-01T00:00:00 TDB
      end: 2026-01-15T00:00:00 TDB
    forces:
      - type: point_mass
        body: Moon
      - type: third_body
        body: Earth
{1})",
        LUNORBIT_DE432S_PATH, axes, LUNORBIT_GM_DE440_PATH );
}

constexpr std::string_view rotating_axes = R"(axes:
  - name: earth_moon
    type: rotating
    body: Earth
    secondary: Moon
  - name: earth_moon_fixed
    type: rotating
    body: Earth
    secondary: Moon
    epoch: 2026-01-02T00:00:00 TDB
  - name: earth_mars
    type: rotating
    body: Earth
    secondary: Mars
)";

[[nodiscard]] const dyn::UniverseDescription& universe()
{
    static const dyn::UniverseDescription u = []
    {
        auto r = dyn::read_universe( universe_text( rotating_axes ), "earth-moon.yaml" );
        REQUIRE( r );
        auto resolved = dyn::resolve_universe( *r );
        REQUIRE( resolved );
        return *resolved;
    }();
    return u;
}

// The dynamics' model and its universe's chains, resolved with it.
struct Built
{
    dyn::Model model;
    dyn::detail::flight_impl::RotatingChains chains;
};

[[nodiscard]] const Built& built()
{
    static const Built b = []
    {
        auto d = dyn::model_description( universe(), "lunar" );
        REQUIRE( d );
        auto m = dyn::build( std::move( *d ) );
        REQUIRE( m );
        dyn::detail::flight_impl::RotatingChains chains( universe(), *m );
        return Built{ .model = std::move( *m ), .chains = std::move( chains ) };
    }();
    return b;
}

[[nodiscard]] dyn::OrbitAxesView view( std::string_view axes )
{
    auto v = dyn::detail::flight_impl::axes_view(
        universe(), cfg::Ref< dyn::UniverseAxes >{ std::string{ axes } }, built().model, built().chains, "axes" );
    REQUIRE( v );
    return *v;
}

[[nodiscard]] Tdb epoch( std::string_view text )
{
    auto e = cfg::Scalar< Tdb >::read( text );
    REQUIRE( e );
    return *e;
}

[[nodiscard]] Tdb moved( const Tdb& t, double seconds )
{
    const auto d = lunorbit::time_frames::Duration::nearest( seconds );
    REQUIRE( d );
    return t + *d;
}

// A body about the Earth from DE432s (the Moon's NAIF id by default), read apart from the model's chain.
[[nodiscard]] Vec6d moon_at( const Tdb& t, std::int32_t body = 301 )
{
    static const lunorbit::time_frames::SpkKernels kernels = []
    {
        lunorbit::time_frames::SpkKernels k;
        REQUIRE( k.load_file( LUNORBIT_DE432S_PATH ) );
        return k;
    }();
    const auto s = kernels.state( body, 399, t, 0.0 );
    REQUIRE( s );
    Vec6d out;
    for ( int i = 0; i < 6; ++i )
    {
        out[i] = ( *s )[static_cast< std::size_t >( i )];
    }
    return out;
}

[[nodiscard]] Mat3d rows( const dyn::OrbitAxesView& a, const Tdb& t )
{
    const auto q = dyn::axes_rows( a, t, 0.0 );
    REQUIRE( q );
    return *q;
}

// The rows' rate from a dual offset.
[[nodiscard]] Mat3d rate( const dyn::OrbitAxesView& a, const Tdb& t )
{
    using D = lunorbit::math::Dual< double, lunorbit::math::Static< 1 > >;
    const auto q = dyn::axes_rows( a, t, D::variable( 0.0, 0 ) );
    REQUIRE( q );
    Mat3d out;
    for ( int i = 0; i < 3; ++i )
    {
        for ( int j = 0; j < 3; ++j )
        {
            out( i, j ) = ( *q )( i, j ).d[0];
        }
    }
    return out;
}

// A trajectory of one coast in `dynamics` from the control point `start` at `at` whose orbit is `orbit` (its lines
// indented by six), until its end `end`.
[[nodiscard]] dyn::TrajectoryDescription trajectory(
    std::string_view at, std::string_view orbit, std::string_view end = "end: 1 h",
    std::string_view dynamics = "lunar" )
{
    const std::string text = std::format(
        R"(schema_version: 2
kind: trajectory
name: coast
spacecraft: sat
timeline:
  - name: start
    type: control
    epoch: {}
    mass: 1000 kg
    orbit:
{}  - name: coast
    dynamics: {}
    {}
)",
        at, orbit, dynamics, end );
    auto t = dyn::read_trajectory( text, universe() );
    if ( !t )
    {
        for ( const lunorbit::Error& e : t.error() )
        {
            UNSCOPED_INFO( e.path << ": " << e.message );
        }
    }
    REQUIRE( t );
    return *t;
}

[[nodiscard]] std::string cartesian( std::string_view frame, const Vec6d& x, std::string_view center = "Earth" )
{
    return std::format(
        "      type: cartesian\n      center: {}\n      frame: {}\n      x: {:.17g} km\n      y: {:.17g} km\n      "
        "z: {:.17g} km\n      vx: {:.17g} km/s\n      vy: {:.17g} km/s\n      vz: {:.17g} km/s\n",
        center, frame, x[0], x[1], x[2], x[3], x[4], x[5] );
}

const dyn::Options tight{ .rtol = 1e-12, .atol = 1e-12 };

[[nodiscard]] dyn::TrajectoryFlight fly( const dyn::TrajectoryDescription& t )
{
    auto f = dyn::fly_trajectory( universe(), t, { .options = tight } );
    if ( !f )
    {
        for ( const lunorbit::Error& e : f.error() )
        {
            UNSCOPED_INFO( e.path << ": " << e.message );
        }
    }
    REQUIRE( f );
    return *f;
}

TEST_CASE( "Rotating axes: the Earth and the Moon's rows and rate (spec 0032 increment 6.8)", "[trajectory][lunar]" )
{
    // Section 10.3 (2) by hand from DE432s's Moon: x along r, z along r x v, y = z x x.
    const Tdb t = epoch( "2026-01-05T00:00:00 TDB" );
    const dyn::OrbitAxesView date = view( "earth_moon" );
    CHECK( date.source == dyn::PoleSource::Rotating );
    CHECK( !date.fixed );
    const Vec6d moon = moon_at( t );
    const Vec3d r = moon.head< 3 >();
    const Vec3d v = moon.tail< 3 >();
    const Vec3d x = r.normalized();
    const Vec3d z = r.cross( v ).normalized();
    Mat3d by_hand;
    by_hand.row( 0 ) = x.transpose();
    by_hand.row( 1 ) = z.cross( x ).transpose();
    by_hand.row( 2 ) = z.transpose();
    const Mat3d q = rows( date, t );
    CHECK( ( q - by_hand ).cwiseAbs().maxCoeff() < 1e-15 );
    CHECK( ( q * q.transpose() - Mat3d::Identity() ).cwiseAbs().maxCoeff() < 1e-15 );
    const auto pole = dyn::axes_pole( date, t, 0.0 );
    REQUIRE( pole );
    CHECK( ( *pole - z ).norm() < 1e-15 );
    CHECK( std::abs( ( q * r )[0] - r.norm() ) < 1e-9 ); // the Moon on x
    CHECK( ( q * r ).tail< 2 >().norm() < 1e-9 );

    // The rate from the dual offset against a central difference over 1 s; the turn about z is |r x v| / |r|^2, about
    // 2.66e-6 rad/s with the Moon's eccentricity's 11 %.
    const Mat3d q_dot = rate( date, t );
    const Mat3d differences = ( rows( date, moved( t, 1.0 ) ) - rows( date, moved( t, -1.0 ) ) ) / 2.0;
    const double apart = ( q_dot - differences ).cwiseAbs().maxCoeff();
    const Mat3d turn = q_dot * q.transpose();
    const double omega = r.cross( v ).norm() / r.squaredNorm();
    std::println(
        "  the Earth and the Moon's axes on 2026-01-05: turning at {:.6e} rad/s, the rate {:.2e} from the differences",
        turn( 0, 1 ), apart );
    CHECK( apart < 1e-14 );
    CHECK( std::abs( turn( 0, 1 ) / omega - 1.0 ) < 1e-12 );
    CHECK( omega > 2.4e-6 );
    CHECK( omega < 3.0e-6 );
    CHECK( ( turn + turn.transpose() ).cwiseAbs().maxCoeff() < 1e-20 ); // skew

    // Fixed at their epoch: the rows of date there, at every epoch, their rate zero.
    const dyn::OrbitAxesView fixed = view( "earth_moon_fixed" );
    CHECK( fixed.fixed );
    CHECK( rows( fixed, t ) == rows( date, epoch( "2026-01-02T00:00:00 TDB" ) ) );
    CHECK( rate( fixed, t ) == Mat3d::Zero() );

    // Outside the files' intervals (DE432s ends in 2050): the error.
    const auto late = dyn::axes_rows( date, epoch( "2060-01-01T00:00:00 TDB" ), 0.0 );
    REQUIRE( !late );
    CHECK( late.error() == lunorbit::time_frames::TimeError::OutsideEphemerides );
    CHECK(
        std::string_view{ lunorbit::time_frames::describe( late.error() ) } ==
        "epoch outside the ephemerides of the axes' two bodies" );
}

TEST_CASE(
    "Rotating axes: a Cartesian state in them, flown and given back (spec 0032 increment 6.8)", "[trajectory][lunar]" )
{
    // The Moon itself in the Earth and the Moon's axes: x its distance, vx its rate, the rest zero. Its flight starts
    // at DE432s's Moon: the position by the rows, the velocity by the transport term, v = ḋ x + d ẋ (section 10.1 (1));
    // it stays there (the Moon's pull is singular at its centre).
    const Tdb t0 = epoch( "2026-01-03T00:00:00 TDB" );
    const Vec6d moon = moon_at( t0 );
    const double d = moon.head< 3 >().norm();
    const double d_dot = moon.head< 3 >().dot( moon.tail< 3 >() ) / d;
    const dyn::TrajectoryFlight at_moon = fly( trajectory(
        "2026-01-03T00:00:00 TDB", cartesian( "earth_moon", Vec6d{ d, 0.0, 0.0, d_dot, 0.0, 0.0 } ), "end: 0 s" ) );
    const Vec6d start = at_moon.arcs[0].start.x;
    std::println(
        "  the Moon from its distance {:.3f} km and rate {:.6f} km/s: {:.2e} km, {:.2e} km/s from DE432s", d, d_dot,
        ( start - moon ).head< 3 >().norm(), ( start - moon ).tail< 3 >().norm() );
    CHECK( ( start - moon ).head< 3 >().norm() < 1e-9 );
    CHECK( ( start - moon ).tail< 3 >().norm() < 1e-12 );

    // A state 60 000 km from the Earth in the axes, flown for an hour: its end written back in the axes at the end's
    // epoch (r_A = Q r, v_A = Q v + Q̇ r) starts a flight at the first's end.
    const Vec6d local{ 60000.0, 2000.0, -1500.0, 0.05, 2.4, 0.3 };
    const dyn::TrajectoryFlight first =
        fly( trajectory( "2026-01-03T00:00:00 TDB", cartesian( "earth_moon", local ) ) );
    const dyn::FlightEnd& end = first.arcs[0].end;
    const dyn::OrbitAxesView date = view( "earth_moon" );
    const Mat3d q = rows( date, end.epoch );
    const Mat3d q_dot = rate( date, end.epoch );
    Vec6d back;
    back << q * end.x.head< 3 >(), q * end.x.tail< 3 >() + q_dot * end.x.head< 3 >();
    const dyn::TrajectoryFlight second =
        fly( trajectory( std::format( "{}", end.epoch ), cartesian( "earth_moon", back ) ) );
    CHECK( second.arcs[0].start.epoch == end.epoch );
    CHECK( ( second.arcs[0].start.x - end.x ).head< 3 >().norm() < 1e-9 );
    CHECK( ( second.arcs[0].start.x - end.x ).tail< 3 >().norm() < 1e-12 );

    // In the axes fixed at an epoch the velocity is inertial: no transport term.
    const dyn::TrajectoryFlight fixed =
        fly( trajectory( "2026-01-03T00:00:00 TDB", cartesian( "earth_moon_fixed", local ) ) );
    const Mat3d f = rows( view( "earth_moon_fixed" ), t0 );
    CHECK( ( fixed.arcs[0].start.x.head< 3 >() - f.transpose() * local.head< 3 >() ).norm() < 1e-9 );
    CHECK( ( fixed.arcs[0].start.x.tail< 3 >() - f.transpose() * local.tail< 3 >() ).norm() < 1e-15 );
}

TEST_CASE( "Rotating axes: a Cartesian state's partials in them (spec 0032 increment 6.8)", "[trajectory][lunar]" )
{
    // Each component's column (the turn and the transport) and the epoch's against central differences: the epoch's
    // carries the axes' rate and, for the velocity, its rate, Q̈ through the ephemerides' chain in a dual nested in
    // another (the Earth and the Moon's turn is 1e6 times the equator's: Q̇ᵀ v and Q̈ᵀ r 6e-6 and 5e-7 km/s^2 here).
    const Vec6d local{ 60000.0, 2000.0, -1500.0, 0.05, 2.4, 0.3 };
    const auto start_at = [&]( std::size_t free, double step )
    {
        dyn::TrajectoryDescription t =
            trajectory( "2026-01-03T00:00:00 TDB", cartesian( "earth_moon", local ), "end: 0 s" );
        dyn::TimelineEntry& s = t.timeline[0];
        auto& o = std::get< dyn::CartesianOrbit >( s.orbit.value() ); // NOLINT(bugprone-unchecked-optional-access)
        std::array< cfg::Adjustable<>*, 6 > c{ &o.x, &o.y, &o.z, &o.vx, &o.vy, &o.vz };
        if ( free < 6 )
        {
            c[free]->value += step;
            c[free]->free = true;
        }
        else
        {
            const Tdb t0 = s.epoch.value_or( cfg::Adjustable< Tdb >{} ).value;
            s.epoch = cfg::Adjustable< Tdb >{ .value = moved( t0, step ), .free = true };
        }
        const auto f = dyn::fly_trajectory( universe(), t, { .partials = true } );
        REQUIRE( f );
        return f->arcs[0];
    };
    const std::array< double, 7 > steps{ 1.0, 1.0, 1.0, 1e-3, 1e-3, 1e-3, 2.0 }; // km, km/s, s
    double worst = 0.0;
    for ( std::size_t j = 0; j < 7; ++j )
    {
        const double h = steps[j];
        const dyn::FlownArc nominal = start_at( j, 0.0 );
        const Eigen::Matrix< double, 6, 1 > analytic = dyn::dense( nominal.start_partials, 1 ).col( 0 ).head< 6 >();
        const Vec6d differences = ( start_at( j, h ).start.x - start_at( j, -h ).start.x ) / ( 2.0 * h );
        const double allowed = 1e-7 * analytic.norm() + 1e-12;
        INFO(
            std::format(
                "column {}: {:.6e} against the differences' {:.6e}, apart {:.3e}", j, analytic.norm(),
                differences.norm(), ( analytic - differences ).norm() ) );
        CHECK( ( analytic.head< 3 >() - differences.head< 3 >() ).norm() < allowed );
        CHECK( ( analytic.tail< 3 >() - differences.tail< 3 >() ).norm() < allowed );
        worst = std::max( worst, ( analytic - differences ).norm() / allowed );
    }
    std::println(
        "  a Cartesian state's partials in the Earth and the Moon's axes: the worst {:.3g} of its allowance", worst );
}

TEST_CASE( "Rotating axes: elements and a node event in them (spec 0032 increment 6.8)", "[trajectory][lunar]" )
{
    // Keplerian elements in the Earth and the Moon's axes take them fixed at the state's epoch (section 7.1): the start
    // is Qᵀ of the elements' state, no transport term. The ascending node on the Moon's orbital plane ends the arc 30
    // deg of anomaly later, where the state's z in the axes of that epoch is zero.
    const Tdb t0 = epoch( "2026-01-03T00:00:00 TDB" );
    const std::string elements = "      type: keplerian\n      center: Earth\n      frame: earth_moon\n      "
                                 "semi_major_axis: 7000 km\n      eccentricity: 0.01\n      inclination: 30 deg\n      "
                                 "node: 20 deg\n      argument_of_perigee: 0 deg\n      true_anomaly: -30 deg\n";
    const dyn::TrajectoryFlight f = fly( trajectory( "2026-01-03T00:00:00 TDB", elements ) );
    const Vec6d local = dyn::keplerian_state( 7000.0, 0.01, 30.0 * deg, 20.0 * deg, 0.0, -30.0 * deg, gm );
    const Mat3d q0 = rows( view( "earth_moon" ), t0 );
    CHECK( ( f.arcs[0].start.x.head< 3 >() - q0.transpose() * local.head< 3 >() ).norm() < 1e-9 );
    CHECK( ( f.arcs[0].start.x.tail< 3 >() - q0.transpose() * local.tail< 3 >() ).norm() < 1e-12 );

    const dyn::TrajectoryFlight node =
        fly( trajectory( "2026-01-03T00:00:00 TDB", elements, "end: ascending_node(earth_moon)" ) );
    const dyn::FlightEnd& end = node.arcs[0].end;
    const double seconds = ( end.epoch - t0 ).to_seconds();
    const Mat3d q = rows( view( "earth_moon" ), end.epoch );
    const Vec3d r = q * end.x.head< 3 >();
    const Vec3d v = q * end.x.tail< 3 >();
    std::println( "  the ascending node after {:.3f} s: z {:.2e} km, vz {:.6f} km/s", seconds, r[2], v[2] );
    CHECK( std::abs( r[2] ) < 1e-6 );
    CHECK( v[2] > 0.0 );
    const double period = 2.0 * std::numbers::pi * std::sqrt( 7000.0 * 7000.0 * 7000.0 / gm );
    CHECK( seconds > 0.05 * period );
    CHECK( seconds < 0.12 * period );
}

TEST_CASE( "Rotating axes: the errors (spec 0032 increment 6.8)", "[trajectory][lunar]" )
{
    using V = std::vector< std::string >;
    const auto errors_of = []( std::string_view axes )
    {
        V out;
        auto r = dyn::read_universe( universe_text( axes ), "u.yaml" );
        if ( !r )
        {
            for ( const lunorbit::Error& e : r.error() )
            {
                out.push_back( std::format( "{}: {}", e.path, e.message ) );
            }
            return out;
        }
        auto resolved = dyn::resolve_universe( *r );
        if ( !resolved )
        {
            for ( const lunorbit::Error& e : resolved.error() )
            {
                out.push_back( std::format( "{}: {}", e.path, e.message ) );
            }
        }
        return out;
    };
    CHECK(
        errors_of( "axes:\n  - name: lonely\n    type: rotating\n    body: Earth\n" ) ==
        V{ "axes.lonely: axes that turn with two bodies need the second: name it as `secondary`, the first `body`" } );
    CHECK(
        errors_of( "axes:\n  - name: twice\n    type: rotating\n    body: Earth\n    secondary: Earth\n" ) ==
        V{ "axes.twice.secondary: the second body is the first, Earth" } );
    const V equator = errors_of( "axes:\n  - name: eq\n    type: equator\n    body: Earth\n    secondary: Moon\n" );
    CHECK(
        std::ranges::find(
            equator, std::string{ "axes.eq.secondary: only axes of type rotating have a second body" } ) !=
        equator.end() );

    // The Earth and Mars: DE432s holds Mars's barycentre alone, so a use of the axes is an error at the use.
    const auto f = dyn::fly_trajectory(
        universe(),
        trajectory( "2026-01-03T00:00:00 TDB", cartesian( "earth_mars", Vec6d{ 7000.0, 0, 0, 0, 7.5, 0 } ) ),
        { .options = tight } );
    REQUIRE( !f );
    REQUIRE( f.error().size() == 1 );
    CHECK( f.error()[0].path == "timeline.start.orbit.frame" );
    CHECK( f.error()[0].message == "the universe's ephemerides hold no chain of Mars about Earth" );
}

TEST_CASE( "A barycentre: a state about it, flown about either body (spec 0032 increment 6.9)", "[trajectory][lunar]" )
{
    // Section 10.4: the Earth-Moon barycentre by its NAIF id, its gm DE440's (BODY3_GM, the Earth's and the Moon's
    // together), read from the file.
    const auto emb = std::ranges::find( universe().bodies, std::string{ "EMB" }, &dyn::UniverseBody::name );
    REQUIRE( emb != universe().bodies.end() );
    CHECK( emb->naif_id == std::optional< std::int32_t >{ 3 } );
    CHECK( emb->gm == std::optional< double >{ 4.0350323562548019e+05 } );
    CHECK(
        emb->sources.value_or( dyn::ConstantSources{} ).gm ==
        std::optional< std::filesystem::path >{ LUNORBIT_GM_DE440_PATH } );
    CHECK( dyn::detail::universe_impl::barycentre( *emb ) );

    // A state beyond the Moon about the barycentre in the Earth and the Moon's axes, flown for a day about the Earth
    // (`lunar`) and about the Moon (`selene`): each the trajectory of the same state turned by hand into ICRF about
    // the dynamics' centre (r = Qᵀ r_A, v = Qᵀ v_A + Q̇ᵀ r_A, plus DE432s's barycentre about it), to the integrator's
    // tolerance. The two dynamics are not one trajectory: each centre's own motion is its pull alone.
    const Tdb t0 = epoch( "2026-01-03T00:00:00 TDB" );
    const Vec6d local{ 440000.0, 0.0, 20000.0, 0.0, 0.15, 0.0 };
    const dyn::OrbitAxesView date = view( "earth_moon" );
    const Mat3d q = rows( date, t0 );
    const Mat3d q_dot = rate( date, t0 );
    Vec6d about;
    about << q.transpose() * local.head< 3 >(),
        q.transpose() * local.tail< 3 >() + q_dot.transpose() * local.head< 3 >();
    const Vec6d barycentre = moon_at( t0, 3 );
    struct Centre
    {
        std::string_view dynamics;
        std::string_view body;
        Vec6d state;
    };
    const std::array centres{
        Centre{ .dynamics = "lunar", .body = "Earth", .state = Vec6d{ about + barycentre } },
        Centre{ .dynamics = "selene", .body = "Moon", .state = Vec6d{ about + barycentre - moon_at( t0 ) } }
    };
    for ( const Centre& c : centres )
    {
        INFO( c.dynamics );
        const dyn::TrajectoryFlight written = fly(
            trajectory( "2026-01-03T00:00:00 TDB", cartesian( "earth_moon", local, "EMB" ), "end: 1 d", c.dynamics ) );
        const dyn::TrajectoryFlight by_hand = fly(
            trajectory( "2026-01-03T00:00:00 TDB", cartesian( "icrf", c.state, c.body ), "end: 1 d", c.dynamics ) );
        const Vec6d start = written.arcs[0].start.x - by_hand.arcs[0].start.x;
        const Vec6d end = written.arcs[0].end.x - by_hand.arcs[0].end.x;
        std::println(
            "  about the barycentre, flown a day about the {}: {:.2e} km, {:.2e} km/s from by hand at the start, "
            "{:.2e} "
            "km, {:.2e} km/s at the end",
            c.body, start.head< 3 >().norm(), start.tail< 3 >().norm(), end.head< 3 >().norm(),
            end.tail< 3 >().norm() );
        CHECK( start.head< 3 >().norm() < 1e-9 );
        CHECK( start.tail< 3 >().norm() < 1e-12 );
        CHECK( end.head< 3 >().norm() < 1e-8 );
        CHECK( end.tail< 3 >().norm() < 1e-13 );
    }
}

TEST_CASE( "A barycentre: a dynamics about it refused (spec 0032 increment 6.9)", "[trajectory][lunar]" )
{
    auto r = dyn::read_universe(
        universe_text(
            "  - name: about_emb\n    center: EMB\n    forces:\n      - type: point_mass\n        body: Earth\n" ),
        "u.yaml" );
    REQUIRE( r );
    const auto resolved = dyn::resolve_universe( *r );
    REQUIRE( !resolved );
    std::vector< std::string > errors;
    for ( const lunorbit::Error& e : resolved.error() )
    {
        errors.push_back( std::format( "{}: {}", e.path, e.message ) );
    }
    CHECK(
        errors == std::vector< std::string >{
                      "dynamics.about_emb.center: EMB is a barycentre (NAIF 3), with no point mass of its "
                      "own to be a dynamics' central term: name a body as the centre, the barycentre as a "
                      "state's or a function's" } );
}

} // namespace
} // namespace lunorbit_unity_id
