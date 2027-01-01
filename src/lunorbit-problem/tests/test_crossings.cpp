// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// A flight's crossings and its functions' values (spec 0037 section 3, increment 37.2): test 3, a low lunar orbit over
// the day of the total lunar eclipse of 2026-03-03, the Moon's and the Earth's shadows' contacts against SpiceyPy's
// gfoclt on the same orbit flown by SciPy (oracle/independent/gen_eclipse_reference.py); the values; the errors. The
// lunar work runs on the host and the GPU alone (spec 0032 section 10).
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <format>
#include <fstream>
#include <map>
#include <print>
#include <sstream>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/host/trajectory_config.hpp"
#include "lunorbit/dynamics/host/trajectory_description.hpp"
#include "lunorbit/dynamics/host/trajectory_flight.hpp"
#include "lunorbit/dynamics/host/universe.hpp"
#include "lunorbit/dynamics/host/universe_config.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/problem/host/crossings.hpp"
#include "lunorbit/time_frames/host/config.hpp"

namespace lunorbit_unity_id
{
namespace
{

namespace dyn = lunorbit::dynamics;
namespace pr = lunorbit::problem;
using Tdb = lunorbit::time_frames::Epoch< lunorbit::time_frames::TimeScale::TDB >;
using Lines = std::vector< std::pair< std::string, std::string > >;

void report( const std::vector< lunorbit::Error >& errors )
{
    for ( const lunorbit::Error& e : errors )
    {
        UNSCOPED_INFO( e.path << ": " << e.message );
    }
}

// The oracle's file: the GMs, the start, and each occultation's window by occulter and kind.
struct Reference
{
    std::array< double, 3 > gm{}; // the Moon's, the Earth's, the Sun's
    double start{ 0.0 };          // TDB seconds from 2000-01-01T00:00:00
    std::array< double, 6 > x{};
    std::map< std::string, std::vector< std::pair< double, double > > > windows; // "Moon penumbra": entry, exit
};

[[nodiscard]] const Reference& reference()
{
    static const Reference r = []
    {
        std::ifstream in{ LUNORBIT_ECLIPSE_REFERENCE_PATH };
        REQUIRE( in );
        Reference out;
        std::string line;
        while ( std::getline( in, line ) )
        {
            std::istringstream s{ line };
            std::string head;
            s >> head;
            if ( head.starts_with( '#' ) )
            {
                continue;
            }
            if ( head == "gm" )
            {
                s >> out.gm[0] >> out.gm[1] >> out.gm[2];
            }
            else if ( head == "start" )
            {
                s >> out.start;
                for ( double& v : out.x )
                {
                    s >> v;
                }
            }
            else
            {
                std::string kind;
                double entry = 0.0;
                double exit = 0.0;
                s >> kind >> entry >> exit;
                out.windows[std::format( "{} {}", head, kind )].emplace_back( entry, exit );
            }
            REQUIRE( s );
        }
        return out;
    }();
    return r;
}

// The Moon, the Earth and the Sun from DE440s about the Moon with the oracle's GMs, the radii as spec 0037's shadow
// takes them (the Moon's shape, pck00011's BODYnnn_RADII); the point masses of the oracle's flight.
[[nodiscard]] const dyn::UniverseDescription& universe()
{
    static const dyn::UniverseDescription u = []
    {
        const Reference& r = reference();
        const std::string text = std::format(
            R"(schema_version: 1
kind: universe
name: eclipse
constants:
  - {}
ephemerides:
  - {}
bodies:
  - name: Moon
    gm: {:.17g} km^3/s^2
    shape:
      equatorial_radius: 1737.4 km
  - name: Earth
    gm: {:.17g} km^3/s^2
  - name: Sun
    gm: {:.17g} km^3/s^2
spacecraft:
  - name: probe
dynamics:
  - name: selene
    center: Moon
    forces:
      - type: point_mass
        body: Moon
      - type: third_body
        body: Earth
      - type: third_body
        body: Sun
)",
            LUNORBIT_PCK_PATH, LUNORBIT_DE440S_PATH, r.gm[0], r.gm[1], r.gm[2] );
        auto read = dyn::read_universe( text, "eclipse.yaml" );
        if ( !read )
        {
            report( read.error() );
        }
        REQUIRE( read );
        auto resolved = dyn::resolve_universe( *read );
        if ( !resolved )
        {
            report( resolved.error() );
        }
        REQUIRE( resolved );
        return resolved.value_or( dyn::UniverseDescription{} );
    }();
    return u;
}

// A control point's entry: a state about the Moon in ICRF at `epoch` [s].
[[nodiscard]] std::string control( std::string_view name, double epoch, const auto& x )
{
    return std::format(
        R"(  - name: {}
    type: control
    epoch: {:.17g} TDB
    mass: 500 kg
    orbit:
      type: cartesian
      center: Moon
      frame: icrf
      x: {:.17g} km
      y: {:.17g} km
      z: {:.17g} km
      vx: {:.17g} km/s
      vy: {:.17g} km/s
      vz: {:.17g} km/s
)",
        name, epoch / 86400.0, x[0], x[1], x[2], x[3], x[4], x[5] );
}

// The oracle's start flown for a day: `day` alone, or split at noon into `morning` and `afternoon` (the boundary inside
// the Earth's umbra); with `noon`, the afternoon flown from a control point of that state (a meeting there).
[[nodiscard]] dyn::TrajectoryDescription day( bool split, const dyn::FlightEnd* noon = nullptr )
{
    const Reference& r = reference();
    std::string text = "schema_version: 2\nkind: trajectory\nname: eclipse\nspacecraft: probe\ntimeline:\n";
    text += control( "start", r.start, r.x );
    if ( !split )
    {
        text += "  - name: day\n    dynamics: selene\n    end: 24 h\n";
    }
    else
    {
        text += "  - name: morning\n    dynamics: selene\n    end: 12 h\n";
        if ( noon != nullptr )
        {
            text += control( "noon", ( noon->epoch - Tdb{} ).to_seconds(), noon->x );
        }
        text += "  - name: afternoon\n    dynamics: selene\n    end: 12 h\n";
    }
    auto t = dyn::read_trajectory( text, universe() );
    if ( !t )
    {
        report( t.error() );
    }
    REQUIRE( t );
    return t.value_or( dyn::TrajectoryDescription{} );
}

[[nodiscard]] dyn::TrajectoryFlight fly( const dyn::TrajectoryDescription& t, bool keep = true )
{
    auto f =
        dyn::fly_trajectory( universe(), t, { .options = { .rtol = 1e-13, .atol = 1e-13 }, .keep_solutions = keep } );
    if ( !f )
    {
        report( f.error() );
    }
    REQUIRE( f );
    return f.value_or( dyn::TrajectoryFlight{} );
}

[[nodiscard]] std::vector< pr::ConstraintDescription > functions_of(
    const Lines& lines, const dyn::TrajectoryDescription& t, pr::FunctionForm form )
{
    auto f = pr::flight_functions( lines, universe(), t, form );
    if ( !f )
    {
        report( f.error() );
    }
    REQUIRE( f );
    return f.value_or( std::vector< pr::ConstraintDescription >{} );
}

[[nodiscard]] double seconds( const Tdb& t )
{
    return ( t - Tdb{} ).to_seconds();
}

[[nodiscard]] Tdb at_seconds( double s )
{
    const auto d = lunorbit::time_frames::Duration::nearest( s );
    REQUIRE( d );
    return Tdb{} + d.value();
}

[[nodiscard]] Lines contacts()
{
    return {
        { "Moon-penumbra", "Moon.penumbra = 0 rad" },
        { "Moon-umbra", "Moon.umbra = 0 rad" },
        { "Earth-penumbra", "Earth.penumbra = 0 rad" },
        { "Earth-umbra", "Earth.umbra = 0 rad" },
    };
}

// Each function's crossings against the oracle's windows: the falling ones its entries, the rising its exits, in
// order; the largest difference [s].
[[nodiscard]] double against_oracle( const std::vector< pr::Crossing >& crossings )
{
    double worst = 0.0;
    const Lines lines = contacts();
    for ( const auto& [name, line] : lines )
    {
        std::string key = name;
        std::ranges::replace( key, '-', ' ' );
        const auto& windows = reference().windows.at( key );
        std::vector< double > entries;
        std::vector< double > exits;
        for ( const pr::Crossing& c : crossings )
        {
            if ( c.function == name )
            {
                ( c.rising ? exits : entries ).push_back( seconds( c.epoch ) );
            }
        }
        INFO( name );
        REQUIRE( entries.size() == windows.size() );
        REQUIRE( exits.size() == windows.size() );
        for ( std::size_t i = 0; i < windows.size(); ++i )
        {
            INFO(
                std::format(
                    "window {}: {} to {} against {} to {}", i, entries[i], exits[i], windows[i].first,
                    windows[i].second ) );
            CHECK( std::abs( entries[i] - windows[i].first ) <= 1e-3 );
            CHECK( std::abs( exits[i] - windows[i].second ) <= 1e-3 );
            worst = std::max(
                { worst, std::abs( entries[i] - windows[i].first ), std::abs( exits[i] - windows[i].second ) } );
        }
    }
    return worst;
}

TEST_CASE( "Crossings: the shadows' contacts against gfoclt (spec 0037 test 3)", "[problem][lunar][crossings]" )
{
    REQUIRE( reference().windows.at( "Moon penumbra" ).size() == 12 );
    REQUIRE( reference().windows.at( "Earth umbra" ).size() == 1 );
    const dyn::TrajectoryDescription t = day( false );
    const dyn::TrajectoryFlight f = fly( t );
    const auto crossings =
        pr::function_crossings( universe(), t, f, functions_of( contacts(), t, pr::FunctionForm::Crossing ) );
    if ( !crossings )
    {
        report( crossings.error() );
    }
    REQUIRE( crossings );
    REQUIRE( crossings->size() == 2 * ( 12 + 12 + 1 + 1 ) );
    CHECK(
        std::ranges::is_sorted(
            *crossings, []( const pr::Crossing& a, const pr::Crossing& b ) { return a.epoch < b.epoch; } ) );
    const double worst = against_oracle( *crossings );
    std::println(
        "  a day on a low lunar orbit, 26 shadows' windows: the crossings within {:.2e} s of gfoclt's", worst );

    // Split at noon, inside the Earth's umbra: the same crossings, each on its arc.
    const dyn::TrajectoryDescription split = day( true );
    const dyn::TrajectoryFlight split_flight = fly( split );
    const auto halves = pr::function_crossings(
        universe(), split, split_flight, functions_of( contacts(), split, pr::FunctionForm::Crossing ) );
    REQUIRE( halves );
    REQUIRE( halves->size() == crossings->size() );
    CHECK( against_oracle( *halves ) <= 1e-3 );
    for ( const pr::Crossing& c : *halves )
    {
        CHECK( c.arc == ( seconds( c.epoch ) - reference().start <= 43200.0 ? 0U : 1U ) );
    }

    // The afternoon flown again from a control point at noon with the morning's end: the trajectory has a meeting
    // there, which the functions' problem reads without rows (found by test 4's flights from Lee's states).
    const dyn::TrajectoryDescription restarted = day( true, &split_flight.arcs.front().end );
    const auto again = pr::function_crossings(
        universe(), restarted, fly( restarted ), functions_of( contacts(), restarted, pr::FunctionForm::Crossing ) );
    if ( !again )
    {
        report( again.error() );
    }
    REQUIRE( again );
    REQUIRE( again->size() == crossings->size() );
    CHECK( against_oracle( *again ) <= 1e-3 );
}

TEST_CASE( "Crossings: the functions' values at the epochs (spec 0037 section 3)", "[problem][lunar][crossings]" )
{
    // At the oracle's contacts the contacts are zero within their rates times gfoclt's and the flights' differences,
    // the light 1 at a penumbra's entry and 0 at the umbra's middle.
    const dyn::TrajectoryDescription t = day( false );
    const dyn::TrajectoryFlight f = fly( t );
    const auto& penumbra = reference().windows.at( "Moon penumbra" ).front();
    const auto& umbra = reference().windows.at( "Earth umbra" ).front();
    const std::array< Tdb, 4 > epochs{ at_seconds( penumbra.first ), at_seconds( penumbra.second ),
                                       at_seconds( 0.5 * ( umbra.first + umbra.second ) ), at_seconds( umbra.first ) };
    const Lines heads{ { "moon", "Moon.penumbra" },
                       { "lit", "Moon.light" },
                       { "earth", "Earth.umbra" },
                       { "earth-light", "Earth.light" } };
    const auto values =
        pr::function_values( universe(), t, f, functions_of( heads, t, pr::FunctionForm::Value ), epochs );
    if ( !values )
    {
        report( values.error() );
    }
    REQUIRE( values );
    REQUIRE( values->size() == 4 );
    std::println(
        "  values at gfoclt's contacts: the Moon's penumbra {:.1e} and {:.1e} rad, the Earth's umbra {:.1e} rad",
        ( *values )[0][0], ( *values )[0][1], ( *values )[2][3] );
    CHECK( std::abs( ( *values )[0][0] ) <= 1e-8 );
    CHECK( std::abs( ( *values )[0][1] ) <= 1e-8 );
    CHECK( std::abs( ( *values )[2][3] ) <= 1e-8 );
    CHECK( ( *values )[1][0] >= 1.0 - 1e-12 );
    CHECK( ( *values )[3][2] == 0.0 );
    CHECK( ( *values )[2][2] < 0.0 );

    // A rounding beyond either end is that end, to the bit; a millisecond is outside.
    using lunorbit::time_frames::Duration;
    const Tdb begin = f.arcs.front().start.epoch;
    const Tdb end = f.arcs.back().end.epoch;
    const std::array< Tdb, 4 > ends{ begin, begin - Duration::from_nanoseconds( 500 ), end,
                                     end + Duration::from_nanoseconds( 500 ) };
    const auto at_ends =
        pr::function_values( universe(), t, f, functions_of( heads, t, pr::FunctionForm::Value ), ends );
    REQUIRE( at_ends );
    CHECK( ( *at_ends )[0][0] == ( *at_ends )[0][1] );
    CHECK( ( *at_ends )[0][2] == ( *at_ends )[0][3] );
    const std::array< Tdb, 1 > beyond{ end + Duration::from_milliseconds( 1 ) };
    CHECK( !pr::function_values( universe(), t, f, functions_of( heads, t, pr::FunctionForm::Value ), beyond ) );

    // An epoch outside the flight.
    const std::array< Tdb, 1 > late{ at_seconds( reference().start + 2.0 * 86400.0 ) };
    const auto outside =
        pr::function_values( universe(), t, f, functions_of( heads, t, pr::FunctionForm::Value ), late );
    REQUIRE( !outside );
    CHECK( outside.error()[0].path == "epochs[0]" );
    CHECK( outside.error()[0].message.contains( "is outside the flight" ) );
}

TEST_CASE( "Crossings: the errors (spec 0037 section 3)", "[problem][lunar][crossings]" )
{
    const dyn::TrajectoryDescription t = day( false );
    const auto message = []( const auto& r ) -> std::string
    {
        REQUIRE( !r );
        std::string out;
        for ( const lunorbit::Error& e : r.error() )
        {
            out += e.path + ": " + e.message + "\n";
        }
        UNSCOPED_INFO( out );
        return out;
    };
    // A crossing needs its value (a line without one as the reader says, a description with bounds here); a mean and
    // delta_v are refused; a line's own error is located at its name.
    CHECK( message( pr::flight_functions( { { "lit", "Moon.light" } }, universe(), t, pr::FunctionForm::Crossing ) )
               .contains( "functions.lit: a crossing is of a value" ) );
    std::vector< pr::ConstraintDescription > bounded =
        functions_of( { { "lit", "Moon.light" } }, t, pr::FunctionForm::Value );
    bounded[0].equal.reset();
    bounded[0].min = 0.5;
    CHECK( message( pr::function_crossings( universe(), t, fly( t ), bounded ) )
               .contains( "functions.lit: a crossing is of a value" ) );
    CHECK( message(
               pr::flight_functions(
                   { { "a", "mean Moon.semi_major_axis = 1800 km" } }, universe(), t, pr::FunctionForm::Crossing ) )
               .contains( "functions.a: a mean is not a function of a stored step's state" ) );
    CHECK( message( pr::flight_functions( { { "x", "Moon.lihgt = 1" } }, universe(), t, pr::FunctionForm::Crossing ) )
               .contains( "functions.x" ) );
    // A condition is a range (spec 0042 section 4.3): a head alone and a value are refused, each with the forms.
    CHECK( message( pr::flight_functions( { { "lit", "Moon.light" } }, universe(), t, pr::FunctionForm::Condition ) )
               .contains( "functions.lit: a condition is a function within a range" ) );
    CHECK(
        message( pr::flight_functions( { { "lit", "Moon.light = 0.5" } }, universe(), t, pr::FunctionForm::Condition ) )
            .contains( "functions.lit: a function reaches a value at instants, which are its crossings" ) );
    CHECK( message(
               pr::function_intervals(
                   universe(), t, fly( t ), functions_of( contacts(), t, pr::FunctionForm::Crossing ) ) )
               .contains( "functions.Moon-penumbra: a condition is a function within a range" ) );
    // A flight without its stored steps.
    const dyn::TrajectoryFlight bare = fly( t, false );
    CHECK(
        message(
            pr::function_crossings( universe(), t, bare, functions_of( contacts(), t, pr::FunctionForm::Crossing ) ) )
            .contains( "timeline.day: the flight has no stored steps: fly it with keep_solutions" ) );
}

[[nodiscard]] std::vector< std::vector< pr::FlightInterval > > intervals_of(
    const Lines& conditions, const dyn::TrajectoryDescription& t, const dyn::TrajectoryFlight& f )
{
    auto found = pr::function_intervals( universe(), t, f, functions_of( conditions, t, pr::FunctionForm::Condition ) );
    if ( !found )
    {
        report( found.error() );
    }
    REQUIRE( found );
    return found.value_or( std::vector< std::vector< pr::FlightInterval > >{} );
}

// The largest difference of two interval lists' ends [s]; the lists of one length.
[[nodiscard]] double apart( const std::vector< pr::FlightInterval >& a, const std::vector< pr::FlightInterval >& b )
{
    REQUIRE( a.size() == b.size() );
    double worst = 0.0;
    for ( std::size_t i = 0; i < a.size(); ++i )
    {
        worst = std::max(
            { worst, std::abs( ( a[i].start - b[i].start ).to_seconds() ),
              std::abs( ( a[i].end - b[i].end ).to_seconds() ) } );
    }
    return worst;
}

TEST_CASE( "Crossings: the times a condition holds (spec 0042 (5) and (6))", "[problem][lunar][crossings]" )
{
    const dyn::TrajectoryDescription t = day( false );
    const dyn::TrajectoryFlight f = fly( t );
    const Tdb begin = f.arcs.front().start.epoch;
    const Tdb end = f.arcs.back().end.epoch;

    // (5): inside a shadow its contact's angle is negative, so the times it is not positive are gfoclt's windows.
    const Lines shadows{ { "Moon-penumbra", "Moon.penumbra <= 0 rad" },
                         { "Moon-umbra", "Moon.umbra <= 0 rad" },
                         { "Earth-penumbra", "Earth.penumbra <= 0 rad" },
                         { "Earth-umbra", "Earth.umbra <= 0 rad" } };
    const auto against_windows = [&]( const std::vector< std::vector< pr::FlightInterval > >& found )
    {
        REQUIRE( found.size() == shadows.size() );
        double worst = 0.0;
        for ( std::size_t i = 0; i < shadows.size(); ++i )
        {
            std::string key = shadows[i].first;
            std::ranges::replace( key, '-', ' ' );
            INFO( key );
            const auto& windows = reference().windows.at( key );
            REQUIRE( found[i].size() == windows.size() );
            for ( std::size_t j = 0; j < windows.size(); ++j )
            {
                worst = std::max(
                    { worst, std::abs( seconds( found[i][j].start ) - windows[j].first ),
                      std::abs( seconds( found[i][j].end ) - windows[j].second ) } );
            }
        }
        return worst;
    };
    const auto found = intervals_of( shadows, t, f );
    const double worst = against_windows( found );
    std::println( "  26 shadows' windows as intervals: within {:.2e} s of gfoclt's", worst );
    CHECK( worst <= 1e-3 );

    // The bound the other way is the rest of the flight: it holds at the flight's start and at its end.
    const auto lit = intervals_of( { { "lit", "Moon.penumbra >= 0 rad" } }, t, f ).front();
    REQUIRE( lit.size() == found[0].size() + 1 );
    CHECK( lit.front().start == begin );
    CHECK( lit.back().end == end );
    for ( std::size_t j = 0; j < found[0].size(); ++j )
    {
        CHECK( std::abs( ( lit[j].end - found[0][j].start ).to_seconds() ) <= 2e-3 );
        CHECK( std::abs( ( lit[j + 1].start - found[0][j].end ).to_seconds() ) <= 2e-3 );
    }

    // (6): a range is its two bounds' times in common: the light between a quarter and three quarters, twice a shadow.
    const auto parts = intervals_of(
        { { "low", "Moon.light >= 0.25" }, { "high", "Moon.light <= 0.75" }, { "band", "Moon.light in (0.25, 0.75)" } },
        t, f );
    std::vector< pr::FlightInterval > common;
    for ( std::size_t i = 0, j = 0; i < parts[0].size() && j < parts[1].size(); )
    {
        const Tdb lo = std::max( parts[0][i].start, parts[1][j].start );
        const Tdb hi = std::min( parts[0][i].end, parts[1][j].end );
        if ( lo < hi )
        {
            common.push_back( pr::FlightInterval{ .start = lo, .end = hi } );
        }
        ( parts[0][i].end < parts[1][j].end ? i : j ) += 1;
    }
    CHECK( parts[2].size() == 2 * found[1].size() );
    CHECK( apart( parts[2], common ) <= 2e-3 );

    // Always and never; the flight's span.
    const auto radius =
        intervals_of( { { "far", "Moon.radius >= 1000 km" }, { "near", "Moon.radius <= 1000 km" } }, t, f );
    REQUIRE( radius[0].size() == 1 );
    CHECK( radius[0][0].start == begin );
    CHECK( radius[0][0].end == end );
    CHECK( radius[1].empty() );
    const auto span = pr::flight_span( f );
    REQUIRE( span.size() == 1 );
    CHECK( span[0].start == begin );
    CHECK( span[0].end == end );
    CHECK( pr::flight_span( fly( t, false ) ).size() == 1 ); // the arcs' ends alone

    // An angle with one bound holds within half a turn of it: the argument of latitude from the ascending node to the
    // descending one, where z is positive; the far side is found by bisection.
    const auto halves = intervals_of(
        { { "u", "Moon.argument_of_latitude(icrf) >= 0 deg" },
          { "north", "Moon.z(icrf) >= 0 km" },
          { "v", "Moon.argument_of_latitude(icrf) <= 0 deg" },
          { "south", "Moon.z(icrf) <= 0 km" } },
        t, f );
    CHECK( halves[0].size() >= 12 );
    CHECK( apart( halves[0], halves[1] ) <= 5e-3 );
    CHECK( apart( halves[2], halves[3] ) <= 5e-3 );

    // Split at noon, inside the Earth's umbra: an interval across the arcs' boundary is one; so with a control point
    // there, whose two sides meet.
    const dyn::TrajectoryDescription split = day( true );
    const dyn::TrajectoryFlight split_flight = fly( split );
    CHECK( against_windows( intervals_of( shadows, split, split_flight ) ) <= 1e-3 );
    CHECK( pr::flight_span( split_flight ).size() == 1 );
    const dyn::TrajectoryDescription restarted = day( true, &split_flight.arcs.front().end );
    const dyn::TrajectoryFlight restarted_flight = fly( restarted );
    CHECK( against_windows( intervals_of( shadows, restarted, restarted_flight ) ) <= 1e-3 );
    CHECK( pr::flight_span( restarted_flight ).size() == 1 );

    // The afternoon from a control point an hour after the morning's end: two runs, and what holds throughout holds
    // over each.
    dyn::FlightEnd later = split_flight.arcs.front().end;
    later.epoch = later.epoch + lunorbit::time_frames::Duration::from_seconds( 3600 );
    const dyn::TrajectoryDescription apart_by_an_hour = day( true, &later );
    const dyn::TrajectoryFlight two_runs = fly( apart_by_an_hour );
    const auto runs = pr::flight_span( two_runs );
    REQUIRE( runs.size() == 2 );
    CHECK( runs[0].start == begin );
    CHECK( runs[0].end == split_flight.arcs.front().end.epoch );
    CHECK( std::abs( ( runs[1].start - later.epoch ).to_seconds() ) <= 1e-6 ); // the document's day count
    const auto over_runs = intervals_of( { { "far", "Moon.radius >= 1000 km" } }, apart_by_an_hour, two_runs ).front();
    REQUIRE( over_runs.size() == 2 );
    CHECK( apart( over_runs, runs ) == 0.0 );
}

} // namespace
} // namespace lunorbit_unity_id
