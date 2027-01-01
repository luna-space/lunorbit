// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// TLEs, OMMs and the fit (spec 0023 tests 4 to 6): the paper's verification set read and written back; errors that
// name the field; the OMM in KVN 3.0 and 2.0 read back; a closed loop: an ephemeris made by SGP4 itself refitted.
#include <array>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <string>
#include <utility>
#include <vector>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/model_config.hpp"
#include "lunorbit/dynamics/sgp4.hpp"
#include "lunorbit/host/config/yaml.hpp"
#include "lunorbit/products/host/omm.hpp"
#include "lunorbit/products/host/tle.hpp"
#include "lunorbit/products/host/tle_fit.hpp"
#include "lunorbit/products/host/universe.hpp"
#include "lunorbit/time_frames/earth_orientation.hpp"
#include "lunorbit/time_frames/host/earth_orientation.hpp"
#include "lunorbit/time_frames/host/oem.hpp"
#include "lunorbit/time_frames/teme.hpp"

namespace lunorbit_unity_id
{

using namespace lunorbit;
using namespace lunorbit::products;
namespace tf = lunorbit::time_frames;
using Catch::Matchers::ContainsSubstring;

namespace
{

struct Pair
{
    std::string line1;
    std::string line2;
};

std::vector< Pair > verification_set()
{
    std::ifstream in{ std::string{ LUNORBIT_ORACLE_DATA_DIR } + "/SGP4-VER.TLE" };
    std::vector< Pair > out;
    std::string line;
    std::string first;
    while ( std::getline( in, line ) )
    {
        if ( line.starts_with( "1 " ) )
        {
            first = line.substr( 0, 69 );
        }
        else if ( line.starts_with( "2 " ) )
        {
            out.push_back( { .line1 = first, .line2 = line.substr( 0, 69 ) } );
        }
    }
    return out;
}

// The set writes a zero exponent field as "00000-0" and "00000+0", and one line has a blank ephemeris type: the writer
// writes "00000-0" and 0. Everything else is compared by character.
std::string canonical( std::string line )
{
    for ( std::size_t at = line.find( "00000+0" ); at != std::string::npos; at = line.find( "00000+0" ) )
    {
        line[at + 5] = '-';
    }
    if ( line.size() > 62 && line[62] == ' ' )
    {
        line[62] = '0';
    }
    return line;
}

const tf::EarthOrientation& table()
{
    static const tf::EarthOrientation t = []
    {
        const std::string d{ LUNORBIT_IERS_TABLES_DIR };
        const auto series = tf::read_cip_series( d + "/tab5.2a.txt", d + "/tab5.2b.txt", d + "/tab5.2d.txt" ).value();
        const auto eop = tf::read_finals2000a( LUNORBIT_EOP_2026_PATH ).value();
        const auto day = []( double mjd )
        {
            return Tdb::from_offset(
                Duration::from_seconds( static_cast< long long >( ( mjd - 51544.0 ) * 86400.0 ) ) );
        };
        return tf::build_earth_orientation( series, eop, tf::LeapSecondTable::iers(), day( 61049.0 ), day( 61053.0 ) )
            .value();
    }();
    return t;
}

// An ephemeris made by SGP4 from `truth`: its states in ITRF at the time tags `tags` of `time_system`.
tf::Oem sgp4_ephemeris( const Tle& truth, const std::vector< tf::DateTime >& tags, const std::string& time_system )
{
    const Tdb epoch = tle_epoch( truth.epoch_year, truth.epoch_day ).value();
    const auto model = dynamics::sgp4_init( sgp4_elements( truth ) ).value();
    tf::OemSegment s;
    s.metadata = { .object_name = "06251",
                   .object_id = "1962-025E",
                   .center_name = "EARTH",
                   .ref_frame = "ITRF2000",
                   .time_system = time_system,
                   .interpolation = "LAGRANGE",
                   .interpolation_degree = 8 };
    for ( const tf::DateTime& tag : tags )
    {
        const Tdb t = tf::oem_epoch( tag, time_system ).value();
        const double minutes = ( tf::tt_from_tdb( t ) - tf::tt_from_tdb( epoch ) ).to_seconds() / 60.0;
        const auto x = dynamics::sgp4_propagate( model, minutes ).value();
        const auto m = tf::itrf_from_teme( table().view(), t ).value();
        s.states.push_back( { .epoch = tag, .x = tf::itrf_state_from_teme( m, Vec6d{ x } ) } );
    }
    s.metadata.start_time = s.states.front().epoch;
    s.metadata.stop_time = s.states.back().epoch;
    tf::Oem oem;
    oem.segments.push_back( s );
    return oem;
}

// The set's moderate-drag LEO (06251) given an epoch inside the table.
Tle leo_truth()
{
    const Pair p = verification_set()[2];
    Tle truth = parse_tle( p.line1, p.line2 ).value();
    truth.epoch_year = 2026;
    truth.epoch_day = 10.5;
    return truth;
}

} // namespace

TEST_CASE( "TLE: the paper's verification set read and written back (spec 0023 test 4)", "[products][tle]" )
{
    const auto set = verification_set();
    REQUIRE( set.size() == 33 );
    // Which lines of the set have the wrong checksum: the error cases (33333 to 33335).
    std::size_t exact = 0;
    std::size_t refused = 0;
    for ( const Pair& p : set )
    {
        INFO( p.line1 << "\n" << p.line2 );
        const auto t = parse_tle( p.line1, p.line2 );
        // The set's own error cases include a line whose checksum is wrong: refused, the line named.
        const auto sum = []( const std::string& line )
        {
            int s = 0;
            for ( const char c : line.substr( 0, 68 ) )
            {
                if ( c >= '0' && c <= '9' )
                {
                    s += c - '0';
                }
                else if ( c == '-' )
                {
                    s += 1;
                }
            }
            return s % 10;
        };
        if ( p.line1[68] - '0' != sum( p.line1 ) || p.line2[68] - '0' != sum( p.line2 ) )
        {
            REQUIRE_FALSE( t );
            CHECK_THAT( t.error().message, ContainsSubstring( "checksum" ) );
            ++refused;
            continue;
        }
        REQUIRE( t );
        const auto [line1, line2] = format_tle_lines( *t );
        // The checksum follows the zero's sign: compare the 68 columns before it, then the value read back.
        CHECK( canonical( line1 ).substr( 0, 68 ) == canonical( p.line1 ).substr( 0, 68 ) );
        CHECK( line2 == p.line2 );
        exact += line1 == p.line1 ? 1U : 0U;
        const auto again = parse_tle( line1, line2 );
        REQUIRE( again );
        CHECK( again->bstar == t->bstar );
        CHECK( again->mean_motion == t->mean_motion );
    }
    CHECK( refused == 3 ); // the set's error cases 33333 to 33335
    CHECK( exact == 26 );  // the other 4 differ only in a zero's exponent sign or a blank ephemeris type
    // The elements in SGP4's units are those the oracle's twoline2rv gives (the first of the set).
    const auto first = parse_tle( set[0].line1, set[0].line2 ).value();
    const auto e = sgp4_elements( first );
    CHECK( std::fabs( e.mean_motion - 0.04722944544077857 ) < 1e-17 );
    CHECK( std::fabs( e.inclination - 0.5980929187319208 ) < 1e-16 );
    CHECK( first.epoch_year == 2000 );
    CHECK( first.catalog == 5 );
}

TEST_CASE( "TLE: errors name the field; Alpha-5 catalogue numbers (spec 0023 test 4)", "[products][tle]" )
{
    const Pair p = verification_set()[2];
    std::string bad = p.line1;
    bad[68] = static_cast< char >( '0' + ( ( bad[68] - '0' + 1 ) % 10 ) );
    const auto checksum = parse_tle( bad, p.line2 );
    REQUIRE_FALSE( checksum );
    CHECK( checksum.error().path == "line1" );
    CHECK_THAT( checksum.error().message, ContainsSubstring( "checksum" ) );
    const auto short_line = parse_tle( p.line1.substr( 0, 60 ), p.line2 );
    REQUIRE_FALSE( short_line );
    CHECK( short_line.error().path == "line1" );
    Tle alpha = parse_tle( p.line1, p.line2 ).value();
    alpha.catalog = 123456; // C3456 in Alpha-5 (A is 10, B 11, C 12)
    const auto [line1, line2] = format_tle_lines( alpha );
    CHECK( line1.substr( 2, 5 ) == "C3456" );
    CHECK( parse_tle( line1, line2 ).value().catalog == 123456 );
}

TEST_CASE( "OMM: KVN 3.0 and 2.0 read back to the same elements (spec 0023 test 5)", "[products][tle]" )
{
    const Pair p = verification_set()[2];
    const Tle tle = parse_tle( p.line1, p.line2, "DELTA 1 DEB" ).value();
    Omm m{ .creation_date = "2026-11-16T12:00:00",
           .originator = "LUNORBIT",
           .object_id = "1962-025E",
           .comments = { "fitted to an ephemeris" },
           .epoch = tle_epoch_text( tle.epoch_year, tle.epoch_day ).value(),
           .tle = tle };
    for ( const char* version : { "3.0", "2.0" } )
    {
        m.version = version;
        const std::string text = format_omm( m );
        INFO( text );
        CHECK_THAT( text, ContainsSubstring( "MEAN_ELEMENT_THEORY = SGP4" ) );
        const auto back = parse_omm( text );
        REQUIRE( back );
        CHECK( back->version == version );
        CHECK( back->tle.name == "DELTA 1 DEB" );
        CHECK( back->object_id == "1962-025E" );
        CHECK( back->tle.mean_motion == m.tle.mean_motion );
        CHECK( back->tle.bstar == m.tle.bstar );
        CHECK( back->tle.catalog == m.tle.catalog );
        CHECK( back->tle.epoch_year == 2006 );
        CHECK( std::fabs( back->tle.epoch_day - m.tle.epoch_day ) < 1e-11 ); // the EPOCH's microseconds
        CHECK( back->comments == m.comments );
    }
    CHECK_FALSE( parse_omm( "CCSDS_OMM_VERS = 3.0\nOBJECT_NAME = X\n" ) );
}

TEST_CASE( "Fit: an ephemeris made by SGP4 refitted (spec 0023 test 6)", "[products][tle]" )
{
    // A day of states in ITRF every 60 s from the epoch.
    const Tle truth = leo_truth();
    const Tdb epoch = tle_epoch( truth.epoch_year, truth.epoch_day ).value();
    std::vector< tf::DateTime > tags;
    for ( int k = 0; k <= 1440; ++k )
    {
        tags.push_back( tf::to_calendar( epoch + Duration::from_seconds( 60 * k ) ) );
    }
    const tf::Oem oem = sgp4_ephemeris( truth, tags, "TDB" );
    const auto orbit = Orbit::of( oem, table().view() ).value();
    for ( const bool estimate_bstar : { true, false } )
    {
        const TleFitSettings settings{ .estimate_bstar = estimate_bstar, .bstar = estimate_bstar ? 0.0 : truth.bstar };
        const auto fit = fit_sgp4( orbit, table().view(), settings );
        INFO( ( fit ? std::string{} : fit.error().message ) );
        REQUIRE( fit );
        INFO(
            "iterations " << fit->iterations << ", rms " << fit->fitted.rms * 1e6 << " mm, rounded "
                          << fit->rounded.rms * 1e3 << " m" );
        CHECK( fit->converged );
        CHECK( fit->epoch == epoch );
        CHECK( fit->samples == 1441 );
        const auto e = fit->elements;
        const auto w = sgp4_elements( truth );
        CHECK( std::fabs( e.mean_motion / w.mean_motion - 1.0 ) < 1e-10 );
        CHECK( std::fabs( e.eccentricity / w.eccentricity - 1.0 ) < 1e-8 );
        CHECK( std::fabs( e.inclination - w.inclination ) < 1e-10 );
        CHECK( std::fabs( e.bstar / w.bstar - 1.0 ) < 1e-8 );
        CHECK( fit->fitted.largest < 1e-6 );  // a millimetre
        CHECK( fit->rounded.largest < 0.05 ); // the TLE's columns: tens of metres at most
    }
}

TEST_CASE( "Fit: the epoch inside the orbit (spec 0023 test 9)", "[products][tle]" )
{
    // An orbit tagged in UTC from 14:00 to 19:00, both outside the epochs a TLE writes (day .58333333|3, .79166666|7):
    // the nearest ones lie 0.29 ms before its first state and after its last.
    const Tle truth = leo_truth();
    std::vector< tf::DateTime > tags;
    for ( int minute = 14 * 60; minute <= 19 * 60; ++minute )
    {
        tags.push_back(
            { .date = { .year = 2026, .month = 1, .day = 10 },
              .time = { .hour = minute / 60, .minute = minute % 60 } } );
    }
    const Tdb first = tf::oem_epoch( tags.front(), "UTC" ).value();
    const Tdb last = tf::oem_epoch( tags.back(), "UTC" ).value();
    const tf::Oem oem = sgp4_ephemeris( truth, tags, "UTC" );
    const auto orbit = Orbit::of( oem, table().view() ).value();
    REQUIRE( orbit.segments().front().start == first );

    struct Case
    {
        const char* what{ "" };
        TleFitSettings settings;
        double day{ 0.0 };
    };
    const std::array cases{
        Case{ .what = "the span's start", .settings = {}, .day = 10.58333334 },
        Case{ .what = "a span asked from 18 s before the orbit",
              .settings = { .start = first - Duration::from_seconds( 18 ) },
              .day = 10.58333334 },
        Case{ .what = "an epoch named at the last state", .settings = { .epoch = last }, .day = 10.79166666 },
    };
    for ( const Case& c : cases )
    {
        INFO( c.what );
        const auto fit = fit_sgp4( orbit, table().view(), c.settings );
        INFO( ( fit ? std::string{} : fit.error().message ) );
        REQUIRE( fit );
        CHECK( fit->epoch == tle_epoch( 2026, c.day ).value() );
        CHECK( fit->start == first );
        CHECK( fit->end == last );
        CHECK( fit->converged );
        // SGP4 from elements at another epoch than the truth's is not quite the same orbit: 2 to 8 mm.
        CHECK( fit->fitted.largest < 1e-5 );
    }
}

namespace
{

// The guide's drag model over the days of table(), with its Earth orientation or without one (and without the drag,
// which needs it): what a universe's axes model gives the products.
dynamics::Model model_of( bool orientation )
{
    const std::filesystem::path file = std::filesystem::path{ LUNORBIT_EXAMPLES_DIR } / "leo_drag.yaml";
    auto d = dynamics::read_model( config::read_file( file ).value(), file.string() ).value();
    const auto day = []( long long mjd )
    { return Tdb::from_offset( Duration::from_seconds( ( mjd - 51544 ) * 86400 ) ); };
    d.dynamics.span = dynamics::SpanDescription{ .start = day( 61049 ), .end = day( 61053 ) };
    if ( !orientation )
    {
        d.earth_orientation.reset();
        d.dynamics.forces.resize( 2 );
        d.parameters.clear();
    }
    auto built = dynamics::build( std::move( d ), { .base_directory = file.parent_path() } );
    INFO( ( built ? std::string{} : built.error().message ) );
    REQUIRE( built );
    return std::move( *built );
}

} // namespace

TEST_CASE(
    "TLE: its states along TEME, in ITRF and in GCRF through a model's Earth orientation (spec 0042 section 4.5 part "
    "4, test 3)",
    "[products][tle]" )
{
    const dynamics::Model model = model_of( true );
    const tf::EarthOrientationTable table = model.earth_orientation();
    REQUIRE( table.count > 0 );
    const Tle truth = leo_truth();
    const Tdb epoch = tle_epoch( truth.epoch_year, truth.epoch_day ).value();
    std::vector< Tdb > epochs;
    for ( int k = 0; k <= 12; ++k )
    {
        epochs.push_back( epoch + Duration::from_seconds( 3600 * k ) );
    }
    const auto teme = tle_states( truth, epochs );
    const auto itrf = tle_states( truth, epochs, TleFrame::Itrf, &model );
    const auto gcrf = tle_states( truth, epochs, TleFrame::Gcrf, &model );
    REQUIRE( teme );
    REQUIRE( itrf );
    REQUIRE( gcrf );
    REQUIRE( teme->size() == epochs.size() );
    const auto sgp4 = dynamics::sgp4_init( sgp4_elements( truth ) ).value();
    for ( std::size_t k = 0; k < epochs.size(); ++k )
    {
        // SGP4's own state at the minutes the fit counts (TT between the epochs).
        const double minutes = ( tf::tt_from_tdb( epochs[k] ) - tf::tt_from_tdb( epoch ) ).to_seconds() / 60.0;
        const Vec6d own{ dynamics::sgp4_propagate( sgp4, minutes ).value() };
        CHECK( ( *teme )[k] == own );
        // Spec 0023 (1), (2), then spec 0011's rotation: the same bits as the steps taken by hand.
        const auto m = tf::itrf_from_teme( table, epochs[k] ).value();
        const Vec6d fixed = tf::itrf_state_from_teme( m, own );
        CHECK( ( *itrf )[k] == fixed );
        const auto rot = tf::itrf_to_icrf( table, epochs[k] ).value();
        const Vec3d r = rot.r * fixed.head< 3 >();
        CHECK( ( ( *gcrf )[k].head< 3 >() - r ).norm() == 0.0 );
        // A rotation keeps the radius; the inertial speeds of TEME and GCRF agree (the frames turn against each other
        // by the precession's rate alone); the speed over the ground is the one relative to axes turning about
        // TEME's z at the Earth's rate w: v'^2 = v^2 - 2 w h_z + w^2 ( x^2 + y^2 ).
        CHECK( std::fabs( ( *gcrf )[k].head< 3 >().norm() - own.head< 3 >().norm() ) < 1e-9 );
        CHECK( std::fabs( ( *gcrf )[k].tail< 3 >().norm() - own.tail< 3 >().norm() ) < 1e-7 );
        const double w = 7.292115e-5;
        const double hz = own[0] * own[4] - own[1] * own[3];
        const double over_ground =
            std::sqrt( own.tail< 3 >().squaredNorm() - 2.0 * w * hz + w * w * ( own[0] * own[0] + own[1] * own[1] ) );
        CHECK( std::fabs( fixed.tail< 3 >().norm() - over_ground ) < 1e-6 );
    }
    // A frame of the Earth's needs its orientation; SGP4's own errors name the epoch.
    const dynamics::Model bare = model_of( false );
    CHECK_FALSE( tle_states( truth, epochs, TleFrame::Gcrf ) );
    const auto without = tle_states( truth, epochs, TleFrame::Itrf, &bare );
    REQUIRE( !without );
    CHECK( without.error().path == "earth_orientation" );
    CHECK( tle_states( truth, epochs, TleFrame::Teme, &bare ) );
    Tle deep = truth;
    deep.mean_motion = 2.0; // a period of 12 hours: deep space, refused
    CHECK_FALSE( tle_states( deep, epochs ) );
    const std::vector< Tdb > outside{ epoch + Duration::from_days( 400 ) };
    const auto beyond = tle_states( truth, outside, TleFrame::Itrf, &model );
    REQUIRE( !beyond );
    CHECK( beyond.error().path == "epochs[0]" );
}

TEST_CASE(
    "Fit: an orbit in a universe's model, and the fit as a TLE (spec 0042 section 4.5 part 4, test 3)",
    "[products][tle]" )
{
    const dynamics::Model model = model_of( true );
    const Tle truth = leo_truth();
    const Tdb epoch = tle_epoch( truth.epoch_year, truth.epoch_day ).value();
    std::vector< tf::DateTime > tags;
    for ( int k = 0; k <= 720; ++k )
    {
        tags.push_back( tf::to_calendar( epoch + Duration::from_seconds( 60 * k ) ) );
    }
    const tf::Oem oem = sgp4_ephemeris( truth, tags, "TDB" );
    const auto orbit = universe_orbit( oem, model );
    INFO( ( orbit ? std::string{} : orbit.error().message ) );
    REQUIRE( orbit );
    CHECK( orbit->has_orientation() );
    const TleFitSettings settings{};
    const auto fit = universe_tle_fit( *orbit, model, settings );
    REQUIRE( fit );
    // The model's table is the fit's: the elements of a fit given the table itself, to the bit.
    const auto direct = fit_sgp4( *orbit, model.earth_orientation(), settings ).value();
    CHECK( fit->elements.mean_motion == direct.elements.mean_motion );
    CHECK( fit->elements.bstar == direct.elements.bstar );
    CHECK( fit->converged );
    CHECK( fit->samples == 721 );

    // The fit as a TLE: its own epoch, the identifiers given, the elements in a TLE's units; its lines read back.
    const auto tle = fitted_tle(
        *fit, Tle{ .name = "SAT",
                   .catalog = 12345,
                   .classification = 'C',
                   .international_designator = "26001A",
                   .element_set = 7,
                   .revolution = 42 } );
    REQUIRE( tle );
    CHECK( tle->epoch_year == 2026 );
    CHECK( tle->epoch_day == 10.5 );
    CHECK( tle->name == "SAT" );
    CHECK( tle->catalog == 12345 );
    CHECK( tle->classification == 'C' );
    CHECK( tle->international_designator == "26001A" );
    CHECK( tle->element_set == 7 );
    CHECK( tle->revolution == 42 );
    CHECK( std::fabs( tle->inclination - truth.inclination ) < 1e-6 );
    CHECK( std::fabs( tle->mean_motion - truth.mean_motion ) < 1e-8 );
    const auto [line1, line2] = format_tle_lines( *tle );
    const auto back = parse_tle( line1, line2, "SAT" );
    REQUIRE( back );
    CHECK( back->catalog == 12345 );
    CHECK( std::fabs( back->inclination - tle->inclination ) < 0.5e-4 );

    // An orbit about another body is not the Earth's; a model without the Earth's orientation gives an orbit for
    // ITRF's segments alone, and no fit.
    tf::Oem lunar = oem;
    lunar.segments[0].metadata.center_name = "Moon";
    const auto refused = universe_orbit( lunar, model );
    REQUIRE( !refused );
    CHECK( refused.error().message.contains( "Moon" ) );
    CHECK( refused.error().path == "segments[0]" );
    const dynamics::Model bare = model_of( false );
    const auto fixed = universe_orbit( oem, bare ); // the ephemeris is in ITRF
    REQUIRE( fixed );
    CHECK_FALSE( fixed->has_orientation() );
    const auto no_fit = universe_tle_fit( *fixed, bare, settings );
    REQUIRE( !no_fit );
    CHECK( no_fit.error().path == "earth_orientation" );
    tf::Oem inertial = oem;
    inertial.segments[0].metadata.ref_frame = "GCRF";
    CHECK_FALSE( universe_orbit( inertial, bare ) );
}

} // namespace lunorbit_unity_id
