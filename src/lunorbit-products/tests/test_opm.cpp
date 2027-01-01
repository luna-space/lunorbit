// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// The OPM (spec 0025 tests 4 and 5): the osculating Keplerian elements against CSPICE's
// (oracle/independent/gen_opm_reference.py), the message's keywords in the order of the standard's tables with
// their units, read back; the state, the frame, the covariance and the segment at a burn.
#include <cmath>
#include <cstddef>
#include <fstream>
#include <sstream>
#include <string>
#include <string_view>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/products/host/opm.hpp"

#include "conversion_test_orbit.hpp"

namespace lunorbit_unity_id
{

using namespace lunorbit;
using namespace lunorbit::products;
using namespace conversion_test;
using estimation::CovarianceFrame;
using estimation::OemFrame;

namespace
{

constexpr std::string_view data_dir = LUNORBIT_ORACLE_DATA_DIR;
constexpr double gm = 398600.4415;

// CCSDS 502.0-B-3, tables 3-1 to 3-3: the keywords of an OPM with every block this writer has, in their order.
std::vector< std::string > standard_order()
{
    return {
        "CCSDS_OPM_VERS",
        "COMMENT",
        "CREATION_DATE",
        "ORIGINATOR",
        "OBJECT_NAME",
        "OBJECT_ID",
        "CENTER_NAME",
        "REF_FRAME",
        "TIME_SYSTEM",
        "EPOCH",
        "X",
        "Y",
        "Z",
        "X_DOT",
        "Y_DOT",
        "Z_DOT",
        "SEMI_MAJOR_AXIS",
        "ECCENTRICITY",
        "INCLINATION",
        "RA_OF_ASC_NODE",
        "ARG_OF_PERICENTER",
        "TRUE_ANOMALY",
        "GM",
        "MASS",
        "SOLAR_RAD_AREA",
        "SOLAR_RAD_COEFF",
        "DRAG_AREA",
        "DRAG_COEFF",
        "COV_REF_FRAME",
        "CX_X",
        "CY_X",
        "CY_Y",
        "CZ_X",
        "CZ_Y",
        "CZ_Z",
        "CX_DOT_X",
        "CX_DOT_Y",
        "CX_DOT_Z",
        "CX_DOT_X_DOT",
        "CY_DOT_X",
        "CY_DOT_Y",
        "CY_DOT_Z",
        "CY_DOT_X_DOT",
        "CY_DOT_Y_DOT",
        "CZ_DOT_X",
        "CZ_DOT_Y",
        "CZ_DOT_Z",
        "CZ_DOT_X_DOT",
        "CZ_DOT_Y_DOT",
        "CZ_DOT_Z_DOT",
    };
}

// The keywords of a message's lines in their order, and each line's unit (empty: none).
struct Lines
{
    std::vector< std::string > keys;
    std::vector< std::string > units;
};

Lines lines_of( const std::string& text )
{
    Lines out;
    std::istringstream in{ text };
    std::string line;
    while ( std::getline( in, line ) )
    {
        if ( line.empty() )
        {
            continue;
        }
        const auto key = line.substr( 0, line.find( ' ' ) );
        const auto open = line.find( '[' );
        out.keys.push_back( key );
        out.units.push_back(
            open == std::string::npos || key == "COMMENT" ? std::string{}
                                                          : line.substr( open + 1, line.find( ']' ) - open - 1 ) );
    }
    return out;
}

std::string unit_of( const Lines& lines, std::string_view key )
{
    for ( std::size_t i = 0; i < lines.keys.size(); ++i )
    {
        if ( lines.keys[i] == key )
        {
            return lines.units[i];
        }
    }
    return "(missing)";
}

OpmSettings settings( const Tdb& epoch )
{
    return { .epoch = epoch,
             .gm = gm,
             .spacecraft = { .mass = 468.0,
                             .solar_rad_area = 3.4,
                             .solar_rad_coeff = 1.2,
                             .drag_area = 0.8,
                             .drag_coeff = 2.3 },
             .creation_date = tf::parse_time_tag( "2026-11-17T12:00:00" ).value(),
             .comments = { "A state of an ephemeris" } };
}

} // namespace

TEST_CASE( "OPM: the Keplerian elements against CSPICE (spec 0025 test 4)", "[products][opm]" )
{
    std::ifstream in{ std::string{ data_dir } + "/opm_reference.txt" };
    REQUIRE( in );
    std::string line;
    int ellipses = 0;
    int hyperbolas = 0;
    while ( std::getline( in, line ) )
    {
        if ( line.starts_with( '#' ) )
        {
            continue;
        }
        std::istringstream row{ line };
        std::string kind;
        Vec6d x;
        double mu = 0.0;
        double a = 0.0;
        double e = 0.0;
        double i = 0.0;
        double node = 0.0;
        double argument = 0.0;
        double nu = 0.0;
        row >> kind >> x[0] >> x[1] >> x[2] >> x[3] >> x[4] >> x[5] >> mu >> a >> e >> i >> node >> argument >> nu;
        REQUIRE( row );
        const auto el = keplerian( x, mu );
        if ( kind == "hyperbola" )
        {
            CHECK( !el.has_value() ); // no ellipse: refused
            ++hyperbolas;
            continue;
        }
        REQUIRE( el );
        // An angle's difference across 0 = 360 degrees.
        const auto turn = []( double p, double q ) { return std::fabs( std::remainder( p - q, 360.0 ) ); };
        UNSCOPED_INFO(
            "a " << el->semi_major_axis - a << " km, e " << el->eccentricity - e << ", i " << el->inclination - i
                 << ", node " << turn( el->ra_of_asc_node, node ) << ", argument "
                 << turn( el->arg_of_pericenter, argument ) << ", nu " << turn( el->true_anomaly, nu ) << " deg" );
        CHECK( std::fabs( el->semi_major_axis - a ) < 1e-9 );
        CHECK( std::fabs( el->eccentricity - e ) < 1e-13 );
        CHECK( std::fabs( el->inclination - i ) < 1e-10 );
        CHECK( turn( el->ra_of_asc_node, node ) < 1e-10 );
        CHECK( turn( el->arg_of_pericenter, argument ) < 1e-10 );
        CHECK( turn( el->true_anomaly, nu ) < 1e-10 );
        CHECK( el->gm == mu );
        for ( const double angle : { el->inclination, el->ra_of_asc_node, el->arg_of_pericenter, el->true_anomaly } )
        {
            CHECK( angle >= 0.0 );
            CHECK( angle < 360.0 );
        }
        ++ellipses;
    }
    CHECK( ellipses == 4 );
    CHECK( hyperbolas == 1 );
    CHECK( !keplerian( Vec6d{ Vec6d::Ones() }, 0.0 ).has_value() );
}

TEST_CASE( "OPM: the message, written and read back (spec 0025 test 5)", "[products][opm]" )
{
    const tf::Oem gcrf = product( coast(), OemFrame::Gcrf, CovarianceFrame::Rtn );
    const tf::OemSegment& g = gcrf.segments[0];
    const tf::EarthOrientationTable table = model().earth_orientation();
    // At a tag that has a covariance (the sixth of them: 25 minutes after the first tag).
    const tf::OemCovariance& p = g.covariances[5];
    const Tdb at = tf::oem_epoch( p.epoch, "UTC" ).value();
    const auto opm = opm_of( gcrf, settings( at ) );
    INFO( ( opm ? std::string{} : opm.error().message ) );
    REQUIRE( opm );
    const std::string text = format_opm( *opm );
    INFO( text );

    // The keywords in the standard's order, the units the standard's.
    const Lines lines = lines_of( text );
    CHECK( lines.keys == standard_order() );
    CHECK( unit_of( lines, "X" ) == "km" );
    CHECK( unit_of( lines, "Z_DOT" ) == "km/s" );
    CHECK( unit_of( lines, "SEMI_MAJOR_AXIS" ) == "km" );
    CHECK( unit_of( lines, "ECCENTRICITY" ).empty() );
    CHECK( unit_of( lines, "TRUE_ANOMALY" ) == "deg" );
    CHECK( unit_of( lines, "GM" ) == "km**3/s**2" );
    CHECK( unit_of( lines, "MASS" ) == "kg" );
    CHECK( unit_of( lines, "DRAG_AREA" ) == "m**2" );
    CHECK( unit_of( lines, "DRAG_COEFF" ).empty() );
    CHECK( unit_of( lines, "CZ_Z" ) == "km**2" );
    CHECK( unit_of( lines, "CX_DOT_Z" ) == "km**2/s" );
    CHECK( unit_of( lines, "CZ_DOT_Y_DOT" ) == "km**2/s**2" );
    CHECK( text.starts_with(
        "CCSDS_OPM_VERS = 3.0\nCOMMENT A state of an ephemeris\nCREATION_DATE = 2026-11-17T12:00:00\n" ) );
    CHECK( text.find( "REF_FRAME = GCRF\nTIME_SYSTEM = UTC\n" ) != std::string::npos );
    CHECK( text.find( "COV_REF_FRAME = RTN\n" ) != std::string::npos );

    // The state at a tag is the ephemeris's; the covariance is the one the ephemeris has there.
    std::size_t tag = 0;
    while ( tf::detail::calendar_offset( g.states[tag].epoch ) != tf::detail::calendar_offset( p.epoch ) )
    {
        ++tag;
    }
    CHECK( ( opm->x - g.states[tag].x ).cwiseAbs().maxCoeff() == 0.0 );
    REQUIRE( opm->covariance );
    const Mat6d covariance = opm->covariance.value_or( Mat6d{ Mat6d::Zero() } );
    CHECK( ( covariance - p.matrix ).cwiseAbs().maxCoeff() == 0.0 );
    REQUIRE( opm->keplerian );
    const OpmKeplerian elements = opm->keplerian.value_or( OpmKeplerian{} );
    CHECK( std::fabs( elements.semi_major_axis - 6778.0 ) < 20.0 );
    CHECK( std::fabs( elements.inclination - 51.6 ) < 0.1 );

    // Read back: the values written (16 significant digits).
    const auto back = parse_opm( text );
    INFO( ( back ? std::string{} : back.error().message ) );
    REQUIRE( back );
    CHECK( back->originator == "LUNORBIT" );
    CHECK( back->object_name == "TEST SAT" );
    CHECK( back->object_id == "2026-001A" );
    CHECK( back->center_name == "EARTH" );
    CHECK( back->ref_frame == "GCRF" );
    CHECK( back->time_system == "UTC" );
    CHECK( tf::detail::calendar_offset( back->epoch ) == tf::detail::calendar_offset( opm->epoch ) );
    CHECK( back->comments == opm->comments );
    for ( Eigen::Index i = 0; i < 6; ++i )
    {
        CHECK( std::fabs( back->x[i] - opm->x[i] ) <= 2e-15 * std::fabs( opm->x[i] ) );
    }
    REQUIRE( back->keplerian );
    const OpmKeplerian read = back->keplerian.value_or( OpmKeplerian{} );
    CHECK( std::fabs( read.eccentricity - elements.eccentricity ) < 1e-17 );
    CHECK( std::fabs( read.true_anomaly - elements.true_anomaly ) < 1e-12 );
    CHECK( read.gm == gm );
    CHECK( back->spacecraft.mass == 468.0 );
    CHECK( back->spacecraft.drag_area == 0.8 );
    CHECK( back->spacecraft.solar_rad_coeff.value_or( 0.0 ) == 1.2 );
    CHECK( back->covariance_frame == "RTN" );
    REQUIRE( back->covariance );
    CHECK(
        ( back->covariance.value_or( Mat6d{ Mat6d::Zero() } ) - covariance ).cwiseAbs().maxCoeff() <=
        2e-15 * covariance.cwiseAbs().maxCoeff() );
    CHECK_FALSE( parse_opm( text + "MAN_EPOCH_IGNITION = 2026-01-01T07:00:00\n" ) );
    CHECK_FALSE( parse_opm( text + "USER_DEFINED_X = 1\n" ) );
    CHECK_FALSE( parse_opm( text + "PERIOD = 1\n" ) );
    CHECK_FALSE( parse_opm( text.substr( 0, text.find( "CZ_DOT_Z_DOT" ) ) ) ); // 20 of the covariance's 21 values
    CHECK_FALSE( parse_opm( text.substr( 0, text.find( "Z_DOT" ) ) ) );

    // Between two tags: the ephemeris's interpolation, and no covariance; without GM no elements; nothing given of
    // the spacecraft: no such block.
    const Tdb between = at + tf::Duration::from_seconds( 30 );
    const OpmSettings bare{ .epoch = between, .creation_date = settings( at ).creation_date };
    const auto mid = opm_of( gcrf, bare );
    REQUIRE( mid );
    const Vec6d expected = tf::interpolate( g, tf::oem_time_tag( between, "UTC" ).value() ).value();
    CHECK( ( mid->x - expected ).cwiseAbs().maxCoeff() == 0.0 );
    CHECK_FALSE( mid->covariance );
    CHECK_FALSE( mid->keplerian );
    const Lines few = lines_of( format_opm( *mid ) );
    CHECK( few.keys.back() == "Z_DOT" );
    CHECK( few.keys.size() == 15 );

    // In the Earth-fixed frame: eq. (1) of the state, as the product written in ITRF has it, with its covariance
    // by eq. (4); no elements.
    const tf::Oem itrf = product( coast(), OemFrame::Itrf, CovarianceFrame::Rtn );
    OpmSettings fixed = settings( at );
    fixed.frame = FrameChoice::Itrf;
    CHECK_FALSE( opm_of( gcrf, fixed ) ); // not without the Earth orientation
    const auto earth_fixed = opm_of( gcrf, fixed, &table );
    REQUIRE( earth_fixed );
    CHECK( earth_fixed->ref_frame == "ITRF2000" );
    CHECK( ( earth_fixed->x - itrf.segments[0].states[tag].x ).head< 3 >().norm() < 1e-9 );
    CHECK( ( earth_fixed->x - itrf.segments[0].states[tag].x ).tail< 3 >().norm() < 1e-12 );
    REQUIRE( earth_fixed->covariance );
    const Mat6d& q = itrf.segments[0].covariances[5].matrix;
    CHECK(
        ( earth_fixed->covariance.value_or( Mat6d{ Mat6d::Zero() } ) - q ).cwiseAbs().maxCoeff() <
        1e-9 * q.cwiseAbs().maxCoeff() );
    CHECK_FALSE( earth_fixed->keplerian );
    CHECK( format_opm( *earth_fixed ).find( "SEMI_MAJOR_AXIS" ) == std::string::npos );
    fixed.covariance = false;
    CHECK_FALSE( opm_of( gcrf, fixed, &table ).value().covariance );

    // Outside the ephemeris: an error.
    CHECK_FALSE( opm_of( gcrf, settings( start() + tf::Duration::from_hours( 4 ) ) ) );

    // At a burn, where one segment ends at the tag the next begins with: the later segment's state.
    tf::Oem two = product( burnt(), OemFrame::Gcrf, CovarianceFrame::Rtn );
    REQUIRE( two.segments.size() == 2 );
    tf::OemState shared = two.segments[0].states.back();
    shared.x[4] += 1e-4;
    two.segments[1].states.insert( two.segments[1].states.begin(), shared );
    two.segments[1].metadata.start_time = shared.epoch;
    const auto after = opm_of( two, settings( tf::oem_epoch( shared.epoch, "UTC" ).value() ) );
    REQUIRE( after );
    CHECK( ( after->x - shared.x ).cwiseAbs().maxCoeff() == 0.0 );
}

TEST_CASE( "OPM: the manoeuvre parameters, written and read back (spec 0025 test 8)", "[products][opm]" )
{
    const tf::Oem gcrf = product( coast(), OemFrame::Gcrf, CovarianceFrame::Rtn );
    const Tdb at = tf::oem_epoch( gcrf.segments[0].covariances[5].epoch, "UTC" ).value();
    OpmSettings with = settings( at );
    const Tdb first = at + tf::Duration::from_hours( 1 );
    const Tdb second = at + tf::Duration::from_hours( 3 );
    with.manoeuvres = { { .epoch = first, .delta_v = Vec3d{ 0.0, 1e-4, 0.0 }, .delta_mass = -0.5 },
                        { .epoch = second, .delta_v = Vec3d{ 1e-5, -2e-5, 3e-5 }, .delta_mass = -0.25 } };
    const auto opm = opm_of( gcrf, with );
    INFO( ( opm ? std::string{} : opm.error().message ) );
    REQUIRE( opm );
    REQUIRE( opm->manoeuvres.size() == 2 );
    const std::string text = format_opm( *opm );
    INFO( text );

    // Table 3-3: after the covariance, the seven parameters of each manoeuvre in their order, with their units.
    const Lines lines = lines_of( text );
    std::vector< std::string > expected = standard_order();
    for ( int k = 0; k < 2; ++k )
    {
        for ( const char* key : { "MAN_EPOCH_IGNITION", "MAN_DURATION", "MAN_DELTA_MASS", "MAN_REF_FRAME", "MAN_DV_1",
                                  "MAN_DV_2", "MAN_DV_3" } )
        {
            expected.emplace_back( key );
        }
    }
    CHECK( lines.keys == expected );
    CHECK( unit_of( lines, "MAN_DURATION" ) == "s" );
    CHECK( unit_of( lines, "MAN_DELTA_MASS" ) == "kg" );
    CHECK( unit_of( lines, "MAN_DV_2" ) == "km/s" );
    CHECK( text.contains( "MAN_REF_FRAME = RTN\n" ) );
    CHECK( text.contains(
        std::format(
            "MAN_EPOCH_IGNITION = {}\n", tf::format_time_tag( tf::oem_time_tag( first, "UTC" ).value(), 6 ) ) ) );

    // Read back: impulsive, in RTN, the values written.
    const auto back = parse_opm( text );
    INFO( ( back ? std::string{} : back.error().message ) );
    REQUIRE( back );
    REQUIRE( back->manoeuvres.size() == 2 );
    const OpmManoeuvre& m = back->manoeuvres[1];
    // The epoch to the microsecond written (an hour of TDB after a tag of UTC is no round tag).
    const double apart = ( tf::detail::calendar_offset( m.epoch_ignition ) -
                           tf::detail::calendar_offset( opm->manoeuvres[1].epoch_ignition ) )
                             .to_seconds();
    CHECK( std::fabs( apart ) <= 0.5e-6 );
    CHECK( m.duration == 0.0 );
    CHECK( m.delta_mass == -0.25 );
    CHECK( m.ref_frame == "RTN" );
    CHECK( ( m.delta_v - Vec3d{ 1e-5, -2e-5, 3e-5 } ).cwiseAbs().maxCoeff() <= 1e-20 );
    CHECK( back->manoeuvres[0].delta_mass == -0.5 );
    CHECK( back->spacecraft.mass == 468.0 );
    CHECK( back->comments == opm->comments );
    REQUIRE( back->covariance );

    // What the standard wants: the mass change of each manoeuvre, negative (3.2.4.7), the spacecraft's mass with a
    // manoeuvre (table 3-3); and the epochs in their order.
    OpmSettings unknown = with;
    unknown.manoeuvres[1].delta_mass = 0.0;
    const auto no_change = opm_of( gcrf, unknown );
    REQUIRE( !no_change );
    CHECK( no_change.error().message.contains( "manoeuvre 1: an OPM gives a manoeuvre with its mass change" ) );
    OpmSettings massless = with;
    massless.spacecraft.mass = 0.0;
    const auto no_mass = opm_of( gcrf, massless );
    REQUIRE( !no_mass );
    CHECK( no_mass.error().message.contains( "gives the spacecraft's mass" ) );
    OpmSettings disordered = with;
    disordered.manoeuvres[1].epoch = first;
    CHECK( !opm_of( gcrf, disordered ).has_value() );

    // Reading: all seven parameters of a manoeuvre, beginning with its epoch, each once; no positive mass change.
    const std::string block = "MAN_EPOCH_IGNITION = 2026-01-01T07:00:00\nMAN_DURATION = 0 [s]\n"
                              "MAN_DELTA_MASS = -1 [kg]\nMAN_REF_FRAME = TNW\nMAN_DV_1 = 0.001 [km/s]\n"
                              "MAN_DV_2 = 0 [km/s]\nMAN_DV_3 = 0 [km/s]\n";
    const auto third = parse_opm( text + "\n" + block );
    REQUIRE( third );
    REQUIRE( third->manoeuvres.size() == 3 );
    CHECK( third->manoeuvres[2].ref_frame == "TNW" );
    CHECK( third->manoeuvres[2].delta_v[0] == 0.001 );
    const auto without = []( std::string from, std::string_view line )
    {
        from.erase( from.find( line ), line.size() );
        return from;
    };
    CHECK( !parse_opm( text + without( block, "MAN_DV_3 = 0 [km/s]\n" ) ).has_value() );
    CHECK( !parse_opm( text + without( block, "MAN_EPOCH_IGNITION = 2026-01-01T07:00:00\n" ) + block ).has_value() );
    CHECK( !parse_opm( text + block + "MAN_DV_3 = 0 [km/s]\n" ).has_value() );
    std::string positive = block;
    positive.replace( positive.find( "-1 [kg]" ), 2, "+1" );
    CHECK( !parse_opm( text + positive ).has_value() );
    CHECK( !parse_opm( text + block + "MAN_THRUST = 1\n" ).has_value() );
}

} // namespace lunorbit_unity_id
