// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Earth orientation (spec 0011): the IAU 2006/2000A series, ERA, s', TDB - TT, the finals2000A EOP and their
// interpolation, the table against direct evaluation, and the transformation against PyERFA
// (oracle/independent/gen_earth_orientation_reference.py).
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <numbers>
#include <sstream>
#include <string>
#include <string_view>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/earth_orientation.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/earth_orientation.hpp"
#include "lunorbit/time_frames/utc.hpp"

namespace lunorbit_unity_id
{

namespace
{

namespace tf = lunorbit::time_frames;
using lunorbit::Mat3;
using tf::Duration;
using tf::TimeScale;
using Tdb = tf::Epoch< TimeScale::TDB >;
using D1 = lunorbit::math::Dual< double, lunorbit::math::Static< 1 > >;

constexpr double microarcsec = std::numbers::pi / 648000.0 * 1e-6;
constexpr std::string_view tables_dir = LUNORBIT_IERS_TABLES_DIR;

const tf::CipSeries& series()
{
    static const tf::CipSeries s = []
    {
        const std::string d{ tables_dir };
        return tf::read_cip_series( d + "/tab5.2a.txt", d + "/tab5.2b.txt", d + "/tab5.2d.txt" ).value();
    }();
    return s;
}

const tf::EopTable& eop( std::string_view tag )
{
    static const tf::EopTable e2016 = tf::read_finals2000a( LUNORBIT_EOP_2016_PATH ).value();
    static const tf::EopTable e2026 = tf::read_finals2000a( LUNORBIT_EOP_2026_PATH ).value();
    return tag == "2016" ? e2016 : e2026;
}

// Reference lines by kind: the numbers after the kind (and, for "eop", the excerpt tag).
struct Line
{
    std::string tag;
    std::vector< double > v;
};

std::vector< Line > reference( const std::string& kind )
{
    std::ifstream in{ LUNORBIT_EARTH_ORIENTATION_REFERENCE_PATH };
    std::vector< Line > out;
    std::string line;
    while ( std::getline( in, line ) )
    {
        std::istringstream s{ line };
        std::string k;
        s >> k;
        if ( k != kind )
        {
            continue;
        }
        Line l;
        if ( kind == "eop" )
        {
            s >> l.tag;
        }
        double x = 0.0;
        while ( s >> x )
        {
            l.v.push_back( x );
        }
        out.push_back( l );
    }
    return out;
}

template< TimeScale S >
tf::Epoch< S > epoch( double seconds )
{
    return tf::Epoch< S >::from_offset( Duration::nearest( seconds ).value() );
}

double angle_difference( double a, double b )
{
    return std::remainder( a - b, 2.0 * std::numbers::pi );
}

// A 60-day table inside the 2026 excerpt: 2025-11-21 to 2026-01-20 (TDB).
const tf::EarthOrientation& table()
{
    static const tf::EarthOrientation t = tf::build_earth_orientation(
                                              series(), eop( "2026" ), tf::LeapSecondTable::iers(),
                                              epoch< TimeScale::TDB >( ( 61000.0 - 51544.0 ) * 86400.0 ),
                                              epoch< TimeScale::TDB >( ( 61060.0 - 51544.0 ) * 86400.0 ) )
                                              .value();
    return t;
}

} // namespace

TEST_CASE( "IAU 2006/2000A series against ERFA (spec 0011 test 1)", "[earth_orientation]" )
{
    const auto lines = reference( "series" );
    REQUIRE( lines.size() == 201 );
    CHECK( series().x.terms[0].size() == 1306 );
    double e_xy = 0.0;
    double e_s = 0.0;
    double e_arg = 0.0;
    for ( const Line& l : lines )
    {
        const double t = tf::julian_centuries( epoch< TimeScale::TT >( l.v[0] ) );
        const tf::CipValues c = tf::cip_xys( series(), t );
        e_xy = std::max( { e_xy, std::abs( c.x - l.v[1] ), std::abs( c.y - l.v[2] ) } );
        e_s = std::max( e_s, std::abs( c.s - l.v[3] ) );
        const auto f = tf::nutation_arguments( t );
        for ( std::size_t k = 0; k < f.size(); ++k )
        {
            e_arg = std::max( e_arg, std::abs( angle_difference( f[k], l.v[4 + k] ) ) );
        }
    }
    UNSCOPED_INFO( "X, Y " << e_xy / microarcsec << " uas; s " << e_s / microarcsec << " uas; arguments " << e_arg );
    CHECK( e_xy <= 3.0 * microarcsec );
    CHECK( e_s <= 0.1 * microarcsec );
    CHECK( e_arg <= 3e-12 );
}

TEST_CASE( "Earth rotation angle and s' against ERFA (spec 0011 test 2)", "[earth_orientation]" )
{
    double e_era = 0.0;
    for ( const Line& l : reference( "era" ) )
    {
        e_era = std::max( e_era, std::abs( angle_difference( tf::earth_rotation_angle( l.v[0], l.v[1] ), l.v[2] ) ) );
    }
    double e_sp = 0.0;
    for ( const Line& l : reference( "sp" ) )
    {
        const double t = tf::julian_centuries( epoch< TimeScale::TT >( l.v[0] ) );
        e_sp = std::max( e_sp, std::abs( tf::tio_locator( t ) - l.v[1] ) );
    }
    UNSCOPED_INFO( "ERA " << e_era << " rad, s' " << e_sp << " rad" );
    CHECK( e_era <= 1e-13 );
    CHECK( e_sp <= 1e-15 );
}

TEST_CASE( "TDB - TT against ERFA's Fairhead-Bretagnon series (spec 0011 test 3)", "[earth_orientation]" )
{
    double e = 0.0;
    double e_round_trip = 0.0;
    for ( const Line& l : reference( "dtdb" ) )
    {
        const auto tt = epoch< TimeScale::TT >( l.v[0] );
        e = std::max( e, std::abs( tf::tdb_minus_tt_series( tf::julian_centuries( tt ) ) - l.v[1] ) );
        e_round_trip =
            std::max( e_round_trip, std::abs( ( tf::tt_from_tdb( tf::tdb_from_tt( tt ) ) - tt ).to_seconds() ) );
    }
    UNSCOPED_INFO( "TDB - TT " << e * 1e6 << " us; round trip " << e_round_trip << " s" );
    CHECK( e <= 10e-6 );
    CHECK( e_round_trip <= 1e-9 );
}

TEST_CASE( "finals2000A reading and interpolation (spec 0011 test 4)", "[earth_orientation]" )
{
    const tf::EopTable& e16 = eop( "2016" );
    const tf::EopTable& e26 = eop( "2026" );
    CHECK( e16.rows.size() == 101 );
    CHECK( e26.rows.size() == 212 );
    CHECK( e16.rows.front().mjd == 57700.0 );
    CHECK( e26.rows.back().mjd == 61160.0 );
    const auto it = std::ranges::find_if( e16.rows, []( const tf::EopRow& r ) { return r.mjd == 57753.0; } );
    REQUIRE( it != e16.rows.end() );
    CHECK( it->ut1_minus_utc == -0.4077601 );
    CHECK( ( it + 1 )->ut1_minus_utc == 0.5912821 ); // the leap second

    double e_time = 0.0;
    double e_angle = 0.0;
    std::size_t n = 0;
    for ( const Line& l : reference( "eop" ) )
    {
        const auto v = tf::eop_at( eop( l.tag ), epoch< TimeScale::TAI >( l.v[0] ), tf::LeapSecondTable::iers() );
        REQUIRE( v );
        e_time = std::max( e_time, std::abs( v->ut1_minus_tai - l.v[1] ) );
        e_angle = std::max(
            { e_angle, std::abs( v->xp - l.v[2] ), std::abs( v->yp - l.v[3] ), std::abs( v->dx - l.v[4] ),
              std::abs( v->dy - l.v[5] ) } );
        ++n;
    }
    UNSCOPED_INFO( n << " epochs: UT1 - TAI " << e_time << " s, angles " << e_angle << " rad" );
    CHECK( n == 126 );
    CHECK( e_time <= 1e-12 );
    CHECK( e_angle <= 1e-9 * std::numbers::pi / 648000.0 );

    const auto outside =
        tf::eop_at( e26, epoch< TimeScale::TAI >( ( 61200.0 - 51544.0 ) * 86400.0 ), tf::LeapSecondTable::iers() );
    REQUIRE( !outside );
    CHECK( outside.error().message.find( "outside" ) != std::string::npos );
}

TEST_CASE( "The table against direct evaluation (spec 0011 test 5)", "[earth_orientation]" )
{
    const tf::EarthOrientation& t = table();
    const tf::EarthOrientationTable view = t.view();
    // Aligned to 0h UTC: TDB 69.18 s after the UTC midnight, so the table starts at the previous UTC midnight.
    CHECK( t.count == 61 );
    CHECK(
        std::abs(
            ( epoch< TimeScale::TDB >( ( 61000.0 - 51544.0 ) * 86400.0 ) - t.start ).to_seconds() -
            ( 86400.0 - 69.184 ) ) < 2e-3 );
    std::array< double, tf::earth_orientation_quantities > e{};
    std::vector< double > offsets;
    offsets.reserve( 508 );
    for ( int k = 0; k < 500; ++k )
    {
        offsets.push_back( std::floor( 59.99 * 86400.0 * ( k + 0.5 ) / 500.0 ) + 0.25 );
    }
    for ( const int day : { 1, 17, 30, 59 } ) // next to interval boundaries
    {
        offsets.push_back( day * 86400.0 - 0.5 );
        offsets.push_back( day * 86400.0 + 0.5 );
    }
    for ( const double s : offsets )
    {
        const Tdb at = t.start + Duration::nearest( s ).value();
        const auto direct = tf::earth_orientation_direct( series(), eop( "2026" ), tf::LeapSecondTable::iers(), at );
        const auto fitted = tf::earth_orientation_values( view, at, 0.0 );
        REQUIRE( direct );
        REQUIRE( fitted );
        const std::array< double, 7 > d{ direct->x,  direct->y,  direct->s,           direct->ut1_minus_tdb,
                                         direct->xp, direct->yp, direct->tdb_minus_tt };
        const std::array< double, 7 > f{ fitted->x,  fitted->y,  fitted->s,           fitted->ut1_minus_tdb,
                                         fitted->xp, fitted->yp, fitted->tdb_minus_tt };
        for ( std::size_t q = 0; q < d.size(); ++q )
        {
            e[q] = std::max( e[q], std::abs( f[q] - d[q] ) );
        }
    }
    UNSCOPED_INFO(
        "X " << e[0] / microarcsec << ", Y " << e[1] / microarcsec << ", s " << e[2] / microarcsec << " uas; UT1 - TDB "
             << e[3] << " s; pole " << e[4] / microarcsec << ", " << e[5] / microarcsec << " uas; TDB - TT " << e[6]
             << " s" );
    for ( const std::size_t q : { 0U, 1U, 2U, 4U, 5U } )
    {
        CHECK( e[q] <= 0.1 * microarcsec );
    }
    CHECK( e[3] <= 1e-9 );
    CHECK( e[6] <= 1e-9 );

    const auto before = tf::earth_orientation_values( view, t.start - Duration::from_seconds( 1 ), 0.0 );
    REQUIRE( !before );
    CHECK( before.error() == tf::TimeError::OutsideEarthOrientationTable );
}

TEST_CASE( "ITRF to ICRF against ERFA (spec 0011 tests 6 to 8)", "[earth_orientation]" )
{
    const tf::EarthOrientationTable view = table().view();
    const auto lines = reference( "c2t" );
    REQUIRE( lines.size() == 100 );
    double e_r = 0.0;
    double e_orthonormal = 0.0;
    double e_rate = 0.0;
    double e_spin = 0.0;
    bool bitwise = true;
    for ( const Line& l : lines )
    {
        const Tdb at = epoch< TimeScale::TDB >( l.v[0] );
        const auto r = tf::icrf_from_itrf( view, at, 0.0 );
        REQUIRE( r );
        for ( int i = 0; i < 3; ++i )
        {
            for ( int j = 0; j < 3; ++j )
            {
                e_r = std::max( e_r, std::abs( ( *r )( i, j ) - l.v[2 + static_cast< std::size_t >( 3 * i + j )] ) );
            }
        }
        e_orthonormal =
            std::max( e_orthonormal, ( r->transpose() * *r - Mat3< double >::Identity() ).cwiseAbs().maxCoeff() );

        // Test 7: the rate against a central difference, and against the rate of ERA alone.
        const auto x = tf::itrf_to_icrf( view, at );
        const auto plus = tf::icrf_from_itrf( view, at, 0.01 );
        const auto minus = tf::icrf_from_itrf( view, at, -0.01 );
        REQUIRE( x );
        REQUIRE( plus );
        REQUIRE( minus );
        e_rate = std::max( e_rate, ( x->r_dot - ( *plus - *minus ) / 0.02 ).cwiseAbs().maxCoeff() );
        Mat3< double > k = Mat3< double >::Zero();
        k( 0, 1 ) = -1.0;
        k( 1, 0 ) = 1.0;
        const double theta_dot = 2.0 * std::numbers::pi * 1.00273781191135448 / 86400.0;
        e_spin = std::max( e_spin, ( x->r_dot - *r * k * theta_dot ).cwiseAbs().maxCoeff() / theta_dot );

        // Test 8: value parts do not depend on the derivative type.
        const auto rd = tf::icrf_from_itrf( view, at, D1::variable( 0.0, 0 ) );
        REQUIRE( rd );
        for ( int i = 0; i < 3; ++i )
        {
            for ( int j = 0; j < 3; ++j )
            {
                bitwise = bitwise && std::bit_cast< std::uint64_t >( ( *rd )( i, j ).v ) ==
                                         std::bit_cast< std::uint64_t >( ( *r )( i, j ) );
            }
        }
    }
    UNSCOPED_INFO(
        "R " << e_r << " rad; orthonormal " << e_orthonormal << "; rate " << e_rate << " rad/s; spin " << e_spin );
    CHECK( e_r <= 2e-11 );
    CHECK( e_orthonormal <= 1e-15 );
    CHECK( e_rate <= 1e-12 );
    CHECK( e_spin <= 1e-5 );
    CHECK( bitwise );
}

} // namespace lunorbit_unity_id
