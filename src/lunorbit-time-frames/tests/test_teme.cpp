// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// TEME (spec 0023 test 3): the IAU 1982 sidereal time against ERFA's eraGmst82, and states from TEME to ITRF and back
// against ERFA's sidereal time and polar motion with the EOP interpolated independently
// (oracle/independent/gen_sgp4_reference.py).
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/time_frames/host/earth_orientation.hpp"
#include "lunorbit/time_frames/teme.hpp"

namespace lunorbit_unity_id
{

namespace tf = lunorbit::time_frames;
using lunorbit::Vec;

namespace
{

std::vector< std::vector< double > > lines_of( const std::string& kind )
{
    std::ifstream in{ LUNORBIT_SGP4_REFERENCE_PATH };
    std::vector< std::vector< double > > out;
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
        std::vector< double > values;
        for ( double v = 0.0; s >> v; )
        {
            values.push_back( v );
        }
        out.push_back( values );
    }
    return out;
}

// The 2026 excerpt's 60 days, 2025-11-21 to 2026-01-20 (TDB), as test_earth_orientation.cpp builds them.
const tf::EarthOrientation& table()
{
    static const tf::EarthOrientation t = []
    {
        const std::string d{ LUNORBIT_IERS_TABLES_DIR };
        const auto series = tf::read_cip_series( d + "/tab5.2a.txt", d + "/tab5.2b.txt", d + "/tab5.2d.txt" ).value();
        const auto eop = tf::read_finals2000a( LUNORBIT_EOP_2026_PATH ).value();
        const auto day = []( double mjd )
        {
            return tf::Epoch< tf::TimeScale::TDB >::from_offset(
                tf::Duration::from_seconds( static_cast< long long >( ( mjd - 51544.0 ) * 86400.0 ) ) );
        };
        return tf::build_earth_orientation( series, eop, tf::LeapSecondTable::iers(), day( 61000.0 ), day( 61060.0 ) )
            .value();
    }();
    return t;
}

} // namespace

TEST_CASE( "TEME: the IAU 1982 sidereal time against eraGmst82 (spec 0023 test 3)", "[time_frames][teme]" )
{
    const auto rows = lines_of( "gmst" );
    REQUIRE( rows.size() >= 60 );
    for ( const auto& r : rows )
    {
        const double theta = tf::gmst82( r[0], r[1] );
        INFO( r[0] << " + " << r[1] );
        CHECK( std::fabs( std::remainder( theta - r[2], 2.0 * 3.141592653589793 ) ) < 1e-12 );
    }
}

TEST_CASE( "TEME: states to ITRF and back against ERFA (spec 0023 test 3)", "[time_frames][teme]" )
{
    const auto rows = lines_of( "teme" );
    REQUIRE( rows.size() == 40 );
    double worst_r = 0.0;
    double worst_v = 0.0;
    for ( const auto& r : rows )
    {
        const auto t = tf::Epoch< tf::TimeScale::TDB >::from_offset( tf::Duration::nearest( r[0] ).value() );
        const auto m = tf::itrf_from_teme( table().view(), t ).value();
        Vec< double, 6 > teme;
        Vec< double, 6 > itrf;
        for ( std::size_t k = 0; k < 6; ++k )
        {
            teme[static_cast< Eigen::Index >( k )] = r[1 + k];
            itrf[static_cast< Eigen::Index >( k )] = r[7 + k];
        }
        const auto x = tf::itrf_state_from_teme( m, teme );
        worst_r = std::max( worst_r, ( x.head< 3 >() - itrf.head< 3 >() ).norm() );
        worst_v = std::max( worst_v, ( x.tail< 3 >() - itrf.tail< 3 >() ).norm() );
        const auto back = tf::teme_state_from_itrf( m, x );
        CHECK( ( back - teme ).head< 3 >().norm() < 1e-11 ); // rounding: 1e-15 of 7000 km
        CHECK( ( back - teme ).tail< 3 >().norm() < 1e-14 );
    }
    INFO( "worst " << worst_r << " km, " << worst_v << " km/s" );
    // The table against ERFA: spec 0011's 2e-11 rad, some 1.5e-7 km at 7500 km.
    CHECK( worst_r < 5e-7 );
    CHECK( worst_v < 5e-10 );
}

} // namespace lunorbit_unity_id
