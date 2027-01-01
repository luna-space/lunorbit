// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// NRLMSISE-00 (spec 0016, tests 8 and 9): lunorbit's translation against NRL's Fortran (compiled in double by
// oracle/independent/gen_nrlmsise00_reference.py), and its derivatives through duals against central differences.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/nrlmsise00.hpp"
#include "lunorbit/dynamics/nrlmsise00_data.hpp"
#include "lunorbit/math/dual.hpp"

namespace lunorbit_unity_id
{

namespace
{

namespace msis = lunorbit::dynamics::nrlmsise00;
using D5 = lunorbit::math::Dual< double, lunorbit::math::Static< 5 > >;

msis::Coefficients coefficients()
{
    return { .parm7 = msis::parm7, .ptm = msis::ptm, .pdm = msis::pdm, .pavgm = msis::pavgm };
}

struct Point
{
    msis::Input< double > in;
    double density{ 0.0 };
};

// The Fortran's points: with the Ap array (SW(9) = -1), or with the daily Ap (SW(9) = 1, test 14).
std::vector< Point > reference( bool daily_ap = false )
{
    std::vector< Point > out;
    std::ifstream file( daily_ap ? LUNORBIT_NRLMSISE00_DAILY_REFERENCE_PATH : LUNORBIT_NRLMSISE00_REFERENCE_PATH );
    std::string line;
    while ( std::getline( file, line ) )
    {
        if ( line.empty() || line[0] == '#' )
        {
            continue;
        }
        std::istringstream f( line );
        Point p;
        f >> p.in.day >> p.in.sec >> p.in.alt >> p.in.glat >> p.in.glong >> p.in.stl >> p.in.f107a >> p.in.f107;
        for ( double& a : p.in.ap )
        {
            f >> a;
        }
        f >> p.density;
        p.in.daily_ap = daily_ap;
        out.push_back( p );
    }
    return out;
}

} // namespace

TEST_CASE( "NRLMSISE-00 against NRL's Fortran (spec 0016 test 8)", "[nrlmsise00]" )
{
    const auto points = reference();
    REQUIRE( points.size() == 312 );
    double e = 0.0;
    std::size_t worst = 0;
    for ( std::size_t i = 0; i < points.size(); ++i )
    {
        const double rho = msis::density( coefficients(), points[i].in );
        const double ei = std::abs( rho - points[i].density ) / points[i].density;
        if ( ei > e )
        {
            e = ei;
            worst = i;
        }
    }
    UNSCOPED_INFO(
        "largest relative difference " << e << " at point " << worst << " (alt " << points[worst].in.alt << " km)" );
    CHECK( e <= 1e-14 );
}

TEST_CASE( "NRLMSISE-00 with the daily Ap against NRL's Fortran (spec 0016 test 14)", "[nrlmsise00]" )
{
    // SW(9) = 1: the magnetic activity from AP(1) alone, the same points as test 8. The two modes differ: at these
    // points by up to ten times in the density.
    const auto points = reference( true );
    const auto array = reference();
    REQUIRE( points.size() == 312 );
    double e = 0.0;
    double apart = 0.0;
    std::size_t worst = 0;
    for ( std::size_t i = 0; i < points.size(); ++i )
    {
        const double rho = msis::density( coefficients(), points[i].in );
        const double ei = std::abs( rho - points[i].density ) / points[i].density;
        apart = std::max( apart, std::abs( rho - array[i].density ) / array[i].density );
        if ( ei > e )
        {
            e = ei;
            worst = i;
        }
    }
    UNSCOPED_INFO(
        "largest relative difference " << e << " at point " << worst << " (alt " << points[worst].in.alt << " km)" );
    CHECK( e <= 1e-14 );
    CHECK( apart > 1.0 );
}

TEST_CASE( "NRLMSISE-00 derivatives against central differences (spec 0016 test 9)", "[nrlmsise00]" )
{
    // Columns: alt, lat, lon, sec, stl; at heights away from the branch heights (ZA, the ALTL list) and the floor.
    const auto points = reference();
    std::array< double, 5 > e{};
    std::size_t n = 0;
    for ( const auto& p : points )
    {
        const double h = p.in.alt;
        const bool near_branch = std::ranges::any_of(
            std::array{ 123.435, 160.0, 200.0, 240.0, 250.0, 300.0, 320.0, 450.0 },
            [&]( double b ) { return std::abs( h - b ) < 0.01; } );
        if ( near_branch || h < 72.6 )
        {
            continue;
        }
        const msis::Input< D5 > in{ .day = p.in.day,
                                    .sec = D5::variable( p.in.sec, 3 ),
                                    .alt = D5::variable( p.in.alt, 0 ),
                                    .glat = D5::variable( p.in.glat, 1 ),
                                    .glong = D5::variable( p.in.glong, 2 ),
                                    .stl = D5::variable( p.in.stl, 4 ),
                                    .f107a = p.in.f107a,
                                    .f107 = p.in.f107,
                                    .ap = p.in.ap };
        const D5 rho = msis::density( coefficients(), in );
        const double rho0 = msis::density( coefficients(), p.in );
        CHECK( rho.v == rho0 );
        // Steps of 1e-4 of the characteristic scales 1 km, 1 deg, 1 deg, 1 h, 1 h; the differences relative to the
        // density over those scales.
        const std::array< double, 5 > scale{ 1.0, 1.0, 1.0, 3600.0, 1.0 };
        for ( std::size_t k = 0; k < 5; ++k )
        {
            const double step = 1e-4 * scale[k];
            auto up = p.in;
            auto down = p.in;
            const auto field = []( msis::Input< double >& x, std::size_t i ) -> double&
            {
                const std::array< double*, 5 > f{ &x.alt, &x.glat, &x.glong, &x.sec, &x.stl };
                return *f[i];
            };
            field( up, k ) += step;
            field( down, k ) -= step;
            const double fd =
                ( msis::density( coefficients(), up ) - msis::density( coefficients(), down ) ) / ( 2.0 * step );
            e[k] = std::max( e[k], std::abs( rho.d[k] - fd ) * scale[k] / rho0 );
        }
        ++n;
    }
    UNSCOPED_INFO(
        n << " points; largest differences (alt, lat, lon, sec, stl) " << e[0] << " " << e[1] << " " << e[2] << " "
          << e[3] << " " << e[4] << " of the density per km, deg or h" );
    CHECK( n > 250 );
    CHECK( std::ranges::max( e ) <= 1e-9 );
}

} // namespace lunorbit_unity_id
