// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// What a laser range needs (spec 0043, "Laser ranges"): the air of light, the light's delay by the Earth's field and
// the station's solid tide, against other forms of each in mpmath (oracle/independent/gen_laser_reference.py); the
// field's delay's partials against differences.
#include <cmath>
#include <fstream>
#include <sstream>
#include <string>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/estimation/host/laser.hpp"
#include "lunorbit/math/dual.hpp"

namespace lunorbit_unity_id
{

using namespace lunorbit;
using namespace lunorbit::estimation;

namespace
{

// The reference's rows of a kind, each given to `check` as its numbers; how many they were.
template< class Check >
int rows_of( const std::string& kind, const Check& check )
{
    std::ifstream in{ std::string{ LUNORBIT_ORACLE_DATA_DIR } + "/laser_reference.txt" };
    std::string line;
    int rows = 0;
    while ( std::getline( in, line ) )
    {
        std::istringstream s{ line };
        std::string what;
        s >> what;
        if ( what == kind )
        {
            ++rows;
            INFO( line );
            check( s );
        }
    }
    return rows;
}

} // namespace

TEST_CASE( "laser: the air of light against the group refractivity's derivative", "[estimation][tracking][laser]" )
{
    const int rows = rows_of(
        "air",
        []( std::istringstream& s )
        {
            LaserLight light;
            double latitude = 0.0;
            double height = 0.0;
            double sine = 0.0;
            double zenith = 0.0;
            double slant = 0.0;
            s >> light.wavelength >> light.pressure >> light.temperature >> light.humidity >> latitude >> height >>
                sine >> zenith >> slant;
            const OpticalAir air = optical_air( light, latitude, height );
            CHECK( std::fabs( air.zenith - zenith ) < 1e-13 * zenith );
            CHECK( std::fabs( path_delay( air, sine ) - slant ) < 1e-13 * slant );
        } );
    CHECK( rows == 5 );
}

TEST_CASE(
    "laser: light's delay by the Earth's field against the integral along its way", "[estimation][tracking][laser]" )
{
    const int rows = rows_of(
        "field",
        []( std::istringstream& s )
        {
            double gm = 0.0;
            double r1 = 0.0;
            double r2 = 0.0;
            double d = 0.0;
            double delay = 0.0;
            s >> gm >> r1 >> r2 >> d >> delay;
            CHECK( std::fabs( field_delay( gm, r1, r2, d ) - delay ) < 1e-13 * delay );
            using One = math::Dual< double, math::Static< 1 > >;
            One seeded{ d };
            seeded.d[0] = 1.0;
            const double h = 1e-3 * d;
            const double by_differences =
                ( field_delay( gm, r1, r2, d + h ) - field_delay( gm, r1, r2, d - h ) ) / ( 2.0 * h );
            CHECK(
                std::fabs( field_delay( gm, One{ r1 }, One{ r2 }, seeded ).d[0] - by_differences ) <
                1e-5 * by_differences );
        } );
    CHECK( rows == 3 );
}

TEST_CASE( "laser: the station's solid tide against the tidal potential's gradient", "[estimation][tracking][laser]" )
{
    const int rows = rows_of(
        "tide",
        []( std::istringstream& s )
        {
            Vec3d station;
            TideRaiser body;
            Vec3d moved;
            s >> station[0] >> station[1] >> station[2] >> body.position[0] >> body.position[1] >> body.position[2] >>
                body.mass_ratio >> moved[0] >> moved[1] >> moved[2];
            CHECK( ( solid_tide_displacement( station, body ) - moved ).norm() < 1e-12 * moved.norm() );
        } );
    CHECK( rows == 4 );
}

} // namespace lunorbit_unity_id
