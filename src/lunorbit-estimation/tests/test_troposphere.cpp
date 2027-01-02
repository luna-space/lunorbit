// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// The air on a station's signals (spec 0043, "The troposphere"): the climate's delays and refractivity and the mapping
// functions against the published formulas coded apart in mpmath, the mapping and the bending against rays traced
// through an atmosphere (oracle/independent/gen_troposphere_reference.py), the derivatives against differences.
#include <cmath>
#include <fstream>
#include <numbers>
#include <sstream>
#include <string>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/estimation/host/troposphere.hpp"
#include "lunorbit/math/dual.hpp"

namespace lunorbit_unity_id
{

using namespace lunorbit;
using namespace lunorbit::estimation;

namespace
{

constexpr double in_rad = std::numbers::pi / 180.0;

} // namespace

TEST_CASE( "troposphere: the climate and the mappings against the published formulas", "[estimation][tracking]" )
{
    std::ifstream in{ std::string{ LUNORBIT_ORACLE_DATA_DIR } + "/troposphere_reference.txt" };
    std::string line;
    int rows = 0;
    while ( std::getline( in, line ) )
    {
        std::istringstream s{ line };
        std::string what;
        double latitude = 0.0;
        double height = 0.0;
        double day = 0.0;
        s >> what;
        if ( what != "air" && what != "delay" )
        {
            continue;
        }
        ++rows;
        s >> latitude >> height >> day;
        const Air air = climate( latitude * in_rad, height, day );
        INFO( line );
        if ( what == "air" )
        {
            double hydrostatic = 0.0;
            double wet = 0.0;
            double refractivity = 0.0;
            s >> hydrostatic >> wet >> refractivity;
            CHECK( std::fabs( air.hydrostatic * 1e3 - hydrostatic ) < 1e-13 * hydrostatic );
            CHECK( std::fabs( air.wet * 1e3 - wet ) < 1e-12 * wet );
            CHECK( std::fabs( air.refractivity - refractivity ) < 1e-12 * refractivity );
            continue;
        }
        double elevation = 0.0;
        double delay = 0.0;
        s >> elevation >> delay;
        CHECK( std::fabs( path_delay( air, std::sin( elevation * in_rad ) ) * 1e3 - delay ) < 1e-12 * delay );
    }
    CHECK( rows == 36 );
}

TEST_CASE( "troposphere: the delay and the bending against traced rays", "[estimation][tracking]" )
{
    std::ifstream in{ std::string{ LUNORBIT_ORACLE_DATA_DIR } + "/troposphere_reference.txt" };
    std::string line;
    // The air of 45 deg at sea level, in the year's middle between its extremes: near the standard atmosphere.
    const Air air = climate( 45.0 * in_rad, 0.0, 28.0 + 365.25 / 4.0 );
    Air reference{ air };
    reference.refractivity = 315e-6;
    int rows = 0;
    while ( std::getline( in, line ) )
    {
        std::istringstream s{ line };
        std::string what;
        double elevation = 0.0;
        double expected = 0.0;
        s >> what >> elevation >> expected;
        INFO( line );
        if ( what == "traced" )
        {
            ++rows;
            const double mapped = air.hydrostatic_mapping( std::sin( elevation * in_rad ) );
            CHECK( std::fabs( mapped / expected - 1.0 ) < ( elevation < 5.0 ? 1e-2 : 2e-3 ) );
        }
        if ( what == "bent" )
        {
            ++rows;
            CHECK( std::fabs( refraction( reference, elevation * in_rad ) / expected - 1.0 ) < 0.02 );
        }
    }
    CHECK( rows == 12 );
    // A zenith's way is mapped as it is, and a zenith's direction not bent.
    CHECK( std::fabs( path_delay( air, 1.0 ) - air.hydrostatic - air.wet ) < 1e-15 );
    CHECK( std::fabs( refraction( reference, 90.0 * in_rad ) ) < 1e-6 );
}

TEST_CASE( "troposphere: held below its lowest elevation, its derivatives the differences'", "[estimation][tracking]" )
{
    using D = math::Dual< double, math::Static< 1 > >;
    const Air air = climate( -31.8 * in_rad, 0.5, 200.0 );
    const double lowest = lowest_mapped_elevation;
    CHECK( path_delay( air, std::sin( 0.5 * lowest ) ) == path_delay( air, std::sin( lowest ) ) );
    CHECK( refraction( air, -0.3 ) == refraction( air, lowest ) );
    for ( const double elevation : { 3.0, 8.0, 35.0, 80.0 } )
    {
        D s{ std::sin( elevation * in_rad ) };
        s.d[0] = 1.0;
        D e{ elevation * in_rad };
        e.d[0] = 1.0;
        constexpr double h = 1e-6;
        const double delay = ( path_delay( air, s.v + h ) - path_delay( air, s.v - h ) ) / ( 2.0 * h );
        const double bend = ( refraction( air, e.v + h ) - refraction( air, e.v - h ) ) / ( 2.0 * h );
        INFO( elevation );
        CHECK( std::fabs( path_delay( air, s ).d[0] - delay ) < 1e-6 * std::fabs( delay ) );
        CHECK( std::fabs( refraction( air, e ).d[0] - bend ) < 1e-6 * std::fabs( bend ) );
    }
}

} // namespace lunorbit_unity_id
