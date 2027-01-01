// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// A state's Cartesian form from its Keplerian elements (dynamics/elements.hpp `keplerian_state`,
// host/trajectory_description.hpp `orbit_state`; spec 0032 increment 3.4): against CSPICE's conics
// (oracle/independent/gen_conics_reference.py), circular and equatorial orbits by hand, and the partials' run.
#include <array>
#include <cmath>
#include <fstream>
#include <numbers>
#include <sstream>
#include <string>
#include <vector>

#include <Eigen/Geometry>
#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/elements.hpp"
#include "lunorbit/dynamics/host/trajectory_description.hpp"
#include "lunorbit/host/config/adjustable.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"

namespace lunorbit_unity_id
{
namespace
{

namespace dyn = lunorbit::dynamics;
namespace cfg = lunorbit::config;

constexpr double deg = std::numbers::pi / 180.0;
constexpr double earth_gm = 398600.4415; // km^3/s^2

struct Row
{
    std::array< double, 6 > elements{}; // a [km], e, i, raan, argp, nu [deg]
    double gm{ 0.0 };
    lunorbit::Vec6d state;
};

[[nodiscard]] std::vector< Row > reference()
{
    std::ifstream in( LUNORBIT_CONICS_REFERENCE_PATH );
    REQUIRE( in );
    std::vector< Row > rows;
    std::string line;
    while ( std::getline( in, line ) )
    {
        if ( line.empty() || line.starts_with( '#' ) )
        {
            continue;
        }
        std::istringstream fields( line );
        Row r;
        for ( double& x : r.elements )
        {
            fields >> x;
        }
        fields >> r.gm;
        for ( Eigen::Index k = 0; k < 6; ++k )
        {
            fields >> r.state[k];
        }
        REQUIRE( fields );
        rows.push_back( r );
    }
    return rows;
}

[[nodiscard]] dyn::OrbitDescription orbit( double a, double e, double i, double raan, double argp, double nu )
{
    return dyn::KeplerianOrbit{ .center = { .name = "Earth" },
                                .frame = { .name = "icrf" },
                                .semi_major_axis = cfg::fixed( a ),
                                .eccentricity = cfg::fixed( e ),
                                .inclination = cfg::fixed( i ),
                                .node = cfg::fixed( raan ),
                                .argument_of_perigee = cfg::fixed( argp ),
                                .true_anomaly = cfg::fixed( nu ) };
}

TEST_CASE( "A state's Cartesian form: against CSPICE's conics (spec 0032 increment 3.4)", "[trajectory][elements]" )
{
    const std::vector< Row > rows = reference();
    REQUIRE( rows.size() == 6 );
    for ( const Row& r : rows )
    {
        const auto& el = r.elements;
        const lunorbit::Vec6d x =
            dyn::orbit_state( orbit( el[0], el[1], el[2] * deg, el[3] * deg, el[4] * deg, el[5] * deg ), r.gm );
        INFO( "a " << el[0] << " e " << el[1] << " nu " << el[5] );
        const double position = ( x.head< 3 >() - r.state.head< 3 >() ).norm();
        const double velocity = ( x.tail< 3 >() - r.state.tail< 3 >() ).norm();
        CHECK( position <= 1e-12 * r.state.head< 3 >().norm() ); // Kepler's equation in conics at e = 0.73: 1.3e-13
        CHECK( velocity <= 1e-12 * r.state.tail< 3 >().norm() );
    }
}

TEST_CASE(
    "A state's Cartesian form: circular and equatorial orbits by hand (spec 0032 increment 3.4)",
    "[trajectory][elements]" )
{
    const double a = 7000.0;
    const double speed = std::sqrt( earth_gm / a );
    // Equatorial and circular: the node only sets where u is counted from; node + argp + nu = 90 deg puts it on +y.
    const lunorbit::Vec6d x = dyn::orbit_state( orbit( a, 0.0, 0.0, 20.0 * deg, 30.0 * deg, 40.0 * deg ), earth_gm );
    const lunorbit::Vec6d expected{ 0.0, a, 0.0, -speed, 0.0, 0.0 };
    CHECK( ( x - expected ).norm() <= 1e-12 * a );
    // Polar, its node on +y, at the node: on +y, moving north.
    const lunorbit::Vec6d polar = dyn::orbit_state( orbit( a, 0.0, 90.0 * deg, 90.0 * deg, 0.0, 0.0 ), earth_gm );
    const lunorbit::Vec6d polar_expected{ 0.0, a, 0.0, 0.0, 0.0, speed };
    CHECK( ( polar - polar_expected ).norm() <= 1e-12 * a );
    // At perigee of an ellipse: r = a ( 1 - e ) along the node's line, v = sqrt( gm ( 1 + e ) / ( a ( 1 - e ) ) ).
    const double e = 0.3;
    const lunorbit::Vec6d perigee = dyn::orbit_state( orbit( a, e, 0.0, 0.0, 0.0, 0.0 ), earth_gm );
    const lunorbit::Vec6d perigee_expected{
        a * ( 1.0 - e ), 0.0, 0.0, 0.0, std::sqrt( earth_gm * ( 1.0 + e ) / ( a * ( 1.0 - e ) ) ), 0.0
    };
    CHECK( ( perigee - perigee_expected ).norm() <= 1e-12 * a );
}

TEST_CASE(
    "A state's Cartesian form: generic over the scalar, the partials run through (spec 0032 increment 3.4)",
    "[trajectory][elements]" )
{
    using D1 = lunorbit::math::Dual< double, lunorbit::math::Static< 1 > >;
    const double a = 24396.0;
    const double e = 0.73;
    const double i = 7.0 * deg;
    const double raan = 210.0 * deg;
    const double argp = 178.0 * deg;
    const double nu = 300.0 * deg;
    const auto xd = dyn::keplerian_state< D1 >(
        D1{ a }, D1{ e }, D1{ i }, D1{ raan }, D1{ argp }, D1::variable( nu, 0 ), earth_gm );
    const lunorbit::Vec6d x = dyn::keplerian_state( a, e, i, raan, argp, nu, earth_gm );
    // d r / d nu = v / ( d nu / d t ), d nu / d t = | r x v | / r^2.
    const lunorbit::Vec3d r = x.head< 3 >();
    const lunorbit::Vec3d v = x.tail< 3 >();
    const double rate = r.cross( v ).norm() / r.squaredNorm();
    for ( Eigen::Index k = 0; k < 3; ++k )
    {
        CHECK( xd[k].v == x[k] );
        CHECK( std::abs( xd[k].d[0] - v[k] / rate ) <= 1e-12 * r.norm() );
    }
}

} // namespace
} // namespace lunorbit_unity_id
