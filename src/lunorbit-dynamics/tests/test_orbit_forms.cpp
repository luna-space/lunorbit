// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// A state's elements by form and the anomalies (spec 0042 section 4.4, tests 1 and 2; dynamics/host/orbit_forms.hpp)
// against CSPICE's conics and oscelt and mpmath (oracle/independent/gen_elements_reference.py): ellipses and
// hyperbolas, near-circular, near-equatorial and retrograde orbits; each form's round trip; the angles' range; what
// is refused.
#include <algorithm>
#include <cmath>
#include <fstream>
#include <numbers>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/elements.hpp"
#include "lunorbit/dynamics/host/orbit_forms.hpp"
#include "lunorbit/math/eigen.hpp"

namespace lunorbit_unity_id
{
namespace
{

namespace dyn = lunorbit::dynamics;
using dyn::Anomaly;
using dyn::ElementForm;
using lunorbit::Vec6d;

constexpr double pi = std::numbers::pi;

// The oracle's rows by kind, each its numbers:
//   elements  mu x y z vx vy vz  a e i node omega nu M  p f g h k L  ex ey u     (CSPICE's conics; mpmath)
//   oscelt    mu x y z vx vy vz  rp e i node omega M                              (CSPICE's oscelt)
//   anomaly   e M E nu                                                             (mpmath, 30 digits)
struct Reference
{
    std::vector< std::vector< double > > elements;
    std::vector< std::vector< double > > oscelt;
    std::vector< std::vector< double > > anomalies;
};

[[nodiscard]] Reference reference()
{
    std::ifstream in( LUNORBIT_ELEMENTS_REFERENCE_PATH );
    REQUIRE( in );
    Reference out;
    std::string line;
    while ( std::getline( in, line ) )
    {
        if ( line.empty() || line.starts_with( '#' ) )
        {
            continue;
        }
        std::istringstream fields( line );
        std::string kind;
        fields >> kind;
        std::vector< double > row;
        for ( double x = 0.0; fields >> x; )
        {
            row.push_back( x );
        }
        if ( kind == "elements" )
        {
            REQUIRE( row.size() == 23 );
            out.elements.push_back( std::move( row ) );
        }
        else if ( kind == "oscelt" )
        {
            REQUIRE( row.size() == 13 );
            out.oscelt.push_back( std::move( row ) );
        }
        else
        {
            REQUIRE( kind == "anomaly" );
            REQUIRE( row.size() == 4 );
            out.anomalies.push_back( std::move( row ) );
        }
    }
    REQUIRE( out.elements.size() >= 60 );
    REQUIRE( out.oscelt.size() >= 60 );
    REQUIRE( out.anomalies.size() >= 100 );
    return out;
}

[[nodiscard]] Vec6d six( const std::vector< double >& row, std::size_t first )
{
    Vec6d out;
    for ( std::size_t i = 0; i < 6; ++i )
    {
        out[static_cast< Eigen::Index >( i )] = row[first + i];
    }
    return out;
}

// An angle's difference, whatever the turns.
[[nodiscard]] double turn( double angle )
{
    return std::remainder( angle, 2.0 * pi );
}

// A state's difference in its own sizes.
[[nodiscard]] double relative( const Vec6d& got, const Vec6d& expected )
{
    const Vec6d d = got - expected;
    return std::max(
        d.head< 3 >().norm() / expected.head< 3 >().norm(), d.tail< 3 >().norm() / expected.tail< 3 >().norm() );
}

TEST_CASE( "The forms' names and columns (spec 0042 section 4.4)", "[orbit_forms]" )
{
    REQUIRE( dyn::form_named( "keplerian" ) == ElementForm::Keplerian );
    REQUIRE( dyn::form_named( "equinoctial" ) == ElementForm::Equinoctial );
    REQUIRE( dyn::form_named( "circular" ) == ElementForm::Circular );
    REQUIRE( !dyn::form_named( "Keplerian" ) );
    REQUIRE( dyn::anomaly_named( "true" ) == Anomaly::True );
    REQUIRE( dyn::anomaly_named( "eccentric" ) == Anomaly::Eccentric );
    REQUIRE( dyn::anomaly_named( "mean" ) == Anomaly::Mean );
    REQUIRE( !dyn::anomaly_named( "hyperbolic" ) );
    REQUIRE( dyn::form_columns( ElementForm::Keplerian )[5] == "ta" );
    REQUIRE( dyn::form_columns( ElementForm::Equinoctial )[0] == "p" );
    REQUIRE( dyn::form_columns( ElementForm::Circular )[5] == "u" );
}

TEST_CASE( "The state of elements in each form against CSPICE's conics (spec 0042 test 1)", "[orbit_forms]" )
{
    const Reference ref = reference();
    double worst = 0.0;
    double worst_round = 0.0;
    for ( const auto& row : ref.elements )
    {
        const double mu = row[0];
        const Vec6d x = six( row, 1 );
        Vec6d circular;
        circular << row[7], row[20], row[21], row[9], row[10], row[22];
        for ( const auto& [el, form] :
              { std::pair{ six( row, 7 ), ElementForm::Keplerian },
                std::pair{ six( row, 14 ), ElementForm::Equinoctial }, std::pair{ circular, ElementForm::Circular } } )
        {
            const auto got = dyn::form_state( el, mu, form );
            REQUIRE( got );
            worst = std::max( worst, relative( *got, x ) );
            // The round trip: the elements of that state give the state again.
            const auto back = dyn::form_elements( *got, mu, form );
            REQUIRE( back );
            const auto again = dyn::form_state( *back, mu, form );
            REQUIRE( again );
            worst_round = std::max( worst_round, relative( *again, *got ) );
        }
    }
    INFO( "state of elements " << worst << ", round trip " << worst_round );
    REQUIRE( worst < 1e-13 );
    REQUIRE( worst_round < 1e-13 );
}

TEST_CASE( "The elements of a state in each form against CSPICE and mpmath (spec 0042 test 1)", "[orbit_forms]" )
{
    const Reference ref = reference();
    double keplerian = 0.0;
    double equinoctial = 0.0;
    double circular = 0.0;
    double mean = 0.0;
    for ( const auto& row : ref.elements )
    {
        const double mu = row[0];
        const Vec6d x = six( row, 1 );
        const auto k = dyn::form_elements( x, mu, ElementForm::Keplerian );
        const auto q = dyn::form_elements( x, mu, ElementForm::Equinoctial );
        const auto c = dyn::form_elements( x, mu, ElementForm::Circular );
        REQUIRE( k );
        REQUIRE( q );
        REQUIRE( c );
        const double a = row[7];
        const double e = row[8];
        const double i = row[9];
        const double node = row[10];
        const double omega = row[11];
        const double nu = row[12];
        // Each element in the terms it is well conditioned in: the node by sin i, the perigee by e sin i.
        const double sini = std::sin( i );
        keplerian = std::max(
            { keplerian, std::abs( ( *k )[0] / a - 1.0 ), std::abs( ( *k )[1] - e ), std::abs( ( *k )[2] - i ),
              std::abs( turn( ( *k )[3] - node ) ) * sini, std::abs( turn( ( *k )[4] - omega ) ) * e * sini,
              std::abs( turn( ( *k )[3] + ( *k )[4] + ( *k )[5] - node - omega - nu ) ) * sini } );
        equinoctial = std::max(
            { equinoctial, std::abs( ( *q )[0] / row[14] - 1.0 ), std::abs( ( *q )[1] - row[15] ),
              std::abs( ( *q )[2] - row[16] ), std::abs( ( *q )[3] - row[17] ) / ( 1.0 + std::abs( row[17] ) ),
              std::abs( ( *q )[4] - row[18] ) / ( 1.0 + std::abs( row[18] ) ),
              std::abs( turn( ( *q )[5] - row[19] ) ) } );
        circular = std::max(
            { circular, std::abs( ( *c )[0] / a - 1.0 ), std::abs( ( *c )[1] - row[20] ),
              std::abs( ( *c )[2] - row[21] ), std::abs( ( *c )[3] - i ), std::abs( turn( ( *c )[4] - node ) ) * sini,
              std::abs( turn( ( *c )[5] - row[22] ) ) * sini } );
        // The angles' range, and the circular form the tier-K elements' own numbers.
        for ( const auto* el : { &*k, &*q, &*c } )
        {
            REQUIRE( ( *el )[5] > -pi );
            REQUIRE( ( *el )[5] <= pi );
        }
        REQUIRE( ( *k )[3] > -pi );
        REQUIRE( ( *k )[3] <= pi );
        REQUIRE( ( *k )[4] > -pi );
        REQUIRE( ( *k )[4] <= pi );
        const dyn::Elements< double > own = dyn::elements( x, mu );
        REQUIRE( ( *c )[0] == own.a );
        REQUIRE( ( *c )[1] == own.ex );
        REQUIRE( ( *c )[2] == own.ey );
        REQUIRE( ( *c )[3] == own.i );
        const auto m = dyn::anomaly( nu, e, Anomaly::True, Anomaly::Mean );
        REQUIRE( m );
        mean = std::max( mean, std::abs( *m - row[13] ) / ( 1.0 + std::abs( row[13] ) ) );
    }
    double oscelt = 0.0;
    for ( const auto& row : ref.oscelt )
    {
        const auto k = dyn::form_elements( six( row, 1 ), row[0], ElementForm::Keplerian );
        REQUIRE( k );
        const double e = row[8];
        const double sini = std::sin( row[9] );
        const auto m = dyn::anomaly( ( *k )[5], ( *k )[1], Anomaly::True, Anomaly::Mean );
        REQUIRE( m );
        // CSPICE's mean anomaly: an ellipse's with the node and the perigee, weighed by its conditioning near e = 1;
        // a hyperbola's to 1e-2 of the others (oscelt's own digits there).
        const double anomaly =
            e < 1.0 ? std::abs( turn( ( *k )[3] + ( *k )[4] + *m - row[10] - row[11] - row[12] ) ) * sini * ( 1.0 - e )
                    : std::abs( *m - row[12] ) / ( 1.0 + std::abs( row[12] ) ) * 1e-2;
        oscelt = std::max(
            { oscelt, std::abs( ( *k )[0] * ( 1.0 - ( *k )[1] ) / row[7] - 1.0 ), std::abs( ( *k )[1] - e ),
              std::abs( ( *k )[2] - row[9] ), std::abs( turn( ( *k )[3] - row[10] ) ) * sini,
              std::abs( turn( ( *k )[4] - row[11] ) ) * e * sini, anomaly } );
    }
    INFO(
        "keplerian " << keplerian << ", equinoctial " << equinoctial << ", circular " << circular << ", mean " << mean
                     << ", oscelt " << oscelt );
    REQUIRE( keplerian < 1e-12 );
    REQUIRE( equinoctial < 1e-12 );
    REQUIRE( circular < 1e-12 );
    REQUIRE( mean < 1e-13 );
    REQUIRE( oscelt < 1e-12 );
}

TEST_CASE( "The anomalies against mpmath (spec 0042 test 2)", "[orbit_forms]" )
{
    const Reference ref = reference();
    double worst = 0.0;
    for ( const auto& row : ref.anomalies )
    {
        const double e = row[0];
        const double m = row[1];
        const double big = row[2];
        const double nu = row[3];
        const auto as = [&]( double value, Anomaly of, Anomaly to )
        {
            const auto got = dyn::anomaly( value, e, of, to );
            REQUIRE( got );
            return *got;
        };
        // Kepler's equation loses digits as e nears 1 (dE = dM / ( 1 - e cos E )): weighed by sqrt| 1 - e |.
        const double hard = std::sqrt( std::abs( 1.0 - e ) );
        const double size = 1.0 + std::abs( big );
        worst = std::max(
            { worst, std::abs( as( m, Anomaly::Mean, Anomaly::Eccentric ) - big ) / size * hard,
              std::abs( as( m, Anomaly::Mean, Anomaly::True ) - nu ) * hard,
              std::abs( as( nu, Anomaly::True, Anomaly::Mean ) - m ) / ( 1.0 + std::abs( m ) ),
              std::abs( as( big, Anomaly::Eccentric, Anomaly::True ) - nu ),
              std::abs( as( nu, Anomaly::True, Anomaly::Eccentric ) - big ) / size * hard,
              std::abs( as( big, Anomaly::Eccentric, Anomaly::Mean ) - m ) / ( 1.0 + std::abs( m ) ) } );
        // An anomaly as itself is the value (an ellipse's within a turn).
        REQUIRE( std::abs( turn( as( nu, Anomaly::True, Anomaly::True ) - nu ) ) < 1e-14 );
    }
    INFO( "anomalies " << worst );
    REQUIRE( worst < 1e-12 );
    // An ellipse's anomalies with any number of turns, given back within ( -pi, pi ].
    const double once = *dyn::anomaly( 1.0, 0.3, Anomaly::Mean, Anomaly::True );
    REQUIRE( std::abs( *dyn::anomaly( 1.0 + 6.0 * pi, 0.3, Anomaly::Mean, Anomaly::True ) - once ) < 1e-13 );
    REQUIRE( *dyn::anomaly( pi, 0.3, Anomaly::Mean, Anomaly::True ) == pi );
    REQUIRE( *dyn::anomaly( 0.0, 0.3, Anomaly::Mean, Anomaly::Eccentric ) == 0.0 );
    REQUIRE( *dyn::anomaly( 0.0, 2.5, Anomaly::Mean, Anomaly::True ) == 0.0 );
    // A circle's are one.
    REQUIRE( *dyn::anomaly( 0.7, 0.0, Anomaly::Mean, Anomaly::True ) == 0.7 );
}

TEST_CASE( "What the forms refuse (spec 0042 section 4.4)", "[orbit_forms]" )
{
    const double mu = 398600.4418;
    Vec6d x;
    x << 7000.0, 0.0, 0.0, 0.0, 7.5, 1.0;
    const auto refused = []( const auto& got, const std::string& part )
    {
        REQUIRE( !got );
        INFO( got.error().message );
        REQUIRE( got.error().message.contains( part ) );
    };
    refused( dyn::form_elements( x, 0.0, ElementForm::Keplerian ), "must be positive" );
    refused( dyn::form_elements( Vec6d{ Vec6d::Zero() }, mu, ElementForm::Keplerian ), "no position" );
    Vec6d radial = x;
    radial.tail< 3 >() = 2.0 * x.head< 3 >() / 7000.0;
    refused( dyn::form_elements( radial, mu, ElementForm::Circular ), "no plane" );
    // The parabola: v^2 = 2 mu / r.
    Vec6d parabola = x;
    parabola.tail< 3 >() << 0.0, std::sqrt( 2.0 * mu / 7000.0 ), 0.0;
    refused( dyn::form_elements( parabola, mu, ElementForm::Keplerian ), "parabola" );
    REQUIRE( dyn::form_elements( parabola, mu, ElementForm::Equinoctial ) );
    // An inclination of 180 degrees.
    Vec6d retrograde = x;
    retrograde.tail< 3 >() << 0.0, -7.5, 0.0;
    refused( dyn::form_elements( retrograde, mu, ElementForm::Equinoctial ), "180 deg" );
    REQUIRE( dyn::form_elements( retrograde, mu, ElementForm::Keplerian ) );

    Vec6d el;
    el << 7000.0, 1.2, 0.1, 0.2, 0.3, 0.4;
    refused( dyn::form_state( el, mu, ElementForm::Keplerian ), "neither an ellipse" );
    el << -7000.0, 1.2, 0.1, 0.2, 0.3, 3.0;
    refused( dyn::form_state( el, mu, ElementForm::Keplerian ), "beyond the asymptote" );
    el << -1.0, 0.0, 0.0, 0.0, 0.0, 0.0;
    refused( dyn::form_state( el, mu, ElementForm::Equinoctial ), "must be positive" );
    el << 7000.0, 0.1, 0.0, 0.2, 0.3, 0.4;
    refused( dyn::form_state( el, -1.0, ElementForm::Circular ), "must be positive" );

    refused( dyn::anomaly( 0.3, 1.0, Anomaly::Mean, Anomaly::True ), "parabola" );
    refused( dyn::anomaly( 0.3, -0.1, Anomaly::Mean, Anomaly::True ), "0 or more" );
    refused( dyn::anomaly( 3.0, 1.5, Anomaly::True, Anomaly::Mean ), "beyond the asymptote" );
}

} // namespace
} // namespace lunorbit_unity_id
