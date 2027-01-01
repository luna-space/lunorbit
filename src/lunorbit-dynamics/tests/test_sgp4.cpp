// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// SGP4 (spec 0023 tests 1 and 2): the near-Earth objects of the paper's verification set against the `sgp4` package
// (Vallado's reference code; oracle/independent/gen_sgp4_reference.py, which checks it against the paper's published
// output), the decays where the paper has them, the deep-space objects refused; the dual Jacobian in the seven
// elements against central differences.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <type_traits>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/sgp4.hpp"
#include "lunorbit/math/dual.hpp"

namespace lunorbit_unity_id
{

using namespace lunorbit;
using namespace lunorbit::dynamics;

namespace
{

struct Reference
{
    std::map< std::string, Sgp4Elements< double > > elements;
    std::vector< std::string > deep;
    struct State
    {
        std::string name;
        double minutes{ 0.0 };
        std::array< double, 6 > x{};
    };
    std::vector< State > states;
    struct Stop
    {
        std::string name;
        double minutes{ 0.0 };
        int code{ 0 };
    };
    std::vector< Stop > errors;
};

const Reference& reference()
{
    static const Reference r = []
    {
        Reference out;
        std::ifstream in{ LUNORBIT_SGP4_REFERENCE_PATH };
        std::string line;
        while ( std::getline( in, line ) )
        {
            std::istringstream s{ line };
            std::string kind;
            std::string name;
            s >> kind >> name;
            if ( kind == "elements" )
            {
                Sgp4Elements< double > e;
                s >> e.mean_motion >> e.eccentricity >> e.inclination >> e.node >> e.argument_of_perigee >>
                    e.mean_anomaly >> e.bstar;
                out.elements[name] = e;
            }
            else if ( kind == "deep" )
            {
                out.deep.push_back( name );
            }
            else if ( kind == "state" )
            {
                Reference::State st{ .name = name };
                s >> st.minutes;
                for ( double& v : st.x )
                {
                    s >> v;
                }
                out.states.push_back( st );
            }
            else if ( kind == "error" )
            {
                Reference::Stop e{ .name = name };
                s >> e.minutes >> e.code;
                out.errors.push_back( e );
            }
        }
        return out;
    }();
    return r;
}

} // namespace

TEST_CASE( "SGP4: the paper's near-Earth verification set (spec 0023 test 1)", "[dynamics][sgp4]" )
{
    const Reference& r = reference();
    REQUIRE( r.states.size() > 100 );
    double worst_r = 0.0;
    double worst_v = 0.0;
    for ( const auto& st : r.states )
    {
        const auto model = sgp4_init( r.elements.at( st.name ) );
        REQUIRE( model );
        const auto x = sgp4_propagate( *model, st.minutes );
        INFO( st.name << " at " << st.minutes << " min" );
        REQUIRE( x );
        for ( std::size_t k = 0; k < 3; ++k )
        {
            const auto i = static_cast< Eigen::Index >( k );
            worst_r = std::max( worst_r, std::fabs( ( *x )[i] - st.x[k] ) );
            worst_v = std::max( worst_v, std::fabs( ( *x )[i + 3] - st.x[k + 3] ) );
        }
    }
    INFO( "worst " << worst_r << " km, " << worst_v << " km/s" );
    CHECK( worst_r < 1e-8 );
    CHECK( worst_v < 1e-11 );
    // Where the reference stops, SGP4 stops with the same code.
    REQUIRE_FALSE( r.errors.empty() );
    for ( const auto& e : r.errors )
    {
        const auto model = sgp4_init( r.elements.at( e.name ) );
        REQUIRE( model );
        const auto x = sgp4_propagate( *model, e.minutes );
        INFO( e.name << " at " << e.minutes << " min" );
        REQUIRE_FALSE( x );
        CHECK( static_cast< int >( x.error() ) == e.code );
    }
    // The deep-space objects are refused.
    REQUIRE_FALSE( r.deep.empty() );
    for ( const auto& name : r.deep )
    {
        const auto model = sgp4_init( r.elements.at( name ) );
        REQUIRE_FALSE( model );
        CHECK( model.error() == Sgp4Error::DeepSpace );
    }
}

TEST_CASE( "SGP4: the state's derivatives in the seven elements (spec 0023 test 2)", "[dynamics][sgp4]" )
{
    using D = math::Dual< double, math::Static< 7 > >;
    const Reference& r = reference();
    // Two near-Earth objects of the set (06251: perigee 377 km, moderate drag), a day on.
    for ( const std::string name : { "06251", "28057" } )
    {
        if ( !r.elements.contains( name ) )
        {
            continue;
        }
        const Sgp4Elements< double > e = r.elements.at( name );
        const std::array< double, 7 > z{ e.mean_motion,         e.eccentricity, e.inclination, e.node,
                                         e.argument_of_perigee, e.mean_anomaly, e.bstar };
        const auto of = []( const auto& v )
        {
            using T = std::decay_t< decltype( v[0] ) >;
            return Sgp4Elements< T >{ .mean_motion = v[0],
                                      .eccentricity = v[1],
                                      .inclination = v[2],
                                      .node = v[3],
                                      .argument_of_perigee = v[4],
                                      .mean_anomaly = v[5],
                                      .bstar = v[6] };
        };
        std::array< D, 7 > zd;
        for ( std::size_t k = 0; k < 7; ++k )
        {
            zd[k] = D::variable( z[k], k );
        }
        const double minutes = 1440.0;
        const auto largest = []( const D& x )
        {
            double out = 0.0;
            for ( std::size_t j = 0; j < 7; ++j )
            {
                out = std::max( out, std::fabs( x.d[j] ) );
            }
            return out;
        };
        const auto xd = sgp4_propagate( sgp4_init( of( zd ) ).value(), minutes ).value();
        for ( std::size_t k = 0; k < 7; ++k )
        {
            // Steps where round-off and truncation are both small: the eccentricity's quotient is noisy below 1e-6 (the
            // dual agrees with it to 1e-9 at 1e-5, the quotient's own scatter at 1e-8 is 1e-6).
            double h = 1e-8;
            if ( k == 0 )
            {
                h = 1e-9;
            }
            else if ( k == 1 )
            {
                h = 1e-5;
            }
            auto plus = z;
            auto minus = z;
            plus[k] += h;
            minus[k] -= h;
            const auto xp = sgp4_propagate( sgp4_init( of( plus ) ).value(), minutes ).value();
            const auto xm = sgp4_propagate( sgp4_init( of( minus ) ).value(), minutes ).value();
            for ( int i = 0; i < 6; ++i )
            {
                const double central = ( xp[i] - xm[i] ) / ( 2.0 * h );
                const double dual = xd[i].d[k];
                const double scale = std::max( std::fabs( central ), 1e-3 * largest( xd[i] ) + 1e-12 );
                INFO( name << " component " << i << " element " << k << ": dual " << dual << " central " << central );
                CHECK( std::fabs( dual - central ) < 1e-6 * scale );
                CHECK( xd[i].v == sgp4_propagate( sgp4_init( e ).value(), minutes ).value()[i] );
            }
        }
    }
}

} // namespace lunorbit_unity_id
