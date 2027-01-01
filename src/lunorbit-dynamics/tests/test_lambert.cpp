// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Lambert's problem (spec 0042 section 4.4, tests 7 and 8; dynamics/host/lambert.hpp): two states of one conic from
// CSPICE (oracle/independent/gen_lambert_reference.py) among the solutions of their positions and time; two published
// cases; each solution's two states on one conic a time of flight apart, by the elements and Kepler's equation; the
// solutions' count; many problems on threads to the same bits; what is refused.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <numbers>
#include <optional>
#include <span>
#include <sstream>
#include <string>
#include <vector>

#include <Eigen/Geometry>
#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/host/lambert.hpp"
#include "lunorbit/dynamics/host/orbit_forms.hpp"
#include "lunorbit/math/eigen.hpp"

namespace lunorbit_unity_id
{
namespace
{

namespace dyn = lunorbit::dynamics;
using lunorbit::Vec3d;
using lunorbit::Vec6d;

constexpr double pi = std::numbers::pi;

// The oracle's rows: "lambert mu r1(3) r2(3) tof v1(3) v2(3) revolutions prograde".
struct Row
{
    double mu{ 0.0 };
    Vec3d r1{ Vec3d::Zero() };
    Vec3d r2{ Vec3d::Zero() };
    double tof{ 0.0 };
    Vec3d v1{ Vec3d::Zero() };
    Vec3d v2{ Vec3d::Zero() };
    int revolutions{ 0 };
    bool prograde{ true };
};

[[nodiscard]] std::vector< Row > reference()
{
    std::ifstream in( LUNORBIT_LAMBERT_REFERENCE_PATH );
    REQUIRE( in );
    std::vector< Row > out;
    std::string line;
    while ( std::getline( in, line ) )
    {
        if ( line.empty() || line.starts_with( '#' ) )
        {
            continue;
        }
        std::istringstream fields( line );
        std::string kind;
        Row r;
        int prograde = 0;
        fields >> kind >> r.mu >> r.r1[0] >> r.r1[1] >> r.r1[2] >> r.r2[0] >> r.r2[1] >> r.r2[2] >> r.tof >> r.v1[0] >>
            r.v1[1] >> r.v1[2] >> r.v2[0] >> r.v2[1] >> r.v2[2] >> r.revolutions >> prograde;
        REQUIRE( fields );
        REQUIRE( kind == "lambert" );
        r.prograde = prograde != 0;
        out.push_back( r );
    }
    REQUIRE( out.size() >= 150 );
    return out;
}

[[nodiscard]] Vec6d joined( const Vec3d& r, const Vec3d& v )
{
    Vec6d out;
    out << r, v;
    return out;
}

TEST_CASE( "Lambert's problem against two states of one conic from CSPICE (spec 0042 test 7)", "[lambert]" )
{
    const std::vector< Row > rows = reference();
    double worst = 0.0;
    int most = 0;
    int revolved = 0;
    int retrograde = 0;
    for ( const Row& row : rows )
    {
        const auto solutions = dyn::lambert(
            row.r1, row.r2, row.tof, row.mu,
            dyn::LambertOptions{ .revolutions = row.revolutions, .prograde = row.prograde } );
        REQUIRE( solutions );
        // The direct solution first, then a pair a revolution: the row's conic is one of its count's.
        REQUIRE( solutions->size() == 1 + 2 * static_cast< std::size_t >( row.revolutions ) );
        double best = 1.0;
        for ( const dyn::LambertSolution& s : *solutions )
        {
            most = std::max( most, s.iterations );
            if ( s.revolutions != row.revolutions )
            {
                continue;
            }
            const double off =
                std::max( ( s.v1 - row.v1 ).norm() / row.v1.norm(), ( s.v2 - row.v2 ).norm() / row.v2.norm() );
            best = std::min( best, off );
            // The rows' form gives the same solution, to the bit.
            const auto alone = dyn::lambert_rows(
                std::span{ &row.r1, 1 }, std::span{ &row.r2, 1 }, std::span{ &row.tof, 1 }, row.mu,
                dyn::LambertChoice{ .revolutions = s.revolutions, .low_path = s.low_path, .prograde = row.prograde } );
            REQUIRE( alone.size() == 1 );
            const auto& same = alone[0];
            REQUIRE( same.has_value() );
            if ( same )
            {
                REQUIRE( same->v1 == s.v1 );
                REQUIRE( same->v2 == s.v2 );
            }
        }
        worst = std::max( worst, best );
        revolved += row.revolutions > 0 ? 1 : 0;
        retrograde += row.prograde ? 0 : 1;
    }
    INFO( "worst " << worst << ", most iterations " << most );
    REQUIRE( worst < 1e-9 );
    REQUIRE( most <= 12 );
    REQUIRE( revolved >= 40 );
    REQUIRE( retrograde >= 40 );
}

TEST_CASE( "Lambert's problem: two published cases (spec 0042 test 7)", "[lambert]" )
{
    // Curtis (2014), Example 5.2: v1 and v2 to the book's digits.
    const auto curtis =
        dyn::lambert( Vec3d{ 5000.0, 10000.0, 2100.0 }, Vec3d{ -14600.0, 2500.0, 7000.0 }, 3600.0, 398600.0 );
    REQUIRE( curtis );
    REQUIRE( curtis->size() == 1 );
    REQUIRE( ( curtis->front().v1 - Vec3d{ -5.9925, 1.9254, 3.2456 } ).cwiseAbs().maxCoeff() < 5e-5 );
    REQUIRE( ( curtis->front().v2 - Vec3d{ -3.3125, -4.1966, -0.38529 } ).cwiseAbs().maxCoeff() < 5e-5 );
    // Vallado (2013), Example 7-5: the book's universal-variable figures, good to about 1e-5.
    const auto vallado =
        dyn::lambert( Vec3d{ 15945.34, 0.0, 0.0 }, Vec3d{ 12214.83399, 10249.46731, 0.0 }, 76.0 * 60.0, 398600.4418 );
    REQUIRE( vallado );
    REQUIRE( ( vallado->front().v1 - Vec3d{ 2.058925, 2.915956, 0.0 } ).cwiseAbs().maxCoeff() < 2e-5 );
    REQUIRE( ( vallado->front().v2 - Vec3d{ -3.451569, 0.910301, 0.0 } ).cwiseAbs().maxCoeff() < 2e-5 );
}

TEST_CASE( "Each Lambert solution's two states are one conic, the time apart (spec 0042 test 7)", "[lambert]" )
{
    const double mu = 398600.4418;
    const Vec3d r1{ 7000.0, 0.0, 0.0 };
    struct Case
    {
        Vec3d r2;
        double tof;
    };
    const std::vector< Case > cases{ { .r2 = Vec3d{ -6000.0, 5000.0, 1500.0 }, .tof = 2400.0 }, // a hyperbola
                                     { .r2 = Vec3d{ -6000.0, 5000.0, 1500.0 }, .tof = 4000.0 },
                                     { .r2 = Vec3d{ 3000.0, -8000.0, -2000.0 }, .tof = 7000.0 },  // beyond half a turn
                                     { .r2 = Vec3d{ -2000.0, 8500.0, 500.0 }, .tof = 24000.0 } }; // two revolutions
    std::vector< std::size_t > counts;
    for ( const Case& c : cases )
    {
        for ( const bool prograde : { true, false } )
        {
            const auto solutions =
                dyn::lambert( r1, c.r2, c.tof, mu, dyn::LambertOptions{ .revolutions = 2, .prograde = prograde } );
            REQUIRE( solutions );
            counts.push_back( solutions->size() );
            for ( const dyn::LambertSolution& s : *solutions )
            {
                INFO(
                    "tof " << c.tof << ", prograde " << prograde << ", revolutions " << s.revolutions << ", low "
                           << s.low_path );
                // The sense asked: the angular momentum's z.
                REQUIRE( ( r1.cross( s.v1 )[2] > 0.0 ) == prograde );
                const auto e1 = dyn::form_elements( joined( r1, s.v1 ), mu, dyn::ElementForm::Keplerian );
                const auto e2 = dyn::form_elements( joined( c.r2, s.v2 ), mu, dyn::ElementForm::Keplerian );
                REQUIRE( e1 );
                REQUIRE( e2 );
                // One conic: a, e, the plane and the perigee.
                REQUIRE( std::abs( ( *e2 )[0] / ( *e1 )[0] - 1.0 ) < 1e-11 );
                REQUIRE( std::abs( ( *e2 )[1] - ( *e1 )[1] ) < 1e-11 );
                REQUIRE( std::abs( ( *e2 )[2] - ( *e1 )[2] ) < 1e-11 );
                REQUIRE( std::abs( std::remainder( ( *e2 )[3] - ( *e1 )[3], 2.0 * pi ) ) < 1e-10 );
                REQUIRE( std::abs( std::remainder( ( *e2 )[4] - ( *e1 )[4], 2.0 * pi ) ) < 1e-9 );
                // The time between the two places by Kepler's equation, with the solution's full revolutions.
                const double e = ( *e1 )[1];
                const double n = std::sqrt( mu / std::pow( std::abs( ( *e1 )[0] ), 3 ) );
                const double m1 = *dyn::anomaly( ( *e1 )[5], e, dyn::Anomaly::True, dyn::Anomaly::Mean );
                const double m2 = *dyn::anomaly( ( *e2 )[5], e, dyn::Anomaly::True, dyn::Anomaly::Mean );
                double advance = m2 - m1;
                if ( e < 1.0 )
                {
                    advance += advance < 0.0 ? 2.0 * pi : 0.0;
                    advance += 2.0 * pi * s.revolutions;
                }
                REQUIRE( std::abs( advance / n - c.tof ) < 1e-9 * c.tof );
            }
        }
    }
    // The direct solution always; a low and a high path for each revolution that the time allows: the third case's
    // retrograde transfer (the shorter way round) has time for one, the last case for two either way.
    REQUIRE( counts == std::vector< std::size_t >{ 1, 1, 1, 1, 1, 3, 5, 5 } );
}

TEST_CASE(
    "Lambert's problem at hard times: fast hyperbolas, the parabola, long ellipses (spec 0042 section 4.4)",
    "[lambert]" )
{
    const std::vector< Row > rows = reference();
    int most = 0;
    std::size_t solved = 0;
    // One conic at both ends: the energy and the angular momentum, in the sizes of their terms.
    const auto one_conic = [&]( const Row& row, const dyn::LambertSolution& s )
    {
        const double energy1 = s.v1.squaredNorm() / 2.0 - row.mu / row.r1.norm();
        const double energy2 = s.v2.squaredNorm() / 2.0 - row.mu / row.r2.norm();
        REQUIRE( std::abs( energy1 - energy2 ) < 1e-11 * ( s.v1.squaredNorm() / 2.0 + row.mu / row.r1.norm() ) );
        REQUIRE( ( row.r1.cross( s.v1 ) - row.r2.cross( s.v2 ) ).norm() < 1e-11 * row.r1.norm() * s.v1.norm() );
    };
    for ( const Row& row : rows )
    {
        // The geometry's unit of time and its two parabolas' times, T1 = 2/3 ( 1 -+ |lambda|^3 ): the transfer's
        // own (the sign of its lambda is the way round) and the other way's, a time like any other.
        const double chord = ( row.r2 - row.r1 ).norm();
        const double s = ( chord + row.r1.norm() + row.r2.norm() ) / 2.0;
        const double unit = std::sqrt( s * s * s / ( 2.0 * row.mu ) );
        const double lam3 = std::pow( 1.0 - chord / s, 1.5 );
        const dyn::LambertOptions options{ .prograde = row.prograde };
        const auto direct = [&]( double tof )
        {
            INFO( "T = " << tof / unit << ", lambda^3 = " << lam3 );
            const auto solutions = dyn::lambert( row.r1, row.r2, tof, row.mu, options );
            REQUIRE( solutions );
            REQUIRE( solutions->size() == 1 );
            most = std::max( most, solutions->front().iterations );
            ++solved;
            one_conic( row, solutions->front() );
            return solutions->front();
        };
        // A thousandth and a thousand times the unit: x of hundreds, and x near -1.
        for ( const double t : { 1e-3, 1e-2, 30.0, 1e3 } )
        {
            (void)direct( t * unit );
        }
        // Through each parabola: Battin's series there, Lagrange's form 0.05 away; no jump at the parabola itself.
        for ( const double t1 : { 2.0 / 3.0 * ( 1.0 - lam3 ), 2.0 / 3.0 * ( 1.0 + lam3 ) } )
        {
            for ( const double off : { -0.2, -1e-2, -1e-6, 1e-6, 1e-2, 0.2 } )
            {
                (void)direct( t1 * ( 1.0 + off ) * unit );
            }
            const dyn::LambertSolution before = direct( t1 * ( 1.0 - 1e-9 ) * unit );
            const dyn::LambertSolution at = direct( t1 * unit );
            const dyn::LambertSolution after = direct( t1 * ( 1.0 + 1e-9 ) * unit );
            REQUIRE( ( before.v1 - at.v1 ).norm() < 1e-7 * at.v1.norm() );
            REQUIRE( ( after.v1 - at.v1 ).norm() < 1e-7 * at.v1.norm() );
        }
    }
    INFO( "most iterations " << most );
    REQUIRE( solved == rows.size() * 22 );
    REQUIRE( most <= 12 );
}

TEST_CASE( "Many Lambert problems on threads, the same bits (spec 0042 test 8)", "[lambert]" )
{
    const std::vector< Row > rows = reference();
    // The Earth's rows' geometries at many times: some without a solution of one revolution.
    const double mu = rows.front().mu;
    std::vector< Vec3d > r1;
    std::vector< Vec3d > r2;
    std::vector< double > tof;
    for ( const Row& row : rows )
    {
        if ( row.mu != mu )
        {
            continue;
        }
        for ( int k = 1; k <= 24; ++k )
        {
            r1.push_back( row.r1 );
            r2.push_back( row.r2 );
            tof.push_back( row.tof * 0.1 * k );
        }
    }
    REQUIRE( r1.size() > 1000 );
    for ( const int revolutions : { 0, 1 } )
    {
        const dyn::LambertChoice choice{ .revolutions = revolutions, .low_path = false, .prograde = true };
        const auto one = dyn::lambert_rows( r1, r2, tof, mu, choice, 1 );
        const auto four = dyn::lambert_rows( r1, r2, tof, mu, choice, 4 );
        REQUIRE( one.size() == r1.size() );
        REQUIRE( four.size() == r1.size() );
        std::size_t found = 0;
        for ( std::size_t k = 0; k < one.size(); ++k )
        {
            const auto& a = one[k];
            const auto& b = four[k];
            REQUIRE( a.has_value() == b.has_value() );
            if ( !a || !b )
            {
                continue;
            }
            ++found;
            REQUIRE( a->v1 == b->v1 );
            REQUIRE( a->v2 == b->v2 );
            REQUIRE( a->revolutions == revolutions );
        }
        // Every problem has its direct solution; with a revolution some have none (the time too short) and some do.
        if ( revolutions == 0 )
        {
            REQUIRE( found == one.size() );
        }
        else
        {
            REQUIRE( found > 100 );
            REQUIRE( found < one.size() );
        }
    }
    // No problems, no solutions.
    REQUIRE( dyn::lambert_rows( {}, {}, {}, mu ).empty() );
}

TEST_CASE( "What Lambert's problem refuses (spec 0042 section 4.4)", "[lambert]" )
{
    const Vec3d r1{ 7000.0, 0.0, 0.0 };
    const Vec3d r2{ 0.0, 9000.0, 0.0 };
    const auto refused = []( const auto& got, const std::string& part )
    {
        REQUIRE( !got );
        INFO( got.error().message );
        REQUIRE( got.error().message.contains( part ) );
    };
    refused( dyn::lambert( r1, Vec3d{ 9000.0, 0.0, 0.0 }, 3000.0, 398600.0 ), "along one line" );
    refused( dyn::lambert( r1, Vec3d{ -9000.0, 0.0, 0.0 }, 3000.0, 398600.0 ), "along one line" );
    refused( dyn::lambert( r1, r2, -1.0, 398600.0 ), "must be positive" );
    refused( dyn::lambert( r1, r2, 3000.0, 0.0 ), "must be positive" );
    refused( dyn::lambert( Vec3d{ Vec3d::Zero() }, r2, 3000.0, 398600.0 ), "away from the body's centre" );
    // Among many, a refused problem has no solution.
    const std::vector< Vec3d > from{ r1, r1 };
    const std::vector< Vec3d > to{ Vec3d{ 9000.0, 0.0, 0.0 }, r2 };
    const std::vector< double > times{ 3000.0, 3000.0 };
    const auto found = dyn::lambert_rows( from, to, times, 398600.0 );
    REQUIRE( !found[0] );
    REQUIRE( found[1] );
}

} // namespace
} // namespace lunorbit_unity_id
