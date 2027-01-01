// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Lambert's problem on random geometries and times (spec 0042 section 4.4): every problem must have its solutions,
// and each solution, flown from r1 for the time by Kepler's equation in universal variables in quadruple precision,
// must arrive at r2. The miss is given as the relative error of v1 that moves the end as far (the end's partials
// to v1 by differences), so that what the solver lost is seen apart from what the orbit amplifies. One problem in
// five has its positions nearly along one line, either way round: there the transfer's plane keeps fewer digits
// than the positions have, and those are counted apart. Run by hand on the release preset (GCC: the check is in
// std::float128_t):
//
//     build/release/bench/lunorbit_lambert_stress [problems = 30000] [seed = 12345]
//
// It ends with 1 where a problem was refused, a velocity is not a number, or a solution of positions apart misses by
// more than 1e-10 of v1.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <optional>
#include <print>
#include <random>
#include <stdfloat>
#include <vector>

#include "lunorbit/dynamics/host/lambert.hpp"

namespace
{

using lunorbit::Vec3d;
using Real = std::float128_t;
using Real3 = std::array< Real, 3 >;

struct Stumpff
{
    Real c;
    Real s;
};

// The Stumpff functions C( z ) and S( z ), by their series near zero.
[[nodiscard]] Stumpff stumpff( Real z )
{
    if ( z > Real( 1e-6 ) )
    {
        const Real q = std::sqrt( z );
        return Stumpff{ .c = ( Real( 1.0 ) - std::cos( q ) ) / z, .s = ( q - std::sin( q ) ) / ( q * q * q ) };
    }
    if ( z < Real( -1e-6 ) )
    {
        const Real q = std::sqrt( -z );
        return Stumpff{ .c = ( std::cosh( q ) - Real( 1.0 ) ) / -z, .s = ( std::sinh( q ) - q ) / ( q * q * q ) };
    }
    return Stumpff{ .c = Real( 0.5 ) - z / Real( 24.0 ) + z * z / Real( 720.0 ),
                    .s = Real( 1.0 ) / Real( 6.0 ) - z / Real( 120.0 ) + z * z / Real( 5040.0 ) };
}

// The position after `dt` from ( r0, v0 ) about a body of gm `mu`: the universal anomaly by bisection on its time,
// which rises with it; none where no anomaly is found.
[[nodiscard]] std::optional< Real3 > kepler( const Vec3d& r0, const Vec3d& v0, double dt, double mu )
{
    const Real3 r{ Real( r0[0] ), Real( r0[1] ), Real( r0[2] ) };
    const Real3 v{ Real( v0[0] ), Real( v0[1] ), Real( v0[2] ) };
    const Real gm = Real( mu );
    const Real t = Real( dt );
    const Real rn = std::sqrt( r[0] * r[0] + r[1] * r[1] + r[2] * r[2] );
    const Real v2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
    const Real rv = r[0] * v[0] + r[1] * v[1] + r[2] * v[2];
    const Real alpha = Real( 2.0 ) / rn - v2 / gm;
    const Real root = std::sqrt( gm );
    const auto time = [&]( Real chi )
    {
        const Stumpff f = stumpff( alpha * chi * chi );
        return ( rv / root * chi * chi * f.c + ( Real( 1.0 ) - alpha * rn ) * chi * chi * chi * f.s + rn * chi ) / root;
    };
    Real low = Real( 0.0 );
    Real high = Real( 1.0 );
    for ( int doubled = 0; time( high ) < t; ++doubled )
    {
        if ( doubled > 4000 )
        {
            return std::nullopt;
        }
        high *= Real( 2.0 );
    }
    for ( int k = 0; k < 125; ++k )
    {
        const Real middle = Real( 0.5 ) * ( low + high );
        ( time( middle ) < t ? low : high ) = middle;
    }
    const Real chi = Real( 0.5 ) * ( low + high );
    const Stumpff f = stumpff( alpha * chi * chi );
    const Real lagrange_f = Real( 1.0 ) - chi * chi / rn * f.c;
    const Real lagrange_g = t - chi * chi * chi / root * f.s;
    return Real3{ lagrange_f * r[0] + lagrange_g * v[0], lagrange_f * r[1] + lagrange_g * v[1],
                  lagrange_f * r[2] + lagrange_g * v[2] };
}

[[nodiscard]] double distance( const Real3& a, const Real3& b )
{
    Real sum = Real( 0.0 );
    for ( std::size_t i = 0; i < 3; ++i )
    {
        sum += ( a[i] - b[i] ) * ( a[i] - b[i] );
    }
    return static_cast< double >( std::sqrt( sum ) );
}

// The relative error of v1 that moves the end from r2 as far as the solution misses it by; none where the check
// itself fails.
[[nodiscard]] std::optional< double > velocity_error(
    const Vec3d& r1, const Vec3d& v1, const Vec3d& r2, double tof, double mu )
{
    const auto end = kepler( r1, v1, tof, mu );
    if ( !end )
    {
        return std::nullopt;
    }
    constexpr double change = 1e-12;
    double moved = 0.0;
    for ( Eigen::Index axis = 0; axis < 3; ++axis )
    {
        Vec3d v = v1;
        v[axis] += change * v1.norm();
        if ( const auto other = kepler( r1, v, tof, mu ) )
        {
            moved = std::max( moved, distance( *other, *end ) );
        }
    }
    const double miss = distance( *end, Real3{ Real( r2[0] ), Real( r2[1] ), Real( r2[2] ) } );
    return moved > 0.0 ? std::optional{ miss / moved * change } : std::nullopt;
}

[[nodiscard]] double at( const std::vector< double >& sorted, double share )
{
    return sorted.empty() ? 0.0
                          : sorted[static_cast< std::size_t >( share * static_cast< double >( sorted.size() - 1 ) )];
}

} // namespace

int main( int argc, char** argv )
{
    const int problems = argc > 1 ? static_cast< int >( std::strtol( argv[1], nullptr, 10 ) ) : 30000;
    const std::uint64_t seed = argc > 2 ? std::strtoull( argv[2], nullptr, 10 ) : 12345;
    std::mt19937_64 generator{ seed };
    std::normal_distribution< double > normal;
    std::uniform_real_distribution< double > uniform{ 0.0, 1.0 };
    const auto direction = [&] { return Vec3d{ normal( generator ), normal( generator ), normal( generator ) }; };
    const double mu = 398600.4418;
    int refused = 0;
    int not_finite = 0;
    int unchecked = 0;
    int most = 0;
    long iterations = 0;
    std::array< int, 8 > by_count{};
    std::vector< double > apart;
    std::vector< double > near_line;
    for ( int k = 0; k < problems; ++k )
    {
        // Radii over decades; the time from a thousandth to a thousand times the least-energy transfer's scale.
        const Vec3d r1 = direction() * 8000.0 * std::exp( 2.0 * normal( generator ) );
        Vec3d r2 = direction() * 8000.0 * std::exp( 2.0 * normal( generator ) );
        const bool along = k % 5 == 0;
        if ( along )
        {
            const double side = k % 10 == 0 ? 1.0 : -1.0;
            r2 = side * r1 * ( 0.2 + 3.0 * uniform( generator ) ) +
                 direction() * r1.norm() * std::pow( 10.0, -1.0 - 6.0 * uniform( generator ) );
        }
        const double chord = ( r2 - r1 ).norm();
        const double s = ( chord + r1.norm() + r2.norm() ) / 2.0;
        const double t = std::pow( 10.0, -3.0 + 6.0 * uniform( generator ) );
        const double tof = t / std::sqrt( 2.0 * mu / ( s * s * s ) );
        const auto solutions = lunorbit::dynamics::lambert(
            r1, r2, tof, mu, lunorbit::dynamics::LambertOptions{ .revolutions = 3, .prograde = k % 2 == 0 } );
        if ( !solutions )
        {
            ++refused;
            std::println( "refused at T = {}, lambda^2 = {}: {}", t, 1.0 - chord / s, solutions.error().message );
            continue;
        }
        ++by_count[std::min< std::size_t >( solutions->size(), 7 )];
        for ( const lunorbit::dynamics::LambertSolution& solution : *solutions )
        {
            most = std::max( most, solution.iterations );
            iterations += solution.iterations;
            if ( !std::isfinite( solution.v1.norm() ) || !std::isfinite( solution.v2.norm() ) )
            {
                ++not_finite;
                continue;
            }
            const auto error = velocity_error( r1, solution.v1, r2, tof, mu );
            if ( !error )
            {
                ++unchecked;
                continue;
            }
            ( along ? near_line : apart ).push_back( *error );
        }
    }
    std::ranges::sort( apart );
    std::ranges::sort( near_line );
    const std::size_t solved = apart.size() + near_line.size();
    std::println(
        "{} problems: {} refused; {} solutions, {} not finite, {} unchecked; {} iterations at the most, {:.2f} on "
        "average",
        problems, refused, solved + static_cast< std::size_t >( not_finite + unchecked ), not_finite, unchecked, most,
        static_cast< double >( iterations ) / static_cast< double >( std::max< std::size_t >( solved, 1 ) ) );
    std::println(
        "problems with 1, 3, 5 and 7 solutions: {}, {}, {}, {}", by_count[1], by_count[3], by_count[5], by_count[7] );
    std::println(
        "v1's relative error, positions apart ({} solutions): median {:.1e}, 99.9 % {:.1e}, worst {:.1e}", apart.size(),
        at( apart, 0.5 ), at( apart, 0.999 ), at( apart, 1.0 ) );
    std::println(
        "v1's relative error, positions nearly along one line ({}): median {:.1e}, 99.9 % {:.1e}, worst {:.1e}",
        near_line.size(), at( near_line, 0.5 ), at( near_line, 0.999 ), at( near_line, 1.0 ) );
    return refused == 0 && not_finite == 0 && at( apart, 1.0 ) < 1e-10 ? 0 : 1;
}
