// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Compiled once (ADR-0033): the definitions declared in lunorbit/dynamics/host/lambert.hpp.
#include "lunorbit/dynamics/host/lambert.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <format>
#include <limits>
#include <numbers>
#include <string>
#include <thread>
#include <utility>

#include "lunorbit/math/vector_ops.hpp"

namespace lunorbit::dynamics
{

namespace
{

constexpr double pi = std::numbers::pi;

[[nodiscard]] std::unexpected< Error > refused( std::string message )
{
    return std::unexpected{ Error{ .component = "dynamics.lambert", .message = std::move( message ) } };
}

// 2F1( a, b, c; z ) by its series (|z| < 1): Battin's time near the parabola is in 2F1( 3, 1, 5/2; z ), its slope
// in 2F1( 4, 2, 7/2; z ).
[[nodiscard]] double hypergeometric( double a, double b, double c, double z ) noexcept
{
    if ( z >= 1.0 )
    {
        return std::numeric_limits< double >::infinity();
    }
    double total = 1.0;
    double term = 1.0;
    for ( int n = 0; n < 10000; ++n )
    {
        term *= ( a + n ) * ( b + n ) / ( c + n ) * z / ( n + 1.0 );
        total += term;
        if ( std::abs( term ) <= 1e-17 * std::abs( total ) )
        {
            break;
        }
    }
    return total;
}

// The non-dimensional time of flight T( x ) (Izzo's (18) in Lagrange's form; Battin's series within 0.05 of x = 1,
// where Lagrange's differences lose their digits: against mpmath each is good to 1e-15 of T on its side, and to
// 1e-13 where lambda nears 1, the two positions nearly one). 1 - x^2 is the product ( 1 - x )( 1 + x ), exact in
// its first factor near x = 1.
[[nodiscard]] double time_of( double x, double lam, int revolutions ) noexcept
{
    const double w = ( 1.0 - x ) * ( 1.0 + x );
    if ( std::abs( x - 1.0 ) < 0.05 )
    {
        const double y = std::sqrt( 1.0 - lam * lam * w );
        const double eta = y - lam * x;
        const double s1 = 0.5 * ( 1.0 - lam - x * eta );
        const double q = 4.0 / 3.0 * hypergeometric( 3.0, 1.0, 2.5, s1 );
        const double direct = ( eta * eta * eta * q + 4.0 * lam * eta ) / 2.0;
        return revolutions == 0 ? direct : direct + revolutions * pi / ( w * std::sqrt( w ) );
    }
    const double a = 1.0 / w;
    if ( a > 0.0 )
    {
        const double alpha = 2.0 * std::acos( x );
        double beta = 2.0 * std::asin( std::sqrt( lam * lam / a ) );
        if ( lam < 0.0 )
        {
            beta = -beta;
        }
        return a * std::sqrt( a ) *
               ( ( alpha - std::sin( alpha ) ) - ( beta - std::sin( beta ) ) + 2.0 * pi * revolutions ) / 2.0;
    }
    const double alpha = 2.0 * std::acosh( x );
    double beta = 2.0 * std::asinh( std::sqrt( -lam * lam / a ) );
    if ( lam < 0.0 )
    {
        beta = -beta;
    }
    return -a * std::sqrt( -a ) * ( ( beta - std::sinh( beta ) ) - ( alpha - std::sinh( alpha ) ) ) / 2.0;
}

struct Derivatives
{
    double d1;
    double d2;
    double d3;
};

// dT/dx, d2T/dx2, d3T/dx3 (Izzo's (22)).
[[nodiscard]] Derivatives derivatives( double x, double t, double lam ) noexcept
{
    const double w = ( 1.0 - x ) * ( 1.0 + x );
    const double y = std::sqrt( 1.0 - lam * lam * w );
    const double l2 = lam * lam;
    const double l3 = l2 * lam;
    const double d1 = ( 3.0 * t * x - 2.0 + 2.0 * l3 * x / y ) / w;
    const double d2 = ( 3.0 * t + 5.0 * x * d1 + 2.0 * ( 1.0 - l2 ) * l3 / ( y * y * y ) ) / w;
    const double d3 = ( 7.0 * x * d2 + 8.0 * d1 - 6.0 * ( 1.0 - l2 ) * l2 * l3 * x / ( y * y * y * y * y ) ) / w;
    return Derivatives{ .d1 = d1, .d2 = d2, .d3 = d3 };
}

// dT/dx of the direct solution from Battin's series itself: at the parabola (22)'s quotients by 1 - x^2 are 0 / 0.
// With eta = y - lambda x and S1 = ( 1 - lambda - x eta ) / 2 of T = ( eta^3 Q( S1 ) + 4 lambda eta ) / 2:
// d eta / dx = -lambda eta / y, dS1 / dx = -eta^2 / ( 2 y ), and d/dz 2F1( 3, 1, 5/2; z ) = 6/5 2F1( 4, 2, 7/2; z ).
[[nodiscard]] double series_slope( double x, double lam ) noexcept
{
    const double y = std::sqrt( 1.0 - lam * lam * ( 1.0 - x ) * ( 1.0 + x ) );
    const double eta = y - lam * x;
    const double s1 = 0.5 * ( 1.0 - lam - x * eta );
    const double q = 4.0 / 3.0 * hypergeometric( 3.0, 1.0, 2.5, s1 );
    const double dq = 4.0 / 3.0 * 1.2 * hypergeometric( 4.0, 2.0, 3.5, s1 );
    const double deta = -lam * eta / y;
    const double ds1 = -eta * eta / ( 2.0 * y );
    return ( 3.0 * eta * eta * deta * q + eta * eta * eta * dq * ds1 + 4.0 * lam * deta ) / 2.0;
}

// The step of an iteration from x, where T( x ) is `tx` and off the time asked by f: Householder's of (22)'s three
// derivatives; for the direct solution within 1e-4 of the parabola in 1 - x^2, where the second and the third have
// no digits left, Newton's on the series' slope.
[[nodiscard]] double iteration_step( double x, double tx, double f, double lam, int revolutions ) noexcept
{
    if ( revolutions == 0 && std::abs( ( 1.0 - x ) * ( 1.0 + x ) ) < 1e-4 )
    {
        return f / series_slope( x, lam );
    }
    const Derivatives d = derivatives( x, tx, lam );
    return f * ( d.d1 * d.d1 - f * d.d2 / 2.0 ) / ( d.d1 * ( d.d1 * d.d1 - f * d.d2 ) + d.d3 * f * f / 6.0 );
}

struct Root
{
    double x;
    int iterations;
};

// The interval a root is in: T falls across it (the direct solution, a pair's low path) or rises (its high path);
// the iterations bring its ends in.
struct Interval
{
    double low;
    double high;
    bool falling;
};

// Householder's iterations on T( x ) = t from x0 (Newton's at the parabola: iteration_step), kept inside the
// root's interval: a step that leaves it, or is not a number, is replaced by the interval's middle (twice as far
// out where no upper end is known yet). They end
// at a step below the tolerance, at T's own rounding (a step no shorter than a short one before it) or at an
// interval as short; none where they do not end.
[[nodiscard]] std::optional< Root > householder(
    double t, double x0, double lam, int revolutions, Interval in, const LambertOptions& options ) noexcept
{
    double x = x0;
    double before = std::numeric_limits< double >::infinity();
    for ( int k = 1; k <= options.max_iterations; ++k )
    {
        const double tx = time_of( x, lam, revolutions );
        const double f = tx - t;
        if ( ( f > 0.0 ) == in.falling )
        {
            in.low = x;
        }
        else
        {
            in.high = x;
        }
        const double step = iteration_step( x, tx, f, lam, revolutions );
        const double size = std::max( 1.0, std::abs( x ) );
        if ( std::isfinite( step ) && std::abs( step ) < options.tolerance * size )
        {
            return Root{ .x = x - step, .iterations = k };
        }
        if ( std::isfinite( step ) && std::abs( step ) >= before && before < 1e-8 * size )
        {
            return Root{ .x = x, .iterations = k };
        }
        double next = x - step;
        if ( !std::isfinite( next ) || next <= in.low || next >= in.high )
        {
            next = std::isfinite( in.high ) ? 0.5 * ( in.low + in.high ) : in.low + std::max( 1.0, std::abs( in.low ) );
            if ( in.high - in.low < options.tolerance * size )
            {
                return Root{ .x = next, .iterations = k };
            }
        }
        before = std::abs( next - x );
        x = next;
    }
    return std::nullopt;
}

struct Minimum
{
    double x;
    double t;
};

// The least T of `revolutions` full revolutions and its x: dT/dx = 0 by Halley's iterations from x = 0, a step
// halved until it stays within ( -1, 1 ).
[[nodiscard]] Minimum minimum_time( double lam, int revolutions ) noexcept
{
    double x = 0.0;
    double t = time_of( 0.0, lam, revolutions );
    for ( int k = 0; k < 30; ++k )
    {
        const Derivatives d = derivatives( x, t, lam );
        if ( d.d1 == 0.0 )
        {
            break;
        }
        double step = 2.0 * d.d1 * d.d2 / ( 2.0 * d.d2 * d.d2 - d.d1 * d.d3 );
        if ( !std::isfinite( step ) )
        {
            break;
        }
        while ( std::abs( x - step ) >= 1.0 )
        {
            step /= 2.0;
        }
        x -= step;
        t = time_of( x, lam, revolutions );
        if ( std::abs( step ) < 1e-13 )
        {
            break;
        }
    }
    return Minimum{ .x = x, .t = t };
}

// The problem's geometry: the unit vectors along r1 and r2 and across them in the transfer's plane, lambda, and the
// non-dimensional time.
struct Geometry
{
    Vec3d i1;
    Vec3d i2;
    Vec3d t1;
    Vec3d t2;
    double n1;
    double n2;
    double chord;
    double semi_perimeter;
    double lam;
    double t;
};

[[nodiscard]] std::expected< Geometry, Error > geometry(
    const Vec3d& r1, const Vec3d& r2, double tof, double mu, bool prograde )
{
    if ( !( tof > 0.0 ) || !( mu > 0.0 ) )
    {
        return refused( std::format( "the time of flight ({} s) and mu ({} km^3/s^2) must be positive", tof, mu ) );
    }
    Geometry g{};
    g.chord = norm( Vec3d{ r2 - r1 } );
    g.n1 = norm( r1 );
    g.n2 = norm( r2 );
    if ( !( g.n1 > 0.0 ) || !( g.n2 > 0.0 ) )
    {
        return refused( "r1 and r2 must be positions away from the body's centre" );
    }
    g.semi_perimeter = ( g.chord + g.n1 + g.n2 ) / 2.0;
    g.i1 = r1 / g.n1;
    g.i2 = r2 / g.n2;
    const Vec3d h = cross( g.i1, g.i2 );
    const double hn = norm( h );
    if ( !( hn > 0.0 ) )
    {
        return refused( "r1 and r2 are along one line: the transfer's plane is not defined" );
    }
    const Vec3d ih = h / hn;
    g.lam = std::sqrt( std::max( 0.0, 1.0 - g.chord / g.semi_perimeter ) );
    if ( ih[2] < 0.0 )
    {
        g.lam = -g.lam;
        g.t1 = cross( g.i1, ih );
        g.t2 = cross( g.i2, ih );
    }
    else
    {
        g.t1 = cross( ih, g.i1 );
        g.t2 = cross( ih, g.i2 );
    }
    if ( !prograde )
    {
        g.lam = -g.lam;
        g.t1 = -g.t1;
        g.t2 = -g.t2;
    }
    const double s = g.semi_perimeter;
    g.t = std::sqrt( 2.0 * mu / ( s * s * s ) ) * tof;
    return g;
}

// The solution of x (the paper's closing equations).
[[nodiscard]] LambertSolution velocities(
    const Geometry& g, double mu, double x, int revolutions, bool low_path, int iterations ) noexcept
{
    const double gamma = std::sqrt( mu * g.semi_perimeter / 2.0 );
    const double rho = ( g.n1 - g.n2 ) / g.chord;
    const double sigma = std::sqrt( std::max( 0.0, 1.0 - rho * rho ) );
    const double y = std::sqrt( 1.0 - g.lam * g.lam + g.lam * g.lam * x * x );
    const double vr1 = gamma * ( ( g.lam * y - x ) - rho * ( g.lam * y + x ) ) / g.n1;
    const double vr2 = -gamma * ( ( g.lam * y - x ) + rho * ( g.lam * y + x ) ) / g.n2;
    const double vt = gamma * sigma * ( y + g.lam * x );
    return LambertSolution{ .v1 = vr1 * g.i1 + vt / g.n1 * g.t1,
                            .v2 = vr2 * g.i2 + vt / g.n2 * g.t2,
                            .revolutions = revolutions,
                            .low_path = low_path,
                            .iterations = iterations };
}

// Izzo's first guess of the direct solution.
[[nodiscard]] double direct_guess( double t, double lam ) noexcept
{
    const double t00 = std::acos( lam ) + lam * std::sqrt( 1.0 - lam * lam );
    const double t1 = 2.0 / 3.0 * ( 1.0 - lam * lam * lam );
    if ( t >= t00 )
    {
        return std::pow( t00 / t, 2.0 / 3.0 ) - 1.0;
    }
    if ( t < t1 )
    {
        return 2.5 * t1 / t * ( t1 - t ) / ( 1.0 - lam * lam * lam * lam * lam ) + 1.0;
    }
    // Between the two: 1 + x a power of T through ( T00, 1 ) and ( T1, 2 ).
    return std::pow( t / t00, std::numbers::ln2 / std::log( t1 / t00 ) ) - 1.0;
}

// The first guesses of the pair with m revolutions: the low path's, the high path's.
[[nodiscard]] std::pair< double, double > pair_guesses( double t, int m ) noexcept
{
    const double a = std::pow( ( m * pi + pi ) / ( 8.0 * t ), 2.0 / 3.0 );
    const double b = std::pow( ( 8.0 * t ) / ( m * pi ), 2.0 / 3.0 );
    return { ( a - 1.0 ) / ( a + 1.0 ), ( b - 1.0 ) / ( b + 1.0 ) };
}

// The direct solution's interval: x beyond -1, T falling.
constexpr Interval direct_interval{ .low = -1.0, .high = std::numeric_limits< double >::infinity(), .falling = true };

// One of the pair with m revolutions: the low path's root below the least time's x, the high path's above it.
[[nodiscard]] std::optional< Root > pair_root(
    double t, double lam, int m, const Minimum& least, bool low_path, const LambertOptions& options ) noexcept
{
    const auto [low, high] = pair_guesses( t, m );
    if ( low_path )
    {
        const Interval in{ .low = -1.0, .high = least.x, .falling = true };
        return householder( t, std::min( low, least.x ), lam, m, in, options );
    }
    const Interval in{ .low = least.x, .high = 1.0, .falling = false };
    return householder( t, std::max( high, least.x ), lam, m, in, options );
}

[[nodiscard]] std::unexpected< Error > no_convergence( const LambertOptions& options )
{
    return refused( std::format( "no convergence in {} iterations", options.max_iterations ) );
}

} // namespace

std::expected< std::vector< LambertSolution >, Error > lambert(
    const Vec3d& r1, const Vec3d& r2, double tof, double mu, const LambertOptions& options )
{
    const auto g = geometry( r1, r2, tof, mu, options.prograde );
    if ( !g )
    {
        return std::unexpected{ g.error() };
    }
    std::vector< LambertSolution > out;
    const auto direct = householder( g->t, direct_guess( g->t, g->lam ), g->lam, 0, direct_interval, options );
    if ( !direct )
    {
        return no_convergence( options );
    }
    out.push_back( velocities( *g, mu, direct->x, 0, true, direct->iterations ) );
    for ( int m = 1; m <= options.revolutions; ++m )
    {
        const Minimum least = minimum_time( g->lam, m );
        if ( g->t < least.t )
        {
            break;
        }
        const auto left = pair_root( g->t, g->lam, m, least, true, options );
        const auto right = pair_root( g->t, g->lam, m, least, false, options );
        if ( !left || !right )
        {
            return no_convergence( options );
        }
        out.push_back( velocities( *g, mu, left->x, m, true, left->iterations ) );
        out.push_back( velocities( *g, mu, right->x, m, false, right->iterations ) );
    }
    return out;
}

namespace
{

// One problem's chosen solution; none where it has none.
[[nodiscard]] std::optional< LambertSolution > chosen(
    const Vec3d& r1, const Vec3d& r2, double tof, double mu, const LambertChoice& choice )
{
    const LambertOptions options{ .revolutions = choice.revolutions, .prograde = choice.prograde };
    const auto g = geometry( r1, r2, tof, mu, choice.prograde );
    if ( !g )
    {
        return std::nullopt;
    }
    const int m = choice.revolutions;
    if ( m == 0 )
    {
        const auto direct = householder( g->t, direct_guess( g->t, g->lam ), g->lam, 0, direct_interval, options );
        return direct ? std::optional{ velocities( *g, mu, direct->x, 0, true, direct->iterations ) } : std::nullopt;
    }
    if ( m < 0 )
    {
        return std::nullopt;
    }
    const Minimum least = minimum_time( g->lam, m );
    if ( g->t < least.t )
    {
        return std::nullopt;
    }
    const auto root = pair_root( g->t, g->lam, m, least, choice.low_path, options );
    return root ? std::optional{ velocities( *g, mu, root->x, m, choice.low_path, root->iterations ) } : std::nullopt;
}

} // namespace

std::vector< std::optional< LambertSolution > > lambert_rows(
    std::span< const Vec3d > r1, std::span< const Vec3d > r2, std::span< const double > tof, double mu,
    const LambertChoice& choice, unsigned threads )
{
    const std::size_t n = std::min( { r1.size(), r2.size(), tof.size() } );
    std::vector< std::optional< LambertSolution > > out( n );
    std::atomic< std::size_t > next{ 0 };
    const auto work = [&]
    {
        // Blocks of problems, each its own: the same bits on any number of threads.
        constexpr std::size_t block = 256;
        for ( std::size_t first = next.fetch_add( block ); first < n; first = next.fetch_add( block ) )
        {
            for ( std::size_t k = first; k < std::min( n, first + block ); ++k )
            {
                out[k] = chosen( r1[k], r2[k], tof[k], mu, choice );
            }
        }
    };
    const std::size_t workers = std::min< std::size_t >( std::max( 1U, threads ), ( n + 255 ) / 256 );
    std::vector< std::jthread > pool;
    for ( std::size_t w = 1; w < workers; ++w )
    {
        pool.emplace_back( work );
    }
    work();
    return out;
}

} // namespace lunorbit::dynamics
