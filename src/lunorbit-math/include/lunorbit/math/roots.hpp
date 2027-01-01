// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Root bracketing (tier K): Brent's method (Brent 1973, ch. 4) on a bracket [a, b] with f(a), f(b) of opposite
// signs. Each iteration takes inverse quadratic interpolation or a secant step when it stays inside the bracket
// and shrinks it fast enough, and bisection otherwise, so the bracket always shrinks and convergence is
// guaranteed: at most about log2( |b - a| / tol )^2 evaluations, typically a handful for smooth functions.
//
// Used on value parts only (implicit boundaries, spec 0004 (12); event location, spec 0003 (9)): the iteration
// is plain double arithmetic, and derivatives are applied at the converged root.
#include <cmath>
#include <limits>

#include "lunorbit/config.hpp"

namespace lunorbit::math
{

struct BrentResult
{
    double x{ 0.0 };  // best estimate of the root (the bracket end with the smaller |f|)
    double fx{ 0.0 }; // f( x )
    int evaluations{ 0 };
    bool converged{ false }; // false: non-finite f, no sign change, or max_evaluations reached
};

namespace detail
{

// The interpolation step of Brent's method from b (secant through a, b, or inverse quadratic interpolation
// through a, b, c), or 0 when bisection must be used instead: the step must stay well inside the bracket and be
// less than half the step before last (step_prev).
[[nodiscard]] LUNORBIT_HD inline double brent_interpolation(
    double a, double b, double c, double fa, double fb, double fc, double mid, double tol, double step_prev ) noexcept
{
    double p = 0.0;
    double q = 0.0;
    const double sb = fb / fa;
    if ( a == c )
    {
        p = 2.0 * mid * sb;
        q = 1.0 - sb;
    }
    else
    {
        const double qa = fa / fc;
        const double rb = fb / fc;
        p = sb * ( 2.0 * mid * qa * ( qa - rb ) - ( b - a ) * ( rb - 1.0 ) );
        q = ( qa - 1.0 ) * ( rb - 1.0 ) * ( sb - 1.0 );
    }
    if ( p > 0.0 )
    {
        q = -q;
    }
    else
    {
        p = -p;
    }
    if ( 2.0 * p < 3.0 * mid * q - std::fabs( tol * q ) && p < std::fabs( 0.5 * step_prev * q ) )
    {
        return p / q;
    }
    return 0.0;
}

// Brent's bracket: the root lies between b and c, b is the best estimate (|f( b )| <= |f( c )|), a is the previous
// b; step and step_prev are the last two steps.
struct BrentBracket
{
    double a{ 0.0 };
    double b{ 0.0 };
    double c{ 0.0 };
    double fa{ 0.0 };
    double fb{ 0.0 };
    double fc{ 0.0 };
    double step{ 0.0 };
    double step_prev{ 0.0 };
};

// Restores the invariants after b moved: c on the other side of the root from b, |f( b )| <= |f( c )|.
LUNORBIT_HD inline void brent_restore( BrentBracket& k ) noexcept
{
    if ( ( k.fb > 0.0 ) == ( k.fc > 0.0 ) )
    {
        k.c = k.a; // the sign change is now between a and b
        k.fc = k.fa;
        k.step = k.b - k.a;
        k.step_prev = k.step;
    }
    if ( std::fabs( k.fc ) < std::fabs( k.fb ) )
    {
        k.a = k.b; // keep the smaller residual in b
        k.b = k.c;
        k.c = k.a;
        k.fa = k.fb;
        k.fb = k.fc;
        k.fc = k.fa;
    }
}

} // namespace detail

// Root of fn in [a, b], given fa = fn( a ) and fb = fn( b ) with fa * fb <= 0. Converged when the bracket around
// x is at most 2 eps |x| + xtol wide (xtol >= 0) or f( x ) == 0. fn( double ) -> double; a non-finite value
// stops the search (converged == false), so fn can report its own failure by returning NaN.
template< class Fn >
[[nodiscard]] LUNORBIT_HD BrentResult
brent_root( const Fn& fn, double a, double b, double fa, double fb, double xtol, int max_evaluations ) noexcept
{
    BrentResult r{};
    if ( fa == 0.0 || fb == 0.0 )
    {
        r.x = fa == 0.0 ? a : b;
        r.converged = true;
        return r;
    }
    if ( !std::isfinite( fa ) || !std::isfinite( fb ) || ( fa > 0.0 ) == ( fb > 0.0 ) )
    {
        r.x = b;
        r.fx = fb;
        return r;
    }

    constexpr double eps = std::numeric_limits< double >::epsilon();
    detail::BrentBracket k{ .a = a, .b = b, .c = a, .fa = fa, .fb = fb, .fc = fa, .step = b - a, .step_prev = b - a };
    for ( int it = 0; it < max_evaluations; ++it )
    {
        detail::brent_restore( k );
        const double tol = 2.0 * eps * std::fabs( k.b ) + 0.5 * xtol;
        const double mid = 0.5 * ( k.c - k.b ); // bisection step from b
        if ( std::fabs( mid ) <= tol || k.fb == 0.0 )
        {
            r.x = k.b;
            r.fx = k.fb;
            r.converged = true;
            return r;
        }

        // Interpolate when the last steps were not too small and the residual decreased; otherwise bisect.
        double interpolated = 0.0;
        if ( std::fabs( k.step_prev ) >= tol && std::fabs( k.fa ) > std::fabs( k.fb ) )
        {
            interpolated = detail::brent_interpolation( k.a, k.b, k.c, k.fa, k.fb, k.fc, mid, tol, k.step_prev );
        }
        if ( interpolated != 0.0 )
        {
            k.step_prev = k.step;
            k.step = interpolated;
        }
        else
        {
            k.step = mid;
            k.step_prev = mid;
        }

        k.a = k.b;
        k.fa = k.fb;
        // At least tol towards the root.
        double move = k.step;
        if ( std::fabs( k.step ) <= tol )
        {
            move = mid > 0.0 ? tol : -tol;
        }
        k.b = k.b + move;
        k.fb = fn( k.b );
        ++r.evaluations;
        if ( !std::isfinite( k.fb ) )
        {
            r.x = k.b;
            r.fx = k.fb;
            return r;
        }
    }
    r.x = k.b;
    r.fx = k.fb;
    return r;
}

} // namespace lunorbit::math
