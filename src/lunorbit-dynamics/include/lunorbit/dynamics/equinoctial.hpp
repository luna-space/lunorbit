// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Modified equinoctial elements and Gauss's equations for them (spec 0028 (5) to (7), (10)), tier K: the set
// ( p, f, g, h, k, L ) of Walker et al. (1985; p the semi-latus rectum, f + i g = e exp( i ( omega + Omega ) ),
// h + i k = tan( i / 2 ) exp( i Omega ), L the true longitude), prograde: singular only at i = 180 degrees. Generic
// over the scalar type and branch-free on data values (ADR-0005); dual numbers run through.
#include <array>

#include "lunorbit/config.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/real.hpp"
#include "lunorbit/math/vector_ops.hpp"

namespace lunorbit::dynamics
{

template< math::Real T >
struct Equinoctial
{
    T p{}; // semi-latus rectum, the state's unit of length
    T f{}; // e cos( omega + Omega )
    T g{}; // e sin( omega + Omega )
    T h{}; // tan( i / 2 ) cos( Omega )
    T k{}; // tan( i / 2 ) sin( Omega )
    T L{}; // true longitude Omega + omega + nu [rad]
};

// Spec 0028 (7): the rates of the six elements for an acceleration a in the orbit's radial, along-track and
// cross-track axes, d/dt = A + B a: `b[j]` is the row of element j (p, f, g, h, k, L), `l_rate` the Keplerian rate
// of L (A's only entry).
template< math::Real T >
struct GaussEquations
{
    std::array< Vec3< T >, 6 > b;
    T l_rate;
};

namespace detail::equinoctial_impl
{

// The equinoctial frame's first two axes in the state's frame: f along the line of the elements' origin, g a
// quarter turn on in the orbit's plane (s2 = 1 + h^2 + k^2).
template< math::Real T >
struct Axes
{
    Vec3< T > f;
    Vec3< T > g;
};

template< math::Real T >
[[nodiscard]] LUNORBIT_HD Axes< T > axes( const T& h, const T& k ) noexcept
{
    const T s2 = 1.0 + h * h + k * k;
    return Axes< T >{ .f = Vec3< T >{ ( 1.0 - k * k + h * h ) / s2, 2.0 * h * k / s2, -2.0 * k / s2 },
                      .g = Vec3< T >{ 2.0 * h * k / s2, ( 1.0 + k * k - h * h ) / s2, 2.0 * h / s2 } };
}

} // namespace detail::equinoctial_impl

// Spec 0028 (5): the elements of the state ( r, v ) for the gravitational parameter mu.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD Equinoctial< T > equinoctial( const Vec3< T >& r, const Vec3< T >& v, double mu ) noexcept
{
    const Vec3< T > hv = cross( r, v );
    const T hn = norm( hv );
    // The orbit's normal ( sin i sin Omega, -sin i cos Omega, cos i ) gives h and k with tan( i / 2 ) =
    // sin i / ( 1 + cos i ).
    const T h = -hv[1] / ( hn + hv[2] );
    const T k = hv[0] / ( hn + hv[2] );
    const auto ax = detail::equinoctial_impl::axes( h, k );
    // The eccentricity vector ( v x h ) / mu - r / |r|.
    const Vec3< T > vxh = cross( v, hv );
    const T rn = norm( r );
    Vec3< T > e;
    for ( int c = 0; c < 3; ++c )
    {
        e[c] = vxh[c] / mu - r[c] / rn;
    }
    return Equinoctial< T >{ .p = hn * hn / mu,
                             .f = dot( e, ax.f ),
                             .g = dot( e, ax.g ),
                             .h = h,
                             .k = k,
                             .L = atan2( dot( r, ax.g ), dot( r, ax.f ) ) };
}

template< math::Real T >
[[nodiscard]] LUNORBIT_HD Equinoctial< T > equinoctial( const Vec6< T >& x, double mu ) noexcept
{
    return equinoctial( Vec3< T >{ x[0], x[1], x[2] }, Vec3< T >{ x[3], x[4], x[5] }, mu );
}

// The state of the elements: r = p / w ( cos L f + sin L g ), v = sqrt( mu / p ) ( -( g + sin L ) f + ( f + cos L ) g )
// with w = 1 + f cos L + g sin L (the axes f, g of the equinoctial frame).
template< math::Real T >
[[nodiscard]] LUNORBIT_HD Vec6< T > state( const Equinoctial< T >& el, double mu ) noexcept
{
    const auto ax = detail::equinoctial_impl::axes( el.h, el.k );
    const T cl = cos( el.L );
    const T sl = sin( el.L );
    const T radius = el.p / ( 1.0 + el.f * cl + el.g * sl );
    const T speed = sqrt( mu / el.p );
    Vec6< T > x;
    for ( int c = 0; c < 3; ++c )
    {
        x[c] = radius * ( cl * ax.f[c] + sl * ax.g[c] );
        x[c + 3] = speed * ( ( el.f + cl ) * ax.g[c] - ( el.g + sl ) * ax.f[c] );
    }
    return x;
}

// Spec 0028 (6), (7): Gauss's equations for the set (Walker, Ireland and Owens 1985).
template< math::Real T >
[[nodiscard]] LUNORBIT_HD GaussEquations< T > gauss_equations( const Equinoctial< T >& el, double mu ) noexcept
{
    const T cl = cos( el.L );
    const T sl = sin( el.L );
    const T w = 1.0 + el.f * cl + el.g * sl;
    const T s2 = 1.0 + el.h * el.h + el.k * el.k;
    const T q = sqrt( el.p / mu );
    const T z = el.h * sl - el.k * cl;
    const T zero{ 0.0 };
    GaussEquations< T > out{};
    out.b[0] = Vec3< T >{ zero, 2.0 * el.p * q / w, zero };
    out.b[1] = Vec3< T >{ q * sl, q * ( ( w + 1.0 ) * cl + el.f ) / w, -q * el.g * z / w };
    out.b[2] = Vec3< T >{ -q * cl, q * ( ( w + 1.0 ) * sl + el.g ) / w, q * el.f * z / w };
    out.b[3] = Vec3< T >{ zero, zero, q * s2 * cl / ( 2.0 * w ) };
    out.b[4] = Vec3< T >{ zero, zero, q * s2 * sl / ( 2.0 * w ) };
    out.b[5] = Vec3< T >{ zero, zero, q * z / w };
    out.l_rate = sqrt( mu * el.p ) * ( w / el.p ) * ( w / el.p );
    return out;
}

// Spec 0028 (10): the true longitude L at the eccentric longitude F of the orbit ( a, f, g ), from the position in the
// equinoctial frame X = a ( ( 1 - g^2 b ) cos F + f g b sin F - f ), Y = a ( ( 1 - f^2 b ) sin F + f g b cos F - g ),
// b = 1 / ( 1 + sqrt( 1 - f^2 - g^2 ) ) (a drops out of the angle).
template< math::Real T >
[[nodiscard]] LUNORBIT_HD T true_longitude( const T& f, const T& g, const T& eccentric_longitude ) noexcept
{
    const T b = 1.0 / ( 1.0 + sqrt( 1.0 - f * f - g * g ) );
    const T cf = cos( eccentric_longitude );
    const T sf = sin( eccentric_longitude );
    const T x = ( 1.0 - g * g * b ) * cf + f * g * b * sf - f;
    const T y = ( 1.0 - f * f * b ) * sf + f * g * b * cf - g;
    return atan2( y, x );
}

} // namespace lunorbit::dynamics
