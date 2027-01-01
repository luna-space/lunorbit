// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Conics beyond e = 1 (spec 0036 sections 2 and 3), tier K: the state of a conic in its perifocal axes, the asymptote's
// form (1) to (3), and the hyperbola's values at a state: C3, the asymptotes' directions and the B-plane's components.
// Lengths in km, angles in radians, mu in km³/s²; the axes' pole is their z. Generic over the scalar type and
// branch-free on data values (ADR-0005).
#include "lunorbit/config.hpp"
#include "lunorbit/dynamics/elements.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/real.hpp"
#include "lunorbit/math/vector_ops.hpp"
namespace lunorbit::dynamics
{

// The state of the conic of semi-latus rectum p and eccentricity e at the true anomaly nu, its periapsis along P
// (axis_p) and Q (axis_q) a quarter revolution after it (the perifocal axes):
//   r = p / ( 1 + e cos nu ) ( cos nu P + sin nu Q ),   v = sqrt( mu / p ) ( -sin nu P + ( e + cos nu ) Q ).
template< math::Real T >
[[nodiscard]] LUNORBIT_HD Vec6< T > perifocal_state(
    const T& p, const T& e, const T& nu, const Vec3< T >& axis_p, const Vec3< T >& axis_q, double mu ) noexcept
{
    const T c = cos( nu );
    const T s = sin( nu );
    const T radius = p / ( 1.0 + e * c );
    const T speed = sqrt( mu / p );
    Vec6< T > x;
    for ( int k = 0; k < 3; ++k )
    {
        x[k] = radius * ( c * axis_p[k] + s * axis_q[k] );
        x[k + 3] = speed * ( ( e + c ) * axis_q[k] - s * axis_p[k] );
    }
    return x;
}

// Section 2.1: Keplerian elements with the periapsis radius rp in place of the semi-major axis, p = rp ( 1 + e ), any
// e >= 0 (the parabola included): the periapsis at omega from the node in the orbit's plane.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD Vec6< T > keplerian_periapsis_state(
    const T& rp, const T& e, const T& i, const T& raan, const T& omega, const T& nu, double mu ) noexcept
{
    const auto plane = detail::elements_impl::plane( i, raan );
    const T co = cos( omega );
    const T so = sin( omega );
    Vec3< T > axis_p;
    Vec3< T > axis_q;
    for ( int k = 0; k < 3; ++k )
    {
        axis_p[k] = co * plane.node[k] + so * plane.quarter[k];
        axis_q[k] = co * plane.quarter[k] - so * plane.node[k];
    }
    return perifocal_state( rp * ( 1.0 + e ), e, nu, axis_p, axis_q, mu );
}

namespace detail::conics_impl
{

template< math::Real T >
[[nodiscard]] LUNORBIT_HD Vec3< T > cross3( const Vec3< T >& a, const Vec3< T >& b ) noexcept
{
    return Vec3< T >{ a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0] };
}

template< math::Real T >
[[nodiscard]] LUNORBIT_HD T dot3( const Vec3< T >& a, const Vec3< T >& b ) noexcept
{
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

template< math::Real T >
[[nodiscard]] LUNORBIT_HD Vec3< T > unit3( const Vec3< T >& a ) noexcept
{
    const T n = sqrt( dot3( a, a ) );
    return Vec3< T >{ a[0] / n, a[1] / n, a[2] / n };
}

// The B-plane's axes about the asymptote's direction S, (2): T along S x z, R = S x T.
template< math::Real T >
struct BPlane
{
    Vec3< T > t;
    Vec3< T > r;
};

template< math::Real T >
[[nodiscard]] LUNORBIT_HD BPlane< T > b_plane( const Vec3< T >& s ) noexcept
{
    const Vec3< T > t = unit3( Vec3< T >{ s[1], -s[0], T{ 0.0 } } ); // S x z
    return BPlane< T >{ .t = t, .r = cross3( s, t ) };
}

} // namespace detail::conics_impl

// Section 2.2 (1) to (3): the state of the hyperbola given by its asymptote's form, in the axes of the direction's
// angles: the periapsis radius rp, v_infinity, the asymptote's right ascension and declination (the velocity's
// direction at infinity, before the periapsis where `incoming`, after it otherwise), the angle theta of B from T
// towards R, and the true anomaly nu.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD Vec6< T > asymptote_state(
    const T& rp, const T& v_infinity, const T& right_ascension, const T& declination, const T& theta, const T& nu,
    bool incoming, double mu ) noexcept
{
    using namespace detail::conics_impl;
    const T cd = cos( declination );
    const Vec3< T > s{ cd * cos( right_ascension ), cd * sin( right_ascension ), sin( declination ) };
    const BPlane< T > plane = b_plane( s );
    const T ct = cos( theta );
    const T st = sin( theta );
    const Vec3< T > b{ ct * plane.t[0] + st * plane.r[0], ct * plane.t[1] + st * plane.r[1],
                       ct * plane.t[2] + st * plane.r[2] };
    const Vec3< T > h = cross3( b, s );
    const Vec3< T > hs = cross3( h, s );
    const T e = 1.0 + rp * v_infinity * v_infinity / mu;
    const T along = ( incoming ? 1.0 : -1.0 ) / e;
    const T across = sqrt( e * e - 1.0 ) / e;
    const Vec3< T > axis_p{ along * s[0] - across * hs[0], along * s[1] - across * hs[1],
                            along * s[2] - across * hs[2] };
    const Vec3< T > axis_q = cross3( h, axis_p );
    return perifocal_state( rp * ( 1.0 + e ), e, nu, axis_p, axis_q, mu );
}

// Section 3: the hyperbola's values at a state ( r, v ) about a body of gm mu, in the axes whose pole is z.
template< math::Real T >
struct Asymptotes
{
    T c3;               // v² - 2 mu / r [km²/s²]
    T eccentricity;     // |e|
    Vec3< T > incoming; // the velocity's direction at infinity before the periapsis
    Vec3< T > outgoing; // after it
    T b_dot_t;          // the incoming asymptote's B . T [km]
    T b_dot_r;          // B . R [km]
};

template< math::Real T >
[[nodiscard]] LUNORBIT_HD Asymptotes< T > asymptotes( const Vec3< T >& r, const Vec3< T >& v, double mu ) noexcept
{
    using namespace detail::conics_impl;
    const Vec3< T > h = cross3( r, v );
    const T hn = sqrt( dot3( h, h ) );
    const T rn = sqrt( dot3( r, r ) );
    const T v2 = dot3( v, v );
    const Vec3< T > vxh = cross3( v, h );
    Vec3< T > ev;
    for ( int k = 0; k < 3; ++k )
    {
        ev[k] = vxh[k] / mu - r[k] / rn;
    }
    const T e = sqrt( dot3( ev, ev ) );
    const Vec3< T > hu{ h[0] / hn, h[1] / hn, h[2] / hn };
    const Vec3< T > axis_p{ ev[0] / e, ev[1] / e, ev[2] / e };
    const Vec3< T > axis_q = cross3( hu, axis_p );
    const T along = 1.0 / e;
    const T across = sqrt( e * e - 1.0 ) / e;
    const T c3 = v2 - 2.0 * mu / rn;
    Vec3< T > incoming;
    Vec3< T > outgoing;
    for ( int k = 0; k < 3; ++k )
    {
        incoming[k] = along * axis_p[k] + across * axis_q[k];
        outgoing[k] = across * axis_q[k] - along * axis_p[k];
    }
    // B = b ( S x h ), b = |h| / v_infinity.
    const T b = hn / sqrt( c3 );
    const Vec3< T > sh = cross3( incoming, hu );
    const BPlane< T > plane = b_plane( incoming );
    return Asymptotes< T >{
        .c3 = c3,
        .eccentricity = e,
        .incoming = incoming,
        .outgoing = outgoing,
        .b_dot_t = b * dot3( sh, plane.t ),
        .b_dot_r = b * dot3( sh, plane.r ),
    };
}

} // namespace lunorbit::dynamics
