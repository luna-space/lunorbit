// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Orbital elements for near-circular orbits (spec 0021 (1), (2)), tier K: the semi-major axis, the eccentricity
// vector in the orbit's plane from the ascending node, the inclination, the right ascension of the node and the
// argument of latitude, from a state about a centre and back. The set has no argument of perigee on its own, so
// it stays regular at e = 0; it is singular for an equatorial orbit (no node). Generic over the scalar type and
// branch-free on data values (ADR-0005); dual numbers run through, so the elements come with their partials.
#include "lunorbit/config.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/real.hpp"
#include "lunorbit/math/vector_ops.hpp"

namespace lunorbit::dynamics
{

// Spec 0021 (1), (2). Lengths in the state's unit (km), angles in radians; the equator is the state's x-y plane.
template< math::Real T >
struct Elements
{
    T a{};    // semi-major axis
    T ex{};   // e cos( omega ): along the ascending node
    T ey{};   // e sin( omega ): a quarter revolution after it, in the orbit's plane
    T i{};    // inclination, 0 to pi
    T raan{}; // right ascension of the ascending node, -pi to pi
    T u{};    // argument of latitude omega + nu, -pi to pi
};

namespace detail::elements_impl
{

// The unit vectors of the orbit's plane: towards the ascending node, and a quarter revolution after it.
template< math::Real T >
struct Plane
{
    Vec3< T > node;
    Vec3< T > quarter;
};

template< math::Real T >
[[nodiscard]] LUNORBIT_HD Plane< T > plane( const T& i, const T& raan ) noexcept
{
    const T ci = cos( i );
    const T si = sin( i );
    const T co = cos( raan );
    const T so = sin( raan );
    return Plane< T >{ .node = Vec3< T >{ co, so, T{ 0.0 } }, .quarter = Vec3< T >{ -ci * so, ci * co, si } };
}

} // namespace detail::elements_impl

// Spec 0021 (1): the elements of the state ( r, v ) for the gravitational parameter mu.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD Elements< T > elements( const Vec3< T >& r, const Vec3< T >& v, double mu ) noexcept
{
    const Vec3< T > h = cross( r, v );
    const T rn = norm( r );
    const T i = atan2( sqrt( h[0] * h[0] + h[1] * h[1] ), h[2] );
    const T raan = atan2( h[0], -h[1] );
    const auto p = detail::elements_impl::plane( i, raan );
    // The eccentricity vector ( v x h ) / mu - r / |r|, in the plane's axes.
    const Vec3< T > vxh = cross( v, h );
    Vec3< T > e;
    for ( int k = 0; k < 3; ++k )
    {
        e[k] = vxh[k] / mu - r[k] / rn;
    }
    return Elements< T >{
        .a = 1.0 / ( 2.0 / rn - squared_norm( v ) / mu ),
        .ex = dot( e, p.node ),
        .ey = dot( e, p.quarter ),
        .i = i,
        .raan = raan,
        .u = atan2( dot( r, p.quarter ), dot( r, p.node ) ),
    };
}

// The elements of a state vector ( r, v ).
template< math::Real T >
[[nodiscard]] LUNORBIT_HD Elements< T > elements( const Vec6< T >& x, double mu ) noexcept
{
    return elements( Vec3< T >{ x[0], x[1], x[2] }, Vec3< T >{ x[3], x[4], x[5] }, mu );
}

// The state of the elements, the inverse of (1): with p = a ( 1 - e^2 ),
//   r = p / ( 1 + ex cos u + ey sin u ) ( cos u N + sin u Q ),
//   v = sqrt( mu / p ) ( -( sin u + ey ) N + ( cos u + ex ) Q ),
// N towards the ascending node and Q a quarter revolution after it.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD Vec6< T > state( const Elements< T >& el, double mu ) noexcept
{
    const auto plane = detail::elements_impl::plane( el.i, el.raan );
    const T cu = cos( el.u );
    const T su = sin( el.u );
    const T p = el.a * ( 1.0 - el.ex * el.ex - el.ey * el.ey );
    const T radius = p / ( 1.0 + el.ex * cu + el.ey * su );
    const T speed = sqrt( mu / p );
    Vec6< T > x;
    for ( int k = 0; k < 3; ++k )
    {
        x[k] = radius * ( cu * plane.node[k] + su * plane.quarter[k] );
        x[k + 3] = speed * ( ( cu + el.ex ) * plane.quarter[k] - ( su + el.ey ) * plane.node[k] );
    }
    return x;
}

// The state of Keplerian elements (spec 0032 section 6.3): the semi-major axis, the eccentricity, the inclination, the
// node, the argument of perigee omega and the true anomaly nu, as the set of (1) with ex = e cos omega, ey = e sin
// omega and u = omega + nu. Regular at e = 0 and at i = 0 (the node then only names the axes' origin of u).
template< math::Real T >
[[nodiscard]] LUNORBIT_HD Vec6< T > keplerian_state(
    const T& a, const T& e, const T& i, const T& raan, const T& omega, const T& nu, double mu ) noexcept
{
    const Elements< T > el{
        .a = a, .ex = e * cos( omega ), .ey = e * sin( omega ), .i = i, .raan = raan, .u = omega + nu
    };
    return state( el, mu );
}

} // namespace lunorbit::dynamics
