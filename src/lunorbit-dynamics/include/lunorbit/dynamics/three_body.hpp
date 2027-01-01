// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Spec 0032 section 11.1: the circular restricted three-body problem (CR3BP) and the bicircular model. Two bodies, the
// primary and the secondary, on circles about their barycentre at a constant distance and rate (1); the bicircular
// model's Sun on a circle about that barycentre in their plane (3). The frame is inertial, its xy plane the circles'
// and the secondary on its +x at the bodies' epoch; the universe puts it on ICRF's axes (section 11.2). The states are
// about the barycentre [km, km/s], the time in seconds from the epoch, generic over the scalar so that a dual time
// carries the epoch's partials. Tier K: the flights' dynamics on the host and the device (section 10, host and GPU
// alone).
#include <cstdint>

#include "lunorbit/config.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/real.hpp"
#include "lunorbit/math/vector_ops.hpp"

namespace lunorbit::dynamics
{

namespace detail::three_body_impl
{

// -mu d / |d|^3: the pull towards a body at -d.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD Vec3< T > pull( const Vec3< T >& d, double mu ) noexcept
{
    const T d2 = squared_norm( d );
    return ( -mu / ( d2 * sqrt( d2 ) ) ) * d;
}

} // namespace detail::three_body_impl

// The two bodies' circles (1) and the Sun's (3); `mu_sun` 0: the CR3BP.
struct CircularBodies
{
    double mu_primary{ 0.0 };   // μ₁ [km^3/s^2]
    double mu_secondary{ 0.0 }; // μ₂ [km^3/s^2]
    double distance{ 0.0 };     // l [km]
    double rate{ 0.0 };         // n = sqrt( ( μ₁ + μ₂ ) / l³ ) [rad/s]
    double mu_sun{ 0.0 };       // μ_S [km^3/s^2]; 0: no Sun
    double sun_distance{ 0.0 }; // a_S [km]
    double sun_rate{ 0.0 };     // n_S = sqrt( ( μ_S + μ₁ + μ₂ ) / a_S³ ) [rad/s]
    double sun_angle{ 0.0 };    // θ_S0, the Sun's angle from the secondary's direction at the epoch [rad]
};

enum class CircularBody : std::uint8_t
{
    Barycentre,
    Primary,
    Secondary,
    Sun,
};

// The CR3BP's circles of two bodies of gm `mu_primary`, `mu_secondary` at `distance` (1).
[[nodiscard]] LUNORBIT_HD inline CircularBodies circular_bodies(
    double mu_primary, double mu_secondary, double distance ) noexcept
{
    return CircularBodies{ .mu_primary = mu_primary,
                           .mu_secondary = mu_secondary,
                           .distance = distance,
                           .rate = sqrt( ( mu_primary + mu_secondary ) / ( distance * distance * distance ) ) };
}

// The bicircular model: the CR3BP's circles and the Sun's (3).
[[nodiscard]] LUNORBIT_HD inline CircularBodies bicircular_bodies(
    double mu_primary, double mu_secondary, double distance, double mu_sun, double sun_distance,
    double sun_angle ) noexcept
{
    CircularBodies out = circular_bodies( mu_primary, mu_secondary, distance );
    out.mu_sun = mu_sun;
    out.sun_distance = sun_distance;
    out.sun_rate = sqrt( ( mu_sun + mu_primary + mu_secondary ) / ( sun_distance * sun_distance * sun_distance ) );
    out.sun_angle = sun_angle;
    return out;
}

// A body's circle: its signed radius, its rate and its angle at the epoch.
struct Circle
{
    double radius{ 0.0 };
    double rate{ 0.0 };
    double angle{ 0.0 };
};

[[nodiscard]] LUNORBIT_HD inline Circle circle_of( const CircularBodies& b, CircularBody which ) noexcept
{
    const double mu = b.mu_primary + b.mu_secondary;
    switch ( which )
    {
    case CircularBody::Primary:
        return Circle{ .radius = -( b.mu_secondary / mu ) * b.distance, .rate = b.rate };
    case CircularBody::Secondary:
        return Circle{ .radius = ( b.mu_primary / mu ) * b.distance, .rate = b.rate };
    case CircularBody::Sun:
        return Circle{ .radius = b.sun_distance, .rate = b.sun_rate, .angle = b.sun_angle };
    case CircularBody::Barycentre:
        break;
    }
    return Circle{};
}

// The body's state about the barycentre at `seconds` from the epoch (1), (3).
template< math::Real T >
[[nodiscard]] LUNORBIT_HD Vec6< T > circular_state(
    const CircularBodies& b, CircularBody which, const T& seconds ) noexcept
{
    const Circle c = circle_of( b, which );
    const T angle = c.rate * seconds + c.angle;
    const T cosine = cos( angle );
    const T sine = sin( angle );
    const double speed = c.radius * c.rate;
    Vec6< T > out;
    out[0] = c.radius * cosine;
    out[1] = c.radius * sine;
    out[2] = T{ 0.0 };
    out[3] = -speed * sine;
    out[4] = speed * cosine;
    out[5] = T{ 0.0 };
    return out;
}

// The acceleration about the barycentre at `r` [km] and `seconds` from the epoch: (2), the two bodies' pulls without
// an indirect term (their barycentre is inertial), and with the Sun (3) its pull less its pull on the barycentre.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD Vec3< T > three_body_acceleration(
    const CircularBodies& b, const Vec3< T >& r, const T& seconds ) noexcept
{
    using detail::three_body_impl::pull;
    // The direction ê( θ ) of (1) once for both bodies.
    const T angle = b.rate * seconds;
    const Vec3< T > e{ cos( angle ), sin( angle ), T{ 0.0 } };
    const double primary = circle_of( b, CircularBody::Primary ).radius;
    const double secondary = circle_of( b, CircularBody::Secondary ).radius;
    Vec3< T > a = pull( Vec3< T >{ r - primary * e }, b.mu_primary );
    a += pull( Vec3< T >{ r - secondary * e }, b.mu_secondary );
    if ( b.mu_sun > 0.0 )
    {
        // The Sun's pull at r less its pull on the barycentre, at the origin.
        const Vec3< T > sun = circular_state( b, CircularBody::Sun, seconds ).template head< 3 >();
        a += pull( Vec3< T >{ r - sun }, b.mu_sun );
        a -= pull( Vec3< T >{ -sun }, b.mu_sun );
    }
    return a;
}

} // namespace lunorbit::dynamics
