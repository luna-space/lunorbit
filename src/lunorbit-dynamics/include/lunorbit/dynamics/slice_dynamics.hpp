// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Prototype slice dynamics (spec 0001): Earth point mass and J2, third bodies (Moon, Sun) with the indirect
// terms, in an Earth-centred frame with ICRF axes; TDB, km, s. Tier K (ADR-0025): generic over the scalar
// type and branch-free on data values (ADR-0005), a pure function of immutable model data (ADR-0028).

#include <array>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <span>

#include "lunorbit/config.hpp"
#include "lunorbit/expected.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/real.hpp"
#include "lunorbit/math/vector_ops.hpp"
#include "lunorbit/time_frames/daf.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/spk.hpp"

namespace lunorbit::dynamics
{

// Earth's field: point mass and J2, field axis = ICRF Z (spec 0001, "Constants for the prototype").
struct EarthField
{
    double mu{ 0.0 };     // km^3/s^2
    double radius{ 0.0 }; // reference radius R, km
    double j2{ 0.0 };     // unnormalised, J2 = -sqrt(5) C20 (normalised)
};

// Eq. (3): the J2 acceleration at r.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD Vec3< T > j2_acceleration( const Vec3< T >& r, const EarthField& e ) noexcept
{
    const double c = -1.5 * e.j2 * e.mu * square( e.radius );
    const T r2 = squared_norm( r );
    const T rn = sqrt( r2 );
    const T z2 = square( r[2] ) / r2; // z^2 / |r|^2
    const T k = c / ( square( r2 ) * rn );
    const T f1 = 1.0 - 5.0 * z2;
    const T f3 = 3.0 - 5.0 * z2;
    return k * r.cwiseProduct( Vec3< T >{ f1, f1, f3 } );
}

// -mu r / |r|^3.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD Vec3< T > point_mass_acceleration( const Vec3< T >& r, double mu ) noexcept
{
    const T r2 = squared_norm( r );
    const T k = -mu / ( r2 * sqrt( r2 ) );
    return k * r;
}

// Eq. (2): Earth's point mass and J2.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD Vec3< T > earth_acceleration( const Vec3< T >& r, const EarthField& e ) noexcept
{
    return point_mass_acceleration( r, e.mu ) + j2_acceleration( r, e );
}

// Eqs. (1), (4): body b at s (relative to Earth) with gravitational parameter mu_b,
//   mu_b ( d / |d|^3 - s / |s|^3 ) + ( mu_b / mu_E ) a_J2( s ),   d = s - r.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD Vec3< T > third_body_acceleration(
    const Vec3< T >& r, const Vec3< T >& s, double mu_b, const EarthField& e ) noexcept
{
    const Vec3< T > d = s - r;
    const T d2 = squared_norm( d );
    const T kd = 1.0 / ( d2 * sqrt( d2 ) );
    const T s2 = squared_norm( s );
    const T ks = 1.0 / ( s2 * sqrt( s2 ) );
    const Vec3< T > j2 = j2_acceleration( s, e );
    const double ratio = mu_b / e.mu;
    return mu_b * ( kd * d - ks * s ) + ratio * j2;
}

inline constexpr std::size_t max_third_bodies = 4;

struct SliceBody
{
    std::int32_t naif_id{ 0 };
    double mu{ 0.0 }; // km^3/s^2
};

// The slice model: immutable data (ADR-0007). The ephemeris is a view of SPK images and a segment table owned
// by the host (SpkKernels, spec 0002); evaluation is the tier-K reader.
//
// As a Dynamics (integration.hpp): x = ( r, v ) relative to `center`, x' = ( v, a( t, r ) ) with eq. (1);
// third-body positions at t_ref + dt, so derivative parts of dt (epoch partials) reach the ephemeris; with
// Dt = double the ephemeris runs in plain arithmetic.
struct SliceDynamics
{
    using Error = time_frames::DafError;

    EarthField earth{};
    std::array< SliceBody, max_third_bodies > bodies{};
    std::size_t body_count{ 0 };
    std::int32_t center{ 399 }; // Earth
    // Explicit {} so that designated initialisers may omit them (no ephemeris: body_count = 0).
    std::span< const time_frames::DafImage > images{};     // NOLINT(readability-redundant-member-init)
    std::span< const time_frames::SpkSegment > segments{}; // NOLINT(readability-redundant-member-init)

    // Eq. (1) for given body positions s[b] (b < body_count).
    template< math::Real T >
    [[nodiscard]] LUNORBIT_HD Vec3< T > acceleration(
        const Vec3< T >& r, const std::array< Vec3< T >, max_third_bodies >& s ) const noexcept
    {
        Vec3< T > a = earth_acceleration( r, earth );
        for ( std::size_t b = 0; b < body_count; ++b )
        {
            a += third_body_acceleration( r, s[b], bodies[b].mu, earth );
        }
        return a;
    }

    // The ephemeris is evaluated in the time type Dt (double, or T for epoch partials) and promoted to T.
    template< math::Real T, math::Real Dt >
        requires std::constructible_from< T, Dt >
    [[nodiscard]] LUNORBIT_HD Expected< Vec< T, 6 >, Error > operator()(
        const time_frames::Epoch< time_frames::TimeScale::TDB >& t_ref, const Dt& dt,
        const Vec< T, 6 >& x ) const noexcept
    {
        std::array< Vec3< T >, max_third_bodies > s{};
        for ( std::size_t b = 0; b < body_count; ++b )
        {
            const auto sb = time_frames::spk_state( images, segments, bodies[b].naif_id, center, t_ref, dt );
            if ( !sb )
            {
                return Unexpected{ sb.error() };
            }
            s[b] = Vec3< T >{ T{ ( *sb )[0] }, T{ ( *sb )[1] }, T{ ( *sb )[2] } };
        }
        Vec< T, 6 > dx;
        dx.template head< 3 >() = x.template tail< 3 >();
        dx.template tail< 3 >() = acceleration( Vec3< T >{ x.template head< 3 >() }, s );
        return dx;
    }
};

} // namespace lunorbit::dynamics
