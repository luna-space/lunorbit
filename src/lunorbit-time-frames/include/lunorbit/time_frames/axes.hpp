// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Axes and rotations (spec 0008), tier K: the transformation between two axes with its rate, eqs. (1)-(3),
// constant axes, and the IAU body orientation models, eqs. (4)-(8). Generic over the scalar type and the time
// offset (Dt = Dual seeded on dt gives the rotation rate and epoch partials).
#include <array>
#include <cstddef>
#include <cstdint>

#include "lunorbit/config.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/real.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/spk.hpp"

namespace lunorbit::time_frames
{

namespace detail::axes_impl
{

// Matrix products with each element summed from index 0 upwards, for every scalar type and target: Eigen's
// products vectorise for double (differently on x86 and ARM) but not for duals, which would change the last bits
// of value parts (spec 0004 test 2, ADR-0019).
template< math::Real T >
[[nodiscard]] LUNORBIT_HD Mat3< T > product( const Mat3< T >& a, const Mat3< T >& b ) noexcept
{
    Mat3< T > c;
    for ( int i = 0; i < 3; ++i )
    {
        for ( int j = 0; j < 3; ++j )
        {
            c( i, j ) = a( i, 0 ) * b( 0, j ) + a( i, 1 ) * b( 1, j ) + a( i, 2 ) * b( 2, j );
        }
    }
    return c;
}

template< math::Real T >
[[nodiscard]] LUNORBIT_HD Vec3< T > product( const Mat3< T >& a, const Vec3< T >& x ) noexcept
{
    Vec3< T > y;
    for ( int i = 0; i < 3; ++i )
    {
        y[i] = a( i, 0 ) * x[0] + a( i, 1 ) * x[1] + a( i, 2 ) * x[2];
    }
    return y;
}

} // namespace detail::axes_impl

// From axes A to axes B: r_B = R r_A, v_B = R_dot r_A + R v_A (eq. (1)).
template< math::Real T >
struct AxesTransform
{
    Mat3< T > r{ Mat3< T >::Identity() };
    Mat3< T > r_dot{ Mat3< T >::Zero() };
};

// Eq. (2): A -> B (ab), then B -> C (bc).
template< math::Real T >
[[nodiscard]] LUNORBIT_HD AxesTransform< T > compose(
    const AxesTransform< T >& bc, const AxesTransform< T >& ab ) noexcept
{
    using detail::axes_impl::product;
    return AxesTransform< T >{ .r = product( bc.r, ab.r ),
                               .r_dot = product( bc.r_dot, ab.r ) + product( bc.r, ab.r_dot ) };
}

// Eq. (3).
template< math::Real T >
[[nodiscard]] LUNORBIT_HD AxesTransform< T > inverse( const AxesTransform< T >& ab ) noexcept
{
    return AxesTransform< T >{ .r = ab.r.transpose(), .r_dot = ab.r_dot.transpose() };
}

// Eq. (1) on a state ( r, v ): rotate, including the transport term of rotating axes.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD Vec< T, 6 > apply( const AxesTransform< T >& ab, const Vec< T, 6 >& x ) noexcept
{
    const Vec3< T > r = x.template head< 3 >();
    const Vec3< T > v = x.template tail< 3 >();
    Vec< T, 6 > y;
    using detail::axes_impl::product;
    y.template head< 3 >() = product( ab.r, r );
    y.template tail< 3 >() = product( ab.r_dot, r ) + product( ab.r, v );
    return y;
}

// Frame rotations about x, y and z by angle a (radians): R1, R2, R3 (spec 0008).
template< math::Real T >
[[nodiscard]] LUNORBIT_HD Mat3< T > rotation_x( const T& a ) noexcept
{
    const T c = cos( a );
    const T s = sin( a );
    Mat3< T > m = Mat3< T >::Zero();
    m( 0, 0 ) = T{ 1.0 };
    m( 1, 1 ) = c;
    m( 1, 2 ) = s;
    m( 2, 1 ) = -s;
    m( 2, 2 ) = c;
    return m;
}

template< math::Real T >
[[nodiscard]] LUNORBIT_HD Mat3< T > rotation_y( const T& a ) noexcept
{
    const T c = cos( a );
    const T s = sin( a );
    Mat3< T > m = Mat3< T >::Zero();
    m( 0, 0 ) = c;
    m( 0, 2 ) = -s;
    m( 1, 1 ) = T{ 1.0 };
    m( 2, 0 ) = s;
    m( 2, 2 ) = c;
    return m;
}

template< math::Real T >
[[nodiscard]] LUNORBIT_HD Mat3< T > rotation_z( const T& a ) noexcept
{
    const T c = cos( a );
    const T s = sin( a );
    Mat3< T > m = Mat3< T >::Zero();
    m( 0, 0 ) = c;
    m( 0, 1 ) = s;
    m( 1, 0 ) = -s;
    m( 1, 1 ) = c;
    m( 2, 2 ) = T{ 1.0 };
    return m;
}

// pi as a double, the value of std::numbers::pi (<numbers> is not on the tier-K allow-list, ADR-0025).
inline constexpr double pi = 3.141592653589793; // NOLINT(modernize-use-std-numbers)

// ICRF -> ecliptic J2000: R1( 84381.448 arcsec ), constant (spec 0008, "Constant axes"; SPK frame 17).
[[nodiscard]] LUNORBIT_HD inline AxesTransform< double > ecliptic_j2000() noexcept
{
    constexpr double obliquity = 84381.448 / 3600.0 * pi / 180.0;
    return AxesTransform< double >{ .r = rotation_x( obliquity ), .r_dot = Mat3< double >::Zero() };
}

inline constexpr std::size_t max_nutation_terms = 32;
inline constexpr std::size_t max_phase_degree = 3;

// The IAU orientation model of one body (eqs. (4)-(7)), degrees and days / centuries since J2000.0. Plain arrays:
// built on the host from a text PCK (host/text_kernel.hpp), or written as static data.
struct IauOrientation
{
    std::int32_t body{ 0 };
    std::array< double, 3 > ra{};  // a_k: alpha0 = sum a_k T^k
    std::array< double, 3 > dec{}; // b_k
    std::array< double, 3 > pm{};  // w_k: W = sum w_k d^k
    std::size_t terms{ 0 };        // number of nutation-precession angles
    std::size_t phase_degree{ 1 }; // degree of the angle polynomials
    std::array< std::array< double, max_phase_degree + 1 >, max_nutation_terms > angles{}; // J_{j,k}
    std::array< double, max_nutation_terms > ra_amplitude{};                               // A_j
    std::array< double, max_nutation_terms > dec_amplitude{};                              // B_j
    std::array< double, max_nutation_terms > pm_amplitude{};                               // C_j
};

namespace detail::axes_impl
{

inline constexpr double seconds_per_day = 86400.0;
inline constexpr double seconds_per_century = 36525.0 * 86400.0;
inline constexpr double radians_per_degree = pi / 180.0;

template< math::Real T >
[[nodiscard]] LUNORBIT_HD T polynomial( const std::array< double, 3 >& c, const T& x ) noexcept
{
    return c[0] + x * ( c[1] + x * c[2] );
}

} // namespace detail::axes_impl

// Eq. (8): the rotation ICRF -> body-fixed at t_ref + dt, in Dt (a Dual seeded on dt gives the rate).
template< math::Real Dt >
[[nodiscard]] LUNORBIT_HD Mat3< Dt > iau_rotation(
    const IauOrientation& m, const Epoch< TimeScale::TDB >& t_ref, const Dt& dt ) noexcept
{
    using namespace detail::axes_impl;
    // Copies of the namespace's constants: nvcc refuses references to them in device code (a dual's operators take
    // their operands by reference).
    const double day = seconds_per_day;
    const double century = seconds_per_century;
    const double radians = radians_per_degree;
    const SplitSeconds et = spk_time( t_ref );
    const Dt seconds = Dt{ et.whole } + ( Dt{ et.fraction } + dt ); // spk_et in Dt
    const Dt d = seconds / day;
    const Dt t = seconds / century;
    Dt alpha = polynomial( m.ra, t );
    Dt delta = polynomial( m.dec, t );
    Dt w = polynomial( m.pm, d );
    for ( std::size_t j = 0; j < m.terms; ++j )
    {
        Dt theta{ m.angles[j][m.phase_degree] };
        for ( std::size_t k = m.phase_degree; k-- > 0; )
        {
            theta = theta * t + m.angles[j][k];
        }
        theta = theta * radians;
        const Dt s = sin( theta );
        alpha += m.ra_amplitude[j] * s;
        delta += m.dec_amplitude[j] * cos( theta );
        w += m.pm_amplitude[j] * s;
    }
    const Dt right_angle{ 90.0 };
    return product(
        product( rotation_z( w * radians ), rotation_x( ( right_angle - delta ) * radians ) ),
        rotation_z( ( right_angle + alpha ) * radians ) );
}

// R and R_dot (per second) at t_ref + dt, in T: the rate from a Dual in dt (tier K, no separate formula).
template< math::Real T = double >
[[nodiscard]] LUNORBIT_HD AxesTransform< T > iau_transform(
    const IauOrientation& m, const Epoch< TimeScale::TDB >& t_ref, const T& dt = T{ 0.0 } ) noexcept
{
    using D = math::Dual< T, math::Static< 1 > >;
    const Mat3< D > r = iau_rotation( m, t_ref, D::variable( dt, 0 ) );
    AxesTransform< T > out;
    for ( int i = 0; i < 3; ++i )
    {
        for ( int j = 0; j < 3; ++j )
        {
            out.r( i, j ) = r( i, j ).v;
            out.r_dot( i, j ) = r( i, j ).d[0];
        }
    }
    return out;
}

} // namespace lunorbit::time_frames
