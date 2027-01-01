// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Solid Earth tides (spec 0016), tier K: the changes of the Earth's normalised geopotential coefficients of degree 2
// to 4 raised by the Moon and the Sun, IERS Conventions (2010), chapter 6 (update of 2018-02-01): Step 1 (eqs. (6.6),
// (6.7)), Step 2 (eq. (6.8), Tables 6.5a-c), Step 3 (eq. (6.14)) and the solid Earth pole tide (section 6.4, with the
// secular pole of chapter 7, eq. (21)); and the field of those changes for spec 0012's recursion.
#include <array>
#include <cstddef>
#include <cstdint>
#include <span>

#include "lunorbit/config.hpp"
#include "lunorbit/dynamics/gravity_field.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/real.hpp"
#include "lunorbit/time_frames/earth_orientation.hpp"

namespace lunorbit::dynamics
{

// The tide-raising bodies one term holds (the Moon and the Sun, spec 0016).
inline constexpr std::size_t max_tide_bodies = 2;
inline constexpr std::size_t tide_degree = 4;
inline constexpr std::size_t tide_coefficient_count = 15; // triangle_index( 4, 4 ) + 1

// The model data of a solid-tides term.
struct TideData
{
    double gm{ 0.0 };                                            // GM_f of the field the changes apply to [km^3/s^2]
    double radius{ 0.0 };                                        // R_f [km]
    std::array< std::int32_t, max_tide_bodies > pairs{ -1, -1 }; // the point pairs of the tide-raising bodies
    std::array< double, max_tide_bodies > mu{ 0.0, 0.0 };        // GM_j / GM_f
    std::int32_t body_count{ 0 };
    bool zero_tide{ false };           // Step 3: the field contains the permanent tide
    bool frequency_dependence{ true }; // Step 2
    bool pole_tide{ true };            // section 6.4
};

// The coefficient changes, triangular (n <= 4), in T.
template< math::Real T >
struct TideCoefficients
{
    std::array< T, tide_coefficient_count > c{};
    std::array< T, tide_coefficient_count > s{};
};

namespace detail::solid_tides_impl
{

// The tables below are rows transcribed from the IERS Conventions, positional for comparison with the source.
// NOLINTBEGIN(modernize-use-designated-initializers)

// IERS Table 6.3, the anelastic nominal Love numbers: k_2m (real, imaginary) and k_2m^(+); k_3m.
struct Love2
{
    double re;
    double im;
    double plus;
};
inline constexpr std::array< Love2, 3 > love2{
    { { 0.30190, 0.0, -0.00089 }, { 0.29830, -0.00144, -0.00080 }, { 0.30102, -0.00130, -0.00057 } }
};
inline constexpr std::array< double, 4 > love3{ 0.093, 0.093, 0.093, 0.094 };

// A tidal constituent of Tables 6.5a-c: the multipliers of the Delaunay arguments (l, l', F, D, Omega) and the
// in-phase and out-of-phase amplitudes [1e-12].
struct Constituent
{
    std::array< std::int8_t, 5 > n;
    double ip;
    double op;
};

// Table 6.5b (m = 0), from oracle/independent/data/iers2010_table6_5.txt.
inline constexpr std::array< Constituent, 21 > zonal{ {
    { { 0, 0, 0, 0, 1 }, 16.6, -6.7 },  { { 0, 0, 0, 0, 2 }, -0.1, 0.1 },   { { 0, -1, 0, 0, 0 }, -1.2, 0.8 },
    { { 0, 0, -2, 2, -2 }, -5.5, 4.3 }, { { 0, 0, -2, 2, -1 }, 0.1, -0.1 }, { { 0, -1, -2, 2, -2 }, -0.3, 0.2 },
    { { 1, 0, 0, -2, 0 }, -0.3, 0.7 },  { { -1, 0, 0, 0, -1 }, 0.1, -0.2 }, { { -1, 0, 0, 0, 0 }, -1.2, 3.7 },
    { { -1, 0, 0, 0, 1 }, 0.1, -0.2 },  { { 1, 0, -2, 0, -2 }, 0.1, -0.2 }, { { 0, 0, 0, -2, 0 }, 0.0, 0.6 },
    { { -2, 0, 0, 0, 0 }, 0.0, 0.3 },   { { 0, 0, -2, 0, -2 }, 0.6, 6.3 },  { { 0, 0, -2, 0, -1 }, 0.2, 2.6 },
    { { 0, 0, -2, 0, 0 }, 0.0, 0.2 },   { { 1, 0, -2, -2, -2 }, 0.1, 0.2 }, { { -1, 0, -2, 0, -2 }, 0.4, 1.1 },
    { { -1, 0, -2, 0, -1 }, 0.2, 0.5 }, { { 0, 0, -2, -2, -2 }, 0.1, 0.2 }, { { -2, 0, -2, 0, -2 }, 0.1, 0.1 },
} };

// Table 6.5a (m = 1).
inline constexpr std::array< Constituent, 48 > diurnal{ {
    { { 2, 0, 2, 0, 2 }, -0.1, 0.0 },   { { 0, 0, 2, 2, 2 }, -0.1, 0.0 },    { { 1, 0, 2, 0, 1 }, -0.1, 0.0 },
    { { 1, 0, 2, 0, 2 }, -0.7, 0.1 },   { { -1, 0, 2, 2, 2 }, -0.1, 0.0 },   { { 0, 0, 2, 0, 1 }, -1.3, 0.1 },
    { { 0, 0, 2, 0, 2 }, -6.8, 0.6 },   { { 0, 0, 0, 2, 0 }, 0.1, 0.0 },     { { 1, 0, 2, -2, 2 }, 0.1, 0.0 },
    { { -1, 0, 2, 0, 1 }, 0.1, 0.0 },   { { -1, 0, 2, 0, 2 }, 0.4, 0.0 },    { { 1, 0, 0, 0, 0 }, 1.3, -0.1 },
    { { 1, 0, 0, 0, 1 }, 0.3, 0.0 },    { { -1, 0, 0, 2, 0 }, 0.3, 0.0 },    { { -1, 0, 0, 2, 1 }, 0.1, 0.0 },
    { { 0, 1, 2, -2, 2 }, -1.9, 0.1 },  { { 0, 0, 2, -2, 1 }, 0.5, 0.0 },    { { 0, 0, 2, -2, 2 }, -43.4, 2.9 },
    { { 0, -1, 2, -2, 2 }, 0.6, 0.0 },  { { 0, 1, 0, 0, 0 }, 1.6, -0.1 },    { { -2, 0, 2, 0, 1 }, 0.1, 0.0 },
    { { 0, 0, 0, 0, -2 }, 0.1, 0.0 },   { { 0, 0, 0, 0, -1 }, -8.8, 0.5 },   { { 0, 0, 0, 0, 0 }, 470.9, -30.2 },
    { { 0, 0, 0, 0, 1 }, 68.1, -4.6 },  { { 0, 0, 0, 0, 2 }, -1.6, 0.1 },    { { -1, 0, 0, 1, 0 }, 0.1, 0.0 },
    { { 0, -1, 0, 0, -1 }, -0.1, 0.0 }, { { 0, -1, 0, 0, 0 }, -20.6, -0.3 }, { { 0, 1, -2, 2, -2 }, 0.3, 0.0 },
    { { 0, -1, 0, 0, 1 }, -0.3, 0.0 },  { { -2, 0, 0, 2, 0 }, -0.2, 0.0 },   { { -2, 0, 0, 2, 1 }, -0.1, 0.0 },
    { { 0, 0, -2, 2, -2 }, -5.0, 0.3 }, { { 0, 0, -2, 2, -1 }, 0.2, 0.0 },   { { 0, -1, -2, 2, -2 }, -0.2, 0.0 },
    { { 1, 0, 0, -2, 0 }, -0.5, 0.0 },  { { 1, 0, 0, -2, 1 }, -0.1, 0.0 },   { { -1, 0, 0, 0, -1 }, 0.1, 0.0 },
    { { -1, 0, 0, 0, 0 }, -2.1, 0.1 },  { { -1, 0, 0, 0, 1 }, -0.4, 0.0 },   { { 0, 0, 0, -2, 0 }, -0.2, 0.0 },
    { { -2, 0, 0, 0, 0 }, -0.1, 0.0 },  { { 0, 0, -2, 0, -2 }, -0.6, 0.0 },  { { 0, 0, -2, 0, -1 }, -0.4, 0.0 },
    { { 0, 0, -2, 0, 0 }, -0.1, 0.0 },  { { -1, 0, -2, 0, -2 }, -0.1, 0.0 }, { { -1, 0, -2, 0, -1 }, -0.1, 0.0 },
} };

// Table 6.5c (m = 2): N2, M2; the real part only.
inline constexpr std::array< Constituent, 2 > semidiurnal{ {
    { { 1, 0, 2, 0, 2 }, -0.3, 0.0 },
    { { 0, 0, 2, 0, 2 }, -1.2, 0.0 },
} };

// NOLINTEND(modernize-use-designated-initializers)

// Eq. (6) of spec 0016 without m (theta_g + pi): - sum_k N_k F_k.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD T delaunay_sum( const Constituent& c, const std::array< T, 5 >& f ) noexcept
{
    T sum{ 0.0 };
    for ( std::size_t k = 0; k < 5; ++k )
    {
        sum += static_cast< double >( c.n[k] ) * f[k];
    }
    return -sum;
}

template< math::Real T >
struct Complex
{
    T re{ 0.0 };
    T im{ 0.0 };
};

template< math::Real T >
[[nodiscard]] LUNORBIT_HD Complex< T > times( const Complex< T >& a, const Complex< T >& b ) noexcept
{
    return { a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re };
}

// Eq. (5) of spec 0016 for one constituent of order m at its argument theta: the changes { C_2m, S_2m } [1e-12] from
// Delta C - i Delta S = eta_m ( ip + i op ) e^(i theta), eta_1 = -i, eta_2 = 1, and the real part for m = 0.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD Complex< T > step2_term( const Constituent& k, std::size_t m, const T& theta ) noexcept
{
    const T ct = cos( theta );
    const T st = sin( theta );
    const T re = k.ip * ct - k.op * st; // Re ( ip + i op ) e^(i theta)
    const T im = k.ip * st + k.op * ct; // Im
    if ( m == 0 )
    {
        return { re, T{ 0.0 } };
    }
    if ( m == 1 )
    {
        return { im, re }; // -i ( re + i im ) = im - i re
    }
    return { re, -im };
}

// Eq. (2) of spec 0016 for one body: adds mu rho^(n+1) N_nm Q_nm(Z) (X - iY)^m to the sums A - iB of n = 2, 3.
template< math::Real T >
LUNORBIT_HD void add_body(
    const Vec3< T >& b, double radius, double mu, std::array< Complex< T >, tide_coefficient_count >& sum ) noexcept
{
    const T r = sqrt( b[0] * b[0] + b[1] * b[1] + b[2] * b[2] );
    const T x = b[0] / r;
    const T y = b[1] / r;
    const T z = b[2] / r;
    const T rho = radius / r;
    const T k2 = mu * ( rho * rho * rho ); // mu rho^3
    const T k3 = k2 * rho;                 // mu rho^4
    const Complex< T > w1{ x, -y };        // X - iY
    const Complex< T > w2 = times( w1, w1 );
    const Complex< T > w3 = times( w2, w1 );
    const auto add = [&]( std::size_t n, std::size_t m, const T& scale, const Complex< T >& w )
    {
        Complex< T >& s = sum[triangle_index( n, m )];
        s.re += scale * w.re;
        s.im += scale * w.im;
    };
    // N_nm Q_nm(Z): spec 0016, the table of the coefficient changes.
    add( 2, 0, k2 * ( sqrt( 5.0 ) * ( 0.5 * ( 3.0 * z * z - 1.0 ) ) ), Complex< T >{ T{ 1.0 }, T{ 0.0 } } );
    add( 2, 1, k2 * ( sqrt( 5.0 / 3.0 ) * ( 3.0 * z ) ), w1 );
    add( 2, 2, k2 * ( sqrt( 5.0 / 12.0 ) * 3.0 ), w2 );
    add( 3, 0, k3 * ( sqrt( 7.0 ) * ( 0.5 * ( 5.0 * z * z * z - 3.0 * z ) ) ), Complex< T >{ T{ 1.0 }, T{ 0.0 } } );
    add( 3, 1, k3 * ( sqrt( 7.0 / 6.0 ) * ( 1.5 * ( 5.0 * z * z - 1.0 ) ) ), w1 );
    add( 3, 2, k3 * ( sqrt( 7.0 / 60.0 ) * ( 15.0 * z ) ), w2 );
    add( 3, 3, k3 * ( sqrt( 7.0 / 360.0 ) * 15.0 ), w3 );
}

} // namespace detail::solid_tides_impl

// Spec 0016 (1)-(8): the coefficient changes at an epoch from the tide-raising bodies' body-fixed (ITRF) positions
// [km] and the Earth's rotation values (the sidereal time, the TT centuries, the pole), in T (double, or a dual in
// time for their rates).
template< math::Real T >
[[nodiscard]] LUNORBIT_HD TideCoefficients< T > tide_coefficients(
    const TideData& d, std::span< const Vec3< T > > bodies, const time_frames::SiderealValues< T >& earth ) noexcept
{
    using namespace detail::solid_tides_impl;
    // Local copies: device code reads namespace-scope arrays only in constant expressions.
    constexpr auto love2_rows = love2;
    constexpr auto love3_rows = love3;
    constexpr auto zonal_rows = zonal;
    constexpr auto diurnal_rows = diurnal;
    constexpr auto semidiurnal_rows = semidiurnal;
    constexpr double pi = time_frames::pi;
    std::array< Complex< T >, tide_coefficient_count > sum{};
    for ( std::int32_t j = 0; j < d.body_count; ++j )
    {
        add_body( bodies[static_cast< std::size_t >( j )], d.radius, d.mu[static_cast< std::size_t >( j )], sum );
    }
    TideCoefficients< T > out;
    // Step 1, eq. (3): Delta C - i Delta S = ( k / ( 2n + 1 ) ) ( A - iB ), A - iB = sum.
    for ( std::size_t m = 0; m <= 2; ++m )
    {
        const Complex< T >& a = sum[triangle_index( 2, m )];
        const Love2& k = love2_rows[m];
        out.c[triangle_index( 2, m )] = ( k.re * a.re - k.im * a.im ) / 5.0;
        out.s[triangle_index( 2, m )] = ( -k.re * a.im - k.im * a.re ) / 5.0;
        // Eq. (4): degree 4 through k^(+), real.
        out.c[triangle_index( 4, m )] = k.plus * a.re / 5.0;
        out.s[triangle_index( 4, m )] = -k.plus * a.im / 5.0;
    }
    for ( std::size_t m = 0; m <= 3; ++m )
    {
        const Complex< T >& a = sum[triangle_index( 3, m )];
        out.c[triangle_index( 3, m )] = love3_rows[m] * a.re / 7.0;
        out.s[triangle_index( 3, m )] = -love3_rows[m] * a.im / 7.0;
    }
    if ( d.frequency_dependence )
    {
        // Step 2, eqs. (5), (6); the amplitudes in 1e-12.
        const auto f = time_frames::delaunay_arguments( earth.t );
        const T base = earth.gmst + pi;
        const auto add = [&]( std::span< const Constituent > table, std::size_t m )
        {
            Complex< T > total{};
            for ( const Constituent& k : table )
            {
                const Complex< T > term = step2_term( k, m, static_cast< double >( m ) * base + delaunay_sum( k, f ) );
                total.re += term.re;
                total.im += term.im;
            }
            out.c[triangle_index( 2, m )] += 1e-12 * total.re;
            out.s[triangle_index( 2, m )] += 1e-12 * total.im;
        };
        add( zonal_rows, 0 );
        add( diurnal_rows, 1 );
        add( semidiurnal_rows, 2 );
    }
    if ( d.zero_tide )
    {
        // Step 3, eq. (7): the permanent part, A0 H0 k20.
        out.c[triangle_index( 2, 0 )] -= 4.4228e-8 * -0.31460 * love2_rows[0].re;
    }
    if ( d.pole_tide )
    {
        // Eq. (8): the wobble [arcsec] from the pole and the secular pole (mas at t_y - 2000 = 100 t years).
        constexpr double arcsec_per_radian = 648000.0 / pi;
        const T years = 100.0 * earth.t;
        const T m1 = earth.xp * arcsec_per_radian - 1e-3 * ( 55.0 + 1.677 * years );
        const T m2 = -( earth.yp * arcsec_per_radian - 1e-3 * ( 320.5 + 3.460 * years ) );
        out.c[triangle_index( 2, 1 )] += -1.333e-9 * ( m1 + 0.0115 * m2 );
        out.s[triangle_index( 2, 1 )] += -1.333e-9 * ( m2 - 0.0115 * m1 );
    }
    return out;
}

// The field of the coefficient changes for spec 0012's recursion (degree and order 4, GM_f, R_f), built at each
// evaluation: the recursion and derivative factors, and the per-term products; without the gradient products when
// only the acceleration is needed (the rates' field).
struct TideField
{
    static constexpr std::size_t terms = field_terms( tide_degree, tide_degree );
    std::array< double, triangle_index( tide_degree + 2, tide_degree + 2 ) + 1 > alpha{};
    std::array< double, triangle_index( tide_degree + 2, tide_degree + 2 ) + 1 > beta{};
    std::array< double, terms * acceleration_term_size > acceleration{};
    std::array< double, terms * gradient_term_size > gradient{};
    double gm{ 0.0 };
    double radius{ 0.0 };

    [[nodiscard]] LUNORBIT_HD GravityFieldView view() const noexcept
    {
        return { .gm = gm,
                 .radius = radius,
                 .degree = tide_degree,
                 .order = tide_degree,
                 .alpha = alpha,
                 .beta = beta,
                 .acceleration = acceleration,
                 .gradient = gradient };
    }
};

[[nodiscard]] LUNORBIT_HD inline TideField tide_field(
    const TideData& d, std::span< const double > c, std::span< const double > s, bool with_gradient ) noexcept
{
    constexpr std::size_t factors = triangle_index( tide_degree + 1, tide_degree + 1 ) + 1;
    TideField out{ .gm = d.gm, .radius = d.radius };
    recursion_coefficients( tide_degree + 2, out.alpha, out.beta );
    std::array< double, factors > dz{};
    std::array< double, factors > dp{};
    std::array< double, factors > dq{};
    derivative_factors( tide_degree + 1, dz, dp, dq );
    term_products(
        tide_degree, tide_degree, c, s, dz, dp, dq, out.acceleration,
        with_gradient ? std::span< double >{ out.gradient } : std::span< double >{} );
    return out;
}

} // namespace lunorbit::dynamics
