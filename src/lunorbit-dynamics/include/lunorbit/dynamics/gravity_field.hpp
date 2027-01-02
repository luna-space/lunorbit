// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Spherical-harmonic gravity (spec 0012), tier K: the normalised Cartesian recursion of the solid harmonics,
// eqs. (1)-(3), and the field's acceleration and gradient from the derivative identities (4)-(9), in body-fixed
// axes. The coefficient tables are built on the host (host/gravity_field.hpp). One routine computes both
// the acceleration and the acceleration with its gradient, so the acceleration is bitwise the same in both.
#include <array>
#include <cstddef>
#include <span>

#include "lunorbit/config.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/real.hpp"
#include "lunorbit/time_frames/epoch.hpp"

namespace lunorbit::dynamics
{

// Largest degree a field may be evaluated to (the stack holds 6 columns of N + 3 complex values; spec 0012).
inline constexpr std::size_t max_field_degree = 200;

// Index of (n, m), m <= n, in triangular storage.
[[nodiscard]] LUNORBIT_HD constexpr std::size_t triangle_index( std::size_t n, std::size_t m ) noexcept
{
    return n * ( n + 1 ) / 2 + m;
}

// Doubles per term of the products of the coefficients with the derivative factors (spec 0012, "Evaluation").
inline constexpr std::size_t acceleration_term_size = 6;
inline constexpr std::size_t gradient_term_size = 10;

// The tier-K view of a field truncated to degree N and order M (spec 0012):
// - alpha, beta: eq. (3) for n <= N + 2, triangular;
// - acceleration, gradient: per term (n, m), in evaluation order (m = 0 .. M, then n = max(2, m) .. N), the
//   products of C_nm, S_nm with the factors of eqs. (8) and (9);
// - the coefficients' yearly rates where they are followed in time (spec 0012 (13)): the same products of the
//   rates, for the terms 2 <= n <= rate_degree, m <= min( n, rate_order ), which count from `epoch`. rate_degree 0:
//   none.
// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
struct GravityFieldView
{
    double gm{ 0.0 };     // km^3/s^2
    double radius{ 0.0 }; // km
    std::size_t degree{ 0 };
    std::size_t order{ 0 };
    std::span< const double > alpha{};
    std::span< const double > beta{};
    std::span< const double > acceleration{}; // acceleration_term_size per term
    std::span< const double > gradient{};     // gradient_term_size per term
    std::size_t rate_degree{ 0 };
    std::size_t rate_order{ 0 };
    std::span< const double > rate_acceleration{};
    std::span< const double > rate_gradient{};
    time_frames::Epoch< time_frames::TimeScale::TDB > epoch{};
};
// NOLINTEND(readability-redundant-member-init)

namespace detail::gravity_field_impl
{

template< class T >
struct Complex
{
    T re{ 0.0 };
    T im{ 0.0 };
};

template< class T >
[[nodiscard]] LUNORBIT_HD Complex< T > operator*( const Complex< T >& a, const Complex< T >& b ) noexcept
{
    return { a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re };
}

template< class T >
[[nodiscard]] LUNORBIT_HD Complex< T > scaled( double k, const Complex< T >& a ) noexcept
{
    return { k * a.re, k * a.im };
}

template< class T >
[[nodiscard]] LUNORBIT_HD Complex< T > conjugate( const Complex< T >& a ) noexcept
{
    return { a.re, -a.im };
}

// The columns of E_nm, n = m .. n_max, in a ring of six (column m at slot m % 6): the terms of order m need
// m - 2 .. m + 2, and columns are filled in pairs, so up to m + 3 are filled.
inline constexpr std::size_t window_columns = 6;

template< class T >
struct Window
{
    std::array< std::array< Complex< T >, max_field_degree + 3 >, window_columns > column{};
};

// Inputs of the recursion: R / r, x R / r^2, y R / r^2, z R / r^2, R^2 / r^2.
template< class T >
struct Scaled
{
    T e00{ 0.0 };
    T x{ 0.0 };
    T y{ 0.0 };
    T z{ 0.0 };
    T rho{ 0.0 };
};

// Eq. (3) for one element: a z e1 - b rho e2.
template< class T >
[[nodiscard]] LUNORBIT_HD Complex< T > vertical(
    double a, double b, const Scaled< T >& q, const Complex< T >& e1, const Complex< T >& e2 ) noexcept
{
    return { a * ( q.z * e1.re ) - b * ( q.rho * e2.re ), a * ( q.z * e1.im ) - b * ( q.rho * e2.im ) };
}

// Columns m and m + 1 from their sectoral values by eq. (3), in one loop: two independent recursions, which the
// CPU overlaps. Running triangle indices: (n, m) grows by n from n - 1, (n + 1, m + 1) by n + 1. With `pair`
// false, column m alone. Each element is computed as by a single-column loop, so results do not depend on pairing.
template< class T >
LUNORBIT_HD void fill_columns(
    const GravityFieldView& f, const Scaled< T >& q, Window< T >& w, std::size_t m, std::size_t n_max,
    const Complex< T >& sectoral, const Complex< T >& next, bool pair ) noexcept
{
    Complex< T >* c0 = w.column[m % window_columns].data();
    Complex< T >* c1 = w.column[( m + 1 ) % window_columns].data();
    c0[m] = sectoral;
    if ( pair )
    {
        c1[m + 1] = next;
    }
    if ( m + 1 > n_max )
    {
        return;
    }
    std::size_t i0 = triangle_index( m + 1, m );
    c0[m + 1] = { f.alpha[i0] * ( q.z * sectoral.re ), f.alpha[i0] * ( q.z * sectoral.im ) };
    std::size_t i1 = triangle_index( m + 2, m + 1 );
    if ( pair && m + 2 <= n_max )
    {
        c1[m + 2] = { f.alpha[i1] * ( q.z * next.re ), f.alpha[i1] * ( q.z * next.im ) };
    }
    for ( std::size_t n = m + 2; n <= n_max; ++n )
    {
        i0 += n;
        c0[n] = vertical( f.alpha[i0], f.beta[i0], q, c0[n - 1], c0[n - 2] );
        if ( pair && n + 1 <= n_max )
        {
            i1 += n + 1;
            c1[n + 1] = vertical( f.alpha[i1], f.beta[i1], q, c1[n], c1[n - 1] );
        }
    }
}

// Eq. (2): E_(m+1,m+1) from E_mm.
template< class T >
[[nodiscard]] LUNORBIT_HD Complex< T > next_sectoral(
    const Scaled< T >& q, const Complex< T >& e, std::size_t m ) noexcept
{
    const auto k = static_cast< double >( m + 1 );
    const double f = m == 0 ? 2.0 : 1.0;
    const double c = sqrt( f * ( 2.0 * k + 1.0 ) / ( 2.0 * k ) );
    return { c * ( q.x * e.re - q.y * e.im ), c * ( q.x * e.im + q.y * e.re ) };
}

// The columns m - 2 .. m + 2 of the window for the terms of order m (null where m - k < 0 or not needed).
template< class T >
struct Columns
{
    const Complex< T >* m2{ nullptr };
    const Complex< T >* m1{ nullptr };
    const Complex< T >* m0{ nullptr };
    const Complex< T >* p1{ nullptr };
    const Complex< T >* p2{ nullptr };
};

// Sums of eqs. (8) and (9) without the factors GM / R^2, GM / R^3.
template< class T >
struct Sums
{
    Complex< T > xy{};    // a_x + i a_y
    T z{ 0.0 };           // a_z
    T zz{ 0.0 };          // U_zz
    Complex< T > xz_yz{}; // U_xz + i U_yz
    Complex< T > xx_yy{}; // U_xx - U_yy + 2 i U_xy
};

// One pair of eqs. (8), (9): sum += 1/2 ( K alpha E_P + conj(K) conj(beta-term) ), with k = { alpha C / 2,
// alpha S / 2, beta C / 2, beta S / 2 }. Plain: the D_minus term is beta E_M (conj taken here); Conjugated: it is
// beta conj(E_M) already (the m = 0 and m = 1 entries of the table of spec 0012).
template< bool Conjugated, class T >
LUNORBIT_HD void add_pair( const double* k, const Complex< T >& p, const Complex< T >& m, Complex< T >& sum ) noexcept
{
    if constexpr ( Conjugated )
    {
        sum.re += ( k[0] * p.re + k[1] * p.im ) + ( k[2] * m.re - k[3] * m.im );
        sum.im += ( k[0] * p.im - k[1] * p.re ) + ( k[2] * m.im + k[3] * m.re );
    }
    else
    {
        sum.re += ( k[0] * p.re + k[1] * p.im ) + ( k[2] * m.re + k[3] * m.im );
        sum.im += ( k[0] * p.im - k[1] * p.re ) + ( k[3] * m.re - k[2] * m.im );
    }
}

// The terms of order m for n = n0 .. N; ka, kg point to their products (spec 0012 "Evaluation").
template< bool Gradient, class T >
LUNORBIT_HD void add_column(
    const Columns< T >& col, std::size_t m, std::size_t n0, std::size_t n_last, const double*& ka, const double*& kg,
    Sums< T >& sum ) noexcept
{
    for ( std::size_t n = n0; n <= n_last; ++n )
    {
        const Complex< T >& e0 = col.m0[n + 1];
        if ( m == 0 )
        {
            add_pair< true >( ka, col.p1[n + 1], col.p1[n + 1], sum.xy );
        }
        else
        {
            add_pair< false >( ka, col.p1[n + 1], col.m1[n + 1], sum.xy );
        }
        sum.z += ka[4] * e0.re + ka[5] * e0.im;
        ka += acceleration_term_size;
        if constexpr ( Gradient )
        {
            const Complex< T >& e3 = col.m0[n + 2];
            sum.zz += kg[0] * e3.re + kg[1] * e3.im;
            if ( m == 0 )
            {
                add_pair< true >( kg + 2, col.p1[n + 2], col.p1[n + 2], sum.xz_yz );
                add_pair< true >( kg + 6, col.p2[n + 2], col.p2[n + 2], sum.xx_yy );
            }
            else if ( m == 1 )
            {
                add_pair< false >( kg + 2, col.p1[n + 2], col.m1[n + 2], sum.xz_yz );
                add_pair< true >( kg + 6, col.p2[n + 2], col.m0[n + 2], sum.xx_yy );
            }
            else
            {
                add_pair< false >( kg + 2, col.p1[n + 2], col.m1[n + 2], sum.xz_yz );
                add_pair< false >( kg + 6, col.p2[n + 2], col.m2[n + 2], sum.xx_yy );
            }
            kg += gradient_term_size;
        }
    }
}

// The sums over 2 <= n <= N, m <= min(n, M): columns m = 0 .. M, each with its neighbours up to m + 2 filled. `rates`:
// the same sums of the coefficients' yearly rates (spec 0012 (13)), from the same columns; nothing added without them.
template< bool Gradient, class T >
[[nodiscard]] LUNORBIT_HD Sums< T > field_sums(
    const GravityFieldView& f, const Vec3< T >& r, Sums< T >& rates ) noexcept
{
    const std::size_t n_max = f.degree + ( Gradient ? 2 : 1 );
    const std::size_t m_last = f.order + ( Gradient ? 2 : 1 ); // the highest column needed
    const T r2 = r[0] * r[0] + r[1] * r[1] + r[2] * r[2];
    const T rr = sqrt( r2 );
    const T k = f.radius / r2;
    const Scaled< T > q{ .e00 = f.radius / rr, .x = r[0] * k, .y = r[1] * k, .z = r[2] * k, .rho = f.radius * k };

    Window< T > w;
    Complex< T > sectoral{ q.e00, T{ 0.0 } }; // E of the next column to fill
    std::size_t filled = 0;                   // columns 0 .. filled - 1 are in the window
    const auto fill_to = [&]( std::size_t last )
    {
        while ( filled <= last && filled <= m_last )
        {
            const bool pair = filled + 1 <= m_last;
            const Complex< T > next = next_sectoral( q, sectoral, filled );
            fill_columns( f, q, w, filled, n_max, sectoral, next, pair );
            sectoral = pair ? next_sectoral( q, next, filled + 1 ) : next;
            filled += pair ? 2 : 1;
        }
    };
    const auto column = [&]( std::size_t m )
    { return static_cast< const Complex< T >* >( w.column[m % window_columns].data() ); };
    const double* ka = f.acceleration.data();
    const double* kg = f.gradient.data();
    const double* ra = f.rate_acceleration.data();
    const double* rg = f.rate_gradient.data();
    Sums< T > sum;
    for ( std::size_t m = 0; m <= f.order; ++m )
    {
        fill_to( m + ( Gradient ? 2 : 1 ) );
        Columns< T > col{ .m0 = column( m ), .p1 = column( m + 1 ) };
        if ( m >= 1 )
        {
            col.m1 = column( m - 1 );
        }
        if constexpr ( Gradient )
        {
            col.p2 = column( m + 2 );
            if ( m >= 2 )
            {
                col.m2 = column( m - 2 );
            }
        }
        const std::size_t first = m < 2 ? 2 : m;
        add_column< Gradient >( col, m, first, f.degree, ka, kg, sum );
        if ( m <= f.rate_order ) // no term of it where rate_degree is 0
        {
            add_column< Gradient >( col, m, first, f.rate_degree, ra, rg, rates );
        }
    }
    return sum;
}

// sum += years * rates.
template< class T, class Y >
LUNORBIT_HD void add_rates( Sums< T >& sum, const Sums< T >& rates, const Y& years ) noexcept
{
    sum.xy.re += years * rates.xy.re;
    sum.xy.im += years * rates.xy.im;
    sum.z += years * rates.z;
    sum.zz += years * rates.zz;
    sum.xz_yz.re += years * rates.xz_yz.re;
    sum.xz_yz.im += years * rates.xz_yz.im;
    sum.xx_yy.re += years * rates.xx_yy.re;
    sum.xx_yy.im += years * rates.xx_yy.im;
}

} // namespace detail::gravity_field_impl

// The tables of a view (spec 0012 (3)-(6), "Evaluation"), into spans the caller sizes: the host's fields
// (host/gravity_field.hpp) and the solid tides' field of degree 4 built at each evaluation (spec 0016).

// Eq. (3): alpha_nm, beta_nm for n <= n_max (triangular, triangle_index( n_max, n_max ) + 1 each, zeroed).
LUNORBIT_HD inline void recursion_coefficients(
    std::size_t n_max, std::span< double > alpha, std::span< double > beta ) noexcept
{
    for ( std::size_t n = 1; n <= n_max; ++n )
    {
        for ( std::size_t m = 0; m < n; ++m )
        {
            const auto dn = static_cast< double >( n );
            const auto dm = static_cast< double >( m );
            alpha[triangle_index( n, m )] =
                sqrt( ( 2.0 * dn - 1.0 ) * ( 2.0 * dn + 1.0 ) / ( ( dn - dm ) * ( dn + dm ) ) );
            if ( n >= m + 2 )
            {
                beta[triangle_index( n, m )] = sqrt(
                    ( 2.0 * dn + 1.0 ) * ( dn + dm - 1.0 ) * ( dn - dm - 1.0 ) /
                    ( ( 2.0 * dn - 3.0 ) * ( dn + dm ) * ( dn - dm ) ) );
            }
        }
    }
}

// Eqs. (4)-(6): z_nm, p_nm, q_nm for n <= n_max (triangular, zeroed).
LUNORBIT_HD inline void derivative_factors(
    std::size_t n_max, std::span< double > dz, std::span< double > dp, std::span< double > dq ) noexcept
{
    for ( std::size_t n = 0; n <= n_max; ++n )
    {
        for ( std::size_t m = 0; m <= n; ++m )
        {
            const auto dn = static_cast< double >( n );
            const auto dm = static_cast< double >( m );
            const std::size_t i = triangle_index( n, m );
            const double ratio = ( 2.0 * dn + 1.0 ) / ( 2.0 * dn + 3.0 );
            dz[i] = -sqrt( ratio * ( dn + dm + 1.0 ) * ( dn - dm + 1.0 ) );
            dp[i] = -sqrt( ( m == 0 ? 0.5 : 1.0 ) * ratio * ( dn + dm + 1.0 ) * ( dn + dm + 2.0 ) );
            if ( m >= 1 )
            {
                dq[i] = sqrt( ( m == 1 ? 2.0 : 1.0 ) * ratio * ( dn - dm + 1.0 ) * ( dn - dm + 2.0 ) );
            }
        }
    }
}

// The number of terms (n, m), 2 <= n <= degree, m <= min( n, order ), of a view.
[[nodiscard]] LUNORBIT_HD constexpr std::size_t field_terms( std::size_t degree, std::size_t order ) noexcept
{
    std::size_t count = 0;
    for ( std::size_t m = 0; m <= order; ++m )
    {
        count += degree + 1 - ( m < 2 ? 2 : m );
    }
    return count;
}

// Spec 0012 "Evaluation": per term in evaluation order, the products of C, S (triangular) with the factors of eqs.
// (8), (9); pairs as { alpha C / 2, alpha S / 2, beta C / 2, beta S / 2 }. The spans hold field_terms() times
// acceleration_term_size and gradient_term_size doubles; an empty gradient span: the acceleration products only.
LUNORBIT_HD inline void term_products(
    std::size_t degree, std::size_t order, std::span< const double > c, std::span< const double > s,
    std::span< const double > dz, std::span< const double > dp, std::span< const double > dq,
    std::span< double > acceleration, std::span< double > gradient ) noexcept
{
    std::size_t ia = 0;
    std::size_t ig = 0;
    const auto pair = []( std::span< double > out, std::size_t& at, double ci, double si, double alpha, double beta )
    {
        out[at] = 0.5 * alpha * ci;
        out[at + 1] = 0.5 * alpha * si;
        out[at + 2] = 0.5 * beta * ci;
        out[at + 3] = 0.5 * beta * si;
        at += 4;
    };
    for ( std::size_t m = 0; m <= order; ++m )
    {
        for ( std::size_t n = ( m < 2 ? 2 : m ); n <= degree; ++n )
        {
            const std::size_t i = triangle_index( n, m );
            const std::size_t i1 = triangle_index( n + 1, m );
            const double ci = c[i];
            const double si = s[i];
            // Acceleration: D_plus with p_nm; D_minus with q_nm (m >= 1) or p_n0 (m = 0); D_z with z_nm.
            pair( acceleration, ia, ci, si, dp[i], m == 0 ? dp[i] : dq[i] );
            acceleration[ia] = dz[i] * ci;
            acceleration[ia + 1] = dz[i] * si;
            ia += 2;
            if ( gradient.empty() )
            {
                continue;
            }
            // Gradient: D_z D_z; D_plus D_z and D_minus D_z; D_plus D_plus and D_minus D_minus.
            const double zz = dz[i] * dz[i1];
            gradient[ig] = zz * ci;
            gradient[ig + 1] = zz * si;
            ig += 2;
            const double pz = dz[i] * dp[i1];
            pair( gradient, ig, ci, si, pz, m == 0 ? pz : dz[i] * dq[i1] );
            const double pp = dp[i] * dp[i1 + 1];
            double mm = pp; // m = 0
            if ( m >= 2 )
            {
                mm = dq[i] * dq[i1 - 1];
            }
            else if ( m == 1 )
            {
                mm = dq[i] * dp[i1 - 1];
            }
            pair( gradient, ig, ci, si, pp, mm );
        }
    }
}

// The years of a field's rates (spec 0012).
inline constexpr double seconds_per_year = 365.25 * 86400.0;

// Spec 0012 (13): the years from the field's epoch at t_ref + dt; 0 for a field without rates to follow.
[[nodiscard]] LUNORBIT_HD inline double rate_years(
    const GravityFieldView& f, const time_frames::Epoch< time_frames::TimeScale::TDB >& t_ref, double dt ) noexcept
{
    return f.rate_degree == 0 ? 0.0 : ( ( t_ref - f.epoch ).to_seconds() + dt ) / seconds_per_year;
}

// Eq. (8): the acceleration of the field's terms of degree 2 .. N [km/s^2] at r (body-fixed, km), in T, with the
// coefficients `years` after the field's epoch (rate_years; a double, or a T).
// Precondition: the view's tables match its degree and order, degree <= max_field_degree, r != 0.
template< math::Real T, class Y = double >
[[nodiscard]] LUNORBIT_HD Vec3< T > field_acceleration(
    const GravityFieldView& f, const Vec3< T >& r, const Y& years = Y{ 0.0 } ) noexcept
{
    detail::gravity_field_impl::Sums< T > rates;
    auto sum = detail::gravity_field_impl::field_sums< false >( f, r, rates );
    if ( f.rate_degree > 0 )
    {
        detail::gravity_field_impl::add_rates( sum, rates, years );
    }
    const double a = f.gm / ( f.radius * f.radius );
    return Vec3< T >{ a * sum.xy.re, a * sum.xy.im, a * sum.z };
}

struct FieldAccelerationGradient
{
    Vec3d a{ Vec3d::Zero() };
    Mat3d g{ Mat3d::Zero() };    // d a / d r = the Hessian of the potential [1/s^2]
    Vec3d rate{ Vec3d::Zero() }; // the acceleration of the coefficients' rates [km/s^2 per year]
};

// Eqs. (8) and (9): the acceleration (bitwise as field_acceleration< double >) and its gradient, `years` as there.
[[nodiscard]] LUNORBIT_HD inline FieldAccelerationGradient field_acceleration_gradient(
    const GravityFieldView& f, const Vec3d& r, double years = 0.0 ) noexcept
{
    const double a = f.gm / ( f.radius * f.radius );
    const double b = a / f.radius;
    FieldAccelerationGradient out;
    detail::gravity_field_impl::Sums< double > rates;
    auto sum = detail::gravity_field_impl::field_sums< true >( f, r, rates );
    if ( f.rate_degree > 0 )
    {
        detail::gravity_field_impl::add_rates( sum, rates, years );
        out.rate = Vec3d{ a * rates.xy.re, a * rates.xy.im, a * rates.z };
    }
    out.a = Vec3d{ a * sum.xy.re, a * sum.xy.im, a * sum.z };
    const double zz = b * sum.zz;
    const double xx_minus_yy = b * sum.xx_yy.re;
    const double xy = 0.5 * b * sum.xx_yy.im;
    const double xx = 0.5 * ( -zz + xx_minus_yy ); // U_xx + U_yy = -U_zz (Laplace)
    const double yy = 0.5 * ( -zz - xx_minus_yy );
    const double xz = b * sum.xz_yz.re;
    const double yz = b * sum.xz_yz.im;
    out.g( 0, 0 ) = xx;
    out.g( 0, 1 ) = xy;
    out.g( 0, 2 ) = xz;
    out.g( 1, 0 ) = xy;
    out.g( 1, 1 ) = yy;
    out.g( 1, 2 ) = yz;
    out.g( 2, 0 ) = xz;
    out.g( 2, 1 ) = yz;
    out.g( 2, 2 ) = zz;
    return out;
}

} // namespace lunorbit::dynamics
