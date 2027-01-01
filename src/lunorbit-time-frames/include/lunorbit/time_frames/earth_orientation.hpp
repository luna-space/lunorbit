// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Earth orientation (spec 0011), tier K: evaluation of a table of Chebyshev series of the slowly varying
// quantities (the CIP coordinates X, Y and the CIO locator s, UT1 - TDB, the pole coordinates, TDB - TT), built on
// the host (host/earth_orientation.hpp), and the CIO-based transformation ITRF -> ICRF of the IERS Conventions
// 2010, eqs. (3)-(6). Generic over the time offset Dt: a Dual seeded on dt gives the rotation rate and epoch
// partials.
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>

#include "lunorbit/config.hpp"
#include "lunorbit/expected.hpp"
#include "lunorbit/math/chebyshev.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/real.hpp"
#include "lunorbit/time_frames/axes.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/spk.hpp"
#include "lunorbit/time_frames/time_error.hpp"

namespace lunorbit::time_frames
{

// The quantities of the table, in the order of the coefficients of each interval.
enum class EarthOrientationQuantity : std::uint8_t
{
    X,           // CIP X with dX [rad]
    Y,           // CIP Y with dY [rad]
    S,           // CIO locator s [rad]
    Ut1MinusTdb, // UT1 - TDB [s] (continuous across leap seconds)
    Xp,          // pole x [rad]
    Yp,          // pole y [rad]
    TdbMinusTt,  // TDB - TT [s]
};
inline constexpr std::size_t earth_orientation_quantities = 7;

// The tier-K view of a table: `count` intervals of `interval` seconds from `start` (TDB), each with
// earth_orientation_quantities Chebyshev series of `degree` (coefficients [interval][quantity][k]).
// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
struct EarthOrientationTable
{
    Epoch< TimeScale::TDB > start{};
    std::int64_t interval{ 86400 }; // whole seconds
    std::size_t degree{ 0 };
    std::size_t count{ 0 };
    std::span< const double > coefficients{};
};
// NOLINTEND(readability-redundant-member-init)

template< math::Real Dt >
struct EarthOrientationValues
{
    Dt x{ 0.0 };
    Dt y{ 0.0 };
    Dt s{ 0.0 };
    Dt ut1_minus_tdb{ 0.0 };
    Dt xp{ 0.0 };
    Dt yp{ 0.0 };
    Dt tdb_minus_tt{ 0.0 };
};

namespace detail::earth_orientation_impl
{

inline constexpr double seconds_per_day = 86400.0;
inline constexpr double seconds_per_century = 36525.0 * 86400.0;
inline constexpr double two_pi = 2.0 * pi;
inline constexpr double radians_per_arcsecond = pi / 648000.0;
inline constexpr double s_prime_rate = -47e-6 * radians_per_arcsecond; // s' per century [rad], spec 0011 (4)

template< math::Real Dt >
[[nodiscard]] LUNORBIT_HD Dt floor_primal( const Dt& x ) noexcept
{
    return Dt{ std::floor( math::primal( x ) ) };
}

} // namespace detail::earth_orientation_impl

// The seven quantities at t_ref + dt (spec 0011, "The table"): the interval from the exact duration since the
// start, then the Chebyshev sums in Dt.
template< math::Real Dt >
[[nodiscard]] LUNORBIT_HD Expected< EarthOrientationValues< Dt >, TimeError > earth_orientation_values(
    const EarthOrientationTable& table, const Epoch< TimeScale::TDB >& t_ref, const Dt& dt ) noexcept
{
    const SplitSeconds u = ( t_ref - table.start ).split();
    const auto h = static_cast< double >( table.interval );
    const double x = u.whole + ( u.fraction + math::primal( dt ) );
    const double span = h * static_cast< double >( table.count );
    const bool inside = x >= 0.0 && x <= span; // false for NaN
    if ( !inside || table.count == 0 )
    {
        return Unexpected{ TimeError::OutsideEarthOrientationTable };
    }
    auto k = static_cast< std::size_t >( std::floor( x / h ) );
    if ( k >= table.count )
    {
        k = table.count - 1; // the end of the span belongs to the last interval
    }
    const double start_of_interval = h * static_cast< double >( k ); // exact: whole seconds below 2^53
    const Dt local = Dt{ u.whole - start_of_interval } + ( Dt{ u.fraction } + dt );
    const Dt tau = local * ( 2.0 / h ) - 1.0;
    const std::size_t n = table.degree + 1;
    const double* c = table.coefficients.data() + k * earth_orientation_quantities * n;
    const auto sum = [&]( EarthOrientationQuantity q )
    { return math::chebyshev_sum( c + static_cast< std::size_t >( q ) * n, n, tau ); };
    return EarthOrientationValues< Dt >{ .x = sum( EarthOrientationQuantity::X ),
                                         .y = sum( EarthOrientationQuantity::Y ),
                                         .s = sum( EarthOrientationQuantity::S ),
                                         .ut1_minus_tdb = sum( EarthOrientationQuantity::Ut1MinusTdb ),
                                         .xp = sum( EarthOrientationQuantity::Xp ),
                                         .yp = sum( EarthOrientationQuantity::Yp ),
                                         .tdb_minus_tt = sum( EarthOrientationQuantity::TdbMinusTt ) };
}

// Spec 0011 (5): the Earth rotation angle [rad, in [0, 2 pi)] for the UT1 Julian date 2451545.0 + n + f, with n
// whole days (exact) and f the fraction, as ERFA's eraEra00 splits it.
template< math::Real Dt >
[[nodiscard]] LUNORBIT_HD Dt earth_rotation_angle( double whole_days, const Dt& fraction ) noexcept
{
    using namespace detail::earth_orientation_impl;
    const double base = 0.7790572732640 + 0.00273781191135448 * whole_days;
    const Dt turns = ( fraction + ( base - std::floor( base ) ) ) + 0.00273781191135448 * fraction;
    constexpr double turn = two_pi; // a local copy: dual operators take references, which device code cannot bind
    return turn * ( turns - floor_primal( turns ) );
}

// Spec 0011 (4): the TIO locator s' [rad] at t TT centuries since J2000.0.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD T tio_locator( const T& t ) noexcept
{
    constexpr double rate = detail::earth_orientation_impl::s_prime_rate; // local, as in earth_rotation_angle
    return rate * t;
}

namespace detail::earth_orientation_impl
{

// The Earth rotation angle [rad] at t_ref + dt from UT1 - TDB, and the TT centuries since J2000.0 (as TDB: the 1.7 ms
// of TDB - TT change s' by 3e-23 rad and the sidereal time by 2e-14 rad).
template< math::Real Dt >
struct AngleAndCenturies
{
    Dt theta{ 0.0 };
    Dt t{ 0.0 };
};

template< math::Real Dt >
[[nodiscard]] LUNORBIT_HD AngleAndCenturies< Dt > angle_and_centuries(
    const Epoch< TimeScale::TDB >& t_ref, const Dt& dt, const Dt& ut1_minus_tdb ) noexcept
{
    // UT1 Julian date - 2451545.0 = ( d_TDB - 43 200 s + (UT1 - TDB) ) / 86 400 s, split into whole days.
    const SplitSeconds et = spk_time( t_ref );
    constexpr double day = seconds_per_day; // local copies, as in earth_rotation_angle
    constexpr double century = seconds_per_century;
    const double whole_days = std::floor( et.whole / day );
    const Dt fraction = ( Dt{ et.whole - whole_days * day } + ( Dt{ et.fraction } + dt ) + ut1_minus_tdb ) / day;
    return { .theta = earth_rotation_angle( whole_days, fraction ),
             .t = ( Dt{ et.whole } + ( Dt{ et.fraction } + dt ) ) / century };
}

} // namespace detail::earth_orientation_impl

// Spec 0011 (3)-(6): the rotation Q R W at t_ref + dt, mapping ITRF components to ICRF components.
template< math::Real Dt >
[[nodiscard]] LUNORBIT_HD Expected< Mat3< Dt >, TimeError > icrf_from_itrf(
    const EarthOrientationTable& table, const Epoch< TimeScale::TDB >& t_ref, const Dt& dt ) noexcept
{
    using namespace detail::earth_orientation_impl;
    const auto v = earth_orientation_values( table, t_ref, dt );
    if ( !v )
    {
        return Unexpected{ v.error() };
    }
    const auto [theta, t] = angle_and_centuries( t_ref, dt, v->ut1_minus_tdb );
    const Dt s_prime = tio_locator( t );

    const Dt& x = v->x;
    const Dt& y = v->y;
    const Dt a = 1.0 / ( 1.0 + sqrt( 1.0 - ( x * x + y * y ) ) );
    Mat3< Dt > q;
    q( 0, 0 ) = 1.0 - a * x * x;
    q( 0, 1 ) = -( a * x * y );
    q( 0, 2 ) = x;
    q( 1, 0 ) = -( a * x * y );
    q( 1, 1 ) = 1.0 - a * y * y;
    q( 1, 2 ) = y;
    q( 2, 0 ) = -x;
    q( 2, 1 ) = -y;
    q( 2, 2 ) = 1.0 - a * ( x * x + y * y );
    q = detail::axes_impl::product( q, rotation_z( v->s ) );
    const Mat3< Dt > w = detail::axes_impl::product(
        detail::axes_impl::product( rotation_z( -s_prime ), rotation_y( v->xp ) ), rotation_x( v->yp ) );
    return detail::axes_impl::product( detail::axes_impl::product( q, rotation_z( -theta ) ), w );
}

// The celestial intermediate pole (CIP) in ICRF at t_ref + dt: spec 0011 (6)'s Q's third column ( X, Y, 1 - a ( X^2 +
// Y^2 ) ), the pole of the true equator of date (precession and nutation). ITRF's z is off it by the polar motion and
// turns about it once a day (0.4" in 2026: a daily circle of 1.9e-6 rad); the axes of spec 0032 section 7.1 and spec
// 0028 (18)'s frame take this pole.
template< math::Real Dt >
[[nodiscard]] LUNORBIT_HD Expected< Vec3< Dt >, TimeError > celestial_pole(
    const EarthOrientationTable& table, const Epoch< TimeScale::TDB >& t_ref, const Dt& dt ) noexcept
{
    const auto v = earth_orientation_values( table, t_ref, dt );
    if ( !v )
    {
        return Unexpected{ v.error() };
    }
    const Dt& x = v->x;
    const Dt& y = v->y;
    const Dt a = 1.0 / ( 1.0 + sqrt( 1.0 - ( x * x + y * y ) ) );
    return Vec3< Dt >{ x, y, 1.0 - a * ( x * x + y * y ) };
}

// R and R_dot (per second) of ITRF -> ICRF at t_ref + dt, in T: the rate from a Dual in dt (as iau_transform).
template< math::Real T = double >
[[nodiscard]] LUNORBIT_HD Expected< AxesTransform< T >, TimeError > itrf_to_icrf(
    const EarthOrientationTable& table, const Epoch< TimeScale::TDB >& t_ref, const T& dt = T{ 0.0 } ) noexcept
{
    using D = math::Dual< T, math::Static< 1 > >;
    const auto r = icrf_from_itrf( table, t_ref, D::variable( dt, 0 ) );
    if ( !r )
    {
        return Unexpected{ r.error() };
    }
    AxesTransform< T > out;
    for ( int i = 0; i < 3; ++i )
    {
        for ( int j = 0; j < 3; ++j )
        {
            out.r( i, j ) = ( *r )( i, j ).v;
            out.r_dot( i, j ) = ( *r )( i, j ).d[0];
        }
    }
    return out;
}

// TDB - TT [s] at t_ref + dt (spec 0011 (2), from the table).
template< math::Real Dt >
[[nodiscard]] LUNORBIT_HD Expected< Dt, TimeError > tdb_minus_tt(
    const EarthOrientationTable& table, const Epoch< TimeScale::TDB >& t_ref, const Dt& dt ) noexcept
{
    const auto v = earth_orientation_values( table, t_ref, dt );
    if ( !v )
    {
        return Unexpected{ v.error() };
    }
    return v->tdb_minus_tt;
}

// Spec 0011 (8), IERS 2010 eq. (5.43): the Delaunay arguments l, l', F, D, Omega as polynomials in t TT centuries:
// the degrees at t = 0, then the coefficients of t .. t^4 [arcsec]. The host's CIP series use them too.
inline constexpr std::array< std::array< double, 5 >, 5 > delaunay_polynomials{ {
    { 134.96340251, 1717915923.2178, 31.8792, 0.051635, -0.00024470 },
    { 357.52910918, 129596581.0481, -0.5532, 0.000136, -0.00001149 },
    { 93.27209062, 1739527262.8478, -12.7512, -0.001037, 0.00000417 },
    { 297.85019547, 1602961601.2090, -6.3706, 0.006593, -0.00003169 },
    { 125.04455501, -6962890.5431, 7.4722, 0.007702, -0.00005939 },
} };

// The Delaunay arguments [rad] at t TT centuries, in T, each in [0, 2 pi) by its primal turns (spec 0016, Step 2).
template< math::Real T >
[[nodiscard]] LUNORBIT_HD std::array< T, 5 > delaunay_arguments( const T& t ) noexcept
{
    using namespace detail::earth_orientation_impl;
    constexpr double turn_arcsec = 1296000.0;
    constexpr double turn = two_pi;
    constexpr auto polynomials = delaunay_polynomials; // a local copy for device code
    std::array< T, 5 > out{};
    for ( std::size_t k = 0; k < 5; ++k )
    {
        const auto& c = polynomials[k];
        const T arcsec = c[0] * 3600.0 + t * ( c[1] + t * ( c[2] + t * ( c[3] + t * c[4] ) ) );
        const T turns = arcsec / turn_arcsec;
        out[k] = turn * ( turns - floor_primal( turns ) );
    }
    return out;
}

// The Earth's rotation for the solid tides (spec 0016) at t_ref + dt: the Greenwich mean sidereal time of IERS 2010
// eq. (5.32) [rad, the Earth rotation angle plus the polynomial, not reduced], the TT centuries since J2000.0 (as in
// the rotation), and the pole x_p, y_p [rad].
template< math::Real Dt >
struct SiderealValues
{
    Dt gmst{ 0.0 };
    Dt t{ 0.0 };
    Dt xp{ 0.0 };
    Dt yp{ 0.0 };
};

template< math::Real Dt >
[[nodiscard]] LUNORBIT_HD Expected< SiderealValues< Dt >, TimeError > sidereal_values(
    const EarthOrientationTable& table, const Epoch< TimeScale::TDB >& t_ref, const Dt& dt ) noexcept
{
    using namespace detail::earth_orientation_impl;
    const auto v = earth_orientation_values( table, t_ref, dt );
    if ( !v )
    {
        return Unexpected{ v.error() };
    }
    const auto [theta, t] = angle_and_centuries( t_ref, dt, v->ut1_minus_tdb );
    constexpr double as = radians_per_arcsecond;
    const Dt polynomial =
        0.014506 +
        t * ( 4612.156534 + t * ( 1.3915817 + t * ( -0.00000044 + t * ( -0.000029956 - 0.0000000368 * t ) ) ) );
    return SiderealValues< Dt >{ .gmst = theta + as * polynomial, .t = t, .xp = v->xp, .yp = v->yp };
}

} // namespace lunorbit::time_frames
