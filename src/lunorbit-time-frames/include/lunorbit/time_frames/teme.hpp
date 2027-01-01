// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// TEME, SGP4's frame (spec 0023 (1), (2)), tier K: the true equator and mean equinox of date, reached from ITRF
// through the pseudo-Earth-fixed frame as Vallado et al. (2006, appendix C) do: the IAU 1982 sidereal time from UT1,
// the polar motion of spec 0011's table, the Earth's rate as a constant.
#include <cmath>

#include "lunorbit/config.hpp"
#include "lunorbit/expected.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/real.hpp"
#include "lunorbit/time_frames/axes.hpp"
#include "lunorbit/time_frames/earth_orientation.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/time_error.hpp"

namespace lunorbit::time_frames
{

// The Earth's rate in TEME's velocity rule [rad/s] (Vallado et al. 2006, teme2ecef; the length of day left out: it
// changes the velocity by under 1e-9 km/s).
inline constexpr double teme_earth_rate = 7.292115146706979e-5;

// The IAU 1982 Greenwich mean sidereal time [rad, in [0, 2 pi)] for the UT1 Julian date 2451545.0 + n + f, n whole
// days, f the fraction, split as ERFA's eraGmst82 splits it: the day's fraction in seconds kept apart from the
// centuries' polynomial, so that no digits are lost.
template< math::Real Dt >
[[nodiscard]] LUNORBIT_HD Dt gmst82( double whole_days, const Dt& fraction ) noexcept
{
    using namespace detail::earth_orientation_impl;
    constexpr double a = 24110.54841 - 43200.0; // s: the constant from 0h UT1, the Julian date counting from noon
    constexpr double b = 8640184.812866;        // s per century
    constexpr double c = 0.093104;
    constexpr double d = -6.2e-6;
    const Dt t = ( Dt{ whole_days } + fraction ) / 36525.0;
    const Dt seconds = ( a + ( b + ( c + d * t ) * t ) * t ) + seconds_per_day * fraction;
    constexpr double turn = two_pi; // local copies, as in earth_rotation_angle
    const Dt turns = seconds / seconds_per_day;
    return turn * ( turns - floor_primal( turns ) );
}

// Spec 0023 (1), (2): TEME -> ITRF at t_ref + dt: positions r_ITRF = R r_TEME, velocities v_ITRF = R v_TEME +
// R_dot r_TEME, with R = W^T R3( theta ), theta the IAU 1982 sidereal time, W spec 0011's polar motion (ITRF ->
// TIRS) and R_dot = W^T dR3/dt at the constant rate teme_earth_rate.
template< math::Real Dt = double >
[[nodiscard]] LUNORBIT_HD Expected< AxesTransform< Dt >, TimeError > itrf_from_teme(
    const EarthOrientationTable& table, const Epoch< TimeScale::TDB >& t_ref, const Dt& dt = Dt{ 0.0 } ) noexcept
{
    using namespace detail::earth_orientation_impl;
    const auto v = earth_orientation_values( table, t_ref, dt );
    if ( !v )
    {
        return Unexpected{ v.error() };
    }
    // UT1 Julian date - 2451545.0 split into whole days and a fraction, as for the Earth rotation angle.
    const SplitSeconds et = spk_time( t_ref );
    constexpr double day = seconds_per_day;
    constexpr double century = seconds_per_century;
    const double whole_days = std::floor( et.whole / day );
    const Dt fraction = ( Dt{ et.whole - whole_days * day } + ( Dt{ et.fraction } + dt ) + v->ut1_minus_tdb ) / day;
    const Dt theta = gmst82( whole_days, fraction );
    const Dt s_prime = tio_locator( ( Dt{ et.whole } + ( Dt{ et.fraction } + dt ) ) / century );
    const Mat3< Dt > w = detail::axes_impl::product(
        detail::axes_impl::product( rotation_z( -s_prime ), rotation_y( v->xp ) ), rotation_x( v->yp ) );
    const Mat3< Dt > r3 = rotation_z( theta );
    // dR3( theta ) / dt = rate [ -sin, cos, 0; -cos, -sin, 0; 0, 0, 0 ].
    const Dt c = cos( theta );
    const Dt s = sin( theta );
    constexpr double rate = teme_earth_rate;
    Mat3< Dt > r3_dot;
    r3_dot( 0, 0 ) = -rate * s;
    r3_dot( 0, 1 ) = rate * c;
    r3_dot( 0, 2 ) = Dt{ 0.0 };
    r3_dot( 1, 0 ) = -rate * c;
    r3_dot( 1, 1 ) = -rate * s;
    r3_dot( 1, 2 ) = Dt{ 0.0 };
    r3_dot( 2, 0 ) = Dt{ 0.0 };
    r3_dot( 2, 1 ) = Dt{ 0.0 };
    r3_dot( 2, 2 ) = Dt{ 0.0 };
    Mat3< Dt > wt;
    for ( int i = 0; i < 3; ++i )
    {
        for ( int j = 0; j < 3; ++j )
        {
            wt( i, j ) = w( j, i );
        }
    }
    return AxesTransform< Dt >{ .r = detail::axes_impl::product( wt, r3 ),
                                .r_dot = detail::axes_impl::product( wt, r3_dot ) };
}

// A TEME state [km, km/s] in ITRF, and back, with the transform of itrf_from_teme.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD Vec< T, 6 > itrf_state_from_teme(
    const AxesTransform< double >& m, const Vec< T, 6 >& x ) noexcept
{
    Vec< T, 6 > out;
    for ( int i = 0; i < 3; ++i )
    {
        T r{ 0.0 };
        T v{ 0.0 };
        for ( int j = 0; j < 3; ++j )
        {
            r = r + m.r( i, j ) * x[j];
            v = v + m.r( i, j ) * x[j + 3] + m.r_dot( i, j ) * x[j];
        }
        out[i] = r;
        out[i + 3] = v;
    }
    return out;
}

template< math::Real T >
[[nodiscard]] LUNORBIT_HD Vec< T, 6 > teme_state_from_itrf(
    const AxesTransform< double >& m, const Vec< T, 6 >& x ) noexcept
{
    // r_TEME = R^T r_ITRF; v_TEME = R^T ( v_ITRF - R_dot r_TEME ).
    Vec< T, 6 > out;
    for ( int i = 0; i < 3; ++i )
    {
        T r{ 0.0 };
        for ( int j = 0; j < 3; ++j )
        {
            r = r + m.r( j, i ) * x[j];
        }
        out[i] = r;
    }
    for ( int i = 0; i < 3; ++i )
    {
        T v{ 0.0 };
        for ( int j = 0; j < 3; ++j )
        {
            T rate{ 0.0 };
            for ( int k = 0; k < 3; ++k )
            {
                rate = rate + m.r_dot( j, k ) * out[k];
            }
            v = v + m.r( j, i ) * ( x[j + 3] - rate );
        }
        out[i + 3] = v;
    }
    return out;
}

} // namespace lunorbit::time_frames
