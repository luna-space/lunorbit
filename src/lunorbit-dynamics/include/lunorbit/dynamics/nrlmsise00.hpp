// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// NRLMSISE-00 (spec 0016, increment 2), tier K: GTD7D's effective total mass density for drag, translated from NRL's
// Fortran NRLMSISE-00.FOR (routines GTS7, GLOBE7, GLOB7S, DENSU, SPLINE, SPLINT, SPLINI, DNET, CCOR, CCOR2, GLATF,
// SCALH; ADR-0020 "Models reimplemented from published sources"). In double; generic over the scalar type for the
// derivatives; pure: the Fortran's COMMON blocks become values passed between the functions, its caching (VTST7)
// is dropped. Every switch is on and SW(9) = -1 (the Ap array; 1, the daily Ap, where `Input::daily_ap` asks: spec
// 0016 revision 4), so the switch factors are omitted. Heights from
// 72.5 km (GTS7's domain; GTD7's lower atmosphere is not translated: below, 72.5 km is used). The constants keep
// the Fortran's values (DGTR = 1.74533E-2 and the like are part of the model).
//
//   const double rho = nrlmsise00::density( view, input );   // kg/m^3
#include <array>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <span>

#include "lunorbit/config.hpp"
#include "lunorbit/math/real.hpp"

namespace lunorbit::dynamics::nrlmsise00
{

// The coefficients (nrlmsise00_data.hpp) as the model holds them: /PARM7/ (3 200), PTM (10), PDM (80), PAVGM (10).
// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit members
struct Coefficients
{
    std::span< const double > parm7{};
    std::span< const double > ptm{};
    std::span< const double > pdm{};
    std::span< const double > pavgm{};
};
// NOLINTEND(readability-redundant-member-init)

// GTD7D's inputs (spec 0016 (11)-(13)): the day of the year, the UT seconds of the day, the geodetic height [km],
// latitude and longitude [deg], the local solar time [h]; F10.7 of the previous day, its 81-day centred mean, the
// Ap array.
template< math::Real T >
struct Input
{
    int day{ 1 };
    T sec{ 0.0 };
    T alt{ 0.0 };
    T glat{ 0.0 };
    T glong{ 0.0 };
    T stl{ 0.0 };
    double f107a{ 150.0 };
    double f107{ 150.0 };
    std::array< double, 7 > ap{ 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0 };
    // The Fortran's SW(9) = 1 in place of -1: the magnetic activity from the daily Ap (ap[0]) alone, as other
    // flight dynamics software runs the model (spec 0016 revision 4).
    bool daily_ap{ false };
};

namespace detail
{

// The Fortran's arrays with its 1-based indices.
struct Tables
{
    const double* parm7;
    const double* ptm_;
    const double* pdm_;
    const double* pavgm_;

    [[nodiscard]] LUNORBIT_HD const double* pt() const noexcept { return parm7; }
    [[nodiscard]] LUNORBIT_HD const double* pd( int j ) const noexcept
    {
        return parm7 + 150 + std::ptrdiff_t{ j - 1 } * 150;
    }
    [[nodiscard]] LUNORBIT_HD const double* ps() const noexcept { return parm7 + 1500; }
    [[nodiscard]] LUNORBIT_HD double pdl( int i, int j ) const noexcept { return parm7[1650 + ( j - 1 ) * 25 + i - 1]; }
    [[nodiscard]] LUNORBIT_HD const double* ptl( int j ) const noexcept
    {
        return parm7 + 1700 + std::ptrdiff_t{ j - 1 } * 100;
    }
    [[nodiscard]] LUNORBIT_HD const double* pma( int j ) const noexcept
    {
        return parm7 + 2100 + std::ptrdiff_t{ j - 1 } * 100;
    }
    [[nodiscard]] LUNORBIT_HD double ptm( int i ) const noexcept { return ptm_[i - 1]; }
    [[nodiscard]] LUNORBIT_HD double pdm( int i, int j ) const noexcept { return pdm_[( j - 1 ) * 10 + i - 1]; }
};

// The Fortran's P(k) of an array.
[[nodiscard]] LUNORBIT_HD inline double at( const double* p, int k ) noexcept
{
    return p[k - 1];
}

// x^p for a variable exponent: pow in double; for duals x^p0 exp( ( p - p0 ) log x ) with p0 the primal of p,
// whose value is pow's bit for bit (the exponential's argument has the value 0).
template< math::Real T >
[[nodiscard]] LUNORBIT_HD T power( const T& x, const T& p ) noexcept
{
    if constexpr ( std::same_as< T, double > )
    {
        return std::pow( x, p );
    }
    else
    {
        const auto p0 = math::primal( p );
        return pow( x, p0 ) * exp( ( p - p0 ) * log( x ) );
    }
}

// The Fortran's constants, as functions: device code cannot read namespace-scope variables.
[[nodiscard]] LUNORBIT_HD constexpr double dgtr() noexcept
{
    return 1.74533E-2;
}
[[nodiscard]] LUNORBIT_HD constexpr double dr() noexcept
{
    return 1.72142E-2;
}
[[nodiscard]] LUNORBIT_HD constexpr double hr() noexcept
{
    return .2618;
}
[[nodiscard]] LUNORBIT_HD constexpr double sr() noexcept
{
    return 7.2722E-5;
}
[[nodiscard]] LUNORBIT_HD constexpr double rgas() noexcept
{
    return 831.4;
}

// COMMON /LPOLY/: the Legendre functions of the latitude, the local time's harmonics, the day, the F10.7 offsets,
// as GLOBE7 sets them for GLOB7S; APT(1) from the GLOBE7 call before (GTS7's TLB).
template< math::Real T >
struct Poly
{
    std::array< std::array< T, 4 >, 9 > plg{}; // plg[n - 1][m - 1] = PLG(n, m)
    T ctloc{ 0.0 };
    T stloc{ 0.0 };
    T c2tloc{ 0.0 };
    T s2tloc{ 0.0 };
    T c3tloc{ 0.0 };
    T s3tloc{ 0.0 };
    double day{ 0.0 };
    double df{ 0.0 };
    double dfa{ 0.0 };
    T apt1{ 0.0 };
    double apdf{ 0.0 };     // the daily Ap's function, with SW(9) = 1
    bool daily_ap{ false }; // SW(9) = 1
    T lat{ 0.0 };
    T lon{ 0.0 };
};

template< math::Real T >
[[nodiscard]] LUNORBIT_HD Poly< T > poly( const Input< T >& in ) noexcept
{
    Poly< T > l;
    const T c = sin( in.glat * dgtr() );
    const T s = cos( in.glat * dgtr() );
    const T c2 = c * c;
    const T c4 = c2 * c2;
    const T s2 = s * s;
    auto& p = l.plg;
    p[1][0] = c;
    p[2][0] = 0.5 * ( 3.0 * c2 - 1.0 );
    p[3][0] = 0.5 * ( 5.0 * c * c2 - 3.0 * c );
    p[4][0] = ( 35.0 * c4 - 30.0 * c2 + 3.0 ) / 8.0;
    p[5][0] = ( 63.0 * c2 * c2 * c - 70.0 * c2 * c + 15.0 * c ) / 8.0;
    p[6][0] = ( 11.0 * c * p[5][0] - 5.0 * p[4][0] ) / 6.0;
    p[1][1] = s;
    p[2][1] = 3.0 * c * s;
    p[3][1] = 1.5 * ( 5.0 * c2 - 1.0 ) * s;
    p[4][1] = 2.5 * ( 7.0 * c2 * c - 3.0 * c ) * s;
    p[5][1] = 1.875 * ( 21.0 * c4 - 14.0 * c2 + 1.0 ) * s;
    p[6][1] = ( 11.0 * c * p[5][1] - 6.0 * p[4][1] ) / 5.0;
    p[2][2] = 3.0 * s2;
    p[3][2] = 15.0 * s2 * c;
    p[4][2] = 7.5 * ( 7.0 * c2 - 1.0 ) * s2;
    p[5][2] = 3.0 * c * p[4][2] - 2.0 * p[3][2];
    p[6][2] = ( 11.0 * c * p[5][2] - 7.0 * p[4][2] ) / 4.0;
    p[7][2] = ( 13.0 * c * p[6][2] - 8.0 * p[5][2] ) / 5.0;
    p[3][3] = 15.0 * s2 * s;
    p[4][3] = 105.0 * s2 * s * c;
    p[5][3] = ( 9.0 * c * p[4][3] - 7.0 * p[3][3] ) / 2.0;
    p[6][3] = ( 11.0 * c * p[5][3] - 8.0 * p[4][3] ) / 3.0;
    l.stloc = sin( hr() * in.stl );
    l.ctloc = cos( hr() * in.stl );
    l.s2tloc = sin( 2.0 * hr() * in.stl );
    l.c2tloc = cos( 2.0 * hr() * in.stl );
    l.s3tloc = sin( 3.0 * hr() * in.stl );
    l.c3tloc = cos( 3.0 * hr() * in.stl );
    l.day = static_cast< double >( in.day );
    l.df = in.f107 - in.f107a;
    l.dfa = in.f107a - 150.0;
    l.daily_ap = in.daily_ap;
    l.lat = in.glat;
    l.lon = in.glong;
    return l;
}

// GLOBE7's G0, SUMEX and SG0 (Eqs. A24a-d): the 3-hour Ap function of the array.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD T sg0( const double* p, const std::array< double, 7 >& ap, const T& ex ) noexcept
{
    const double p25 = at( p, 25 ) < 1.E-4 ? 1.E-4 : at( p, 25 ); // the Fortran raises P(25) to 1E-4 in place
    const auto g0 = [&]( double a )
    {
        const double q = p25 < 0.0 ? -p25 : p25;
        return a - 4.0 + ( at( p, 26 ) - 1.0 ) * ( a - 4.0 + ( exp( -q * ( a - 4.0 ) ) - 1.0 ) / q );
    };
    const T ex2 = ex * ex;
    const T ex3 = ex2 * ex;
    const T ex4 = ex2 * ex2;
    const T ex8 = ex4 * ex4;
    const T ex12 = ex8 * ex4;
    const T ex19 = ex12 * ex4 * ex3;
    const T sumex = 1.0 + ( 1.0 - ex19 ) / ( 1.0 - ex ) * sqrt( ex );
    return ( g0( ap[1] ) + ( g0( ap[2] ) * ex + g0( ap[3] ) * ex2 + g0( ap[4] ) * ex3 +
                             ( g0( ap[5] ) * ex4 + g0( ap[6] ) * ex12 ) * ( 1.0 - ex8 ) / ( 1.0 - ex ) ) ) /
           sumex;
}

// GLOBE7: the G(L) function of the coefficients p, and its APT(1) (for GLOB7S).
template< math::Real T >
[[nodiscard]] LUNORBIT_HD T globe7( const double* p, Poly< T >& l, const Input< T >& in ) noexcept
{
    const auto pk = [&]( int k ) { return at( p, k ); }; // the Fortran's P(k)
    const auto& plg = l.plg;
    const double cd14 = cos( dr() * ( l.day - pk( 14 ) ) );
    const double cd18 = cos( 2.0 * dr() * ( l.day - pk( 18 ) ) );
    const double cd32 = cos( dr() * ( l.day - pk( 32 ) ) );
    const double cd39 = cos( 2.0 * dr() * ( l.day - pk( 39 ) ) );
    const double df = l.df;
    const double dfa = l.dfa;
    T t{ 0.0 };
    // F10.7 effect.
    t += pk( 20 ) * df * ( 1.0 + pk( 60 ) * dfa ) + pk( 21 ) * df * df + pk( 22 ) * dfa + pk( 30 ) * dfa * dfa;
    const double f1 = 1.0 + ( pk( 48 ) * dfa + pk( 20 ) * df + pk( 21 ) * df * df );
    const double f2 = 1.0 + ( pk( 50 ) * dfa + pk( 20 ) * df + pk( 21 ) * df * df );
    // Time independent.
    t += ( pk( 2 ) * plg[2][0] + pk( 3 ) * plg[4][0] + pk( 23 ) * plg[6][0] ) + ( pk( 15 ) * plg[2][0] ) * dfa +
         pk( 27 ) * plg[1][0];
    // Symmetrical annual, semiannual; asymmetrical annual, semiannual.
    t += pk( 19 ) * cd32;
    t += ( pk( 16 ) + pk( 17 ) * plg[2][0] ) * cd18;
    t += f1 * ( pk( 10 ) * plg[1][0] + pk( 11 ) * plg[3][0] ) * cd14;
    t += pk( 38 ) * plg[1][0] * cd39;
    // Diurnal.
    const T t71 = ( pk( 12 ) * plg[2][1] ) * cd14;
    const T t72 = ( pk( 13 ) * plg[2][1] ) * cd14;
    t += f2 * ( ( pk( 4 ) * plg[1][1] + pk( 5 ) * plg[3][1] + pk( 28 ) * plg[5][1] + t71 ) * l.ctloc +
                ( pk( 7 ) * plg[1][1] + pk( 8 ) * plg[3][1] + pk( 29 ) * plg[5][1] + t72 ) * l.stloc );
    // Semidiurnal.
    const T t81 = ( pk( 24 ) * plg[3][2] + pk( 36 ) * plg[5][2] ) * cd14;
    const T t82 = ( pk( 34 ) * plg[3][2] + pk( 37 ) * plg[5][2] ) * cd14;
    t += f2 * ( ( pk( 6 ) * plg[2][2] + pk( 42 ) * plg[4][2] + t81 ) * l.c2tloc +
                ( pk( 9 ) * plg[2][2] + pk( 43 ) * plg[4][2] + t82 ) * l.s2tloc );
    // Terdiurnal.
    t += f2 * ( ( pk( 40 ) * plg[3][3] + ( pk( 94 ) * plg[4][3] + pk( 47 ) * plg[6][3] ) * cd14 ) * l.s3tloc +
                ( pk( 41 ) * plg[3][3] + ( pk( 95 ) * plg[4][3] + pk( 49 ) * plg[6][3] ) * cd14 ) * l.c3tloc );
    // Magnetic activity from the daily Ap (SW(9) = 1): APDF, with P(44) raised to 1E-5 where it is negative.
    if ( in.daily_ap )
    {
        const double apd = in.ap[0] - 4.0;
        const double p44 = pk( 44 ) < 0.0 ? 1.E-5 : pk( 44 );
        l.apdf = apd + ( pk( 45 ) - 1.0 ) * ( apd + ( exp( -p44 * apd ) - 1.0 ) / p44 );
        t += l.apdf * ( pk( 33 ) + pk( 46 ) * plg[2][0] + pk( 35 ) * plg[4][0] +
                        ( pk( 101 ) * plg[1][0] + pk( 102 ) * plg[3][0] + pk( 103 ) * plg[5][0] ) * cd14 +
                        ( pk( 122 ) * plg[1][1] + pk( 123 ) * plg[3][1] + pk( 124 ) * plg[5][1] ) *
                            cos( hr() * ( in.stl - pk( 125 ) ) ) );
    }
    // Magnetic activity from the 3-hour Ap array (SW(9) = -1).
    const bool ap_terms = !in.daily_ap && pk( 52 ) != 0.0;
    if ( ap_terms )
    {
        const double p52 = pk( 52 ) < 0.0 ? -pk( 52 ) : pk( 52 );
        const T abs_lat = math::primal( l.lat ) < 0.0 ? -l.lat : l.lat;
        T exp1 = exp( -10800.0 * p52 / ( 1.0 + pk( 139 ) * ( 45.0 - abs_lat ) ) );
        if ( math::primal( exp1 ) > .99999 )
        {
            exp1 = T{ .99999 };
        }
        l.apt1 = sg0( p, in.ap, exp1 );
        t += l.apt1 * ( pk( 51 ) + pk( 97 ) * plg[2][0] + pk( 55 ) * plg[4][0] +
                        ( pk( 126 ) * plg[1][0] + pk( 127 ) * plg[3][0] + pk( 128 ) * plg[5][0] ) * cd14 +
                        ( pk( 129 ) * plg[1][1] + pk( 130 ) * plg[3][1] + pk( 131 ) * plg[5][1] ) *
                            cos( hr() * ( in.stl - pk( 132 ) ) ) );
    }
    // Longitudinal.
    const T clong = cos( dgtr() * in.glong );
    const T slong = sin( dgtr() * in.glong );
    t += ( 1.0 + pk( 81 ) * dfa ) *
         ( ( pk( 65 ) * plg[2][1] + pk( 66 ) * plg[4][1] + pk( 67 ) * plg[6][1] + pk( 104 ) * plg[1][1] +
             pk( 105 ) * plg[3][1] + pk( 106 ) * plg[5][1] +
             ( pk( 110 ) * plg[1][1] + pk( 111 ) * plg[3][1] + pk( 112 ) * plg[5][1] ) * cd14 ) *
               clong +
           ( pk( 91 ) * plg[2][1] + pk( 92 ) * plg[4][1] + pk( 93 ) * plg[6][1] + pk( 107 ) * plg[1][1] +
             pk( 108 ) * plg[3][1] + pk( 109 ) * plg[5][1] +
             ( pk( 113 ) * plg[1][1] + pk( 114 ) * plg[3][1] + pk( 115 ) * plg[5][1] ) * cd14 ) *
               slong );
    // UT and mixed UT, longitude.
    T t12 = ( 1.0 + pk( 96 ) * plg[1][0] ) * ( 1.0 + pk( 82 ) * dfa ) * ( 1.0 + pk( 120 ) * plg[1][0] * cd14 ) *
            ( ( pk( 69 ) * plg[1][0] + pk( 70 ) * plg[3][0] + pk( 71 ) * plg[5][0] ) *
              cos( sr() * ( in.sec - pk( 72 ) ) ) );
    t12 += ( pk( 77 ) * plg[3][2] + pk( 78 ) * plg[5][2] + pk( 79 ) * plg[7][2] ) *
           cos( sr() * ( in.sec - pk( 80 ) ) + 2.0 * dgtr() * in.glong ) * ( 1.0 + pk( 138 ) * dfa );
    t += t12;
    // UT, longitude, magnetic activity: the daily Ap's (SW(9) = 1), or the Ap array's.
    if ( in.daily_ap )
    {
        t += l.apdf * ( 1.0 + pk( 121 ) * plg[1][0] ) *
                 ( ( pk( 61 ) * plg[2][1] + pk( 62 ) * plg[4][1] + pk( 63 ) * plg[6][1] ) *
                   cos( dgtr() * ( in.glong - pk( 64 ) ) ) ) +
             l.apdf * ( pk( 116 ) * plg[1][1] + pk( 117 ) * plg[3][1] + pk( 118 ) * plg[5][1] ) * cd14 *
                 cos( dgtr() * ( in.glong - pk( 119 ) ) ) +
             l.apdf * ( pk( 84 ) * plg[1][0] + pk( 85 ) * plg[3][0] + pk( 86 ) * plg[5][0] ) *
                 cos( sr() * ( in.sec - pk( 76 ) ) );
    }
    if ( ap_terms )
    {
        t += l.apt1 * ( 1.0 + pk( 133 ) * plg[1][0] ) *
                 ( ( pk( 53 ) * plg[2][1] + pk( 99 ) * plg[4][1] + pk( 68 ) * plg[6][1] ) *
                   cos( dgtr() * ( in.glong - pk( 98 ) ) ) ) +
             l.apt1 * ( pk( 134 ) * plg[1][1] + pk( 135 ) * plg[3][1] + pk( 136 ) * plg[5][1] ) * cd14 *
                 cos( dgtr() * ( in.glong - pk( 137 ) ) ) +
             l.apt1 * ( pk( 56 ) * plg[1][0] + pk( 57 ) * plg[3][0] + pk( 58 ) * plg[5][0] ) *
                 cos( sr() * ( in.sec - pk( 59 ) ) );
    }
    return pk( 31 ) + t;
}

// GLOB7S: the lower atmosphere's G(L), from the state GLOBE7 left (the Legendre functions, APT(1)).
template< math::Real T >
[[nodiscard]] LUNORBIT_HD T glob7s( const double* p, const Poly< T >& l ) noexcept
{
    const auto pk = [&]( int k ) { return at( p, k ); }; // the Fortran's P(k)
    const auto& plg = l.plg;
    const double day = l.day;
    const double cd32 = cos( dr() * ( day - pk( 32 ) ) );
    const double cd18 = cos( 2.0 * dr() * ( day - pk( 18 ) ) );
    const double cd14 = cos( dr() * ( day - pk( 14 ) ) );
    const double cd39 = cos( 2.0 * dr() * ( day - pk( 39 ) ) );
    T t{ pk( 22 ) * l.dfa };
    t += pk( 2 ) * plg[2][0] + pk( 3 ) * plg[4][0] + pk( 23 ) * plg[6][0] + pk( 27 ) * plg[1][0] +
         pk( 15 ) * plg[3][0] + pk( 60 ) * plg[5][0];
    t += ( pk( 19 ) + pk( 48 ) * plg[2][0] + pk( 30 ) * plg[4][0] ) * cd32;
    t += ( pk( 16 ) + pk( 17 ) * plg[2][0] + pk( 31 ) * plg[4][0] ) * cd18;
    t += ( pk( 10 ) * plg[1][0] + pk( 11 ) * plg[3][0] + pk( 21 ) * plg[5][0] ) * cd14;
    t += ( pk( 38 ) * plg[1][0] ) * cd39;
    const T t71 = pk( 12 ) * plg[2][1] * cd14;
    const T t72 = pk( 13 ) * plg[2][1] * cd14;
    t += ( pk( 4 ) * plg[1][1] + pk( 5 ) * plg[3][1] + t71 ) * l.ctloc +
         ( pk( 7 ) * plg[1][1] + pk( 8 ) * plg[3][1] + t72 ) * l.stloc;
    const T t81 = ( pk( 24 ) * plg[3][2] + pk( 36 ) * plg[5][2] ) * cd14;
    const T t82 = ( pk( 34 ) * plg[3][2] + pk( 37 ) * plg[5][2] ) * cd14;
    t += ( pk( 6 ) * plg[2][2] + pk( 42 ) * plg[4][2] + t81 ) * l.c2tloc +
         ( pk( 9 ) * plg[2][2] + pk( 43 ) * plg[4][2] + t82 ) * l.s2tloc;
    t += pk( 40 ) * plg[3][3] * l.s3tloc + pk( 41 ) * plg[3][3] * l.c3tloc;
    if ( l.daily_ap ) // SW(9) = 1
    {
        t += l.apdf * ( pk( 33 ) + pk( 46 ) * plg[2][0] );
    }
    else // SW(9) = -1
    {
        t += pk( 51 ) * l.apt1 + pk( 97 ) * plg[2][0] * l.apt1;
    }
    t += ( 1.0 +
           plg[1][0] *
               ( pk( 81 ) * cos( dr() * ( day - pk( 82 ) ) ) + pk( 86 ) * cos( 2.0 * dr() * ( day - pk( 87 ) ) ) ) +
           pk( 84 ) * cos( dr() * ( day - pk( 85 ) ) ) + pk( 88 ) * cos( 2.0 * dr() * ( day - pk( 89 ) ) ) ) *
         ( ( pk( 65 ) * plg[2][1] + pk( 66 ) * plg[4][1] + pk( 67 ) * plg[6][1] + pk( 75 ) * plg[1][1] +
             pk( 76 ) * plg[3][1] + pk( 77 ) * plg[5][1] ) *
               cos( dgtr() * l.lon ) +
           ( pk( 91 ) * plg[2][1] + pk( 92 ) * plg[4][1] + pk( 93 ) * plg[6][1] + pk( 78 ) * plg[1][1] +
             pk( 79 ) * plg[3][1] + pk( 80 ) * plg[5][1] ) *
               sin( dgtr() * l.lon ) );
    return t;
}

// COMMON /PARMB/: the latitude's gravity and effective radius (GLATF).
template< math::Real T >
struct Gravity
{
    T gsurf{ 0.0 };
    T re{ 0.0 };
};

template< math::Real T >
[[nodiscard]] LUNORBIT_HD Gravity< T > glatf( const T& lat ) noexcept
{
    const T c2 = cos( 2.0 * dgtr() * lat );
    const T gv = 980.616 * ( 1.0 - .0026373 * c2 );
    return { .gsurf = gv, .re = 2.0 * gv / ( 3.085462E-6 + 2.27E-9 * c2 ) * 1.E-5 };
}

// The lower thermosphere's temperature nodes (COMMON /MESO7/ TN1, TGN1); node 1 is set by DENSU from its arguments.
template< math::Real T >
struct Nodes
{
    std::array< T, 5 > tn1{};
    T tgn2{ 0.0 }; // TGN1(2)
};

// SPLINE, SPLINT, SPLINI on the five nodes.
template< math::Real T >
LUNORBIT_HD void spline(
    const std::array< T, 5 >& x, const std::array< T, 5 >& y, const T& yp1, const T& ypn,
    std::array< T, 5 >& y2 ) noexcept
{
    std::array< T, 5 > u{};
    y2[0] = T{ -.5 };
    u[0] = ( 3.0 / ( x[1] - x[0] ) ) * ( ( y[1] - y[0] ) / ( x[1] - x[0] ) - yp1 );
    for ( std::size_t i = 1; i < 4; ++i )
    {
        const T sig = ( x[i] - x[i - 1] ) / ( x[i + 1] - x[i - 1] );
        const T p = sig * y2[i - 1] + 2.0;
        y2[i] = ( sig - 1.0 ) / p;
        u[i] = ( 6.0 * ( ( y[i + 1] - y[i] ) / ( x[i + 1] - x[i] ) - ( y[i] - y[i - 1] ) / ( x[i] - x[i - 1] ) ) /
                     ( x[i + 1] - x[i - 1] ) -
                 sig * u[i - 1] ) /
               p;
    }
    const double qn = .5;
    const T un = ( 3.0 / ( x[4] - x[3] ) ) * ( ypn - ( y[4] - y[3] ) / ( x[4] - x[3] ) );
    y2[4] = ( un - qn * u[3] ) / ( qn * y2[3] + 1.0 );
    for ( std::size_t k = 4; k-- > 0; )
    {
        y2[k] = y2[k] * y2[k + 1] + u[k];
    }
}

template< math::Real T >
[[nodiscard]] LUNORBIT_HD T
splint( const std::array< T, 5 >& xa, const std::array< T, 5 >& ya, const std::array< T, 5 >& y2a, const T& x ) noexcept
{
    std::size_t klo = 0;
    std::size_t khi = 4;
    while ( khi - klo > 1 )
    {
        const std::size_t k = ( khi + klo ) / 2;
        if ( math::primal( xa[k] ) > math::primal( x ) )
        {
            khi = k;
        }
        else
        {
            klo = k;
        }
    }
    const T h = xa[khi] - xa[klo];
    const T a = ( xa[khi] - x ) / h;
    const T b = ( x - xa[klo] ) / h;
    return a * ya[klo] + b * ya[khi] + ( ( a * a * a - a ) * y2a[klo] + ( b * b * b - b ) * y2a[khi] ) * h * h / 6.0;
}

template< math::Real T >
[[nodiscard]] LUNORBIT_HD T
splini( const std::array< T, 5 >& xa, const std::array< T, 5 >& ya, const std::array< T, 5 >& y2a, const T& x ) noexcept
{
    T yi{ 0.0 };
    std::size_t klo = 0;
    std::size_t khi = 1;
    while ( math::primal( x ) > math::primal( xa[klo] ) && khi <= 4 )
    {
        T xx = x;
        if ( khi < 4 && math::primal( xa[khi] ) < math::primal( x ) )
        {
            xx = xa[khi];
        }
        const T h = xa[khi] - xa[klo];
        const T a = ( xa[khi] - xx ) / h;
        const T b = ( xx - xa[klo] ) / h;
        const T a2 = a * a;
        const T b2 = b * b;
        yi += ( ( 1.0 - a2 ) * ya[klo] / 2.0 + b2 * ya[khi] / 2.0 +
                ( ( -( 1.0 + a2 * a2 ) / 4.0 + a2 / 2.0 ) * y2a[klo] + ( b2 * b2 / 4.0 - b2 / 2.0 ) * y2a[khi] ) * h *
                    h / 6.0 ) *
              h;
        ++klo;
        ++khi;
    }
    return yi;
}

// DENSU: the temperature (tz) and the density at alt of a species of mass xm from the density dlb at zlb.
template< math::Real T >
struct Densu
{
    T density{ 0.0 };
    T tz{ 0.0 };
};

template< math::Real T >
[[nodiscard]] LUNORBIT_HD Densu< T > densu(
    const T& alt, const T& dlb, const T& tinf, const T& tlb, double xm, double alpha, double zlb, const T& s2,
    double za, const Nodes< T >& nodes, const Gravity< T >& g ) noexcept
{
    const auto zeta = [&]( const T& zz, const T& zl ) { return ( zz - zl ) * ( g.re + zl ) / ( g.re + zz ); };
    Densu< T > out;
    // Joining altitude of Bates and spline.
    const T z = math::primal( alt ) > za ? alt : T{ za };
    const T zg2 = zeta( z, T{ zlb } );
    const T tt = tinf - ( tinf - tlb ) * exp( -s2 * zg2 );
    const T ta = tt;
    out.tz = tt;
    out.density = tt;
    const bool below = math::primal( alt ) < za;
    std::array< T, 5 > xs{};
    std::array< T, 5 > ys{};
    std::array< T, 5 > y2out{};
    T x{ 0.0 };
    T zgdif{ 0.0 };
    T t1{ 0.0 };
    if ( below )
    {
        // Temperature below ZA: the gradient at ZA from Bates' profile.
        const T dta = ( tinf - ta ) * s2 * ( ( g.re + zlb ) / ( g.re + za ) ) * ( ( g.re + zlb ) / ( g.re + za ) );
        std::array< T, 5 > tn = nodes.tn1;
        tn[0] = ta;
        constexpr std::array< double, 5 > zn1_rest{ 0.0, 110.0, 100.0, 90.0, 72.5 }; // ZN1(1) = ZA, set per call
        const T zz = math::primal( alt ) > zn1_rest[4] ? alt : T{ zn1_rest[4] };
        const T z1{ za };
        const T z2{ zn1_rest[4] };
        t1 = tn[0];
        const T t2 = tn[4];
        const T zg = zeta( zz, z1 );
        zgdif = zeta( z2, z1 );
        for ( std::size_t k = 0; k < 5; ++k )
        {
            const T zk = k == 0 ? z1 : T{ zn1_rest[k] };
            xs[k] = zeta( zk, z1 ) / zgdif;
            ys[k] = 1.0 / tn[k];
        }
        const T yd1 = -dta / ( t1 * t1 ) * zgdif;
        const T yd2 =
            -nodes.tgn2 / ( t2 * t2 ) * zgdif * ( ( g.re + z2 ) / ( g.re + z1 ) ) * ( ( g.re + z2 ) / ( g.re + z1 ) );
        spline( xs, ys, yd1, yd2, y2out );
        x = zg / zgdif;
        const T y = splint( xs, ys, y2out, x );
        out.tz = 1.0 / y;
        out.density = out.tz;
    }
    if ( xm == 0.0 )
    {
        return out;
    }
    // Density above ZA.
    const T glb = g.gsurf / ( ( 1.0 + zlb / g.re ) * ( 1.0 + zlb / g.re ) );
    const T gamma = xm * glb / ( s2 * rgas() * tinf );
    T expl = exp( -s2 * gamma * zg2 );
    if ( math::primal( expl ) > 50.0 || math::primal( tt ) <= 0.0 )
    {
        expl = T{ 50.0 };
    }
    const T densa = dlb * power( tlb / tt, T{ 1.0 + alpha } + gamma ) * expl;
    out.density = densa;
    if ( !below )
    {
        return out;
    }
    // Density below ZA: the spline temperatures integrated.
    const T glb1 = g.gsurf / ( ( 1.0 + za / g.re ) * ( 1.0 + za / g.re ) );
    const T gamm = xm * glb1 * zgdif / rgas();
    const T yi = splini( xs, ys, y2out, x );
    T expl1 = gamm * yi;
    if ( math::primal( expl1 ) > 50.0 || math::primal( out.tz ) <= 0.0 )
    {
        expl1 = T{ 50.0 };
    }
    out.density = out.density * pow( t1 / out.tz, 1.0 + alpha ) * exp( -expl1 );
    return out;
}

// DNET: the turbopause correction (the diffusive density dd, the fully mixed dm).
template< math::Real T >
[[nodiscard]] LUNORBIT_HD T dnet( T dd, const T& dm, double zhm, double xmm, double xm ) noexcept
{
    const double a = zhm / ( xmm - xm );
    if ( !( math::primal( dm ) > 0.0 && math::primal( dd ) > 0.0 ) )
    {
        if ( math::primal( dd ) == 0.0 && math::primal( dm ) == 0.0 )
        {
            dd = T{ 1.0 };
        }
        if ( math::primal( dm ) == 0.0 )
        {
            return dd;
        }
        if ( math::primal( dd ) == 0.0 )
        {
            return dm;
        }
    }
    const T ylog = a * log( dm / dd );
    if ( math::primal( ylog ) < -10.0 )
    {
        return dd;
    }
    if ( math::primal( ylog ) > 10.0 )
    {
        return dm;
    }
    return dd * pow( 1.0 + exp( ylog ), 1.0 / a );
}

// CCOR, CCOR2: the chemistry and dissociation corrections.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD T ccor( const T& alt, const T& r, double h1, double zh ) noexcept
{
    const T e = ( alt - zh ) / h1;
    if ( math::primal( e ) > 70.0 )
    {
        return T{ 1.0 };
    }
    if ( math::primal( e ) < -70.0 )
    {
        return exp( r );
    }
    return exp( r / ( 1.0 + exp( e ) ) );
}

template< math::Real T >
[[nodiscard]] LUNORBIT_HD T ccor2( const T& alt, const T& r, double h1, double zh, double h2 ) noexcept
{
    const T e1 = ( alt - zh ) / h1;
    const T e2 = ( alt - zh ) / h2;
    if ( math::primal( e1 ) > 70.0 || math::primal( e2 ) > 70.0 )
    {
        return T{ 1.0 };
    }
    if ( math::primal( e1 ) < -70.0 && math::primal( e2 ) < -70.0 )
    {
        return exp( r );
    }
    return exp( r / ( 1.0 + .5 * ( exp( e1 ) + exp( e2 ) ) ) );
}

// SCALH: the scale height [km].
template< math::Real T >
[[nodiscard]] LUNORBIT_HD T scalh( double alt, double xm, double temp, const Gravity< T >& g ) noexcept
{
    const T gg = g.gsurf / ( ( 1.0 + alt / g.re ) * ( 1.0 + alt / g.re ) );
    return rgas() * temp / ( gg * xm );
}

} // namespace detail

// GTD7D's D(6) through GTS7 (MASS 48): the effective total mass density for drag [kg/m^3] at heights from 72.5 km.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD T density( const Coefficients& c, const Input< T >& input ) noexcept
{
    using namespace detail;
    const Tables tb{ .parm7 = c.parm7.data(), .ptm_ = c.ptm.data(), .pdm_ = c.pdm.data(), .pavgm_ = c.pavgm.data() };
    Input< T > in = input;
    if ( math::primal( in.alt ) < 72.5 )
    {
        in.alt = T{ 72.5 };
    }
    const Gravity< T > g = glatf( in.glat );
    Poly< T > l = poly( in );
    const double za = tb.pdl( 16, 2 );
    const T z = in.alt;
    const double alt = math::primal( z );
    constexpr std::array< double, 9 > alpha{ -0.38, 0., 0., 0., 0.17, 0., -0.38, 0., 0. };
    constexpr std::array< double, 8 > altl{ 200., 300., 160., 250., 240., 450., 320., 450. };
    // TINF, G0, TLB; GTS7 calls GLOBE7 in this order, and GLOB7S reads the last one's APT(1).
    const T tinf = alt > za ? tb.ptm( 1 ) * at( tb.pt(), 1 ) * ( 1.0 + globe7( tb.pt(), l, in ) )
                            : T{ tb.ptm( 1 ) * at( tb.pt(), 1 ) };
    // G0's variations only above ZN1(5) = 72.5 km.
    const T g0 = alt > 72.5 ? tb.ptm( 4 ) * at( tb.ps(), 1 ) * ( 1.0 + globe7( tb.ps(), l, in ) )
                            : T{ tb.ptm( 4 ) * at( tb.ps(), 1 ) };
    const T tlb = tb.ptm( 2 ) * ( 1.0 + globe7( tb.pd( 4 ), l, in ) ) * at( tb.pd( 4 ), 1 );
    const T s = g0 / ( tinf - tlb );
    Nodes< T > nodes;
    if ( alt < 300.0 )
    {
        nodes.tn1[1] = tb.ptm( 7 ) * at( tb.ptl( 1 ), 1 ) / ( 1.0 - glob7s( tb.ptl( 1 ), l ) );
        nodes.tn1[2] = tb.ptm( 3 ) * at( tb.ptl( 2 ), 1 ) / ( 1.0 - glob7s( tb.ptl( 2 ), l ) );
        nodes.tn1[3] = tb.ptm( 8 ) * at( tb.ptl( 3 ), 1 ) / ( 1.0 - glob7s( tb.ptl( 3 ), l ) );
        nodes.tn1[4] = tb.ptm( 5 ) * at( tb.ptl( 4 ), 1 ) / ( 1.0 - glob7s( tb.ptl( 4 ), l ) );
        const double t5 = tb.ptm( 5 ) * at( tb.ptl( 4 ), 1 );
        nodes.tgn2 = tb.ptm( 9 ) * at( tb.pma( 9 ), 1 ) * ( 1.0 + glob7s( tb.pma( 9 ), l ) ) * nodes.tn1[4] *
                     nodes.tn1[4] / ( t5 * t5 );
    }
    else
    {
        nodes.tn1[1] = T{ tb.ptm( 7 ) * at( tb.ptl( 1 ), 1 ) };
        nodes.tn1[2] = T{ tb.ptm( 3 ) * at( tb.ptl( 2 ), 1 ) };
        nodes.tn1[3] = T{ tb.ptm( 8 ) * at( tb.ptl( 3 ), 1 ) };
        nodes.tn1[4] = T{ tb.ptm( 5 ) * at( tb.ptl( 4 ), 1 ) };
        const double t5 = tb.ptm( 5 ) * at( tb.ptl( 4 ), 1 );
        nodes.tgn2 = T{ tb.ptm( 9 ) * at( tb.pma( 9 ), 1 ) * t5 * t5 / ( t5 * t5 ) };
    }
    const double zlb = tb.ptm( 6 );
    const double xmm = tb.pdm( 5, 3 );
    const auto du = [&]( const T& zz, const T& dlb, double xm, double a )
    { return densu( zz, dlb, tinf, tlb, xm, a, zlb, s, za, nodes, g ); };
    // N2: the diffusive density at Zlb and at alt, the mixed density at the turbopause.
    const T g28 = globe7( tb.pd( 3 ), l, in );
    const auto day = static_cast< double >( in.day );
    const T zhf = tb.pdl( 25, 2 ) *
                  ( 1.0 + tb.pdl( 25, 1 ) * sin( dgtr() * in.glat ) * cos( dr() * ( day - at( tb.pt(), 14 ) ) ) );
    const T db28 = tb.pdm( 1, 3 ) * exp( g28 ) * at( tb.pd( 3 ), 1 );
    T d3 = du( z, db28, 28.0, alpha[2] ).density;
    const T zh28 = tb.pdm( 3, 3 ) * zhf;
    const double zhm28 = tb.pdm( 4, 3 ) * tb.pdl( 6, 2 );
    const T b28 = du( zh28, db28, 28.0 - xmm, alpha[2] - 1.0 ).density;
    if ( alt <= altl[2] )
    {
        const T dm28 = du( z, b28, xmm, alpha[2] ).density;
        d3 = dnet( d3, dm28, zhm28, xmm, 28.0 );
    }
    // He.
    const T g4 = globe7( tb.pd( 1 ), l, in );
    const T db04 = tb.pdm( 1, 1 ) * exp( g4 ) * at( tb.pd( 1 ), 1 );
    T d1 = du( z, db04, 4.0, alpha[0] ).density;
    if ( alt <= altl[0] )
    {
        const T b04 = du( T{ tb.pdm( 3, 1 ) }, db04, 4.0 - xmm, alpha[0] - 1.0 ).density;
        const T dm04 = du( z, b04, xmm, 0.0 ).density;
        d1 = dnet( d1, dm04, zhm28, xmm, 4.0 );
        const T rl = log( b28 * tb.pdm( 2, 1 ) / b04 );
        d1 = d1 * ccor( z, rl, tb.pdm( 6, 1 ) * tb.pdl( 2, 2 ), tb.pdm( 5, 1 ) * tb.pdl( 1, 2 ) );
    }
    // O.
    const T g16 = globe7( tb.pd( 2 ), l, in );
    const T db16 = tb.pdm( 1, 2 ) * exp( g16 ) * at( tb.pd( 2 ), 1 );
    T d2 = du( z, db16, 16.0, alpha[1] ).density;
    if ( alt <= altl[1] )
    {
        const T b16 = du( T{ tb.pdm( 3, 2 ) }, db16, 16.0 - xmm, alpha[1] - 1.0 ).density;
        const T dm16 = du( z, b16, xmm, 0.0 ).density;
        d2 = dnet( d2, dm16, zhm28, xmm, 16.0 );
        const T rl{ tb.pdm( 2, 2 ) * tb.pdl( 17, 2 ) * ( 1.0 + tb.pdl( 24, 1 ) * ( in.f107a - 150.0 ) ) };
        d2 = d2 * ccor2(
                      z, rl, tb.pdm( 6, 2 ) * tb.pdl( 4, 2 ), tb.pdm( 5, 2 ) * tb.pdl( 3, 2 ),
                      tb.pdm( 6, 2 ) * tb.pdl( 5, 2 ) );
        d2 = d2 * ccor(
                      z, T{ tb.pdm( 4, 2 ) * tb.pdl( 15, 2 ) }, tb.pdm( 8, 2 ) * tb.pdl( 14, 2 ),
                      tb.pdm( 7, 2 ) * tb.pdl( 13, 2 ) );
    }
    // O2.
    const T g32 = globe7( tb.pd( 5 ), l, in );
    const T db32 = tb.pdm( 1, 4 ) * exp( g32 ) * at( tb.pd( 5 ), 1 );
    T d4 = du( z, db32, 32.0, alpha[3] ).density;
    if ( alt <= altl[3] )
    {
        const T b32 = du( T{ tb.pdm( 3, 4 ) }, db32, 32.0 - xmm, alpha[3] - 1.0 ).density;
        const T dm32 = du( z, b32, xmm, 0.0 ).density;
        d4 = dnet( d4, dm32, zhm28, xmm, 32.0 );
        const T rl = log( b28 * tb.pdm( 2, 4 ) / b32 );
        d4 = d4 * ccor( z, rl, tb.pdm( 6, 4 ) * tb.pdl( 8, 2 ), tb.pdm( 5, 4 ) * tb.pdl( 7, 2 ) );
    }
    const T rc32{ tb.pdm( 4, 4 ) * tb.pdl( 24, 2 ) * ( 1.0 + tb.pdl( 24, 1 ) * ( in.f107a - 150.0 ) ) };
    d4 = d4 * ccor2(
                  z, rc32, tb.pdm( 8, 4 ) * tb.pdl( 23, 2 ), tb.pdm( 7, 4 ) * tb.pdl( 22, 2 ),
                  tb.pdm( 8, 4 ) * tb.pdl( 23, 1 ) );
    // Ar.
    const T g40 = globe7( tb.pd( 6 ), l, in );
    const T db40 = tb.pdm( 1, 5 ) * exp( g40 ) * at( tb.pd( 6 ), 1 );
    T d5 = du( z, db40, 40.0, alpha[4] ).density;
    if ( alt <= altl[4] )
    {
        const T b40 = du( T{ tb.pdm( 3, 5 ) }, db40, 40.0 - xmm, alpha[4] - 1.0 ).density;
        const T dm40 = du( z, b40, xmm, 0.0 ).density;
        d5 = dnet( d5, dm40, zhm28, xmm, 40.0 );
        const T rl = log( b28 * tb.pdm( 2, 5 ) / b40 );
        d5 = d5 * ccor( z, rl, tb.pdm( 6, 5 ) * tb.pdl( 10, 2 ), tb.pdm( 5, 5 ) * tb.pdl( 9, 2 ) );
    }
    // H.
    const T g1 = globe7( tb.pd( 7 ), l, in );
    const T db01 = tb.pdm( 1, 6 ) * exp( g1 ) * at( tb.pd( 7 ), 1 );
    T d7 = du( z, db01, 1.0, alpha[6] ).density;
    if ( alt <= altl[6] )
    {
        const T b01 = du( T{ tb.pdm( 3, 6 ) }, db01, 1.0 - xmm, alpha[6] - 1.0 ).density;
        const T dm01 = du( z, b01, xmm, 0.0 ).density;
        d7 = dnet( d7, dm01, zhm28, xmm, 1.0 );
        const double p18 = tb.pdl( 18, 2 ) < 0.0 ? -tb.pdl( 18, 2 ) : tb.pdl( 18, 2 );
        const T rl = log( b28 * tb.pdm( 2, 6 ) * p18 / b01 );
        d7 = d7 * ccor( z, rl, tb.pdm( 6, 6 ) * tb.pdl( 12, 2 ), tb.pdm( 5, 6 ) * tb.pdl( 11, 2 ) );
        d7 = d7 * ccor(
                      z, T{ tb.pdm( 4, 6 ) * tb.pdl( 21, 2 ) }, tb.pdm( 8, 6 ) * tb.pdl( 20, 2 ),
                      tb.pdm( 7, 6 ) * tb.pdl( 19, 2 ) );
    }
    // N.
    const T g14 = globe7( tb.pd( 8 ), l, in );
    const T db14 = tb.pdm( 1, 7 ) * exp( g14 ) * at( tb.pd( 8 ), 1 );
    T d8 = du( z, db14, 14.0, alpha[7] ).density;
    if ( alt <= altl[7] )
    {
        const T b14 = du( T{ tb.pdm( 3, 7 ) }, db14, 14.0 - xmm, alpha[7] - 1.0 ).density;
        const T dm14 = du( z, b14, xmm, 0.0 ).density;
        d8 = dnet( d8, dm14, zhm28, xmm, 14.0 );
        const double p3 = tb.pdl( 3, 1 ) < 0.0 ? -tb.pdl( 3, 1 ) : tb.pdl( 3, 1 );
        const T rl = log( b28 * tb.pdm( 2, 7 ) * p3 / b14 );
        d8 = d8 * ccor( z, rl, tb.pdm( 6, 7 ) * tb.pdl( 2, 1 ), tb.pdm( 5, 7 ) * tb.pdl( 1, 1 ) );
        d8 = d8 * ccor(
                      z, T{ tb.pdm( 4, 7 ) * tb.pdl( 6, 1 ) }, tb.pdm( 8, 7 ) * tb.pdl( 5, 1 ),
                      tb.pdm( 7, 7 ) * tb.pdl( 4, 1 ) );
    }
    // Anomalous oxygen.
    const T g16h = globe7( tb.pd( 9 ), l, in );
    const T db16h = tb.pdm( 1, 8 ) * exp( g16h ) * at( tb.pd( 9 ), 1 );
    const T tho{ tb.pdm( 10, 8 ) * tb.pdl( 7, 1 ) };
    const T ddh = densu( z, db16h, tho, tho, 16.0, alpha[8], zlb, s, za, nodes, g ).density;
    const double zsht = tb.pdm( 6, 8 );
    const double zmho = tb.pdm( 5, 8 );
    const T zsho = scalh( zmho, 16.0, math::primal( tho ), g );
    const T d9 = ddh * exp( -zsht / zsho * ( exp( -( z - zmho ) / zsht ) - 1.0 ) );
    // GTD7D: the effective total mass density [g/cm^3], anomalous oxygen included; in kg/m^3.
    const T d6 = 1.66E-24 * ( 4.0 * d1 + 16.0 * d2 + 28.0 * d3 + 32.0 * d4 + 40.0 * d5 + d7 + 14.0 * d8 + 16.0 * d9 );
    return d6 * 1000.0;
}

} // namespace lunorbit::dynamics::nrlmsise00
