// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// SGP4, the near-Earth branch (spec 0023, "SGP4"), tier K: the model of Hoots and Roehrich, Spacetrack Report No. 3
// (1980), with the corrections and conventions of Vallado, Crawford, Hujsak and Kelso, "Revisiting Spacetrack Report
// #3" (AIAA 2006-6753), written here from their equations: WGS-72 constants, the "improved" mode, time since the
// elements' epoch in minutes, the state in TEME (km, km/s). Generic over the scalar so that a fit's Jacobian comes
// from duals in the seven elements; the branches (a perigee below 220 km, the atmosphere's s parameter) depend on
// the initial elements' values only, and Kepler's equation takes a fixed count of Newton steps. The deep-space branch
// (SDP4, periods of 225 minutes and more) is refused.
#include <cmath>
#include <cstdint>

#include "lunorbit/config.hpp"
#include "lunorbit/expected.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/real.hpp"

namespace lunorbit::dynamics
{

// The WGS-72 constants every TLE is made with.
struct Sgp4Gravity
{
    double mu{ 398600.8 };       // km^3/s^2
    double radius{ 6378.135 };   // km
    double j2{ 0.001082616 };    //
    double j3{ -0.00000253881 }; //
    double j4{ -0.00000165597 }; //
};

inline constexpr Sgp4Gravity wgs72{};

enum class [[nodiscard]] Sgp4Error : std::uint8_t
{
    Ok = 0,
    MeanEccentricity = 1, // the mean eccentricity left [ -0.001, 1 )
    MeanMotion = 2,       // the mean motion became negative
    SemiLatusRectum = 4,  // the semi-latus rectum became negative
    Decayed = 6,          // the orbit is below the Earth's surface
    DeepSpace = 7,        // a period of 225 minutes or more: SDP4, not implemented
};

[[nodiscard]] constexpr const char* describe( Sgp4Error e ) noexcept
{
    switch ( e )
    {
    case Sgp4Error::Ok:
        return "ok";
    case Sgp4Error::MeanEccentricity:
        return "SGP4: the mean eccentricity left [-0.001, 1)";
    case Sgp4Error::MeanMotion:
        return "SGP4: the mean motion became negative";
    case Sgp4Error::SemiLatusRectum:
        return "SGP4: the semi-latus rectum became negative";
    case Sgp4Error::Decayed:
        return "SGP4: the orbit has decayed below the Earth's surface";
    case Sgp4Error::DeepSpace:
        break;
    }
    return "SGP4: a period of 225 minutes or more needs SDP4, which is not implemented";
}

// SGP4's mean elements at their epoch (Kozai's mean motion, as a TLE has it).
template< math::Real T >
struct Sgp4Elements
{
    T mean_motion{};         // rad/min
    T eccentricity{};        //
    T inclination{};         // rad
    T node{};                // rad
    T argument_of_perigee{}; // rad
    T mean_anomaly{};        // rad
    T bstar{};               // 1 / Earth radii
};

// What the initialisation computes once for a set of elements.
template< math::Real T >
struct Sgp4
{
    Sgp4Elements< T > elements{};
    Sgp4Gravity gravity{};
    double xke{ 0.0 };    // sqrt( mu ) in Earth radii^1.5 / min
    bool simple{ false }; // a perigee below 220 km: the drag's higher terms are left out
    T no{};               // the un-Kozai'd mean motion [rad/min]
    T a{};                // its semi-major axis [Earth radii]
    T eta{};
    T cc1{}, cc4{}, cc5{};
    T d2{}, d3{}, d4{};
    T t2cof{}, t3cof{}, t4cof{}, t5cof{};
    T mdot{}, argpdot{}, nodedot{};
    T omgcof{}, xmcof{}, nodecf{};
    T xlcof{}, aycof{};
    T delmo{}, sinmao{};
    T con41{}, x1mth2{}, x7thm1{};
    T cosio{}, sinio{};
};

namespace detail::sgp4_impl
{

inline constexpr double two_pi = 6.283185307179586;
inline constexpr double two_thirds = 2.0 / 3.0;
inline constexpr int kepler_steps = 10;

// x mod 2 pi with the sign of x, as fmod; the derivative passes through.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD T wrap( const T& x ) noexcept
{
    const double v = math::primal( x );
    return x - T{ two_pi * std::trunc( v / two_pi ) };
}

// x^(2/3) for x > 0.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD T two_thirds_power( const T& x ) noexcept
{
    const T c = cbrt( x );
    return c * c;
}

// The atmosphere's s and q0 parameters from the perigee height (report, section 6; Vallado 2006): s = 78 km above
// the surface and ( q0 - s )^4 for ( 120 - 78 ) km, lowered for a perigee under 156 km and 98 km.
struct Atmosphere
{
    double s{ 0.0 };      // Earth radii from the centre
    double qoms24{ 0.0 }; // Earth radii^4
};

[[nodiscard]] inline LUNORBIT_HD Atmosphere atmosphere( double perigee_km, double radius ) noexcept
{
    double s = 78.0;
    if ( perigee_km < 156.0 )
    {
        s = perigee_km < 98.0 ? 20.0 : perigee_km - 78.0;
    }
    const double q = ( 120.0 - s ) / radius;
    return Atmosphere{ .s = s / radius + 1.0, .qoms24 = q * q * q * q };
}

} // namespace detail::sgp4_impl

// The initialisation (the report's equations of section 6, Vallado 2006's sgp4init for the near-Earth branch).
template< math::Real T >
[[nodiscard]] LUNORBIT_HD Expected< Sgp4< T >, Sgp4Error > sgp4_init(
    const Sgp4Elements< T >& el, const Sgp4Gravity& g = wgs72 ) noexcept
{
    using namespace detail::sgp4_impl;
    Sgp4< T > s{ .elements = el, .gravity = g };
    const double radius3 = g.radius * g.radius * g.radius;
    s.xke = 60.0 / std::sqrt( radius3 / g.mu );
    const double j3oj2 = g.j3 / g.j2;
    const T& e = el.eccentricity;
    // Kozai's mean motion to Brouwer's, and the semi-major axis.
    const T eccsq = e * e;
    const T omeosq = 1.0 - eccsq;
    const T rteosq = sqrt( omeosq );
    s.cosio = cos( el.inclination );
    s.sinio = sin( el.inclination );
    const T cosio2 = s.cosio * s.cosio;
    const T ak = two_thirds_power( T{ s.xke } / el.mean_motion );
    const T d1 = 0.75 * g.j2 * ( 3.0 * cosio2 - 1.0 ) / ( rteosq * omeosq );
    T del = d1 / ( ak * ak );
    const T adel = ak * ( 1.0 - del * del - del * ( 1.0 / 3.0 + 134.0 * del * del / 81.0 ) );
    del = d1 / ( adel * adel );
    s.no = el.mean_motion / ( 1.0 + del );
    s.a = two_thirds_power( T{ s.xke } / s.no );
    if ( two_pi / math::primal( s.no ) >= 225.0 )
    {
        return Unexpected{ Sgp4Error::DeepSpace };
    }
    const T po = s.a * omeosq;
    s.con41 = 3.0 * cosio2 - 1.0;
    const T con42 = 1.0 - 5.0 * cosio2;
    const T posq = po * po;
    // A perigee below the surface is not refused here: the propagation's decay check stops it (the paper's code
    // dropped the sub-orbital check at the epoch, and its test set propagates such an object to its decay).
    const T rp = s.a * ( 1.0 - e );
    s.simple = math::primal( rp ) < 220.0 / g.radius + 1.0;
    const Atmosphere air = atmosphere( ( math::primal( rp ) - 1.0 ) * g.radius, g.radius );
    // The drag's coefficients.
    const T pinvsq = 1.0 / posq;
    const T tsi = 1.0 / ( s.a - air.s );
    s.eta = s.a * e * tsi;
    const T etasq = s.eta * s.eta;
    const T eeta = e * s.eta;
    const T psisq = abs( 1.0 - etasq );
    const T tsi2 = tsi * tsi;
    const T coef = air.qoms24 * tsi2 * tsi2;
    const T coef1 = coef / pow( psisq, 3.5 );
    const T cc2 = coef1 * s.no *
                  ( s.a * ( 1.0 + 1.5 * etasq + eeta * ( 4.0 + etasq ) ) +
                    0.375 * g.j2 * tsi / psisq * s.con41 * ( 8.0 + 3.0 * etasq * ( 8.0 + etasq ) ) );
    s.cc1 = el.bstar * cc2;
    T cc3{ 0.0 };
    if ( math::primal( e ) > 1.0e-4 )
    {
        cc3 = -2.0 * coef * tsi * j3oj2 * s.no * s.sinio / e;
    }
    s.x1mth2 = 1.0 - cosio2;
    s.cc4 =
        2.0 * s.no * coef1 * s.a * omeosq *
        ( s.eta * ( 2.0 + 0.5 * etasq ) + e * ( 0.5 + 2.0 * etasq ) -
          g.j2 * tsi / ( s.a * psisq ) *
              ( -3.0 * s.con41 * ( 1.0 - 2.0 * eeta + etasq * ( 1.5 - 0.5 * eeta ) ) +
                0.75 * s.x1mth2 * ( 2.0 * etasq - eeta * ( 1.0 + etasq ) ) * cos( 2.0 * el.argument_of_perigee ) ) );
    s.cc5 = 2.0 * coef1 * s.a * omeosq * ( 1.0 + 2.75 * ( etasq + eeta ) + eeta * etasq );
    // The secular rates of the mean anomaly, the argument of perigee and the node.
    const T cosio4 = cosio2 * cosio2;
    const T temp1 = 1.5 * g.j2 * pinvsq * s.no;
    const T temp2 = 0.5 * temp1 * g.j2 * pinvsq;
    const T temp3 = -0.46875 * g.j4 * pinvsq * pinvsq * s.no;
    s.mdot =
        s.no + 0.5 * temp1 * rteosq * s.con41 + 0.0625 * temp2 * rteosq * ( 13.0 - 78.0 * cosio2 + 137.0 * cosio4 );
    s.argpdot = -0.5 * temp1 * con42 + 0.0625 * temp2 * ( 7.0 - 114.0 * cosio2 + 395.0 * cosio4 ) +
                temp3 * ( 3.0 - 36.0 * cosio2 + 49.0 * cosio4 );
    const T xhdot1 = -temp1 * s.cosio;
    s.nodedot = xhdot1 + ( 0.5 * temp2 * ( 4.0 - 19.0 * cosio2 ) + 2.0 * temp3 * ( 3.0 - 7.0 * cosio2 ) ) * s.cosio;
    s.omgcof = el.bstar * cc3 * cos( el.argument_of_perigee );
    s.xmcof = T{ 0.0 };
    if ( math::primal( e ) > 1.0e-4 )
    {
        s.xmcof = -two_thirds * coef * el.bstar / eeta;
    }
    s.nodecf = 3.5 * omeosq * xhdot1 * s.cc1;
    s.t2cof = 1.5 * s.cc1;
    // The long-period periodics' coefficients; the guard of a retrograde equatorial orbit as the paper has it.
    const double guard = 1.5e-12;
    const T one_plus_cosio = math::primal( abs( s.cosio + 1.0 ) ) > guard ? s.cosio + 1.0 : T{ guard };
    s.xlcof = -0.25 * j3oj2 * s.sinio * ( 3.0 + 5.0 * s.cosio ) / one_plus_cosio;
    s.aycof = -0.5 * j3oj2 * s.sinio;
    const T delmotemp = 1.0 + s.eta * cos( el.mean_anomaly );
    s.delmo = delmotemp * delmotemp * delmotemp;
    s.sinmao = sin( el.mean_anomaly );
    s.x7thm1 = 7.0 * cosio2 - 1.0;
    if ( !s.simple )
    {
        const T cc1sq = s.cc1 * s.cc1;
        s.d2 = 4.0 * s.a * tsi * cc1sq;
        const T temp = s.d2 * tsi * s.cc1 / 3.0;
        s.d3 = ( 17.0 * s.a + air.s ) * temp;
        s.d4 = 0.5 * temp * s.a * tsi * ( 221.0 * s.a + 31.0 * air.s ) * s.cc1;
        s.t3cof = s.d2 + 2.0 * cc1sq;
        s.t4cof = 0.25 * ( 3.0 * s.d3 + s.cc1 * ( 12.0 * s.d2 + 10.0 * cc1sq ) );
        s.t5cof =
            0.2 * ( 3.0 * s.d4 + 12.0 * s.cc1 * s.d3 + 6.0 * s.d2 * s.d2 + 15.0 * cc1sq * ( 2.0 * s.d2 + cc1sq ) );
    }
    return s;
}

// The state in TEME [km, km/s] `minutes` after the elements' epoch (the report's section 6, Vallado 2006's sgp4).
template< math::Real T >
[[nodiscard]] LUNORBIT_HD Expected< Vec< T, 6 >, Sgp4Error > sgp4_propagate(
    const Sgp4< T >& s, double minutes ) noexcept
{
    using namespace detail::sgp4_impl;
    const Sgp4Elements< T >& el = s.elements;
    const Sgp4Gravity& g = s.gravity;
    const double t = minutes;
    // Secular gravity and drag.
    const T xmdf = el.mean_anomaly + s.mdot * t;
    const T argpdf = el.argument_of_perigee + s.argpdot * t;
    const T nodedf = el.node + s.nodedot * t;
    T argpm = argpdf;
    T mm = xmdf;
    const double t2 = t * t;
    T nodem = nodedf + s.nodecf * t2;
    T tempa = 1.0 - s.cc1 * t;
    T tempe = el.bstar * s.cc4 * t;
    T drag_l = s.t2cof * t2;
    if ( !s.simple )
    {
        const T delomg = s.omgcof * t;
        const T delmtemp = 1.0 + s.eta * cos( xmdf );
        const T delm = s.xmcof * ( delmtemp * delmtemp * delmtemp - s.delmo );
        const T temp = delomg + delm;
        mm = xmdf + temp;
        argpm = argpdf - temp;
        const double t3 = t2 * t;
        const double t4 = t3 * t;
        tempa = tempa - s.d2 * t2 - s.d3 * t3 - s.d4 * t4;
        tempe = tempe + el.bstar * s.cc5 * ( sin( mm ) - s.sinmao );
        drag_l = drag_l + s.t3cof * t3 + t4 * ( s.t4cof + t * s.t5cof );
    }
    if ( !( math::primal( s.no ) > 0.0 ) )
    {
        return Unexpected{ Sgp4Error::MeanMotion };
    }
    const T am = two_thirds_power( T{ s.xke } / s.no ) * tempa * tempa;
    const T nm = s.xke / pow( am, 1.5 );
    T em = el.eccentricity - tempe;
    if ( math::primal( em ) >= 1.0 || math::primal( em ) < -0.001 )
    {
        return Unexpected{ Sgp4Error::MeanEccentricity };
    }
    em = select( em < 1.0e-6, T{ 1.0e-6 }, em );
    mm = mm + s.no * drag_l;
    T xlm = mm + argpm + nodem;
    nodem = wrap( nodem );
    argpm = wrap( argpm );
    xlm = wrap( xlm );
    mm = wrap( xlm - argpm - nodem );
    // Long-period periodics.
    const T axnl = em * cos( argpm );
    T temp = 1.0 / ( am * ( 1.0 - em * em ) );
    const T aynl = em * sin( argpm ) + temp * s.aycof;
    const T xl = mm + argpm + nodem + temp * s.xlcof * axnl;
    // Kepler's equation for E + omega, Newton's steps limited to 0.95.
    const T u = wrap( xl - nodem );
    T eo1 = u;
    for ( int k = 0; k < kepler_steps; ++k )
    {
        const T sine = sin( eo1 );
        const T cose = cos( eo1 );
        T step = ( u - aynl * cose + axnl * sine - eo1 ) / ( 1.0 - cose * axnl - sine * aynl );
        step = select( step > 0.95, T{ 0.95 }, select( step < -0.95, T{ -0.95 }, step ) );
        eo1 = eo1 + step;
    }
    const T sineo1 = sin( eo1 );
    const T coseo1 = cos( eo1 );
    // Short-period periodics.
    const T ecose = axnl * coseo1 + aynl * sineo1;
    const T esine = axnl * sineo1 - aynl * coseo1;
    const T el2 = axnl * axnl + aynl * aynl;
    const T pl = am * ( 1.0 - el2 );
    if ( !( math::primal( pl ) > 0.0 ) )
    {
        return Unexpected{ Sgp4Error::SemiLatusRectum };
    }
    const T rl = am * ( 1.0 - ecose );
    const T rdotl = sqrt( am ) * esine / rl;
    const T rvdotl = sqrt( pl ) / rl;
    const T betal = sqrt( 1.0 - el2 );
    temp = esine / ( 1.0 + betal );
    const T sinu = am / rl * ( sineo1 - aynl - axnl * temp );
    const T cosu = am / rl * ( coseo1 - axnl + aynl * temp );
    T su = atan2( sinu, cosu );
    const T sin2u = ( cosu + cosu ) * sinu;
    const T cos2u = 1.0 - 2.0 * sinu * sinu;
    temp = 1.0 / pl;
    const T temp1 = 0.5 * g.j2 * temp;
    const T temp2 = temp1 * temp;
    const T mrt = rl * ( 1.0 - 1.5 * temp2 * betal * s.con41 ) + 0.5 * temp1 * s.x1mth2 * cos2u;
    su = su - 0.25 * temp2 * s.x7thm1 * sin2u;
    const T xnode = nodem + 1.5 * temp2 * s.cosio * sin2u;
    const T xinc = el.inclination + 1.5 * temp2 * s.cosio * s.sinio * cos2u;
    const T mvt = rdotl - nm * temp1 * s.x1mth2 * sin2u / s.xke;
    const T rvdot = rvdotl + nm * temp1 * ( s.x1mth2 * cos2u + 1.5 * s.con41 ) / s.xke;
    if ( math::primal( mrt ) < 1.0 )
    {
        return Unexpected{ Sgp4Error::Decayed };
    }
    // The orientation vectors, the state.
    const T sinsu = sin( su );
    const T cossu = cos( su );
    const T snod = sin( xnode );
    const T cnod = cos( xnode );
    const T sini = sin( xinc );
    const T cosi = cos( xinc );
    const T xmx = -snod * cosi;
    const T xmy = cnod * cosi;
    const double vkmpersec = g.radius * s.xke / 60.0;
    const T ux = xmx * sinsu + cnod * cossu;
    const T uy = xmy * sinsu + snod * cossu;
    const T uz = sini * sinsu;
    const T vx = xmx * cossu - cnod * sinsu;
    const T vy = xmy * cossu - snod * sinsu;
    const T vz = sini * cossu;
    Vec< T, 6 > out;
    out[0] = mrt * ux * g.radius;
    out[1] = mrt * uy * g.radius;
    out[2] = mrt * uz * g.radius;
    out[3] = ( mvt * ux + rvdot * vx ) * vkmpersec;
    out[4] = ( mvt * uy + rvdot * vy ) * vkmpersec;
    out[5] = ( mvt * uz + rvdot * vz ) * vkmpersec;
    return out;
}

} // namespace lunorbit::dynamics
