// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Compiled once (ADR-0033): the definitions declared in lunorbit/dynamics/host/orbit_forms.hpp.
#include "lunorbit/dynamics/host/orbit_forms.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <numbers>
#include <string>
#include <utility>

#include "lunorbit/dynamics/elements.hpp"
#include "lunorbit/dynamics/equinoctial.hpp"
#include "lunorbit/math/vector_ops.hpp"

namespace lunorbit::dynamics
{

namespace
{

constexpr double pi = std::numbers::pi;

[[nodiscard]] std::unexpected< Error > refused( std::string message )
{
    return std::unexpected{ Error{ .component = "dynamics.orbit_forms", .message = std::move( message ) } };
}

// An angle within ( -pi, pi ]; one already there keeps its bits.
[[nodiscard]] double wrapped( double angle ) noexcept
{
    return angle - 2.0 * pi * std::ceil( ( angle - pi ) / ( 2.0 * pi ) );
}

[[nodiscard]] Vec6d six( double a, double b, double c, double d, double e, double f ) noexcept
{
    Vec6d out;
    out << a, b, c, d, e, f;
    return out;
}

// What a state needs for elements: a positive gm, a position and a plane.
[[nodiscard]] std::expected< void, Error > check_state( const Vec6d& x, double mu )
{
    if ( !( mu > 0.0 ) )
    {
        return refused( std::format( "mu {} km^3/s^2 must be positive", mu ) );
    }
    const Vec3d r = x.head< 3 >();
    const Vec3d v = x.tail< 3 >();
    const double rn = norm( r );
    if ( !( rn > 0.0 ) )
    {
        return refused( "the state has no position" );
    }
    if ( !( norm( cross( r, v ) ) > 1e-14 * rn * norm( v ) ) )
    {
        return refused( "the position and the velocity are along one line: the orbit has no plane" );
    }
    return {};
}

// A conic by a and e with a place on it, cos( nu ) its true anomaly's cosine times e: an ellipse or a hyperbola,
// within the asymptotes.
[[nodiscard]] std::expected< void, Error > check_conic( double a, double e, double e_cos_nu )
{
    const bool ellipse = a > 0.0 && e >= 0.0 && e < 1.0;
    const bool hyperbola = a < 0.0 && e > 1.0;
    if ( !ellipse && !hyperbola )
    {
        return refused(
            std::format(
                "a {} km with e {} is neither an ellipse (a > 0, e < 1) nor a hyperbola (a < 0, e > 1)", a, e ) );
    }
    if ( !( 1.0 + e_cos_nu > 0.0 ) )
    {
        return refused(
            std::format(
                "the place is beyond the asymptote of the hyperbola of e {} (a true anomaly within {} rad of the "
                "periapsis)",
                e, std::acos( -1.0 / e ) ) );
    }
    return {};
}

[[nodiscard]] std::expected< Vec6d, Error > circular_elements( const Vec6d& x, double mu )
{
    const Elements< double > el = elements( x, mu );
    if ( !std::isfinite( el.a ) )
    {
        return refused( "a parabola has no semi-major axis: the form 'equinoctial' holds it" );
    }
    return six( el.a, el.ex, el.ey, el.i, wrapped( el.raan ), wrapped( el.u ) );
}

// Spec 0042 section 4.4: Newton's method on an increasing f from x, kept within [ low, high ], which holds the root
// (a step that leaves it is the bracket's middle); `at( x )` gives f and its slope. To rounding.
template< class F >
[[nodiscard]] double bracketed_newton( double low, double high, double x, const F& at ) noexcept
{
    for ( int k = 0; k < 200; ++k )
    {
        const auto [f, slope] = at( x );
        if ( f > 0.0 )
        {
            high = x;
        }
        else
        {
            low = x;
        }
        double next = x - f / slope;
        // Not a number is outside too.
        const bool inside = next >= low && next <= high;
        if ( !inside )
        {
            next = 0.5 * ( low + high );
        }
        const bool done = std::abs( next - x ) <= 2e-16 * std::max( 1.0, std::abs( x ) );
        x = next;
        if ( done )
        {
            break;
        }
    }
    return x;
}

// Kepler's equation M = E - e sin E for E, with M within [ 0, pi ] and e < 1: the root is within [ M, M + e ].
[[nodiscard]] double eccentric_of_mean( double m, double e ) noexcept
{
    const double high = std::min( m + e, pi );
    return bracketed_newton(
        m, high, std::min( m + e * std::sin( m ), high ),
        [&]( double x ) { return std::pair{ x - e * std::sin( x ) - m, 1.0 - e * std::cos( x ) }; } );
}

// M = e sinh H - H for H, with M not negative and e > 1: sinh H is within [ M / e, M / ( e - 1 ) ], as H <= sinh H.
// From the upper end, where f is not negative and convex: every step stays right of the root.
[[nodiscard]] double hyperbolic_of_mean( double m, double e ) noexcept
{
    const double high = std::asinh( m / ( e - 1.0 ) );
    return bracketed_newton(
        std::asinh( m / e ), high, high,
        [&]( double x ) { return std::pair{ e * std::sinh( x ) - x - m, e * std::cosh( x ) - 1.0 }; } );
}

} // namespace

std::array< std::string_view, 6 > form_columns( ElementForm form ) noexcept
{
    switch ( form )
    {
    case ElementForm::Keplerian:
        return { "a", "e", "i", "raan", "aop", "ta" };
    case ElementForm::Equinoctial:
        return { "p", "f", "g", "h", "k", "L" };
    case ElementForm::Circular:
        break;
    }
    return { "a", "ex", "ey", "i", "raan", "u" };
}

std::optional< ElementForm > form_named( std::string_view name ) noexcept
{
    const auto* const at = std::ranges::find( form_names, name );
    return at == form_names.end() ? std::nullopt
                                  : std::optional{ static_cast< ElementForm >( at - form_names.begin() ) };
}

std::optional< Anomaly > anomaly_named( std::string_view name ) noexcept
{
    const auto* const at = std::ranges::find( anomaly_names, name );
    return at == anomaly_names.end() ? std::nullopt
                                     : std::optional{ static_cast< Anomaly >( at - anomaly_names.begin() ) };
}

std::expected< Vec6d, Error > form_elements( const Vec6d& state, double mu, ElementForm form )
{
    if ( const auto ok = check_state( state, mu ); !ok )
    {
        return std::unexpected{ ok.error() };
    }
    if ( form == ElementForm::Equinoctial )
    {
        const Equinoctial< double > el = equinoctial( state, mu );
        if ( !std::isfinite( el.h ) || !std::isfinite( el.k ) )
        {
            return refused( "an inclination of 180 deg has no equinoctial elements" );
        }
        return six( el.p, el.f, el.g, el.h, el.k, wrapped( el.L ) );
    }
    auto circular = circular_elements( state, mu );
    if ( !circular || form == ElementForm::Circular )
    {
        return circular;
    }
    const Vec6d& c = *circular;
    const double aop = std::atan2( c[2], c[1] );
    return six( c[0], std::hypot( c[1], c[2] ), c[3], c[4], aop, wrapped( c[5] - aop ) );
}

std::expected< Vec6d, Error > form_state( const Vec6d& elements, double mu, ElementForm form )
{
    if ( !( mu > 0.0 ) )
    {
        return refused( std::format( "mu {} km^3/s^2 must be positive", mu ) );
    }
    const Vec6d& el = elements;
    switch ( form )
    {
    case ElementForm::Keplerian:
    {
        if ( const auto ok = check_conic( el[0], el[1], el[1] * std::cos( el[5] ) ); !ok )
        {
            return std::unexpected{ ok.error() };
        }
        return keplerian_state( el[0], el[1], el[2], el[3], el[4], el[5], mu );
    }
    case ElementForm::Equinoctial:
    {
        if ( !( el[0] > 0.0 ) )
        {
            return refused( std::format( "the semi-latus rectum p {} km must be positive", el[0] ) );
        }
        if ( !( 1.0 + el[1] * std::cos( el[5] ) + el[2] * std::sin( el[5] ) > 0.0 ) )
        {
            return refused( "the true longitude is beyond the hyperbola's asymptote" );
        }
        return state(
            Equinoctial< double >{ .p = el[0], .f = el[1], .g = el[2], .h = el[3], .k = el[4], .L = el[5] }, mu );
    }
    case ElementForm::Circular:
        break;
    }
    const double along = el[1] * std::cos( el[5] ) + el[2] * std::sin( el[5] ); // e cos( nu )
    if ( const auto ok = check_conic( el[0], std::hypot( el[1], el[2] ), along ); !ok )
    {
        return std::unexpected{ ok.error() };
    }
    return state(
        Elements< double >{ .a = el[0], .ex = el[1], .ey = el[2], .i = el[3], .raan = el[4], .u = el[5] }, mu );
}

std::expected< double, Error > anomaly( double value, double e, Anomaly of, Anomaly to )
{
    if ( !( e >= 0.0 ) || e == 1.0 )
    {
        return refused(
            std::format( "an eccentricity of {}: 0 or more, and not 1 (the parabola's are not given)", e ) );
    }
    if ( !std::isfinite( value ) )
    {
        return refused( std::format( "the anomaly {} is not a number", value ) );
    }
    const bool ellipse = e < 1.0;
    // The eccentric anomaly first (an ellipse's within ( -pi, pi ]), then what is asked.
    double big = ellipse ? wrapped( value ) : value;
    if ( of == Anomaly::True && ellipse )
    {
        big = std::atan2( std::sqrt( 1.0 - e * e ) * std::sin( big ), e + std::cos( big ) );
    }
    else if ( of == Anomaly::True )
    {
        const double nu = wrapped( value );
        if ( !( 1.0 + e * std::cos( nu ) > 0.0 ) )
        {
            return refused(
                std::format(
                    "the true anomaly {} rad is beyond the asymptote of e {} ({} rad)", value, e,
                    std::acos( -1.0 / e ) ) );
        }
        big = 2.0 * std::atanh( std::sqrt( ( e - 1.0 ) / ( e + 1.0 ) ) * std::tan( 0.5 * nu ) );
    }
    else if ( of == Anomaly::Mean )
    {
        big = std::copysign(
            ellipse ? eccentric_of_mean( std::abs( big ), e ) : hyperbolic_of_mean( std::abs( big ), e ), big );
    }
    switch ( to )
    {
    case Anomaly::True:
        return ellipse ? std::atan2( std::sqrt( 1.0 - e * e ) * std::sin( big ), std::cos( big ) - e )
                       : 2.0 * std::atan( std::sqrt( ( e + 1.0 ) / ( e - 1.0 ) ) * std::tanh( 0.5 * big ) );
    case Anomaly::Mean:
        return ellipse ? big - e * std::sin( big ) : e * std::sinh( big ) - big;
    case Anomaly::Eccentric:
        break;
    }
    return big;
}

} // namespace lunorbit::dynamics
