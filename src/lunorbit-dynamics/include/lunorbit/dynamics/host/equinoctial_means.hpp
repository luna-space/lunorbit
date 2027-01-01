// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Mean equinoctial elements by numerical averaging (spec 0028 (27), (28)), tier H: the osculating ( p, f, g, h, k ) of
// a stored solution averaged in time with a triangular weight over the revolution before and the revolution after an
// epoch, the revolutions bounded by the passes of the osculating true longitude through the value it has there; the
// mean belongs to the weight's centroid. The averaged state of spec 0028 is this mean to first order: (9) averages
// over time, and the short-period terms of J2 (and of the thrust) average out over a revolution. Unlike the nodal
// period of spec 0021 (3), it holds at any eccentricity below one and at zero inclination (the true longitude is
// defined for prograde orbits), and the triangle's weight vanishes at the window's ends, so that where they fall in the
// short-period terms does not matter: a box over one revolution leaves A dT / T of a term of amplitude A when the
// window is dT off the term's period, tens of metres of a at a GTO's perigee; the triangle leaves the square of that.
//
// The coasting mean (27): the model's dynamics alone from a state, a revolution and a quarter each way, the triangle
// centred on the state's epoch. Its inverse (28): the osculating state whose coasting mean is given, its
// osculating true longitude given, by the fixed point y <- y + ( ybar_target - ybar( y ) ) from y = ybar_target; the
// map from y to ybar is the identity less the short-period terms, which change with the elements at the size of J2's
// effect (1e-3 and below), so that each iteration gains about three digits.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <expected>
#include <format>
#include <limits>
#include <numbers>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "lunorbit/dynamics/dop853.hpp"
#include "lunorbit/dynamics/equinoctial.hpp"
#include "lunorbit/dynamics/host/integrate.hpp"
#include "lunorbit/dynamics/host/mean_elements.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/epoch.hpp"

namespace lunorbit::dynamics
{

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
// The mean ( p [km], f, g, h, k ) at the weight's centroid, and the window's two revolutions [s].
template< time_frames::TimeScale S >
struct EquinoctialMean
{
    time_frames::Epoch< S > epoch{};
    Vec< double, 5 > elements{ Vec< double, 5 >::Zero() };
    double before{ 0.0 };
    double after{ 0.0 };
    // The mean longitude, the longitude of perigee plus the mean anomaly [rad] (coasting_mean's; NaN from
    // triangular_mean): spec 0032 section 7.4's mean argument of latitude is it less the mean node.
    double longitude{ std::numeric_limits< double >::quiet_NaN() };
};

struct EquinoctialMeanOptions
{
    Options integration{ .rtol = 1e-11, .atol = 1e-11 };
    double tolerance{ 1e-10 };      // (28): the largest change of p / p, f, g, h, k at convergence
    int max_iterations{ 20 };       // (28)
    double event_tolerance{ 1e-6 }; // the passes' epochs [s]
};

// (28): the osculating state, the iterations it took and the last residual (p's relative, the others' absolute).
struct EquinoctialMeanState
{
    Vec6d x{ Vec6d::Zero() };
    int iterations{ 0 };
    double residual{ 0.0 };
};
// NOLINTEND(readability-redundant-member-init)

namespace detail::equinoctial_means_impl
{

[[nodiscard]] inline Error failed( std::string message )
{
    return Error{ .component = "dynamics.equinoctial_means", .message = std::move( message ) };
}

[[nodiscard]] inline Vec< double, 5 > osculating( const Vec6d& x, double mu ) noexcept
{
    const auto e = equinoctial( x, mu );
    return Vec< double, 5 >{ e.p, e.f, e.g, e.h, e.k };
}

// The integral of w( t ) y( x( t ), t ) over [ a, b ] (seconds since the solution's origin), w linear from wa at a to
// wb at b, by the 8-point Gauss-Legendre rule on the part of each step within [ a, b ]: the steps follow the orbit
// (short at a perigee), so the rule's nodes do too. The solution may run either way; y gives a fixed-size vector.
template< class T, int N, time_frames::TimeScale S, class Y >
[[nodiscard]] auto weighted_integral_of(
    const Solution< T, N, S >& sol, double a, double b, double wa, double wb, const Y& y )
    -> std::expected< std::invoke_result_t< const Y&, const Vec6d&, double >, Error >
{
    using V = std::invoke_result_t< const Y&, const Vec6d&, double >;
    namespace gl = mean_elements_impl;
    const auto& segments = sol.trajectory.segments;
    const bool forward = sol.trajectory.forward();
    const double first_time = sol.time( sol.trajectory.start );
    const double last_time = sol.time( sol.trajectory.end.t );
    constexpr double slack = 1e-6; // s
    if ( segments.empty() || a < std::min( first_time, last_time ) - slack ||
         b > std::max( first_time, last_time ) + slack )
    {
        return std::unexpected{ failed( "the window is not within the solution" ) };
    }
    V sum = V::Zero();
    // Forward, the first step that ends after a; backward, every step.
    auto it = segments.begin();
    if ( forward )
    {
        it = std::ranges::partition_point( segments, [&]( const auto& seg ) { return sol.time( seg.end() ) <= a; } );
    }
    for ( ; it != segments.end(); ++it )
    {
        const double start = sol.time( it->t );
        const double low = std::min( start, start + it->h );
        if ( forward && low >= b )
        {
            break;
        }
        const double u = std::max( a, low );
        const double v = std::min( b, std::max( start, start + it->h ) );
        if ( !( v > u ) )
        {
            continue;
        }
        const double middle = 0.5 * ( u + v );
        const double half = 0.5 * ( v - u );
        for ( std::size_t j = 0; j < 2 * gl::gauss_nodes.size(); ++j )
        {
            const double node = ( j % 2 == 0 ? -1.0 : 1.0 ) * gl::gauss_nodes[j / 2];
            const double t = middle + node * half;
            const double w = wa + ( wb - wa ) * ( t - a ) / ( b - a );
            const Vec6d x = dense_primal( *it, ( t - start ) / it->h ).template head< 6 >();
            sum += ( gl::gauss_weights[j / 2] * half * w ) * y( x, t );
        }
    }
    return sum;
}

// The osculating ( p, f, g, h, k )'s integral.
template< class T, int N, time_frames::TimeScale S >
[[nodiscard]] std::expected< Vec< double, 5 >, Error > weighted_integral(
    const Solution< T, N, S >& sol, double mu, double a, double b, double wa, double wb )
{
    return weighted_integral_of(
        sol, a, b, wa, wb, [mu]( const Vec6d& x, double /*t*/ ) { return osculating( x, mu ); } );
}

// The osculating mean longitude of x, the longitude of perigee plus the mean anomaly [rad]: the true longitude less
// the equation of the centre, from the equinoctial elements (defined at e = 0 and i = 0).
[[nodiscard]] inline double mean_longitude( const Vec6d& x, double mu ) noexcept
{
    const auto el = equinoctial( x, mu );
    const double e = std::hypot( el.f, el.g );
    const double perigee = std::atan2( el.g, el.f );
    const double nu = el.L - perigee;
    const double eccentric = std::atan2( std::sqrt( 1.0 - e * e ) * std::sin( nu ), e + std::cos( nu ) );
    return perigee + eccentric - e * std::sin( eccentric );
}

// The triangle's half width about t: half the time between the passes a revolution before t and a revolution after
// it (seconds from t; t's own pass, if found again, lies between them); infinite where either is missing.
[[nodiscard]] inline double half_width(
    const std::vector< double >& earlier, const std::vector< double >& later, double period ) noexcept
{
    double before = -std::numeric_limits< double >::infinity();
    double after = std::numeric_limits< double >::infinity();
    for ( const double p : earlier )
    {
        if ( p < -0.5 * period )
        {
            before = std::max( before, p );
        }
    }
    for ( const double p : later )
    {
        if ( p > 0.5 * period )
        {
            after = std::min( after, p );
        }
    }
    return 0.5 * ( after - before );
}

} // namespace detail::equinoctial_means_impl

// The Keplerian period of the osculating orbit of x [s], NaN if it is not bound.
[[nodiscard]] inline double keplerian_period( const Vec6d& x, double mu ) noexcept
{
    const auto e = equinoctial( x, mu );
    const double one_minus_e2 = 1.0 - e.f * e.f - e.g * e.g;
    if ( !( e.p > 0.0 ) || !( one_minus_e2 > 0.0 ) )
    {
        return std::numeric_limits< double >::quiet_NaN();
    }
    const double a = e.p / one_minus_e2;
    return 2.0 * std::numbers::pi * std::sqrt( a * a * a / mu );
}

// (27): the triangular mean of the stored solution with its apex at c and its ends at a < c < b (seconds since the
// solution's origin): the integral of w y over [ a, b ], w rising from 0 at a to 1 at c and falling to 0 at b, over
// the weight's integral ( b - a ) / 2; at the centroid c + ( ( b - c ) - ( c - a ) ) / 3. The solution must be
// forward and hold [ a, b ].
template< class T, int N, time_frames::TimeScale S >
[[nodiscard]] std::expected< EquinoctialMean< S >, Error > triangular_mean(
    const Solution< T, N, S >& sol, double mu, double a, double c, double b )
{
    namespace impl = detail::equinoctial_means_impl;
    if ( !( a < c ) || !( c < b ) )
    {
        return std::unexpected{ impl::failed( "a triangular mean needs a < c < b" ) };
    }
    const auto rising = impl::weighted_integral( sol, mu, a, c, 0.0, 1.0 );
    const auto falling = impl::weighted_integral( sol, mu, c, b, 1.0, 0.0 );
    if ( !rising || !falling )
    {
        return std::unexpected{ rising ? falling.error() : rising.error() };
    }
    const double before = c - a;
    const double after = b - c;
    const auto centroid = time_frames::Duration::nearest( c + ( after - before ) / 3.0 );
    if ( !centroid )
    {
        return std::unexpected{ impl::failed( "the centroid's epoch is out of range" ) };
    }
    return EquinoctialMean< S >{ .epoch = sol.origin + *centroid,
                                 .elements = ( *rising + *falling ) / ( 0.5 * ( b - a ) ),
                                 .before = before,
                                 .after = after };
}

// The passes of the osculating true longitude through `longitude` (mod 2 pi) on the stored solution, in seconds since
// its origin: the rising zeros of sin( L - longitude ), one a revolution for a prograde orbit.
template< class T, int N, time_frames::TimeScale S >
[[nodiscard]] std::expected< std::vector< double >, Error > longitude_passes(
    const Solution< T, N, S >& sol, double mu, double longitude, double tolerance = 1e-6 )
{
    const auto g = [mu, longitude]( const auto& x )
    {
        using std::sin;
        return sin( equinoctial( x, mu ).L - longitude );
    };
    const auto found = find_events( sol, g, Crossing::Rising, tolerance );
    if ( !found )
    {
        return std::unexpected{ found.error() };
    }
    std::vector< double > out;
    out.reserve( found->size() );
    for ( const auto& f : *found )
    {
        out.push_back( f.time );
    }
    return out;
}

// (27): the coasting mean at t of the state x (in the frame of f, whose z axis is the equator's pole for the
// elements): f alone from x, a revolution and a quarter back and a revolution and a quarter on, each from x itself; the
// triangle centred on t, its half width the mean of the two revolutions about t (from the passes of x's true longitude
// one revolution before and after).
template< class F >
[[nodiscard]] std::expected< EquinoctialMean< time_frames::TimeScale::TDB >, Error > coasting_mean(
    const F& f, const time_frames::Epoch< time_frames::TimeScale::TDB >& t, const Vec6d& x, double mu,
    const EquinoctialMeanOptions& options = {} )
{
    namespace impl = detail::equinoctial_means_impl;
    const double period = keplerian_period( x, mu );
    if ( !std::isfinite( period ) )
    {
        return std::unexpected{ impl::failed( "the state is not on a bound orbit" ) };
    }
    const auto reach = time_frames::Duration::nearest( 1.25 * period );
    if ( !reach )
    {
        return std::unexpected{ impl::failed( "the orbit's period is out of range" ) };
    }
    const auto back = integrate( f, t, x, t - *reach, options.integration );
    const auto on = integrate( f, t, x, t + *reach, options.integration );
    if ( !back || !on )
    {
        return std::unexpected{ back ? on.error() : back.error() };
    }
    const double longitude = equinoctial( x, mu ).L;
    const auto earlier = longitude_passes( *back, mu, longitude, options.event_tolerance );
    const auto later = longitude_passes( *on, mu, longitude, options.event_tolerance );
    if ( !earlier || !later )
    {
        return std::unexpected{ earlier ? later.error() : earlier.error() };
    }
    const double half = impl::half_width( *earlier, *later, period );
    if ( !( half < reach->to_seconds() ) )
    {
        return std::unexpected{ impl::failed(
            std::format(
                "no revolution either side of the epoch ({} and {} passes in {:.0f} s either way)", earlier->size(),
                later->size(), reach->to_seconds() ) ) };
    }
    const auto rising = impl::weighted_integral( *back, mu, -half, 0.0, 0.0, 1.0 );
    const auto falling = impl::weighted_integral( *on, mu, 0.0, half, 1.0, 0.0 );
    if ( !rising || !falling )
    {
        return std::unexpected{ rising ? falling.error() : rising.error() };
    }
    // The mean longitude (spec 0032 section 7.4): the triangle's mean of the true longitude less its mean rate over the
    // window, 2 pi / half, about the osculating mean longitude at t. The triangle of half width a revolution takes out
    // every harmonic of the revolution, so of the equation of the centre ( nu - M, below pi in size on a bound orbit).
    const double reference = impl::mean_longitude( x, mu );
    const double rate = 2.0 * std::numbers::pi / half;
    const auto drift = [&]( const Vec6d& y, double s )
    {
        return Vec< double, 1 >{ std::remainder(
            equinoctial( y, mu ).L - rate * s - reference, 2.0 * std::numbers::pi ) };
    };
    const auto rising_l = impl::weighted_integral_of( *back, -half, 0.0, 0.0, 1.0, drift );
    const auto falling_l = impl::weighted_integral_of( *on, 0.0, half, 1.0, 0.0, drift );
    if ( !rising_l || !falling_l )
    {
        return std::unexpected{ rising_l ? falling_l.error() : rising_l.error() };
    }
    return EquinoctialMean< time_frames::TimeScale::TDB >{ .epoch = t,
                                                           .elements = ( *rising + *falling ) / half,
                                                           .before = half,
                                                           .after = half,
                                                           .longitude =
                                                               reference + ( *rising_l + *falling_l )[0] / half };
}

// (28): the osculating state at t whose coasting mean (27) is `mean` ( p [km], f, g, h, k ), at the osculating true
// longitude `longitude` [rad]; by the fixed point on the osculating elements from the mean itself.
template< class F >
[[nodiscard]] std::expected< EquinoctialMeanState, Error > coasting_state(
    const F& f, const time_frames::Epoch< time_frames::TimeScale::TDB >& t, const Vec< double, 5 >& mean,
    double longitude, double mu, const EquinoctialMeanOptions& options = {} )
{
    namespace impl = detail::equinoctial_means_impl;
    if ( !( mean[0] > 0.0 ) || !( mean[1] * mean[1] + mean[2] * mean[2] < 1.0 ) || !std::isfinite( longitude ) )
    {
        return std::unexpected{ impl::failed( "the mean elements are not a bound orbit" ) };
    }
    Vec< double, 5 > y = mean;
    double residual = 0.0;
    for ( int iteration = 1; iteration <= options.max_iterations; ++iteration )
    {
        const Vec6d x =
            state( Equinoctial< double >{ .p = y[0], .f = y[1], .g = y[2], .h = y[3], .k = y[4], .L = longitude }, mu );
        const auto m = coasting_mean( f, t, x, mu, options );
        if ( !m )
        {
            return std::unexpected{ m.error() };
        }
        const Vec< double, 5 > r = mean - m->elements;
        residual = std::max( std::fabs( r[0] ) / mean[0], r.tail< 4 >().cwiseAbs().maxCoeff() );
        if ( residual <= options.tolerance )
        {
            return EquinoctialMeanState{ .x = x, .iterations = iteration, .residual = residual };
        }
        y += r;
    }
    return std::unexpected{ impl::failed(
        std::format(
            "the osculating state of the mean elements did not converge in {} iterations (residual {:.1e})",
            options.max_iterations, residual ) ) };
}

} // namespace lunorbit::dynamics
