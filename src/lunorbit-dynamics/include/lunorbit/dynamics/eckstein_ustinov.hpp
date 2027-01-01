// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Analytical mean elements (spec 0021 (5), (5a) to (5f)), tier K: the J2 short-period terms of the Eckstein-Ustinov
// theory for near-circular orbits, as given by Spiridonova, Kirschner and Hugentobler (ISSFD 2014) after Eckstein
// and Hechler (ESRO SR-13, 1970), with the two corrections the spec explains (lambda' with beta^2, cos i for
// sqrt( 1 - beta^2 )). The elements carry the mean argument of latitude lambda = omega + M instead of the true one;
// (5e) and (5f) convert without omega on its own, so everything stays regular at e = 0. Generic over the scalar
// type and branch-free (ADR-0005): fixed numbers of iterations, so duals give the partials.
#include "lunorbit/config.hpp"
#include "lunorbit/dynamics/elements.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/real.hpp"

namespace lunorbit::dynamics
{

// Spec 0021 (5a): the elements with the mean argument of latitude.
template< math::Real T >
struct NonsingularElements
{
    T a{};      // semi-major axis
    T ex{};     // l = e cos( omega )
    T ey{};     // h = e sin( omega )
    T i{};      // inclination
    T raan{};   // right ascension of the ascending node
    T lambda{}; // omega + M
};

// The zonal term the theory takes: J2 = -C20 unnormalised, and the field's reference radius (km).
struct ZonalJ2Field
{
    double j2{ 0.0 };
    double radius{ 0.0 };
};

namespace detail::eckstein_ustinov_impl
{

// s = sqrt( 1 - l^2 - h^2 ) and b = 1 / ( 1 + s ) of (5e).
template< math::Real T >
struct Shape
{
    T s;
    T b;
};

template< math::Real T >
[[nodiscard]] LUNORBIT_HD Shape< T > shape( const T& l, const T& h ) noexcept
{
    const T s = sqrt( 1.0 - l * l - h * h );
    return Shape< T >{ .s = s, .b = 1.0 / ( 1.0 + s ) };
}

} // namespace detail::eckstein_ustinov_impl

// Spec 0021 (5e): the mean argument of latitude of osculating elements.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD T mean_argument_of_latitude( const Elements< T >& el ) noexcept
{
    const T& l = el.ex;
    const T& h = el.ey;
    const auto [s, b] = detail::eckstein_ustinov_impl::shape( l, h );
    const T cu = cos( el.u );
    const T su = sin( el.u );
    const T r = s * s / ( 1.0 + l * cu + h * su ); // r / a
    const T x = r * cu + l;
    const T y = r * su + h;
    const T cf = ( ( 1.0 - b * l * l ) * x - b * h * l * y ) / s;
    const T sf = ( ( 1.0 - b * h * h ) * y - b * h * l * x ) / s;
    const T f = atan2( sf, cf );
    return f - l * sf + h * cf;
}

// Spec 0021 (5e), (5f): the true argument of latitude from the mean one; Newton's method on Kepler's equation
// lambda = F - l sin F + h cos F, `steps` times from F = lambda.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD T true_argument_of_latitude( const T& lambda, const T& l, const T& h, int steps = 6 ) noexcept
{
    T f = lambda;
    for ( int k = 0; k < steps; ++k )
    {
        const T cf = cos( f );
        const T sf = sin( f );
        f = f - ( f - l * sf + h * cf - lambda ) / ( 1.0 - l * cf - h * sf );
    }
    const auto [s, b] = detail::eckstein_ustinov_impl::shape( l, h );
    const T cf = cos( f );
    const T sf = sin( f );
    // r cos u and r sin u over a; atan2 needs only their ratio.
    return atan2( ( 1.0 - b * l * l ) * sf + b * h * l * cf - h, ( 1.0 - b * h * h ) * cf + b * h * l * sf - l );
}

// The elements with lambda in place of u, and back.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD NonsingularElements< T > nonsingular( const Elements< T >& el ) noexcept
{
    return NonsingularElements< T >{
        .a = el.a, .ex = el.ex, .ey = el.ey, .i = el.i, .raan = el.raan, .lambda = mean_argument_of_latitude( el )
    };
}

template< math::Real T >
[[nodiscard]] LUNORBIT_HD Elements< T > classical( const NonsingularElements< T >& el, int steps = 6 ) noexcept
{
    return Elements< T >{ .a = el.a,
                          .ex = el.ex,
                          .ey = el.ey,
                          .i = el.i,
                          .raan = el.raan,
                          .u = true_argument_of_latitude( el.lambda, el.ex, el.ey, steps ) };
}

// Spec 0021 (5b), (5c): the short-period terms Delta( mean ), osculating = mean + Delta.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD NonsingularElements< T > eckstein_ustinov_terms(
    const NonsingularElements< T >& mean, const ZonalJ2Field& field ) noexcept
{
    const T& a = mean.a;
    const T& l = mean.ex;
    const T& h = mean.ey;
    const T ratio = field.radius / a;
    const T g = -field.j2 * ratio * ratio;
    const T beta = sin( mean.i );
    const T c = cos( mean.i );
    const T b2 = beta * beta;
    const T lambda_rate = 1.0 - 1.5 * g * ( 3.0 - 4.0 * b2 ); // lambda'
    const T k = -1.5 * g / lambda_rate;                       // -( 3 / 2 lambda' ) G

    const T s1 = sin( mean.lambda );
    const T c1 = cos( mean.lambda );
    const T s2 = sin( 2.0 * mean.lambda );
    const T c2 = cos( 2.0 * mean.lambda );
    const T s3 = sin( 3.0 * mean.lambda );
    const T c3 = cos( 3.0 * mean.lambda );
    const T s4 = sin( 4.0 * mean.lambda );
    const T c4 = cos( 4.0 * mean.lambda );

    NonsingularElements< T > d;
    d.a = k * a *
              ( ( 2.0 - 3.5 * b2 ) * l * c1 + ( 2.0 - 2.5 * b2 ) * h * s1 + b2 * c2 + 3.5 * b2 * ( l * c3 + h * s3 ) ) +
          0.75 * a * g * g * b2 * ( 7.0 * ( 2.0 - 3.0 * b2 ) * c2 + b2 * c4 );
    d.ey = k * ( ( 1.0 - 1.75 * b2 ) * s1 + ( 1.0 - 3.0 * b2 ) * l * s2 + ( -1.5 + 2.0 * b2 ) * h * c2 +
                 7.0 / 12.0 * b2 * s3 + 17.0 / 8.0 * b2 * ( l * s4 - h * c4 ) );
    d.ex = k * ( ( 1.0 - 1.25 * b2 ) * c1 + 0.5 * ( 3.0 - 5.0 * b2 ) * l * c2 + ( 2.0 - 1.5 * b2 ) * h * s2 +
                 7.0 / 12.0 * b2 * c3 + 17.0 / 8.0 * b2 * ( l * c4 + h * s4 ) );
    d.i = 0.5 * k * beta * c * ( -l * c1 + h * s1 + c2 + 7.0 / 3.0 * ( l * c3 + h * s3 ) );
    d.raan = -k * c * ( 3.5 * l * s1 - 2.5 * h * c1 - 0.5 * s2 - 7.0 / 6.0 * l * s3 + 7.0 / 6.0 * h * c3 );
    d.lambda =
        k * ( ( 10.0 - 119.0 / 8.0 * b2 ) * l * s1 + ( 85.0 / 8.0 * b2 - 9.0 ) * h * c1 + ( 2.0 * b2 - 0.5 ) * s2 +
              ( -7.0 / 6.0 + 119.0 / 24.0 * b2 ) * ( l * s3 - h * c3 ) - ( 3.0 - 5.25 * b2 ) * l * s1 +
              ( 3.0 - 3.75 * b2 ) * h * c1 - 0.75 * b2 * s2 - 1.75 * b2 * ( l * s3 - h * c3 ) );
    return d;
}

// Spec 0021 (5c): the osculating elements of mean ones.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD NonsingularElements< T > eckstein_ustinov_osculating(
    const NonsingularElements< T >& mean, const ZonalJ2Field& field ) noexcept
{
    const NonsingularElements< T > d = eckstein_ustinov_terms( mean, field );
    return NonsingularElements< T >{ .a = mean.a + d.a,
                                     .ex = mean.ex + d.ex,
                                     .ey = mean.ey + d.ey,
                                     .i = mean.i + d.i,
                                     .raan = mean.raan + d.raan,
                                     .lambda = mean.lambda + d.lambda };
}

// Spec 0021 (5d): the mean elements of osculating ones, by `steps` fixed-point steps from the osculating elements.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD NonsingularElements< T > eckstein_ustinov_mean(
    const NonsingularElements< T >& osculating, const ZonalJ2Field& field, int steps = 5 ) noexcept
{
    NonsingularElements< T > mean = osculating;
    for ( int k = 0; k < steps; ++k )
    {
        const NonsingularElements< T > d = eckstein_ustinov_terms( mean, field );
        mean = NonsingularElements< T >{ .a = osculating.a - d.a,
                                         .ex = osculating.ex - d.ex,
                                         .ey = osculating.ey - d.ey,
                                         .i = osculating.i - d.i,
                                         .raan = osculating.raan - d.raan,
                                         .lambda = osculating.lambda - d.lambda };
    }
    return mean;
}

// Spec 0021 (5): the analytical mean elements of the state x (r, v) for the gravitational parameter mu.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD NonsingularElements< T > analytical_mean_elements(
    const Vec6< T >& x, double mu, const ZonalJ2Field& field, int steps = 5 ) noexcept
{
    return eckstein_ustinov_mean( nonsingular( elements( x, mu ) ), field, steps );
}

// The state of analytical mean elements: the osculating elements (5c), then (5f) and the state of (1).
template< math::Real T >
[[nodiscard]] LUNORBIT_HD Vec6< T > analytical_mean_state(
    const NonsingularElements< T >& mean, double mu, const ZonalJ2Field& field ) noexcept
{
    return state( classical( eckstein_ustinov_osculating( mean, field ) ), mu );
}

} // namespace lunorbit::dynamics
