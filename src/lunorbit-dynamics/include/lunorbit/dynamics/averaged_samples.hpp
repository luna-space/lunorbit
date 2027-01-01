// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The averaged rates of continuous thrust split by the average's samples (spec 0029 increment 2, the GPU track's G5),
// tier K: sample i's share of the rates (spec 0028 (9), (10), (67) to (75), the model's fraction 1) and the rest (J2's
// secular rates (11), the biases (60), the mass's rate without eclipses), so that an executor may sum the samples on
// its threads. The shares summed and the rest added are averaged_rates to their rounding (the sums' order differs).
// The collocation's form (spec 0028 (19), (73)): the state scaled by p0 and m0, the point's 13 inputs.
#include <cmath>
#include <cstddef>

#include "lunorbit/config.hpp"
#include "lunorbit/dynamics/averaged.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/real.hpp"
#include "lunorbit/math/roots.hpp"
#include "lunorbit/math/vector_ops.hpp"

namespace lunorbit::dynamics
{

// Sample i's share of the rates of ( p, f, g, h, k, m ): the thrust's in the light and the perturbations'; the mass's
// with eclipses alone (its share in the light), else 0 (the rest's).
template< math::Real T >
[[nodiscard]] LUNORBIT_HD AveragedState< T > sample_share(
    const AveragedState< T >& x, const Costates< T >& lambda, const AveragedModel& m, int i,
    const detail::averaged_impl::Places< T >& bodies ) noexcept
{
    namespace impl = detail::averaged_impl;
    const auto pt = impl::point( x, m, i );
    const T acceleration = m.thrust / x[5];
    const Steering< T > law = steering( pt.gauss, lambda, x[0] );
    const Vec3< T > u = impl::pointed( law.direction, m ); // (41)
    T shine = pt.weight;
    if ( m.eclipses )
    {
        shine = shine * impl::light( x, pt.longitude, m, bodies.sun );
    }
    AveragedState< T > out;
    for ( int j = 0; j < 5; ++j )
    {
        out[j] = shine * acceleration * dot( pt.gauss.b[static_cast< std::size_t >( j )], u );
    }
    if ( impl::perturbed( m ) )
    {
        const Vec3< T > ap = impl::perturbation( x, pt.longitude, m, bodies );
        for ( int j = 0; j < 5; ++j )
        {
            out[j] = out[j] + pt.weight * dot( pt.gauss.b[static_cast< std::size_t >( j )], ap );
        }
    }
    out[5] = m.eclipses ? -shine * m.thrust / m.exhaust : T{ 0.0 };
    return out;
}

// The rest: J2's secular rates and the biases, the mass's rate where the light does not enter it.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD AveragedState< T > rates_rest( const AveragedState< T >& x, const AveragedModel& m ) noexcept
{
    AveragedState< T > out;
    for ( int j = 0; j < 6; ++j )
    {
        out[j] = T{ 0.0 };
    }
    detail::averaged_impl::add_j2( x, m, out );
    out[5] = m.eclipses ? T{ 0.0 } : T{ -m.thrust / m.exhaust };
    return out;
}

// Spec 0028 (73): a collocation point's inputs, the scaled state ( p / p0, f, g, h, k, m / m0 ), the costates, the
// fraction (unused: continuous thrust) and the time [s since the bodies' epoch].
inline constexpr std::size_t point_inputs = 13;

// A collocation point read from its inputs: the state unscaled (p [km], m [kg]), the costates, the time; of duals whose
// columns are the inputs (seeded, seeded_along).
template< class T >
struct ScaledPoint
{
    AveragedState< T > x;
    Costates< T > lambda;
    T time;
};

// The Sun's and the Moon's places at the point's time (once for its samples).
template< math::Real T >
[[nodiscard]] LUNORBIT_HD detail::averaged_impl::Places< T > places_at(
    const ScaledPoint< T >& at, const AveragedModel& m ) noexcept
{
    return detail::averaged_impl::places( m, at.time );
}

// Sample i's share of the scaled rates (spec 0028 (19)'s r[0] / p0, r[5] / m0) at the point, and the rest's.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD AveragedState< T > scaled_share(
    const ScaledPoint< T >& at, const AveragedModel& m, double p0, double m0, int i,
    const detail::averaged_impl::Places< T >& bodies ) noexcept
{
    AveragedState< T > r = sample_share( at.x, at.lambda, m, i, bodies );
    r[0] = r[0] / p0;
    r[5] = r[5] / m0;
    return r;
}

template< math::Real T >
[[nodiscard]] LUNORBIT_HD AveragedState< T > scaled_rest(
    const ScaledPoint< T >& at, const AveragedModel& m, double p0, double m0 ) noexcept
{
    AveragedState< T > r = rates_rest( at.x, m );
    r[0] = r[0] / p0;
    r[5] = r[5] / m0;
    return r;
}

// The point's inputs u (13) as duals of N columns, input c on column c (N = 12: the time constant, the rates free of
// it; 13: the time too); the fraction's column 11 never seeded, its partials the zeros they are (continuous thrust).
template< std::size_t N >
[[nodiscard]] LUNORBIT_HD ScaledPoint< math::Dual< double, math::Static< N > > > seeded(
    const double* u, double p0, double m0 ) noexcept
{
    using D = math::Dual< double, math::Static< N > >;
    ScaledPoint< D > out;
    for ( int c = 0; c < 6; ++c )
    {
        out.x[c] = D::variable( u[c], static_cast< std::size_t >( c ) );
    }
    out.x[0] = out.x[0] * p0;
    out.x[5] = out.x[5] * m0;
    for ( int c = 0; c < 5; ++c )
    {
        out.lambda[c] = D::variable( u[6 + c], 6 + static_cast< std::size_t >( c ) );
    }
    if constexpr ( N == point_inputs )
    {
        out.time = D::variable( u[12], 12 );
    }
    else
    {
        out.time = D{ u[12] };
    }
    return out;
}

// The same, every input a dual of N columns nested in a dual of B columns, which carry the directions of inputs
// first to first + B - 1: a scalar's value over them gives its gradient (the inner columns) and its Hessian's rows
// first to first + B - 1 (the outer columns' inner columns). Directions past the last input are not seeded.
template< std::size_t N, std::size_t B = 1 >
[[nodiscard]] LUNORBIT_HD ScaledPoint< math::Dual< math::Dual< double, math::Static< N > >, math::Static< B > > >
seeded_along( const double* u, double p0, double m0, std::size_t first ) noexcept
{
    using D = math::Dual< double, math::Static< N > >;
    using DD = math::Dual< D, math::Static< B > >;
    const auto inner = seeded< N >( u, p0, m0 );
    ScaledPoint< DD > out;
    const auto outer = [first]( const D& v, std::size_t c ) -> DD
    { return c >= first && c < first + B ? DD::variable( v, c - first ) : DD{ v }; };
    for ( int c = 0; c < 6; ++c )
    {
        out.x[c] = outer( D::variable( u[c], static_cast< std::size_t >( c ) ), static_cast< std::size_t >( c ) );
    }
    out.x[0] = out.x[0] * p0;
    out.x[5] = out.x[5] * m0;
    for ( int c = 0; c < 5; ++c )
    {
        out.lambda[c] = outer( inner.lambda[c], 6 + static_cast< std::size_t >( c ) );
    }
    out.time = N == point_inputs ? outer( inner.time, 12 ) : DD{ inner.time };
    return out;
}

// Spec 0029 increment 5: the switched rates (spec 0028 (30) to (34), (75), (78), (85), (86): a fraction below one,
// the model's or a free one) split by the samples, so that an executor sums them on its threads: switched_rates'
// three passes, each a sum over the samples. (32): the switch's moments about the first sample's primal score; (31):
// its threshold by Brent's method on the primal values, every evaluation a sum; (34): the sums at that threshold with
// the logistic's first two derivatives, then the threshold's partials by one expansion about it. Summed in the
// samples' order, switched_by_samples is switched_rates to the bit.

// A sample's score and weight under the law (spec 0028 (30), (32)).
template< math::Real T >
struct SampleScore
{
    T score;
    T weight;
};

template< math::Real T >
[[nodiscard]] LUNORBIT_HD SampleScore< T > sample_score(
    const AveragedState< T >& x, const Costates< T >& lambda, const AveragedModel& m, int i ) noexcept
{
    namespace impl = detail::averaged_impl;
    const auto pt = impl::point( x, m, i );
    const T e = impl::score( x, pt.longitude, steering( pt.gauss, lambda, x[0] ).effectivity, m );
    return SampleScore< T >{ .score = e, .weight = pt.weight };
}

// (32): the moments' sums about `shift`.
template< math::Real T >
struct SwitchMoments
{
    T weights{ 0.0 };
    T sum{ 0.0 };
    T squares{ 0.0 };

    LUNORBIT_HD void add( const SampleScore< T >& s, double shift ) noexcept
    {
        const T d = s.score - shift;
        weights = weights + s.weight;
        sum = sum + s.weight * d;
        squares = squares + s.weight * d * d;
    }
};

// (32): the switch's radius from its moments.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD T switch_radius( const SwitchMoments< T >& s, double shift, const AveragedModel& m ) noexcept
{
    const T deviation = s.sum / s.weights;
    const T mean = shift + deviation;
    const T variance = s.squares / s.weights - deviation * deviation;
    constexpr double floor_share = detail::averaged_impl::switch_floor; // a local copy for device code
    const T floor = floor_share * mean;
    return m.switch_width * sqrt( variance + floor * floor );
}

// (31), (78), (86): a sample's primal score and its weight in the time available (its weight without eclipses or
// the zone), from the primal state and costates and the Sun's primal place.
struct SamplePrimal
{
    double score;
    double lit;
};

[[nodiscard]] LUNORBIT_HD inline SamplePrimal sample_primal(
    const AveragedState< double >& x, const Costates< double >& lambda, const AveragedModel& m, int i,
    const Vec3< double >& sun ) noexcept
{
    namespace impl = detail::averaged_impl;
    const auto pt = impl::point( x, m, i );
    const Steering< double > law = steering( pt.gauss, lambda, x[0] );
    const double e = impl::score( x, pt.longitude, law.effectivity, m );
    const double lit =
        impl::limited( m ) ? pt.weight * impl::available( x, pt.longitude, law.direction, m, sun ) : pt.weight;
    return SamplePrimal{ .score = e, .lit = lit };
}

// (31): the sample's terms of the share thrust at the threshold eta: its weight available and that times the switch.
[[nodiscard]] LUNORBIT_HD inline double switch_on( const SamplePrimal& s, double eta, double radius ) noexcept
{
    return s.lit * detail::averaged_impl::logistic( ( s.score - eta ) / radius ).value;
}

template< math::Real T >
[[nodiscard]] LUNORBIT_HD AveragedState< T > zero_state() noexcept
{
    AveragedState< T > out;
    for ( int j = 0; j < 6; ++j )
    {
        out[j] = T{ 0.0 };
    }
    return out;
}

// (34), (75): the sums of the switched rates over the samples at the threshold.
template< math::Real T >
struct SwitchedSums
{
    T weights{ 0.0 };
    T g0{ 0.0 };
    T g1{ 0.0 };
    T g2{ 0.0 };
    T l0{ 0.0 };
    T l1{ 0.0 };
    T l2{ 0.0 };
    T lights{ 0.0 };
    AveragedState< T > r0{ zero_state< T >() };
    AveragedState< T > r1{ zero_state< T >() };
    AveragedState< T > r2{ zero_state< T >() };
    AveragedState< T > forced{ zero_state< T >() }; // (67): the perturbations' share, whatever the switch
};

// Sample i's terms of the sums, added into `into` (switched_rates' loop body).
template< math::Real T >
LUNORBIT_HD void add_switched_sample(
    SwitchedSums< T >& into, const AveragedState< T >& x, const Costates< T >& lambda, const AveragedModel& m, int i,
    double threshold, const T& radius, const detail::averaged_impl::Places< T >& bodies ) noexcept
{
    namespace impl = detail::averaged_impl;
    const auto pt = impl::point( x, m, i );
    if ( impl::perturbed( m ) )
    {
        const Vec3< T > ap = impl::perturbation( x, pt.longitude, m, bodies );
        for ( int j = 0; j < 5; ++j )
        {
            into.forced[j] = into.forced[j] + pt.weight * dot( pt.gauss.b[static_cast< std::size_t >( j )], ap );
        }
    }
    const Steering< T > law = steering( pt.gauss, lambda, x[0] );
    const T score = impl::score( x, pt.longitude, law.effectivity, m );
    const auto s = impl::logistic( ( score - threshold ) / radius );
    into.weights = into.weights + pt.weight;
    into.g0 = into.g0 + pt.weight * s.value;
    into.g1 = into.g1 + pt.weight * s.first;
    into.g2 = into.g2 + pt.weight * s.second;
    T shine = pt.weight;
    if ( impl::limited( m ) )
    {
        shine = shine * impl::available( x, pt.longitude, law.direction, m, bodies.sun );
        into.lights = into.lights + shine;
        into.l0 = into.l0 + shine * s.value;
        into.l1 = into.l1 + shine * s.first;
        into.l2 = into.l2 + shine * s.second;
    }
    const T acceleration = m.thrust / x[5];
    const Vec3< T > u = impl::pointed( law.direction, m ); // (41)
    for ( int j = 0; j < 5; ++j )
    {
        const T c = shine * acceleration * dot( pt.gauss.b[static_cast< std::size_t >( j )], u );
        into.r0[j] = into.r0[j] + c * s.value;
        into.r1[j] = into.r1[j] + c * s.first;
        into.r2[j] = into.r2[j] + c * s.second;
    }
}

// (34), (75): the rates from the sums (switched_rates' end).
template< math::Real T >
[[nodiscard]] LUNORBIT_HD AveragedState< T > switched_finish(
    const SwitchedSums< T >& s, const AveragedState< T >& x, const AveragedModel& m, const T& fraction,
    const T& radius ) noexcept
{
    namespace impl = detail::averaged_impl;
    AveragedState< T > rates;
    for ( int j = 0; j < 6; ++j )
    {
        rates[j] = T{ 0.0 };
    }
    const T inverse = 1.0 / radius;
    const bool limited = impl::limited( m );
    const T& on = limited ? s.l0 : s.g0;
    const T& first_sum = limited ? s.l1 : s.g1;
    const T& second_sum = limited ? s.l2 : s.g2;
    const T& base = limited ? s.lights : s.weights;
    const T share = on / base - fraction;
    const T slope = -first_sum * inverse / base;
    const T curvature = second_sum * inverse * inverse / base;
    const T first = -share / slope;
    const T shift = first - curvature / ( 2.0 * slope ) * first * first;
    const bool perturbed = impl::perturbed( m );
    for ( int j = 0; j < 5; ++j )
    {
        rates[j] = s.r0[j] - s.r1[j] * inverse * shift + 0.5 * s.r2[j] * inverse * inverse * shift * shift;
        if ( perturbed )
        {
            rates[j] = rates[j] + s.forced[j];
        }
    }
    impl::add_j2( x, m, rates );
    rates[5] = -fraction * m.thrust / m.exhaust;
    if ( limited )
    {
        const T lit = ( s.l0 - s.l1 * inverse * shift + 0.5 * s.l2 * inverse * inverse * shift * shift ) / s.weights;
        rates[5] = -lit * m.thrust / m.exhaust;
    }
    return rates;
}

// The primal copies the threshold's search reads.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD AveragedState< double > primal_state( const AveragedState< T >& x ) noexcept
{
    AveragedState< double > out;
    for ( int j = 0; j < 6; ++j )
    {
        out[j] = math::primal( x[j] );
    }
    return out;
}

template< math::Real T >
[[nodiscard]] LUNORBIT_HD Costates< double > primal_costates( const Costates< T >& lambda ) noexcept
{
    Costates< double > out;
    for ( int j = 0; j < 5; ++j )
    {
        out[j] = math::primal( lambda[j] );
    }
    return out;
}

// The Sun's primal place for the light and the zone (zero without them), as thrust_switch takes it.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD Vec3< double > primal_sun( const AveragedModel& m, const T& time ) noexcept
{
    if ( !detail::averaged_impl::limited( m ) )
    {
        return Vec3< double >{ 0.0, 0.0, 0.0 };
    }
    const auto place = detail::averaged_impl::places( m, math::primal( time ) ).sun;
    return Vec3< double >{ math::primal( place[0] ), math::primal( place[1] ), math::primal( place[2] ) };
}

// (31): the bracket of the threshold's search from the primal scores' extremes and the radius.
struct ThresholdBracket
{
    double low;
    double high;
};

[[nodiscard]] LUNORBIT_HD inline ThresholdBracket threshold_bracket(
    double lowest, double highest, double radius ) noexcept
{
    constexpr double limit = detail::averaged_impl::logistic_limit; // a local copy for device code
    return ThresholdBracket{ .low = lowest - limit * radius, .high = highest + limit * radius };
}

// The same, every sum in the samples' order on one thread: switched_rates to the bit (the reference of an executor's).
template< math::Real T >
[[nodiscard]] LUNORBIT_HD AveragedState< T > switched_by_samples(
    const AveragedState< T >& x, const Costates< T >& lambda, const AveragedModel& m, const T& fraction,
    const At< T >& time = At< T >{ T{ 0.0 } } ) noexcept
{
    // (32)
    double shift = 0.0;
    double lowest = 0.0;
    double highest = 0.0;
    SwitchMoments< T > moments;
    for ( int i = 0; i < m.samples; ++i )
    {
        const auto s = sample_score( x, lambda, m, i );
        const double value = math::primal( s.score );
        if ( i == 0 )
        {
            shift = value;
            lowest = value;
            highest = value;
        }
        lowest = std::fmin( lowest, value );
        highest = std::fmax( highest, value );
        moments.add( s, shift );
    }
    const T radius = switch_radius( moments, shift, m );
    // (31)
    const auto xd = primal_state( x );
    const auto ld = primal_costates( lambda );
    const auto sun = primal_sun( m, time.t );
    const double r = math::primal( radius );
    const double phi = math::primal( fraction );
    const auto share = [&]( double eta )
    {
        double w = 0.0;
        double on = 0.0;
        for ( int i = 0; i < m.samples; ++i )
        {
            const auto s = sample_primal( xd, ld, m, i, sun );
            w += s.lit;
            on += switch_on( s, eta, r );
        }
        return on / w - phi;
    };
    const auto bracket = threshold_bracket( lowest, highest, r );
    const auto root = math::brent_root(
        share, bracket.low, bracket.high, share( bracket.low ), share( bracket.high ), 1e-13 * r, 200 );
    // (34)
    SwitchedSums< T > sums;
    const auto bodies = detail::averaged_impl::places( m, time.t );
    for ( int i = 0; i < m.samples; ++i )
    {
        add_switched_sample( sums, x, lambda, m, i, root.x, radius, bodies );
    }
    return switched_finish( sums, x, m, fraction, radius );
}

} // namespace lunorbit::dynamics
