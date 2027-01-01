// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Stormer-Cowell with Adams velocities in PEC mode at a fixed step (spec 0013, increment 2). Tier K (ADR-0025):
// no allocation, no exceptions, device-callable; generic over the scalar type T like DOP853.
//
// Second-order dynamics: x = ( r, v ) with N = 2 half, and x' = f( t, x ) = ( v, a( t, r, v ) ). Only a, the second
// half of f, is used; the first half must equal v (checked on value parts at the start). With the step h, the
// order k and the coefficients of eqs. (3), (4) (stormer_cowell_tableau.hpp), each step is (eq. (5)):
//
//   predict    d' = d_n + h^2 sum_{q<k} p_q a_{n-q},  r' = r_n + d',  v' = v_n + h sum_{q<k} b_q a_{n-q}
//   evaluate   a_{n+1} = a( t_{n+1}, r', v' )                                  (one evaluation: PEC)
//   correct    d_{n+1} = d_n + h^2 sum_{q<=k} c_q a_{n+1-q},  r_{n+1} = r_n + d_{n+1},
//              v_{n+1} = v_n + h sum_{q<=k} m_q a_{n+1-q}
//
// with d_n = r_n - r_{n-1}. The three running sums are compensated (Kahan), so that their round-off does not grow
// with the number of steps; this is the difference form of Gauss-Jackson's summed form. The history holds the
// evaluations at the predicted states (PEC), and velocity-dependent forces see the predicted velocity v'.
//
// Functional core (ADR-0028), with the state updated in place: it holds the acceleration history, about 60 numbers
// of type T, and a copy per step would double the on-board stack (ADR-0025). Each function returns a status:
//   stormer_cowell_start( f, settings, t0, x0, t_end, delta0, ws, sink, state )  state at t_{k-1} (DOP853 start)
//   stormer_cowell_step( f, tableau, state, dense )                       state at t_{n+1}; unchanged on failure
//   stormer_cowell_integrate( f, tableau, settings, t_end, state, sink )   state at the last grid epoch
//   stormer_cowell_finish( f, settings, state, t_end, ws, sink )           -> DOP853 state at t_end
// States are plain values: a run restarted from a copy repeats bitwise. Step epochs t_n = t_0 + n Delta are exact,
// with Delta a multiple of 2^-18 s (spec 0003 (7)).
//
// Rule 1 of spec 0003 holds: the step is fixed and the error estimate (eq. (7)) uses value parts only, so the
// derivative parts are the exact derivatives of the discrete map (the co-propagated STM).

#include <array>
#include <cmath>
#include <concepts>
#include <cstdint>
#include <utility>

#include "lunorbit/config.hpp"
#include "lunorbit/dynamics/dop853.hpp"
#include "lunorbit/dynamics/integration.hpp"
#include "lunorbit/dynamics/stormer_cowell_tableau.hpp"
#include "lunorbit/expected.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/real.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/epoch.hpp"

namespace lunorbit::dynamics
{

namespace stormer_cowell
{

// The intervals of periodicity of eq. (5) on y'' = -w^2 y: the largest h w for which the solution stays bounded over
// 10^5 steps (measured; spec 0013, "Stability"). 0 outside min_order .. max_order.
[[nodiscard]] LUNORBIT_HD constexpr double stability_limit( int k ) noexcept
{
    switch ( k )
    {
    case 4:
        return 0.30;
    case 5:
        return 0.60;
    case 6:
        return 0.45;
    case 7:
        return 0.32;
    case 8:
        return 0.24;
    case 9:
        return 0.17;
    case 10:
        return 0.12;
    case 11:
        return 0.090;
    case 12:
        return 0.064;
    case 13:
        return 0.045;
    case 14:
        return 0.032;
    default:
        return 0.0;
    }
}

} // namespace stormer_cowell

struct StormerCowellSettings
{
    double step{ 0.0 }; // |h| [s], > 0; rounded to a multiple of 2^-18 s
    int order{ 10 };    // k: Stormer with k back values, Cowell with k + 1 (stormer_cowell::min_order .. max_order)
    Dop853Settings start{ .rtol = 1e-13, .atol = 1e-13 }; // the start and the end piece; h_max at most the step
    std::int64_t max_steps{ 100'000'000 };                // multistep steps
    // The start refuses a step with h sqrt( |a0| / |r0| ) above this fraction of stability_limit( k ): for an orbit,
    // sqrt( |a| / |r| ) is the mean motion of a circular orbit (spec 0013, "The step"). 0: no check.
    double stability_margin{ 0.85 };
    // The run fails when the largest estimate times the steps of the arc exceeds this (state units): it catches a
    // run that diverges, not a step that is slightly too long (spec 0013, "The step"). 0: no check.
    double max_predicted_error{ 1.0 };
};

[[nodiscard]] LUNORBIT_HD constexpr bool is_valid( const StormerCowellSettings& s ) noexcept
{
    return s.step > 0.0 && s.step <= max_step_seconds && s.order >= stormer_cowell::min_order &&
           s.order <= stormer_cowell::max_order && is_valid( s.start ) && s.max_steps > 0 &&
           s.stability_margin >= 0.0 && s.max_predicted_error >= 0.0;
}

// The integrator state at a grid epoch t_n: a plain value (ADR-0028).
template< class T, int N, time_frames::TimeScale S, class Dt = double >
struct StormerCowellState
{
    static constexpr int half = N / 2; // M: the position (and velocity) components
    using History = std::array< Vec< T, half >, stormer_cowell::max_order >;

    time_frames::Epoch< S > t{};                // t_n, exact
    Vec< T, N > x{ Vec< T, N >::Zero() };       // ( r_n, v_n ): the values of the compensated sums
    Vec< T, N > x_carry{ Vec< T, N >::Zero() }; // their compensations
    Vec< T, half > d{ Vec< T, half >::Zero() }; // d_n = r_n - r_{n-1}
    Vec< T, half > d_carry{ Vec< T, half >::Zero() };
    History a{};                   // a_n, a_{n-1}, ..., a_{n-k+1} (newest first); zero beyond k
    Dt delta0{};                   // added to every evaluation's offset, value 0 (spec 0004 (8b))
    time_frames::Duration step;    // Delta (signed)
    double h{ 0.0 };               // Delta in seconds, exact
    int order{ 0 };                // k
    std::int64_t steps{ 0 };       // multistep steps
    std::int64_t evaluations{ 0 }; // all, the start's included
    double estimate{ 0.0 };        // the last step's estimate of eq. (7) (state units)
    double max_estimate{ 0.0 };    // the largest so far
};

// Dense output of one step from t_n to t_{n+1} (eq. (6)).
template< class T, int N, time_frames::TimeScale S >
struct StormerCowellSegment
{
    static constexpr int half = N / 2; // M: the position (and velocity) components

    time_frames::Epoch< S > t{}; // t_n
    time_frames::Duration step;  // Delta: the step ends at t + step exactly
    double h{ 0.0 };
    int order{ 0 };
    Vec< T, N > x0{ Vec< T, N >::Zero() };                           // x_n
    Vec< T, N > x1{ Vec< T, N >::Zero() };                           // x_{n+1}
    std::array< Vec< T, half >, stormer_cowell::max_order + 1 > a{}; // a_{n+1}, a_n, ..., a_{n+1-k}

    [[nodiscard]] LUNORBIT_HD time_frames::Epoch< S > end() const noexcept { return t + step; }
};

namespace detail::stormer_cowell_impl
{

// Kahan's compensated sum: sum + carry holds the exact sum of the terms to about one rounding.
template< class T >
LUNORBIT_HD void compensated_add( T& sum, T& carry, const T& term ) noexcept
{
    const T y = term - carry;
    const T s = sum + y;
    carry = ( s - sum ) - y;
    sum = s;
}

// sum_{q < count} w[q] a[q][c], oldest first.
template< std::size_t W, class T, int M, std::size_t H >
LUNORBIT_HD T
weighted( const std::array< double, W >& w, const std::array< Vec< T, M >, H >& a, int count, Eigen::Index c ) noexcept
{
    T s = w[static_cast< std::size_t >( count - 1 )] * a[static_cast< std::size_t >( count - 1 )][c];
    for ( int q = count - 2; q >= 0; --q )
    {
        s = s + w[static_cast< std::size_t >( q )] * a[static_cast< std::size_t >( q )][c];
    }
    return s;
}

// The corrector sum sum_{q <= k} w[q] a_{n+1-q}[c] with a_{n+1} = an and a_{n+1-q} = history[q - 1], oldest first.
template< std::size_t W, class T, int M, std::size_t H >
LUNORBIT_HD T corrected(
    const std::array< double, W >& w, const T& an, const std::array< Vec< T, M >, H >& history, int k,
    Eigen::Index c ) noexcept
{
    T s = w[static_cast< std::size_t >( k )] * history[static_cast< std::size_t >( k - 1 )][c];
    for ( int q = k - 1; q >= 1; --q )
    {
        s = s + w[static_cast< std::size_t >( q )] * history[static_cast< std::size_t >( q - 1 )][c];
    }
    return s + w[0] * an;
}

// p( theta ) = sum_{j <= degree} coefficients[j] theta^j (Horner).
template< std::size_t W >
[[nodiscard]] LUNORBIT_HD double polynomial(
    const std::array< double, W >& coefficients, int degree, double theta ) noexcept
{
    double p = coefficients[static_cast< std::size_t >( degree )];
    for ( int j = degree - 1; j >= 0; --j )
    {
        p = coefficients[static_cast< std::size_t >( j )] + theta * p;
    }
    return p;
}

template< class E >
LUNORBIT_HD IntegrationError< E > failure( IntegrationStatus s, E dynamics = E{} ) noexcept
{
    return IntegrationError< E >{ .status = s, .dynamics = dynamics };
}

// The DOP853 settings of the start and the end piece: steps at most the multistep step, the first one the step.
[[nodiscard]] LUNORBIT_HD inline Dop853Settings piece_settings( const StormerCowellSettings& s ) noexcept
{
    Dop853Settings d = s.start;
    d.h_max = d.h_max > 0.0 && d.h_max < s.step ? d.h_max : s.step;
    d.h_initial = d.h_initial > 0.0 && d.h_initial < d.h_max ? d.h_initial : d.h_max;
    return d;
}

// h sqrt( |a| / |r| ) on value parts, from x = ( r, v ) and f = ( v, a ); 0 when r or a is zero (no frequency).
template< class T, int N >
[[nodiscard]] LUNORBIT_HD double frequency_step( const Vec< T, N >& x, const Vec< T, N >& f, double h ) noexcept
{
    constexpr int half = N / 2;
    double r2 = 0.0;
    double a2 = 0.0;
    for ( Eigen::Index c = 0; c < half; ++c )
    {
        r2 = r2 + square( primal( x[c] ) );
        a2 = a2 + square( primal( f[half + c] ) );
    }
    if ( r2 <= 0.0 || a2 <= 0.0 )
    {
        return 0.0;
    }
    return abs( h ) * sqrt( sqrt( a2 / r2 ) );
}

// The steps of the arc from the state to t_end: those taken and those to come.
template< class T, int N, time_frames::TimeScale S, class Dt >
[[nodiscard]] LUNORBIT_HD double arc_steps(
    const StormerCowellState< T, N, S, Dt >& state, const time_frames::Epoch< S >& t_end ) noexcept
{
    return static_cast< double >( state.steps ) + std::floor( ( t_end - state.t ).to_seconds() / state.h );
}

// The predicted error of eq. (8) above the limit.
template< class T, int N, time_frames::TimeScale S, class Dt >
[[nodiscard]] LUNORBIT_HD bool too_large(
    const StormerCowellSettings& settings, const StormerCowellState< T, N, S, Dt >& state, double steps ) noexcept
{
    return settings.max_predicted_error > 0.0 && state.max_estimate * steps > settings.max_predicted_error;
}

// t + step is not beyond t_end (in the direction of step).
template< time_frames::TimeScale S >
[[nodiscard]] LUNORBIT_HD bool fits(
    const time_frames::Epoch< S >& t, const time_frames::Duration& step, const time_frames::Epoch< S >& t_end ) noexcept
{
    const time_frames::Epoch< S > next = t + step;
    return step < time_frames::Duration{} ? !( next < t_end ) : !( t_end < next );
}

} // namespace detail::stormer_cowell_impl

// Eq. (6): the dense output at theta in [0, 1] (theta = 0: exactly x_n). The tableau is that of the segment's order.
template< class T, int N, time_frames::TimeScale S >
[[nodiscard]] LUNORBIT_HD Vec< T, N > dense_state(
    const stormer_cowell::Tableau& tableau, const StormerCowellSegment< T, N, S >& seg, double theta ) noexcept
{
    using detail::stormer_cowell_impl::polynomial;
    constexpr int half = N / 2;
    const int k = seg.order;
    const double h = seg.h;
    std::array< double, stormer_cowell::max_order + 1 > wr{}; // D_q( theta )
    std::array< double, stormer_cowell::max_order + 1 > wv{}; // V_q( theta )
    for ( int q = 0; q <= k; ++q )
    {
        const auto i = static_cast< std::size_t >( q );
        wr[i] = polynomial( tableau.position[i], k + 2, theta );
        wv[i] = polynomial( tableau.velocity[i], k + 1, theta );
    }
    Vec< T, N > x;
    for ( Eigen::Index c = 0; c < half; ++c )
    {
        const auto oldest = static_cast< std::size_t >( k );
        T sr = wr[oldest] * seg.a[oldest][c];
        T sv = wv[oldest] * seg.a[oldest][c];
        for ( int q = k - 1; q >= 0; --q )
        {
            const auto i = static_cast< std::size_t >( q );
            sr = sr + wr[i] * seg.a[i][c];
            sv = sv + wv[i] * seg.a[i][c];
        }
        const T dr = seg.x1[c] - seg.x0[c];
        x[c] = seg.x0[c] + ( theta * dr + ( h * h ) * sr );
        x[half + c] = seg.x0[half + c] + h * sv;
    }
    return x;
}

// Dense output at an epoch of the segment.
template< class T, int N, time_frames::TimeScale S >
[[nodiscard]] LUNORBIT_HD Vec< T, N > dense_state(
    const stormer_cowell::Tableau& tableau, const StormerCowellSegment< T, N, S >& seg,
    const time_frames::Epoch< S >& t ) noexcept
{
    return dense_state( tableau, seg, ( t - seg.t ).to_seconds() / seg.h );
}

// The start: DOP853 (settings.start) from t0 over the k - 1 grid steps to t_{k-1}, with steps that end on the grid
// epochs; their FSAL evaluations are the history a_0 .. a_{k-1}. sink( const Dop853Segment& ) receives the DOP853
// steps. The direction is that of t_end - t0, and t_{k-1} must not be beyond t_end. `out` receives the state at
// t_{k-1} (on failure, it is unspecified).
template< class F, class T, int N, time_frames::TimeScale S, class Dt, class Sink >
    requires Dynamics< F, T, Dt, N, S > && ( N % 2 == 0 ) && std::invocable< Sink&, const Dop853Segment< T, N, S >& >
[[nodiscard]] LUNORBIT_HD IntegrationError< typename F::Error > stormer_cowell_start(
    const F& f, const StormerCowellSettings& settings, const time_frames::Epoch< S >& t0, const Vec< T, N >& x0,
    const time_frames::Epoch< S >& t_end, const Dt& delta0, Dop853Workspace< T, N >& ws, Sink sink,
    StormerCowellState< T, N, S, Dt >& out ) noexcept
{
    using E = F::Error;
    using namespace detail::stormer_cowell_impl;
    constexpr int half = N / 2;
    if ( !is_valid( settings ) )
    {
        return failure< E >( IntegrationStatus::InvalidSettings );
    }
    const int k = settings.order;
    const QuantisedStep q = quantised_step( t_end < t0 ? -settings.step : settings.step );
    if ( q.duration == time_frames::Duration{} )
    {
        return failure< E >( IntegrationStatus::StepSizeUnderflow );
    }
    if ( !fits( t0, q.duration * ( k - 1 ), t_end ) )
    {
        return failure< E >( IntegrationStatus::InvalidSettings );
    }
    const Dop853Settings ds = piece_settings( settings );
    auto state = dop853_start( f, ds, t0, x0, t0 + q.duration * ( k - 1 ), delta0 );
    if ( !state )
    {
        return state.error();
    }
    for ( Eigen::Index c = 0; c < half; ++c )
    {
        if ( primal( state->f[c] ) != primal( x0[half + c] ) )
        {
            return failure< E >( IntegrationStatus::NotSecondOrder );
        }
    }
    if ( settings.stability_margin > 0.0 &&
         frequency_step( x0, state->f, q.seconds ) > settings.stability_margin * stormer_cowell::stability_limit( k ) )
    {
        return failure< E >( IntegrationStatus::StepTooLong );
    }

    out.delta0 = delta0;
    out.step = q.duration;
    out.h = q.seconds;
    out.order = k;
    out.x_carry = Vec< T, N >::Zero();
    out.d_carry = Vec< T, half >::Zero();
    out.steps = 0;
    out.estimate = 0.0;
    out.max_estimate = 0.0;
    for ( auto& aq : out.a )
    {
        aq = Vec< T, half >::Zero();
    }
    out.a[static_cast< std::size_t >( k - 1 )] = state->f.template tail< half >();
    for ( int j = 1; j < k; ++j )
    {
        out.d = state->x.template head< half >(); // r_{j-1}
        state = dop853_integrate( f, ds, t0 + q.duration * j, *state, ws, sink );
        if ( !state )
        {
            return state.error();
        }
        out.d = state->x.template head< half >() - out.d; // finally d_{k-1}
        out.a[static_cast< std::size_t >( k - 1 - j )] = state->f.template tail< half >();
    }
    out.t = state->t;
    out.x = state->x;
    out.evaluations = state->evaluations;
    return failure< E >( IntegrationStatus::Ok );
}

// One step from t_n to t_{n+1} = t_n + Delta (eq. (5)), in place; the dense output in *dense if dense != nullptr.
// The tableau must be that of the state's order. On failure the state is unchanged.
template< class F, class T, int N, time_frames::TimeScale S, class Dt >
    requires Dynamics< F, T, Dt, N, S > && ( N % 2 == 0 )
[[nodiscard]] LUNORBIT_HD IntegrationError< typename F::Error > stormer_cowell_step(
    const F& f, const stormer_cowell::Tableau& tableau, StormerCowellState< T, N, S, Dt >& state,
    StormerCowellSegment< T, N, S >* dense = nullptr ) noexcept
{
    using E = F::Error;
    using namespace detail::stormer_cowell_impl;
    constexpr int half = N / 2;
    const int k = state.order;
    if ( tableau.order != k || k < stormer_cowell::min_order || k > stormer_cowell::max_order )
    {
        return failure< E >( IntegrationStatus::InvalidSettings );
    }
    const double h = state.h;
    const double h2 = h * h;

    // Predict.
    Vec< T, N > xp;
    for ( Eigen::Index c = 0; c < half; ++c )
    {
        xp[c] = state.x[c] + ( state.d[c] + h2 * weighted( tableau.stormer, state.a, k, c ) );
        xp[half + c] = state.x[half + c] + h * weighted( tableau.bashforth, state.a, k, c );
    }

    // Evaluate.
    const time_frames::Epoch< S > t_new = state.t + state.step;
    auto fp = f( t_new, state.delta0, xp );
    if ( !fp )
    {
        return failure< E >( IntegrationStatus::DynamicsFailed, fp.error() );
    }
    const Vec< T, half > an = fp->template tail< half >();

    // Correct (the sums use the history before the shift), and the estimate of eq. (7).
    if ( dense != nullptr )
    {
        dense->t = state.t;
        dense->step = state.step;
        dense->h = h;
        dense->order = k;
        dense->x0 = state.x;
        dense->a[0] = an;
        for ( int q = 1; q <= k; ++q )
        {
            dense->a[static_cast< std::size_t >( q )] = state.a[static_cast< std::size_t >( q - 1 )];
        }
    }
    double estimate = 0.0;
    for ( Eigen::Index c = 0; c < half; ++c )
    {
        compensated_add( state.d[c], state.d_carry[c], h2 * corrected( tableau.cowell, an[c], state.a, k, c ) );
        compensated_add( state.x[c], state.x_carry[c], state.d[c] );
        compensated_add(
            state.x[half + c], state.x_carry[half + c], h * corrected( tableau.moulton, an[c], state.a, k, c ) );
        const double e = abs( primal( state.x[c] ) - primal( xp[c] ) );
        estimate = e > estimate ? e : estimate;
    }
    if ( dense != nullptr )
    {
        dense->x1 = state.x;
    }
    for ( int q = k - 1; q >= 1; --q )
    {
        state.a[static_cast< std::size_t >( q )] = state.a[static_cast< std::size_t >( q - 1 )];
    }
    state.a[0] = an;
    state.t = t_new;
    ++state.steps;
    ++state.evaluations;
    state.estimate = estimate;
    state.max_estimate = estimate > state.max_estimate ? estimate : state.max_estimate;
    return failure< E >( IntegrationStatus::Ok );
}

// Steps while t_{n+1} is not beyond t_end, in place: the state ends at the last grid epoch reached (on failure, at
// the start of the failing step). sink( const StormerCowellSegment& ) receives the dense output of every step.
template< class F, class T, int N, time_frames::TimeScale S, class Dt, class Sink >
    requires Dynamics< F, T, Dt, N, S > && ( N % 2 == 0 ) &&
             std::invocable< Sink&, const StormerCowellSegment< T, N, S >& >
[[nodiscard]] LUNORBIT_HD IntegrationError< typename F::Error > stormer_cowell_integrate(
    const F& f, const stormer_cowell::Tableau& tableau, const StormerCowellSettings& settings,
    const time_frames::Epoch< S >& t_end, StormerCowellState< T, N, S, Dt >& state, Sink sink ) noexcept
{
    using E = F::Error;
    using namespace detail::stormer_cowell_impl;
    StormerCowellSegment< T, N, S > segment{};
    const double steps = arc_steps( state, t_end );
    while ( fits( state.t, state.step, t_end ) )
    {
        if ( state.steps >= settings.max_steps )
        {
            return failure< E >( IntegrationStatus::TooManySteps );
        }
        const auto r = stormer_cowell_step( f, tableau, state, &segment );
        if ( r.status != IntegrationStatus::Ok )
        {
            return r;
        }
        if ( too_large( settings, state, steps ) )
        {
            return failure< E >( IntegrationStatus::StepTooLong );
        }
        sink( std::as_const( segment ) );
    }
    return detail::stormer_cowell_impl::failure< E >( IntegrationStatus::Ok );
}

// The same without dense output.
template< class F, class T, int N, time_frames::TimeScale S, class Dt >
    requires Dynamics< F, T, Dt, N, S > && ( N % 2 == 0 )
[[nodiscard]] LUNORBIT_HD IntegrationError< typename F::Error > stormer_cowell_integrate(
    const F& f, const stormer_cowell::Tableau& tableau, const StormerCowellSettings& settings,
    const time_frames::Epoch< S >& t_end, StormerCowellState< T, N, S, Dt >& state ) noexcept
{
    using E = F::Error;
    using namespace detail::stormer_cowell_impl;
    const double steps = arc_steps( state, t_end );
    while ( fits( state.t, state.step, t_end ) )
    {
        if ( state.steps >= settings.max_steps )
        {
            return failure< E >( IntegrationStatus::TooManySteps );
        }
        const auto r = stormer_cowell_step( f, tableau, state );
        if ( r.status != IntegrationStatus::Ok )
        {
            return r;
        }
        if ( too_large( settings, state, steps ) )
        {
            return failure< E >( IntegrationStatus::StepTooLong );
        }
    }
    return detail::stormer_cowell_impl::failure< E >( IntegrationStatus::Ok );
}

// The end piece: DOP853 (settings.start) from the state's grid epoch to t_end (less than one step), starting from
// a fresh evaluation at x_n. The evaluations count on from the state's.
template< class F, class T, int N, time_frames::TimeScale S, class Dt, class Sink >
    requires Dynamics< F, T, Dt, N, S > && ( N % 2 == 0 ) && std::invocable< Sink&, const Dop853Segment< T, N, S >& >
[[nodiscard]] LUNORBIT_HD Expected< Dop853State< T, N, S, Dt >, IntegrationError< typename F::Error > >
stormer_cowell_finish(
    const F& f, const StormerCowellSettings& settings, const StormerCowellState< T, N, S, Dt >& state,
    const time_frames::Epoch< S >& t_end, Dop853Workspace< T, N >& ws, Sink sink ) noexcept
{
    auto first = dop853_start(
        f, detail::stormer_cowell_impl::piece_settings( settings ), state.t, state.x, t_end, state.delta0 );
    if ( !first )
    {
        return Unexpected{ first.error() };
    }
    first->evaluations += state.evaluations;
    return dop853_integrate( f, detail::stormer_cowell_impl::piece_settings( settings ), t_end, *first, ws, sink );
}

} // namespace lunorbit::dynamics
