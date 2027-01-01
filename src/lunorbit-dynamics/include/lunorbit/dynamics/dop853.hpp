// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// DOP853 (spec 0003): explicit Runge-Kutta 8(5,3) with step-size control and a 7th-order dense output.
// Tier K (ADR-0025): no allocation, no exceptions, device-callable; generic over the scalar type T
// (double-based: double, Dual< double, G >, ...).
//
// Functional core (ADR-0028):
//   dop853_start( f, settings, t0, x0, t_end )            -> Dop853State      (f( t0 ), initial step)
//   dop853_step( f, settings, t_end, state, ws, dense )    -> { state', accepted } (one attempt)
//   dop853_integrate( f, settings, t_end, state, ws, sink ) -> final state     (driver loop)
// The result depends only on f, the settings and the state value. The workspace holds the stages (scratch,
// fully written before it is read), so a fresh and a reused workspace give bitwise identical results. The
// state is a plain value: restarting from a copy reproduces the run bitwise (spec 0003 test 7).
//
// Time (spec 0003 eqs. (6)-(8)): step boundaries are exact epochs t_{n+1} = t_n + Delta_n with Delta_n a
// multiple of q = 2^-18 s (except steps clipped to t_end), and stage i is evaluated at f( t_n, c_i h_n +
// delta0, . ) with h_n = to_seconds( Delta_n ) exact.
//
// Rule 1: the error estimate, acceptance and step sizes use value parts only, so derivative parts follow the
// same step sequence and are the exact derivatives of the discrete map (internal numerical differentiation).

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <type_traits>
#include <utility>

#include "lunorbit/config.hpp"
#include "lunorbit/dynamics/dop853_tableau.hpp"
#include "lunorbit/dynamics/integration.hpp"
#include "lunorbit/expected.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/real.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/epoch.hpp"

namespace lunorbit::dynamics
{

struct Dop853Settings
{
    double rtol{ 1e-12 };
    double atol{ 1e-12 };
    double safe{ 0.9 };                  // safety factor of eq. (5)
    double facmin{ 0.333 };              // smallest ratio h_new / h
    double facmax{ 6.0 };                // largest ratio h_new / h
    double beta{ 0.0 };                  // PI stabilisation (Lund); 0 gives the classical controller of eq. (5)
    double h_max{ 0.0 };                 // largest |h| [s]; 0: max_step_seconds
    double h_initial{ 0.0 };             // first |h| [s]; 0: Hairer's estimate (ODE I, II.4)
    std::int64_t max_steps{ 1'000'000 }; // accepted plus rejected attempts
};

[[nodiscard]] LUNORBIT_HD constexpr bool is_valid( const Dop853Settings& s ) noexcept
{
    return s.rtol > 0.0 && s.atol >= 0.0 && s.safe > 0.0 && s.safe < 1.0 && s.facmin > 0.0 && s.facmin <= 1.0 &&
           s.facmax >= 1.0 && s.beta >= 0.0 && s.beta <= 0.2 && s.h_max >= 0.0 && s.h_initial >= 0.0 && s.max_steps > 0;
}

// The integrator state between steps: a plain value (ADR-0028). Dt: type of the stage time offsets
// (integration.hpp, Dynamics).
template< class T, int N, time_frames::TimeScale S, class Dt = double >
struct Dop853State
{
    time_frames::Epoch< S > t{};          // t_n, exact
    Vec< T, N > x{ Vec< T, N >::Zero() }; // x_n
    Vec< T, N > f{ Vec< T, N >::Zero() }; // f( t_n, x_n ): stage 0 of the next step (FSAL)
    Dt delta0{};                          // added to every stage offset, value 0 (spec 0003 (8), spec 0004 (8b))
    double h{ 0.0 };                      // next step to try [s]; its sign is the direction
    double fac_old{ 1e-4 };               // controller memory (PI stabilisation)
    bool last_rejected{ false };
    std::int64_t accepted{ 0 };
    std::int64_t rejected{ 0 };
    std::int64_t evaluations{ 0 }; // right-hand side evaluations
};

// Stage scratch (ADR-0028: workspace, never result-changing).
template< class T, int N >
struct Dop853Workspace
{
    std::array< Vec< T, N >, dop853::stages_extended > k{};
};

// Dense output of one accepted step (spec 0003, "Dense output"):
//   x( t_n + theta h ) = r0 + theta ( r1 + s ( r2 + theta ( r3 + s ( r4 + theta ( r5 + s ( r6 + theta r7 ) ) ) ) ) )
// with s = 1 - theta. Linear in the stages, so derivative parts interpolate with the values.
template< class T, int N, time_frames::TimeScale S >
struct Dop853Segment
{
    time_frames::Epoch< S > t{}; // t_n
    time_frames::Duration step;  // Delta_n: the step ends at t + step exactly
    double h{ 0.0 };             // to_seconds( step )
    std::array< Vec< T, N >, 8 > r{};

    [[nodiscard]] LUNORBIT_HD time_frames::Epoch< S > end() const noexcept { return t + step; }
};

template< class T, int N, time_frames::TimeScale S, class Dt = double >
struct Dop853Step
{
    Dop853State< T, N, S, Dt > state{};
    bool accepted{ false };
};

namespace detail::dop853_impl
{

template< class T, int N >
using Stages = std::array< Vec< T, N >, dop853::stages_extended >;

template< dop853::Weights W, std::size_t Row >
constexpr std::size_t first_weight( std::size_t count ) noexcept
{
    for ( std::size_t j = 0; j < count; ++j )
    {
        if ( dop853::detail::weight_value( W, Row, j ) != 0.0 )
        {
            return j;
        }
    }
    return count;
}

template< dop853::Weights W, std::size_t Row, std::size_t J, class T, class K >
LUNORBIT_HD void accumulate( T& s, const K& k ) noexcept
{
    if constexpr ( dop853::weight< W, Row, J > != 0.0 )
    {
        s = s + dop853::weight< W, Row, J > * k;
    }
}

// sum_j w_j k_j[c] over the nonzero weights, starting at J0, in index order (one order for every T).
template< dop853::Weights W, std::size_t Row, std::size_t J0, class T, int N, std::size_t... J >
LUNORBIT_HD T
weighted_component( const Stages< T, N >& k, Eigen::Index c, std::index_sequence< J... > /*tail*/ ) noexcept
{
    T s = dop853::weight< W, Row, J0 > * k[J0][c];
    ( accumulate< W, Row, J0 + 1 + J >( s, k[J0 + 1 + J][c] ), ... );
    return s;
}

// The same sum over value parts only (rule 1).
template< dop853::Weights W, std::size_t Row, std::size_t J0, class T, int N, std::size_t... J >
LUNORBIT_HD double weighted_primal(
    const Stages< T, N >& k, Eigen::Index c, std::index_sequence< J... > /*tail*/ ) noexcept
{
    double s = dop853::weight< W, Row, J0 > * primal( k[J0][c] );
    ( accumulate< W, Row, J0 + 1 + J >( s, primal( k[J0 + 1 + J][c] ) ), ... );
    return s;
}

template< dop853::Weights W, std::size_t Row, std::size_t Count, class T, int N >
LUNORBIT_HD T weighted_sum( const Stages< T, N >& k, Eigen::Index c ) noexcept
{
    constexpr std::size_t j0 = first_weight< W, Row >( Count );
    static_assert( j0 < Count );
    return weighted_component< W, Row, j0 >( k, c, std::make_index_sequence< Count - j0 - 1 >{} );
}

template< dop853::Weights W, std::size_t Count, class T, int N >
LUNORBIT_HD double weighted_sum_primal( const Stages< T, N >& k, Eigen::Index c ) noexcept
{
    constexpr std::size_t j0 = first_weight< W, 0 >( Count );
    static_assert( j0 < Count );
    return weighted_primal< W, 0, j0 >( k, c, std::make_index_sequence< Count - j0 - 1 >{} );
}

// Stage I: k_I = f( t_n, c_I h + delta0, x_n + h sum_{j<I} a_Ij k_j ) (spec 0003 eq. (8)).
template< std::size_t I, class F, class T, int N, time_frames::TimeScale S, class Dt >
LUNORBIT_HD bool evaluate_stage(
    const F& f, const time_frames::Epoch< S >& t, double h, const Dt& delta0, const Vec< T, N >& x, Stages< T, N >& k,
    typename F::Error& error ) noexcept
{
    Vec< T, N > y;
    for ( Eigen::Index c = 0; c < N; ++c )
    {
        y[c] = x[c] + h * weighted_sum< dop853::Weights::A, I, I >( k, c );
    }
    auto r = f( t, dop853::node< I > * h + delta0, y );
    if ( !r )
    {
        error = r.error();
        return false;
    }
    k[I] = std::move( *r );
    return true;
}

template< std::size_t First, class F, class T, int N, time_frames::TimeScale S, class Dt, std::size_t... I >
LUNORBIT_HD bool evaluate_stages(
    const F& f, const time_frames::Epoch< S >& t, double h, const Dt& delta0, const Vec< T, N >& x, Stages< T, N >& k,
    typename F::Error& error, std::index_sequence< I... > /*stages*/ ) noexcept
{
    return ( evaluate_stage< First + I >( f, t, h, delta0, x, k, error ) && ... );
}

[[nodiscard]] LUNORBIT_HD inline double max_of( double a, double b ) noexcept
{
    return a < b ? b : a;
}

[[nodiscard]] LUNORBIT_HD inline double min_of( double a, double b ) noexcept
{
    return b < a ? b : a;
}

[[nodiscard]] LUNORBIT_HD inline double effective_h_max( const Dop853Settings& s ) noexcept
{
    return s.h_max > 0.0 ? min_of( s.h_max, max_step_seconds ) : max_step_seconds;
}

// Eqs. (3), (4) on value parts.
template< class T, int N >
LUNORBIT_HD double error_norm(
    const Stages< T, N >& k, const Vec< T, N >& x, const Vec< T, N >& x_new, double h,
    const Dop853Settings& s ) noexcept
{
    double e5 = 0.0;
    double e3 = 0.0;
    for ( Eigen::Index c = 0; c < N; ++c )
    {
        const double sk = s.atol + s.rtol * max_of( abs( primal( x[c] ) ), abs( primal( x_new[c] ) ) );
        e5 = e5 + square( weighted_sum_primal< dop853::Weights::E5, dop853::stages >( k, c ) / sk );
        e3 = e3 + square( weighted_sum_primal< dop853::Weights::E3, dop853::stages >( k, c ) / sk );
    }
    double deno = e5 + 0.01 * e3;
    if ( deno <= 0.0 )
    {
        deno = 1.0; // both estimates zero: err = 0
    }
    return abs( h ) * e5 / sqrt( deno * static_cast< double >( N ) );
}

// Root mean square of v / sk over value parts (ODE I, II.4).
template< class T, int N >
LUNORBIT_HD double rms_scaled( const Vec< T, N >& v, const Vec< T, N >& x, const Dop853Settings& s ) noexcept
{
    double sum = 0.0;
    for ( Eigen::Index c = 0; c < N; ++c )
    {
        const double sk = s.atol + s.rtol * abs( primal( x[c] ) );
        sum = sum + square( primal( v[c] ) / sk );
    }
    return sqrt( sum / static_cast< double >( N ) );
}

// Dense output coefficients after an accepted step (stages 0 .. 12 known).
template< class F, class T, int N, time_frames::TimeScale S, class Dt >
LUNORBIT_HD bool dense_output(
    const F& f, const time_frames::Epoch< S >& t, const time_frames::Duration& step, double h, const Dt& delta0,
    const Vec< T, N >& x, const Vec< T, N >& x_new, Stages< T, N >& k, Dop853Segment< T, N, S >& out,
    typename F::Error& error ) noexcept
{
    if ( !evaluate_stages< dop853::fsal_stage + 1 >(
             f, t, h, delta0, x, k, error,
             std::make_index_sequence< dop853::stages_extended - dop853::fsal_stage - 1 >{} ) )
    {
        return false;
    }
    out.t = t;
    out.step = step;
    out.h = h;
    const Vec< T, N > dy = x_new - x;
    out.r[0] = x;
    out.r[1] = dy;
    out.r[2] = h * k[0] - dy;
    out.r[3] = 2.0 * dy - h * ( k[dop853::fsal_stage] + k[0] );
    for ( Eigen::Index c = 0; c < N; ++c )
    {
        out.r[4][c] = h * weighted_sum< dop853::Weights::D, 0, dop853::stages_extended >( k, c );
        out.r[5][c] = h * weighted_sum< dop853::Weights::D, 1, dop853::stages_extended >( k, c );
        out.r[6][c] = h * weighted_sum< dop853::Weights::D, 2, dop853::stages_extended >( k, c );
        out.r[7][c] = h * weighted_sum< dop853::Weights::D, 3, dop853::stages_extended >( k, c );
    }
    return true;
}

template< class E >
LUNORBIT_HD IntegrationError< E > failure( IntegrationStatus s, E dynamics = E{} ) noexcept
{
    return IntegrationError< E >{ .status = s, .dynamics = dynamics };
}

} // namespace detail::dop853_impl

// Dense output at theta in [0, 1] of the segment (theta = 0: exactly r0 = x_n).
template< class T, int N, time_frames::TimeScale S >
[[nodiscard]] LUNORBIT_HD Vec< T, N > dense_state( const Dop853Segment< T, N, S >& seg, double theta ) noexcept
{
    const double s1 = 1.0 - theta;
    Vec< T, N > p = seg.r[7];
    p = seg.r[6] + theta * p;
    p = seg.r[5] + s1 * p;
    p = seg.r[4] + theta * p;
    p = seg.r[3] + s1 * p;
    p = seg.r[2] + theta * p;
    p = seg.r[1] + s1 * p;
    return seg.r[0] + theta * p;
}

// The same polynomial on value parts only: bitwise the value part of dense_state (event location, rule 1).
template< class T, int N, time_frames::TimeScale S >
[[nodiscard]] LUNORBIT_HD Vec< double, N > dense_primal( const Dop853Segment< T, N, S >& seg, double theta ) noexcept
{
    const double s1 = 1.0 - theta;
    Vec< double, N > y;
    for ( Eigen::Index c = 0; c < N; ++c )
    {
        double p = primal( seg.r[7][c] );
        p = primal( seg.r[6][c] ) + theta * p;
        p = primal( seg.r[5][c] ) + s1 * p;
        p = primal( seg.r[4][c] ) + theta * p;
        p = primal( seg.r[3][c] ) + s1 * p;
        p = primal( seg.r[2][c] ) + theta * p;
        p = primal( seg.r[1][c] ) + s1 * p;
        y[c] = primal( seg.r[0][c] ) + theta * p;
    }
    return y;
}

// Dense output at an epoch of the segment; theta from the exact epoch difference (spec 0003).
template< class T, int N, time_frames::TimeScale S >
[[nodiscard]] LUNORBIT_HD Vec< T, N > dense_state(
    const Dop853Segment< T, N, S >& seg, const time_frames::Epoch< S >& t ) noexcept
{
    return dense_state( seg, ( t - seg.t ).to_seconds() / seg.h );
}

// Initial state: f( t0, x0 ) and the first step (Hairer's estimate, ODE I, II.4, on value parts, unless
// settings.h_initial is set). The direction is that of t_end - t0. delta0 (value 0) carries the derivative with
// respect to the initial epoch into every stage time (spec 0004 (8b)).
template< class F, class T, int N, time_frames::TimeScale S, class Dt >
    requires Dynamics< F, T, Dt, N, S > && std::same_as< math::PrimalOf< T >, double >
[[nodiscard]] LUNORBIT_HD Expected< Dop853State< T, N, S, Dt >, IntegrationError< typename F::Error > > dop853_start(
    const F& f, const Dop853Settings& settings, const time_frames::Epoch< S >& t0, const Vec< T, N >& x0,
    const time_frames::Epoch< S >& t_end, const Dt& delta0 ) noexcept
{
    using E = F::Error;
    using namespace detail::dop853_impl;
    if ( !is_valid( settings ) )
    {
        return Unexpected{ failure< E >( IntegrationStatus::InvalidSettings ) };
    }
    Dop853State< T, N, S, Dt > state{};
    state.t = t0;
    state.x = x0;
    state.delta0 = delta0;
    auto f0 = f( t0, delta0, x0 );
    if ( !f0 )
    {
        return Unexpected{ failure< E >( IntegrationStatus::DynamicsFailed, f0.error() ) };
    }
    state.f = std::move( *f0 );
    state.evaluations = 1;

    const double span = abs( ( t_end - t0 ).to_seconds() );
    const double direction = t_end < t0 ? -1.0 : 1.0;
    const double h_max = min_of( effective_h_max( settings ), span );
    if ( settings.h_initial > 0.0 || span == 0.0 )
    {
        state.h = direction * min_of( settings.h_initial, h_max );
        return state;
    }

    const double d0 = rms_scaled( state.x, state.x, settings );
    const double d1 = rms_scaled( state.f, state.x, settings );
    const double h0 = min_of( d0 < 1e-5 || d1 < 1e-5 ? 1e-6 : 0.01 * ( d0 / d1 ), span );
    const Vec< T, N > y1 = x0 + ( direction * h0 ) * state.f;
    auto f1 = f( t0, direction * h0 + delta0, y1 );
    if ( !f1 )
    {
        return Unexpected{ failure< E >( IntegrationStatus::DynamicsFailed, f1.error() ) };
    }
    state.evaluations = 2;
    const Vec< T, N > df = *f1 - state.f;
    const double d2 = rms_scaled( df, state.x, settings ) / h0;
    const double dm = max_of( d1, d2 );
    const double h1 =
        dm <= 1e-15 ? max_of( 1e-6, h0 * 1e-3 ) : pow( 0.01 / dm, 1.0 / static_cast< double >( dop853::order ) );
    state.h = direction * min_of( min_of( 100.0 * h0, h1 ), h_max );
    return state;
}

// Initial state with double stage offsets (no initial-epoch derivatives).
template< class F, class T, int N, time_frames::TimeScale S >
    requires Dynamics< F, T, double, N, S > && std::same_as< math::PrimalOf< T >, double >
[[nodiscard]] LUNORBIT_HD Expected< Dop853State< T, N, S >, IntegrationError< typename F::Error > > dop853_start(
    const F& f, const Dop853Settings& settings, const time_frames::Epoch< S >& t0, const Vec< T, N >& x0,
    const time_frames::Epoch< S >& t_end ) noexcept
{
    return dop853_start( f, settings, t0, x0, t_end, 0.0 );
}

// One step attempt from `state` towards t_end (spec 0003). Accepted: the state at t_{n+1}, and the dense
// output in *dense if dense != nullptr. Rejected: the same epoch with a smaller step. At t_end nothing
// happens (accepted == false, state unchanged).
template< class F, class T, int N, time_frames::TimeScale S, class Dt >
    requires Dynamics< F, T, Dt, N, S > && std::same_as< math::PrimalOf< T >, double >
[[nodiscard]] LUNORBIT_HD Expected< Dop853Step< T, N, S, Dt >, IntegrationError< typename F::Error > > dop853_step(
    const F& f, const Dop853Settings& settings, const time_frames::Epoch< S >& t_end,
    const Dop853State< T, N, S, Dt >& state, Dop853Workspace< T, N >& ws,
    Dop853Segment< T, N, S >* dense = nullptr ) noexcept
{
    using E = F::Error;
    using namespace detail::dop853_impl;

    Dop853Step< T, N, S, Dt > out{ .state = state, .accepted = false };
    const time_frames::Duration remaining = t_end - state.t;
    if ( remaining == time_frames::Duration{} )
    {
        return out;
    }
    const double direction = remaining < time_frames::Duration{} ? -1.0 : 1.0;
    const double remaining_s = abs( remaining.to_seconds() );

    // Eqs. (6), (7): the exact step, clipped to t_end (stretched by up to 1 % to avoid a tiny last step).
    // Quantised steps have an exact h; a clipped step's h is rounded once (Duration::to_seconds, <= 2 ulp).
    const double h_abs = min_of( abs( state.h ), effective_h_max( settings ) );
    const QuantisedStep q = quantised_step( direction * h_abs );
    time_frames::Duration step = q.duration;
    double h = q.seconds;
    if ( 1.01 * h_abs >= remaining_s || abs( h ) >= remaining_s )
    {
        step = remaining;
        h = remaining.to_seconds();
    }
    else if ( step == time_frames::Duration{} )
    {
        return Unexpected{ failure< E >( IntegrationStatus::StepSizeUnderflow ) };
    }

    // Stages 1 .. 11 (stage 0 is the FSAL value of the state).
    auto& k = ws.k;
    k[0] = state.f;
    E error{};
    const bool ok = evaluate_stages< 1 >(
        f, state.t, h, state.delta0, state.x, k, error, std::make_index_sequence< dop853::stages - 1 >{} );
    out.state.evaluations += static_cast< std::int64_t >( dop853::stages - 1 );
    if ( !ok )
    {
        return Unexpected{ failure< E >( IntegrationStatus::DynamicsFailed, error ) };
    }
    Vec< T, N > x_new;
    for ( Eigen::Index c = 0; c < N; ++c )
    {
        x_new[c] = state.x[c] + h * weighted_sum< dop853::Weights::B, 0, dop853::stages >( k, c );
    }

    // Eqs. (3)-(5) on value parts.
    const double err = error_norm( k, state.x, x_new, h, settings );
    const double h_max = effective_h_max( settings );
    if ( !std::isfinite( err ) )
    {
        out.state.h = h * settings.facmin;
        out.state.last_rejected = true;
        ++out.state.rejected;
        return out;
    }
    const double fac11 = pow( err, 0.125 - 0.2 * settings.beta );
    const double fac = max_of(
        1.0 / settings.facmax,
        min_of( 1.0 / settings.facmin, fac11 / pow( state.fac_old, settings.beta ) / settings.safe ) );
    if ( err > 1.0 )
    {
        out.state.h = h / min_of( 1.0 / settings.facmin, fac11 / settings.safe );
        out.state.last_rejected = true;
        ++out.state.rejected;
        return out;
    }

    double h_new = h / fac;
    if ( state.last_rejected )
    {
        h_new = direction * min_of( abs( h_new ), abs( h ) );
    }
    h_new = direction * min_of( abs( h_new ), h_max );

    // Accepted: the FSAL stage at the new epoch, then the dense output.
    const time_frames::Epoch< S > t_new = state.t + step;
    auto f_new = f( t_new, state.delta0, x_new );
    ++out.state.evaluations;
    if ( !f_new )
    {
        return Unexpected{ failure< E >( IntegrationStatus::DynamicsFailed, f_new.error() ) };
    }
    k[dop853::fsal_stage] = std::move( *f_new );
    if ( dense != nullptr )
    {
        if ( !dense_output( f, state.t, step, h, state.delta0, state.x, x_new, k, *dense, error ) )
        {
            return Unexpected{ failure< E >( IntegrationStatus::DynamicsFailed, error ) };
        }
        out.state.evaluations += static_cast< std::int64_t >( dop853::stages_extended - dop853::fsal_stage - 1 );
    }

    out.state.t = t_new;
    out.state.x = x_new;
    out.state.f = k[dop853::fsal_stage];
    out.state.h = h_new;
    out.state.fac_old = max_of( err, 1e-4 );
    out.state.last_rejected = false;
    ++out.state.accepted;
    out.accepted = true;
    return out;
}

// Integrates to t_end. sink( const Dop853Segment& ) receives the dense output of every accepted step.
// The sink is taken by value (typically a lambda capturing the caller's buffer by reference).
template< class F, class T, int N, time_frames::TimeScale S, class Dt, class Sink >
    requires Dynamics< F, T, Dt, N, S > && std::invocable< Sink&, const Dop853Segment< T, N, S >& >
[[nodiscard]] LUNORBIT_HD Expected< Dop853State< T, N, S, Dt >, IntegrationError< typename F::Error > >
dop853_integrate(
    const F& f, const Dop853Settings& settings, const time_frames::Epoch< S >& t_end, Dop853State< T, N, S, Dt > state,
    Dop853Workspace< T, N >& ws, Sink sink ) noexcept
{
    using E = F::Error;
    Dop853Segment< T, N, S > segment{};
    while ( state.t != t_end )
    {
        if ( state.accepted + state.rejected >= settings.max_steps )
        {
            return Unexpected{ detail::dop853_impl::failure< E >( IntegrationStatus::TooManySteps ) };
        }
        auto r = dop853_step( f, settings, t_end, state, ws, &segment );
        if ( !r )
        {
            return Unexpected{ r.error() };
        }
        if ( r->accepted )
        {
            sink( std::as_const( segment ) );
        }
        state = r->state;
    }
    return state;
}

// Integrates to t_end without dense output.
template< class F, class T, int N, time_frames::TimeScale S, class Dt >
    requires Dynamics< F, T, Dt, N, S >
[[nodiscard]] LUNORBIT_HD Expected< Dop853State< T, N, S, Dt >, IntegrationError< typename F::Error > >
dop853_integrate(
    const F& f, const Dop853Settings& settings, const time_frames::Epoch< S >& t_end, Dop853State< T, N, S, Dt > state,
    Dop853Workspace< T, N >& ws ) noexcept
{
    using E = F::Error;
    while ( state.t != t_end )
    {
        if ( state.accepted + state.rejected >= settings.max_steps )
        {
            return Unexpected{ detail::dop853_impl::failure< E >( IntegrationStatus::TooManySteps ) };
        }
        auto r = dop853_step( f, settings, t_end, state, ws );
        if ( !r )
        {
            return Unexpected{ r.error() };
        }
        state = r->state;
    }
    return state;
}

} // namespace lunorbit::dynamics
