// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Definitions shared by the integrators (spec 0003, ADR-0013): the dynamics concept, integration errors and
// the exact step epochs (eqs. (6), (7)). Tier K (ADR-0025).

#include <cmath>
#include <concepts>
#include <cstdint>

#include "lunorbit/config.hpp"
#include "lunorbit/expected.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/epoch.hpp"

namespace lunorbit::dynamics
{

// Right-hand side x' = f( t, x ) with t = t_ref + dt (spec 0003 eq. (8)): t_ref is an exact epoch (the step
// start), dt a small offset of type Dt. Dt is double unless derivatives with respect to the initial epoch are
// propagated (spec 0004 (8b)); then Dt is the state's scalar type T. Keeping Dt = double otherwise lets the
// time-dependent models (ephemerides) run in plain arithmetic while the state carries derivatives. A pure
// function of its arguments and of immutable model data (ADR-0028); failures (e.g. no ephemeris coverage) are
// returned as F::Error.
template< class F, class T, class Dt, int N, time_frames::TimeScale S >
concept Dynamics = requires( const F& f, const time_frames::Epoch< S >& t_ref, const Dt& dt, const Vec< T, N >& x ) {
    typename F::Error;
    { f( t_ref, dt, x ) } -> std::same_as< Expected< Vec< T, N >, typename F::Error > >;
};

enum class [[nodiscard]] IntegrationStatus : std::uint8_t
{
    Ok,
    DynamicsFailed,      // the right-hand side returned an error (IntegrationError::dynamics)
    StepSizeUnderflow,   // the step size fell below the step quantum (eq. (7))
    TooManySteps,        // more than Settings::max_steps steps
    InvalidSettings,     // tolerances or step limits out of range
    EventNotLocated,     // the root search on the dense output did not converge (spec 0003 (9))
    GrazingEvent,        // tangential crossing: event-time derivatives ill-conditioned (spec 0004 (10), (13))
    SingularCollocation, // the Lobatto collocation system of a step is singular (spec 0009 (6))
    NotSecondOrder,      // the first half of f is not the second half of x (Stormer-Cowell, spec 0013)
    StepTooLong,         // the fixed step is too long: unstable or diverging (Stormer-Cowell, spec 0013)
};

LUNORBIT_HD constexpr const char* describe( IntegrationStatus s ) noexcept
{
    switch ( s )
    {
    case IntegrationStatus::Ok:
        return "ok";
    case IntegrationStatus::DynamicsFailed:
        return "the dynamics failed";
    case IntegrationStatus::StepSizeUnderflow:
        return "step size below the step quantum (2^-18 s)";
    case IntegrationStatus::TooManySteps:
        return "maximum number of steps exceeded";
    case IntegrationStatus::InvalidSettings:
        return "invalid integrator settings";
    case IntegrationStatus::EventNotLocated:
        return "event root not located on the dense output";
    case IntegrationStatus::GrazingEvent:
        return "grazing event crossing (event-time derivatives ill-conditioned)";
    case IntegrationStatus::SingularCollocation:
        return "singular collocation system (the step is too long for the variational equations)";
    case IntegrationStatus::NotSecondOrder:
        return "the dynamics are not of second order (the first half of f must equal the second half of x)";
    case IntegrationStatus::StepTooLong:
        return "the step is too long: h sqrt( |a| / |r| ) above the order's stability limit at the start, or the "
               "predicted error (the largest estimate times the steps) above its limit (spec 0013)";
    }
    return "unknown integration status";
}

// Error type for dynamics that cannot fail (`using Error = NoError;`).
enum class NoError : std::uint8_t
{
};

[[nodiscard]] LUNORBIT_HD constexpr const char* describe( NoError /*e*/ ) noexcept
{
    return "no error";
}

// An integration failure; `dynamics` holds the right-hand side's error when status == dynamics_failed.
template< class E >
struct IntegrationError
{
    IntegrationStatus status{ IntegrationStatus::Ok };
    E dynamics{};
};

// ---- exact step epochs (spec 0003 eqs. (6), (7)) -------------------------------------------------------

// q = 2^-18 s: exact in attoseconds (10^18 / 2^18 = 3 814 697 265 625) and in binary.
inline constexpr int step_quantum_bits = 18;
inline constexpr double step_quantum = 1.0 / 262'144.0;
inline constexpr std::int64_t atto_per_step_quantum = 3'814'697'265'625;

// Largest step: multiples of q below 2^35 s convert to double exactly (eq. (7)); 2^30 s is 34 years.
inline constexpr double max_step_seconds = 1'073'741'824.0;

// Eq. (7): the step q round( h / q ) as an exact duration, and the same step in seconds, exact in binary
// (n q with |n| < 2^53). Duration::to_seconds() is only within 2 ulp (spec 0006 eq. (4)), so step sizes are
// taken from here. Precondition: |h| <= max_step_seconds.
struct QuantisedStep
{
    time_frames::Duration duration;
    double seconds{ 0.0 };
};

[[nodiscard]] LUNORBIT_HD inline QuantisedStep quantised_step( double h ) noexcept
{
    const auto n = static_cast< std::int64_t >( std::round( h * 262'144.0 ) );
    constexpr std::int64_t mask = ( std::int64_t{ 1 } << step_quantum_bits ) - 1;
    // n = ( n >> 18 ) 2^18 + ( n & mask ), with an arithmetic shift for negative n.
    return QuantisedStep{ .duration = time_frames::Duration::from_parts(
                              n >> step_quantum_bits, ( n & mask ) * atto_per_step_quantum ),
                          .seconds = static_cast< double >( n ) * step_quantum };
}

} // namespace lunorbit::dynamics
