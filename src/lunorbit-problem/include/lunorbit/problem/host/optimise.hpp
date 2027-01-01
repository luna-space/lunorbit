// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The optimisation of a plan's Δv (spec 0021 revision 6, increment 6), tier H: the strategy `burns` (each burn at its
// place, its direction free or along an axis), and (14) from a plan the solver (11) to (13) has met, the least-norm
// plan as the first guess: each burn's components become its magnitude's two parts s+ and s- along its axis, or,
// with its direction free, s+, s-, u, w about the least-norm plan's direction (15); the objective is
// sum( s+ + s- ), minimised by the SQP (sqp.hpp) with each part within the burn's largest Δv.
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <format>
#include <limits>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include <Eigen/Core>

#include "lunorbit/dynamics/thrust.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/problem/host/dense.hpp"
#include "lunorbit/problem/host/dense_solver.hpp"
#include "lunorbit/problem/host/plan.hpp"
#include "lunorbit/problem/host/sqp.hpp"
#include "lunorbit/problem/host/stereographic.hpp"

namespace lunorbit::problem
{

enum class BurnDirection : std::uint8_t
{
    Free,       // three components: s+, s-, u, w when optimised
    Radial,     // one component along an axis: s+, s- when optimised
    AlongTrack, //
    CrossTrack, //
};

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
// A burn of the strategy `burns`: its place and its direction.
struct BurnSpec
{
    Place place{};
    BurnDirection direction{ BurnDirection::Free };
};

struct OptimiseOptions
{
    double max_delta_v{ std::numeric_limits< double >::infinity() }; // km/s, each part of each burn
    double vanished{ 1e-12 };                                        // km/s: a burn below it has no direction
    // The unknowns' scales (the size of a typical step): measured on test 15 (a), a free latitude of 1e-3 rad took
    // 105 evaluations where 0.1 rad takes 21; a direction's 1 swings the burn by tens of degrees a step and fails.
    double magnitude_scale{ 1e-5 }; // km/s: s+ and s-
    double direction_scale{ 0.1 };  // u and w
    double latitude_scale{ 0.1 };   // rad: a free latitude
    // The targets come from propagations to 1e-13: a scaled stationarity of 1e-5 is at their noise, and leaves
    // sum | dv | within far less of its optimum than a thruster executes.
    // Spec 0027 increment 4: and done where a step would lower the merit by less than 1e-9 of it, below what the
    // propagations resolve (1 nm/s on a plan of 1 m/s).
    SqpOptions sqp{ .optimality = 1e-5, .negligible = 1e-9 };
};

// (14) for a plan: the setup with the optimised burns, the problem (the targets, the unknowns with their bounds), the
// objective's coefficients and the start.
struct OptimisedPlan
{
    PlanSetup setup{};
    DenseProblem problem{};
    Eigen::VectorXd objective{};
    Eigen::VectorXd start{};
    double least_norm{ 0.0 }; // sum | dv | of the least-norm plan, km/s
    double impulsive{ 0.0 };  // spec 0027 increment 4: sum | dv | of the impulsive optimum, the finite plan's guess
};

struct OptimiseResult
{
    SqpResult sqp{};
    PlanSetup setup{}; // with which plan_targets( setup, z, &trace ) gives the burns
    double least_norm{ 0.0 };
    std::string solver{ "sqp" };
    double impulsive{ 0.0 };
};

// Spec 0027 increment 4: the thruster of a plan's finite burns.
struct FiniteThruster
{
    double thrust{ 0.0 };           // kN
    double specific_impulse{ 0.0 }; // s
    double max_duration{ 0.0 };     // s, each burn's at most; 0: by max_delta_v, else a quarter of a revolution
};
// NOLINTEND(readability-redundant-member-init)

// The strategy `burns`: the burns in order, their free components the unknowns in order; a free latitude given in a
// place is renumbered after them. Returns the burns and the number of unknowns.
[[nodiscard]] inline std::pair< std::vector< Burn >, std::size_t > listed_burns( const std::vector< BurnSpec >& specs )
{
    std::vector< Burn > out;
    std::size_t next = 0;
    for ( const BurnSpec& spec : specs )
    {
        Burn b{ .place = spec.place };
        b.place.free_latitude.reset();
        if ( spec.direction == BurnDirection::Free )
        {
            b.free = { next, next + 1, next + 2 };
            next += 3;
        }
        else
        {
            std::size_t axis = 2;
            if ( spec.direction == BurnDirection::Radial )
            {
                axis = 0;
            }
            else if ( spec.direction == BurnDirection::AlongTrack )
            {
                axis = 1;
            }
            b.free[axis] = next++;
        }
        out.push_back( b );
    }
    for ( std::size_t k = 0; k < specs.size(); ++k )
    {
        if ( specs[k].place.free_latitude )
        {
            out[k].place.free_latitude = next++;
        }
    }
    return { std::move( out ), next };
}

namespace detail::optimise_impl
{

[[nodiscard]] inline Error error( std::string message )
{
    return Error{ .component = "problem.optimise", .message = std::move( message ) };
}

// One burn of the least-norm plan as optimised unknowns, appended to `variables` and `start`.
[[nodiscard]] inline std::expected< BurnMagnitude, Error > magnitude_of(
    const Burn& burn, const Eigen::VectorXd& solved, const OptimiseOptions& options, std::size_t k,
    std::vector< Variable >& variables, std::vector< double >& start )
{
    std::size_t count = 0;
    Vec3d dv = Vec3d::Zero();
    std::size_t axis = 0;
    for ( std::size_t c = 0; c < 3; ++c )
    {
        if ( const std::optional< std::size_t >& column = burn.free[c] )
        {
            ++count;
            axis = c;
            dv[static_cast< Eigen::Index >( c )] = solved[static_cast< Eigen::Index >( column.value_or( 0 ) )];
        }
    }
    if ( !burn.fixed.isZero( 0.0 ) || ( count != 1 && count != 3 ) )
    {
        return std::unexpected{ error(
            std::format( "burn {}: an optimised burn has one free component or three, and none fixed", k ) ) };
    }
    BurnMagnitude m{ .plus = variables.size(), .minus = variables.size() + 1 };
    const Variable part{ .name = "dv", .scale = options.magnitude_scale, .lower = 0.0, .upper = options.max_delta_v };
    variables.push_back( part );
    variables.push_back( part );
    const double size = count == 1 ? dv[static_cast< Eigen::Index >( axis )] : dv.norm();
    start.push_back( std::max( size, 0.0 ) );
    start.push_back( std::max( -size, 0.0 ) );
    if ( count == 1 )
    {
        m.axes = axes_about( Vec3d::Unit( static_cast< Eigen::Index >( axis ) ) );
        return m;
    }
    m.axes = axes_about( dv.norm() > options.vanished ? dv : Vec3d::UnitY() );
    m.u = variables.size();
    m.w = variables.size() + 1;
    variables.push_back( Variable{ .name = "direction", .scale = options.direction_scale } );
    variables.push_back( Variable{ .name = "direction", .scale = options.direction_scale } );
    start.push_back( 0.0 );
    start.push_back( 0.0 );
    return m;
}

} // namespace detail::optimise_impl

// The solver's options for (14)'s first guess, the least-norm plan (12) from z0: each unknown weighted by its scale
// (W = 1 / scale^2) and z0 the reference, so that a free latitude stays near the one given (unit weights in raw units
// made a radian of latitude cost as much as a km/s), and stopped once the targets are met and the step left is below
// a hundredth of the scales (the optimiser needs a feasible start, not the least-norm point to 1e-10: that took the
// 30 iterations of the limit and most of a plan's time).
[[nodiscard]] inline SolveOptions start_options( const DenseProblem& p, const Eigen::VectorXd& z0 )
{
    SolveOptions out{ .stationary = 1e-2, .weights = Eigen::VectorXd( z0.size() ), .reference = z0 };
    for ( std::size_t j = 0; j < p.variables.size(); ++j )
    {
        const double scale = p.variables[j].scale;
        out.weights[static_cast< Eigen::Index >( j )] = 1.0 / ( scale * scale );
    }
    return out;
}

// (14) from the plan `s` met at `solved` by (11) to (13); `parameters`: the model's parameters' values for the
// evaluation (none: the nominal ones).
[[nodiscard]] inline std::expected< OptimisedPlan, Error > optimisation_of(
    const PlanSetup& s, const std::vector< TargetValue >& targets, const Eigen::VectorXd& solved,
    const OptimiseOptions& options = {}, const std::vector< double >& parameters = {} )
{
    namespace impl = detail::optimise_impl;
    if ( solved.size() != static_cast< Eigen::Index >( s.unknowns ) )
    {
        return std::unexpected{ impl::error( std::format( "{} values for {} unknowns", solved.size(), s.unknowns ) ) };
    }
    OptimisedPlan out{ .setup = s };
    std::vector< Variable > variables;
    std::vector< double > start;
    for ( std::size_t k = 0; k < s.burns.size(); ++k )
    {
        auto m = impl::magnitude_of( s.burns[k], solved, options, k, variables, start );
        if ( !m )
        {
            return std::unexpected{ m.error() };
        }
        out.least_norm += start[m->plus] + start[m->minus];
        Burn& b = out.setup.burns[k];
        b.free = {};
        b.magnitude = *m;
    }
    for ( std::size_t k = 0; k < s.burns.size(); ++k )
    {
        if ( const auto& latitude = s.burns[k].place.free_latitude )
        {
            out.setup.burns[k].place.free_latitude = variables.size();
            variables.push_back( Variable{ .name = "u", .scale = options.latitude_scale } );
            start.push_back( solved[static_cast< Eigen::Index >( *latitude )] );
        }
    }
    out.setup.unknowns = variables.size();
    out.problem = plan_problem( out.setup, targets );
    out.problem.variables = variables;
    if ( !parameters.empty() )
    {
        out.problem.evaluate =
            by_ad( wrapped( out.setup, targets, PlanSeeds< AdScalar >{ .parameters = parameters } ), targets.size() );
    }
    out.objective = Eigen::VectorXd::Zero( static_cast< Eigen::Index >( variables.size() ) );
    for ( const Burn& b : out.setup.burns )
    {
        const BurnMagnitude m = b.magnitude.value_or( BurnMagnitude{} );
        out.objective[static_cast< Eigen::Index >( m.plus )] = 1.0;
        out.objective[static_cast< Eigen::Index >( m.minus )] = 1.0;
    }
    out.start = Eigen::Map< const Eigen::VectorXd >( start.data(), static_cast< Eigen::Index >( start.size() ) );
    return out;
}

// (14) minimised from the least-norm plan `solved`.
[[nodiscard]] inline std::expected< OptimiseResult, Error > optimise_plan(
    const PlanSetup& s, const std::vector< TargetValue >& targets, const Eigen::VectorXd& solved,
    const OptimiseOptions& options = {}, const std::vector< double >& parameters = {} )
{
    auto plan = optimisation_of( s, targets, solved, options, parameters );
    if ( !plan )
    {
        return std::unexpected{ plan.error() };
    }
    auto sqp = minimise( plan->problem, linear_objective( plan->objective ), plan->start, options.sqp );
    if ( !sqp )
    {
        return std::unexpected{ sqp.error() };
    }
    return OptimiseResult{ .sqp = std::move( *sqp ),
                           .setup = std::move( plan->setup ),
                           .least_norm = plan->least_norm };
}

namespace detail::optimise_impl
{

// Spec 0027 increment 4: a burn's longest duration: the one given, else the rocket equation's for max_delta_v at the
// start's mass, else a quarter of a revolution.
[[nodiscard]] inline double longest_burn(
    const PlanSetup& s, const FiniteThruster& thruster, const OptimiseOptions& options, double c )
{
    if ( thruster.max_duration > 0.0 )
    {
        return thruster.max_duration;
    }
    if ( std::isfinite( options.max_delta_v ) )
    {
        return s.mass * c * ( 1.0 - std::exp( -options.max_delta_v / c ) ) / thruster.thrust;
    }
    return detail::plan_impl::revolution( s.x0, s.mu ) / 4.0;
}

} // namespace detail::optimise_impl

// Spec 0027 increment 4, (14): the finite plan from the impulsive optimum `s` met at `solved` (its burns as
// optimise_plan leaves them): each burn's duration by the rocket equation for its | dv | from the mass before it, its
// direction the impulse's (a free burn's u and w about it; an axis burn along the axis with the impulse's sign); the
// objective sum dt, each duration in [ 0, the longest ].
[[nodiscard]] inline std::expected< OptimisedPlan, Error > finite_optimisation_of(
    const PlanSetup& s, const std::vector< TargetValue >& targets, const Eigen::VectorXd& solved,
    const FiniteThruster& thruster, const OptimiseOptions& options = {}, const std::vector< double >& parameters = {} )
{
    namespace impl = detail::optimise_impl;
    if ( !( s.mass > 0.0 ) || !( thruster.thrust > 0.0 ) || !( thruster.specific_impulse > 0.0 ) )
    {
        return std::unexpected{ impl::error( "finite burns need the mass, a thrust and a specific impulse" ) };
    }
    if ( solved.size() != static_cast< Eigen::Index >( s.unknowns ) )
    {
        return std::unexpected{ impl::error( std::format( "{} values for {} unknowns", solved.size(), s.unknowns ) ) };
    }
    const double c = dynamics::standard_gravity_km_s2 * thruster.specific_impulse;
    const double flow = thruster.thrust / c;
    const double longest = impl::longest_burn( s, thruster, options, c );
    // The time the thruster takes for a magnitude scale (1 cm/s) at the start's mass.
    const double duration_scale = s.mass * options.magnitude_scale / thruster.thrust;
    const std::vector< double > z( solved.data(), solved.data() + solved.size() );
    OptimisedPlan out{ .setup = s };
    std::vector< Variable > variables;
    std::vector< double > start;
    double mass = s.mass;
    for ( std::size_t k = 0; k < s.burns.size(); ++k )
    {
        const Burn& b = s.burns[k];
        if ( !b.magnitude )
        {
            return std::unexpected{ impl::error(
                std::format( "burn {}: finite burns start from the impulsive optimum", k ) ) };
        }
        const BurnMagnitude& m = *b.magnitude;
        const auto dv = detail::plan_impl::burn_components( b, z );
        const Vec3d impulse{ dv[0], dv[1], dv[2] };
        const double size = impulse.norm();
        out.impulsive += size;
        const double length = std::min( mass * c * ( 1.0 - std::exp( -size / c ) ) / thruster.thrust, longest );
        FiniteThrust f{ .duration = variables.size(),
                        .thrust = thruster.thrust,
                        .specific_impulse = thruster.specific_impulse };
        variables.push_back( Variable{ .name = "duration", .scale = duration_scale, .lower = 0.0, .upper = longest } );
        start.push_back( length );
        if ( m.u )
        {
            f.axes = axes_about( size > options.vanished ? impulse : Vec3d{ m.axes.col( 2 ) } );
            f.u = variables.size();
            f.w = variables.size() + 1;
            variables.push_back( Variable{ .name = "direction", .scale = options.direction_scale } );
            variables.push_back( Variable{ .name = "direction", .scale = options.direction_scale } );
            start.push_back( 0.0 );
            start.push_back( 0.0 );
        }
        else
        {
            const double sign = z[m.plus] - z[m.minus] < 0.0 ? -1.0 : 1.0;
            f.axes = axes_about( Vec3d{ sign * m.axes.col( 2 ) } );
        }
        mass -= flow * length;
        Burn& finite = out.setup.burns[k];
        finite.free = {};
        finite.magnitude.reset();
        finite.finite = f;
    }
    for ( std::size_t k = 0; k < s.burns.size(); ++k )
    {
        if ( const auto& latitude = s.burns[k].place.free_latitude )
        {
            out.setup.burns[k].place.free_latitude = variables.size();
            variables.push_back( Variable{ .name = "u", .scale = options.latitude_scale } );
            start.push_back( z[*latitude] );
        }
    }
    out.setup.unknowns = variables.size();
    out.problem = plan_problem( out.setup, targets );
    out.problem.variables = variables;
    if ( !parameters.empty() )
    {
        out.problem.evaluate =
            by_ad( wrapped( out.setup, targets, PlanSeeds< AdScalar >{ .parameters = parameters } ), targets.size() );
    }
    out.objective = Eigen::VectorXd::Zero( static_cast< Eigen::Index >( variables.size() ) );
    for ( const Burn& b : out.setup.burns )
    {
        out.objective[static_cast< Eigen::Index >( b.finite.value_or( FiniteThrust{} ).duration )] = 1.0;
    }
    out.start = Eigen::Map< const Eigen::VectorXd >( start.data(), static_cast< Eigen::Index >( start.size() ) );
    return out;
}

// Spec 0027 increment 4: (14) for finite burns minimised from the impulsive optimum `impulsive` (optimise_plan's).
[[nodiscard]] inline std::expected< OptimiseResult, Error > optimise_finite(
    const OptimiseResult& impulsive, const std::vector< TargetValue >& targets, const FiniteThruster& thruster,
    const OptimiseOptions& options = {}, const std::vector< double >& parameters = {} )
{
    auto plan = finite_optimisation_of( impulsive.setup, targets, impulsive.sqp.z, thruster, options, parameters );
    if ( !plan )
    {
        return std::unexpected{ plan.error() };
    }
    auto sqp = minimise( plan->problem, linear_objective( plan->objective ), plan->start, options.sqp );
    if ( !sqp )
    {
        return std::unexpected{ sqp.error() };
    }
    return OptimiseResult{ .sqp = std::move( *sqp ),
                           .setup = std::move( plan->setup ),
                           .least_norm = impulsive.least_norm,
                           .impulsive = plan->impulsive };
}

} // namespace lunorbit::problem
