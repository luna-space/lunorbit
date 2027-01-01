// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The optional IPOPT adapter (spec 0021 revision 6, increment 6; ADR-0020: IPOPT is EPL-2.0, so the adapter is never
// on by default and the library is supplied by whoever builds with it), tier H: the problem (14) handed to IPOPT's C
// interface (IpStdCInterface.h) in the scaling the SQP uses (unknowns over their scales, the targets as equalities
// over their tolerances, the objective over its value at the start), the dense Jacobian by the problem's own
// evaluation, the Hessian by IPOPT's limited-memory quasi-Newton. Without LUNORBIT_WITH_IPOPT (CMake option of the same
// name, found by pkg-config) this header is empty.
#ifdef LUNORBIT_WITH_IPOPT

#include <cmath>
#include <cstddef>
#include <expected>
#include <format>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include <Eigen/Core>
#include <IpStdCInterface.h>

#include "lunorbit/host/error.hpp"
#include "lunorbit/problem/host/dense.hpp"
#include "lunorbit/problem/host/optimise.hpp"
#include "lunorbit/problem/host/sqp.hpp"

namespace lunorbit::problem
{

namespace detail::ipopt_impl
{

// The dense SQP's scaling and points, LUNOPT's (ADR-0030).
namespace sqp_impl = lunopt::detail::sqp_impl;

// The C interface's types: 3.14 named them ipnumber, ipindex and bool; 3.13 Number, Index and Bool (an int).
#if IPOPT_VERSION_MAJOR == 3 && IPOPT_VERSION_MINOR < 14
using IpNumber = ::Number;
using IpIndex = ::Index;
using IpBool = ::Bool;
#else
using IpNumber = ::ipnumber;
using IpIndex = ::ipindex;
using IpBool = bool;
#endif

[[nodiscard]] inline IpBool as_ip( bool b )
{
    return static_cast< IpBool >( b );
}

[[nodiscard]] inline Error error( std::string message )
{
    return Error{ .component = "problem.ipopt", .message = std::move( message ) };
}

// What the callbacks share: the problem, its scales, and the last point evaluated (IPOPT asks for f, g and their
// derivatives one by one at the same point; the problem gives them together).
struct Context
{
    const DenseProblem* problem{ nullptr };
    const Objective* objective{ nullptr };
    sqp_impl::Scales scales{};
    std::optional< sqp_impl::Point > last{};
    int evaluations{ 0 };
    int iterations{ 0 };
    double dual_infeasibility{ 0.0 };
    std::optional< Error > failure{};
};

[[nodiscard]] inline const sqp_impl::Point* at( Context& c, IpIndex n, const IpNumber* x )
{
    const Eigen::Map< const Eigen::VectorXd > z( x, n );
    if ( c.last && c.last->z == z )
    {
        return &*c.last;
    }
    auto point = sqp_impl::evaluate( *c.problem, *c.objective, c.scales, Eigen::VectorXd{ z }, c.evaluations );
    if ( !point )
    {
        c.failure = point.error();
        return nullptr;
    }
    c.last = std::move( *point );
    return &*c.last;
}

inline IpBool eval_f( IpIndex n, IpNumber* x, IpBool /*new_x*/, IpNumber* f, UserDataPtr data )
{
    const auto* p = at( *static_cast< Context* >( data ), n, x );
    if ( p != nullptr )
    {
        *f = p->f;
    }
    return as_ip( p != nullptr );
}

inline IpBool eval_grad_f( IpIndex n, IpNumber* x, IpBool /*new_x*/, IpNumber* grad, UserDataPtr data )
{
    const auto* p = at( *static_cast< Context* >( data ), n, x );
    if ( p != nullptr )
    {
        Eigen::Map< Eigen::VectorXd >( grad, n ) = p->grad;
    }
    return as_ip( p != nullptr );
}

inline IpBool eval_g( IpIndex n, IpNumber* x, IpBool /*new_x*/, IpIndex m, IpNumber* g, UserDataPtr data )
{
    const auto* p = at( *static_cast< Context* >( data ), n, x );
    if ( p != nullptr )
    {
        Eigen::Map< Eigen::VectorXd >( g, m ) = p->c;
    }
    return as_ip( p != nullptr );
}

// The dense Jacobian, row by row.
inline IpBool eval_jac_g(
    IpIndex n, IpNumber* x, IpBool /*new_x*/, IpIndex m, IpIndex /*nele_jac*/, IpIndex* rows, IpIndex* columns,
    IpNumber* values, UserDataPtr data )
{
    if ( values == nullptr )
    {
        for ( IpIndex i = 0; i < m; ++i )
        {
            for ( IpIndex j = 0; j < n; ++j )
            {
                rows[i * n + j] = i;
                columns[i * n + j] = j;
            }
        }
        return as_ip( true );
    }
    const auto* p = at( *static_cast< Context* >( data ), n, x );
    if ( p == nullptr )
    {
        return as_ip( false );
    }
    for ( IpIndex i = 0; i < m; ++i )
    {
        for ( IpIndex j = 0; j < n; ++j )
        {
            values[i * n + j] = p->j( i, j );
        }
    }
    return as_ip( true );
}

// Not called: the Hessian is IPOPT's limited-memory approximation.
inline IpBool eval_h(
    IpIndex /*n*/, IpNumber* /*x*/, IpBool /*new_x*/, IpNumber /*obj_factor*/, IpIndex /*m*/, IpNumber* /*lambda*/,
    IpBool /*new_lambda*/, IpIndex /*nele_hess*/, IpIndex* /*rows*/, IpIndex* /*columns*/, IpNumber* /*values*/,
    UserDataPtr /*data*/ )
{
    return as_ip( false );
}

inline IpBool intermediate(
    IpIndex /*alg_mod*/, IpIndex iteration, IpNumber /*f*/, IpNumber /*inf_pr*/, IpNumber inf_du, IpNumber /*mu*/,
    IpNumber /*d_norm*/, IpNumber /*regularization*/, IpNumber /*alpha_du*/, IpNumber /*alpha_pr*/,
    IpIndex /*ls_trials*/, UserDataPtr data )
{
    auto& c = *static_cast< Context* >( data );
    c.iterations = iteration;
    c.dual_infeasibility = inf_du;
    return as_ip( true );
}

} // namespace detail::ipopt_impl

// (14) by IPOPT from z, with the SQP's options where they apply: the iterations' limit, the optimality as IPOPT's
// tolerance, the objective's scale; the result in the SQP's form (stationarity: IPOPT's last dual infeasibility).
[[nodiscard]] inline std::expected< SqpResult, Error > minimise_ipopt(
    const DenseProblem& p, const Objective& objective, const Eigen::VectorXd& z, const SqpOptions& options = {} )
{
    namespace impl = detail::ipopt_impl;
    namespace sqp = lunopt::detail::sqp_impl;
    using impl::IpIndex;
    using impl::IpNumber;
    const auto n = static_cast< IpIndex >( p.unknowns() );
    const auto m = static_cast< IpIndex >( p.equations() );
    if ( n == 0 || z.size() != n || !objective || !p.evaluate )
    {
        return std::unexpected{ impl::error( std::format( "{} unknowns and a start of {} values", n, z.size() ) ) };
    }
    auto scales = sqp::scales_of( p );
    if ( !scales )
    {
        return std::unexpected{ scales.error() };
    }
    impl::Context c{ .problem = &p, .objective = &objective, .scales = std::move( *scales ) };
    const Eigen::VectorXd zs =
        z.cwiseQuotient( c.scales.variable ).cwiseMax( c.scales.lower ).cwiseMin( c.scales.upper );
    const auto scale = sqp::objective_scale( objective, zs.cwiseProduct( c.scales.variable ), options );
    if ( !scale )
    {
        return std::unexpected{ scale.error() };
    }
    c.scales.objective = *scale;
    std::vector< IpNumber > lower( c.scales.lower.data(), c.scales.lower.data() + n );
    std::vector< IpNumber > upper( c.scales.upper.data(), c.scales.upper.data() + n );
    for ( IpIndex j = 0; j < n; ++j )
    {
        lower[static_cast< std::size_t >( j )] = std::max( lower[static_cast< std::size_t >( j )], -2e19 );
        upper[static_cast< std::size_t >( j )] = std::min( upper[static_cast< std::size_t >( j )], 2e19 );
    }
    std::vector< IpNumber > zero( static_cast< std::size_t >( m ), 0.0 );
    IpoptProblem problem = CreateIpoptProblem(
        n, lower.data(), upper.data(), m, zero.data(), zero.data(), n * m, 0, 0, &impl::eval_f, &impl::eval_g,
        &impl::eval_grad_f, &impl::eval_jac_g, &impl::eval_h );
    if ( problem == nullptr )
    {
        return std::unexpected{ impl::error( "IPOPT refused the problem" ) };
    }
    std::string key;
    std::string value;
    const auto text = [&]( const char* k, const char* v )
    {
        key = k;
        value = v;
        AddIpoptStrOption( problem, key.data(), value.data() );
    };
    text( "hessian_approximation", "limited-memory" );
    text( "sb", "yes" );
    key = "print_level";
    AddIpoptIntOption( problem, key.data(), 0 );
    key = "max_iter";
    AddIpoptIntOption( problem, key.data(), options.max_iterations );
    key = "tol";
    AddIpoptNumOption( problem, key.data(), options.optimality );
    key = "constr_viol_tol";
    AddIpoptNumOption( problem, key.data(), 0.5 ); // half a target's tolerance
    // IPOPT relaxes the bounds by 1e-8 and puts its answer back on them, which moves a target by as much (2e-8 on
    // HS 41, against a tolerance of 1e-10): the bounds as given.
    key = "bound_relax_factor";
    AddIpoptNumOption( problem, key.data(), 0.0 );
    SetIntermediateCallback( problem, &impl::intermediate );
    std::vector< IpNumber > x( zs.data(), zs.data() + n );
    std::vector< IpNumber > g( static_cast< std::size_t >( m ) );
    std::vector< IpNumber > lambda( static_cast< std::size_t >( m ) );
    IpNumber f = 0.0;
    const ApplicationReturnStatus status =
        IpoptSolve( problem, x.data(), g.data(), &f, lambda.data(), nullptr, nullptr, &c );
    FreeIpoptProblem( problem );
    if ( c.failure )
    {
        return std::unexpected{ *c.failure };
    }
    const auto* final = impl::at( c, n, x.data() );
    if ( final == nullptr )
    {
        return std::unexpected{ c.failure.value_or( impl::error( "the last point could not be evaluated" ) ) };
    }
    SqpResult out;
    out.z = final->z.cwiseProduct( c.scales.variable );
    out.f = final->f * c.scales.objective;
    out.g = final->g;
    out.residual = final->g - c.scales.target;
    // IPOPT's multipliers enter its Lagrangian as + lambda^T c, as the SQP's do.
    out.multipliers = c.scales.objective *
                      Eigen::Map< const Eigen::VectorXd >( lambda.data(), m ).cwiseQuotient( c.scales.tolerance );
    out.stationarity = c.dual_infeasibility;
    out.iterations = c.iterations;
    out.evaluations = c.evaluations;
    out.met = ( out.residual.cwiseAbs().array() <= c.scales.tolerance.array() ).all();
    out.converged = status == Solve_Succeeded || status == Solved_To_Acceptable_Level;
    out.within_bounds =
        ( final->z.array() >= c.scales.lower.array() ).all() && ( final->z.array() <= c.scales.upper.array() ).all();
    return out;
}

// (14) for a plan by IPOPT, as optimise_plan by the SQP.
[[nodiscard]] inline std::expected< OptimiseResult, Error > optimise_plan_ipopt(
    const PlanSetup& s, const std::vector< TargetValue >& targets, const Eigen::VectorXd& solved,
    const OptimiseOptions& options = {}, const std::vector< double >& parameters = {} )
{
    auto plan = optimisation_of( s, targets, solved, options, parameters );
    if ( !plan )
    {
        return std::unexpected{ plan.error() };
    }
    auto r = minimise_ipopt( plan->problem, linear_objective( plan->objective ), plan->start, options.sqp );
    if ( !r )
    {
        return std::unexpected{ r.error() };
    }
    return OptimiseResult{
        .sqp = std::move( *r ), .setup = std::move( plan->setup ), .least_norm = plan->least_norm, .solver = "ipopt"
    };
}

// Spec 0027 increment 4: finite burns by IPOPT, as optimise_finite by the SQP.
[[nodiscard]] inline std::expected< OptimiseResult, Error > optimise_finite_ipopt(
    const OptimiseResult& impulsive, const std::vector< TargetValue >& targets, const FiniteThruster& thruster,
    const OptimiseOptions& options = {}, const std::vector< double >& parameters = {} )
{
    auto plan = finite_optimisation_of( impulsive.setup, targets, impulsive.sqp.z, thruster, options, parameters );
    if ( !plan )
    {
        return std::unexpected{ plan.error() };
    }
    auto r = minimise_ipopt( plan->problem, linear_objective( plan->objective ), plan->start, options.sqp );
    if ( !r )
    {
        return std::unexpected{ r.error() };
    }
    return OptimiseResult{ .sqp = std::move( *r ),
                           .setup = std::move( plan->setup ),
                           .least_norm = impulsive.least_norm,
                           .solver = "ipopt",
                           .impulsive = plan->impulsive };
}

} // namespace lunorbit::problem

#endif // LUNORBIT_WITH_IPOPT
