// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// A problem solved on its trajectory and universe (spec 0032 section 7.7, increment 4.6 part (a)), tier H: the
// trajectory's free values the unknowns (dynamics::with_values), a slack for each ranged row, the rows and the
// objective from flights of the trajectory (problem_rows; with their partials for the Jacobian), the Hessian by
// LUNOPT's quasi-Newton updates, LUNOPT's sparse SQP; then rounds of places where a constraint over an arc leaves its
// range between them (section 7.6). What Python's drivers need (section 11.5, increment 6.17): the rows' Jacobian at
// the answer, and linear rows on the unknowns given in code.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <expected>
#include <format>
#include <functional>
#include <limits>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include <Eigen/Core>
#include <Eigen/SparseCore>

#include "lunorbit/dynamics/host/trajectory_description.hpp"
#include "lunorbit/dynamics/host/trajectory_flight.hpp"
#include "lunorbit/dynamics/host/trajectory_variables.hpp"
#include "lunorbit/dynamics/host/universe.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/problem/host/problem_rows.hpp"
#include "lunorbit/problem/host/scenario_problem.hpp"
#include "lunorbit/problem/host/sparse.hpp"
#include "lunorbit/problem/host/sparse_sqp.hpp"
#include "lunorbit/problem/host/sqp.hpp"

#include "lunopt/quasi_newton.hpp"

namespace lunorbit::problem
{

// NOLINTBEGIN(readability-redundant-member-init)

// A term of a linear row: an unknown by its path (`variables`), its coefficient and its reference value, the value in
// the unknown's internal unit.
struct LinearTerm
{
    std::string path{};
    double coefficient{ 0.0 };
    double reference{ 0.0 };
};

// A linear row on the unknowns given in code (section 11.5 (2)): sum_k c_k ( u_k - u0_k ) = value within its
// tolerance, in the row's own unit. A driver's row, not a mission's: pseudo-arclength continuation's step along a
// family's tangent. After the problem's rows, in the solution's rows and Jacobian too.
struct LinearRow
{
    std::string name{};
    std::vector< LinearTerm > terms{};
    double value{ 0.0 };
    double tolerance{ 1e-9 };
};

// A row at the answer: its value, bounds and tolerance, and how far it is beyond its bounds, in tolerances (0 within).
struct SolvedRow
{
    std::string name{};
    double value{ 0.0 };
    double lower{ -std::numeric_limits< double >::infinity() };
    double upper{ std::numeric_limits< double >::infinity() };
    double tolerance{ 1.0 };
    double violation{ 0.0 };
};

// How a solve flies (the integrator's settings, the threads, pass 2's batch; the solve sets the partials, the places
// and the stored steps) and hears the solver's iterations as they end.
struct SolveSettings
{
    dynamics::FlightSettings flight{};
    std::function< void( const SqpIteration& ) > progress{};
    std::vector< LinearRow > linear{};
};

// The solved scenario (section 7.7): the descriptions at the answer, its variables there, why the solver stopped, the
// iterations and the history over the rounds (after those of `feasible_first`'s solve, which has no objective), the
// objective's function at its point, each row by name (the linear rows last), the rows' partials by the variables there
// (section 11.5 (1): a row each of `rows`, a column each of `variables`, in their internal units, dense), the rounds
// that added places and the largest excursion left between the places.
struct ScenarioSolution
{
    dynamics::UniverseDescription universe{};
    dynamics::TrajectoryDescription trajectory{};
    std::vector< dynamics::TrajectoryVariable > variables{};
    SqpStop stop{ SqpStop::Iterations };
    bool converged{ false };
    bool met{ false }; // every row within its tolerance
    int iterations{ 0 };
    int evaluations{ 0 };
    std::vector< SqpIteration > history{};
    std::optional< double > objective{}; // in its function's unit
    std::vector< SolvedRow > rows{};
    Eigen::MatrixXd jacobian{};
    int place_rounds{ 0 };
    std::optional< PlaceExcursion > excursion{};
};

// NOLINTEND(readability-redundant-member-init)

namespace detail::solve_impl
{

// One problem's flights: the last point's rows without and with partials, each point flown once each way.
class Flights
{
public:
    Flights(
        const dynamics::UniverseDescription& universe, const dynamics::TrajectoryDescription& t, RowsSetup setup,
        dynamics::FlightSettings settings, std::size_t n )
        : universe_( &universe )
        , trajectory_( &t )
        , setup_( std::move( setup ) )
        , settings_( std::move( settings ) )
        , n_( n )
    {
        settings_.places = flight_places( setup_ );
        settings_.keep_solutions = false;
        if ( !settings_.models )
        {
            settings_.models = std::make_shared< dynamics::FlightModels >(); // the files read once a solve
        }
    }

    [[nodiscard]] const RowsSetup& setup() const noexcept { return setup_; }
    [[nodiscard]] std::size_t variables() const noexcept { return n_; }

    // The rows at the unknowns z (the variables first), with or without their partials.
    [[nodiscard]] std::expected< const ProblemRows*, Error > rows( const Eigen::VectorXd& z, bool partials )
    {
        Memo& m = partials ? with_ : without_;
        const Eigen::VectorXd x = z.head( static_cast< Eigen::Index >( n_ ) );
        if ( m.rows && m.at.size() == x.size() && m.at == x )
        {
            return &*m.rows;
        }
        auto r = flown( x, partials );
        if ( !r )
        {
            return std::unexpected{ r.error() };
        }
        m.at = x;
        m.rows = std::move( *r );
        return &*m.rows;
    }

    // A flight at the variables x with the setup's places and the stored steps (place_excursions).
    [[nodiscard]] std::expected< dynamics::TrajectoryFlight, Error > kept( const Eigen::VectorXd& x ) const
    {
        dynamics::FlightSettings s = settings_;
        s.keep_solutions = true;
        return fly( x, s );
    }

private:
    struct Memo
    {
        Eigen::VectorXd at;
        std::optional< ProblemRows > rows;
    };

    [[nodiscard]] std::expected< dynamics::TrajectoryFlight, Error > fly(
        const Eigen::VectorXd& x, const dynamics::FlightSettings& s ) const
    {
        const auto moved =
            dynamics::with_values( *universe_, *trajectory_, { x.data(), static_cast< std::size_t >( x.size() ) } );
        if ( !moved )
        {
            return std::unexpected{ moved.error() };
        }
        auto f = dynamics::fly_trajectory( moved->universe, moved->trajectory, s );
        if ( !f )
        {
            const Error& e = f.error().front();
            return std::unexpected{ Error{
                .component = e.component, .message = std::format( "{}: {}", e.path, e.message ), .path = e.path } };
        }
        return std::move( *f );
    }

    [[nodiscard]] std::expected< ProblemRows, Error > flown( const Eigen::VectorXd& x, bool partials ) const
    {
        dynamics::FlightSettings s = settings_;
        s.partials = partials;
        const auto f = fly( x, s );
        if ( !f )
        {
            return std::unexpected{ f.error() };
        }
        return problem_rows( setup_, *f );
    }

    const dynamics::UniverseDescription* universe_;
    const dynamics::TrajectoryDescription* trajectory_;
    RowsSetup setup_;
    dynamics::FlightSettings settings_;
    std::size_t n_;
    Memo without_{};
    Memo with_{};
};

[[nodiscard]] inline lunopt::QuasiNewtonUpdate update_of( QuasiNewton q ) noexcept
{
    switch ( q )
    {
    case QuasiNewton::DampedBfgs:
        return lunopt::QuasiNewtonUpdate::DampedBfgs;
    case QuasiNewton::SymmetricRankOne:
        return lunopt::QuasiNewtonUpdate::SymmetricRankOne;
    case QuasiNewton::LimitedBfgs:
        break;
    }
    return lunopt::QuasiNewtonUpdate::LimitedBfgs;
}

// A linear row on the unknowns' columns (section 11.5 (2)).
struct Linear
{
    std::string name;
    std::vector< Eigen::Index > columns;
    std::vector< double > coefficients;
    std::vector< double > references;
    double value{ 0.0 };
    double tolerance{ 1.0 };

    [[nodiscard]] double at( const Eigen::VectorXd& z ) const
    {
        double out = 0.0;
        for ( std::size_t k = 0; k < columns.size(); ++k )
        {
            out += coefficients[k] * ( z[columns[k]] - references[k] );
        }
        return out;
    }
};

using Linears = std::shared_ptr< const std::vector< Linear > >;

// The settings' linear rows on the variables' columns; every error, at `linear[i]`.
[[nodiscard]] inline std::expected< std::vector< Linear >, std::vector< Error > > linear_rows(
    const std::vector< LinearRow >& rows, const std::vector< dynamics::TrajectoryVariable >& variables )
{
    using detail::rows_impl::error;
    std::vector< Linear > out;
    std::vector< Error > errors;
    for ( std::size_t i = 0; i < rows.size(); ++i )
    {
        const LinearRow& r = rows[i];
        const std::string at = std::format( "linear[{}]", i );
        if ( r.name.empty() )
        {
            errors.push_back( error( at + ".name", "a linear row has a name" ) );
        }
        else if (
            std::ranges::any_of(
                rows.begin(), rows.begin() + static_cast< std::ptrdiff_t >( i ),
                [&]( const LinearRow& o ) { return o.name == r.name; } ) )
        {
            errors.push_back( error( at + ".name", std::format( "{}: another linear row has that name", r.name ) ) );
        }
        if ( !( r.tolerance > 0.0 ) )
        {
            errors.push_back( error( at + ".tolerance", "a tolerance is above 0" ) );
        }
        Linear l{ .name = r.name,
                  .columns = {},
                  .coefficients = {},
                  .references = {},
                  .value = r.value,
                  .tolerance = r.tolerance };
        for ( std::size_t k = 0; k < r.terms.size(); ++k )
        {
            const LinearTerm& term = r.terms[k];
            const auto v = std::ranges::find( variables, term.path, &dynamics::TrajectoryVariable::path );
            if ( v == variables.end() )
            {
                errors.push_back( error(
                    std::format( "{}.terms[{}].path", at, k ),
                    std::format( "{}: not one of the trajectory's free values (variables)", term.path ) ) );
                continue;
            }
            l.columns.push_back( static_cast< Eigen::Index >( v - variables.begin() ) );
            l.coefficients.push_back( term.coefficient );
            l.references.push_back( term.reference );
        }
        out.push_back( std::move( l ) );
    }
    if ( !errors.empty() )
    {
        return std::unexpected{ std::move( errors ) };
    }
    return out;
}

// A linear row's name taken by a row of the problem.
[[nodiscard]] inline std::vector< Error > taken_names( const std::vector< Linear >& linears, const ProblemRows& r )
{
    std::vector< Error > out;
    for ( std::size_t i = 0; i < linears.size(); ++i )
    {
        if ( std::ranges::contains( r.rows, linears[i].name, &ProblemRow::name ) )
        {
            out.push_back(
                detail::rows_impl::error(
                    std::format( "linear[{}].name", i ),
                    std::format( "{}: a row of the problem has that name", linears[i].name ) ) );
        }
    }
    return out;
}

// A round's problem: the unknowns (the variables, then a slack for each ranged row), the rows (the linear rows last),
// the objective, the start.
struct Round
{
    SparseProblem problem;
    Eigen::VectorXd start;
    double objective_scale{ 0.0 }; // LUNOPT's: the objective's own scale applied, 1; else the solver's
};

// Each row's slack among the unknowns (none: a row with `equal`, or a meeting's).
[[nodiscard]] inline std::vector< std::optional< Eigen::Index > > slacks_of( const ProblemRows& r, std::size_t n )
{
    std::vector< std::optional< Eigen::Index > > out;
    out.reserve( r.rows.size() );
    auto next = static_cast< Eigen::Index >( n );
    for ( const ProblemRow& row : r.rows )
    {
        out.push_back( row.lower == row.upper ? std::nullopt : std::optional{ next++ } );
    }
    return out;
}

// A ranged row's slack's scale (spec 0028 (58)'s rule): its column like the row's others, the row's largest partial
// times its unknown's scale at the start; the tolerance where the row has none. At the row's tolerance a floor's slack
// moved thousands of scales for each scale of the unknowns, every step was the slack's, and the solve crawled.
[[nodiscard]] inline double slack_scale( const ProblemRow& row, const std::vector< lunopt::Variable >& unknowns )
{
    double out = 0.0;
    for ( std::size_t k = 0; k < row.columns.size(); ++k )
    {
        out = std::max( out, std::abs( row.partials[k] ) * unknowns[row.columns[k]].scale );
    }
    return out > 0.0 ? out : row.tolerance;
}

using Slacks = std::shared_ptr< const std::vector< std::optional< Eigen::Index > > >;

// The unknowns (the variables, then each ranged row's slack), the constraints and the start.
inline void unknowns_and_rows(
    const std::vector< dynamics::TrajectoryVariable >& variables, const Eigen::VectorXd& x, const ProblemRows& at,
    const Slacks& slacks, const std::vector< Linear >& linears, Round& out )
{
    SparseProblem& sp = out.problem;
    for ( const dynamics::TrajectoryVariable& v : variables )
    {
        sp.variables.push_back(
            lunopt::Variable{ .name = v.path,
                              .scale = v.scale.value_or( 1.0 ),
                              .lower = v.min.value_or( -std::numeric_limits< double >::infinity() ),
                              .upper = v.max.value_or( std::numeric_limits< double >::infinity() ) } );
    }
    std::vector< double > start( x.begin(), x.end() );
    for ( std::size_t r = 0; r < at.rows.size(); ++r )
    {
        const ProblemRow& row = at.rows[r];
        if ( ( *slacks )[r] )
        {
            sp.variables.push_back(
                lunopt::Variable{ .name = row.name + ".slack",
                                  .scale = slack_scale( row, sp.variables ),
                                  .lower = row.lower,
                                  .upper = row.upper } );
            start.push_back( std::clamp( row.value, row.lower, row.upper ) );
        }
        sp.constraints.push_back(
            lunopt::Constraint{
                .name = row.name, .target = ( *slacks )[r] ? 0.0 : row.lower, .tolerance = row.tolerance } );
    }
    for ( const Linear& l : linears )
    {
        sp.constraints.push_back( lunopt::Constraint{ .name = l.name, .target = l.value, .tolerance = l.tolerance } );
    }
    out.start = Eigen::Map< const Eigen::VectorXd >( start.data(), static_cast< Eigen::Index >( start.size() ) );
}

// The rows' values and Jacobian: each row less its slack, then the linear rows.
inline void row_functions(
    const std::shared_ptr< Flights >& flights, const Slacks& slacks, const Linears& linears, SparseProblem& sp )
{
    const auto m = static_cast< Eigen::Index >( slacks->size() );
    const auto g_of = [slacks, linears, m]( const ProblemRows& r, const Eigen::VectorXd& z )
    {
        Eigen::VectorXd g( m + static_cast< Eigen::Index >( linears->size() ) );
        for ( Eigen::Index i = 0; i < m; ++i )
        {
            const auto& s = ( *slacks )[static_cast< std::size_t >( i )];
            g[i] = r.rows[static_cast< std::size_t >( i )].value - ( s ? z[*s] : 0.0 );
        }
        for ( std::size_t j = 0; j < linears->size(); ++j )
        {
            g[m + static_cast< Eigen::Index >( j )] = ( *linears )[j].at( z );
        }
        return g;
    };
    sp.values = [flights, g_of]( const Eigen::VectorXd& z ) -> std::expected< Eigen::VectorXd, lunopt::Error >
    {
        const auto r = flights->rows( z, false );
        if ( !r )
        {
            return std::unexpected{ lunopt::Error( r.error() ) };
        }
        return g_of( **r, z );
    };
    sp.derivatives = [flights, g_of, slacks, linears,
                      m]( const Eigen::VectorXd& z ) -> std::expected< SparseEvaluation, lunopt::Error >
    {
        const auto r = flights->rows( z, true );
        if ( !r )
        {
            return std::unexpected{ lunopt::Error( r.error() ) };
        }
        const ProblemRows& rows = **r;
        std::vector< Eigen::Triplet< double > > entries;
        for ( std::size_t i = 0; i < rows.rows.size(); ++i )
        {
            const ProblemRow& row = rows.rows[i];
            for ( std::size_t k = 0; k < row.columns.size(); ++k )
            {
                entries.emplace_back(
                    static_cast< Eigen::Index >( i ), static_cast< Eigen::Index >( row.columns[k] ), row.partials[k] );
            }
            if ( const auto& s = ( *slacks )[i] )
            {
                entries.emplace_back( static_cast< Eigen::Index >( i ), *s, -1.0 );
            }
        }
        for ( std::size_t j = 0; j < linears->size(); ++j )
        {
            const Linear& l = ( *linears )[j];
            for ( std::size_t k = 0; k < l.columns.size(); ++k )
            {
                entries.emplace_back( m + static_cast< Eigen::Index >( j ), l.columns[k], l.coefficients[k] );
            }
        }
        SparseEvaluation e{ .g = g_of( rows, z ),
                            .jacobian = SparseMatrix( m + static_cast< Eigen::Index >( linears->size() ), z.size() ) };
        e.jacobian.setFromTriplets( entries.begin(), entries.end() );
        return e;
    };
}

// The objective: its sign for maximise, over its own scale where it has one (LUNOPT's objective_scale then 1, else the
// solver's); none: a feasible trajectory, f = 0.
inline void objective_functions( const std::shared_ptr< Flights >& flights, const ProblemDescription& p, Round& out )
{
    SparseProblem& sp = out.problem;
    const double sign = p.objective && p.objective->goal == Goal::Maximise ? -1.0 : 1.0;
    const double scale = p.objective ? p.objective->scale.value_or( 1.0 ) : 1.0;
    out.objective_scale = p.objective && p.objective->scale ? 1.0 : p.solver.objective_scale;
    const bool objective = p.objective.has_value();
    sp.objective = [flights, sign, scale,
                    objective]( const Eigen::VectorXd& z ) -> std::expected< ObjectiveValue, lunopt::Error >
    {
        ObjectiveValue value{ .f = 0.0, .gradient = Eigen::VectorXd::Zero( z.size() ) };
        if ( !objective )
        {
            return value;
        }
        const auto r = flights->rows( z, true );
        if ( !r )
        {
            return std::unexpected{ lunopt::Error( r.error() ) };
        }
        const ObjectiveRow& o = ( *r )->objective.value_or( ObjectiveRow{} );
        value.f = sign * o.value / scale;
        for ( std::size_t k = 0; k < o.columns.size(); ++k )
        {
            value.gradient[static_cast< Eigen::Index >( o.columns[k] )] = sign * o.partials[k] / scale;
        }
        return value;
    };
    sp.objective_value = [flights, sign, scale,
                          objective]( const Eigen::VectorXd& z ) -> std::expected< double, lunopt::Error >
    {
        if ( !objective )
        {
            return 0.0;
        }
        const auto r = flights->rows( z, false );
        if ( !r )
        {
            return std::unexpected{ lunopt::Error( r.error() ) };
        }
        return sign * ( *r )->objective.value_or( ObjectiveRow{} ).value / scale;
    };
}

[[nodiscard]] inline Round round_problem(
    const std::shared_ptr< Flights >& flights, const std::vector< dynamics::TrajectoryVariable >& variables,
    const Eigen::VectorXd& x, const ProblemRows& at, const ProblemDescription& p, const Linears& linears )
{
    const Slacks slacks =
        std::make_shared< const std::vector< std::optional< Eigen::Index > > >( slacks_of( at, variables.size() ) );
    Round out;
    unknowns_and_rows( variables, x, at, slacks, *linears, out );
    row_functions( flights, slacks, linears, out.problem );
    objective_functions( flights, p, out );
    return out;
}

// A round solved from its start: the answer's unknowns, the solver's report added to the solution's.
[[nodiscard]] inline std::expected< Eigen::VectorXd, Error > solve_round(
    Round r, const lunopt::QuasiNewtonOptions& updates, SqpOptions options, ScenarioSolution& out )
{
    if ( r.start.size() == 0 )
    {
        out.stop = SqpStop::Converged;
        out.converged = true;
        return r.start;
    }
    options.objective_scale = r.objective_scale;
    std::vector< double > scales;
    scales.reserve( r.problem.variables.size() );
    for ( const lunopt::Variable& v : r.problem.variables )
    {
        scales.push_back( v.scale );
    }
    auto updated = lunopt::with_hessian_by_updates( std::move( r.problem ), updates );
    if ( !updated )
    {
        return std::unexpected{ Error( updated.error() ) };
    }
    auto sqp = minimise_sparse( *updated, r.start, options );
    if ( !sqp )
    {
        return std::unexpected{ Error( sqp.error() ) };
    }
    out.stop = sqp->stop;
    out.converged = sqp->converged;
    out.iterations += sqp->iterations;
    out.evaluations += sqp->evaluations;
    out.history.insert( out.history.end(), sqp->history.begin(), sqp->history.end() );
    // An unknown the solver left where it started comes back through its scaling, ( z / scale ) scale, up to an ulp
    // off: it keeps its start's bits, so that a value the solve did not move is written as it was read (increment 4.8,
    // found by Python's solve without rows).
    Eigen::VectorXd z = std::move( sqp->z );
    for ( Eigen::Index i = 0; i < z.size(); ++i )
    {
        const double s = scales[static_cast< std::size_t >( i )];
        if ( z[i] == r.start[i] / s * s )
        {
            z[i] = r.start[i];
        }
    }
    return z;
}

// `feasible_first` (section 7.5): the same rows without the objective, solved from x on limited-memory updates: the
// variables that meet them, or x itself where that ends without (the objective's solve is a second try from the start,
// so this one makes no effort beyond its own steps: no fallback).
[[nodiscard]] inline std::expected< Eigen::VectorXd, Error > feasible_start(
    const std::shared_ptr< Flights >& flights, const std::vector< dynamics::TrajectoryVariable >& variables,
    const Eigen::VectorXd& x, const ProblemDescription& p, const Linears& linears, SqpOptions options,
    ScenarioSolution& out )
{
    const auto at = flights->rows( x, true );
    if ( !at )
    {
        return std::unexpected{ at.error() };
    }
    ProblemDescription rows_alone = p;
    rows_alone.objective.reset();
    options.fallback = false;
    auto z = solve_round(
        round_problem( flights, variables, x, **at, rows_alone, linears ),
        lunopt::QuasiNewtonOptions{ .update = lunopt::QuasiNewtonUpdate::LimitedBfgs,
                                    .memory = static_cast< std::size_t >( std::max( 1, p.solver.memory ) ) },
        options, out );
    if ( !z )
    {
        return std::unexpected{ z.error() };
    }
    const bool met = out.stop == SqpStop::Converged || out.stop == SqpStop::Feasible;
    return met ? Eigen::VectorXd{ z->head( x.size() ) } : x;
}

// A round's answer from x (its unknowns the variables, then the slacks), started from the constraints met alone where
// `feasible_first` asks for it.
[[nodiscard]] inline std::expected< Eigen::VectorXd, Error > round_answer(
    const std::shared_ptr< Flights >& flights, const std::vector< dynamics::TrajectoryVariable >& variables,
    Eigen::VectorXd x, bool feasible_first, const ProblemDescription& p, const Linears& linears,
    const lunopt::QuasiNewtonOptions& updates, const SqpOptions& options, ScenarioSolution& out )
{
    if ( feasible_first && p.objective )
    {
        auto feasible = feasible_start( flights, variables, x, p, linears, options, out );
        if ( !feasible )
        {
            return std::unexpected{ feasible.error() };
        }
        x = std::move( *feasible );
    }
    const auto at = flights->rows( x, true );
    if ( !at )
    {
        return std::unexpected{ at.error() };
    }
    return solve_round( round_problem( flights, variables, x, **at, p, linears ), updates, options, out );
}

// The flight's threads (the solver's where the settings leave one) and the solver's options.
[[nodiscard]] inline dynamics::FlightSettings flight_of( const SolveSettings& settings, const ProblemDescription& p )
{
    dynamics::FlightSettings flight = settings.flight;
    if ( flight.threads == 1 && p.solver.threads != 1 )
    {
        flight.threads = static_cast< std::size_t >( std::max( 0, p.solver.threads ) );
    }
    return flight;
}

[[nodiscard]] inline SqpOptions options_of( const SolveSettings& settings, const ProblemDescription& p )
{
    return SqpOptions{ .max_iterations = p.solver.max_iterations,
                       .optimality = p.solver.optimality,
                       .step_tolerance = p.solver.step_tolerance,
                       .fallback = p.solver.fallback,
                       .max_seconds = p.solver.max_seconds.value_or( std::numeric_limits< double >::infinity() ),
                       .progress = settings.progress,
                       .threads = p.solver.threads };
}

// After a round: the places refined where a constraint over an arc leaves its range between them and rounds are left;
// false where the rounds end.
[[nodiscard]] inline std::expected< bool, Error > next_round(
    RowsSetup& current, const Flights& flights, const Eigen::VectorXd& x, int round, int rounds, ScenarioSolution& out )
{
    if ( std::ranges::none_of(
             current.constraints, []( const detail::rows_impl::ConstraintSetup& c ) { return !c.over.empty(); } ) )
    {
        return false;
    }
    const auto kept = flights.kept( x );
    if ( !kept )
    {
        return std::unexpected{ kept.error() };
    }
    auto excursions = place_excursions( current, *kept );
    if ( !excursions )
    {
        return std::unexpected{ excursions.error() };
    }
    out.excursion = excursions->largest;
    if ( excursions->proposed.empty() || round >= rounds )
    {
        return false;
    }
    current = refine_places( std::move( current ), *excursions );
    ++out.place_rounds;
    return true;
}

[[nodiscard]] inline std::vector< SolvedRow > solved_rows(
    const ProblemRows& r, const std::vector< Linear >& linears, const Eigen::VectorXd& x )
{
    std::vector< SolvedRow > out;
    out.reserve( r.rows.size() + linears.size() );
    for ( const ProblemRow& row : r.rows )
    {
        const double beyond = std::max( { row.lower - row.value, row.value - row.upper, 0.0 } );
        out.push_back(
            SolvedRow{ .name = row.name,
                       .value = row.value,
                       .lower = row.lower,
                       .upper = row.upper,
                       .tolerance = row.tolerance,
                       .violation = beyond / row.tolerance } );
    }
    for ( const Linear& l : linears )
    {
        const double value = l.at( x );
        out.push_back(
            SolvedRow{ .name = l.name,
                       .value = value,
                       .lower = l.value,
                       .upper = l.value,
                       .tolerance = l.tolerance,
                       .violation = std::abs( value - l.value ) / l.tolerance } );
    }
    return out;
}

// Section 11.5 (1): the rows' partials by the n variables, dense, the linear rows last.
[[nodiscard]] inline Eigen::MatrixXd jacobian_of(
    const ProblemRows& r, const std::vector< Linear >& linears, std::size_t n )
{
    const auto m = static_cast< Eigen::Index >( r.rows.size() );
    Eigen::MatrixXd out =
        Eigen::MatrixXd::Zero( m + static_cast< Eigen::Index >( linears.size() ), static_cast< Eigen::Index >( n ) );
    for ( Eigen::Index i = 0; i < m; ++i )
    {
        const ProblemRow& row = r.rows[static_cast< std::size_t >( i )];
        for ( std::size_t k = 0; k < row.columns.size(); ++k )
        {
            out( i, static_cast< Eigen::Index >( row.columns[k] ) ) += row.partials[k];
        }
    }
    for ( std::size_t j = 0; j < linears.size(); ++j )
    {
        const Linear& l = linears[j];
        for ( std::size_t k = 0; k < l.columns.size(); ++k )
        {
            out( m + static_cast< Eigen::Index >( j ), l.columns[k] ) += l.coefficients[k];
        }
    }
    return out;
}

[[nodiscard]] inline std::vector< Error > errors_of( const Error& e )
{
    return { e };
}

} // namespace detail::solve_impl

// Spec 0032 section 7.7: the problem solved on its trajectory and universe (a resolved universe; the problem checked
// against both, rows_setup). The unknowns are the trajectory's free values in their internal units (with their bounds
// and scales; none: 1), then a slack within the bounds of each ranged row; a row with `equal` and a meeting's hold
// their value; the objective's function at its point, its sign for maximise, over its scale (none: the solver's
// objective_scale; none either: a feasible trajectory). The values from a flight, the Jacobian from a flight with its
// partials, the Hessian by the solver's quasi-Newton updates, LUNOPT's sparse SQP; then, while a constraint over an arc
// leaves its range between its places and rounds are left (`place_rounds`), a place there and the problem solved again
// from the answer. The settings' linear rows (section 11.5 (2)) are held beside the problem's; the solution's rows end
// with them, and its Jacobian is every row's at the answer by the variables.
[[nodiscard]] std::expected< ScenarioSolution, std::vector< Error > > solve(
    const dynamics::UniverseDescription& universe, const dynamics::TrajectoryDescription& t,
    const ProblemDescription& p, const SolveSettings& settings = {} );

} // namespace lunorbit::problem
