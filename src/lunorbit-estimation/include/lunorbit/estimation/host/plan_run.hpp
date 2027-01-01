// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// A manoeuvre plan from its file (spec 0021 increment 3, "The file contract"): the description read, the model loaded
// with a span from the window, the start from a run's products or a state, the burns of the strategy solved for the
// targets (lunorbit-problem), their uncertainty, the orbit with the burns as planned manoeuvres (spec 0019 revision 3)
// and its OEM, the plan document. A failure names its stage and, from a file, leaves the error document of spec 0018
// increment 4 (its stage: description, model, start, plan, prediction or products).
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <filesystem>
#include <format>
#include <iterator>
#include <map>
#include <memory>
#include <numbers>
#include <optional>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>
#include <vector>

#include <Eigen/Core>

#include "lunorbit/dynamics/eckstein_ustinov.hpp"
#include "lunorbit/dynamics/host/gravity_field.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/estimation/host/plan_config.hpp"
#include "lunorbit/estimation/host/prediction.hpp"
#include "lunorbit/estimation/host/run.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/problem/host/dense_solver.hpp"
#include "lunorbit/problem/host/ipopt.hpp"
#include "lunorbit/problem/host/optimise.hpp"
#include "lunorbit/problem/host/plan.hpp"
#include "lunorbit/time_frames/host/earth_orientation.hpp"

namespace lunorbit::estimation
{

enum class PlanStage : std::uint8_t
{
    Description,
    Model,
    Start,
    Plan,
    Prediction,
    Products,
};

[[nodiscard]] constexpr std::string_view to_string( PlanStage s ) noexcept
{
    switch ( s )
    {
    case PlanStage::Description:
        return "description";
    case PlanStage::Model:
        return "model";
    case PlanStage::Start:
        return "start";
    case PlanStage::Plan:
        return "plan";
    case PlanStage::Prediction:
        return "prediction";
    case PlanStage::Products:
        break;
    }
    return "products";
}

// NOLINTBEGIN(readability-redundant-member-init)
struct PlanFailure
{
    PlanStage stage{ PlanStage::Description };
    Error error{};
    std::filesystem::path document{};
};

struct PlanOptions
{
    std::filesystem::path base_directory{};
    std::filesystem::path plan_file{};
    std::optional< std::filesystem::path > products_directory{};
};

// What a plan leaves: the document as written and the products' directory.
struct PlanResult
{
    PlanDocument document{};
    std::filesystem::path directory{};
};
// NOLINTEND(readability-redundant-member-init)

namespace detail::plan_run_impl
{

[[nodiscard]] inline Error error( std::string path, std::string message )
{
    return Error{ .component = "estimation.plan", .message = std::move( message ), .path = std::move( path ) };
}

[[nodiscard]] inline std::unexpected< PlanFailure > failed( PlanStage stage, Error e )
{
    return std::unexpected{ PlanFailure{ .stage = stage, .error = std::move( e ) } };
}

[[nodiscard]] inline Gps gps_of( const Tdb& t )
{
    return time_frames::convert< time_frames::TimeScale::GPS >( time_frames::tt_from_tdb( t ) );
}

// The start: the state at the window's start, its covariance, the parameters' values.
// NOLINTBEGIN(readability-redundant-member-init)
struct Start
{
    Tdb epoch{};
    Vec6d x{ Vec6d::Zero() };
    Mat6d covariance{ Mat6d::Zero() };
    bool has_covariance{ false };
    std::map< std::string, double > parameters{};
};
// NOLINTEND(readability-redundant-member-init)

[[nodiscard]] inline std::expected< Start, Error > start_of(
    const PlanDescription& d, const std::filesystem::path& base, std::vector< InputRecord >& inputs )
{
    const PlanStartDescription& s = d.start;
    Start out{ .epoch = tdb_of( d.window.start ) };
    if ( s.previous.has_value() == s.state.has_value() )
    {
        return std::unexpected{ error( "start", "give either previous or state" ) };
    }
    if ( s.state )
    {
        const StateDescription& x = *s.state;
        out.x << x.x, x.y, x.z, x.vx, x.vy, x.vz;
        if ( s.sigma )
        {
            const StateDescription& g = *s.sigma;
            Vec6d sigma;
            sigma << g.x, g.y, g.z, g.vx, g.vy, g.vz;
            out.covariance = sigma.cwiseProduct( sigma ).asDiagonal();
            out.has_covariance = true;
        }
        return out;
    }
    auto record = run_impl::input( "previous", *s.previous, base );
    if ( !record )
    {
        return std::unexpected{ error( "start.previous", record.error().message ) };
    }
    const auto text = config::read_file( record->path );
    const auto document = text ? read_result( *text, record->path.string() ) : std::unexpected{ text.error() };
    if ( !document )
    {
        return std::unexpected{ error( "start.previous", document.error().message ) };
    }
    const std::filesystem::path result_directory = record->path.parent_path();
    inputs.push_back( std::move( *record ) );
    if ( document->products.oem.empty() )
    {
        return std::unexpected{ error( "start.previous", "the run wrote no OEM" ) };
    }
    auto oem_record =
        run_impl::input( "previous_oem", run_impl::resolve( document->products.oem, result_directory ), {} );
    if ( !oem_record )
    {
        return std::unexpected{ error( "start.previous", oem_record.error().message ) };
    }
    const auto oem = time_frames::read_oem( oem_record->path );
    inputs.push_back( std::move( *oem_record ) );
    if ( !oem || oem->segments.empty() )
    {
        return std::unexpected{ error( "start.previous", oem ? "the OEM has no segment" : oem.error().message ) };
    }
    const auto at = run_impl::previous_state( *oem, out.epoch );
    if ( !at )
    {
        return std::unexpected{ error(
            "start.previous", std::format( "the run's OEM does not cover the window's start: {}", at.error() ) ) };
    }
    if ( time_frames::detail::oem_impl::upper( at->first->metadata.ref_frame ) != "GCRF" )
    {
        return std::unexpected{ error( "start.previous", "the run's OEM must be in GCRF" ) };
    }
    out.x = at->second;
    if ( s.covariance )
    {
        const auto c = run_impl::oem_covariance_at( *at->first, out.epoch );
        if ( !c )
        {
            return std::unexpected{ error( "start.covariance", c.error().message ) };
        }
        out.covariance = *c;
        out.has_covariance = true;
    }
    for ( const std::string& name : s.parameters )
    {
        const auto it = std::ranges::find( document->estimate.parameters, name, &ParameterRecord::name );
        if ( it == document->estimate.parameters.end() || it->values.empty() )
        {
            return std::unexpected{ error( "start.parameters", std::format( "the run did not estimate '{}'", name ) ) };
        }
        out.parameters[name] = it->values.back();
    }
    return out;
}

// The central body's gravitational parameter, and J2 with its radius for the analytical mean elements: from a
// zonal_j2 force's body, or from the spherical_harmonics field's C20.
struct CentralBody
{
    double mu{ 0.0 };
    dynamics::ZonalJ2Field field{};
};

[[nodiscard]] inline std::expected< CentralBody, Error > central_body(
    const dynamics::Model& model, const std::filesystem::path& model_directory )
{
    const auto& d = model.description();
    const auto body = std::ranges::find( d.bodies, d.dynamics.center, &dynamics::BodyDescription::name );
    if ( body == d.bodies.end() )
    {
        return std::unexpected{ error( "model", "the model's centre is not one of its bodies" ) };
    }
    CentralBody out{ .mu = body->gm };
    for ( const auto& force : d.dynamics.forces )
    {
        if ( std::holds_alternative< dynamics::ZonalJ2 >( force ) && body->j2 > 0.0 )
        {
            out.field = dynamics::ZonalJ2Field{ .j2 = body->j2, .radius = body->radius };
        }
        else if ( const auto* f = std::get_if< dynamics::SphericalHarmonics >( &force ) )
        {
            const auto file = dynamics::read_field( run_impl::resolve( f->field, model_directory ), 2 );
            if ( file && file->coefficients.size() > 3 )
            {
                out.field =
                    dynamics::ZonalJ2Field{ .j2 = -std::sqrt( 5.0 ) * file->coefficients[3].c, .radius = file->radius };
            }
        }
    }
    return out;
}

[[nodiscard]] inline std::string method_name( problem::Method m )
{
    switch ( m )
    {
    case problem::Method::Newton:
        return "newton";
    case problem::Method::LeastNorm:
        return "least_norm";
    case problem::Method::LeastSquares:
        break;
    }
    return "least_squares";
}

// Spec 0027 increment 4: finite burns are optimised, with a thruster, and their execution's sigma is the thrust's.
[[nodiscard]] inline std::optional< Error > finite_error( const PlanDescription& d )
{
    const PlanPredictionDescription prediction = d.prediction.value_or( PlanPredictionDescription{} );
    if ( !d.finite )
    {
        return prediction.thrust_sigma
                   ? std::optional< Error >{ error( "prediction.thrust_sigma", "for finite burns: give burn_sigma" ) }
                   : std::nullopt;
    }
    const PlanFiniteDescription& f = *d.finite;
    if ( !d.optimise )
    {
        return error( "finite", "finite burns are optimised: give optimise: true" );
    }
    if ( f.thruster.empty() )
    {
        return error( "finite.thruster", "the thruster of the model's spacecraft block" );
    }
    if ( !( f.thrust >= 0.0 ) || !( f.max_duration >= 0.0 ) )
    {
        return error( "finite", "a positive thrust and longest duration, or none" );
    }
    if ( prediction.burn_sigma )
    {
        return error( "prediction.burn_sigma", "finite burns take thrust_sigma" );
    }
    if ( const auto& t = prediction.thrust_sigma; t && ( t->x != 0.0 || t->y != 0.0 || t->z != 0.0 ) )
    {
        return error( "prediction.thrust_sigma", "the plan's burns are in RTN: radial, along_track, cross_track" );
    }
    return std::nullopt;
}

// Spec 0021 revision 6: the strategy `burns`, the optimisation and its solver.
[[nodiscard]] inline std::optional< Error > burns_error( const PlanDescription& d )
{
    if ( ( d.strategy == "burns" ) == d.burns.empty() )
    {
        return error( "burns", "the strategy burns lists its burns; another strategy names none" );
    }
    for ( std::size_t k = 0; k < d.burns.size(); ++k )
    {
        const PlanBurnDescription& b = d.burns[k];
        const std::string at = std::format( "burns[{}]", k );
        if ( b.place != "ascending_node" && b.place != "argument_of_latitude" &&
             ( b.place != "half_revolution_later" || k == 0 ) )
        {
            return error(
                at + ".place",
                std::format(
                    "'{}': ascending_node, argument_of_latitude or (after the first) half_revolution_later",
                    b.place ) );
        }
        if ( b.free_latitude && b.place != "argument_of_latitude" )
        {
            return error( at + ".free_latitude", "only with the place argument_of_latitude" );
        }
        if ( b.direction != "free" && b.direction != "radial" && b.direction != "along_track" &&
             b.direction != "cross_track" )
        {
            return error(
                at + ".direction", std::format( "'{}': free, radial, along_track or cross_track", b.direction ) );
        }
    }
    if ( d.solver != "sqp" && d.solver != "ipopt" )
    {
        return error( "solver", std::format( "'{}': sqp or ipopt", d.solver ) );
    }
#ifndef LUNORBIT_WITH_IPOPT
    if ( d.solver == "ipopt" )
    {
        return error( "solver", "this lunorbit is built without IPOPT (LUNORBIT_WITH_IPOPT, ADR-0020)" );
    }
#endif
    if ( !( d.max_delta_v >= 0.0 ) || ( d.max_delta_v > 0.0 && !d.optimise ) )
    {
        return error( "max_delta_v", "a positive bound, for an optimised plan" );
    }
    return finite_error( d );
}

// The description's own checks.
[[nodiscard]] inline std::optional< Error > description_error( const PlanDescription& d )
{
    if ( d.strategy != "along_track" && d.strategy != "along_track_pair" && d.strategy != "cross_track" &&
         d.strategy != "burns" )
    {
        return error(
            "strategy", std::format( "'{}': along_track, along_track_pair, cross_track or burns", d.strategy ) );
    }
    if ( auto e = burns_error( d ) )
    {
        return e;
    }
    if ( d.elements != "numerical" && d.elements != "analytical" )
    {
        return error( "elements", std::format( "'{}': numerical or analytical", d.elements ) );
    }
    const auto& t = d.targets;
    if ( !t.semi_major_axis && !t.eccentricity_vector && !t.inclination && !t.node && !t.phase && !t.ground_track )
    {
        return error( "targets", "at least one target" );
    }
    if ( t.node && t.phase && t.node->epoch != t.phase->epoch )
    {
        return error( "targets.phase.epoch", "the node and the phase take the same epoch" );
    }
    if ( t.ground_track && t.ground_track->revolution < 1 )
    {
        return error( "targets.ground_track.revolution", "the first node or a later one" );
    }
    if ( const auto& e = d.targets.eccentricity_vector;
         e && ( e->ex.has_value() == e->delta_ex.has_value() || e->ey.has_value() == e->delta_ey.has_value() ) )
    {
        return error( "targets.eccentricity_vector", "each component: a value or a delta" );
    }
    if ( !( tdb_of( d.window.start ) < tdb_of( d.window.end ) ) )
    {
        return error( "window", "the window must end after it starts" );
    }
    return std::nullopt;
}

[[nodiscard]] inline std::size_t unknowns_of( bool pair, bool free_latitude ) noexcept
{
    if ( !pair )
    {
        return 1;
    }
    return free_latitude ? 3 : 2;
}

[[nodiscard]] inline std::vector< problem::Burn > burns_of(
    bool pair, bool cross, const problem::Place& place, bool free_latitude )
{
    if ( cross )
    {
        return problem::cross_track( place );
    }
    return pair ? problem::along_track_pair( place, free_latitude ) : problem::along_track( place );
}

// Spec 0021 revision 6: the strategy `burns`, each burn's place and direction.
[[nodiscard]] inline std::vector< problem::BurnSpec > burn_specs( const PlanDescription& d )
{
    namespace pr = lunorbit::problem;
    std::vector< pr::BurnSpec > out;
    for ( const PlanBurnDescription& b : d.burns )
    {
        pr::BurnSpec spec{};
        if ( b.place == "argument_of_latitude" )
        {
            spec.place =
                pr::Place{ .rule = pr::PlaceRule::ArgumentOfLatitude, .argument_of_latitude = b.argument_of_latitude };
            if ( b.free_latitude )
            {
                spec.place.free_latitude = 0; // renumbered by listed_burns
            }
        }
        else if ( b.place == "half_revolution_later" )
        {
            spec.place = pr::Place{ .rule = pr::PlaceRule::HalfRevolutionLater };
        }
        if ( b.direction == "radial" )
        {
            spec.direction = pr::BurnDirection::Radial;
        }
        else if ( b.direction == "along_track" )
        {
            spec.direction = pr::BurnDirection::AlongTrack;
        }
        else if ( b.direction == "cross_track" )
        {
            spec.direction = pr::BurnDirection::CrossTrack;
        }
        out.push_back( spec );
    }
    return out;
}

// The problem's setup: the strategy's burns at their place, the targets' kinds.
[[nodiscard]] inline problem::PlanSetup setup_of(
    const PlanDescription& d, const dynamics::Model& model, const CentralBody& body, const Start& start )
{
    namespace pr = lunorbit::problem;
    const bool pair = d.strategy == "along_track_pair";
    const bool cross = d.strategy == "cross_track";
    const bool free_latitude = pair && d.targets.eccentricity_vector && !d.place;
    pr::Place place{};
    if ( d.place )
    {
        place = pr::Place{ .rule = pr::PlaceRule::ArgumentOfLatitude,
                           .argument_of_latitude = d.place->argument_of_latitude };
    }
    else if ( cross && d.targets.node && !d.targets.inclination )
    {
        // The node moves most for a cross-track burn a quarter revolution from it.
        place = pr::Place{ .rule = pr::PlaceRule::ArgumentOfLatitude, .argument_of_latitude = std::numbers::pi / 2 };
    }
    pr::PlanSetup setup{ .model = &model,
                         .mu = body.mu,
                         .t0 = start.epoch,
                         .x0 = start.x,
                         .window_start = start.epoch,
                         .burns = burns_of( pair, cross, place, free_latitude ),
                         .elements = d.elements == "analytical" ? pr::MeanDefinition::Analytical
                                                                : pr::MeanDefinition::Numerical,
                         .field = body.field,
                         .unknowns = unknowns_of( pair, free_latitude ) };
    if ( d.strategy == "burns" )
    {
        std::tie( setup.burns, setup.unknowns ) = pr::listed_burns( burn_specs( d ) );
    }
    if ( d.targets.semi_major_axis )
    {
        setup.targets.push_back( pr::TargetKind::SemiMajorAxis );
    }
    if ( d.targets.eccentricity_vector )
    {
        setup.targets.push_back( pr::TargetKind::EccentricityX );
        setup.targets.push_back( pr::TargetKind::EccentricityY );
    }
    if ( d.targets.inclination )
    {
        setup.targets.push_back( pr::TargetKind::Inclination );
    }
    if ( d.targets.node )
    {
        setup.targets.push_back( pr::TargetKind::Node );
        setup.target_epoch = tdb_of( d.targets.node->epoch );
    }
    if ( d.targets.phase )
    {
        setup.targets.push_back( pr::TargetKind::Phase );
        setup.target_epoch = tdb_of( d.targets.phase->epoch );
    }
    if ( d.targets.ground_track )
    {
        setup.targets.push_back( pr::TargetKind::GroundTrack );
        setup.ground_track_revolution = d.targets.ground_track->revolution;
    }
    return setup;
}

// The wanted values from the description and the present ones, and the changes they ask for (Gauss's first guess).
// NOLINTBEGIN(readability-redundant-member-init)
struct Wanted
{
    std::vector< problem::TargetValue > values{};
    double delta_a{ 0.0 };
    Eigen::Vector2d delta_e{ Eigen::Vector2d::Zero() };
};
// NOLINTEND(readability-redundant-member-init)

[[nodiscard]] inline Wanted wanted_of( const PlanTargetsDescription& t, const std::vector< double >& before )
{
    namespace pr = lunorbit::problem;
    Wanted out;
    std::size_t row = 0;
    if ( t.semi_major_axis.has_value() )
    {
        const SemiMajorAxisTarget& a = t.semi_major_axis.value();
        const double value = a.value > 0.0 ? a.value : before[row] + a.delta;
        out.delta_a = value - before[row];
        out.values.push_back( { .kind = pr::TargetKind::SemiMajorAxis, .value = value, .tolerance = a.tolerance } );
        ++row;
    }
    if ( t.eccentricity_vector.has_value() )
    {
        const EccentricityVectorTarget& e = t.eccentricity_vector.value();
        const double ex = e.ex.value_or( before[row] + e.delta_ex.value_or( 0.0 ) );
        const double ey = e.ey.value_or( before[row + 1] + e.delta_ey.value_or( 0.0 ) );
        out.delta_e = Eigen::Vector2d{ ex - before[row], ey - before[row + 1] };
        out.values.push_back( { .kind = pr::TargetKind::EccentricityX, .value = ex, .tolerance = e.tolerance } );
        out.values.push_back( { .kind = pr::TargetKind::EccentricityY, .value = ey, .tolerance = e.tolerance } );
        row += 2;
    }
    const auto angle = [&]( pr::TargetKind kind, const auto& a )
    {
        const double value = a.absolute ? a.value : before[row] + a.delta;
        out.values.push_back( { .kind = kind, .value = value, .tolerance = a.tolerance } );
        ++row;
    };
    if ( t.inclination.has_value() )
    {
        angle( pr::TargetKind::Inclination, t.inclination.value() );
    }
    if ( t.node.has_value() )
    {
        angle( pr::TargetKind::Node, t.node.value() );
    }
    if ( t.phase.has_value() )
    {
        angle( pr::TargetKind::Phase, t.phase.value() );
    }
    if ( t.ground_track.has_value() )
    {
        angle( pr::TargetKind::GroundTrack, t.ground_track.value() );
    }
    return out;
}

// What the solution found: the targets before and after, the wanted values, the solver's result, the burns.
struct Solution
{
    std::vector< double > before;
    Wanted wanted;
    problem::DenseProblem problem;
    problem::SolveResult solved;
    problem::PlanSetup setup;                             // the final plan's: optimised burns where optimised
    std::optional< problem::OptimiseResult > optimised{}; // NOLINT(readability-redundant-member-init): revision 6
    std::vector< double > z;
    problem::PlanTrace trace;
    std::vector< double > after;
};

// Revision 6: (14) by the named solver.
[[nodiscard]] inline std::expected< problem::OptimiseResult, Error > optimise_with(
    const std::string& solver, const problem::PlanSetup& setup, const std::vector< problem::TargetValue >& targets,
    const Eigen::VectorXd& solved, const problem::OptimiseOptions& options, const std::vector< double >& parameters )
{
#ifdef LUNORBIT_WITH_IPOPT
    if ( solver == "ipopt" )
    {
        return problem::optimise_plan_ipopt( setup, targets, solved, options, parameters );
    }
#endif
    static_cast< void >( solver );
    return problem::optimise_plan( setup, targets, solved, options, parameters );
}

// The solver's first guess: Gauss's for the strategies of increments 3 to 5; for the strategy `burns` (revision 6)
// no burn, each free latitude at its given value.
[[nodiscard]] inline Eigen::VectorXd guess_of(
    const PlanDescription& d, const problem::PlanSetup& setup, const Wanted& wanted )
{
    if ( d.strategy != "burns" )
    {
        const double u_first = d.place ? d.place->argument_of_latitude : 0.0;
        return problem::first_guess( setup, wanted.delta_a, wanted.delta_e, u_first );
    }
    Eigen::VectorXd guess = Eigen::VectorXd::Zero( static_cast< Eigen::Index >( setup.unknowns ) );
    for ( const problem::Burn& b : setup.burns )
    {
        if ( const auto& u = b.place.free_latitude )
        {
            guess[static_cast< Eigen::Index >( u.value_or( 0 ) )] = b.place.argument_of_latitude;
        }
    }
    return guess;
}

// Spec 0027 increment 4, (14) for finite burns by the named solver.
[[nodiscard]] inline std::expected< problem::OptimiseResult, Error > optimise_finite_with(
    const std::string& solver, const problem::OptimiseResult& impulsive,
    const std::vector< problem::TargetValue >& targets, const problem::FiniteThruster& thruster,
    const problem::OptimiseOptions& options, const std::vector< double >& parameters )
{
#ifdef LUNORBIT_WITH_IPOPT
    if ( solver == "ipopt" )
    {
        return problem::optimise_finite_ipopt( impulsive, targets, thruster, options, parameters );
    }
#endif
    static_cast< void >( solver );
    return problem::optimise_finite( impulsive, targets, thruster, options, parameters );
}

// Revision 6, (14): the optimum from the least-norm plan, into the solution.
[[nodiscard]] inline std::expected< void, Error > optimise_solution(
    const PlanDescription& d, const std::vector< double >& parameters, Solution& out,
    const std::optional< problem::FiniteThruster >& thruster )
{
    if ( !out.solved.met )
    {
        return std::unexpected{ error( "optimise", "the least-norm plan does not meet the targets" ) };
    }
    problem::OptimiseOptions options;
    if ( d.max_delta_v > 0.0 )
    {
        options.max_delta_v = d.max_delta_v;
    }
    auto optimised = optimise_with( d.solver, out.setup, out.wanted.values, out.solved.z, options, parameters );
    if ( optimised && thruster )
    {
        // Spec 0027 increment 4: the finite burns from the impulsive optimum.
        optimised = optimise_finite_with( d.solver, *optimised, out.wanted.values, *thruster, options, parameters );
    }
    if ( !optimised )
    {
        return std::unexpected{ optimised.error() };
    }
    out.setup = optimised->setup;
    out.z.assign( optimised->sqp.z.data(), optimised->sqp.z.data() + optimised->sqp.z.size() );
    out.optimised = std::move( *optimised );
    return {};
}

[[nodiscard]] inline std::expected< Solution, Error > solve_plan(
    const PlanDescription& d, const problem::PlanSetup& setup, const std::vector< double >& parameters,
    const std::optional< problem::FiniteThruster >& thruster = {} )
{
    namespace pr = lunorbit::problem;
    const pr::PlanSeeds< double > seeds{ .parameters = parameters };
    std::vector< double > z0( setup.unknowns, 0.0 );
    auto before = pr::plan_targets( setup, z0, nullptr, seeds );
    if ( !before )
    {
        return std::unexpected{ before.error() };
    }
    Wanted wanted = wanted_of( d.targets, *before );
    const Eigen::VectorXd guess = guess_of( d, setup, wanted );
    if ( d.strategy != "burns" && setup.unknowns == 3 )
    {
        // "Before" at the place the guess chooses, so that both are taken at the same epoch.
        z0[2] = guess[2];
        before = pr::plan_targets( setup, z0, nullptr, seeds );
        if ( !before )
        {
            return std::unexpected{ before.error() };
        }
        wanted = wanted_of( d.targets, *before );
    }
    // The evaluation with the start's parameters (plan_problem's own takes the model's nominal values).
    pr::DenseProblem problem = pr::plan_problem( setup, wanted.values );
    problem.evaluate = pr::by_ad(
        pr::wrapped( setup, wanted.values, pr::PlanSeeds< pr::AdScalar >{ .parameters = parameters } ),
        wanted.values.size() );
    // Revision 6: optimised, the least-norm plan is only (14)'s first guess.
    auto solved =
        d.optimise ? pr::solve( problem, guess, pr::start_options( problem, guess ) ) : pr::solve( problem, guess );
    if ( !solved )
    {
        return std::unexpected{ solved.error() };
    }
    Solution out{ .before = std::move( *before ),
                  .wanted = std::move( wanted ),
                  .problem = std::move( problem ),
                  .solved = std::move( *solved ),
                  .setup = setup,
                  .z = {},
                  .trace = {},
                  .after = {} };
    out.z.assign( out.solved.z.data(), out.solved.z.data() + out.solved.z.size() );
    if ( d.optimise )
    {
        if ( auto optimised = optimise_solution( d, parameters, out, thruster ); !optimised )
        {
            return std::unexpected{ optimised.error() };
        }
    }
    auto after = pr::plan_targets( out.setup, out.z, &out.trace, seeds );
    if ( !after )
    {
        return std::unexpected{ after.error() };
    }
    out.after = std::move( *after );
    const Tdb t_end = tdb_of( d.window.end );
    for ( const Tdb& t : out.trace.ends.empty() ? out.trace.burn_epochs : out.trace.ends )
    {
        if ( t_end < t )
        {
            return std::unexpected{ error(
                "window.end",
                std::format(
                    "a burn {} at {}, after the window's end", out.trace.ends.empty() ? "falls" : "ends", t ) ) };
        }
    }
    return out;
}

// The uncertainty's sources: the start's covariance (times k squared), the consider parameters, the burns' sigma.
[[nodiscard]] inline std::expected< problem::UncertaintySources, Error > sources_of(
    const PlanPredictionDescription& prediction, const Start& start,
    const std::vector< dynamics::ParameterDescription >& described )
{
    problem::UncertaintySources out;
    out.start_covariance = prediction.covariance_scale * prediction.covariance_scale * start.covariance;
    for ( const NamedSigma& c : prediction.consider )
    {
        const auto it = std::ranges::find( described, c.name, &dynamics::ParameterDescription::name );
        if ( it == described.end() )
        {
            return std::unexpected{ error( "prediction.consider", std::format( "'{}' is not a parameter", c.name ) ) };
        }
        out.consider.emplace_back( static_cast< std::size_t >( it - described.begin() ), c.sigma );
    }
    if ( prediction.burn_sigma.has_value() )
    {
        const RtnVelocityDescription& b = prediction.burn_sigma.value();
        if ( b.x != 0.0 || b.y != 0.0 || b.z != 0.0 )
        {
            return std::unexpected{ error(
                "prediction.burn_sigma", "the plan's burns are in RTN: radial, along_track, cross_track" ) };
        }
        out.burn_sigma = Vec3d{ b.radial, b.along_track, b.cross_track };
    }
    if ( const auto& t = prediction.thrust_sigma )
    {
        out.thrust_sigma = Vec3d{ t->radial, t->along_track, t->cross_track };
    }
    return out;
}

// The document's burns, targets and solver.
inline void record( PlanDocument& doc, const Solution& s, const std::vector< problem::TargetUncertainty >& sigma )
{
    const problem::PlanTrace& t = s.trace;
    for ( std::size_t b = 0; b < t.burn_epochs.size(); ++b )
    {
        const Vec3d& dv = t.delta_v[b];
        BurnRecord burn{ .epoch = gps_of( t.burn_epochs[b] ),
                         .radial = dv[0],
                         .along_track = dv[1],
                         .cross_track = dv[2],
                         .argument_of_latitude = std::remainder( t.latitudes[b], 2.0 * std::numbers::pi ) };
        if ( b < t.starts.size() )
        {
            // Spec 0027 increment 4: a finite burn.
            burn.start = gps_of( t.starts[b] );
            burn.end = gps_of( t.ends[b] );
            burn.duration = ( t.ends[b] - t.starts[b] ).to_seconds();
            burn.thrust = std::vector< double >{ t.thrusts[b][0], t.thrusts[b][1], t.thrusts[b][2] };
            burn.mass_before = t.masses_before[b];
            burn.mass_after = t.masses_after[b];
            burn.propellant = t.masses_before[b] - t.masses_after[b];
        }
        doc.burns.push_back( std::move( burn ) );
        doc.total_delta_v += dv.norm();
    }
    for ( std::size_t i = 0; i < s.wanted.values.size(); ++i )
    {
        const problem::TargetValue& w = s.wanted.values[i];
        const problem::TargetUncertainty& u = sigma[i];
        doc.targets.push_back(
            PlanTargetRecord{ .name = s.problem.constraints[i].name,
                              .before = s.before[i],
                              .wanted = w.value,
                              .after = s.after[i],
                              .tolerance = w.tolerance,
                              .met = std::fabs( s.after[i] - w.value ) <= w.tolerance,
                              .sigma = u.sigma,
                              .sigma_start = u.start,
                              .sigma_consider = u.consider,
                              .sigma_burns = u.burns } );
    }
    doc.solver = PlanSolverRecord{ .method = method_name( s.solved.method ),
                                   .iterations = s.solved.iterations,
                                   .evaluations = s.solved.evaluations,
                                   .converged = s.solved.converged,
                                   .met = s.solved.met };
    if ( s.optimised )
    {
        const problem::SqpResult& r = s.optimised->sqp;
        doc.optimisation = PlanOptimisationRecord{ .solver = s.optimised->solver,
                                                   .total_delta_v = doc.total_delta_v,
                                                   .least_norm = s.optimised->least_norm,
                                                   .iterations = r.iterations,
                                                   .evaluations = r.evaluations,
                                                   .stationarity = r.stationarity,
                                                   .converged = r.converged,
                                                   .met = r.met };
        if ( !t.starts.empty() )
        {
            doc.optimisation->impulsive = s.optimised->impulsive;
            doc.optimisation->propellant = t.masses_before.front() - t.masses_after.back();
        }
    }
}

// The orbit with the burns as planned manoeuvres (spec 0019 revision 3) from the start, as the plan's OEM.
[[nodiscard]] inline std::expected< std::filesystem::path, PlanFailure > write_plan_oem(
    const OemDescription& oem, const dynamics::Model& model, const Start& start, const Solution& s,
    const PlanPredictionDescription& prediction, const problem::UncertaintySources& sources,
    const time_frames::Duration& duration, const std::filesystem::path& directory, const std::string& thruster )
{
    PredictionSettings settings{ .to = start.epoch + duration, .covariance_scale = prediction.covariance_scale };
    for ( const NamedSigma& c : prediction.consider )
    {
        settings.consider[c.name] = c.sigma;
    }
    std::vector< Tdb > switches; // spec 0027 increment 4: the finite burns' starts and ends
    const problem::PlanTrace& t = s.trace;
    for ( std::size_t b = 0; b < t.burn_epochs.size(); ++b )
    {
        if ( b < t.starts.size() )
        {
            // A finite burn through the run's thrust term of its thruster (planned, spec 0027 increment 3c).
            FiniteBurn burn{
                .start = t.starts[b], .end = t.ends[b], .thrust = t.thrusts[b], .sigma = sources.thrust_sigma
            };
            for ( std::size_t c = 0; c < 3; ++c )
            {
                burn.parameters[c] =
                    model.parameter_index( run_impl::thrust_parameter( thruster, false, c ) ).value_or( 0 );
            }
            if ( t.starts[b] < t.ends[b] )
            {
                settings.burns.push_back( std::move( burn ) );
                switches.push_back( t.starts[b] );
                switches.push_back( t.ends[b] );
            }
            continue;
        }
        settings.manoeuvres.push_back(
            Manoeuvre{
                .epoch = t.burn_epochs[b], .delta_v = t.delta_v[b], .sigma = sources.burn_sigma, .estimated = false } );
    }
    const StateStart state_start{ .epoch = start.epoch,
                                  .x = start.x,
                                  .covariance = start.covariance,
                                  .parameters = start.parameters,
                                  .mass = t.masses_before.empty() ? 0.0 : t.masses_before.front() };
    const auto predicted = predict_from_state( model, state_start, settings );
    if ( !predicted )
    {
        return failed( PlanStage::Prediction, predicted.error() );
    }
    auto file = run_impl::write_oem_product(
        oem, *predicted, directory, start.epoch, start.epoch, settings.manoeuvres, switches );
    if ( !file )
    {
        return failed( PlanStage::Products, file.error() );
    }
    return *file;
}

// Spec 0027 increment 4: the plan's thruster from the model's spacecraft block (its thrust, or the plan's), and its
// thrust term in RTN with the mass parameter added to the model as a run adds them (increment 3c).
[[nodiscard]] inline std::expected< void, Error > finite_thruster(
    const PlanDescription& d, dynamics::ModelDescription& model, std::optional< problem::FiniteThruster >& out )
{
    if ( !d.finite )
    {
        return {};
    }
    const PlanFiniteDescription& f = *d.finite;
    if ( !model.spacecraft )
    {
        return std::unexpected{ error( "finite.thruster", "finite burns need the model's spacecraft block" ) };
    }
    const auto& thrusters = model.spacecraft->thrusters;
    const auto it = std::ranges::find( thrusters, f.thruster, &dynamics::ThrusterDescription::name );
    if ( it == thrusters.end() )
    {
        return std::unexpected{ error(
            "finite.thruster", std::format( "the spacecraft has no thruster '{}'", f.thruster ) ) };
    }
    out = problem::FiniteThruster{ .thrust = f.thrust > 0.0 ? f.thrust : it->thrust,
                                   .specific_impulse = it->specific_impulse,
                                   .max_duration = f.max_duration };
    return run_impl::add_thrust_terms( model, std::vector< std::pair< std::string, bool > >{ { f.thruster, false } } );
}

// The parameters' values for the plan: the model's nominal ones, those the start gives by name in their place.
[[nodiscard]] inline std::vector< double > parameter_values( const dynamics::Model& model, const Start& start )
{
    std::vector< double > out( model.parameters().begin(), model.parameters().end() );
    const auto& described = model.description().parameters;
    for ( std::size_t k = 0; k < described.size(); ++k )
    {
        if ( const auto v = start.parameters.find( described[k].name ); v != start.parameters.end() )
        {
            out[k] = v->second;
        }
    }
    return out;
}

} // namespace detail::plan_run_impl

// The plan of a description (spec 0021 increment 3), its products written.
[[nodiscard]] std::expected< PlanResult, PlanFailure > plan_staged(
    const PlanDescription& d, const PlanOptions& options = {} );

// The name of the error document in the products' directory.
inline constexpr std::string_view plan_error_document_name = "error.json";

// A plan file read and planned; a failure leaves error.json in the products' directory (spec 0018 increment 4) and
// removes a plan document left there by an earlier plan, a success removes an earlier error.json.
[[nodiscard]] std::expected< PlanResult, PlanFailure > plan_file_reporting(
    const std::filesystem::path& file, const std::optional< std::filesystem::path >& products_directory = {} );

} // namespace lunorbit::estimation
