// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Compiled once (ADR-0033): the definitions declared in lunorbit/estimation/host/plan_run.hpp.
#include "lunorbit/estimation/host/plan_run.hpp"

namespace lunorbit::estimation
{

std::expected< PlanResult, PlanFailure > plan_staged( const PlanDescription& d, const PlanOptions& options )
{
    namespace impl = detail::plan_run_impl;
    using impl::failed;
    const auto clock = std::chrono::steady_clock::now();
    PlanResult out;
    PlanDocument& doc = out.document;
    doc = PlanDocument{
        .engine_version = LUNORBIT_VERSION, .name = d.name, .strategy = d.strategy, .elements = d.elements
    };
    if ( !options.plan_file.empty() )
    {
        auto r = detail::run_impl::input( "plan", options.plan_file, {} );
        if ( !r )
        {
            return failed( PlanStage::Description, r.error() );
        }
        doc.inputs.push_back( std::move( *r ) );
    }
    if ( const auto e = impl::description_error( d ) )
    {
        return failed( PlanStage::Description, *e );
    }
    const PlanPredictionDescription prediction = d.prediction.value_or( PlanPredictionDescription{} );
    const auto duration = detail::run_impl::duration( prediction.duration, "prediction.duration" );
    if ( !duration )
    {
        return failed( PlanStage::Description, duration.error() );
    }
    // The model, its span from the window and the prediction.
    const Tdb t_start = tdb_of( d.window.start );
    const std::filesystem::path model_file = detail::run_impl::resolve( d.model, options.base_directory );
    const Tdb span_end =
        std::max( tdb_of( d.window.end ), t_start + *duration ) + time_frames::Duration::from_days( 1 );
    std::optional< problem::FiniteThruster > thruster; // spec 0027 increment 4
    auto loaded = detail::run_impl::load(
        model_file, { .start = t_start - time_frames::Duration::from_days( 2 ), .end = span_end },
        [&]( dynamics::ModelDescription& m ) { return impl::finite_thruster( d, m, thruster ); } );
    if ( !loaded )
    {
        return failed( PlanStage::Model, loaded.error() );
    }
    const dynamics::Model& model = *loaded->model;
    std::ranges::move( loaded->inputs, std::back_inserter( doc.inputs ) );
    const auto body = impl::central_body( model, model_file.parent_path() );
    if ( !body || ( d.elements == "analytical" && !( body->field.j2 > 0.0 ) ) )
    {
        return failed(
            PlanStage::Model, body ? impl::error(
                                         "elements", "the analytical mean elements need the "
                                                     "model's J2 (a zonal_j2 or "
                                                     "spherical_harmonics force)" )
                                   : body.error() );
    }
    // The start, the solution, the uncertainty.
    auto start = impl::start_of( d, options.base_directory, doc.inputs );
    if ( !start )
    {
        return failed( PlanStage::Start, start.error() );
    }
    doc.start = PlanStartRecord{ .epoch = d.window.start,
                                 .previous = d.start.previous.has_value(),
                                 .covariance = start->has_covariance,
                                 .parameters = d.start.parameters };
    problem::PlanSetup setup = impl::setup_of( d, model, *body, *start );
    if ( thruster )
    {
        setup.mass = detail::run_impl::prior_mass( model ); // the spacecraft's, at the plan's start
    }
    const auto solution = impl::solve_plan( d, setup, impl::parameter_values( model, *start ), thruster );
    if ( !solution )
    {
        return failed( PlanStage::Plan, solution.error() );
    }
    const auto sources = impl::sources_of( prediction, *start, model.description().parameters );
    if ( !sources )
    {
        return failed( PlanStage::Description, sources.error() );
    }
    const auto sigma = problem::plan_uncertainty( solution->setup, solution->z, *sources );
    if ( !sigma )
    {
        return failed( PlanStage::Plan, sigma.error() );
    }
    impl::record( doc, *solution, *sigma );
    // The products: the plan document, and the orbit with the burns as an OEM.
    out.directory = detail::run_impl::resolve(
        options.products_directory.value_or( d.products.directory ), options.base_directory );
    std::error_code ec;
    std::filesystem::create_directories( out.directory, ec );
    if ( ec )
    {
        return failed( PlanStage::Products, impl::error( "products.directory", ec.message() ) );
    }
    if ( d.products.oem.has_value() )
    {
        const auto file = impl::write_plan_oem(
            d.products.oem.value(), model, *start, *solution, prediction, *sources, *duration, out.directory,
            d.finite ? d.finite->thruster : std::string{} );
        if ( !file )
        {
            return std::unexpected{ file.error() };
        }
        doc.products.oem = *file;
    }
    doc.products.plan = out.directory / d.products.plan;
    doc.created = time_frames::format_time_tag( utc_now(), 0 ) + " UTC";
    doc.seconds = std::chrono::duration< double >( std::chrono::steady_clock::now() - clock ).count();
    if ( auto r = detail::run_impl::write_text( doc.products.plan, write_plan_result( doc ) ); !r )
    {
        return failed( PlanStage::Products, r.error() );
    }
    return out;
}

std::expected< PlanResult, PlanFailure > plan_file_reporting(
    const std::filesystem::path& file, const std::optional< std::filesystem::path >& products_directory )
{
    using detail::plan_run_impl::failed;
    std::optional< PlanDescription > description;
    config::ReadContext context{ .file = file.string() };
    std::expected< PlanResult, PlanFailure > result = [&]() -> std::expected< PlanResult, PlanFailure >
    {
        const auto text = config::read_file( file );
        if ( !text )
        {
            return failed( PlanStage::Description, text.error() );
        }
        auto read = read_plan( *text, context );
        if ( !read )
        {
            return failed( PlanStage::Description, read.error() );
        }
        description = std::move( *read );
        auto planned = plan_staged(
            *description,
            { .base_directory = file.parent_path(), .plan_file = file, .products_directory = products_directory } );
        if ( !planned )
        {
            planned.error().error = context.locate( planned.error().error );
        }
        return planned;
    }();
    std::filesystem::path chosen{ "." };
    if ( products_directory )
    {
        chosen = *products_directory;
    }
    else if ( description && !description->products.directory.empty() )
    {
        chosen = description->products.directory;
    }
    const std::filesystem::path directory = detail::run_impl::resolve( chosen, file.parent_path() );
    const std::filesystem::path document = directory / plan_error_document_name;
    std::error_code ec;
    if ( result )
    {
        std::filesystem::remove( document, ec );
        return result;
    }
    PlanFailure& failure = result.error();
    const RunErrorDocument record{ .engine_version = LUNORBIT_VERSION,
                                   .name = description ? description->name : std::string{},
                                   .created = time_frames::format_time_tag( utc_now(), 0 ) + " UTC",
                                   .stage = std::string{ to_string( failure.stage ) },
                                   .component = failure.error.component,
                                   .message = failure.error.message,
                                   .path = failure.error.path,
                                   .source = failure.error.source,
                                   .text = std::format( "{}", failure.error ) };
    if ( description )
    {
        std::filesystem::remove( directory / description->products.plan, ec );
    }
    std::filesystem::create_directories( directory, ec );
    if ( !ec && detail::run_impl::write_text( document, write_error( record ) ) )
    {
        failure.document = document;
    }
    return result;
}

} // namespace lunorbit::estimation
