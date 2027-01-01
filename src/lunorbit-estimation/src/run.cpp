// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Compiled once (ADR-0033): the definitions declared in lunorbit/estimation/host/run.hpp.
#include "lunorbit/estimation/host/run.hpp"

namespace lunorbit::estimation
{

std::expected< RunResult, RunFailure > run_staged( const RunDescription& d, const RunOptions& options )
{
    using namespace detail::run_impl;
    const auto clock = std::chrono::steady_clock::now();
    RunResult out;
    RunDocument& doc = out.document;
    doc.engine_version = LUNORBIT_VERSION;
    doc.name = d.name;
    if ( !options.run_file.empty() )
    {
        auto r = input( "run", options.run_file, {} );
        if ( !r )
        {
            return failed( RunStage::Description, r.error() );
        }
        doc.inputs.push_back( std::move( *r ) );
    }
    auto p = prepare( d, options.base_directory, doc.inputs );
    if ( !p )
    {
        return std::unexpected{ std::move( p.error() ) };
    }
    out.model = std::move( p->model );
    const Integrator integrator = integrator_of( d.settings.integrator );
    const OdProblem problem{ .model = out.model.get(),
                             .t0 = p->t0,
                             .t1 = p->t1,
                             .boundaries = p->boundaries,
                             .x0 = p->x0,
                             .x0_sigma = d.x0_sigma ? state_of( *d.x0_sigma ) : Vec6d::Zero(),
                             .x0_covariance = p->x0_covariance,
                             .estimated = p->estimated,
                             .fixes = p->fixes,
                             .antenna = p->antenna,
                             .manoeuvres = p->manoeuvres,
                             .burns = p->burns };
    const OdSettings settings{ .integrator = integrator,
                               .max_iterations = d.settings.max_iterations,
                               .epsilon = d.settings.epsilon,
                               .use_velocities = d.fixes.use_velocities,
                               .edit = d.settings.edit,
                               .edit_iterations = d.settings.edit_iterations,
                               .edit_cap = d.settings.edit_cap };
    auto od = estimate( problem, settings );
    if ( !od )
    {
        Error e = od.error();
        if ( e.path.empty() )
        {
            e.path = "estimated";
        }
        return failed( RunStage::Estimation, std::move( e ) );
    }
    out.od = std::make_unique< OdResult >( std::move( *od ) );
    auto prediction = predict_of(
        d.prediction, *out.model, *out.od, d.arc.end, integrator,
        { .impulses = p->planned,
          .impulse_index = p->planned_index,
          .burns = p->planned_burns,
          .burn_index = p->planned_burn_index } );
    if ( !prediction )
    {
        return failed( RunStage::Prediction, prediction.error() );
    }
    // Constructed in place: the move assignment of a Prediction (its arc holds a std::variant) is one clang-tidy
    // counts as a function that must not throw.
    if ( prediction->has_value() )
    {
        out.prediction.emplace( std::move( **prediction ) );
    }
    fill_document( d, *p, out );
    if ( auto r = write_products( d, options, *p, out ); !r )
    {
        return failed( RunStage::Products, r.error() );
    }
    doc.created = time_frames::format_time_tag( utc_now(), 0 ) + " UTC";
    doc.seconds = std::chrono::duration< double >( std::chrono::steady_clock::now() - clock ).count();
    if ( auto r = write_text( doc.products.result, write_result( doc ) ); !r )
    {
        return failed( RunStage::Products, r.error() );
    }
    return out;
}

std::expected< RunResult, Error > run( const RunDescription& d, const RunOptions& options )
{
    auto result = run_staged( d, options );
    if ( !result )
    {
        return std::unexpected{ std::move( result.error().error ) };
    }
    return std::move( *result );
}

std::expected< RunResult, Error > run_file(
    const std::filesystem::path& file, const std::optional< std::filesystem::path >& products_directory )
{
    std::optional< RunDescription > description;
    auto result = detail::run_impl::run_file_staged( file, products_directory, description );
    if ( !result )
    {
        return std::unexpected{ std::move( result.error().error ) };
    }
    return std::move( *result );
}

std::expected< RunResult, RunFailure > run_file_reporting(
    const std::filesystem::path& file, const std::optional< std::filesystem::path >& products_directory )
{
    using namespace detail::run_impl;
    std::optional< RunDescription > description;
    auto result = run_file_staged( file, products_directory, description );
    const std::filesystem::path directory =
        products_directory_of( file, products_directory, description ? &*description : nullptr );
    const std::filesystem::path document = directory / error_document_name;
    std::error_code ec;
    if ( result )
    {
        std::filesystem::remove( document, ec );
        return result;
    }
    RunFailure& failure = result.error();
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
        std::filesystem::remove( directory / description->products.result, ec );
    }
    std::filesystem::create_directories( directory, ec );
    if ( !ec && write_text( document, write_error( record ) ) )
    {
        failure.document = document;
    }
    return result;
}

} // namespace lunorbit::estimation
