// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Compiled once (ADR-0033): the definitions declared in lunorbit/products/host/passes_run.hpp.
#include "lunorbit/products/host/passes_run.hpp"

namespace lunorbit::products
{

std::expected< PassesResult, PassesFailure > passes_staged( const PassesDescription& d, const PassesOptions& options )
{
    namespace impl = detail::passes_run_impl;
    namespace run_impl = lunorbit::estimation::detail::run_impl;
    using impl::failed;
    const auto clock = std::chrono::steady_clock::now();
    PassesResult out;
    PassesDocument& doc = out.document;
    // Member by member in place: a temporary assigned whole leaves GCC 16 -O3 seeing its strings uninitialised
    // (-Wmaybe-uninitialized, the release preset).
    doc.engine_version = LUNORBIT_VERSION;
    doc.name = d.name;
    doc.light_time = d.light_time;
    doc.step = d.step;
    if ( !options.passes_file.empty() )
    {
        auto r = run_impl::input( "passes", options.passes_file, {} );
        if ( !r )
        {
            return failed( PassesStage::Description, r.error() );
        }
        doc.inputs.push_back( std::move( *r ) );
    }
    if ( const auto e = impl::description_error( d ) )
    {
        return failed( PassesStage::Description, *e );
    }
    const auto stations = impl::stations_of( d );
    if ( !stations )
    {
        return failed( PassesStage::Description, stations.error() );
    }
    out.directory =
        run_impl::resolve( options.products_directory.value_or( d.products.directory ), options.base_directory );
    std::error_code ec;
    std::filesystem::create_directories( out.directory, ec );
    if ( ec )
    {
        return failed( PassesStage::Products, impl::error( "products.directory", ec.message() ) );
    }
    // The orbit.
    auto source = d.orbit.ephemeris ? impl::from_ephemeris( d, options.base_directory, doc.inputs )
                                    : impl::from_prediction( d, options.base_directory, out.directory, doc.inputs );
    if ( !source )
    {
        return std::unexpected{ source.error() };
    }
    const auto orbit = Orbit::of( source->oem, impl::table_of( *source ) );
    if ( !orbit )
    {
        return failed( PassesStage::Orbit, impl::error( "orbit", orbit.error().message ) );
    }
    doc.orbit = PassesOrbitRecord{ .source = source->kind,
                                   .start = impl::utc_text( orbit->segments().front().start ),
                                   .end = impl::utc_text( orbit->segments().back().stop ),
                                   .segments = static_cast< std::int32_t >( orbit->segments().size() ),
                                   .position_sigma_end = source->sigma_end };
    doc.products.oem = source->written;
    // The passes.
    const LightTime light_time = light_time_of( d.light_time ).value_or( LightTime::None );
    PassSettings settings{ .step = seconds_of( d.step ), .light_time = light_time };
    if ( d.window )
    {
        settings.start = estimation::tdb_of( d.window->start );
        settings.end = estimation::tdb_of( d.window->end );
    }
    std::vector< std::vector< Pass > > all;
    for ( std::size_t i = 0; i < stations->size(); ++i )
    {
        auto passes = find_passes( *orbit, ( *stations )[i], settings );
        if ( !passes )
        {
            return failed(
                PassesStage::Passes, impl::error( std::format( "stations[{}]", i ), passes.error().message ) );
        }
        StationPassesRecord record{ .name = ( *stations )[i].name };
        for ( const Pass& p : *passes )
        {
            record.passes.push_back( impl::record_of( p ) );
        }
        doc.stations.push_back( std::move( record ) );
        all.push_back( std::move( *passes ) );
    }
    // The products: the pointing table, the passes document.
    if ( d.pointing )
    {
        const auto table = impl::pointing_table( *orbit, *stations, all, d, light_time );
        if ( !table )
        {
            return failed( PassesStage::Passes, impl::error( "pointing", table.error().message ) );
        }
        doc.products.pointing = out.directory / d.products.pointing;
        if ( auto r = run_impl::write_text( doc.products.pointing, *table ); !r )
        {
            return failed( PassesStage::Products, r.error() );
        }
    }
    doc.products.passes = out.directory / d.products.passes;
    doc.created = time_frames::format_time_tag( estimation::utc_now(), 0 ) + " UTC";
    doc.seconds = std::chrono::duration< double >( std::chrono::steady_clock::now() - clock ).count();
    if ( auto r = run_impl::write_text( doc.products.passes, write_passes_result( doc ) ); !r )
    {
        return failed( PassesStage::Products, r.error() );
    }
    return out;
}

std::expected< PassesResult, PassesFailure > passes_file_reporting(
    const std::filesystem::path& file, const std::optional< std::filesystem::path >& products_directory )
{
    namespace run_impl = lunorbit::estimation::detail::run_impl;
    using detail::passes_run_impl::failed;
    std::optional< PassesDescription > description;
    config::ReadContext context{ .file = file.string() };
    std::expected< PassesResult, PassesFailure > result = [&]() -> std::expected< PassesResult, PassesFailure >
    {
        const auto text = config::read_file( file );
        if ( !text )
        {
            return failed( PassesStage::Description, text.error() );
        }
        auto read = read_passes( *text, context );
        if ( !read )
        {
            return failed( PassesStage::Description, read.error() );
        }
        description = std::move( *read );
        auto ran = passes_staged(
            *description,
            { .base_directory = file.parent_path(), .passes_file = file, .products_directory = products_directory } );
        if ( !ran )
        {
            ran.error().error = context.locate( ran.error().error );
        }
        return ran;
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
    const std::filesystem::path directory = run_impl::resolve( chosen, file.parent_path() );
    const std::filesystem::path document = directory / passes_error_document_name;
    std::error_code ec;
    if ( result )
    {
        std::filesystem::remove( document, ec );
        return result;
    }
    PassesFailure& failure = result.error();
    const estimation::RunErrorDocument record{ .engine_version = LUNORBIT_VERSION,
                                               .name = description ? description->name : std::string{},
                                               .created =
                                                   time_frames::format_time_tag( estimation::utc_now(), 0 ) + " UTC",
                                               .stage = std::string{ to_string( failure.stage ) },
                                               .component = failure.error.component,
                                               .message = failure.error.message,
                                               .path = failure.error.path,
                                               .source = failure.error.source,
                                               .text = std::format( "{}", failure.error ) };
    if ( description )
    {
        std::filesystem::remove( directory / description->products.passes, ec );
    }
    std::filesystem::create_directories( directory, ec );
    if ( !ec && run_impl::write_text( document, estimation::write_error( record ) ) )
    {
        failure.document = document;
    }
    return result;
}

} // namespace lunorbit::products
