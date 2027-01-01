// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Compiled once (ADR-0033): the definitions declared in lunorbit/products/host/ephemeris_run.hpp.
#include "lunorbit/products/host/ephemeris_run.hpp"

namespace lunorbit::products
{

std::expected< EphemerisResult, EphemerisFailure > ephemeris_staged(
    const EphemerisDescription& d, const EphemerisOptions& options )
{
    namespace impl = detail::ephemeris_run_impl;
    namespace run_impl = lunorbit::estimation::detail::run_impl;
    using impl::failed;
    const auto clock = std::chrono::steady_clock::now();
    EphemerisResult out;
    EphemerisDocument& doc = out.document;
    doc = EphemerisDocument{ .engine_version = LUNORBIT_VERSION, .name = d.name };
    if ( !options.description_file.empty() )
    {
        auto r = run_impl::input( "ephemeris", options.description_file, {} );
        if ( !r )
        {
            return failed( EphemerisStage::Description, r.error() );
        }
        doc.inputs.push_back( std::move( *r ) );
    }
    if ( const auto e = impl::description_error( d ) )
    {
        return failed( EphemerisStage::Description, *e );
    }
    out.directory =
        run_impl::resolve( options.products_directory.value_or( d.products.directory ), options.base_directory );
    std::error_code ec;
    std::filesystem::create_directories( out.directory, ec );
    if ( ec )
    {
        return failed( EphemerisStage::Products, impl::error( "products.directory", ec.message() ) );
    }
    const auto source = impl::source_of( d, options.base_directory, doc );
    if ( !source )
    {
        return std::unexpected{ source.error() };
    }
    const std::optional< time_frames::EarthOrientationTable > view =
        source->table ? std::optional{ source->table->view() } : std::nullopt;
    const time_frames::EarthOrientationTable* table = view ? &*view : nullptr;
    const time_frames::DateTime now = estimation::utc_now();
    if ( d.oem )
    {
        const auto converted = impl::written_of( d, *source, impl::settings_of( *d.oem, d, now ), table );
        if ( !converted )
        {
            return failed( EphemerisStage::Conversion, impl::error( "oem", converted.error().message ) );
        }
        doc.oem = impl::record_of( *converted, d.oem->step );
        doc.products.oem = out.directory / d.products.oem;
        if ( auto r = time_frames::write_oem( doc.products.oem, converted->oem ); !r )
        {
            return failed( EphemerisStage::Products, impl::error( "products.oem", r.error().message ) );
        }
    }
    if ( d.opm )
    {
        const auto opm = opm_of( source->oems.front(), impl::settings_of( *d.opm, d, now ), table );
        if ( !opm )
        {
            return failed( EphemerisStage::Conversion, impl::error( "opm", opm.error().message ) );
        }
        doc.opm = OpmRecord{ .epoch = impl::utc_of( opm->epoch, opm->time_system ),
                             .frame = opm->ref_frame,
                             .elements = opm->keplerian.has_value(),
                             .covariance = opm->covariance.has_value(),
                             .manoeuvres = static_cast< std::int32_t >( opm->manoeuvres.size() ) };
        doc.products.opm = out.directory / d.products.opm;
        if ( auto r = run_impl::write_text( doc.products.opm, format_opm( *opm ) ); !r )
        {
            return failed( EphemerisStage::Products, r.error() );
        }
    }
    doc.products.document = out.directory / d.products.document;
    doc.created = time_frames::format_time_tag( now, 0 ) + " UTC";
    doc.seconds = std::chrono::duration< double >( std::chrono::steady_clock::now() - clock ).count();
    if ( auto r = run_impl::write_text( doc.products.document, write_ephemeris_result( doc ) ); !r )
    {
        return failed( EphemerisStage::Products, r.error() );
    }
    return out;
}

std::expected< EphemerisResult, EphemerisFailure > ephemeris_file_reporting(
    const std::filesystem::path& file, const std::optional< std::filesystem::path >& products_directory )
{
    namespace run_impl = lunorbit::estimation::detail::run_impl;
    using detail::ephemeris_run_impl::failed;
    std::optional< EphemerisDescription > description;
    config::ReadContext context{ .file = file.string() };
    std::expected< EphemerisResult, EphemerisFailure > result =
        [&]() -> std::expected< EphemerisResult, EphemerisFailure >
    {
        const auto text = config::read_file( file );
        if ( !text )
        {
            return failed( EphemerisStage::Description, text.error() );
        }
        auto read = read_ephemeris( *text, context );
        if ( !read )
        {
            return failed( EphemerisStage::Description, read.error() );
        }
        description = std::move( *read );
        auto ran = ephemeris_staged(
            *description, { .base_directory = file.parent_path(),
                            .description_file = file,
                            .products_directory = products_directory } );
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
    const std::filesystem::path document = directory / ephemeris_error_document_name;
    std::error_code ec;
    if ( result )
    {
        std::filesystem::remove( document, ec );
        return result;
    }
    EphemerisFailure& failure = result.error();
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
        std::filesystem::remove( directory / description->products.document, ec );
    }
    std::filesystem::create_directories( directory, ec );
    if ( !ec && run_impl::write_text( document, estimation::write_error( record ) ) )
    {
        failure.document = document;
    }
    return result;
}

} // namespace lunorbit::products
