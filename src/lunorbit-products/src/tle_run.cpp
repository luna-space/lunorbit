// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Compiled once (ADR-0033): the definitions declared in lunorbit/products/host/tle_run.hpp.
#include "lunorbit/products/host/tle_run.hpp"

namespace lunorbit::products
{

std::expected< TleResult, TleFailure > tle_staged( const TleDescription& d, const TleOptions& options )
{
    namespace impl = detail::tle_run_impl;
    namespace run_impl = lunorbit::estimation::detail::run_impl;
    using impl::failed;
    const auto clock = std::chrono::steady_clock::now();
    TleResult out;
    TleDocument& doc = out.document;
    doc = TleDocument{ .engine_version = LUNORBIT_VERSION, .name = d.name };
    if ( !options.description_file.empty() )
    {
        auto r = run_impl::input( "tle", options.description_file, {} );
        if ( !r )
        {
            return failed( TleStage::Description, r.error() );
        }
        doc.inputs.push_back( std::move( *r ) );
    }
    if ( const auto e = impl::description_error( d ) )
    {
        return failed( TleStage::Description, *e );
    }
    const auto ids = impl::designators_of( d.object.international_designator ).value_or( impl::Designators{} );
    out.directory =
        run_impl::resolve( options.products_directory.value_or( d.products.directory ), options.base_directory );
    std::error_code ec;
    std::filesystem::create_directories( out.directory, ec );
    if ( ec )
    {
        return failed( TleStage::Products, impl::error( "products.directory", ec.message() ) );
    }
    auto source = impl::source_of( d, options.base_directory, out.directory, doc.inputs );
    if ( !source )
    {
        return std::unexpected{ source.error() };
    }
    doc.orbit = source->record;
    const auto orbit = Orbit::of( source->oem, source->table.view() );
    if ( !orbit )
    {
        return failed( TleStage::Orbit, impl::error( "orbit", orbit.error().message ) );
    }
    // The fit.
    TleFitSettings settings{ .step = seconds_of( d.fit.step ),
                             .estimate_bstar = d.fit.bstar == "estimated",
                             .bstar = d.fit.bstar_value };
    if ( d.fit.epoch )
    {
        settings.epoch = estimation::tdb_of( *d.fit.epoch );
    }
    if ( d.orbit.start )
    {
        settings.start = estimation::tdb_of( *d.orbit.start );
    }
    if ( d.orbit.end )
    {
        settings.end = estimation::tdb_of( *d.orbit.end );
    }
    const auto fit = fit_sgp4( *orbit, source->table.view(), settings );
    if ( !fit )
    {
        return failed( TleStage::Fit, impl::error( "fit", fit.error().message ) );
    }
    const auto epoch = detail::tle_fit_impl::tle_epoch_near( fit->epoch );
    const auto epoch_text = epoch ? tle_epoch_text( epoch->year, epoch->day ) : std::unexpected{ epoch.error() };
    if ( !epoch_text )
    {
        return failed( TleStage::Fit, epoch_text.error() );
    }
    // The TLE and the OMM.
    const Tle tle = tle_of(
        fit->elements, epoch->year, epoch->day,
        Tle{ .name = d.object.name,
             .catalog = d.object.norad_id,
             .classification = d.object.classification.front(),
             .international_designator = ids.tle,
             .element_set = d.object.element_set,
             .revolution = d.object.revolution } );
    const std::string span = std::format(
        "{} to {}", detail::passes_run_impl::utc_text( fit->start ), detail::passes_run_impl::utc_text( fit->end ) );
    const Omm omm{ .version = d.products.omm_version,
                   .creation_date = time_frames::format_time_tag( estimation::utc_now(), 0 ),
                   .originator = d.products.originator,
                   .object_id = ids.omm,
                   .comments = { std::format(
                                     "SGP4 elements fitted by {} {} to {} over {}", product_name, LUNORBIT_VERSION,
                                     source->label, span ),
                                 std::format(
                                     "Position error against it: RMS {:.1f} m, largest {:.1f} m; as a TLE's "
                                     "columns round them: RMS {:.1f} m, largest {:.1f} m",
                                     fit->fitted.rms * 1e3, fit->fitted.largest * 1e3, fit->rounded.rms * 1e3,
                                     fit->rounded.largest * 1e3 ) },
                   .epoch = *epoch_text,
                   .tle = tle };
    const std::string three = format_tle( tle );
    doc.products = TleProductsRecord{ .document = out.directory / d.products.document,
                                      .tle = out.directory / d.products.tle,
                                      .omm = out.directory / d.products.omm,
                                      .oem = source->written };
    for ( const auto& [path, text] :
          { std::pair{ doc.products.tle, three }, std::pair{ doc.products.omm, format_omm( omm ) } } )
    {
        if ( auto r = run_impl::write_text( path, text ); !r )
        {
            return failed( TleStage::Products, r.error() );
        }
    }
    // The document.
    for ( std::size_t at = 0; at < three.size(); )
    {
        const std::size_t end = three.find( '\n', at );
        doc.tle.push_back( three.substr( at, end - at ) );
        at = end + 1;
    }
    doc.elements = TleElementsRecord{ .epoch = *epoch_text + " UTC",
                                      .mean_motion = tle.mean_motion,
                                      .eccentricity = tle.eccentricity,
                                      .inclination = tle.inclination,
                                      .node = tle.node,
                                      .argument_of_perigee = tle.argument_of_perigee,
                                      .mean_anomaly = tle.mean_anomaly,
                                      .bstar = tle.bstar };
    doc.fit = TleFitRecord{ .start = detail::passes_run_impl::utc_text( fit->start ),
                            .end = detail::passes_run_impl::utc_text( fit->end ),
                            .samples = static_cast< std::int32_t >( fit->samples ),
                            .iterations = fit->iterations,
                            .converged = fit->converged,
                            .cut = fit->cut,
                            .bstar = d.fit.bstar,
                            .fitted = impl::errors_record( fit->fitted ),
                            .rounded = impl::errors_record( fit->rounded ) };
    doc.created = time_frames::format_time_tag( estimation::utc_now(), 0 ) + " UTC";
    doc.seconds = std::chrono::duration< double >( std::chrono::steady_clock::now() - clock ).count();
    if ( auto r = run_impl::write_text( doc.products.document, write_tle_result( doc ) ); !r )
    {
        return failed( TleStage::Products, r.error() );
    }
    return out;
}

std::expected< TleResult, TleFailure > tle_file_reporting(
    const std::filesystem::path& file, const std::optional< std::filesystem::path >& products_directory )
{
    namespace run_impl = lunorbit::estimation::detail::run_impl;
    using detail::tle_run_impl::failed;
    std::optional< TleDescription > description;
    config::ReadContext context{ .file = file.string() };
    std::expected< TleResult, TleFailure > result = [&]() -> std::expected< TleResult, TleFailure >
    {
        const auto text = config::read_file( file );
        if ( !text )
        {
            return failed( TleStage::Description, text.error() );
        }
        auto read = read_tle_description( *text, context );
        if ( !read )
        {
            return failed( TleStage::Description, read.error() );
        }
        description = std::move( *read );
        auto ran = tle_staged(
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
    const std::filesystem::path document = directory / tle_error_document_name;
    std::error_code ec;
    if ( result )
    {
        std::filesystem::remove( document, ec );
        return result;
    }
    TleFailure& failure = result.error();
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
