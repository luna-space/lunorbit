// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Compiled once (ADR-0033): the definitions declared in lunorbit/products/host/events_run.hpp.
#include "lunorbit/products/host/events_run.hpp"

namespace lunorbit::products
{

std::expected< EventsResult, EventsFailure > events_staged( const EventsDescription& d, const EventsOptions& options )
{
    namespace impl = detail::events_run_impl;
    namespace run_impl = lunorbit::estimation::detail::run_impl;
    using impl::failed;
    const auto clock = std::chrono::steady_clock::now();
    EventsResult out;
    EventsDocument& doc = out.document;
    doc = EventsDocument{ .engine_version = LUNORBIT_VERSION, .name = d.name, .step = d.step };
    if ( !options.events_file.empty() )
    {
        auto r = run_impl::input( "events", options.events_file, {} );
        if ( !r )
        {
            return failed( EventsStage::Description, r.error() );
        }
        doc.inputs.push_back( std::move( *r ) );
    }
    if ( const auto e = impl::description_error( d ) )
    {
        return failed( EventsStage::Description, *e );
    }
    out.directory =
        run_impl::resolve( options.products_directory.value_or( d.products.directory ), options.base_directory );
    std::error_code ec;
    std::filesystem::create_directories( out.directory, ec );
    if ( ec )
    {
        return failed( EventsStage::Products, impl::error( "products.directory", ec.message() ) );
    }
    // The orbit and the Sun.
    auto source = impl::source_of( d, options.base_directory, out.directory, doc.inputs );
    if ( !source )
    {
        return std::unexpected{ source.error() };
    }
    const auto orbit = Orbit::of( source->oem, impl::table_of( *source ) );
    if ( !orbit )
    {
        return failed( EventsStage::Orbit, impl::error( "orbit", orbit.error().message ) );
    }
    doc.orbit = PassesOrbitRecord{ .source = source->kind,
                                   .start = impl::utc_text( orbit->segments().front().start ),
                                   .end = impl::utc_text( orbit->segments().back().stop ),
                                   .segments = static_cast< std::int32_t >( orbit->segments().size() ),
                                   .position_sigma_end = source->sigma_end };
    doc.products.oem = source->written;
    // The events.
    EventSettings settings{ .step = seconds_of( d.step ), .first_orbit = d.first_orbit };
    if ( d.window )
    {
        settings.start = estimation::tdb_of( d.window->start );
        settings.end = estimation::tdb_of( d.window->end );
    }
    const auto events = find_orbit_events( *orbit, source->kernels, settings );
    if ( !events )
    {
        return failed( EventsStage::Events, impl::error( "", events.error().message ) );
    }
    for ( const Eclipse& e : events->eclipses )
    {
        doc.eclipses.push_back( impl::record_of( e ) );
    }
    for ( const Node& n : events->nodes )
    {
        doc.nodes.push_back(
            NodeRecord{ .epoch = impl::utc_text( n.epoch ),
                        .ascending = n.ascending,
                        .longitude = n.longitude,
                        .local_solar_time = n.local_solar_time,
                        .beta = n.beta,
                        .orbit = n.orbit } );
    }
    for ( const Revolution& r : events->orbits )
    {
        doc.orbits.push_back(
            RevolutionRecord{ .number = r.number,
                              .start = impl::utc_text( r.start ),
                              .end = impl::utc_text( r.end ),
                              .period = r.period,
                              .eclipse = r.eclipse,
                              .umbra = r.umbra,
                              .sunlit_share = r.sunlit_share,
                              .beta = r.beta } );
    }
    // The products: the ground track, the events document.
    if ( d.ground_track )
    {
        const auto track =
            ground_track( *orbit, source->kernels, seconds_of( d.ground_track->step ), settings.start, settings.end );
        if ( !track )
        {
            return failed( EventsStage::Events, impl::error( "ground_track", track.error().message ) );
        }
        doc.ground_points = static_cast< std::int32_t >( track->size() );
        doc.products.ground_track = out.directory / d.products.ground_track;
        if ( auto r = run_impl::write_text( doc.products.ground_track, impl::ground_track_table( *track ) ); !r )
        {
            return failed( EventsStage::Products, r.error() );
        }
    }
    doc.products.events = out.directory / d.products.events;
    doc.created = time_frames::format_time_tag( estimation::utc_now(), 0 ) + " UTC";
    doc.seconds = std::chrono::duration< double >( std::chrono::steady_clock::now() - clock ).count();
    if ( auto r = run_impl::write_text( doc.products.events, write_events_result( doc ) ); !r )
    {
        return failed( EventsStage::Products, r.error() );
    }
    return out;
}

std::expected< EventsResult, EventsFailure > events_file_reporting(
    const std::filesystem::path& file, const std::optional< std::filesystem::path >& products_directory )
{
    namespace run_impl = lunorbit::estimation::detail::run_impl;
    using detail::events_run_impl::failed;
    std::optional< EventsDescription > description;
    config::ReadContext context{ .file = file.string() };
    std::expected< EventsResult, EventsFailure > result = [&]() -> std::expected< EventsResult, EventsFailure >
    {
        const auto text = config::read_file( file );
        if ( !text )
        {
            return failed( EventsStage::Description, text.error() );
        }
        auto read = read_events( *text, context );
        if ( !read )
        {
            return failed( EventsStage::Description, read.error() );
        }
        description = std::move( *read );
        auto ran = events_staged(
            *description,
            { .base_directory = file.parent_path(), .events_file = file, .products_directory = products_directory } );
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
    const std::filesystem::path document = directory / events_error_document_name;
    std::error_code ec;
    if ( result )
    {
        std::filesystem::remove( document, ec );
        return result;
    }
    EventsFailure& failure = result.error();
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
        std::filesystem::remove( directory / description->products.events, ec );
    }
    std::filesystem::create_directories( directory, ec );
    if ( !ec && run_impl::write_text( document, estimation::write_error( record ) ) )
    {
        failure.document = document;
    }
    return result;
}

} // namespace lunorbit::products
