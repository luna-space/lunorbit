// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The events of a description (spec 0024, "The file contract"): the orbit from an ephemeris or continued from a
// run's prediction (as the passes', spec 0022), the Sun from the SPK ephemerides, the events found, the events
// document and the ground track written. A failure names its stage and, from a file, leaves the error document of
// spec 0018 increment 4 (its stage: description, model, orbit, prediction, events or products).
#include <chrono>
#include <cstdint>
#include <expected>
#include <filesystem>
#include <format>
#include <memory>
#include <numbers>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "lunorbit/estimation/host/run.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/products/host/events.hpp"
#include "lunorbit/products/host/events_config.hpp"
#include "lunorbit/products/host/orbit.hpp"
#include "lunorbit/products/host/passes_run.hpp"
#include "lunorbit/time_frames/host/oem.hpp"
#include "lunorbit/time_frames/host/spk_kernels.hpp"

namespace lunorbit::products
{

enum class EventsStage : std::uint8_t
{
    Description,
    Model,
    Orbit,
    Prediction,
    Events,
    Products,
};

[[nodiscard]] constexpr std::string_view to_string( EventsStage s ) noexcept
{
    switch ( s )
    {
    case EventsStage::Description:
        return "description";
    case EventsStage::Model:
        return "model";
    case EventsStage::Orbit:
        return "orbit";
    case EventsStage::Prediction:
        return "prediction";
    case EventsStage::Events:
        return "events";
    case EventsStage::Products:
        break;
    }
    return "products";
}

// NOLINTBEGIN(readability-redundant-member-init)
struct EventsFailure
{
    EventsStage stage{ EventsStage::Description };
    Error error{};
    std::filesystem::path document{};
};

struct EventsOptions
{
    std::filesystem::path base_directory{};
    std::filesystem::path events_file{};
    std::optional< std::filesystem::path > products_directory{};
};

// What a run leaves: the document as written and the products' directory.
struct EventsResult
{
    EventsDocument document{};
    std::filesystem::path directory{};
};
// NOLINTEND(readability-redundant-member-init)

namespace detail::events_run_impl
{

namespace run_impl = lunorbit::estimation::detail::run_impl;
using estimation::InputRecord;
using passes_run_impl::utc_text;

[[nodiscard]] inline Error error( std::string path, std::string message )
{
    return Error{ .component = "products.events", .message = std::move( message ), .path = std::move( path ) };
}

[[nodiscard]] inline std::unexpected< EventsFailure > failed( EventsStage stage, Error e )
{
    return std::unexpected{ EventsFailure{ .stage = stage, .error = std::move( e ) } };
}

// A failure of the continued prediction at the events' stages (the same names).
[[nodiscard]] inline std::unexpected< EventsFailure > failed( PassesFailure f )
{
    EventsStage stage = EventsStage::Orbit;
    switch ( f.stage )
    {
    case PassesStage::Description:
        stage = EventsStage::Description;
        break;
    case PassesStage::Model:
        stage = EventsStage::Model;
        break;
    case PassesStage::Prediction:
        stage = EventsStage::Prediction;
        break;
    case PassesStage::Products:
        stage = EventsStage::Products;
        break;
    case PassesStage::Orbit:
    case PassesStage::Passes:
        break;
    }
    return failed( stage, std::move( f.error ) );
}

// The description's own checks.
[[nodiscard]] inline std::optional< Error > description_error( const EventsDescription& d )
{
    const PassesOrbitDescription& o = d.orbit;
    if ( o.ephemeris.has_value() == o.previous.has_value() )
    {
        return error( "orbit", "give either ephemeris or previous" );
    }
    if ( o.previous && !o.model )
    {
        return error( "orbit.model", "a prediction from previous needs the run's model" );
    }
    if ( o.previous && ( !( o.duration > 0.0 ) || !( o.duration <= longest_prediction ) ) )
    {
        return error( "orbit.duration", "more than nothing, at most 7 days" );
    }
    if ( o.ephemeris && d.ephemerides.empty() )
    {
        return error( "ephemerides", "an orbit from an ephemeris needs the SPK files with the Sun and the Earth" );
    }
    if ( o.ephemeris && !d.earth_orientation )
    {
        return error( "earth_orientation", "an orbit from an ephemeris needs the Earth orientation" );
    }
    if ( !( d.step > 0.0 ) )
    {
        return error( "step", "a step is positive" );
    }
    if ( d.ground_track && !( d.ground_track->step > 0.0 ) )
    {
        return error( "ground_track.step", "a step is positive" );
    }
    if ( d.window && !( estimation::tdb_of( d.window->start ) < estimation::tdb_of( d.window->end ) ) )
    {
        return error( "window", "the window must end after it starts" );
    }
    return std::nullopt;
}

// The orbit's OEM and what the events rest on beside it: the Earth orientation and the Sun.
// NOLINTBEGIN(readability-redundant-member-init)
struct Source
{
    time_frames::Oem oem{};
    std::unique_ptr< dynamics::Model > model{};             // the prediction's: its Earth orientation
    std::optional< time_frames::EarthOrientation > table{}; // the description's
    time_frames::SpkKernels kernels{};
    std::optional< double > sigma_end{};
    std::filesystem::path written{};
    std::string kind{};
};
// NOLINTEND(readability-redundant-member-init)

// The description's SPK files, each recorded as an input.
[[nodiscard]] inline std::expected< void, Error > load_ephemerides(
    Source& out, const std::vector< std::filesystem::path >& files, const std::filesystem::path& base,
    std::vector< InputRecord >* inputs )
{
    for ( std::size_t i = 0; i < files.size(); ++i )
    {
        const std::string at = std::format( "ephemerides[{}]", i );
        auto record = run_impl::input( "ephemeris", files[i], base );
        if ( !record )
        {
            return std::unexpected{ error( at, record.error().message ) };
        }
        if ( auto r = out.kernels.load_file( record->path ); !r )
        {
            return std::unexpected{ error( at, r.error().message ) };
        }
        if ( inputs != nullptr )
        {
            inputs->push_back( std::move( *record ) );
        }
    }
    return {};
}

[[nodiscard]] inline std::expected< Source, EventsFailure > source_of(
    const EventsDescription& d, const std::filesystem::path& base, const std::filesystem::path& directory,
    std::vector< InputRecord >& inputs )
{
    Source out;
    Tdb start;
    Tdb end;
    if ( d.orbit.previous )
    {
        auto continued = passes_run_impl::continued_prediction(
            passes_run_impl::ContinuedRequest{ .previous = *d.orbit.previous,
                                               .model = d.orbit.model.value_or( std::filesystem::path{} ),
                                               .duration = d.orbit.duration,
                                               .oem = d.products.oem },
            base, directory, inputs );
        if ( !continued )
        {
            return failed( std::move( continued.error() ) );
        }
        out.oem = std::move( continued->oem );
        out.model = std::move( continued->model );
        out.written = continued->written;
        out.kind = "prediction";
        out.sigma_end = passes_run_impl::sigma_at_end( out.oem );
        start = continued->from;
        end = continued->to;
        if ( d.ephemerides.empty() )
        {
            // The model's own SPK files (recorded with the model): relative to the model's directory.
            const std::filesystem::path model_directory =
                run_impl::resolve( d.orbit.model.value_or( std::filesystem::path{} ), base ).parent_path();
            if ( auto r = load_ephemerides( out, out.model->description().ephemerides, model_directory, nullptr ); !r )
            {
                return failed( EventsStage::Model, r.error() );
            }
        }
    }
    else
    {
        auto record = run_impl::input( "ephemeris_oem", d.orbit.ephemeris.value_or( std::filesystem::path{} ), base );
        if ( !record )
        {
            return failed( EventsStage::Orbit, error( "orbit.ephemeris", record.error().message ) );
        }
        auto oem = time_frames::read_oem( record->path );
        inputs.push_back( std::move( *record ) );
        if ( !oem )
        {
            return failed( EventsStage::Orbit, error( "orbit.ephemeris", oem.error().message ) );
        }
        out.oem = std::move( *oem );
        out.kind = "ephemeris";
        const auto span = passes_run_impl::span_of( out.oem );
        if ( !span )
        {
            return failed( EventsStage::Orbit, span.error() );
        }
        start = span->first;
        end = span->second;
    }
    if ( !d.ephemerides.empty() )
    {
        if ( auto r = load_ephemerides( out, d.ephemerides, base, &inputs ); !r )
        {
            return failed( EventsStage::Orbit, r.error() );
        }
    }
    if ( out.kernels.segments().empty() )
    {
        return failed(
            EventsStage::Description,
            error( "ephemerides", "the run's model names no SPK file: give those with the Sun and the Earth" ) );
    }
    if ( d.earth_orientation )
    {
        auto table = passes_run_impl::earth_orientation_of( *d.earth_orientation, base, start, end, inputs );
        if ( !table )
        {
            return failed( EventsStage::Orbit, table.error() );
        }
        out.table = std::move( *table );
    }
    return out;
}

[[nodiscard]] inline std::optional< time_frames::EarthOrientationTable > table_of( const Source& s )
{
    if ( s.table )
    {
        return s.table->view();
    }
    if ( s.model && s.model->description().earth_orientation )
    {
        return s.model->earth_orientation();
    }
    return std::nullopt;
}

[[nodiscard]] inline std::string text_of( const std::optional< Tdb >& t )
{
    return t ? utc_text( *t ) : std::string{};
}

[[nodiscard]] inline EclipseRecord record_of( const Eclipse& e )
{
    return EclipseRecord{ .penumbra_start = text_of( e.penumbra_start ),
                          .umbra_start = text_of( e.umbra_start ),
                          .umbra_end = text_of( e.umbra_end ),
                          .penumbra_end = text_of( e.penumbra_end ),
                          .start = utc_text( e.start ),
                          .end = utc_text( e.end ),
                          .duration = e.duration,
                          .umbra_duration = e.umbra_duration,
                          .cut_start = e.cut_start,
                          .cut_end = e.cut_end };
}

// Spec 0024, "The file contract": the ground track's table, degrees and km.
[[nodiscard]] inline std::string ground_track_table( const std::vector< GroundPoint >& points )
{
    constexpr double deg = 180.0 / std::numbers::pi;
    std::string out = "epoch,latitude_deg,longitude_deg,height_km,sun_fraction\n";
    for ( const GroundPoint& p : points )
    {
        out += std::format(
            "{},{:.6f},{:.6f},{:.6f},{:.6f}\n", utc_text( p.epoch ), p.latitude * deg, p.longitude * deg, p.height,
            p.sun_fraction );
    }
    return out;
}

} // namespace detail::events_run_impl

// The events of a description (spec 0024), their products written.
[[nodiscard]] std::expected< EventsResult, EventsFailure > events_staged(
    const EventsDescription& d, const EventsOptions& options = {} );

// The name of the error document in the products' directory.
inline constexpr std::string_view events_error_document_name = "error.json";

// An events file read and run; a failure leaves error.json in the products' directory (spec 0018 increment 4) and
// removes an events document left there by an earlier run, a success removes an earlier error.json.
[[nodiscard]] std::expected< EventsResult, EventsFailure > events_file_reporting(
    const std::filesystem::path& file, const std::optional< std::filesystem::path >& products_directory = {} );

} // namespace lunorbit::products
