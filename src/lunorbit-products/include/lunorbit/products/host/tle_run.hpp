// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// A TLE and an OMM from their description (spec 0023 increment 2, "The file contract"): the ephemeris read with its
// Earth orientation, SGP4's elements fitted to it, the TLE (rounded to its columns), the OMM (unrounded) and the
// document with the fit's errors. A failure names its stage and, from a file, leaves the error document of spec 0018
// increment 4 (its stage: description, orbit, fit or products).
#include <chrono>
#include <cstdint>
#include <expected>
#include <filesystem>
#include <format>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "lunorbit/estimation/host/run.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/products/host/omm.hpp"
#include "lunorbit/products/host/orbit.hpp"
#include "lunorbit/products/host/passes_run.hpp"
#include "lunorbit/products/host/tle.hpp"
#include "lunorbit/products/host/tle_config.hpp"
#include "lunorbit/products/host/tle_fit.hpp"
#include "lunorbit/time_frames/host/oem.hpp"

namespace lunorbit::products
{

enum class TleStage : std::uint8_t
{
    Description,
    Orbit,
    Fit,
    Products,
};

[[nodiscard]] constexpr std::string_view to_string( TleStage s ) noexcept
{
    switch ( s )
    {
    case TleStage::Description:
        return "description";
    case TleStage::Orbit:
        return "orbit";
    case TleStage::Fit:
        return "fit";
    case TleStage::Products:
        break;
    }
    return "products";
}

// NOLINTBEGIN(readability-redundant-member-init)
struct TleFailure
{
    TleStage stage{ TleStage::Description };
    Error error{};
    std::filesystem::path document{};
};

struct TleOptions
{
    std::filesystem::path base_directory{};
    std::filesystem::path description_file{};
    std::optional< std::filesystem::path > products_directory{};
};

struct TleResult
{
    TleDocument document{};
    std::filesystem::path directory{};
};
// NOLINTEND(readability-redundant-member-init)

namespace detail::tle_run_impl
{

namespace run_impl = lunorbit::estimation::detail::run_impl;

[[nodiscard]] inline Error error( std::string path, std::string message )
{
    return Error{ .component = "products.tle", .message = std::move( message ), .path = std::move( path ) };
}

[[nodiscard]] inline std::unexpected< TleFailure > failed( TleStage stage, Error e )
{
    return std::unexpected{ TleFailure{ .stage = stage, .error = std::move( e ) } };
}

// The international designator in the TLE's form (YYNNNP{PP}) and in the OMM's (YYYY-NNNP{PP}), from either.
struct Designators
{
    std::string tle;
    std::string omm;
};

[[nodiscard]] inline std::expected< Designators, Error > designators_of( const std::string& given )
{
    if ( given.empty() )
    {
        return Designators{};
    }
    const auto dash = given.find( '-' );
    if ( dash == 4 && given.size() >= 9 && given.size() <= 12 )
    {
        return Designators{ .tle = given.substr( 2, 2 ) + given.substr( 5 ), .omm = given };
    }
    if ( dash == std::string::npos && given.size() >= 6 && given.size() <= 8 )
    {
        const int yy = ( given[0] - '0' ) * 10 + ( given[1] - '0' );
        const std::string century = yy < 57 ? "20" : "19";
        return Designators{ .tle = given, .omm = century + given.substr( 0, 2 ) + "-" + given.substr( 2 ) };
    }
    return std::unexpected{ error(
        "object.international_designator", std::format( "'{}': YYYY-NNNP{{PP}} or YYNNNP{{PP}}", given ) ) };
}

[[nodiscard]] inline std::optional< Error > description_error( const TleDescription& d )
{
    const TleOrbitDescription& orbit = d.orbit;
    if ( orbit.ephemeris.has_value() == orbit.previous.has_value() )
    {
        return error( "orbit", "give either ephemeris or previous" );
    }
    if ( orbit.previous && !orbit.model )
    {
        return error( "orbit.model", "a prediction from previous needs the run's model" );
    }
    if ( orbit.previous && ( !( orbit.duration > 0.0 ) || !( orbit.duration <= longest_prediction ) ) )
    {
        return error( "orbit.duration", "more than nothing, at most 7 days" );
    }
    if ( d.fit.bstar != "estimated" && d.fit.bstar != "fixed" )
    {
        return error( "fit.bstar", std::format( "'{}': estimated or fixed", d.fit.bstar ) );
    }
    if ( !( d.fit.step > 0.0 ) )
    {
        return error( "fit.step", "a step is positive" );
    }
    const TleObjectDescription& o = d.object;
    if ( o.norad_id < 0 || o.norad_id > 339999 )
    {
        return error( "object.norad_id", "0 to 339 999" );
    }
    if ( o.element_set < 0 || o.element_set > 9999 || o.revolution < 0 || o.revolution > 99999 )
    {
        return error( "object", "the element set number to 9999, the revolution to 99 999" );
    }
    if ( o.classification.size() != 1 )
    {
        return error( "object.classification", "one letter: U, C or S" );
    }
    if ( d.products.omm_version != "3.0" && d.products.omm_version != "2.0" )
    {
        return error( "products.omm_version", "3.0 or 2.0" );
    }
    if ( auto ids = designators_of( o.international_designator ); !ids )
    {
        return ids.error();
    }
    return std::nullopt;
}

// The orbit (an ephemeris given, or a run's prediction continued and written into `directory`), and its Earth
// orientation over its span.
// NOLINTBEGIN(readability-redundant-member-init)
struct Source
{
    time_frames::Oem oem{};
    time_frames::EarthOrientation table{};
    TleOrbitRecord record{};
    std::filesystem::path written{}; // the continued prediction's OEM
    std::string label{};             // what the OMM's comment says the elements were fitted to
};
// NOLINTEND(readability-redundant-member-init)

// A failure of the continuation at the TLE's stages: the run's files, its model and the prediction are the orbit's.
[[nodiscard]] inline std::unexpected< TleFailure > failed( PassesFailure f )
{
    TleStage stage = TleStage::Orbit;
    if ( f.stage == PassesStage::Description )
    {
        stage = TleStage::Description;
    }
    else if ( f.stage == PassesStage::Products )
    {
        stage = TleStage::Products;
    }
    return failed( stage, std::move( f.error ) );
}

[[nodiscard]] inline std::expected< Source, TleFailure > source_of(
    const TleDescription& d, const std::filesystem::path& base, const std::filesystem::path& directory,
    std::vector< estimation::InputRecord >& inputs )
{
    Source out;
    if ( d.orbit.previous )
    {
        auto continued = detail::passes_run_impl::continued_prediction(
            detail::passes_run_impl::ContinuedRequest{ .previous = *d.orbit.previous,
                                                       .model = d.orbit.model.value_or( std::filesystem::path{} ),
                                                       .duration = d.orbit.duration,
                                                       .file = d.products.oem },
            base, directory, inputs );
        if ( !continued )
        {
            return failed( std::move( continued.error() ) );
        }
        out.oem = std::move( continued->oem );
        out.written = continued->written;
        out.record = TleOrbitRecord{ .source = "prediction",
                                     .position_sigma_end = detail::passes_run_impl::sigma_at_end( out.oem ) };
        out.label = std::format( "the prediction of {} continued", d.orbit.previous->filename().string() );
    }
    else
    {
        const std::filesystem::path ephemeris = d.orbit.ephemeris.value_or( std::filesystem::path{} );
        auto record = run_impl::input( "ephemeris", ephemeris, base );
        if ( !record )
        {
            return failed( TleStage::Orbit, error( "orbit.ephemeris", record.error().message ) );
        }
        auto oem = time_frames::read_oem( record->path );
        inputs.push_back( std::move( *record ) );
        if ( !oem )
        {
            return failed( TleStage::Orbit, error( "orbit.ephemeris", oem.error().message ) );
        }
        out.oem = std::move( *oem );
        out.record = TleOrbitRecord{ .source = "ephemeris" };
        out.label = ephemeris.filename().string();
    }
    const auto span = detail::passes_run_impl::span_of( out.oem );
    if ( !span )
    {
        return failed( TleStage::Orbit, span.error() );
    }
    auto table =
        detail::passes_run_impl::earth_orientation_of( d.earth_orientation, base, span->first, span->second, inputs );
    if ( !table )
    {
        return failed( TleStage::Orbit, table.error() );
    }
    out.table = std::move( *table );
    out.record.start = detail::passes_run_impl::utc_text( span->first );
    out.record.end = detail::passes_run_impl::utc_text( span->second );
    return out;
}

[[nodiscard]] inline TleErrorsRecord errors_record( const TleFitErrors& e )
{
    return TleErrorsRecord{
        .rms = e.rms, .rms_rtn = { e.rms_rtn[0], e.rms_rtn[1], e.rms_rtn[2] }, .largest = e.largest, .at_end = e.at_end
    };
}

} // namespace detail::tle_run_impl

// The TLE and the OMM of a description (spec 0023 increment 2), their products written.
[[nodiscard]] std::expected< TleResult, TleFailure > tle_staged(
    const TleDescription& d, const TleOptions& options = {} );

inline constexpr std::string_view tle_error_document_name = "error.json";

// A description file read and run; a failure leaves error.json in the products' directory (spec 0018 increment 4)
// and removes a document left there by an earlier run, a success removes an earlier error.json.
[[nodiscard]] std::expected< TleResult, TleFailure > tle_file_reporting(
    const std::filesystem::path& file, const std::optional< std::filesystem::path >& products_directory = {} );

} // namespace lunorbit::products
