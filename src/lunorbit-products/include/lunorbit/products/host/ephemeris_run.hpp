// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// An ephemeris converted and a state of it as an OPM, from a description (spec 0025, "The file contract"): the OEM
// read, the Earth orientation where a frame changes, the OEM and the OPM written with the document. A failure names
// its stage and, from a file, leaves the error document of spec 0018 increment 4 (its stage: description, orbit,
// conversion or products).
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <expected>
#include <filesystem>
#include <format>
#include <iterator>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "lunorbit/estimation/host/run.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/host/product_name.hpp"
#include "lunorbit/products/host/convert.hpp"
#include "lunorbit/products/host/ephemeris_config.hpp"
#include "lunorbit/products/host/opm.hpp"
#include "lunorbit/products/host/passes_run.hpp"
#include "lunorbit/time_frames/host/oem.hpp"

namespace lunorbit::products
{

enum class EphemerisStage : std::uint8_t
{
    Description,
    Orbit,
    Conversion,
    Products,
};

[[nodiscard]] constexpr std::string_view to_string( EphemerisStage s ) noexcept
{
    switch ( s )
    {
    case EphemerisStage::Description:
        return "description";
    case EphemerisStage::Orbit:
        return "orbit";
    case EphemerisStage::Conversion:
        return "conversion";
    case EphemerisStage::Products:
        break;
    }
    return "products";
}

// NOLINTBEGIN(readability-redundant-member-init)
struct EphemerisFailure
{
    EphemerisStage stage{ EphemerisStage::Description };
    Error error{};
    std::filesystem::path document{};
};

struct EphemerisOptions
{
    std::filesystem::path base_directory{};
    std::filesystem::path description_file{};
    std::optional< std::filesystem::path > products_directory{};
};

// What a run leaves: the document as written and the products' directory.
struct EphemerisResult
{
    EphemerisDocument document{};
    std::filesystem::path directory{};
};
// NOLINTEND(readability-redundant-member-init)

namespace detail::ephemeris_run_impl
{

namespace run_impl = lunorbit::estimation::detail::run_impl;
using estimation::InputRecord;
using passes_run_impl::utc_text;

[[nodiscard]] inline Error error( std::string path, std::string message )
{
    return Error{ .component = "products.ephemeris", .message = std::move( message ), .path = std::move( path ) };
}

[[nodiscard]] inline std::unexpected< EphemerisFailure > failed( EphemerisStage stage, Error e )
{
    return std::unexpected{ EphemerisFailure{ .stage = stage, .error = std::move( e ) } };
}

// The description's own checks.
// Spec 0025 revision 3: the OPM's manoeuvres as the standard wants them: each with a negative mass change, the
// epochs increasing, and the spacecraft's mass given.
[[nodiscard]] inline std::optional< Error > manoeuvres_problem( const OpmDescription& o )
{
    for ( std::size_t k = 0; k < o.manoeuvres.size(); ++k )
    {
        if ( !( o.manoeuvres[k].delta_mass < 0.0 ) )
        {
            return error(
                std::format( "opm.manoeuvres[{}].delta_mass", k ),
                "an OPM gives a manoeuvre with its mass change, a negative number" );
        }
        if ( k > 0 &&
             !( estimation::tdb_of( o.manoeuvres[k - 1].epoch ) < estimation::tdb_of( o.manoeuvres[k].epoch ) ) )
        {
            return error( std::format( "opm.manoeuvres[{}].epoch", k ), "the manoeuvres' epochs must increase" );
        }
    }
    const double mass = o.spacecraft.value_or( OpmSpacecraftDescription{} ).mass;
    if ( !o.manoeuvres.empty() && mass <= 0.0 )
    {
        return error( "opm.spacecraft.mass", "an OPM with a manoeuvre gives the spacecraft's mass" );
    }
    return std::nullopt;
}

[[nodiscard]] inline std::optional< Error > description_error( const EphemerisDescription& d )
{
    if ( d.orbit.ephemeris.empty() == d.orbit.ephemerides.empty() )
    {
        return error( "orbit", "give either ephemeris or ephemerides" );
    }
    for ( std::size_t k = 0; k < d.orbit.ephemerides.size(); ++k )
    {
        const EphemerisPieceDescription& piece = d.orbit.ephemerides[k];
        if ( piece.start && piece.end && !( estimation::tdb_of( *piece.start ) < estimation::tdb_of( *piece.end ) ) )
        {
            return error( std::format( "orbit.ephemerides[{}]", k ), "a piece must end after it starts" );
        }
    }
    if ( !d.orbit.ephemerides.empty() && d.opm )
    {
        return error( "opm", "an OPM is a state of one ephemeris: give orbit.ephemeris" );
    }
    if ( !d.oem && !d.opm )
    {
        return error( "", "nothing asked for: give oem, opm or both" );
    }
    if ( d.oem && !frame_choice_of( d.oem->frame ) )
    {
        return error( "oem.frame", "GCRF or ITRF" );
    }
    if ( d.oem && ( d.oem->step < 0.0 || d.oem->step != std::floor( d.oem->step ) ) )
    {
        return error( "oem.step", "a step is a whole number of seconds" );
    }
    if ( d.oem && d.oem->window &&
         !( estimation::tdb_of( d.oem->window->start ) < estimation::tdb_of( d.oem->window->end ) ) )
    {
        return error( "oem.window", "the window must end after it starts" );
    }
    if ( d.opm && !frame_choice_of( d.opm->frame ) )
    {
        return error( "opm.frame", "GCRF or ITRF" );
    }
    if ( d.opm && d.opm->gm < 0.0 )
    {
        return error( "opm.gm", "GM is positive" );
    }
    return d.opm ? manoeuvres_problem( *d.opm ) : std::nullopt;
}

// Whether a frame asked for changes the frame of a segment of the ephemerides.
[[nodiscard]] inline std::expected< bool, Error > changes(
    const std::vector< time_frames::Oem >& oems, std::string_view frame )
{
    const FrameChoice choice = frame_choice_of( frame ).value_or( FrameChoice::Same );
    bool any = false;
    for ( const time_frames::Oem& oem : oems )
    {
        for ( const time_frames::OemSegment& s : oem.segments )
        {
            const auto change = convert_impl::change_of( choice, s.metadata.ref_frame );
            if ( !change )
            {
                return std::unexpected{ change.error() };
            }
            any = any || *change != convert_impl::Change::None;
        }
    }
    return any;
}

[[nodiscard]] inline ConversionSettings settings_of(
    const ConvertedOemDescription& o, const EphemerisDescription& d, const time_frames::DateTime& now )
{
    ConversionSettings s{ .frame = frame_choice_of( o.frame ).value_or( FrameChoice::Same ),
                          .itrf_name = o.itrf_name,
                          .step = static_cast< std::int64_t >( o.step ),
                          .covariance = o.covariance,
                          .originator = d.originator,
                          .creation_date = now,
                          .comments = { std::format( "Converted by {} {}", product_name, LUNORBIT_VERSION ) } };
    if ( o.window )
    {
        s.start = estimation::tdb_of( o.window->start );
        s.end = estimation::tdb_of( o.window->end );
    }
    return s;
}

[[nodiscard]] inline OpmSettings settings_of(
    const OpmDescription& o, const EphemerisDescription& d, const time_frames::DateTime& now )
{
    constexpr double m2_per_km2 = 1e6;
    OpmSettings s{ .epoch = estimation::tdb_of( o.epoch ),
                   .frame = frame_choice_of( o.frame ).value_or( FrameChoice::Same ),
                   .itrf_name = o.itrf_name,
                   .gm = o.gm,
                   .covariance = o.covariance,
                   .originator = d.originator,
                   .creation_date = now,
                   .comments = { std::format( "A state of an ephemeris, by {} {}", product_name, LUNORBIT_VERSION ) } };
    if ( o.spacecraft )
    {
        s.spacecraft = OpmSpacecraft{ .mass = o.spacecraft->mass,
                                      .solar_rad_area = o.spacecraft->srp_area * m2_per_km2,
                                      .solar_rad_coeff = o.spacecraft->srp_coefficient,
                                      .drag_area = o.spacecraft->drag_area * m2_per_km2,
                                      .drag_coeff = o.spacecraft->drag_coefficient };
    }
    std::ranges::copy( o.comments, std::back_inserter( s.comments ) );
    for ( const OpmManoeuvreDescription& m : o.manoeuvres )
    {
        s.manoeuvres.push_back(
            OpmBurn{ .epoch = estimation::tdb_of( m.epoch ),
                     .delta_v = Vec3d{ m.radial, m.along_track, m.cross_track },
                     .delta_mass = m.delta_mass } );
    }
    return s;
}

// A time tag of a time system as UTC text (the document's form).
[[nodiscard]] inline std::string utc_of( const time_frames::DateTime& tag, const std::string& time_system )
{
    const auto t = time_frames::oem_epoch( tag, time_system );
    return t ? utc_text( *t ) : time_frames::format_time_tag( tag, 3 );
}

[[nodiscard]] inline ConvertedOemRecord record_of( const Conversion& c, double step )
{
    const time_frames::OemSegment& first = c.oem.segments.front();
    const time_frames::OemSegment& last = c.oem.segments.back();
    return ConvertedOemRecord{ .frame = first.metadata.ref_frame,
                               .step = step,
                               .segments = static_cast< std::int32_t >( c.oem.segments.size() ),
                               .states = static_cast< std::int32_t >( c.states ),
                               .covariances = static_cast< std::int32_t >( c.covariances ),
                               .start = utc_of( first.states.front().epoch, first.metadata.time_system ),
                               .end = utc_of( last.states.back().epoch, last.metadata.time_system ) };
}

// The ephemerides read (one, or the pieces' in their order) and what a frame change rests on.
// NOLINTBEGIN(readability-redundant-member-init)
struct Source
{
    std::vector< time_frames::Oem > oems{};
    std::optional< time_frames::EarthOrientation > table{};
};
// NOLINTEND(readability-redundant-member-init)

// One ephemeris read and recorded as an input; `at` names it in errors.
[[nodiscard]] inline std::expected< time_frames::Oem, EphemerisFailure > read_ephemeris_oem(
    const std::filesystem::path& file, const std::filesystem::path& base, const std::string& at,
    EphemerisDocument& doc )
{
    auto record = run_impl::input( "ephemeris_oem", file, base );
    if ( !record )
    {
        return failed( EphemerisStage::Orbit, error( at, record.error().message ) );
    }
    auto oem = time_frames::read_oem( record->path );
    doc.inputs.push_back( std::move( *record ) );
    if ( !oem )
    {
        return failed( EphemerisStage::Orbit, error( at, oem.error().message ) );
    }
    return std::move( *oem );
}

// The orbit's record: from the first ephemeris's start to the last one's end.
[[nodiscard]] inline std::expected< std::pair< Tdb, Tdb >, EphemerisFailure > span_into(
    const Source& source, bool several, EphemerisDocument& doc )
{
    std::optional< std::pair< Tdb, Tdb > > whole;
    std::int32_t segments = 0;
    for ( const time_frames::Oem& oem : source.oems )
    {
        const auto span = passes_run_impl::span_of( oem );
        if ( !span )
        {
            return failed( EphemerisStage::Orbit, span.error() );
        }
        segments += static_cast< std::int32_t >( oem.segments.size() );
        if ( !whole )
        {
            whole = *span;
            continue;
        }
        whole->first = std::min( whole->first, span->first );
        whole->second = std::max( whole->second, span->second );
    }
    const std::pair< Tdb, Tdb > span = whole.value_or( std::pair< Tdb, Tdb >{} );
    doc.orbit = PassesOrbitRecord{ .source = several ? "ephemerides" : "ephemeris",
                                   .start = utc_text( span.first ),
                                   .end = utc_text( span.second ),
                                   .segments = segments };
    return span;
}

[[nodiscard]] inline std::expected< Source, EphemerisFailure > source_of(
    const EphemerisDescription& d, const std::filesystem::path& base, EphemerisDocument& doc )
{
    Source out;
    const bool several = !d.orbit.ephemerides.empty();
    if ( !several )
    {
        auto oem = read_ephemeris_oem( d.orbit.ephemeris, base, "orbit.ephemeris", doc );
        if ( !oem )
        {
            return std::unexpected{ oem.error() };
        }
        out.oems.push_back( std::move( *oem ) );
    }
    for ( std::size_t k = 0; k < d.orbit.ephemerides.size(); ++k )
    {
        auto oem = read_ephemeris_oem(
            d.orbit.ephemerides[k].file, base, std::format( "orbit.ephemerides[{}].file", k ), doc );
        if ( !oem )
        {
            return std::unexpected{ oem.error() };
        }
        out.oems.push_back( std::move( *oem ) );
    }
    const auto span = span_into( out, several, doc );
    if ( !span )
    {
        return std::unexpected{ span.error() };
    }
    // The frames asked for against the ephemerides': a change needs the Earth orientation.
    const auto oem_changes = changes( out.oems, d.oem ? d.oem->frame : std::string{} );
    const auto opm_changes = changes( out.oems, d.opm ? d.opm->frame : std::string{} );
    if ( !oem_changes || !opm_changes )
    {
        return failed(
            EphemerisStage::Orbit, error(
                                       oem_changes ? "opm.frame" : "oem.frame",
                                       ( oem_changes ? opm_changes : oem_changes ).error().message ) );
    }
    if ( ( *oem_changes || *opm_changes ) && !d.earth_orientation )
    {
        return failed(
            EphemerisStage::Description,
            error( "earth_orientation", "the frame asked for is not the ephemeris's: give the Earth orientation" ) );
    }
    if ( d.earth_orientation )
    {
        auto table =
            passes_run_impl::earth_orientation_of( *d.earth_orientation, base, span->first, span->second, doc.inputs );
        if ( !table )
        {
            return failed( EphemerisStage::Orbit, table.error() );
        }
        out.table = std::move( *table );
    }
    return out;
}

// The ephemeris written: one converted, or the pieces joined.
[[nodiscard]] inline std::expected< Conversion, Error > written_of(
    const EphemerisDescription& d, const Source& source, const ConversionSettings& settings,
    const time_frames::EarthOrientationTable* table )
{
    if ( d.orbit.ephemerides.empty() )
    {
        return convert_oem( source.oems.front(), settings, table );
    }
    std::vector< EphemerisPiece > pieces;
    for ( std::size_t k = 0; k < d.orbit.ephemerides.size(); ++k )
    {
        const EphemerisPieceDescription& piece = d.orbit.ephemerides[k];
        EphemerisPiece p{ .oem = &source.oems[k] };
        if ( piece.start )
        {
            p.start = estimation::tdb_of( *piece.start );
        }
        if ( piece.end )
        {
            p.end = estimation::tdb_of( *piece.end );
        }
        pieces.push_back( p );
    }
    return join_oems( pieces, settings, table );
}

} // namespace detail::ephemeris_run_impl

// The products of a description (spec 0025), written.
[[nodiscard]] std::expected< EphemerisResult, EphemerisFailure > ephemeris_staged(
    const EphemerisDescription& d, const EphemerisOptions& options = {} );

// The name of the error document in the products' directory.
inline constexpr std::string_view ephemeris_error_document_name = "error.json";

// A description read and run; a failure leaves error.json in the products' directory (spec 0018 increment 4) and
// removes a document left there by an earlier run, a success removes an earlier error.json.
[[nodiscard]] std::expected< EphemerisResult, EphemerisFailure > ephemeris_file_reporting(
    const std::filesystem::path& file, const std::optional< std::filesystem::path >& products_directory = {} );

} // namespace lunorbit::products
