// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The Orbit Mean-Elements Message (spec 0023, "The formats"; CCSDS 502.0-B-3), KVN, versions 3.0 and 2.0: SGP4's mean
// elements in TEME and UTC with the TLE's parameters, written and read back.
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <format>
#include <map>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "lunorbit/host/error.hpp"
#include "lunorbit/products/host/tle.hpp"
#include "lunorbit/time_frames/calendar.hpp"
#include "lunorbit/time_frames/host/oem.hpp"

namespace lunorbit::products
{

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
struct Omm
{
    std::string version{ "3.0" };
    std::string creation_date{}; // UTC, YYYY-MM-DDThh:mm:ss
    std::string originator{};
    std::string object_id{}; // the international designator, YYYY-NNNP{PP}; empty: UNKNOWN
    std::vector< std::string > comments{};
    std::string epoch{}; // UTC, YYYY-MM-DDThh:mm:ss.ffffff
    Tle tle{};           // the elements and the TLE's parameters; its name is OBJECT_NAME
};
// NOLINTEND(readability-redundant-member-init)

namespace detail::omm_impl
{

[[nodiscard]] inline Error error( std::string message )
{
    return Error{ .component = "products.omm", .message = std::move( message ) };
}

[[nodiscard]] inline std::string_view trimmed( std::string_view s ) noexcept
{
    while ( !s.empty() && ( s.front() == ' ' || s.front() == '\t' ) )
    {
        s.remove_prefix( 1 );
    }
    while ( !s.empty() && ( s.back() == ' ' || s.back() == '\t' || s.back() == '\r' ) )
    {
        s.remove_suffix( 1 );
    }
    return s;
}

} // namespace detail::omm_impl

// KVN, the keywords in the standard's order; full precision for the elements (17 significant digits).
[[nodiscard]] std::string format_omm( const Omm& m );

namespace detail::omm_impl
{

using Keywords = std::map< std::string, std::string, std::less<> >;

// The keyword = value lines (units in brackets dropped) and the comments.
[[nodiscard]] inline std::expected< Keywords, Error > keywords_of(
    std::string_view text, std::vector< std::string >& comments )
{
    Keywords kv;
    for ( std::size_t at = 0; at < text.size(); )
    {
        const std::size_t end = std::min( text.find( '\n', at ), text.size() );
        const std::string_view line = trimmed( text.substr( at, end - at ) );
        at = end + 1;
        if ( line.empty() )
        {
            continue;
        }
        if ( line.starts_with( "COMMENT" ) )
        {
            comments.emplace_back( trimmed( line.substr( 7 ) ) );
            continue;
        }
        const auto eq = line.find( '=' );
        if ( eq == std::string_view::npos )
        {
            return std::unexpected{ error( std::format( "not a keyword line: '{}'", line ) ) };
        }
        std::string_view value = trimmed( line.substr( eq + 1 ) );
        if ( const auto unit = value.find( '[' ); unit != std::string_view::npos )
        {
            value = trimmed( value.substr( 0, unit ) );
        }
        kv[std::string{ trimmed( line.substr( 0, eq ) ) }] = std::string{ value };
    }
    return kv;
}

// The TLE's epoch fields (year, day of the year in UTC) from EPOCH.
[[nodiscard]] inline std::expected< void, Error > epoch_into( const std::string& epoch, Tle& t )
{
    const auto tag = time_frames::parse_time_tag( epoch );
    if ( !tag )
    {
        return std::unexpected{ error( std::format( "EPOCH '{}' is not a time", epoch ) ) };
    }
    const auto& time = tag->time;
    t.epoch_year = static_cast< std::int32_t >( tag->date.year );
    t.epoch_day = time_frames::day_of_year( tag->date ) +
                  ( static_cast< double >( time.hour * 3600 + time.minute * 60 + time.second ) +
                    static_cast< double >( time.attoseconds ) * 1e-18 ) /
                      86400.0;
    return {};
}

// The mean elements and the TLE's parameters (the optional ones defaulted).
[[nodiscard]] inline std::expected< void, Error > elements_into( const Keywords& kv, Tle& t )
{
    const std::array< std::pair< const char*, double* >, 7 > reals{ {
        { "MEAN_MOTION", &t.mean_motion },
        { "ECCENTRICITY", &t.eccentricity },
        { "INCLINATION", &t.inclination },
        { "RA_OF_ASC_NODE", &t.node },
        { "ARG_OF_PERICENTER", &t.argument_of_perigee },
        { "MEAN_ANOMALY", &t.mean_anomaly },
        { "BSTAR", &t.bstar },
    } };
    for ( const auto& [key, target] : reals )
    {
        const auto it = kv.find( key );
        const auto v = it == kv.end() ? std::unexpected{ error( std::format( "{} is missing", key ) ) }
                                      : detail::tle_impl::real( it->second, key );
        if ( !v )
        {
            return std::unexpected{ v.error() };
        }
        *target = *v;
    }
    const auto optional_real = [&]( std::string_view key )
    {
        const auto it = kv.find( key );
        return it == kv.end() ? 0.0 : detail::tle_impl::real( it->second, key ).value_or( 0.0 );
    };
    const auto whole = [&]( std::string_view key, std::int32_t fallback )
    {
        const auto it = kv.find( key );
        return it == kv.end() ? fallback : detail::tle_impl::integer( it->second, key ).value_or( fallback );
    };
    t.mean_motion_dot = optional_real( "MEAN_MOTION_DOT" );
    t.mean_motion_ddot = optional_real( "MEAN_MOTION_DDOT" );
    t.ephemeris_type = whole( "EPHEMERIS_TYPE", 0 );
    t.catalog = whole( "NORAD_CAT_ID", 99999 );
    t.element_set = whole( "ELEMENT_SET_NO", 0 );
    t.revolution = whole( "REV_AT_EPOCH", 0 );
    const auto c = kv.find( "CLASSIFICATION_TYPE" );
    t.classification = c != kv.end() && !c->second.empty() ? c->second.front() : 'U';
    return {};
}

} // namespace detail::omm_impl

// An OMM in KVN, versions 2.0 and 3.0, with SGP4's mean elements in TEME and UTC; the keywords' units ignored.
[[nodiscard]] std::expected< Omm, Error > parse_omm( std::string_view text );

} // namespace lunorbit::products
