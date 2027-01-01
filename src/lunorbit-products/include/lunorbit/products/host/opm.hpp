// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The Orbit Parameter Message (spec 0025, "The OPM"; CCSDS 502.0-B-3, section 3), KVN, version 3.0: one state of an
// ephemeris at an epoch, its osculating Keplerian elements (eq. (5)), the spacecraft's parameters, the covariance
// the ephemeris has at the epoch and the parameters of impulsive manoeuvres (revision 3; their mass changes from
// spec 0019 (3), (4)); written and read back. User-defined parameters are not written, and are refused when read.
#include <array>
#include <cmath>
#include <cstddef>
#include <expected>
#include <format>
#include <numbers>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "lunorbit/dynamics/elements.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/products/host/convert.hpp"
#include "lunorbit/products/host/omm.hpp"
#include "lunorbit/time_frames/host/oem.hpp"

namespace lunorbit::products
{

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them

// Table 3-3, the osculating Keplerian elements [km, deg, km^3/s^2], the angles in [0, 360).
struct OpmKeplerian
{
    double semi_major_axis{ 0.0 };
    double eccentricity{ 0.0 };
    double inclination{ 0.0 };
    double ra_of_asc_node{ 0.0 };
    double arg_of_pericenter{ 0.0 };
    double true_anomaly{ 0.0 };
    double gm{ 0.0 };
};

// Table 3-3, the spacecraft parameters: those given are written (a mass or an area of 0: not given).
struct OpmSpacecraft
{
    double mass{ 0.0 };                        // [kg]
    double solar_rad_area{ 0.0 };              // [m^2]
    std::optional< double > solar_rad_coeff{}; // 0 is a value: no solar radiation pressure (3.2.4.5)
    double drag_area{ 0.0 };                   // [m^2]
    std::optional< double > drag_coeff{};      // 0 is a value: no drag (3.2.4.6)
};

// Table 3-3, the manoeuvre parameters, all seven for each manoeuvre (3.2.4.8).
struct OpmManoeuvre
{
    time_frames::DateTime epoch_ignition{}; // in the message's time system
    double duration{ 0.0 };                 // [s]; 0: impulsive (3.2.4.7)
    double delta_mass{ 0.0 };               // [kg], negative (3.2.4.7)
    std::string ref_frame{ "RTN" };         // of delta_v (3.2.4.11)
    Vec3d delta_v{ Vec3d::Zero() };         // [km/s]
};

struct Opm
{
    std::string version{ "3.0" };
    std::vector< std::string > comments{}; // of the header
    time_frames::DateTime creation_date{}; // UTC
    std::string originator{};
    std::string object_name{};
    std::string object_id{};
    std::string center_name{};
    std::string ref_frame{};
    std::string time_system{};
    time_frames::DateTime epoch{}; // in the time system
    Vec6d x{ Vec6d::Zero() };      // [km, km/s]
    std::optional< OpmKeplerian > keplerian{};
    OpmSpacecraft spacecraft{};
    std::optional< Mat6d > covariance{}; // [km^2, km^2/s, km^2/s^2]
    std::string covariance_frame{};      // COV_REF_FRAME; empty: that of REF_FRAME
    std::vector< OpmManoeuvre > manoeuvres{};
};

// An impulsive manoeuvre for an OPM (spec 0025 revision 3): its epoch, the velocity change in the orbit's RTN axes
// [km/s] and the mass change [kg], negative: the standard wants it of every manoeuvre given.
struct OpmBurn
{
    time_frames::Epoch< time_frames::TimeScale::TDB > epoch{};
    Vec3d delta_v{ Vec3d::Zero() };
    double delta_mass{ 0.0 };
};

// What an OPM of an ephemeris is to hold.
struct OpmSettings
{
    using Tdb = time_frames::Epoch< time_frames::TimeScale::TDB >;

    Tdb epoch{};
    FrameChoice frame{ FrameChoice::Same };
    std::string itrf_name{ "ITRF2000" };
    double gm{ 0.0 }; // [km^3/s^2]; 0: no Keplerian elements
    bool covariance{ true };
    OpmSpacecraft spacecraft{};
    std::string originator{};              // empty: the ephemeris's
    time_frames::DateTime creation_date{}; // UTC
    std::vector< std::string > comments{};
    std::vector< OpmBurn > manoeuvres{}; // epochs increasing; with one, the spacecraft's mass must be given
};

// NOLINTEND(readability-redundant-member-init)

namespace detail::opm_impl
{

using convert_impl::Change;
using convert_impl::slack;
using time_frames::DateTime;
using time_frames::Duration;
using time_frames::OemCovariance;
using time_frames::OemSegment;
using time_frames::detail::calendar_offset;

[[nodiscard]] inline Error error( std::string message )
{
    return Error{ .component = "products.opm", .message = std::move( message ) };
}

// An angle [rad] in degrees, in [0, 360).
[[nodiscard]] inline double degrees( double angle ) noexcept
{
    constexpr double turn = 2.0 * std::numbers::pi;
    double a = std::fmod( angle, turn );
    if ( a < 0.0 )
    {
        a += turn;
    }
    const double out = a * ( 360.0 / turn );
    return out < 360.0 ? out : 0.0;
}

// The covariance keywords of table 3-3 in their order: the lower triangle row by row.
inline constexpr std::array< std::string_view, 6 > covariance_names{ "X", "Y", "Z", "X_DOT", "Y_DOT", "Z_DOT" };

[[nodiscard]] inline std::string covariance_keyword( std::size_t row, std::size_t column )
{
    return std::format( "C{}_{}", covariance_names[row], covariance_names[column] );
}

// The last segment whose states hold the epoch (at an end shared by two: the later, the state after the burn).
[[nodiscard]] inline std::expected< const OemSegment*, Error > segment_at(
    const time_frames::Oem& oem, const OpmSettings::Tdb& t )
{
    const OemSegment* found = nullptr;
    for ( const OemSegment& s : oem.segments )
    {
        if ( s.states.empty() )
        {
            continue;
        }
        const auto first = time_frames::oem_epoch( s.states.front().epoch, s.metadata.time_system );
        const auto last = time_frames::oem_epoch( s.states.back().epoch, s.metadata.time_system );
        if ( !first || !last )
        {
            return std::unexpected{ first ? last.error() : first.error() };
        }
        if ( !( t < *first - slack ) && !( *last + slack < t ) )
        {
            found = &s;
        }
    }
    if ( found == nullptr )
    {
        return std::unexpected{ error( std::format( "the ephemeris has no state at {}", t ) ) };
    }
    return found;
}

// The segment's covariance at the tag, if it has one there.
[[nodiscard]] inline const OemCovariance* covariance_at( const OemSegment& s, const DateTime& tag )
{
    const Duration at = calendar_offset( tag );
    for ( const OemCovariance& c : s.covariances )
    {
        const Duration d = calendar_offset( c.epoch ) - at;
        if ( !( d < Duration{} - slack ) && !( slack < d ) )
        {
            return &c;
        }
    }
    return nullptr;
}

[[nodiscard]] inline std::string line( std::string_view key, double value, std::string_view unit = {} )
{
    const std::string number = time_frames::detail::oem_impl::real( value );
    return unit.empty() ? std::format( "{} = {}\n", key, number ) : std::format( "{} = {} [{}]\n", key, number, unit );
}

// Spec 0025 revision 3: the settings' manoeuvres as the message's, their epochs in its time system. The standard's
// conditions: a mass change that is negative (3.2.4.7) and the spacecraft's mass given (table 3-3).
[[nodiscard]] inline std::expected< std::vector< OpmManoeuvre >, Error > manoeuvres_of(
    const OpmSettings& settings, const std::string& time_system )
{
    std::vector< OpmManoeuvre > out;
    out.reserve( settings.manoeuvres.size() );
    for ( std::size_t k = 0; k < settings.manoeuvres.size(); ++k )
    {
        const OpmBurn& burn = settings.manoeuvres[k];
        if ( !( burn.delta_mass < 0.0 ) || !std::isfinite( burn.delta_mass ) || !burn.delta_v.allFinite() )
        {
            return std::unexpected{ error(
                std::format(
                    "manoeuvre {}: an OPM gives a manoeuvre with its mass change, a negative number ({} kg)", k,
                    burn.delta_mass ) ) };
        }
        if ( k > 0 && !( settings.manoeuvres[k - 1].epoch < burn.epoch ) )
        {
            return std::unexpected{ error( std::format( "manoeuvre {}: the epochs must increase", k ) ) };
        }
        const auto tag = time_frames::oem_time_tag( burn.epoch, time_system );
        if ( !tag )
        {
            return std::unexpected{ tag.error() };
        }
        out.push_back( OpmManoeuvre{ .epoch_ignition = *tag, .delta_mass = burn.delta_mass, .delta_v = burn.delta_v } );
    }
    if ( !out.empty() && !( settings.spacecraft.mass > 0.0 ) )
    {
        return std::unexpected{ error( "an OPM with a manoeuvre gives the spacecraft's mass" ) };
    }
    return out;
}

} // namespace detail::opm_impl

// Eq. (5): the osculating Keplerian elements of a state [km, km/s] about a centre of `gm` [km^3/s^2], in the state's
// frame; an error for a state that is no ellipse.
[[nodiscard]] inline std::expected< OpmKeplerian, Error > keplerian( const Vec6d& x, double gm )
{
    using namespace detail::opm_impl;
    if ( !( gm > 0.0 ) )
    {
        return std::unexpected{ error( "GM must be positive" ) };
    }
    const dynamics::Elements< double > el = dynamics::elements( x, gm );
    const double e = std::hypot( el.ex, el.ey );
    if ( !std::isfinite( el.a ) || !( el.a > 0.0 ) || !( e < 1.0 ) )
    {
        return std::unexpected{ error(
            std::format( "the state is no ellipse (a = {} km, e = {}): no Keplerian elements", el.a, e ) ) };
    }
    const double argument = std::atan2( el.ey, el.ex );
    return OpmKeplerian{ .semi_major_axis = el.a,
                         .eccentricity = e,
                         .inclination = degrees( el.i ),
                         .ra_of_asc_node = degrees( el.raan ),
                         .arg_of_pericenter = degrees( argument ),
                         .true_anomaly = degrees( el.u - argument ),
                         .gm = gm };
}

// Spec 0025, "The OPM": the state of the ephemeris at the epoch as a message; `table` is the Earth orientation,
// needed where the frame changes.
[[nodiscard]] std::expected< Opm, Error > opm_of(
    const time_frames::Oem& oem, const OpmSettings& settings,
    const time_frames::EarthOrientationTable* table = nullptr );

namespace detail::opm_impl
{

// Table 3-3's blocks after the state, each with the blank line before it; empty where the message has none.
[[nodiscard]] inline std::string keplerian_lines( const std::optional< OpmKeplerian >& elements )
{
    if ( !elements )
    {
        return {};
    }
    const OpmKeplerian& k = *elements;
    return "\n" + line( "SEMI_MAJOR_AXIS", k.semi_major_axis, "km" ) + line( "ECCENTRICITY", k.eccentricity ) +
           line( "INCLINATION", k.inclination, "deg" ) + line( "RA_OF_ASC_NODE", k.ra_of_asc_node, "deg" ) +
           line( "ARG_OF_PERICENTER", k.arg_of_pericenter, "deg" ) + line( "TRUE_ANOMALY", k.true_anomaly, "deg" ) +
           line( "GM", k.gm, "km**3/s**2" );
}

[[nodiscard]] inline std::string spacecraft_lines( const OpmSpacecraft& sc )
{
    std::string out;
    if ( sc.mass > 0.0 )
    {
        out += line( "MASS", sc.mass, "kg" );
    }
    if ( sc.solar_rad_area > 0.0 )
    {
        out += line( "SOLAR_RAD_AREA", sc.solar_rad_area, "m**2" );
    }
    if ( sc.solar_rad_coeff )
    {
        out += line( "SOLAR_RAD_COEFF", *sc.solar_rad_coeff );
    }
    if ( sc.drag_area > 0.0 )
    {
        out += line( "DRAG_AREA", sc.drag_area, "m**2" );
    }
    if ( sc.drag_coeff )
    {
        out += line( "DRAG_COEFF", *sc.drag_coeff );
    }
    return out.empty() ? out : "\n" + out;
}

// The unit of the covariance's element in a row and a column: positions first, then velocities.
[[nodiscard]] inline std::string_view covariance_unit( std::size_t row, std::size_t column ) noexcept
{
    if ( row < 3 )
    {
        return "km**2";
    }
    return column < 3 ? "km**2/s" : "km**2/s**2";
}

[[nodiscard]] inline std::string covariance_lines( const std::optional< Mat6d >& covariance, const std::string& frame )
{
    if ( !covariance )
    {
        return {};
    }
    std::string out = frame.empty() ? std::string{ "\n" } : std::format( "\nCOV_REF_FRAME = {}\n", frame );
    for ( std::size_t i = 0; i < 6; ++i )
    {
        for ( std::size_t j = 0; j <= i; ++j )
        {
            out += line(
                covariance_keyword( i, j ),
                ( *covariance )( static_cast< Eigen::Index >( i ), static_cast< Eigen::Index >( j ) ),
                covariance_unit( i, j ) );
        }
    }
    return out;
}

// Table 3-3's manoeuvre parameters, a block for each manoeuvre.
[[nodiscard]] inline std::string manoeuvre_lines( const std::vector< OpmManoeuvre >& manoeuvres )
{
    std::string out;
    for ( const OpmManoeuvre& m : manoeuvres )
    {
        out += std::format( "\nMAN_EPOCH_IGNITION = {}\n", time_frames::format_time_tag( m.epoch_ignition, 6 ) );
        out += line( "MAN_DURATION", m.duration, "s" ) + line( "MAN_DELTA_MASS", m.delta_mass, "kg" );
        out += std::format( "MAN_REF_FRAME = {}\n", m.ref_frame );
        out += line( "MAN_DV_1", m.delta_v[0], "km/s" ) + line( "MAN_DV_2", m.delta_v[1], "km/s" ) +
               line( "MAN_DV_3", m.delta_v[2], "km/s" );
    }
    return out;
}

} // namespace detail::opm_impl

// KVN, the keywords in the order of tables 3-1 to 3-3, the units of table 3-3 in brackets (7.7.1).
[[nodiscard]] std::string format_opm( const Opm& m );

namespace detail::opm_impl
{

using Keywords = omm_impl::Keywords;

// A keyword's number; none where the message does not have it.
[[nodiscard]] inline std::expected< std::optional< double >, Error > number_of(
    const Keywords& kv, std::string_view key )
{
    const auto it = kv.find( key );
    if ( it == kv.end() )
    {
        return std::optional< double >{};
    }
    const auto x = time_frames::detail::oem_impl::number( it->second );
    if ( !x )
    {
        return std::unexpected{ error( std::format( "{}: not a number: '{}'", key, it->second ) ) };
    }
    return x;
}

[[nodiscard]] inline std::expected< double, Error > required( const Keywords& kv, std::string_view key )
{
    const auto x = number_of( kv, key );
    if ( !x )
    {
        return std::unexpected{ x.error() };
    }
    if ( !x->has_value() )
    {
        return std::unexpected{ error( std::format( "{} is missing", key ) ) };
    }
    return **x;
}

[[nodiscard]] inline std::expected< std::string, Error > text_of( const Keywords& kv, std::string_view key )
{
    const auto it = kv.find( key );
    if ( it == kv.end() || it->second.empty() )
    {
        return std::unexpected{ error( std::format( "{} is missing", key ) ) };
    }
    return it->second;
}

inline constexpr std::array< std::string_view, 6 > state_keys{ "X", "Y", "Z", "X_DOT", "Y_DOT", "Z_DOT" };
inline constexpr std::array< std::string_view, 7 > kepler_keys{
    "SEMI_MAJOR_AXIS", "ECCENTRICITY", "INCLINATION", "RA_OF_ASC_NODE", "ARG_OF_PERICENTER", "TRUE_ANOMALY", "GM"
};
inline constexpr std::array< std::string_view, 16 > other_keys{
    "CCSDS_OPM_VERS", "CREATION_DATE",   "ORIGINATOR",    "OBJECT_NAME", "OBJECT_ID", "CENTER_NAME",
    "REF_FRAME",      "TIME_SYSTEM",     "EPOCH",         "MASS",        "DRAG_AREA", "DRAG_COEFF",
    "SOLAR_RAD_AREA", "SOLAR_RAD_COEFF", "COV_REF_FRAME", "MESSAGE_ID",
};

// Whether the keyword is one this reader takes.
[[nodiscard]] inline bool known( std::string_view key )
{
    const auto in = [&]( const auto& keys ) { return std::ranges::find( keys, key ) != keys.end(); };
    if ( in( state_keys ) || in( kepler_keys ) || in( other_keys ) )
    {
        return true;
    }
    for ( std::size_t i = 0; i < 6; ++i )
    {
        for ( std::size_t j = 0; j <= i; ++j )
        {
            if ( key == covariance_keyword( i, j ) )
            {
                return true;
            }
        }
    }
    return false;
}

// The Keplerian elements: all seven or none (table 3-3).
[[nodiscard]] inline std::expected< std::optional< OpmKeplerian >, Error > keplerian_of( const Keywords& kv )
{
    std::array< double, 7 > values{};
    std::size_t given = 0;
    for ( std::size_t i = 0; i < kepler_keys.size(); ++i )
    {
        const auto x = number_of( kv, kepler_keys[i] );
        if ( !x )
        {
            return std::unexpected{ x.error() };
        }
        if ( x->has_value() )
        {
            values[i] = **x;
            ++given;
        }
    }
    if ( given == 0 )
    {
        return std::optional< OpmKeplerian >{};
    }
    if ( given != kepler_keys.size() )
    {
        return std::unexpected{ error( "the Keplerian elements: none or all seven (with TRUE_ANOMALY and GM)" ) };
    }
    return std::optional< OpmKeplerian >{ OpmKeplerian{ .semi_major_axis = values[0],
                                                        .eccentricity = values[1],
                                                        .inclination = values[2],
                                                        .ra_of_asc_node = values[3],
                                                        .arg_of_pericenter = values[4],
                                                        .true_anomaly = values[5],
                                                        .gm = values[6] } };
}

// The covariance: all 21 values or none (table 3-3).
[[nodiscard]] inline std::expected< std::optional< Mat6d >, Error > covariance_of( const Keywords& kv )
{
    Mat6d p = Mat6d::Zero();
    std::size_t given = 0;
    for ( std::size_t i = 0; i < 6; ++i )
    {
        for ( std::size_t j = 0; j <= i; ++j )
        {
            const auto x = number_of( kv, covariance_keyword( i, j ) );
            if ( !x )
            {
                return std::unexpected{ x.error() };
            }
            if ( x->has_value() )
            {
                p( static_cast< Eigen::Index >( i ), static_cast< Eigen::Index >( j ) ) = **x;
                p( static_cast< Eigen::Index >( j ), static_cast< Eigen::Index >( i ) ) = **x;
                ++given;
            }
        }
    }
    if ( given == 0 )
    {
        return std::optional< Mat6d >{};
    }
    if ( given != 21 )
    {
        return std::unexpected{ error( "the covariance: none or all 21 values" ) };
    }
    return std::optional< Mat6d >{ p };
}

[[nodiscard]] inline std::expected< OpmSpacecraft, Error > spacecraft_of( const Keywords& kv )
{
    const auto mass = number_of( kv, "MASS" );
    const auto srp_area = number_of( kv, "SOLAR_RAD_AREA" );
    const auto srp = number_of( kv, "SOLAR_RAD_COEFF" );
    const auto drag_area = number_of( kv, "DRAG_AREA" );
    const auto drag = number_of( kv, "DRAG_COEFF" );
    for ( const auto* x : { &mass, &srp_area, &srp, &drag_area, &drag } )
    {
        if ( !*x )
        {
            return std::unexpected{ x->error() };
        }
    }
    return OpmSpacecraft{ .mass = mass->value_or( 0.0 ),
                          .solar_rad_area = srp_area->value_or( 0.0 ),
                          .solar_rad_coeff = *srp,
                          .drag_area = drag_area->value_or( 0.0 ),
                          .drag_coeff = *drag };
}

} // namespace detail::opm_impl

namespace detail::opm_impl
{

// The header and the metadata of tables 3-1 and 3-2, and the epoch.
[[nodiscard]] inline std::expected< void, Error > identity_into( const Keywords& kv, Opm& out )
{
    const auto version = text_of( kv, "CCSDS_OPM_VERS" );
    const auto created = text_of( kv, "CREATION_DATE" );
    const auto originator = text_of( kv, "ORIGINATOR" );
    const auto name = text_of( kv, "OBJECT_NAME" );
    const auto id = text_of( kv, "OBJECT_ID" );
    const auto center = text_of( kv, "CENTER_NAME" );
    const auto frame = text_of( kv, "REF_FRAME" );
    const auto system = text_of( kv, "TIME_SYSTEM" );
    const auto epoch = text_of( kv, "EPOCH" );
    for ( const auto* x : { &version, &created, &originator, &name, &id, &center, &frame, &system, &epoch } )
    {
        if ( !*x )
        {
            return std::unexpected{ x->error() };
        }
    }
    if ( *version != "3.0" && *version != "2.0" )
    {
        return std::unexpected{ error( std::format( "version '{}': 3.0 or 2.0", *version ) ) };
    }
    const auto creation_date = time_frames::parse_time_tag( *created );
    const auto at = time_frames::parse_time_tag( *epoch );
    if ( !creation_date || !at )
    {
        return std::unexpected{ error( creation_date ? at.error().message : creation_date.error().message ) };
    }
    out.version = *version;
    out.creation_date = *creation_date;
    out.originator = *originator;
    out.object_name = *name;
    out.object_id = *id;
    out.center_name = *center;
    out.ref_frame = *frame;
    out.time_system = *system;
    out.epoch = *at;
    return {};
}

// The keywords are those this reader takes.
[[nodiscard]] inline std::expected< void, Error > check_keywords( const Keywords& kv )
{
    for ( const auto& [key, value] : kv )
    {
        if ( key.starts_with( "USER_DEFINED_" ) )
        {
            return std::unexpected{ error( std::format( "{}: user-defined parameters are not read", key ) ) };
        }
        if ( !known( key ) )
        {
            return std::unexpected{ error( std::format( "{}: not a keyword of an OPM", key ) ) };
        }
    }
    return {};
}

[[nodiscard]] inline std::expected< Vec6d, Error > state_of( const Keywords& kv )
{
    Vec6d x = Vec6d::Zero();
    for ( std::size_t i = 0; i < state_keys.size(); ++i )
    {
        const auto value = required( kv, state_keys[i] );
        if ( !value )
        {
            return std::unexpected{ value.error() };
        }
        x[static_cast< Eigen::Index >( i )] = *value;
    }
    return x;
}

} // namespace detail::opm_impl

namespace detail::opm_impl
{

inline constexpr std::array< std::string_view, 7 > manoeuvre_keys{
    "MAN_EPOCH_IGNITION", "MAN_DURATION", "MAN_DELTA_MASS", "MAN_REF_FRAME", "MAN_DV_1", "MAN_DV_2", "MAN_DV_3"
};

// The message's manoeuvre lines, a block of keywords for each MAN_EPOCH_IGNITION in the order met (the keywords
// repeat, so they cannot go into one map with the others); `rest`: the other lines.
[[nodiscard]] inline std::expected< std::vector< Keywords >, Error > manoeuvre_blocks(
    std::string_view text, std::string& rest )
{
    std::vector< Keywords > blocks;
    for ( std::size_t at = 0; at < text.size(); )
    {
        const std::size_t end = std::min( text.find( '\n', at ), text.size() );
        const std::string_view whole = text.substr( at, end - at );
        const std::string_view trimmed = omm_impl::trimmed( whole );
        at = end + 1;
        if ( !trimmed.starts_with( "MAN_" ) )
        {
            rest += whole;
            rest += '\n';
            continue;
        }
        std::vector< std::string > none;
        auto kv = omm_impl::keywords_of( trimmed, none );
        if ( !kv )
        {
            return std::unexpected{ error( kv.error().message ) };
        }
        const auto& [key, value] = *kv->begin();
        if ( std::ranges::find( manoeuvre_keys, std::string_view{ key } ) == manoeuvre_keys.end() )
        {
            return std::unexpected{ error( std::format( "{}: not a keyword of an OPM", key ) ) };
        }
        if ( key == manoeuvre_keys.front() )
        {
            blocks.emplace_back();
        }
        if ( blocks.empty() || blocks.back().contains( key ) )
        {
            return std::unexpected{ error(
                std::format( "{}: a manoeuvre's parameters begin with MAN_EPOCH_IGNITION, each given once", key ) ) };
        }
        blocks.back().emplace( key, value );
    }
    return blocks;
}

// One manoeuvre from its block: all seven parameters (3.2.4.8), the mass change not positive.
[[nodiscard]] inline std::expected< OpmManoeuvre, Error > manoeuvre_of( const Keywords& kv )
{
    const auto epoch = text_of( kv, "MAN_EPOCH_IGNITION" );
    const auto frame = text_of( kv, "MAN_REF_FRAME" );
    const auto duration = required( kv, "MAN_DURATION" );
    const auto mass = required( kv, "MAN_DELTA_MASS" );
    const auto dv1 = required( kv, "MAN_DV_1" );
    const auto dv2 = required( kv, "MAN_DV_2" );
    const auto dv3 = required( kv, "MAN_DV_3" );
    for ( const auto* x : { &epoch, &frame } )
    {
        if ( !*x )
        {
            return std::unexpected{ x->error() };
        }
    }
    for ( const auto* x : { &duration, &mass, &dv1, &dv2, &dv3 } )
    {
        if ( !*x )
        {
            return std::unexpected{ x->error() };
        }
    }
    const auto ignition = time_frames::parse_time_tag( *epoch );
    if ( !ignition )
    {
        return std::unexpected{ error( ignition.error().message ) };
    }
    if ( *mass > 0.0 || *duration < 0.0 )
    {
        return std::unexpected{ error(
            "a manoeuvre's MAN_DELTA_MASS is not positive and its MAN_DURATION not negative" ) };
    }
    return OpmManoeuvre{ .epoch_ignition = *ignition,
                         .duration = *duration,
                         .delta_mass = *mass,
                         .ref_frame = *frame,
                         .delta_v = Vec3d{ *dv1, *dv2, *dv3 } };
}

} // namespace detail::opm_impl

// An OPM from KVN text, as format_opm writes it (versions 2.0 and 3.0 without user-defined parameters).
[[nodiscard]] std::expected< Opm, Error > parse_opm( std::string_view message );

} // namespace lunorbit::products
