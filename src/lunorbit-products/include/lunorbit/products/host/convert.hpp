// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// An ephemeris converted (spec 0025, "The conversion"): an OEM's segments, each alone, at their own time tags or on a
// grid of whole steps (spec 0017, "The product"), in their frame or mapped between GCRF and ITRF by eqs. (1), (2),
// inside a window, with their covariances mapped by eqs. (3), (4) or left out. Nothing is interpolated across two
// segments, and no covariance is interpolated.
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <format>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "lunorbit/estimation/host/products.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/earth_orientation.hpp"
#include "lunorbit/time_frames/eme2000.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/format.hpp"
#include "lunorbit/time_frames/host/oem.hpp"

namespace lunorbit::products
{

// The frame asked for: each segment's own, GCRF or the Earth-fixed frame.
enum class FrameChoice : std::uint8_t
{
    Same,
    Gcrf,
    Itrf,
};

// "" (as it is), "GCRF" or "ITRF", upper or lower case.
[[nodiscard]] inline std::optional< FrameChoice > frame_choice_of( std::string_view s )
{
    const std::string name = time_frames::detail::oem_impl::upper( s );
    if ( name.empty() )
    {
        return FrameChoice::Same;
    }
    if ( name == "GCRF" )
    {
        return FrameChoice::Gcrf;
    }
    if ( name == "ITRF" )
    {
        return FrameChoice::Itrf;
    }
    return std::nullopt;
}

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
struct ConversionSettings
{
    using Tdb = time_frames::Epoch< time_frames::TimeScale::TDB >;

    FrameChoice frame{ FrameChoice::Same };
    std::string itrf_name{ "ITRF2000" }; // REF_FRAME of a segment mapped to the Earth-fixed frame (spec 0017)
    std::int64_t step{ 0 };              // [s], whole seconds; 0: the ephemeris's own time tags
    bool covariance{ true };
    std::optional< Tdb > start{}; // the window; none: all of it
    std::optional< Tdb > end{};
    std::string originator{};              // empty: the ephemeris's
    time_frames::DateTime creation_date{}; // UTC
    std::vector< std::string > comments{}; // added to the header's
};

// The converted message and what it holds.
struct Conversion
{
    time_frames::Oem oem{};
    std::size_t states{ 0 };
    std::size_t covariances{ 0 };
};

// One ephemeris of several joined (spec 0025, "Several ephemerides"): the message, which must outlive the call, and
// the piece of it that is written, from `start` up to but not including `end`; none: from its first tag, to its last.
struct EphemerisPiece
{
    using Tdb = time_frames::Epoch< time_frames::TimeScale::TDB >;

    const time_frames::Oem* oem{ nullptr };
    std::optional< Tdb > start{};
    std::optional< Tdb > end{};
};
// NOLINTEND(readability-redundant-member-init)

namespace detail::convert_impl
{

using Tdb = time_frames::Epoch< time_frames::TimeScale::TDB >;
using time_frames::DateTime;
using time_frames::Duration;
using time_frames::EarthOrientationTable;
using time_frames::OemCovariance;
using time_frames::OemMetadata;
using time_frames::OemSegment;
using time_frames::OemState;
using time_frames::detail::calendar_offset;
using time_frames::detail::oem_impl::upper;

[[nodiscard]] inline Error error( std::string message )
{
    return Error{ .component = "products.convert", .message = std::move( message ) };
}

// The round trip of spec 0017 (1) through TDB (spec 0017, "Interpolation").
inline const Duration slack = Duration::from_microseconds( 1 );

// What a frame asked for means for a segment: nothing, eq. (1), eq. (2), or from EME2000 eq. (2a).
enum class Change : std::uint8_t
{
    None,
    ToItrf,
    ToGcrf,
    BiasToItrf,
    BiasToGcrf,
};

[[nodiscard]] constexpr bool to_itrf( Change c ) noexcept
{
    return c == Change::ToItrf || c == Change::BiasToItrf;
}

// Whether the change turns with the Earth, and so needs its orientation: every one but the constant frame bias's.
[[nodiscard]] constexpr bool needs_orientation( Change c ) noexcept
{
    return c != Change::None && c != Change::BiasToGcrf;
}

[[nodiscard]] inline std::expected< Change, Error > change_of( FrameChoice choice, std::string_view ref_frame )
{
    if ( choice == FrameChoice::Same )
    {
        return Change::None;
    }
    const std::string frame = upper( ref_frame );
    if ( frame == "EME2000" )
    {
        return choice == FrameChoice::Itrf ? Change::BiasToItrf : Change::BiasToGcrf;
    }
    const bool itrf = frame.starts_with( "ITRF" );
    if ( !itrf && frame != "GCRF" && frame != "ICRF" )
    {
        return std::unexpected{ error(
            std::format(
                "the frame '{}' is not converted: a segment in GCRF, ICRF, EME2000 or an ITRF", ref_frame ) ) };
    }
    if ( choice == FrameChoice::Itrf )
    {
        return itrf ? Change::None : Change::ToItrf;
    }
    return itrf ? Change::ToGcrf : Change::None;
}

// The bias of eq. (2a) for positions and velocities: EME2000 to the GCRF.
[[nodiscard]] inline Mat6d without_bias()
{
    const Mat3d back = time_frames::gcrf_to_eme2000().transpose();
    Mat6d out = Mat6d::Zero();
    out.topLeftCorner< 3, 3 >() = back;
    out.bottomRightCorner< 3, 3 >() = back;
    return out;
}

// Eq. (1), (2) or (2a) as the matrix T of x' = T x at t.
[[nodiscard]] inline std::expected< Mat6d, Error > transform(
    Change change, const EarthOrientationTable* table, const Tdb& t )
{
    if ( change == Change::BiasToGcrf )
    {
        return without_bias();
    }
    if ( table == nullptr )
    {
        return std::unexpected{ error( "a frame change needs the Earth orientation" ) };
    }
    const auto rot = time_frames::itrf_to_icrf( *table, t );
    if ( !rot )
    {
        return std::unexpected{ error( std::format( "the Earth orientation at {}: {}", t, describe( rot.error() ) ) ) };
    }
    Mat6d out = Mat6d::Zero();
    if ( to_itrf( change ) )
    {
        // M = R^T, N = -R^T R_dot R^T = R_dot^T (R^T R = 1 differentiated).
        out.topLeftCorner< 3, 3 >() = rot->r.transpose();
        out.bottomLeftCorner< 3, 3 >() = rot->r_dot.transpose();
        out.bottomRightCorner< 3, 3 >() = rot->r.transpose();
        return change == Change::BiasToItrf ? Mat6d{ out * without_bias() } : out;
    }
    out.topLeftCorner< 3, 3 >() = rot->r;
    out.bottomLeftCorner< 3, 3 >() = rot->r_dot;
    out.bottomRightCorner< 3, 3 >() = rot->r;
    return out;
}

// Eq. (3) or (4): the covariance `c` of the state x (as given, in `ref_frame`) under x' = T x.
[[nodiscard]] inline std::expected< OemCovariance, Error > mapped_covariance(
    const OemCovariance& c, std::string_view ref_frame, const Vec6d& x, const Mat6d& t )
{
    const std::string frame = upper( c.frame );
    Mat6d a = t;
    OemCovariance out{ .epoch = c.epoch };
    if ( frame == "RTN" )
    {
        const Vec6d mapped = t * x;
        a = estimation::detail::products_impl::rtn_rotation( mapped ) * t *
            estimation::detail::products_impl::rtn_rotation( x ).transpose();
        out.frame = c.frame;
    }
    else if ( !frame.empty() && frame != upper( ref_frame ) )
    {
        return std::unexpected{ error(
            std::format( "a covariance in '{}' is not converted: RTN or the frame of the states", c.frame ) ) };
    }
    const Mat6d p = a * c.matrix * a.transpose();
    out.matrix = 0.5 * ( p + p.transpose() );
    return out;
}

// The segment's state at a time tag, if it has one there (within the round trip's microsecond).
[[nodiscard]] inline const OemState* own_state( const OemSegment& s, const DateTime& tag )
{
    const Duration at = calendar_offset( tag );
    const auto found = std::ranges::partition_point(
        s.states, [&]( const OemState& x ) { return calendar_offset( x.epoch ) < at - slack; } );
    if ( found != s.states.end() && !( at + slack < calendar_offset( found->epoch ) ) )
    {
        return &*found;
    }
    return nullptr;
}

// The state of the segment at a time tag: one of its own, or its interpolation.
[[nodiscard]] inline std::expected< Vec6d, Error > state_at( const OemSegment& s, const DateTime& tag )
{
    if ( const OemState* own = own_state( s, tag ) )
    {
        return own->x;
    }
    return time_frames::interpolate( s, tag );
}

// The epochs between which a segment is written: its states' inside the window.
// NOLINTBEGIN(readability-redundant-member-init)
struct Stretch
{
    Tdb from{};
    Tdb to{};
    bool open_end{ false }; // a tag at `to` is not written: it belongs to the piece that follows
};

// The window of one conversion: the settings', narrowed to a piece of several.
struct Window
{
    std::optional< Tdb > start{};
    std::optional< Tdb > end{};
    bool open_end{ false };
};
// NOLINTEND(readability-redundant-member-init)

// Whether a tag at t is written in the stretch.
[[nodiscard]] inline bool inside( const Stretch& w, const Tdb& t ) noexcept
{
    if ( t < w.from - slack )
    {
        return false;
    }
    return w.open_end ? t < w.to - slack : !( w.to + slack < t );
}

[[nodiscard]] inline std::expected< Stretch, Error > stretch_of( const OemSegment& s, const Window& c )
{
    if ( s.states.empty() )
    {
        return std::unexpected{ error( "a segment without states" ) };
    }
    const auto first = time_frames::oem_epoch( s.states.front().epoch, s.metadata.time_system );
    const auto last = time_frames::oem_epoch( s.states.back().epoch, s.metadata.time_system );
    if ( !first || !last )
    {
        return std::unexpected{ first ? last.error() : first.error() };
    }
    Stretch out{ .from = *first, .to = *last };
    if ( c.start && out.from < *c.start )
    {
        out.from = *c.start;
    }
    if ( c.end && !( out.to < *c.end ) )
    {
        out.to = *c.end;
        out.open_end = c.open_end;
    }
    return out;
}

// The segment's own time tags inside the stretch.
[[nodiscard]] inline std::expected< std::vector< DateTime >, Error > own_tags( const OemSegment& s, const Stretch& w )
{
    std::vector< DateTime > out;
    for ( const OemState& x : s.states )
    {
        const auto t = time_frames::oem_epoch( x.epoch, s.metadata.time_system );
        if ( !t )
        {
            return std::unexpected{ t.error() };
        }
        if ( inside( w, *t ) )
        {
            out.push_back( x.epoch );
        }
    }
    return out;
}

// Spec 0017's grid inside the stretch: whole multiples of the step in the label seconds of the time system.
[[nodiscard]] inline std::expected< std::vector< DateTime >, Error > grid_tags(
    const OemSegment& s, const Stretch& w, std::int64_t step )
{
    std::vector< DateTime > out;
    if ( w.to < w.from )
    {
        return out;
    }
    if ( !( w.from < w.to ) )
    {
        // One instant: a tag if it lies on the grid.
        const auto tag = time_frames::oem_time_tag( w.from, s.metadata.time_system );
        if ( !tag )
        {
            return std::unexpected{ tag.error() };
        }
        const Duration label = calendar_offset( *tag );
        if ( !w.open_end && label.attoseconds() == 0 && label.seconds() % step == 0 )
        {
            out.push_back( *tag );
        }
        return out;
    }
    const auto labels = estimation::detail::products_impl::grid(
        estimation::OemProductSettings{
            .start = w.from, .stop = w.to, .step = step, .time_system = s.metadata.time_system } );
    if ( !labels )
    {
        return out; // no tag of the grid inside it
    }
    for ( const std::int64_t label : *labels )
    {
        out.push_back( time_frames::detail::calendar_from_offset( Duration::from_seconds( label ) ) );
    }
    // A tag at an open end belongs to the piece that follows.
    while ( w.open_end && !out.empty() )
    {
        const auto last = time_frames::oem_epoch( out.back(), s.metadata.time_system );
        if ( !last )
        {
            return std::unexpected{ last.error() };
        }
        if ( inside( w, *last ) )
        {
            break;
        }
        out.pop_back();
    }
    return out;
}

// The states at the tags, mapped where the frame changes.
[[nodiscard]] inline std::expected< std::vector< OemState >, Error > states_at(
    const OemSegment& s, const std::vector< DateTime >& tags, Change change, const EarthOrientationTable* table,
    bool own )
{
    std::vector< OemState > out;
    out.reserve( tags.size() );
    for ( const DateTime& tag : tags )
    {
        const auto x = state_at( s, tag );
        if ( !x )
        {
            return std::unexpected{ x.error() };
        }
        OemState state{ .epoch = tag, .x = *x };
        if ( change != Change::None )
        {
            const auto t = time_frames::oem_epoch( tag, s.metadata.time_system );
            if ( !t )
            {
                return std::unexpected{ t.error() };
            }
            const auto map = transform( change, table, *t );
            if ( !map )
            {
                return std::unexpected{ map.error() };
            }
            state.x = *map * *x;
        }
        out.push_back( state );
    }
    if ( own && change == Change::None )
    {
        // The ephemeris's own states as they are, their accelerations too.
        std::size_t k = 0;
        for ( const OemState& x : s.states )
        {
            if ( k < out.size() && calendar_offset( x.epoch ) == calendar_offset( out[k].epoch ) )
            {
                out[k++].acceleration = x.acceleration;
            }
        }
    }
    return out;
}

// One covariance of the segment, mapped where the frame changes.
[[nodiscard]] inline std::expected< OemCovariance, Error > covariance_of(
    const OemSegment& s, const OemCovariance& c, Change change, const EarthOrientationTable* table )
{
    if ( change == Change::None )
    {
        return c;
    }
    const auto x = state_at( s, c.epoch );
    const auto t = time_frames::oem_epoch( c.epoch, s.metadata.time_system );
    if ( !x || !t )
    {
        return std::unexpected{ x ? t.error() : x.error() };
    }
    const auto map = transform( change, table, *t );
    if ( !map )
    {
        return std::unexpected{ map.error() };
    }
    return mapped_covariance( c, s.metadata.ref_frame, *x, *map );
}

// The segment's covariances between the first and the last state written.
[[nodiscard]] inline std::expected< std::vector< OemCovariance >, Error > covariances_of(
    const OemSegment& s, const std::vector< OemState >& states, Change change, const EarthOrientationTable* table )
{
    const Duration from = calendar_offset( states.front().epoch ) - slack;
    const Duration to = calendar_offset( states.back().epoch ) + slack;
    std::vector< OemCovariance > out;
    for ( const OemCovariance& c : s.covariances )
    {
        const Duration at = calendar_offset( c.epoch );
        if ( at < from || to < at )
        {
            continue;
        }
        auto mapped = covariance_of( s, c, change, table );
        if ( !mapped )
        {
            return std::unexpected{ mapped.error() };
        }
        out.push_back( std::move( *mapped ) );
    }
    return out;
}

// Spec 0025, "Metadata": the segment's, with the frame written, the span of the states written and a degree they
// allow (spec 0019).
[[nodiscard]] inline OemMetadata metadata_of(
    const OemSegment& s, const std::vector< OemState >& states, Change change, const ConversionSettings& c )
{
    OemMetadata m = s.metadata;
    if ( change != Change::None )
    {
        m.ref_frame = to_itrf( change ) ? c.itrf_name : std::string{ "GCRF" };
        m.ref_frame_epoch.reset();
    }
    m.start_time = states.front().epoch;
    m.stop_time = states.back().epoch;
    const auto inside = [&]( const std::optional< DateTime >& t )
    {
        return t && !( calendar_offset( *t ) < calendar_offset( m.start_time ) ) &&
               !( calendar_offset( m.stop_time ) < calendar_offset( *t ) );
    };
    if ( !inside( m.useable_start_time ) )
    {
        m.useable_start_time.reset();
    }
    if ( !inside( m.useable_stop_time ) )
    {
        m.useable_stop_time.reset();
    }
    if ( !m.interpolation.empty() )
    {
        const int wanted = upper( m.interpolation ) == "LINEAR" ? 1 : m.interpolation_degree;
        const int degree = std::min( wanted, static_cast< int >( states.size() ) - 1 );
        m.interpolation_degree = std::max( degree, 0 );
        if ( degree < 1 )
        {
            m.interpolation.clear();
        }
    }
    return m;
}

// One segment converted; none where no state of it is written.
[[nodiscard]] inline std::expected< std::optional< OemSegment >, Error > converted_segment(
    const OemSegment& s, const ConversionSettings& c, const Window& window, const EarthOrientationTable* table )
{
    const auto change = change_of( c.frame, s.metadata.ref_frame );
    const auto stretch = stretch_of( s, window );
    if ( !change || !stretch )
    {
        return std::unexpected{ change ? stretch.error() : change.error() };
    }
    const auto tags = c.step > 0 ? grid_tags( s, *stretch, c.step ) : own_tags( s, *stretch );
    if ( !tags )
    {
        return std::unexpected{ tags.error() };
    }
    if ( tags->empty() )
    {
        return std::optional< OemSegment >{};
    }
    auto states = states_at( s, *tags, *change, table, c.step == 0 );
    if ( !states )
    {
        return std::unexpected{ states.error() };
    }
    OemSegment out{ .metadata = metadata_of( s, *states, *change, c ), .comments = s.comments };
    if ( c.covariance )
    {
        auto covariances = covariances_of( s, *states, *change, table );
        if ( !covariances )
        {
            return std::unexpected{ covariances.error() };
        }
        out.covariances = std::move( *covariances );
    }
    if ( !out.covariances.empty() )
    {
        out.covariance_comments = s.covariance_comments;
    }
    out.states = std::move( *states );
    return std::optional< OemSegment >{ std::move( out ) };
}

} // namespace detail::convert_impl

namespace detail::convert_impl
{

// The segments of one message converted inside the window, added to the conversion.
[[nodiscard]] inline std::expected< void, Error > append_segments(
    const time_frames::Oem& oem, const ConversionSettings& settings, const Window& window,
    const EarthOrientationTable* table, Conversion& out )
{
    for ( std::size_t k = 0; k < oem.segments.size(); ++k )
    {
        auto segment = converted_segment( oem.segments[k], settings, window, table );
        if ( !segment )
        {
            return std::unexpected{ error( std::format( "segment {}: {}", k, segment.error().message ) ) };
        }
        if ( !segment->has_value() )
        {
            continue;
        }
        out.states += ( *segment )->states.size();
        out.covariances += ( *segment )->covariances.size();
        out.oem.segments.push_back( std::move( **segment ) );
    }
    return {};
}

[[nodiscard]] inline std::optional< Error > settings_error( const ConversionSettings& settings )
{
    if ( settings.step < 0 )
    {
        return error( std::format( "a step of {} s", settings.step ) );
    }
    if ( settings.start && settings.end && !( *settings.start < *settings.end ) )
    {
        return error( "the window must end after it starts" );
    }
    return std::nullopt;
}

// The header of what is written: the first message's, with the originator and the comments of the settings.
[[nodiscard]] inline time_frames::OemHeader header_of(
    const time_frames::OemHeader& h, bool version_2, const ConversionSettings& settings )
{
    time_frames::OemHeader out{ .version = version_2 ? "2.0" : "3.0",
                                .comments = h.comments,
                                .classification = version_2 ? std::string{} : h.classification,
                                .creation_date = settings.creation_date,
                                .originator = settings.originator.empty() ? h.originator : settings.originator };
    out.comments.insert( out.comments.end(), settings.comments.begin(), settings.comments.end() );
    return out;
}

// The epoch of a segment's first or last state.
[[nodiscard]] inline std::expected< Tdb, Error > epoch_of( const OemSegment& s, bool last )
{
    return time_frames::oem_epoch( last ? s.states.back().epoch : s.states.front().epoch, s.metadata.time_system );
}

// A piece's own window inside the settings'; none where they do not meet.
[[nodiscard]] inline std::optional< Window > window_of( const EphemerisPiece& piece, const ConversionSettings& c )
{
    Window w{ .start = c.start, .end = c.end };
    if ( piece.start && ( !w.start || *w.start < *piece.start ) )
    {
        w.start = piece.start;
    }
    if ( piece.end && ( !w.end || !( *w.end < *piece.end ) ) )
    {
        w.end = piece.end;
        w.open_end = true;
    }
    if ( w.start && w.end && !( *w.start < *w.end ) )
    {
        return std::nullopt;
    }
    return w;
}

} // namespace detail::convert_impl

// Spec 0025, "The conversion": the message with each segment converted; `table` is the Earth orientation, needed
// where a segment's frame changes.
[[nodiscard]] std::expected< Conversion, Error > convert_oem(
    const time_frames::Oem& oem, const ConversionSettings& settings,
    const time_frames::EarthOrientationTable* table = nullptr );

// Spec 0025, "Several ephemerides": the pieces converted one after another into one message. A piece runs from its
// start up to but not including its end, inside the settings' window; the pieces follow one another in time.
[[nodiscard]] std::expected< Conversion, Error > join_oems(
    const std::vector< EphemerisPiece >& pieces, const ConversionSettings& settings,
    const time_frames::EarthOrientationTable* table = nullptr );

} // namespace lunorbit::products
