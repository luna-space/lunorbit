// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The orbit products are computed from (spec 0022, "The satellite" and "Light time"): an OEM's segments, each with its
// span in TDB and its frame (GCRF, EME2000 or ITRF), interpolated with its own Lagrange degree (spec 0017) and never
// across a segment break (a burn, spec 0019); or an orbit's own states, its stretches between its impulses in the
// segments' place (spec 0042 section 4.14); the state in ICRF or ITRF through the Earth orientation table (spec 0011)
// when one is given; the line of sight from a station, geometric or with the light time solved, eqs. (2), (8), (9).
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <format>
#include <functional>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "lunorbit/host/error.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/axes.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/earth_orientation.hpp"
#include "lunorbit/time_frames/eme2000.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/format.hpp"
#include "lunorbit/time_frames/host/oem.hpp"
#include "lunorbit/time_frames/station.hpp"

namespace lunorbit::products
{

using Tdb = time_frames::Epoch< time_frames::TimeScale::TDB >;
using Gps = time_frames::Epoch< time_frames::TimeScale::GPS >;
using time_frames::Duration;

// Spec 0022, "Light time": none (geometric, the satellite at the time tag), receive (the station receives at t what
// the satellite sent at t - tau) or transmit (what the station sends at t reaches the satellite at t + tau).
enum class LightTime : std::uint8_t
{
    None,
    Receive,
    Transmit,
};

[[nodiscard]] constexpr std::string_view to_string( LightTime l ) noexcept
{
    switch ( l )
    {
    case LightTime::None:
        return "none";
    case LightTime::Receive:
        return "receive";
    case LightTime::Transmit:
        break;
    }
    return "transmit";
}

[[nodiscard]] constexpr std::optional< LightTime > light_time_of( std::string_view s ) noexcept
{
    if ( s == "none" )
    {
        return LightTime::None;
    }
    if ( s == "receive" )
    {
        return LightTime::Receive;
    }
    if ( s == "transmit" )
    {
        return LightTime::Transmit;
    }
    return std::nullopt;
}

// An orbit's state at an epoch of it, about the Earth in ICRF [km, km/s]: a flight's or an estimate's own steps.
using OrbitStateAt = std::function< std::expected< Vec6d, Error >( const Tdb& ) >;

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them

// A stretch of an orbit in which its velocity does not jump.
struct OrbitStretch
{
    Tdb start{};
    Tdb stop{};
};

// A segment of the orbit: the OEM's (none: a stretch of the orbit's own states), its span in TDB, its frame.
struct OrbitSegment
{
    const time_frames::OemSegment* oem{ nullptr };
    Tdb start{};
    Tdb stop{};
    bool itrf{ false };
    bool eme2000{ false }; // else the GCRF's axes, which ICRF's are
};

// The line of sight from a station to the satellite (spec 0022 (2), (9)): rho and its rate in ITRF [km, km/s], the
// light time [s] (0 when geometric).
struct Sight
{
    Vec3d rho{ Vec3d::Zero() };
    Vec3d rho_dot{ Vec3d::Zero() };
    double tau{ 0.0 };
};

// NOLINTEND(readability-redundant-member-init)

// A real number of seconds as a duration (nearest; zero for a value no duration holds).
[[nodiscard]] inline Duration seconds_of( double x ) noexcept
{
    const auto d = Duration::nearest( x );
    return d ? *d : Duration{};
}

namespace detail::orbit_impl
{

[[nodiscard]] inline Error error( std::string message )
{
    return Error{ .component = "products.orbit", .message = std::move( message ) };
}

// A slack at a segment's ends for the round trip of TDB and the time tags (spec 0017, "Interpolation").
inline const Duration slack = Duration::from_microseconds( 1 );

} // namespace detail::orbit_impl

// The orbit of an OEM, which it refers to and which must outlive it, or of the states it is given.
class Orbit
{
public:
    // The segments in time order; each in GCRF, EME2000 or ITRF (with the table, each works; without one, only ITRF and
    // only geometric sights).
    // A temporary OEM would not outlive the orbit.
    static std::expected< Orbit, Error > of(
        const time_frames::Oem&& oem,
        std::optional< time_frames::EarthOrientationTable > table = std::nullopt ) = delete;

    [[nodiscard]] static std::expected< Orbit, Error > of(
        const time_frames::Oem& oem, std::optional< time_frames::EarthOrientationTable > table = std::nullopt )
    {
        using detail::orbit_impl::error;
        Orbit out;
        out.table_ = table;
        for ( const time_frames::OemSegment& s : oem.segments )
        {
            const std::string frame = time_frames::detail::oem_impl::upper( s.metadata.ref_frame );
            const bool itrf = frame.starts_with( "ITRF" );
            if ( !itrf && frame != "GCRF" && frame != "ICRF" && frame != "EME2000" )
            {
                return std::unexpected{ error(
                    std::format( "the frame '{}': GCRF, EME2000 or ITRF", s.metadata.ref_frame ) ) };
            }
            if ( !itrf && !table )
            {
                return std::unexpected{ error( "an orbit in GCRF needs the Earth orientation" ) };
            }
            if ( s.states.empty() )
            {
                return std::unexpected{ error( "a segment without states" ) };
            }
            const auto& first = s.states.front().epoch;
            const auto& last = s.states.back().epoch;
            const auto start = time_frames::oem_epoch(
                time_frames::detail::oem_impl::before( first, s.metadata.start_time ) ? s.metadata.start_time : first,
                s.metadata.time_system );
            const auto stop = time_frames::oem_epoch(
                time_frames::detail::oem_impl::before( last, s.metadata.stop_time ) ? last : s.metadata.stop_time,
                s.metadata.time_system );
            if ( !start || !stop )
            {
                return std::unexpected{ start ? stop.error() : start.error() };
            }
            if ( !out.segments_.empty() && *start < out.segments_.back().start )
            {
                return std::unexpected{ error( "the segments are not in time order" ) };
            }
            out.segments_.push_back(
                OrbitSegment{
                    .oem = &s, .start = *start, .stop = *stop, .itrf = itrf, .eme2000 = frame == "EME2000" } );
        }
        if ( out.segments_.empty() )
        {
            return std::unexpected{ error( "the OEM has no segment" ) };
        }
        return out;
    }

    // An orbit's own states over its stretches, in time order: two that meet at an impulse share its epoch, at which
    // each gives its own side's state, whichever of them `state` gives there. A stretch of two microseconds or less is
    // left out: its neighbours reach over it.
    [[nodiscard]] static std::expected< Orbit, Error > of(
        OrbitStateAt state, const std::vector< OrbitStretch >& stretches,
        const time_frames::EarthOrientationTable& table )
    {
        using detail::orbit_impl::error;
        using detail::orbit_impl::slack;
        Orbit out;
        out.state_ = std::move( state );
        out.table_ = table;
        for ( const OrbitStretch& s : stretches )
        {
            if ( s.stop < s.start || ( !out.segments_.empty() && s.start < out.segments_.back().stop ) )
            {
                return std::unexpected{ error( "the stretches are not in time order" ) };
            }
            if ( s.start + slack + slack < s.stop )
            {
                out.segments_.push_back( OrbitSegment{ .start = s.start, .stop = s.stop } );
            }
        }
        if ( out.segments_.empty() || !out.state_ )
        {
            return std::unexpected{ error( "an orbit without a stretch" ) };
        }
        return out;
    }

    [[nodiscard]] const std::vector< OrbitSegment >& segments() const noexcept { return segments_; }

    [[nodiscard]] bool has_orientation() const noexcept { return table_.has_value(); }

    [[nodiscard]] bool covers( std::size_t k, const Tdb& t ) const noexcept
    {
        using detail::orbit_impl::slack;
        const OrbitSegment& s = segments_[k];
        return !( t < s.start - slack ) && !( s.stop + slack < t );
    }

    // The segment for an epoch: `hint` if it covers it, else a neighbour that does (the satellite's epoch of a sight
    // with light time may lie across a burn from the station's).
    [[nodiscard]] std::optional< std::size_t > covering( const Tdb& t, std::size_t hint ) const noexcept
    {
        if ( hint < segments_.size() && covers( hint, t ) )
        {
            return hint;
        }
        if ( hint > 0 && hint - 1 < segments_.size() && covers( hint - 1, t ) )
        {
            return hint - 1;
        }
        if ( hint + 1 < segments_.size() && covers( hint + 1, t ) )
        {
            return hint + 1;
        }
        return covering( t );
    }

    // The last segment that covers an epoch: at an impulse's own epoch the one that it starts.
    [[nodiscard]] std::optional< std::size_t > covering( const Tdb& t ) const noexcept
    {
        for ( std::size_t k = segments_.size(); k-- > 0; )
        {
            if ( covers( k, t ) )
            {
                return k;
            }
        }
        return std::nullopt;
    }

    // ITRF -> ICRF at t (spec 0011).
    [[nodiscard]] std::expected< time_frames::AxesTransform< double >, Error > rotation( const Tdb& t ) const
    {
        using detail::orbit_impl::error;
        if ( !table_ )
        {
            return std::unexpected{ error( "no Earth orientation" ) };
        }
        const auto r = time_frames::itrf_to_icrf( *table_, t );
        if ( !r )
        {
            return std::unexpected{ error(
                std::format( "the Earth orientation at {}: {}", t, describe( r.error() ) ) ) };
        }
        return *r;
    }

    // The state at t in the segment's frame: ITRF, or ICRF (one in EME2000 turned by the frame bias).
    [[nodiscard]] std::expected< Vec6d, Error > own( std::size_t k, const Tdb& t ) const
    {
        const OrbitSegment& s = segments_[k];
        if ( s.oem == nullptr )
        {
            return inside( s, t );
        }
        const auto tag = time_frames::oem_time_tag( t, s.oem->metadata.time_system );
        if ( !tag )
        {
            return std::unexpected{ tag.error() };
        }
        auto x = time_frames::interpolate( *s.oem, *tag );
        if ( x && s.eme2000 )
        {
            const Mat3d bias = time_frames::gcrf_to_eme2000();
            Vec6d turned;
            turned << bias.transpose() * x->head< 3 >(), bias.transpose() * x->tail< 3 >();
            *x = turned;
        }
        return x;
    }

    [[nodiscard]] std::expected< Vec6d, Error > icrf( std::size_t k, const Tdb& t ) const
    {
        auto x = own( k, t );
        if ( !x || !segments_[k].itrf )
        {
            return x;
        }
        const auto rot = rotation( t );
        if ( !rot )
        {
            return std::unexpected{ rot.error() };
        }
        const Vec3d r = x->head< 3 >();
        const Vec3d v = x->tail< 3 >();
        Vec6d out;
        out << rot->r * r, rot->r_dot * r + rot->r * v;
        return out;
    }

    [[nodiscard]] std::expected< Vec6d, Error > itrf( std::size_t k, const Tdb& t ) const
    {
        auto x = own( k, t );
        if ( !x || segments_[k].itrf )
        {
            return x;
        }
        const auto rot = rotation( t );
        if ( !rot )
        {
            return std::unexpected{ rot.error() };
        }
        const Vec3d r = x->head< 3 >();
        const Vec3d v = x->tail< 3 >();
        Vec6d out;
        out << rot->r.transpose() * r, rot->r_dot.transpose() * r + rot->r.transpose() * v;
        return out;
    }

private:
    // A stretch's state; at its ends the one a microsecond inside, carried on by its velocity (the acceleration's part
    // is below 1e-11 mm): an impulse's own epoch belongs to both of its sides.
    [[nodiscard]] std::expected< Vec6d, Error > inside( const OrbitSegment& s, const Tdb& t ) const
    {
        using detail::orbit_impl::slack;
        const Tdb first = s.start + slack;
        const Tdb last = s.stop - slack;
        const Tdb at = std::clamp( t, first, last );
        auto x = state_( at );
        if ( x )
        {
            x->head< 3 >() += ( t - at ).to_seconds() * x->tail< 3 >();
        }
        return x;
    }

    OrbitStateAt state_; // of the segments without an OEM
    std::vector< OrbitSegment > segments_;
    std::optional< time_frames::EarthOrientationTable > table_;
};

// The most iterations of eq. (8): each multiplies the error by about |rho_dot| / c (1e-5 in LEO).
inline constexpr int light_time_iterations = 10;
inline constexpr double light_time_tolerance = 1e-15; // [s]

// Spec 0022 (2), or with light time (8), (9): the line of sight at the station's epoch t from the station at s (ITRF
// [km]); `segment` is where t lies (the satellite's epoch may lie in a neighbour).
[[nodiscard]] inline std::expected< Sight, Error > sight(
    const Orbit& orbit, std::size_t segment, const Vec3d& s, const Tdb& t, LightTime light_time )
{
    using detail::orbit_impl::error;
    if ( light_time == LightTime::None )
    {
        const auto x = orbit.itrf( segment, t );
        if ( !x )
        {
            return std::unexpected{ x.error() };
        }
        return Sight{ .rho = x->head< 3 >() - s, .rho_dot = x->tail< 3 >(), .tau = 0.0 };
    }
    const auto rot = orbit.rotation( t );
    if ( !rot )
    {
        return std::unexpected{ rot.error() };
    }
    const Vec3d station = rot->r * s;
    const Vec3d station_velocity = rot->r_dot * s;
    const double sign = light_time == LightTime::Receive ? -1.0 : 1.0;
    double tau = 0.0;
    Vec6d x = Vec6d::Zero();
    for ( int i = 0; i < light_time_iterations; ++i )
    {
        const Tdb at = t + seconds_of( sign * tau );
        const auto k = orbit.covering( at, segment );
        if ( !k )
        {
            return std::unexpected{ error( std::format( "the orbit does not reach {} (light time {} s)", at, tau ) ) };
        }
        const auto state = orbit.icrf( *k, at );
        if ( !state )
        {
            return std::unexpected{ state.error() };
        }
        x = *state;
        const double next = ( x.head< 3 >() - station ).norm() / time_frames::speed_of_light;
        const bool done = std::fabs( next - tau ) <= light_time_tolerance;
        tau = next;
        if ( done )
        {
            break;
        }
    }
    // Eq. (9): rho in ICRF, to ITRF with the rotation at t; tau_dot from c tau = | r( t -+ tau ) - r_s( t ) |.
    const Vec3d rho_icrf = x.head< 3 >() - station;
    const Vec3d v = x.tail< 3 >();
    const Vec3d u = rho_icrf / rho_icrf.norm();
    const double c = time_frames::speed_of_light;
    const double tau_dot = u.dot( v - station_velocity ) / ( c - sign * u.dot( v ) );
    const Vec3d r = x.head< 3 >();
    return Sight{ .rho = rot->r.transpose() * rho_icrf,
                  .rho_dot = rot->r_dot.transpose() * r + rot->r.transpose() * v * ( 1.0 + sign * tau_dot ),
                  .tau = tau };
}

} // namespace lunorbit::products
