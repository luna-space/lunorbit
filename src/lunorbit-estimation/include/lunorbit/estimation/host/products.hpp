// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The OD products (spec 0017, increment 2, "The product"), tier H: a prediction (prediction.hpp) sampled into a CCSDS
// OEM segment on a grid of the message's time system, in GCRF or ITRF (eq. (5)), the covariance in the same frame or
// in RTN (eq. (6)).
//
//   estimation::OemProductSettings s{ .start = t1, .stop = t1 + 24_h, .object_name = "SWARM A",
//                                     .originator = "LUNASPACE", .creation_date = ... };
//   const auto oem = estimation::oem_product( prediction, s ).value();
//   time_frames::write_oem( "swarm_a.oem", oem ).value();
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <format>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "lunorbit/dynamics/empirical.hpp"
#include "lunorbit/estimation/host/fixes.hpp"
#include "lunorbit/estimation/host/prediction.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/calendar.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/host/oem.hpp"
#include "lunorbit/time_frames/utc.hpp"

namespace lunorbit::estimation
{

enum class OemFrame : std::uint8_t
{
    Gcrf, // the propagated state: Earth-centred, ICRF axes
    Itrf, // eq. (5), through the model's Earth orientation
};

enum class CovarianceFrame : std::uint8_t
{
    Reference, // that of REF_FRAME
    Rtn,       // eq. (6): the RTN axes of the state as written
};

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
struct OemProductSettings
{
    Tdb start{}; // in [ t0, t_e ] of the prediction
    Tdb stop{};
    std::int64_t step{ 60 };          // [s], whole seconds
    int covariance_every{ 5 };        // a covariance at every n-th time tag from the first; 0: none
    std::string time_system{ "UTC" }; // UTC, TAI, TT, GPS or TDB
    OemFrame frame{ OemFrame::Gcrf };
    std::string itrf_name{ "ITRF2000" }; // REF_FRAME for OemFrame::Itrf: the standard's listed value (spec 0017)
    CovarianceFrame covariance_frame{ CovarianceFrame::Rtn };
    std::string object_name{};
    std::string object_id{ "UNKNOWN" };
    std::string originator{};
    time_frames::DateTime creation_date{}; // UTC
    std::string version{ "3.0" };
    int interpolation_degree{ 8 }; // LAGRANGE (spec 0017 test 6); 0: no interpolation keywords
    std::vector< std::string > comments{};
    time_frames::LeapSecondTable leap_seconds{ time_frames::LeapSecondTable::iers() };
    std::vector< Tdb > breaks{}; // spec 0019: a new segment starts after each of these epochs (impulsive manoeuvres)
};
// A time tag of the product's grid and its epoch (spec 0017 (1)).
struct OemTag
{
    time_frames::DateTime tag{}; // in the settings' time system
    Tdb epoch{};
};
// NOLINTEND(readability-redundant-member-init)

namespace detail::products_impl
{

using time_frames::Duration;

[[nodiscard]] inline Error error( std::string message )
{
    return Error{ .component = "estimation.products", .message = std::move( message ) };
}

[[nodiscard]] inline std::int64_t floor_div( std::int64_t a, std::int64_t b ) noexcept
{
    const std::int64_t q = a / b;
    return ( a % b != 0 && ( ( a < 0 ) != ( b < 0 ) ) ) ? q - 1 : q;
}

// "The product", grid: the label seconds of the time tags, whole multiples of the step from the first at or after
// start to the last at or before stop (1 us tolerance).
[[nodiscard]] inline std::expected< std::vector< std::int64_t >, Error > grid( const OemProductSettings& s )
{
    if ( s.step < 1 || !( s.start < s.stop ) )
    {
        return std::unexpected{ error( std::format( "step {} s from {} to {}", s.step, s.start, s.stop ) ) };
    }
    const auto a = time_frames::oem_time_tag( s.start, s.time_system, s.leap_seconds );
    const auto b = time_frames::oem_time_tag( s.stop, s.time_system, s.leap_seconds );
    if ( !a || !b )
    {
        return std::unexpected{ a ? b.error() : a.error() };
    }
    const Duration slack = Duration::from_microseconds( 1 );
    const Duration from = time_frames::detail::calendar_offset( *a ) - slack;
    const Duration to = time_frames::detail::calendar_offset( *b ) + slack;
    const bool on_grid = from.attoseconds() == 0 && from.seconds() % s.step == 0;
    std::int64_t k = floor_div( from.seconds(), s.step ) + ( on_grid ? 0 : 1 );
    std::vector< std::int64_t > out;
    for ( ; k * s.step <= to.seconds(); ++k )
    {
        out.push_back( k * s.step );
    }
    if ( out.empty() )
    {
        return std::unexpected{ error( "no time tag between start and stop" ) };
    }
    return out;
}

// Eq. (6): B = diag( Q^T, Q^T ) with Q = [ e_R e_T e_N ]( r, v ).
[[nodiscard]] inline Mat6d rtn_rotation( const Vec6d& x )
{
    const Vec3d r = x.head< 3 >();
    const Vec3d v = x.tail< 3 >();
    const auto axes = dynamics::rtn_axes( r, v ).axes;
    Mat3d qt;
    for ( int i = 0; i < 3; ++i )
    {
        qt.row( i ) = axes[static_cast< std::size_t >( i )].transpose();
    }
    Mat6d b = Mat6d::Zero();
    b.topLeftCorner< 3, 3 >() = qt;
    b.bottomRightCorner< 3, 3 >() = qt;
    return b;
}

// Eq. (5): T = [ M 0 ; N M ].
[[nodiscard]] inline Mat6d itrf_transform( const ItrfMap& map )
{
    Mat6d t = Mat6d::Zero();
    t.topLeftCorner< 3, 3 >() = map.m;
    t.bottomLeftCorner< 3, 3 >() = map.n;
    t.bottomRightCorner< 3, 3 >() = map.m;
    return t;
}

[[nodiscard]] inline std::expected< void, Error > check( const Prediction& p, const OemProductSettings& s )
{
    if ( s.start < p.t0 || p.to < s.stop )
    {
        return std::unexpected{ error(
            std::format( "[{}, {}] outside the prediction [{}, {}]", s.start, s.stop, p.t0, p.to ) ) };
    }
    if ( s.object_name.empty() || s.originator.empty() )
    {
        return std::unexpected{ error( "object_name and originator are required" ) };
    }
    if ( s.covariance_every < 0 || s.interpolation_degree < 0 )
    {
        return std::unexpected{ error( "covariance_every and interpolation_degree must not be negative" ) };
    }
    if ( s.frame == OemFrame::Itrf && p.model->earth_orientation().count == 0 )
    {
        return std::unexpected{ error( "ITRF needs a model with earth_orientation" ) };
    }
    return {};
}

// One time tag of the product: the state as written and, if asked for, its covariance (eqs. (4) to (6)).
[[nodiscard]] inline std::expected< void, Error > sample(
    const Prediction& p, const OemProductSettings& s, const time_frames::DateTime& tag, bool covariance,
    time_frames::OemSegment& g )
{
    auto t = time_frames::oem_epoch( tag, s.time_system, s.leap_seconds );
    if ( !t )
    {
        return std::unexpected{ t.error() };
    }
    // The grid's ends within 1 us of start and stop: kept inside the prediction (the round trip of eq. (1)).
    *t = std::clamp( *t, p.t0, p.to );
    const auto x = p.state( *t );
    if ( !x )
    {
        return std::unexpected{ x.error() };
    }
    Mat6d frame = Mat6d::Identity();
    if ( s.frame == OemFrame::Itrf )
    {
        const auto map = itrf_map( p.model->earth_orientation(), *t );
        if ( !map )
        {
            return std::unexpected{ map.error() };
        }
        frame = itrf_transform( *map );
    }
    const Vec6d written = frame * *x;
    g.states.push_back( { .epoch = tag, .x = written } );
    if ( !covariance )
    {
        return {};
    }
    const auto c = p.state_covariance( *t );
    if ( !c )
    {
        return std::unexpected{ c.error() };
    }
    const bool rtn = s.covariance_frame == CovarianceFrame::Rtn;
    const Mat6d rotation = rtn ? rtn_rotation( written ) : Mat6d::Identity();
    const Mat6d m = rotation * frame * *c * frame.transpose() * rotation.transpose();
    g.covariances.push_back( { .epoch = tag, .frame = rtn ? "RTN" : "", .matrix = 0.5 * ( m + m.transpose() ) } );
    return {};
}

// The covariance's provenance, as a comment of the covariance data.
[[nodiscard]] inline std::string covariance_comment( const Prediction& p )
{
    std::string consider;
    for ( const auto& [name, sigma] : p.consider )
    {
        consider += std::format( " {} {:.3g}", name, sigma );
    }
    return std::format(
        "Predicted from {} (spec 0017 (4)): formal covariance x {:.3g}^2{}", p.from, p.covariance_scale,
        consider.empty() ? std::string{} : "; consider sigmas" + consider );
}

} // namespace detail::products_impl

// The metadata of one segment of the product, its states about `center`.
[[nodiscard]] inline time_frames::OemMetadata segment_metadata(
    std::string_view center, const OemProductSettings& s, const time_frames::OemSegment& g )
{
    // Spec 0019: a segment shorter than the interpolation needs keeps a lower degree, or none.
    const auto states = static_cast< int >( g.states.size() );
    const int degree = std::min( s.interpolation_degree, states - 1 );
    return { .comments = s.comments,
             .object_name = s.object_name,
             .object_id = s.object_id,
             .center_name = time_frames::detail::oem_impl::upper( center ),
             .ref_frame = s.frame == OemFrame::Gcrf ? "GCRF" : s.itrf_name,
             .time_system = time_frames::detail::oem_impl::upper( s.time_system ),
             .start_time = g.states.front().epoch,
             .stop_time = g.states.back().epoch,
             .interpolation = degree > 0 ? "LAGRANGE" : "",
             .interpolation_degree = degree > 0 ? degree : 0 };
}

// A prediction's: about its model's centre.
[[nodiscard]] inline time_frames::OemMetadata segment_metadata(
    const Prediction& p, const OemProductSettings& s, const time_frames::OemSegment& g )
{
    return segment_metadata( p.model->description().dynamics.center, s, g );
}

// Spec 0017, "The product", the grid: the time tags, whole multiples of the step in the settings' time system from
// the first at or after `start` to the last at or before `stop` (1 us of tolerance at each: an end's epoch may lie
// that far outside), each with its epoch.
[[nodiscard]] std::expected< std::vector< OemTag >, Error > oem_tags( const OemProductSettings& s );

// Spec 0042 section 4.5, part 4, (1): states at the grid's tags as a message, one a tag in oem_tags' order, as the
// message writes them (about `center`, in the settings' frame); the segments, their metadata and the header as
// oem_product's, without covariances; a new segment at the first tag at or after each of `breaks` (a tag at a break
// starts the new one: a flight's state at an impulse is the one after it). What a flight's states are written by.
[[nodiscard]] std::expected< time_frames::Oem, Error > states_oem(
    const OemProductSettings& s, std::span< const Vec6d > states, std::string_view center );

// Spec 0017, "The product": the prediction sampled into a message; one segment, or one more after each break (spec
// 0019: an impulsive manoeuvre inside the span starts a new segment at the first tag after it).
[[nodiscard]] std::expected< time_frames::Oem, Error > oem_product( const Prediction& p, const OemProductSettings& s );

} // namespace lunorbit::estimation
