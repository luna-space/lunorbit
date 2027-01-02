// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Passes of a satellite over a ground station (spec 0022, "The method"): g = el - m( az ), eq. (7), sampled on a grid
// over the orbit segment by segment; each change of sign located by Brent's method to 1 ms (AOS, LOS); in each pass
// the highest elevation (TCA) and the least range, from the roots of their rates among the pass's samples. A pass cut
// by the orbit's start or end (or a gap between its segments) is marked as such and gets no AOS or LOS.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <expected>
#include <format>
#include <functional>
#include <limits>
#include <optional>
#include <span>
#include <string>
#include <utility>
#include <vector>

#include "lunorbit/host/error.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/roots.hpp"
#include "lunorbit/products/host/orbit.hpp"
#include "lunorbit/time_frames/station.hpp"

namespace lunorbit::products
{

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them

// A ground station: where it is, the lowest elevation it tracks at (a constant, or by azimuth).
struct Station
{
    std::string name{};
    time_frames::Geodetic< double > place{};                       // rad, rad, km
    double mask{ 0.0 };                                            // rad
    std::vector< time_frames::HorizonPoint > horizon{};            // sorted by azimuth; empty: the constant mask
    time_frames::StationEllipsoid ellipsoid{ time_frames::wgs84 }; // what the place is geodetic on
};

struct PassSettings
{
    Duration step{ Duration::from_seconds( 10 ) }; // the sampling step
    LightTime light_time{ LightTime::None };
    std::optional< Tdb > start{}; // none: the orbit's start
    std::optional< Tdb > end{};   // none: the orbit's end
};

// What the station sees at an instant (spec 0022 (4)).
struct PassPoint
{
    Tdb epoch{};
    double azimuth{ 0.0 };    // rad
    double elevation{ 0.0 };  // rad
    double range{ 0.0 };      // km
    double range_rate{ 0.0 }; // km/s
    double light_time{ 0.0 }; // s
};

struct Pass
{
    std::optional< PassPoint > aos{}; // none: the orbit starts inside the pass
    std::optional< PassPoint > los{}; // none: the orbit ends inside it
    PassPoint start{};                // the first instant in view: the AOS, or the orbit's start
    PassPoint end{};                  // the last: the LOS, or the orbit's end
    PassPoint highest{};              // TCA
    PassPoint closest{};              // the least range
};

// NOLINTEND(readability-redundant-member-init)

// The roots are located to this (spec 0022, "The method", 2).
inline constexpr double pass_time_tolerance = 1e-3; // [s]

namespace detail::passes_impl
{

[[nodiscard]] inline Error error( std::string message )
{
    return Error{ .component = "products.passes", .message = std::move( message ) };
}

[[nodiscard]] inline Tdb after( const Tdb& t, double seconds )
{
    return t + seconds_of( seconds );
}

// The station's fixed quantities.
struct Site
{
    Vec3d position{ Vec3d::Zero() };
    time_frames::Topocentric< double > axes{};
    const Station* station{ nullptr };
};

[[nodiscard]] inline Site site_of( const Station& station )
{
    return Site{ .position = time_frames::station_position( station.place, station.ellipsoid ),
                 .axes = time_frames::topocentric_axes( station.place ),
                 .station = &station };
}

// One evaluation: the look angles and the three functions whose roots the method finds.
struct Look
{
    PassPoint point{};
    double g{ 0.0 };        // eq. (7): in view where > 0
    double rising{ 0.0 };   // the sign of d el / dt: U_dot |rho|^2 - U ( rho . rho_dot )
    double receding{ 0.0 }; // the sign of d range / dt: rho . rho_dot
};

[[nodiscard]] inline Look look_of( const Site& site, const Sight& s, const Tdb& t )
{
    const auto angles =
        time_frames::look_angles< double >( Vec3d{ site.position + s.rho }, s.rho_dot, site.position, site.axes );
    const double u = s.rho.dot( site.axes.up );
    const double u_dot = s.rho_dot.dot( site.axes.up );
    const double rr = s.rho.dot( s.rho_dot );
    const Station& st = *site.station;
    return Look{ .point = PassPoint{ .epoch = t,
                                     .azimuth = angles.azimuth,
                                     .elevation = angles.elevation,
                                     .range = angles.range,
                                     .range_rate = angles.range_rate,
                                     .light_time = s.tau },
                 .g = angles.elevation - time_frames::mask_elevation( angles.azimuth, st.mask, st.horizon ),
                 .rising = u_dot * s.rho.squaredNorm() - u * rr,
                 .receding = rr };
}

// NOLINTBEGIN(readability-redundant-member-init)
// A sample of the grid: its epoch, its segment, whether it starts a stretch of contiguous segments, its look.
struct Sample
{
    Tdb epoch{};
    std::size_t segment{ 0 };
    bool block_start{ false };
    bool block_end{ false };
    Look look{};
};

// NOLINTEND(readability-redundant-member-init)

class Evaluator
{
public:
    Evaluator( const Orbit& orbit, const Site& site, LightTime light_time )
        : orbit_{ &orbit }
        , site_{ &site }
        , light_time_{ light_time }
    {
    }

    [[nodiscard]] std::expected< Look, Error > operator()( std::size_t segment, const Tdb& t ) const
    {
        const auto s = sight( *orbit_, segment, site_->position, t, light_time_ );
        if ( !s )
        {
            return std::unexpected{ s.error() };
        }
        return look_of( *site_, *s, t );
    }

private:
    const Orbit* orbit_;
    const Site* site_;
    LightTime light_time_;
};

// A root of one of the look's functions between two samples of a segment, to pass_time_tolerance.
[[nodiscard]] inline std::expected< Look, Error > root(
    const Evaluator& at, std::size_t segment, const Tdb& a, const Tdb& b, double fa, double fb,
    double Look::* function )
{
    std::optional< Error > failure;
    bool thrown = false;
    // Brent's method takes a function that does not throw; the evaluation may (it allocates).
    const auto f = [&]( double x ) noexcept -> double
    {
        try
        {
            const auto l = at( segment, after( a, x ) );
            if ( l )
            {
                return ( *l ).*function;
            }
            failure = l.error();
        }
        catch ( ... )
        {
            thrown = true;
        }
        return std::numeric_limits< double >::quiet_NaN();
    };
    constexpr int evaluations = 100;
    const auto r = math::brent_root( f, 0.0, ( b - a ).to_seconds(), fa, fb, pass_time_tolerance, evaluations );
    if ( failure || thrown )
    {
        return std::unexpected{ failure ? *failure : error( "an evaluation failed while locating a root" ) };
    }
    if ( !r.converged )
    {
        return std::unexpected{ error( std::format( "no root found between {} and {}", a, b ) ) };
    }
    return at( segment, after( a, r.x ) );
}

// The stretches of the orbit to sample: each segment inside the window; a stretch of contiguous segments is a block.
// With light time a block is shortened at the end where the satellite's epoch would leave it.
// NOLINTBEGIN(readability-redundant-member-init)
struct Interval
{
    std::size_t segment{ 0 };
    Tdb start{};
    Tdb end{};
    bool block_start{ false };
    bool block_end{ false };
};
// NOLINTEND(readability-redundant-member-init)

[[nodiscard]] inline std::vector< Interval > intervals_of( const Orbit& orbit, const PassSettings& settings )
{
    std::vector< Interval > out;
    const auto& segments = orbit.segments();
    for ( std::size_t k = 0; k < segments.size(); ++k )
    {
        Tdb a = segments[k].start;
        Tdb b = segments[k].stop;
        if ( settings.start && a < *settings.start )
        {
            a = *settings.start;
        }
        if ( settings.end && *settings.end < b )
        {
            b = *settings.end;
        }
        if ( !( a < b ) )
        {
            continue;
        }
        // Two microseconds: each segment covers one beyond its ends (Orbit::covers).
        const bool joined =
            !out.empty() && out.back().segment + 1 == k && !( out.back().end + Duration::from_microseconds( 2 ) < a );
        if ( !out.empty() && !joined )
        {
            out.back().block_end = true;
        }
        out.push_back( Interval{ .segment = k, .start = a, .end = b, .block_start = !joined, .block_end = false } );
    }
    if ( !out.empty() )
    {
        out.back().block_end = true;
    }
    return out;
}

// The light time's margin at a block's end: the satellite's epoch t -+ tau must stay inside the block, which may have
// segments shorter than that at its ends.
[[nodiscard]] inline std::expected< Duration, Error > margin(
    const Orbit& orbit, const Site& site, std::size_t segment, const Tdb& t )
{
    const auto rot = orbit.rotation( t );
    const auto x = orbit.icrf( segment, t );
    if ( !rot || !x )
    {
        return std::unexpected{ rot ? x.error() : rot.error() };
    }
    const double tau = ( x->head< 3 >() - rot->r * site.position ).norm() / time_frames::speed_of_light;
    return seconds_of( tau * 1.001 + 1e-6 );
}

[[nodiscard]] inline std::expected< void, Error > shorten(
    std::vector< Interval >& intervals, const Orbit& orbit, const Site& site, LightTime light_time )
{
    if ( light_time == LightTime::None )
    {
        return {};
    }
    const bool receive = light_time == LightTime::Receive;
    // From the end that is shortened: the block's first interval on, or backward from its last.
    std::optional< Tdb > limit;
    const auto cut = [&]( Interval& i ) -> std::expected< void, Error >
    {
        if ( receive ? i.block_start : i.block_end )
        {
            const auto m = margin( orbit, site, i.segment, receive ? i.start : i.end );
            if ( !m )
            {
                return std::unexpected{ m.error() };
            }
            limit = receive ? i.start + *m : i.end - *m;
        }
        if ( limit && receive && !( *limit < i.start ) )
        {
            i.start = *limit;
            i.block_start = true;
        }
        if ( limit && !receive && !( i.end < *limit ) )
        {
            i.end = *limit;
            i.block_end = true;
        }
        return {};
    };
    for ( std::size_t k = 0; k < intervals.size(); ++k )
    {
        if ( auto r = cut( intervals[receive ? k : intervals.size() - 1 - k] ); !r )
        {
            return r;
        }
    }
    std::erase_if( intervals, []( const Interval& i ) { return !( i.start < i.end ); } );
    return {};
}

// The grid: each interval's start, the multiples of the step from the origin inside it, its end.
[[nodiscard]] inline std::expected< std::vector< Sample >, Error > samples_of(
    const std::vector< Interval >& intervals, const Evaluator& at, const Tdb& origin, const Duration& step )
{
    std::vector< Sample > out;
    const double h = step.to_seconds();
    for ( const Interval& i : intervals )
    {
        const auto add = [&]( const Tdb& t, bool first, bool last ) -> std::expected< void, Error >
        {
            const auto l = at( i.segment, t );
            if ( !l )
            {
                return std::unexpected{ l.error() };
            }
            out.push_back(
                Sample{ .epoch = t,
                        .segment = i.segment,
                        .block_start = first && i.block_start,
                        .block_end = last && i.block_end,
                        .look = *l } );
            return {};
        };
        if ( auto r = add( i.start, true, false ); !r )
        {
            return std::unexpected{ r.error() };
        }
        auto n = static_cast< long long >( std::floor( ( i.start - origin ).to_seconds() / h ) ) + 1;
        for ( Tdb t = after( origin, static_cast< double >( n ) * h ); t < i.end;
              t = after( origin, static_cast< double >( ++n ) * h ) )
        {
            if ( i.start < t )
            {
                if ( auto r = add( t, false, false ); !r )
                {
                    return std::unexpected{ r.error() };
                }
            }
        }
        if ( auto r = add( i.end, false, true ); !r )
        {
            return std::unexpected{ r.error() };
        }
    }
    return out;
}

// A point of a pass's boundary: where g changes sign between samples a and b (a root in one segment, or the epoch
// where two segments meet).
[[nodiscard]] inline std::expected< Look, Error > crossing( const Evaluator& at, const Sample& a, const Sample& b )
{
    if ( a.segment != b.segment || !( a.epoch < b.epoch ) )
    {
        return b.look;
    }
    return root( at, a.segment, a.epoch, b.epoch, a.look.g, b.look.g, &Look::g );
}

// The pass's highest elevation and least range: the roots of their rates between its points, the points themselves
// (the ends, a burn's kink).
struct Extremes
{
    PassPoint highest{};
    PassPoint closest{};
};

[[nodiscard]] inline std::expected< Extremes, Error > extremes_of(
    const Evaluator& at, const std::vector< std::pair< std::size_t, Look > >& points )
{
    Extremes out{ .highest = points.front().second.point, .closest = points.front().second.point };
    const auto consider = [&]( const PassPoint& p )
    {
        if ( p.elevation > out.highest.elevation )
        {
            out.highest = p;
        }
        if ( p.range < out.closest.range )
        {
            out.closest = p;
        }
    };
    for ( std::size_t j = 0; j < points.size(); ++j )
    {
        consider( points[j].second.point );
        if ( j == 0 || points[j - 1].first != points[j].first )
        {
            continue;
        }
        const Look& a = points[j - 1].second;
        const Look& b = points[j].second;
        if ( !( a.point.epoch < b.point.epoch ) )
        {
            continue;
        }
        for ( double Look::* const f : { &Look::rising, &Look::receding } )
        {
            if ( ( a.*f > 0.0 ) != ( b.*f > 0.0 ) )
            {
                const auto r = root( at, points[j].first, a.point.epoch, b.point.epoch, a.*f, b.*f, f );
                if ( !r )
                {
                    return std::unexpected{ r.error() };
                }
                consider( r->point );
            }
        }
    }
    return out;
}

// The passes from the samples, one sample at a time: runs of samples in view, their ends located.
class PassBuilder
{
public:
    explicit PassBuilder( const Evaluator& at )
        : at_{ &at }
    {
    }

    // The next sample; `previous` is the one before it in the same block, none at a block's start.
    [[nodiscard]] std::expected< void, Error > add( const Sample& s, const Sample* previous )
    {
        const bool in = s.look.g > 0.0;
        std::expected< void, Error > r{};
        if ( in && !open_ )
        {
            r = begin( s, previous );
        }
        else if ( in )
        {
            points_.emplace_back( s.segment, s.look );
        }
        else if ( open_ )
        {
            r = previous != nullptr ? end_between( *previous, s ) : close( s.look, true );
        }
        if ( r && open_ && s.block_end )
        {
            r = close( s.look, true ); // the orbit (or a stretch of it) ends inside the pass
        }
        return r;
    }

    [[nodiscard]] std::vector< Pass > passes() && { return std::move( out_ ); }

private:
    [[nodiscard]] std::expected< void, Error > begin( const Sample& s, const Sample* previous )
    {
        open_ = Pass{};
        if ( previous == nullptr )
        {
            open_->start = s.look.point; // the orbit starts inside the pass: no AOS
            points_.emplace_back( s.segment, s.look );
            return {};
        }
        const auto c = crossing( *at_, *previous, s );
        if ( !c )
        {
            return std::unexpected{ c.error() };
        }
        open_->aos = c->point;
        open_->start = c->point;
        points_.emplace_back( s.segment, *c );
        points_.emplace_back( s.segment, s.look );
        return {};
    }

    [[nodiscard]] std::expected< void, Error > end_between( const Sample& previous, const Sample& s )
    {
        const auto c = crossing( *at_, previous, s );
        if ( !c )
        {
            return std::unexpected{ c.error() };
        }
        points_.emplace_back( previous.segment, *c );
        return close( *c, false );
    }

    [[nodiscard]] std::expected< void, Error > close( const Look& end, bool cut )
    {
        Pass pass = open_.value_or( Pass{} );
        open_.reset();
        pass.end = end.point;
        if ( !cut )
        {
            pass.los = end.point;
        }
        const auto e = extremes_of( *at_, points_ );
        points_.clear();
        if ( !e )
        {
            return std::unexpected{ e.error() };
        }
        pass.highest = e->highest;
        pass.closest = e->closest;
        out_.push_back( pass );
        return {};
    }

    const Evaluator* at_;
    std::vector< Pass > out_;
    std::vector< std::pair< std::size_t, Look > > points_;
    std::optional< Pass > open_;
};

[[nodiscard]] inline std::expected< std::vector< Pass >, Error > passes_of(
    const Evaluator& at, const std::vector< Sample >& samples )
{
    PassBuilder builder{ at };
    for ( std::size_t j = 0; j < samples.size(); ++j )
    {
        const Sample* previous = j > 0 && !samples[j].block_start ? &samples[j - 1] : nullptr;
        if ( auto r = builder.add( samples[j], previous ); !r )
        {
            return std::unexpected{ r.error() };
        }
    }
    return std::move( builder ).passes();
}

} // namespace detail::passes_impl

// Spec 0022 (4): what the station sees at t, with the light time asked for; `segment` is where t lies (orbit.covering).
[[nodiscard]] inline std::expected< PassPoint, Error > look_at(
    const Orbit& orbit, const Station& station, std::size_t segment, const Tdb& t, LightTime light_time )
{
    const detail::passes_impl::Site site = detail::passes_impl::site_of( station );
    const auto l = detail::passes_impl::Evaluator{ orbit, site, light_time }( segment, t );
    if ( !l )
    {
        return std::unexpected{ l.error() };
    }
    return l->point;
}

// Spec 0022, "The method": the station's passes over the orbit (inside the settings' window), in time order.
[[nodiscard]] std::expected< std::vector< Pass >, Error > find_passes(
    const Orbit& orbit, const Station& station, const PassSettings& settings = {} );

} // namespace lunorbit::products
