// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Orbit events (spec 0024): the eclipses by the Earth (penumbra and umbra, the contacts of spec 0014), the node
// crossings with their longitude, local apparent solar time and beta angle, the orbits from ascending node to
// ascending node with their time in eclipse, and the ground track. Each function is sampled over the orbit's
// segments and its sign changes are located by Brent's method to event_time_tolerance; never across a segment's
// break.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <format>
#include <limits>
#include <numbers>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "lunorbit/dynamics/drag.hpp"
#include "lunorbit/dynamics/srp.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/roots.hpp"
#include "lunorbit/math/vector_ops.hpp"
#include "lunorbit/products/host/orbit.hpp"
#include "lunorbit/products/host/passes.hpp"
#include "lunorbit/time_frames/host/spk_kernels.hpp"
#include "lunorbit/time_frames/station.hpp"

namespace lunorbit::products
{

// Spec 0024 (2): the radii of the Sun and of the Earth as the shadow's occulter (a sphere of the equatorial radius,
// as the radiation pressure of spec 0014 has it) [km].
inline constexpr double sun_radius = 695700.0;
inline constexpr double earth_shadow_radius = 6378.137;
inline constexpr double event_time_tolerance = 1e-3; // [s]

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
struct EventSettings
{
    Duration step{ Duration::from_seconds( 10 ) }; // the sampling step
    std::optional< Tdb > start{};                  // none: the orbit's start
    std::optional< Tdb > end{};                    // none: the orbit's end
    std::int32_t first_orbit{ 1 };                 // the number of the orbit the first ascending node begins
};

// An eclipse: a stretch with g_o < 0 (spec 0024 (3)). The contacts it has; `start` and `end` are the penumbra's or,
// for an eclipse cut by the orbit's ends or a break, the cut.
struct Eclipse
{
    std::optional< Tdb > penumbra_start{};
    std::optional< Tdb > umbra_start{};
    std::optional< Tdb > umbra_end{};
    std::optional< Tdb > penumbra_end{};
    Tdb start{};
    Tdb end{};
    bool cut_start{ false };
    bool cut_end{ false };
    double duration{ 0.0 };       // [s]
    double umbra_duration{ 0.0 }; // [s]
    // The umbra's stretch inside it, cut like the eclipse (none: it never reaches the umbra).
    std::optional< std::pair< Tdb, Tdb > > umbra{};
};

// A node crossing (spec 0024 (4)-(7)).
struct Node
{
    Tdb epoch{};
    bool ascending{ false };
    double longitude{ 0.0 };        // rad, east, ITRF
    double local_solar_time{ 0.0 }; // h, apparent
    double beta{ 0.0 };             // rad
    std::int32_t orbit{ 0 };        // the number of the orbit it lies in (an ascending node begins one)
};

// An orbit from an ascending node to the next.
struct Revolution
{
    std::int32_t number{ 0 };
    Tdb start{};
    Tdb end{};
    double period{ 0.0 };       // [s]
    double eclipse{ 0.0 };      // [s] with g_o < 0
    double umbra{ 0.0 };        // [s] with g_i < 0
    double sunlit_share{ 0.0 }; // 1 - eclipse / period
    double beta{ 0.0 };         // rad, at its start
};

// Spec 0024 (8), (9).
struct GroundPoint
{
    Tdb epoch{};
    double latitude{ 0.0 };  // rad, geodetic
    double longitude{ 0.0 }; // rad, east
    double height{ 0.0 };    // km above WGS84
    double sun_fraction{ 0.0 };
};

struct OrbitEvents
{
    std::vector< Eclipse > eclipses{};
    std::vector< Node > nodes{};
    std::vector< Revolution > orbits{};
};
// NOLINTEND(readability-redundant-member-init)

namespace detail::events_impl
{

using passes_impl::after;
using passes_impl::Interval;

[[nodiscard]] inline Error error( std::string message )
{
    return Error{ .component = "products.events", .message = std::move( message ) };
}

inline constexpr std::int32_t sun_id = 10;
inline constexpr std::int32_t earth_id = 399;

// Spec 0024 (1): the Sun relative to the Earth's centre in ICRF [km], geometric.
[[nodiscard]] inline std::expected< Vec3d, Error > sun( const time_frames::SpkKernels& kernels, const Tdb& t )
{
    const auto s = kernels.state( sun_id, earth_id, t, 0.0 );
    if ( !s )
    {
        return std::unexpected{ s.error() };
    }
    return Vec3d{ ( *s )[0], ( *s )[1], ( *s )[2] };
}

// The three functions whose zeros are the events: g_o, g_i (spec 0024 (3)) and the ITRF z (4).
struct Functions
{
    double outer{ 0.0 };
    double inner{ 0.0 };
    double z{ 0.0 };
};

[[nodiscard]] inline std::expected< Functions, Error > functions(
    const Orbit& orbit, const time_frames::SpkKernels& kernels, std::size_t segment, const Tdb& t )
{
    const auto x = orbit.icrf( segment, t );
    if ( !x )
    {
        return std::unexpected{ x.error() };
    }
    const auto e = orbit.itrf( segment, t );
    if ( !e )
    {
        return std::unexpected{ e.error() };
    }
    const auto s = sun( kernels, t );
    if ( !s )
    {
        return std::unexpected{ s.error() };
    }
    const Vec3d r = x->head< 3 >();
    const auto c = dynamics::contacts< double >( *s - r, -r, sun_radius, earth_shadow_radius );
    return Functions{ .outer = c.outer, .inner = c.inner, .z = ( *e )[2] };
}

// A zero of one of the functions between two samples of a segment.
[[nodiscard]] inline std::expected< Tdb, Error > root(
    const Orbit& orbit, const time_frames::SpkKernels& kernels, std::size_t segment, const Tdb& a, const Tdb& b,
    double fa, double fb, double Functions::* function )
{
    std::optional< Error > failure;
    bool thrown = false;
    // Brent's method takes a function that does not throw; the evaluation may (it allocates).
    const auto f = [&]( double x ) noexcept -> double
    {
        try
        {
            const auto v = functions( orbit, kernels, segment, after( a, x ) );
            if ( v )
            {
                return ( *v ).*function;
            }
            failure = v.error();
        }
        catch ( ... )
        {
            thrown = true;
        }
        return std::numeric_limits< double >::quiet_NaN();
    };
    constexpr int evaluations = 100;
    const auto r = math::brent_root( f, 0.0, ( b - a ).to_seconds(), fa, fb, event_time_tolerance, evaluations );
    if ( failure || thrown )
    {
        return std::unexpected{ failure ? *failure : error( "an evaluation failed while locating an event" ) };
    }
    if ( !r.converged )
    {
        return std::unexpected{ error( std::format( "no event found between {} and {}", a, b ) ) };
    }
    return after( a, r.x );
}

enum class Kind : std::uint8_t
{
    Outer,
    Inner,
    Node,
};

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
// A zero: which function, when, and whether the function rises through it.
struct Crossing
{
    Kind kind{ Kind::Outer };
    Tdb epoch{};
    bool rising{ false };
    std::size_t segment{ 0 };
};

// A stretch of contiguous segments, with the functions at its start and its crossings in time order.
struct Block
{
    Tdb start{};
    Tdb end{};
    Functions first{};
    std::vector< Crossing > crossings{};
};
// NOLINTEND(readability-redundant-member-init)

// The zeros of the three functions between two samples a and b of a segment, added to `out`.
[[nodiscard]] inline std::expected< void, Error > add_crossings(
    const Orbit& orbit, const time_frames::SpkKernels& kernels, std::size_t segment, const Tdb& a, const Tdb& b,
    const Functions& fa, const Functions& fb, std::vector< Crossing >& out )
{
    for ( const auto& [kind, function] :
          { std::pair{ Kind::Outer, &Functions::outer }, std::pair{ Kind::Inner, &Functions::inner },
            std::pair{ Kind::Node, &Functions::z } } )
    {
        const double va = fa.*function;
        const double vb = fb.*function;
        // A zero at a sample belongs to the step that ends at it.
        if ( ( va < 0.0 && vb >= 0.0 ) || ( va > 0.0 && vb <= 0.0 ) )
        {
            const auto t = root( orbit, kernels, segment, a, b, va, vb, function );
            if ( !t )
            {
                return std::unexpected{ t.error() };
            }
            out.push_back( Crossing{ .kind = kind, .epoch = *t, .rising = vb > va, .segment = segment } );
        }
    }
    return {};
}

[[nodiscard]] inline std::expected< std::vector< Block >, Error > blocks_of(
    const Orbit& orbit, const time_frames::SpkKernels& kernels, const EventSettings& settings )
{
    const auto intervals =
        passes_impl::intervals_of( orbit, PassSettings{ .start = settings.start, .end = settings.end } );
    if ( intervals.empty() )
    {
        return std::unexpected{ error( "the window holds nothing of the orbit" ) };
    }
    const double h = settings.step.to_seconds();
    if ( !( h > 0.0 ) )
    {
        return std::unexpected{ error( "the step must be positive" ) };
    }
    std::vector< Block > out;
    for ( const Interval& i : intervals )
    {
        const auto first = functions( orbit, kernels, i.segment, i.start );
        if ( !first )
        {
            return std::unexpected{ first.error() };
        }
        if ( i.block_start )
        {
            out.push_back( Block{ .start = i.start, .end = i.end, .first = *first } );
        }
        Block& block = out.back();
        block.end = i.end;
        Tdb a = i.start;
        Functions fa = *first;
        const double length = ( i.end - i.start ).to_seconds();
        for ( long long n = 1; a < i.end; ++n )
        {
            const double offset = static_cast< double >( n ) * h;
            const Tdb b = offset < length ? after( i.start, offset ) : i.end;
            const auto fb = functions( orbit, kernels, i.segment, b );
            if ( !fb )
            {
                return std::unexpected{ fb.error() };
            }
            if ( auto r = add_crossings( orbit, kernels, i.segment, a, b, fa, *fb, block.crossings ); !r )
            {
                return std::unexpected{ r.error() };
            }
            a = b;
            fa = *fb;
        }
        std::ranges::stable_sort(
            block.crossings, []( const Crossing& x, const Crossing& y ) { return x.epoch < y.epoch; } );
    }
    return out;
}

inline void finish( Eclipse& e )
{
    e.duration = ( e.end - e.start ).to_seconds();
    e.umbra_duration = e.umbra ? ( e.umbra->second - e.umbra->first ).to_seconds() : 0.0;
}

// The eclipses of a block: from the state at its start through its contacts to its end.
inline void eclipses_of( const Block& block, std::vector< Eclipse >& out )
{
    std::optional< Eclipse > current;
    if ( block.first.outer < 0.0 )
    {
        current = Eclipse{ .start = block.start, .cut_start = true };
        if ( block.first.inner < 0.0 )
        {
            current->umbra = std::pair{ block.start, block.start };
        }
    }
    for ( const Crossing& c : block.crossings )
    {
        if ( c.kind == Kind::Outer && !c.rising )
        {
            current = Eclipse{ .penumbra_start = c.epoch, .start = c.epoch };
        }
        else if ( c.kind == Kind::Inner && current )
        {
            if ( !c.rising )
            {
                current->umbra_start = c.epoch;
                current->umbra = std::pair{ c.epoch, c.epoch };
            }
            else
            {
                current->umbra_end = c.epoch;
                if ( current->umbra )
                {
                    current->umbra->second = c.epoch;
                }
            }
        }
        else if ( c.kind == Kind::Outer && current )
        {
            current->penumbra_end = c.epoch;
            current->end = c.epoch;
            finish( *current );
            out.push_back( *current );
            current.reset();
        }
    }
    if ( current )
    {
        current->end = block.end;
        current->cut_end = true;
        if ( current->umbra && !current->umbra_end )
        {
            current->umbra->second = block.end; // still in the umbra at the cut
        }
        finish( *current );
        out.push_back( *current );
    }
}

[[nodiscard]] inline std::expected< Node, Error > node_of(
    const Orbit& orbit, const time_frames::SpkKernels& kernels, const Crossing& c )
{
    const auto x = orbit.icrf( c.segment, c.epoch );
    if ( !x )
    {
        return std::unexpected{ x.error() };
    }
    const auto e = orbit.itrf( c.segment, c.epoch );
    if ( !e )
    {
        return std::unexpected{ e.error() };
    }
    const auto s = sun( kernels, c.epoch );
    if ( !s )
    {
        return std::unexpected{ s.error() };
    }
    const auto rotation = orbit.rotation( c.epoch );
    if ( !rotation )
    {
        return std::unexpected{ rotation.error() };
    }
    const Vec3d s_itrf = rotation->r.transpose() * *s;
    const double longitude = std::atan2( ( *e )[1], ( *e )[0] );
    // Spec 0024 (6).
    double lst = 12.0 + ( longitude - std::atan2( s_itrf[1], s_itrf[0] ) ) * 12.0 / std::numbers::pi;
    lst -= 24.0 * std::floor( lst / 24.0 );
    // (7).
    const Vec3d position = x->head< 3 >();
    const Vec3d velocity = x->tail< 3 >();
    const Vec3d h = cross( position, velocity );
    const double beta = std::asin( std::clamp( s->dot( h ) / ( s->norm() * h.norm() ), -1.0, 1.0 ) );
    return Node{
        .epoch = c.epoch, .ascending = c.rising, .longitude = longitude, .local_solar_time = lst, .beta = beta
    };
}

// The length of [ a, b ] inside [ from, to ] [s].
[[nodiscard]] inline double overlap( const Tdb& a, const Tdb& b, const Tdb& from, const Tdb& to )
{
    const Tdb lo = a < from ? from : a;
    const Tdb hi = to < b ? to : b;
    return lo < hi ? ( hi - lo ).to_seconds() : 0.0;
}

} // namespace detail::events_impl

// The events of an orbit (spec 0024): its eclipses, its node crossings and its orbits, in time order. The orbit
// needs its Earth orientation (the nodes are those of the ITRF equator); `kernels` hold the Sun and the Earth.
[[nodiscard]] std::expected< OrbitEvents, Error > find_orbit_events(
    const Orbit& orbit, const time_frames::SpkKernels& kernels, const EventSettings& settings = {} );

// Spec 0024 (8), (9): the ground point under the satellite at t, and the fraction of the Sun's disc it sees.
[[nodiscard]] inline std::expected< GroundPoint, Error > ground_point(
    const Orbit& orbit, const time_frames::SpkKernels& kernels, std::size_t segment, const Tdb& t )
{
    namespace impl = detail::events_impl;
    const auto x = orbit.icrf( segment, t );
    if ( !x )
    {
        return std::unexpected{ x.error() };
    }
    const auto e = orbit.itrf( segment, t );
    if ( !e )
    {
        return std::unexpected{ e.error() };
    }
    const auto s = impl::sun( kernels, t );
    if ( !s )
    {
        return std::unexpected{ s.error() };
    }
    const Vec3d r = x->head< 3 >();
    const Vec3d p = e->head< 3 >();
    const auto g = dynamics::geodetic_point< double >(
        p, dynamics::Ellipsoid{ .equatorial_radius = time_frames::wgs84.equatorial_radius,
                                .flattening = time_frames::wgs84.flattening } );
    return GroundPoint{ .epoch = t,
                        .latitude = std::atan2( g.sin_latitude, g.cos_latitude ),
                        .longitude = std::atan2( p[1], p[0] ),
                        .height = g.height,
                        .sun_fraction =
                            dynamics::shadow_factor< double >( *s - r, -r, sun_radius, earth_shadow_radius ) };
}

// The ground track: from each segment's start inside the window every `step`, and at its end.
[[nodiscard]] std::expected< std::vector< GroundPoint >, Error > ground_track(
    const Orbit& orbit, const time_frames::SpkKernels& kernels, const Duration& step,
    const std::optional< Tdb >& start = {}, const std::optional< Tdb >& end = {} );

} // namespace lunorbit::products
