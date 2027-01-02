// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// A spacecraft about another body as the Earth's stations see it (spec 0043, "About another body").
#include "lunorbit/estimation/host/geocentric.hpp"

#include <algorithm>
#include <cstdint>
#include <format>
#include <string>

#include "lunorbit/dynamics/host/trajectory_flight.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/host/format.hpp"

namespace lunorbit::estimation
{

namespace
{

constexpr double speed_of_light = 299792.458; // [km/s]
constexpr double c2 = speed_of_light * speed_of_light;
constexpr double sun_gm = 1.32712440041279419e11; // [km^3/s^2]
constexpr double tcb_rate = 1.550519768e-8;       // L_B, TDB's seconds and kilometres against TCB's
constexpr double tcg_rate = 6.969290134e-10;      // L_G, TT's against TCG's
constexpr double farthest = 1e7;                  // [km] from the Earth: the Sun's tide on the light is 0.2 m there
constexpr std::int32_t barycentre_id = 0;         // NAIF's
constexpr std::int32_t sun_id = 10;
constexpr std::int32_t earth_id = 399;

[[nodiscard]] std::unexpected< Error > fail( std::string message )
{
    return std::unexpected{ Error{ .component = "estimation.geocentric", .message = std::move( message ) } };
}

[[nodiscard]] const dynamics::UniverseBody* body_of(
    const dynamics::UniverseDescription& universe, std::string_view name )
{
    const auto found = std::ranges::find( universe.bodies, name, &dynamics::UniverseBody::name );
    return found == universe.bodies.end() ? nullptr : &*found;
}

// The universe's ephemerides, from its models where it has them.
[[nodiscard]] std::expected< std::shared_ptr< const time_frames::SpkKernels >, Error > ephemerides(
    const dynamics::UniverseDescription& universe, const std::shared_ptr< dynamics::FlightModels >& models )
{
    return dynamics::kept_ephemerides( universe, models ? *models : *std::make_shared< dynamics::FlightModels >() );
}

[[nodiscard]] std::expected< dynamics::BodyChain, Error > chain(
    const std::shared_ptr< const time_frames::SpkKernels >& kernels, std::int32_t target, std::int32_t center,
    std::string target_name, std::string center_name )
{
    auto out =
        dynamics::BodyChain::resolve( kernels, target, center, std::move( target_name ), std::move( center_name ) );
    return out ? std::expected< dynamics::BodyChain, Error >{ std::move( *out ) } : fail( std::move( out.error() ) );
}

// A body of the universe by its name, with its NAIF id.
[[nodiscard]] std::expected< const dynamics::UniverseBody*, Error > named_body(
    const dynamics::UniverseDescription& universe, std::string_view name )
{
    const dynamics::UniverseBody* const b = body_of( universe, name );
    if ( b == nullptr )
    {
        return fail( std::format( "no body named '{}' in the universe", name ) );
    }
    if ( !b->naif_id )
    {
        return fail( std::format( "the body '{}' has no naif_id, by which the ephemerides have it", name ) );
    }
    return b;
}

} // namespace

double geocentric_delay( const Vec3d& r, const EarthMotion& earth ) noexcept
{
    return earth.velocity.dot( r ) / c2;
}

Vec6d geocentric_state( const Vec6d& r, const EarthMotion& earth ) noexcept
{
    const Vec3d x = r.head< 3 >();
    const Vec3d v = r.tail< 3 >();
    const Vec3d& speed = earth.velocity;
    const Vec3d& turn = earth.acceleration;
    const double longer = tcb_rate - tcg_rate + earth.potential / c2;
    Vec6d out;
    out.head< 3 >() =
        x + longer * x + ( 0.5 * speed.dot( x ) * speed + turn.dot( x ) * x - 0.5 * x.squaredNorm() * turn ) / c2;
    // Its rate by the geocentric time, that of the epoch it is read at with it.
    out.tail< 3 >() = v + ( longer + ( speed.dot( v ) + turn.dot( x ) ) / c2 ) * v +
                      ( 0.5 * ( speed.dot( v ) + turn.dot( x ) ) * speed + 0.5 * speed.dot( x ) * turn +
                        turn.dot( v ) * x + turn.dot( x ) * v - x.dot( v ) * turn ) /
                          c2;
    return out;
}

StateAt geocentric_states( StateAt about_earth, EarthMotionAt earth )
{
    return [at = std::move( about_earth ), motion = std::move( earth )]( const Tdb& t ) -> std::expected< Vec6d, Error >
    {
        const auto e = motion( t );
        if ( !e )
        {
            return std::unexpected{ e.error() };
        }
        const auto now = at( t );
        if ( !now )
        {
            return now;
        }
        if ( const double distance = now->head< 3 >().norm(); !( distance <= farthest ) )
        {
            return fail(
                std::format(
                    "a spacecraft {:.3g} km from the Earth at {}: its light times are solved up to {:.0g} km", distance,
                    t, farthest ) );
        }
        const auto later = time_frames::Duration::nearest( geocentric_delay( now->head< 3 >(), *e ) );
        if ( !later )
        {
            return fail( std::format( "a state about the Earth that is no number at {}", t ) );
        }
        if ( const auto read = at( t + *later ) )
        {
            return geocentric_state( *read, *e );
        }
        // An orbit's first or last moment: what is missing of it from as far on the other side.
        const auto other = at( t - *later );
        return other ? std::expected< Vec6d, Error >{ geocentric_state( 2.0 * *now - *other, *e ) } : other;
    };
}

std::expected< Geocentre, Error > Geocentre::from(
    const dynamics::UniverseDescription& universe, std::string_view center,
    const std::shared_ptr< dynamics::FlightModels >& models )
{
    const auto body = named_body( universe, center );
    if ( !body )
    {
        return std::unexpected{ body.error() };
    }
    const auto kernels = ephemerides( universe, models );
    if ( !kernels )
    {
        return std::unexpected{ kernels.error() };
    }
    std::optional< dynamics::BodyChain > about;
    if ( ( *body )->naif_id != earth_id )
    {
        auto c = chain( *kernels, ( *body )->naif_id.value_or( 0 ), earth_id, std::string{ center }, "the Earth" );
        if ( !c )
        {
            return std::unexpected{ std::move( c.error() ) };
        }
        about = std::move( *c );
    }
    auto earth = chain( *kernels, earth_id, barycentre_id, "the Earth", "the Solar System's barycentre" );
    if ( !earth )
    {
        return std::unexpected{ std::move( earth.error() ) };
    }
    auto sun = chain( *kernels, sun_id, earth_id, "the Sun", "the Earth" );
    if ( !sun )
    {
        return std::unexpected{ std::move( sun.error() ) };
    }
    return Geocentre{ std::make_shared< const Chains >( std::move( about ), std::move( *earth ), std::move( *sun ) ) };
}

std::expected< Vec6d, Error > Geocentre::about_earth( const Chains& c, const Tdb& t, const Vec6d& x )
{
    if ( !c.center )
    {
        return x;
    }
    const auto b = c.center->state( t, 0.0 );
    return b ? std::expected< Vec6d, Error >{ x + *b } : fail( b.error() );
}

std::expected< Vec6d, Error > Geocentre::about_earth( const Tdb& t, const Vec6d& x ) const
{
    return about_earth( *chains_, t, x );
}

std::expected< EarthMotion, Error > Geocentre::motion( const Chains& c, const Tdb& t )
{
    using Along = math::Dual< double, math::Static< 1 > >;
    Along dt{ 0.0 };
    dt.d[0] = 1.0;
    const auto earth = c.earth.state( t, dt );
    const auto sun = c.sun.state( t, 0.0 );
    if ( !earth || !sun )
    {
        return fail( earth ? sun.error() : earth.error() );
    }
    EarthMotion out{ .potential = sun_gm / sun->head< 3 >().norm() };
    for ( int i = 0; i < 3; ++i )
    {
        out.velocity[i] = ( *earth )[i + 3].v;
        out.acceleration[i] = ( *earth )[i + 3].d[0];
    }
    return out;
}

StateAt Geocentre::seen( StateAt orbit ) const
{
    return geocentric_states(
        [chains = chains_, orbit = std::move( orbit )]( const Tdb& t )
        {
            auto x = orbit( t );
            return x ? about_earth( *chains, t, *x ) : x;
        },
        [chains = chains_]( const Tdb& t ) { return motion( *chains, t ); } );
}

std::expected< Occulter, Error > occulter(
    const dynamics::UniverseDescription& universe, std::string_view body,
    const std::shared_ptr< dynamics::FlightModels >& models )
{
    const auto b = named_body( universe, body );
    if ( !b )
    {
        return std::unexpected{ b.error() };
    }
    const auto& shape = ( *b )->shape;
    const double radius = shape ? shape->equatorial_radius : ( *b )->radius.value_or( 0.0 );
    if ( !( radius > 0.0 ) )
    {
        return fail(
            std::format(
                "the body '{}' has no shape and no radius: how much of the sky it hides is not known; give it one, or "
                "hide nothing (hidden_by, in Python () )",
                body ) );
    }
    const auto kernels = ephemerides( universe, models );
    if ( !kernels )
    {
        return std::unexpected{ kernels.error() };
    }
    auto c = chain( *kernels, ( *b )->naif_id.value_or( 0 ), earth_id, std::string{ body }, "the Earth" );
    if ( !c )
    {
        return std::unexpected{ std::move( c.error() ) };
    }
    return Occulter{ .center = [held = std::make_shared< const dynamics::BodyChain >( std::move( *c ) )](
                                   const Tdb& t ) -> std::expected< Vec3d, Error >
                     {
                         const auto x = held->state( t, 0.0 );
                         return x ? std::expected< Vec3d, Error >{ x->head< 3 >() } : fail( x.error() );
                     },
                     .radius = radius };
}

} // namespace lunorbit::estimation
