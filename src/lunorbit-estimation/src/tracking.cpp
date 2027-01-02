// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Tracking from ground stations (spec 0043): the light times of a signal's way up and down, and what is measured of it.
#include "lunorbit/estimation/host/tracking.hpp"

#include <cmath>
#include <format>
#include <numbers>
#include <utility>

#include "lunorbit/estimation/host/troposphere.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/vector_ops.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/host/format.hpp"

namespace lunorbit::estimation
{

namespace
{

using time_frames::speed_of_light;
using Local = math::Dual< double, math::Static< 6 > >;

// Newton's steps on a light time: each leaves an error of the order of ( v / c )^2 of the one before.
constexpr int light_time_steps = 10;
constexpr double light_time_tolerance = 1e-15; // [s]
constexpr double longest_count = 86400.0;      // [s]

// A range rate's count, zero the instant's; false for a NaN.
[[nodiscard]] bool a_count( double seconds )
{
    return seconds >= 0.0 && seconds <= longest_count;
}

[[nodiscard]] Error error( std::string message )
{
    return Error{ .component = "estimation.tracking", .message = std::move( message ) };
}

[[nodiscard]] Tdb before( const Tdb& t, double seconds )
{
    const auto d = time_frames::Duration::nearest( -seconds );
    return d ? t + *d : t;
}

// A station's place and velocity in ICRF's axes at an epoch, with the rotation ITRF -> ICRF there.
struct Placed
{
    Vec3d r{ Vec3d::Zero() };
    Vec3d v{ Vec3d::Zero() };
    Mat3d rotation{ Mat3d::Identity() };
    Mat3d rotation_rate{ Mat3d::Zero() };
};

[[nodiscard]] std::expected< Placed, Error > placed(
    const time_frames::EarthOrientationTable& table, const TrackingStation& s, const Tdb& t )
{
    const auto rot = time_frames::itrf_to_icrf( table, t );
    if ( !rot )
    {
        return std::unexpected{ error( std::format( "no Earth orientation at {}: {}", t, describe( rot.error() ) ) ) };
    }
    return Placed{
        .r = rot->r * s.position, .v = rot->r_dot * s.position, .rotation = rot->r, .rotation_rate = rot->r_dot
    };
}

// A signal's way solved, (1) and (2): it was received at t, met the spacecraft `down` before, and was sent up `up`
// before that.
struct Way
{
    Tdb met;
    Vec6d x{ Vec6d::Zero() };
    double down{ 0.0 };
    double up{ 0.0 };
    Placed receiver{};
    Placed sender{};
};

[[nodiscard]] std::expected< Way, Error > way_of(
    const time_frames::EarthOrientationTable& table, const TrackingStation& receiver, const TrackingStation* sender,
    const Tdb& t, const StateAt& at )
{
    const auto s = placed( table, receiver, t );
    if ( !s )
    {
        return std::unexpected{ s.error() };
    }
    Way out{ .met = {}, .receiver = *s };
    for ( int k = 0; k < light_time_steps; ++k )
    {
        out.met = before( t, out.down );
        const auto x = at( out.met );
        if ( !x )
        {
            return std::unexpected{ x.error() };
        }
        out.x = *x;
        const Vec3d rho = out.x.head< 3 >() - s->r;
        const double d = rho.norm();
        const double step = ( d - speed_of_light * out.down ) / ( speed_of_light + rho.dot( out.x.tail< 3 >() ) / d );
        if ( std::abs( step ) <= light_time_tolerance )
        {
            break;
        }
        out.down += step;
    }
    if ( sender == nullptr )
    {
        return out;
    }
    out.up = out.down;
    for ( int k = 0; k < light_time_steps; ++k )
    {
        const auto u = placed( table, *sender, before( out.met, out.up ) );
        if ( !u )
        {
            return std::unexpected{ u.error() };
        }
        out.sender = *u;
        const Vec3d rho = out.x.head< 3 >() - u->r;
        const double d = rho.norm();
        const double step = ( d - speed_of_light * out.up ) / ( speed_of_light - rho.dot( u->v ) / d );
        if ( std::abs( step ) <= light_time_tolerance )
        {
            break;
        }
        out.up += step;
    }
    return out;
}

// The way for a state near the one it was solved for, in duals of that state: one more Newton step of (1) and (2),
// which leaves the values and gives the light times' partials (6), (7) by the implicit function theorem.
struct Near
{
    Vec3< Local > v;    // the spacecraft's velocity where the signal met it
    Vec3< Local > down; // from the receiver to the spacecraft
    Vec3< Local > up;   // from the sender
    Local a;            // the light times
    Local b;
};

[[nodiscard]] Near near_of( const Way& w )
{
    Vec< Local, 6 > x;
    for ( int i = 0; i < 6; ++i )
    {
        x[i] = Local{ w.x[i] };
        x[i].d[static_cast< std::size_t >( i )] = 1.0;
    }
    Near out;
    out.v = x.tail< 3 >();
    Vec3< Local > rho;
    for ( int i = 0; i < 3; ++i )
    {
        rho[i] = x[i] - w.receiver.r[i];
    }
    const Vec3d n = math::values( rho ).normalized();
    const Local da = ( math::norm( rho ) - speed_of_light * w.down ) / ( speed_of_light + n.dot( w.x.tail< 3 >() ) );
    out.a = w.down + da;
    for ( int i = 0; i < 3; ++i )
    {
        const Local r = x[i] - out.v[i] * da; // met so much earlier
        out.down[i] = r - w.receiver.r[i];
        out.up[i] = r - ( w.sender.r[i] - w.sender.v[i] * da );
    }
    const Vec3d m = math::values( out.up ).normalized();
    const Local db = ( math::norm( out.up ) - speed_of_light * w.up ) / ( speed_of_light - m.dot( w.sender.v ) );
    out.b = w.up + db;
    for ( int i = 0; i < 3; ++i )
    {
        out.up[i] = out.up[i] + w.sender.v[i] * db;
    }
    return out;
}

[[nodiscard]] Vec6d gradient_of( const Local& y )
{
    Vec6d out;
    for ( int i = 0; i < 6; ++i )
    {
        out[i] = y.d[static_cast< std::size_t >( i )];
    }
    return out;
}

// (3): half the way up and down.
[[nodiscard]] Local two_way( const Near& s )
{
    return 0.5 * speed_of_light * ( s.a + s.b );
}

// The air above a station at an epoch.
[[nodiscard]] Air air_over( const TrackingStation& s, const Tdb& t )
{
    constexpr double year = 365.25;
    const double days = ( t - Tdb{} ).to_seconds() / 86400.0; // from 2000-01-01
    return climate( s.place.latitude, s.place.height, 1.0 + days - year * std::floor( days / year ) );
}

// The sine of the elevation of a way `rho` from a station.
[[nodiscard]] Local sine_of( const Vec3< Local >& rho, const Placed& at, const TrackingStation& s )
{
    const Vec3d up = at.rotation * s.axes.up;
    return ( rho[0] * up[0] + rho[1] * up[1] + rho[2] * up[2] ) / math::norm( rho );
}

// The air's delay of a way [km], and its rate where the way changes by `rate`, both by the epoch of reception. The
// light's longer time moves nothing else: 25 m of it are 0.1 us, in which a spacecraft goes a millimetre.
[[nodiscard]] Local delay_of( const Vec3< Local >& rho, const Placed& at, const TrackingStation& s, const Tdb& t )
{
    return path_delay( air_over( s, t ), sine_of( rho, at, s ) );
}

[[nodiscard]] Local delay_rate_of(
    const Vec3< Local >& rho, const Vec3< Local >& rate, const Local& turned, const Placed& at,
    const TrackingStation& s, const Tdb& t )
{
    const Vec3d up = at.rotation * s.axes.up;
    const Vec3d up_rate = at.rotation_rate * s.axes.up;
    const Local d = math::norm( rho );
    const Local sine = sine_of( rho, at, s );
    Local sine_rate{ 0.0 };
    for ( int i = 0; i < 3; ++i )
    {
        // ( n . u )' with n' = ( rho' - n ( n . rho' ) ) / d; the station's vertical turns with its own time.
        const Local n = rho[i] / d;
        sine_rate = sine_rate + rate[i] * ( up[i] - n * sine ) / d + n * up_rate[i] * turned;
    }
    math::Dual< Local, math::Static< 1 > > along{ sine };
    along.d[0] = sine_rate;
    return path_delay( air_over( s, t ), along ).d[0];
}

// (5) for a count of no length: the rate of (3) by the epoch of reception, from (1) and (2) differentiated. Its
// partials take the spacecraft's velocity as held over the change of the light time (the acceleration's part is below
// 1e-5 of them).
struct InstantRate
{
    Local value;
    Local a; // the light times' rates
    Local b;
};

[[nodiscard]] InstantRate instant_rate( const Way& w, const Near& s )
{
    const Local down = math::norm( s.down );
    const Local up = math::norm( s.up );
    Local nv{ 0.0 }; // n . v
    Local ns{ 0.0 }; // n . S'
    Local mv{ 0.0 };
    Local ms{ 0.0 };
    for ( int i = 0; i < 3; ++i )
    {
        nv = nv + s.down[i] / down * s.v[i];
        ns = ns + s.down[i] / down * w.receiver.v[i];
        mv = mv + s.up[i] / up * s.v[i];
        ms = ms + s.up[i] / up * w.sender.v[i];
    }
    const Local a = ( nv - ns ) / ( speed_of_light + nv );
    const Local b = ( mv - ms ) * ( 1.0 - a ) / ( speed_of_light - ms );
    return { .value = 0.5 * speed_of_light * ( a + b ), .a = a, .b = b };
}

// What the air adds to (3), half the delays down and up, and to the instant's rate of it.
[[nodiscard]] Local two_way_delay(
    const Way& w, const Near& s, const TrackingStation& receiver, const TrackingStation& sender, const Tdb& t )
{
    return 0.5 * ( delay_of( s.down, w.receiver, receiver, t ) + delay_of( s.up, w.sender, sender, t ) );
}

[[nodiscard]] Local two_way_delay_rate(
    const Way& w, const Near& s, const InstantRate& y, const TrackingStation& receiver, const TrackingStation& sender,
    const Tdb& t )
{
    const Local met = 1.0 - y.a;  // the epoch of meeting by that of reception
    const Local sent = met - y.b; // and that of sending
    Vec3< Local > down;
    Vec3< Local > up;
    for ( int i = 0; i < 3; ++i )
    {
        down[i] = s.v[i] * met - w.receiver.v[i];
        up[i] = s.v[i] * met - w.sender.v[i] * sent;
    }
    return 0.5 * ( delay_rate_of( s.down, down, Local{ 1.0 }, w.receiver, receiver, t ) +
                   delay_rate_of( s.up, up, sent, w.sender, sender, t ) );
}

// The spacecraft's place from the receiver in its own axes: the azimuth and the elevation.
[[nodiscard]] time_frames::LookAngles< Local > look( const Way& w, const Near& s, const TrackingStation& station )
{
    Vec3< Local > rho; // in ITRF's axes
    for ( int i = 0; i < 3; ++i )
    {
        rho[i] = w.receiver.rotation( 0, i ) * s.down[0] + w.receiver.rotation( 1, i ) * s.down[1] +
                 w.receiver.rotation( 2, i ) * s.down[2];
    }
    const Vec3< Local > none{ Local{ 0.0 }, Local{ 0.0 }, Local{ 0.0 } };
    time_frames::Topocentric< Local > axes;
    for ( int i = 0; i < 3; ++i )
    {
        axes.east[i] = Local{ station.axes.east[i] };
        axes.north[i] = Local{ station.axes.north[i] };
        axes.up[i] = Local{ station.axes.up[i] };
    }
    return time_frames::look_angles( rho, none, none, axes );
}

} // namespace

TrackingStation tracking_station(
    std::string name, const time_frames::Geodetic< double >& place, const time_frames::StationEllipsoid& ellipsoid )
{
    return { .name = std::move( name ),
             .position = time_frames::station_position( place, ellipsoid ),
             .axes = time_frames::topocentric_axes( place ),
             .place = place };
}

std::optional< Error > tracking_problem( const Tracking& t )
{
    for ( std::size_t i = 0; i < t.measurements.size(); ++i )
    {
        const TrackingMeasurement& m = t.measurements[i];
        const auto at = [&]( const std::string& why )
        { return error( std::format( "measurement {} ({}): {}", i, tracking_kind_name( m.kind ), why ) ); };
        if ( m.station >= t.stations.size() || m.uplink.value_or( 0 ) >= t.stations.size() )
        {
            return at( std::format( "a station the campaign's {} do not have", t.stations.size() ) );
        }
        if ( !std::isfinite( m.value ) || !( m.sigma > 0.0 ) || !std::isfinite( m.sigma ) )
        {
            return at( std::format( "value {}, sigma {}: a finite value and a positive sigma", m.value, m.sigma ) );
        }
        if ( !a_count( m.count ) || ( m.count > 0.0 && m.kind != TrackingKind::RangeRate ) )
        {
            return at( std::format( "a count of {} s: a range rate's, 0 to {}", m.count, longest_count ) );
        }
    }
    return std::nullopt;
}

std::expected< TrackingValue, Error > tracking_value(
    const Tracking& t, std::size_t i, const time_frames::EarthOrientationTable& table, const StateAt& at )
{
    const TrackingMeasurement& m = t.measurements[i];
    const TrackingStation& receiver = t.stations[m.station];
    const bool up = m.kind == TrackingKind::Range || m.kind == TrackingKind::RangeRate;
    const TrackingStation* sender = up ? &t.stations[m.uplink.value_or( m.station )] : nullptr;
    const auto way = way_of( table, receiver, sender, m.epoch, at );
    if ( !way )
    {
        return std::unexpected{ way.error() };
    }
    const Near s = near_of( *way );
    const auto angles = look( *way, s, receiver );
    TrackingValue out{ .elevation = angles.elevation.v };
    Local y{ 0.0 };
    const bool counted = m.kind == TrackingKind::RangeRate && m.count > 0.0;
    Local delay{ 0.0 }; // the air's part of a count's range at its end
    switch ( m.kind )
    {
    case TrackingKind::Range:
        y = two_way( s );
        if ( t.troposphere )
        {
            y = y + two_way_delay( *way, s, receiver, *sender, m.epoch );
        }
        break;
    case TrackingKind::RangeOneWay:
        y = speed_of_light * s.a;
        if ( t.troposphere )
        {
            y = y + delay_of( s.down, way->receiver, receiver, m.epoch );
        }
        break;
    case TrackingKind::RangeRate:
        if ( counted )
        {
            delay = t.troposphere ? two_way_delay( *way, s, receiver, *sender, m.epoch ) : delay;
            y = ( two_way( s ) + delay ) / m.count;
        }
        else
        {
            const InstantRate rate = instant_rate( *way, s );
            y = rate.value;
            if ( t.troposphere )
            {
                y = y + two_way_delay_rate( *way, s, rate, receiver, *sender, m.epoch );
            }
        }
        break;
    case TrackingKind::Azimuth:
        y = angles.azimuth;
        break;
    case TrackingKind::Elevation:
        y = angles.elevation;
        if ( t.troposphere )
        {
            y = y + refraction( air_over( receiver, m.epoch ), angles.elevation );
        }
        break;
    }
    out.value = y.v;
    out.places[0] = { .epoch = way->met, .gradient = gradient_of( y ) };
    if ( counted )
    {
        // (5): less the range where the count began.
        const Tdb began = before( m.epoch, m.count );
        const auto start = way_of( table, receiver, sender, began, at );
        if ( !start )
        {
            return std::unexpected{ start.error() };
        }
        const Near z = near_of( *start );
        const Local first = t.troposphere ? two_way_delay( *start, z, receiver, *sender, began ) : Local{ 0.0 };
        const Local from = ( two_way( z ) + first ) / m.count;
        out.value =
            ( 0.5 * speed_of_light * ( ( s.a.v - z.a.v ) + ( s.b.v - z.b.v ) ) + ( delay.v - first.v ) ) / m.count;
        out.places[1] = { .epoch = start->met, .gradient = -gradient_of( from ) };
        out.count = 2;
    }
    return out;
}

Tracking tracking_within( const Tracking& t, const Tdb& t0, const Tdb& t1 )
{
    constexpr double light = 2.0; // [s]
    Tracking out{ .stations = t.stations, .troposphere = t.troposphere };
    for ( const TrackingMeasurement& m : t.measurements )
    {
        if ( !( t1 < m.epoch ) && !( before( m.epoch, m.count + light ) < t0 ) )
        {
            out.measurements.push_back( m );
        }
    }
    return out;
}

double tracking_residual( TrackingKind kind, double observed, double computed ) noexcept
{
    const double d = observed - computed;
    return kind == TrackingKind::Azimuth ? std::remainder( d, 2.0 * std::numbers::pi ) : d;
}

namespace
{

// Whether a station has the spacecraft above its mask at t, from the state at t itself, with an orbit that holds the
// signal's way.
[[nodiscard]] std::expected< bool, Error > seen(
    const time_frames::EarthOrientationTable& table, const TrackingStation& station, const Tdb& first, const Tdb& t,
    const StateAt& at )
{
    const auto x = at( t );
    const auto s = placed( table, station, t );
    if ( !x || !s )
    {
        return std::unexpected{ x ? s.error() : x.error() };
    }
    const Vec3d rho = s->rotation.transpose() * ( x->head< 3 >() - s->r );
    const auto angles = time_frames::look_angles< double >( rho, Vec3d::Zero(), Vec3d::Zero(), station.axes );
    return angles.elevation >= time_frames::mask_elevation( angles.azimuth, station.mask, station.horizon ) &&
           !( before( t, 1.01 * angles.range / speed_of_light ) < first ); // a hundredth for the way it moves
}

// Whether a station had the spacecraft above its mask from where a count that ends at t began, looking each 30 s: two
// passes are no count.
[[nodiscard]] std::expected< bool, Error > seen_since(
    const time_frames::EarthOrientationTable& table, const TrackingStation& station, const Tdb& first, const Tdb& t,
    double count, const StateAt& at )
{
    if ( before( t, count ) < first )
    {
        return false;
    }
    const int looks = count > 0.0 ? static_cast< int >( std::ceil( count / 30.0 ) ) : 0;
    for ( int k = 1; k <= looks; ++k )
    {
        const auto then = seen( table, station, first, before( t, count * k / looks ), at );
        if ( !then || !*then )
        {
            return then;
        }
    }
    return true;
}

// What station k measures at t, each kind with a sigma, added to the campaign; a range rate where its count is `whole`.
[[nodiscard]] std::expected< void, Error > measure(
    Tracking& out, std::size_t k, const Tdb& t, const time_frames::EarthOrientationTable& table, const StateAt& at,
    const TrackingNoise& noise, bool whole, Gaussian& gaussian )
{
    for ( const TrackingKind kind : tracking_kinds )
    {
        const double sigma = noise.sigma[static_cast< std::size_t >( kind )];
        if ( !( sigma > 0.0 ) || ( kind == TrackingKind::RangeRate && !whole ) )
        {
            continue;
        }
        out.measurements.push_back(
            { .epoch = t,
              .station = k,
              .kind = kind,
              .sigma = sigma,
              .count = kind == TrackingKind::RangeRate ? noise.count : 0.0 } );
        const auto h = tracking_value( out, out.measurements.size() - 1, table, at );
        if ( !h )
        {
            return std::unexpected{ h.error() };
        }
        double value = h->value + sigma * gaussian();
        if ( kind == TrackingKind::Azimuth )
        {
            value -= 2.0 * std::numbers::pi * std::floor( value / ( 2.0 * std::numbers::pi ) ); // [0, 2 pi)
        }
        out.measurements.back().value = value;
    }
    return {};
}

} // namespace

std::expected< Tracking, Error > simulate_tracking(
    std::vector< TrackingStation > stations, std::span< const Tdb > epochs,
    const time_frames::EarthOrientationTable& table, const Tdb& first, const StateAt& at, const TrackingNoise& noise,
    std::uint64_t seed )
{
    const bool rate = noise.sigma[static_cast< std::size_t >( TrackingKind::RangeRate )] > 0.0;
    if ( rate && !a_count( noise.count ) )
    {
        return std::unexpected{ error(
            std::format( "a count of {} s: a range rate's, 0 (the instant's) to {}", noise.count, longest_count ) ) };
    }
    if ( !std::ranges::all_of( noise.sigma, []( double s ) { return s >= 0.0 && std::isfinite( s ); } ) )
    {
        return std::unexpected{ error( "a standard deviation that is negative or no number" ) };
    }
    Tracking out{ .stations = std::move( stations ), .troposphere = noise.troposphere };
    Gaussian gaussian{ seed };
    for ( const Tdb& t : epochs )
    {
        if ( t < first )
        {
            continue;
        }
        for ( std::size_t k = 0; k < out.stations.size(); ++k )
        {
            const auto now = seen( table, out.stations[k], first, t, at );
            if ( !now )
            {
                return std::unexpected{ now.error() };
            }
            if ( !*now )
            {
                continue;
            }
            const auto whole = rate ? seen_since( table, out.stations[k], first, t, noise.count, at )
                                    : std::expected< bool, Error >{ false };
            if ( !whole )
            {
                return std::unexpected{ whole.error() };
            }
            if ( const auto ok = measure( out, k, t, table, at, noise, *whole, gaussian ); !ok )
            {
                return std::unexpected{ ok.error() };
            }
        }
    }
    return out;
}

} // namespace lunorbit::estimation
