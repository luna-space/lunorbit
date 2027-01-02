// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Tracking from ground stations (spec 0043), tier H: range (radio's and a laser's), range rate (Doppler counted),
// azimuth and elevation of a spacecraft about the Earth, each with its light time solved and its partials to the
// spacecraft's state where the signal met it; the measurements of a campaign as the estimator takes them (od.hpp), and
// a simulator.
//
//   Tracking t{ .stations = { tracking_station( "kiruna", place ) } };
//   t.measurements.push_back( { .epoch = received, .kind = TrackingKind::Range, .value = 1234.5, .sigma = 0.005 } );
//   const auto h = tracking_value( t, 0, table, [&]( const Tdb& e ) { return arc.values( e ); } ).value();
#include <array>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <functional>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

#include "lunorbit/estimation/host/fixes.hpp"
#include "lunorbit/estimation/host/laser.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/earth_orientation.hpp"
#include "lunorbit/time_frames/station.hpp"

namespace lunorbit::estimation
{

// What a measurement is (spec 0043, "Measurements"); its value's unit.
enum class TrackingKind : std::uint8_t
{
    Range,       // two-way: half the way up and down, (3) [km]
    RangeOneWay, // the way down alone, (4) [km]
    RangeRate,   // the mean rate of (3) over the count, (5) [km/s]
    Azimuth,     // from north towards east [rad]
    Elevation,   // above the horizontal plane [rad]
    LaserRange,  // two-way, a laser's: (3), its air the light's [km]
};

inline constexpr std::array< TrackingKind, 6 > tracking_kinds{ TrackingKind::Range,     TrackingKind::RangeOneWay,
                                                               TrackingKind::RangeRate, TrackingKind::Azimuth,
                                                               TrackingKind::Elevation, TrackingKind::LaserRange };

[[nodiscard]] constexpr std::string_view tracking_kind_name( TrackingKind k ) noexcept
{
    switch ( k )
    {
    case TrackingKind::Range:
        return "range";
    case TrackingKind::RangeOneWay:
        return "range_one_way";
    case TrackingKind::RangeRate:
        return "range_rate";
    case TrackingKind::Azimuth:
        return "azimuth";
    case TrackingKind::Elevation:
        return "elevation";
    case TrackingKind::LaserRange:
        return "laser_range";
    }
    return "";
}

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them

// A station on the Earth: its place in ITRF [km] and its axes there; the lowest elevation it tracks at, a constant or
// by azimuth (spec 0022 (6)), which the simulator reads alone.
struct TrackingStation
{
    std::string name{};
    Vec3d position{ Vec3d::Zero() };
    time_frames::Topocentric< double > axes{};
    time_frames::Geodetic< double > place{}; // the latitude and the height of the air above it (troposphere.hpp)
    double mask{ 0.0 };                      // rad
    std::vector< time_frames::HorizonPoint > horizon{}; // sorted by azimuth; empty: the constant mask
};

[[nodiscard]] TrackingStation tracking_station(
    std::string name, const time_frames::Geodetic< double >& place,
    const time_frames::StationEllipsoid& ellipsoid = time_frames::wgs84 );

// One measurement: received at `epoch` by `station` (its number in the campaign's stations).
struct TrackingMeasurement
{
    Tdb epoch{};
    std::size_t station{ 0 };
    TrackingKind kind{ TrackingKind::Range };
    double value{ 0.0 };
    double sigma{ 0.0 };
    double count{ 0.0 }; // range_rate: the count's length, which ends at `epoch` [s]; 0: the instant's
    std::optional< std::size_t > uplink{}; // the station that sent the signal up; none: the one that received it
    std::optional< LaserLight > light{};   // laser_range: its light and the weather, which its air needs
};

struct Tracking
{
    std::vector< TrackingStation > stations{};
    std::vector< TrackingMeasurement > measurements{};
    bool troposphere{ false };   // the signals' delay and bending in the air, by the climate (troposphere.hpp), a
                                 // laser's by its weather (laser.hpp)
    bool station_tides{ false }; // the stations moved by the solid tide (laser.hpp), which needs the raisers
};

// The bias of a station's measurements of a kind, which the model of each holds beside (3) to (5), in the kind's unit:
// known, or estimated from `value` as the initial and a priori value, with an a priori standard deviation.
struct TrackingBias
{
    std::size_t station{ 0 }; // the receiving one
    TrackingKind kind{ TrackingKind::Range };
    double value{ 0.0 };
    double sigma{ 0.0 }; // 0: none
    bool estimated{ true };
};

// A spacecraft's state about the Earth in ICRF at an epoch [km, km/s].
using StateAt = std::function< std::expected< Vec6d, Error >( const Tdb& ) >;

// The Moon and the Sun from the Earth's centre in ICRF [km] at an epoch, with their masses over the Earth's.
using TideRaisersAt = std::function< std::expected< std::array< TideRaiser, 2 >, Error >( const Tdb& ) >;

// A measurement as an orbit gives it: its value; its partials to the spacecraft's state where a signal met it, one
// such place, or two for a count (the value's change is the sum of gradient . dx over them, (6), (7)); the elevation
// it stands at [rad], the geometric one.
struct TrackingValue
{
    struct Place
    {
        Tdb epoch{};
        Vec6d gradient{ Vec6d::Zero() };
    };
    double value{ 0.0 };
    std::array< Place, 2 > places{};
    std::size_t count{ 1 }; // of places
    double elevation{ 0.0 };
};

// NOLINTEND(readability-redundant-member-init)

// Eqs. (1) to (5) for measurement i of the campaign on the orbit `at`, its own value and sigma unread. The raisers are
// asked where the campaign's stations move with the tide.
[[nodiscard]] std::expected< TrackingValue, Error > tracking_value(
    const Tracking& t, std::size_t i, const time_frames::EarthOrientationTable& table, const StateAt& at,
    const TideRaisersAt& raisers = {} );

// The campaign's own faults: a station's number, a sigma, a count. The message names the measurement; none: sound.
[[nodiscard]] std::optional< Error > tracking_problem( const Tracking& t );

// The measurements whose signal met a spacecraft within [ t0, t1 ], a count's from its beginning: received by t1, and
// more than `way` seconds after t0 (the Moon is 1.3 light seconds away). The stations all stay, with their numbers.
[[nodiscard]] Tracking tracking_within( const Tracking& t, const Tdb& t0, const Tdb& t1, double way = 2.0 );

// y - h, an azimuth's across north the short way.
[[nodiscard]] double tracking_residual( TrackingKind kind, double observed, double computed ) noexcept;

// What can stand between a station and a spacecraft: a ball about its centre, from the Earth's in ICRF [km].
struct Occulter
{
    std::function< std::expected< Vec3d, Error >( const Tdb& ) > center;
    double radius{ 0.0 };
};

// What a simulated campaign measures (spec 0043, "The simulator"): of each kind with a sigma above zero, one
// measurement a station an epoch where the spacecraft is above the station's mask for the whole of its count.
struct TrackingNoise
{
    std::array< double, tracking_kinds.size() > sigma{}; // by kind, its unit; 0: the kind is not measured
    double count{ 1.0 };                                 // range_rate's [s]
    bool troposphere{ false };                           // through the air, as Tracking's
    bool station_tides{ false };                         // as Tracking's
    // NOLINTNEXTLINE(readability-redundant-member-init): so that designated initialisers may omit it
    std::optional< LaserLight > light{}; // the laser ranges'
    // NOLINTNEXTLINE(readability-redundant-member-init): as above
    std::vector< Occulter > hidden_by{}; // no measurement of a spacecraft behind one of them as its signal left
};

// Epochs are the receptions; those whose signal met the spacecraft before `first` (the orbit's start) are left out, and
// a range rate whose count the station did not have the spacecraft above its mask for (looked at each 30 s).
// Errors are Gaussian; the order is by epoch, station, kind; the same seed gives the same campaign.
[[nodiscard]] std::expected< Tracking, Error > simulate_tracking(
    std::vector< TrackingStation > stations, std::span< const Tdb > epochs,
    const time_frames::EarthOrientationTable& table, const Tdb& first, const StateAt& at, const TrackingNoise& noise,
    std::uint64_t seed, const TideRaisersAt& raisers = {} );

} // namespace lunorbit::estimation
