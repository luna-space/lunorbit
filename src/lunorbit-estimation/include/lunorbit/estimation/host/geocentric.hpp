// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// A spacecraft about another body than the Earth as the Earth's stations see it (spec 0043, "About another body"), tier
// H: its barycentric states, of an arc about the Moon say, in the geocentric coordinates in which the stations stand
// and the light times are solved, for OdProblem::geocentric and simulate_tracking.
//
//   const auto earth = Geocentre::from( universe, "Moon" ).value();
//   const StateAt seen = earth.seen( [&]( const Tdb& t ) { return arc.values( t ); } );
#include <expected>
#include <functional>
#include <memory>
#include <optional>
#include <string_view>
#include <utility>

#include "lunorbit/dynamics/host/body_chain.hpp"
#include "lunorbit/dynamics/host/universe.hpp"
#include "lunorbit/estimation/host/tracking.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/eigen.hpp"

namespace lunorbit::dynamics
{
class FlightModels;
}

namespace lunorbit::estimation
{

// The Earth's own motion and the Sun's potential there at an epoch, of which (21) is made: the Earth's velocity and
// acceleration about the Solar System's barycentre [km/s, km/s^2], the potential [km^2/s^2].
struct EarthMotion
{
    Vec3d velocity{ Vec3d::Zero() };
    Vec3d acceleration{ Vec3d::Zero() };
    double potential{ 0.0 };
};

// How much later than at the Earth's centre what is at `r` from it is read for one geocentric epoch [s]: the last part
// of (21).
[[nodiscard]] double geocentric_delay( const Vec3d& r, const EarthMotion& earth ) noexcept;

// (21) for a state about the Earth in barycentric coordinates, read at that later epoch.
[[nodiscard]] Vec6d geocentric_state( const Vec6d& r, const EarthMotion& earth ) noexcept;

// An orbit's barycentric states about the Earth as the Earth's stations see them, (21), by the Earth's motion at each
// epoch. A state beyond 10 million km from the Earth is an error: the light times there are not the geocentric frame's.
using EarthMotionAt = std::function< std::expected< EarthMotion, Error >( const Tdb& ) >;
[[nodiscard]] StateAt geocentric_states( StateAt about_earth, EarthMotionAt earth );

class Geocentre
{
public:
    // For orbits about `center`, a body of the universe (the Earth itself: states about it in barycentric coordinates),
    // whose ephemerides hold it, the Sun and the Earth about the barycentre. The universe's models, where it has them,
    // keep the ephemerides read.
    [[nodiscard]] static std::expected< Geocentre, Error > from(
        const dynamics::UniverseDescription& universe, std::string_view center,
        const std::shared_ptr< dynamics::FlightModels >& models = nullptr );

    // The state about the Earth of a spacecraft at x about the centre: their difference, in barycentric coordinates.
    [[nodiscard]] std::expected< Vec6d, Error > about_earth( const Tdb& t, const Vec6d& x ) const;

    // geocentric_states of an orbit about the centre.
    [[nodiscard]] StateAt seen( StateAt orbit ) const;

private:
    struct Chains
    {
        std::optional< dynamics::BodyChain > center; // about the Earth; none: the Earth
        dynamics::BodyChain earth;                   // about the barycentre
        dynamics::BodyChain sun;                     // about the Earth
    };

    explicit Geocentre( std::shared_ptr< const Chains > chains ) noexcept
        : chains_{ std::move( chains ) }
    {
    }

    [[nodiscard]] static std::expected< Vec6d, Error > about_earth( const Chains& c, const Tdb& t, const Vec6d& x );
    [[nodiscard]] static std::expected< EarthMotion, Error > motion( const Chains& c, const Tdb& t );

    std::shared_ptr< const Chains > chains_;
};

// A body of the universe as what hides a spacecraft behind it: a ball of its shape's equatorial radius, or of its own
// radius where it has no shape.
[[nodiscard]] std::expected< Occulter, Error > occulter(
    const dynamics::UniverseDescription& universe, std::string_view body,
    const std::shared_ptr< dynamics::FlightModels >& models = nullptr );

} // namespace lunorbit::estimation
