// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// An orbit in a universe, for lunorbit.products' passes, pointing and TLE fit (spec 0042 sections 4.5, part 4, and
// 4.14): an ephemeris message's, or a flight's or an estimate's own states; the model whose Earth orientation it takes,
// from what the universe's Python object keeps, and the engine's orbit, which refers to the message and the model.
#pragma once

#include <memory>
#include <utility>
#include <vector>

#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/trajectory_flight.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/products/host/orbit.hpp"
#include "lunorbit/products/host/universe.hpp"
#include "lunorbit/time_frames/host/oem.hpp"

#include "common.hpp"
#include "orbit_states.hpp"
#include "universe.hpp"

namespace lunorbit_python
{

struct UniverseOrbit
{
    std::shared_ptr< const lunorbit::dynamics::Model > model;
    lunorbit::products::Orbit orbit;
};

// The model the universe's axes are read in through its first dynamics (any of them has the universe's Earth
// orientation).
[[nodiscard]] inline std::shared_ptr< const lunorbit::dynamics::Model > axes_model_of( const UniverseArg& universe )
{
    if ( ( *universe ).dynamics.empty() )
    {
        raise(
            lunorbit::Error{ .component = "products.universe",
                             .message = "the universe has no dynamics to read its Earth orientation through",
                             .path = "dynamics" } );
    }
    return unwrap( lunorbit::dynamics::axes_model( *universe, ( *universe ).dynamics.front().name, universe.kept ) );
}

// The message must outlive what is returned.
[[nodiscard]] inline UniverseOrbit universe_orbit( const UniverseArg& universe, const lunorbit::time_frames::Oem& oem )
{
    auto model = axes_model_of( universe );
    auto orbit = unwrap( lunorbit::products::universe_orbit( oem, *model ) );
    return UniverseOrbit{ .model = std::move( model ), .orbit = std::move( orbit ) };
}

// An orbit's own states over its stretches, in time order.
[[nodiscard]] inline UniverseOrbit universe_orbit(
    const UniverseArg& universe, const PyOrbitStates& states,
    const std::vector< lunorbit::products::OrbitStretch >& stretches )
{
    auto model = axes_model_of( universe );
    auto orbit = unwrap( lunorbit::products::universe_orbit( states.at, stretches, *model ) );
    return UniverseOrbit{ .model = std::move( model ), .orbit = std::move( orbit ) };
}

// What the products' natives take: the orbit, with the message it refers to where it is one's.
struct PyOrbit
{
    std::shared_ptr< const lunorbit::time_frames::Oem > message; // none: an orbit's own states
    UniverseOrbit in;
};

} // namespace lunorbit_python
