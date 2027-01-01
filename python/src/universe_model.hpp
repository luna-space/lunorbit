// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// The model of a universe's dynamics for a binding (spec 0042 section 4.5, parts 3 and 5): the model a flight of the
// spacecraft flies in from `mass` (dynamics::dynamics_model), from what the universe's Python object keeps, with the
// dynamics' name and its centre's. The estimation's functions run on it, and Universe.model gives it to a script.
#pragma once

#include <algorithm>
#include <format>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <utility>

#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/trajectory_flight.hpp"
#include "lunorbit/dynamics/host/universe.hpp"
#include "lunorbit/host/error.hpp"

#include "common.hpp"
#include "universe.hpp"

namespace lunorbit_python
{

struct UniverseModel
{
    std::shared_ptr< const lunorbit::dynamics::Model > model;
    std::string dynamics;
    std::string center;
};

// The dynamics and the spacecraft are the universe's first where none is named, as propagate's; the mass is asked
// where it acts: in a dynamics with a term that has one (spec 0026), which needs a spacecraft too. `what` names the
// caller in an error.
[[nodiscard]] inline UniverseModel universe_model(
    const UniverseArg& universe, const std::optional< std::string >& dynamics,
    const std::optional< std::string >& spacecraft, std::optional< double > mass, std::string_view what )
{
    namespace dyn = lunorbit::dynamics;
    const auto fail = []( std::string message )
    { raise( lunorbit::Error{ .component = "dynamics.python", .message = std::move( message ) } ); };
    const dyn::UniverseDescription& u = *universe;
    if ( !dynamics && u.dynamics.empty() )
    {
        fail( std::format( "{}: the universe has no dynamics", what ) );
    }
    const std::string in = dynamics ? *dynamics : u.dynamics.front().name;
    std::string craft;
    if ( spacecraft )
    {
        craft = *spacecraft;
    }
    else if ( !u.spacecraft.empty() )
    {
        craft = u.spacecraft.front().name;
    }
    const auto found = std::ranges::find( u.dynamics, in, &dyn::UniverseDynamics::name );
    const bool massive =
        found != u.dynamics.end() && std::ranges::any_of( found->forces, dyn::detail::flight_impl::has_mass );
    if ( !mass && massive )
    {
        fail(
            std::format(
                "{}: the mass acts in the dynamics '{}' (drag or radiation pressure): give mass= [kg]", what, in ) );
    }
    // A universe without a spacecraft, and none named: the dynamics' model alone, which a flight's model is where
    // no term has a mass (the model the universe keeps for its axes, dynamics::axes_model).
    if ( !spacecraft && u.spacecraft.empty() && found != u.dynamics.end() )
    {
        if ( massive )
        {
            fail(
                std::format(
                    "{}: the mass acts in the dynamics '{}' (drag or radiation pressure), and the universe has no "
                    "spacecraft to carry it",
                    what, in ) );
        }
        auto alone = unwrap( dyn::axes_model( u, in, universe.kept ) );
        return UniverseModel{ .model = std::move( alone ), .dynamics = in, .center = found->center.name };
    }
    // A name that is not one of the universe's is refused here, with the names.
    auto model = unwrap( dyn::dynamics_model( u, in, craft, mass.value_or( 1.0 ), universe.kept ) );
    return UniverseModel{ .model = std::move( model ), .dynamics = in, .center = found->center.name };
}

} // namespace lunorbit_python
