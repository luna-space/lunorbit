// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The bodies that raise the stations' solid tide, of a universe (spec 0043, "Laser ranges"), tier H: the Moon and the
// Sun from its ephemerides, read once for an arc, for OdProblem::raisers and simulate_tracking.
#include <expected>
#include <memory>

#include "lunorbit/dynamics/host/universe.hpp"
#include "lunorbit/estimation/host/tracking.hpp"
#include "lunorbit/host/error.hpp"

namespace lunorbit::dynamics
{
class FlightModels;
}

namespace lunorbit::estimation
{

// The Moon and the Sun from t0 to t1, and an hour on either side (a signal's way), interpolated between their states
// of each hour (the Moon's to a centimetre). The universe resolved, with both among its bodies; its models, where it
// has them, keep the ephemerides read.
[[nodiscard]] std::expected< TideRaisersAt, Error > tide_raisers(
    const dynamics::UniverseDescription& universe, const Tdb& t0, const Tdb& t1,
    const std::shared_ptr< dynamics::FlightModels >& models = nullptr );

} // namespace lunorbit::estimation
