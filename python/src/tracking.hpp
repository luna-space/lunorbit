// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Tracking from ground stations in Python (spec 0043, "Python"): lunorbit.od's measurements, whose stations are names
// until a universe gives them their places, and the biases; shared by tracking.cpp, which binds them, and
// estimation.cpp, whose estimate takes them.
#pragma once

#include <cstddef>
#include <optional>
#include <string>
#include <vector>

#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/universe.hpp"
#include "lunorbit/estimation/host/geocentric.hpp"
#include "lunorbit/estimation/host/od.hpp"
#include "lunorbit/estimation/host/tracking.hpp"

#include "common.hpp"
#include "universe.hpp"

namespace lunorbit_python
{

// Measurements whose `station` and `uplink` are numbers in `stations`, names.
struct PyTracking
{
    std::vector< std::string > stations{};                               // NOLINT(readability-redundant-member-init)
    std::vector< lunorbit::estimation::TrackingMeasurement > measured{}; // NOLINT(readability-redundant-member-init)

    // A station's number, added where it is new.
    std::size_t number( const std::string& name );
};

struct PyBias
{
    std::string station{}; // NOLINT(readability-redundant-member-init)
    lunorbit::estimation::TrackingKind kind{ lunorbit::estimation::TrackingKind::Range };
    double value{ 0.0 };
    double sigma{ 0.0 };
    bool estimated{ true };
};

// What an estimate leaves of its tracking: the result with its measurements, which it has (not null).
struct PyTrackingFit
{
    PyOdResult od;

    [[nodiscard]] const PyTracking& tracking() const noexcept { return *od.tracking; }
    [[nodiscard]] const std::vector< lunorbit::estimation::TrackingResidual >& rows() const noexcept
    {
        return od.r().tracking;
    }
};

// The measurements of one, then of the other, their stations by name.
[[nodiscard]] PyTracking joined( PyTracking a, const PyTracking& b );

// With the stations' places, axes and masks in the universe: each a station of it, on the Earth.
[[nodiscard]] lunorbit::estimation::Tracking placed_tracking(
    const PyTracking& t, const lunorbit::dynamics::UniverseDescription& universe );

// The biases by the campaign's stations.
[[nodiscard]] std::vector< lunorbit::estimation::TrackingBias > placed_biases(
    const std::vector< PyBias >& biases, const PyTracking& t );

// What turns an orbit in the model's dynamics into what the Earth's stations see (spec 0043, "About another body");
// none where the dynamics' centre is the Earth. The centre is the universe's body of its name.
[[nodiscard]] std::optional< lunorbit::estimation::Geocentre > geocentre_of(
    const UniverseArg& universe, const lunorbit::dynamics::Model& model );

} // namespace lunorbit_python
