// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// A flight's partials by name (spec 0042 section 4.3, part 3), tier H: what is differentiated (`of`: points of the
// trajectory, functions at points, epochs) and against what (`to`: control points' states, values of the trajectory
// by their paths, dynamics' parameters) resolved into the flight to fly (the values asked free, the columns asked of
// it, its places at epochs) and that flight's rows read by those names.
#pragma once

#include <cstddef>
#include <expected>
#include <memory>
#include <span>
#include <string>
#include <utility>
#include <vector>

#include <Eigen/Core>

#include "lunorbit/dynamics/host/trajectory_description.hpp"
#include "lunorbit/dynamics/host/trajectory_flight.hpp"
#include "lunorbit/dynamics/host/trajectory_variables.hpp"
#include "lunorbit/dynamics/host/universe.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/time_frames/epoch.hpp"

namespace lunorbit::problem
{

// NOLINTBEGIN(readability-redundant-member-init)

// What a flight's partials are taken against: the descriptions with the values asked by path free (dynamics::freed:
// the same flight to the bit), the columns asked beyond the free values (FlightSettings::columns), and each name's
// columns by their names among the flight's (TrajectoryFlight::columns), in the order asked.
struct PartialsSetup
{
    dynamics::UniverseDescription universe{};
    dynamics::TrajectoryDescription trajectory{};
    dynamics::FlightColumns columns{};
    std::vector< std::vector< std::string > > names{};
};

// The places a flight is asked for the states at epochs (FlightSettings::places, each arc's epochs), and each
// epoch's place among them: its arc and its number among that arc's.
struct EpochPlaces
{
    std::vector< dynamics::ArcPlaces > places{};
    std::vector< std::pair< std::size_t, std::size_t > > at{};
};

// Rows of partials: `counts` each asked item's rows (a point's six, a function's one, an epoch's six), `partials` a
// row each and a column each of the names asked, in the order asked.
struct PartialRows
{
    std::vector< std::size_t > counts{};
    Eigen::Matrix< double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor > partials{};
};

// NOLINTEND(readability-redundant-member-init)

// Each of `to` read as (spec 0042 section 4.3): a control point's name, its state as a whole (six columns: the
// position and the velocity it starts the flight with, about its dynamics' centre along ICRF); `POINT.epoch` and
// `POINT.mass`, the control point's; a value of the trajectory by its path (trajectory_variables' paths), free or
// fixed; a parameter of a dynamics an arc flies in, `NAME` where one such dynamics has it, or `DYNAMICS.NAME`. A name
// that is none of these, or asked twice, is an error at `to[i]`.
[[nodiscard]] std::expected< PartialsSetup, std::vector< Error > > partials_setup(
    const dynamics::UniverseDescription& universe, const dynamics::TrajectoryDescription& trajectory,
    std::span< const std::string > to );

// A flight's errors at the setup's columns (`columns.states[i]`, `columns.parameters[i]`: the flight's) as their
// names' of `to` (`to[j]`); others as they are.
[[nodiscard]] std::vector< Error > as_asked( const PartialsSetup& setup, std::vector< Error > errors );

// The places of epochs on a flight flown with keep_solutions (flight_place: as function_values reads an epoch), for
// the flight with partials to be asked for (FlightSettings::places). An epoch outside the flight is an error at
// `epochs[j]`.
[[nodiscard]] std::expected< EpochPlaces, std::vector< Error > > epoch_places(
    const dynamics::TrajectoryDescription& trajectory, const dynamics::TrajectoryFlight& flight,
    std::span< const time_frames::Epoch< time_frames::TimeScale::TDB > > epochs );

// The rows of `of` on a flight of the setup's descriptions flown with partials and the setup's columns, by the
// setup's names. Each of `of` is a function at a point as point_values reads one (`FUNCTION @ POINT`: a row), or a
// point alone: a control point's name, `ARC.start`, `ARC.end`, or `start` and `end`, the flight's own ends where no
// control point has the name (six rows: the position and the velocity there about the arc's centre along ICRF
// [km, km/s]). Errors at `of[i]`.
[[nodiscard]] std::expected< PartialRows, std::vector< Error > > partial_rows(
    const PartialsSetup& setup, const dynamics::TrajectoryFlight& flight, std::span< const std::string > of,
    const std::shared_ptr< dynamics::FlightModels >& models = nullptr );

// The states' rows at the epochs (six an epoch: the position and the velocity there, the epoch held) on a flight of
// the setup's descriptions flown with partials, the setup's columns and the places' (epoch_places), by the setup's
// names.
[[nodiscard]] std::expected< PartialRows, std::vector< Error > > epoch_rows(
    const PartialsSetup& setup, const dynamics::TrajectoryFlight& flight, const EpochPlaces& places );

} // namespace lunorbit::problem
