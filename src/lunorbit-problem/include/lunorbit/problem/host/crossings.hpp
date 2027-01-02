// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// The crossings of functions along a flight and their values at epochs (spec 0037 section 3, increment 37.2), and the
// times when a condition on one holds (spec 0042 section 4.3): the functions as a problem's rows read them, sampled on
// a flight's stored steps (FlightSettings::keep_solutions).
#pragma once

#include <cstddef>
#include <cstdint>
#include <expected>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <utility>
#include <vector>

#include "lunorbit/dynamics/host/trajectory_description.hpp"
#include "lunorbit/dynamics/host/trajectory_flight.hpp"
#include "lunorbit/dynamics/host/universe.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/problem/host/problem_rows.hpp"
#include "lunorbit/problem/host/scenario_problem.hpp"
#include "lunorbit/time_frames/epoch.hpp"

namespace lunorbit::problem
{

// NOLINTBEGIN(readability-redundant-member-init)
// A function's crossing of its value (spec 0037 (5)): the function's name, the flown arc's index (a crossing at an
// arc's boundary is the earlier arc's end), its epoch, and its sense.
struct Crossing
{
    std::string function{};
    std::size_t arc{ 0 };
    time_frames::Epoch< time_frames::TimeScale::TDB > epoch{};
    bool rising{ false };
};
// NOLINTEND(readability-redundant-member-init)

struct CrossingSettings
{
    double step{ 300.0 };     // [s] the samples at most this far apart, beside the flight's stored steps
    double tolerance{ 1e-3 }; // [s] each crossing's bracket by Brent's method (spec 0024's)
};

// A stretch of a flight's time: its two ends, the earlier first.
struct FlightInterval
{
    time_frames::Epoch< time_frames::TimeScale::TDB > start;
    time_frames::Epoch< time_frames::TimeScale::TDB > end;
};

// What a flight's named line is: a crossing's `[mean] [BODY.]FUNCTION[(AXES)] = VALUE`, a value's head alone, or a
// condition's head with a range, `>= MIN`, `<= MAX` or `in (MIN, MAX)`.
enum class FunctionForm : std::uint8_t
{
    Crossing,
    Value,
    Condition,
};

// Named lines read and checked as a problem's constraints at the trajectory's first arc (the line's grammar and its
// units, spec 0032 section 7.5). A mean and delta_v are refused (neither is a function of a stored step's state), and
// a line of another form than the one asked for. Errors at `functions.NAME`.
[[nodiscard]] std::expected< std::vector< ConstraintDescription >, std::vector< Error > > flight_functions(
    const std::vector< std::pair< std::string, std::string > >& lines, const dynamics::UniverseDescription& universe,
    const dynamics::TrajectoryDescription& trajectory, FunctionForm form );

// Each function's crossings of its value (`equal`) along each flown arc of a flight flown with keep_solutions, in time
// order (spec 0037 (5)): the function sampled at the stored steps and at most `step` apart, each sign change refined
// by Brent's method on the stored steps' dense output; an angle's sign changes across its wrap (half a turn from the
// value) are not crossings. An impulse's arc has none. `models`: what the universe's files were read into (the
// flight's), not read again.
[[nodiscard]] std::expected< std::vector< Crossing >, std::vector< Error > > function_crossings(
    const dynamics::UniverseDescription& universe, const dynamics::TrajectoryDescription& trajectory,
    const dynamics::TrajectoryFlight& flight, const std::vector< ConstraintDescription >& functions,
    const CrossingSettings& settings = {}, const std::shared_ptr< dynamics::FlightModels >& models = nullptr );

// Each function's values at the epochs on a flight flown with keep_solutions: a row a function, a column an epoch (an
// epoch at a boundary of two arcs is the later arc's, one between two arcs that meet to within 0.1 s the nearer's end);
// an epoch outside the flight is an error, but for a microsecond of rounding, which is the flight's end.
[[nodiscard]] std::expected< std::vector< std::vector< double > >, std::vector< Error > > function_values(
    const dynamics::UniverseDescription& universe, const dynamics::TrajectoryDescription& trajectory,
    const dynamics::TrajectoryFlight& flight, const std::vector< ConstraintDescription >& functions,
    std::span< const time_frames::Epoch< time_frames::TimeScale::TDB > > epochs,
    const std::shared_ptr< dynamics::FlightModels >& models = nullptr );

// Functions on a flight flown with keep_solutions, set up once, for their values an epoch at a time. The flight must
// outlive it.
class FlightFunctions
{
public:
    [[nodiscard]] static std::expected< FlightFunctions, std::vector< Error > > make(
        const dynamics::UniverseDescription& universe, const dynamics::TrajectoryDescription& trajectory,
        const dynamics::TrajectoryFlight& flight, const std::vector< ConstraintDescription >& functions,
        const std::shared_ptr< dynamics::FlightModels >& models = nullptr );

    // Each function's value, as function_values reads the epoch, into `out`, one a function.
    [[nodiscard]] std::expected< void, Error > at(
        const time_frames::Epoch< time_frames::TimeScale::TDB >& epoch, std::span< double > out ) const;

private:
    FlightFunctions( const dynamics::TrajectoryFlight& flight, RowsSetup setup, std::vector< std::string > names )
        : flight_{ &flight }
        , setup_{ std::move( setup ) }
        , names_{ std::move( names ) }
    {
    }

    const dynamics::TrajectoryFlight* flight_;
    RowsSetup setup_;
    std::vector< std::string > names_;
};

// The times a flight covers (spec 0042 section 4.3): an interval for each run of its arcs that join end to start, in
// time order; two arcs that meet to within 0.1 s join, as function_values reads an epoch between them. Of the arcs'
// ends alone: no stored steps needed.
[[nodiscard]] std::vector< FlightInterval > flight_span( const dynamics::TrajectoryFlight& flight );

// The times within a flight when each condition holds (spec 0042 (5), (6)), a list a condition, in time order: the
// function within its range (`min`, `max`, or both), sampled along each flown arc as function_crossings samples it,
// each change refined by Brent's method on the distance inside the range; where an angle with one bound passes half a
// turn from it, the change is located by bisection (within half a turn after `min`, or before `max`, the condition
// holds). A stretch that reaches its arc's end and one that starts with the next arc are one where the arcs join (as
// flight_span's runs); a single epoch is no interval. A condition that holds, or fails, for less than `step` between
// two samples can be missed.
[[nodiscard]] std::expected< std::vector< std::vector< FlightInterval > >, std::vector< Error > > function_intervals(
    const dynamics::UniverseDescription& universe, const dynamics::TrajectoryDescription& trajectory,
    const dynamics::TrajectoryFlight& flight, const std::vector< ConstraintDescription >& conditions,
    const CrossingSettings& settings = {}, const std::shared_ptr< dynamics::FlightModels >& models = nullptr );

// Functions at points of a trajectory (spec 0040 section 5): each line a constraint's without its relation, `[mean]
// [BODY.]FUNCTION[(AXES)] @ POINT [since POINT]`, read as a problem's and evaluated on a flight of the trajectory (no
// partials and no stored steps needed), in its function's internal unit: an angle in ( -pi, pi ], an epoch as seconds
// from 2000-01-01T00:00:00 TDB, a change of one as seconds. `over` an arc is refused. Errors at `functions.NAME`.
[[nodiscard]] std::expected< std::vector< double >, std::vector< Error > > point_values(
    const std::vector< std::pair< std::string, std::string > >& lines, const dynamics::UniverseDescription& universe,
    const dynamics::TrajectoryDescription& trajectory, const dynamics::TrajectoryFlight& flight,
    const std::shared_ptr< dynamics::FlightModels >& models = nullptr );

// point_values' rows: each line's value with, on a flight with partials, its partials by the flight's columns.
[[nodiscard]] std::expected< std::vector< ProblemRow >, std::vector< Error > > point_rows(
    const std::vector< std::pair< std::string, std::string > >& lines, const dynamics::UniverseDescription& universe,
    const dynamics::TrajectoryDescription& trajectory, const dynamics::TrajectoryFlight& flight,
    const std::shared_ptr< dynamics::FlightModels >& models = nullptr );

// An epoch's place on a flight flown with keep_solutions, as function_values reads it: its arc and the epoch there
// (the later arc's at a boundary of two; an end's within a microsecond of it; between two arcs that meet to within
// 0.1 s the nearer's end). None: outside the flight.
struct FlightPlace
{
    std::size_t arc{ 0 };
    time_frames::Epoch< time_frames::TimeScale::TDB > epoch;
};

[[nodiscard]] std::optional< FlightPlace > flight_place(
    const dynamics::TrajectoryFlight& flight, const time_frames::Epoch< time_frames::TimeScale::TDB >& epoch );

} // namespace lunorbit::problem
