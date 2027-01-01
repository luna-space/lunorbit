# The problem: `kind: problem`

<!-- Made by tools/gen_reference.py from lunorbit's field tables (spec 0032 section 8.3); do not edit. -->

A quantity is written with its unit (`500 km`, `15 mN`), in any unit of its dimension; the units column lists the usual ones. An adjustable value is `[~|=] VALUE [in (MIN, MAX)] [| SCALE]` (spec 0032 section 1.2). Limits are in the internal unit. The document's root type comes first.

## Problem

A lunorbit problem: the objective, the constraints at a trajectory's points and over its arcs, the matching of its meetings and the solver's settings (spec 0032 section 7.5). Its unknowns are the trajectory's free values.

A document: `kind: problem`.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `name` | text |  | required |  | Its name, for messages and results. |
| `objective` | an objective: its line or [Objective](#objective) |  |  |  | minimise or maximise a function at a point; none: a feasible trajectory. |
| `constraints` | mapping from names to a constraint: its line or [ConstraintForm](#constraintform) |  |  |  | The constraints by name, each its line (FUNCTION RELATION PLACE [\| TOLERANCE]) or its long form. |
| `matching` | [Matching](#matching) |  |  |  | The matching of the trajectory's meetings; required where it has one. |
| `matches` | list of [Matching](#matching) |  |  |  | The matching at one meeting each, in place of 'matching' there. |
| `solver` | [Solver](#solver) |  |  |  | LUNOPT's settings; none: its defaults. |

## Objective

The objective: a function at a point, minimised or maximised.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `goal` | one of `minimise`, `maximise` |  | required |  | minimise or maximise. |
| `function` | one of `semi_major_axis`, `eccentricity`, `perigee_radius`, `apogee_radius`, `inclination`, `node`, `argument_of_perigee`, `argument_of_latitude`, `true_anomaly`, `radius`, `speed`, `x`, `y`, `z`, `vx`, `vy`, `vz`, `radial_velocity`, `mass`, `epoch`, `longitude`, `latitude`, `height`, `elevation`, `azimuth`, `range`, `range_rate`, `above_mask`, `clearance`, `jacobi`, `c3`, `v_infinity`, `b_dot_r`, `b_dot_t`, `incoming_right_ascension`, `incoming_declination`, `outgoing_right_ascension`, `outgoing_declination`, `flight_path_angle`, `delta_v`, `light`, `penumbra`, `umbra`, `beta`, `right_ascension`, `declination` |  | required |  | The function (spec 0032 sections 7.4 and 9.2). |
| `body` | name of a `Body` |  |  |  | The orbit's body, one of the universe's; a function of a state's orbit only. |
| `station` | name of a `Station` |  |  |  | The station, one of the universe's; a station's look only (section 9.3). |
| `axes` | name of a `Axes` |  |  |  | The axes of a function that needs them: icrf, or the universe's named axes (the place: its body's body-fixed ones). |
| `mean` | true or false |  |  |  | The elements' mean in place of the osculating ones; none: false. |
| `at` | a point (ARC.start, ARC.end or a control point): its line or [ArcPoint](#arcpoint) |  |  |  | The point: ARC.start, ARC.end or a control point's name; none: delta_v's sum over the impulses. |
| `scale` | value |  |  |  | The objective's scale, in the function's unit (a duration for 'epoch'); none: the solver's objective_scale. |

## ArcPoint

A point of the trajectory: an arc's start or end, or a control point.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `arc` | name of a `TimelineEntry` |  | required |  | An arc of the trajectory; or a control point, with the point 'state'. |
| `point` | one of `start`, `end`, `state` |  | required |  | Its start, its end or, a control point's, its state. |

## ConstraintForm

A constraint: a function at a point or over an arc within its relation (spec 0032 sections 1.3, 7.4).

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `function` | one of `semi_major_axis`, `eccentricity`, `perigee_radius`, `apogee_radius`, `inclination`, `node`, `argument_of_perigee`, `argument_of_latitude`, `true_anomaly`, `radius`, `speed`, `x`, `y`, `z`, `vx`, `vy`, `vz`, `radial_velocity`, `mass`, `epoch`, `longitude`, `latitude`, `height`, `elevation`, `azimuth`, `range`, `range_rate`, `above_mask`, `clearance`, `jacobi`, `c3`, `v_infinity`, `b_dot_r`, `b_dot_t`, `incoming_right_ascension`, `incoming_declination`, `outgoing_right_ascension`, `outgoing_declination`, `flight_path_angle`, `delta_v`, `light`, `penumbra`, `umbra`, `beta`, `right_ascension`, `declination` |  | required |  | The function (spec 0032 sections 7.4 and 9.2). |
| `body` | name of a `Body` |  |  |  | The orbit's body, one of the universe's; a function of a state's orbit only. |
| `station` | name of a `Station` |  |  |  | The station, one of the universe's; a station's look only (section 9.3). |
| `axes` | name of a `Axes` |  |  |  | The axes of a function that needs them: icrf, or the universe's named axes (the place: its body's body-fixed ones). |
| `mean` | true or false |  |  |  | The elements' mean in place of the osculating ones; none: false. |
| `equal` | value |  |  |  | The value it equals, in the function's unit (an epoch for 'epoch'). |
| `min` | value |  |  |  | Its lower bound, in the function's unit. |
| `max` | value |  |  |  | Its upper bound, in the function's unit. |
| `at` | a point (ARC.start, ARC.end or a control point): its line or [ArcPoint](#arcpoint) |  |  |  | The point at which it holds: ARC.start, ARC.end or a control point's name. |
| `since` | a point (ARC.start, ARC.end or a control point): its line or [ArcPoint](#arcpoint) |  |  |  | With 'at': the function's change from this point to that one is what the relation holds, an epoch's a duration (section 12.7). |
| `over` | name of a `TimelineEntry` |  |  |  | The arc in flight over which it holds. |
| `tolerance` | value |  |  |  | Its tolerance, in the function's unit (a duration for 'epoch'). |
| `places` | number |  |  | ≥ 1 | Over an arc: its places per revolution (section 7.6); none: 8. |

## Matching

The tolerances of the rows that hold a meeting's two sides together (spec 0032 section 7.2).

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `at` | name of a `TimelineEntry` |  |  |  | In 'matches' only: the meeting, its match or control point (spec 0032 section 12.2). |
| `elements` | one of `cartesian`, `equinoctial` |  | required |  | The elements matched: cartesian or equinoctial. |
| `position` | quantity | km, m |  | > 0 km | Cartesian: the position's tolerance. |
| `velocity` | quantity | km/s, m/s |  | > 0 km/s | Cartesian: the velocity's tolerance. |
| `tolerance` | number or percentage |  |  | > 0 | Equinoctial: the elements' tolerance (p relative to the larger, f, g, h, k, L in rad). |
| `mass` | quantity | kg, g | `0.001 kg` | > 0 kg | The mass's tolerance; none: 1 g. |
| `epoch` | quantity | s, min, h, d | `0.001 s` | > 0 s | The epoch's tolerance; none: 1 ms. |

## Solver

LUNOPT's settings (spec 0032 section 7.5).

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `max_iterations` | integer |  | `200` | ≥ 1 | The iterations' limit; none: 200. |
| `max_seconds` | quantity | s, min, h, d |  | > 0 s | The time limit; none: no limit. |
| `optimality` | number |  | `1e-06` | > 0 | The optimality's tolerance; none: 1e-6. |
| `step_tolerance` | number |  | `1e-09` | > 0 | The smallest step; none: 1e-9. |
| `objective_scale` | number |  | `0` | ≥ 0 | The objective's scale; none, or 0: the objective at the start. |
| `fallback` | true or false |  | `true` |  | An unconverged solve whose answer meets the constraints ends feasible; none: true. |
| `update` | one of `limited_bfgs`, `damped_bfgs`, `symmetric_rank_one` |  | `limited_bfgs` |  | The quasi-Newton update; none: limited_bfgs. |
| `memory` | integer |  | `6` | ≥ 1 | The limited-memory BFGS's pairs; none: 6. |
| `threads` | integer |  | `0` | ≥ 0 | The threads; none, or 0: the machine's. |
| `place_rounds` | integer |  | `2` | ≥ 0 | The rounds of places added where a constraint over an arc leaves its range between them (spec 0032 section 7.6); none: 2. |
| `feasible_first` | true or false |  | `false` |  | The constraints met first without the objective, on limited_bfgs, then the objective from there with these settings; none: false. |
| `arrival_margin` | number or percentage |  | `0` | ≥ 0, ≤ 0.25 | Where a thrust arc's free end has its engine off at the start, the end moved on into the next stretch with the engine on, this share of the stretch past its start (a target of elements does not move with an end in a coast); none: 0, the start as written. |
