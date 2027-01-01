# The manoeuvre plan: `kind: plan`

<!-- Made by tools/gen_reference.py from lunorbit's field tables (spec 0032 section 8.3); do not edit. -->

A quantity is written with its unit (`500 km`, `15 mN`), in any unit of its dimension; the units column lists the usual ones. An adjustable value is `[~|=] VALUE [in (MIN, MAX)] [| SCALE]` (spec 0032 section 1.2). Limits are in the internal unit. The document's root type comes first.

## Plan

A manoeuvre plan (spec 0021): the model, the start, the window, the strategy that names the burns, the targets, the products.

A document: `kind: plan`.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `name` | text |  |  |  | A name, in the plan document. |
| `model` | path |  | required |  | The model file (spec 0007); its relative paths resolve against its directory. |
| `start` | [PlanStart](#planstart) |  | required |  | Where the plan starts. |
| `window` | [PlanWindow](#planwindow) |  | required |  | When the burns may be. |
| `elements` | text |  | `numerical` |  | The targets' mean elements: numerical (averaged over a nodal period) or analytical (Eckstein-Ustinov). |
| `strategy` | text |  | `along_track` |  | along_track (one burn), along_track_pair (two, half a revolution apart; with the eccentricity vector, at a free argument of latitude), cross_track (one burn: at the node, or for the node target a quarter revolution on) or burns (as listed in `burns`). |
| `place` | [PlanPlace](#planplace) |  |  |  | The first burn's place; none: the first ascending node after the window's start. |
| `burns` | list of [PlanBurn](#planburn) |  |  |  | The strategy burns: each burn's place and direction (spec 0021 revision 6). |
| `optimise` | true or false |  | `false` |  | Minimise the sum of the burns' magnitudes from the least-norm plan (spec 0021 (14)); false: the least-norm plan. |
| `solver` | text |  | `sqp` |  | The optimiser: sqp (lunorbit's own) or ipopt (where lunorbit is built with it). |
| `max_delta_v` | quantity | km/s, m/s | `0 km/s` |  | Each optimised burn's largest magnitude; absent: none. |
| `finite` | [PlanFinite](#planfinite) |  |  |  | The burns as finite burns of a thruster of the model's spacecraft block, centred on their places, their durations and directions optimised (spec 0027 increment 4; needs optimise: true). |
| `targets` | [PlanTargets](#plantargets) |  | required |  | The targets. |
| `prediction` | [PlanPrediction](#planprediction) |  |  |  | The orbit with the burns, and the uncertainty's sources. |
| `products` | [PlanProducts](#planproducts) |  |  |  | The products. |

## PlanStart

Where the plan starts: a run's result document (its OEM at the window's start, the covariance there, estimated parameters' values), or a state at the window's start (ICRF).

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `previous` | path |  |  |  | A run's result document; relative to the directory of the plan file. |
| `parameters` | list of text |  |  |  | Estimated parameters whose values come from that run (the last segment's). |
| `covariance` | true or false |  | `true` |  | The OEM's covariance nearest the start as the start's uncertainty. |
| `state` | [State](#state) |  |  |  | The state at the window's start (ICRF), instead of `previous`. |
| `sigma` | [State](#state) |  |  |  | Its standard deviations; none: none. |

## State

A state in ICRF: the position and the velocity.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `x` | quantity | km, m | required |  | Position, x. |
| `y` | quantity | km, m | required |  | Position, y. |
| `z` | quantity | km, m | required |  | Position, z. |
| `vx` | quantity | km/s, m/s | required |  | Velocity, x. |
| `vy` | quantity | km/s, m/s | required |  | Velocity, y. |
| `vz` | quantity | km/s, m/s | required |  | Velocity, z. |

## PlanWindow

When the burns may be: they are placed after `start` and before `end`.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `start` | epoch (GPS) |  | required |  | The window's start (GPS); the plan's start. |
| `end` | epoch (GPS) |  | required |  | The window's end (GPS). |

## PlanPlace

Where the first burn is on the orbit.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `argument_of_latitude` | quantity | deg, rad | required |  | The argument of latitude. |

## PlanBurn

A burn of the strategy burns (spec 0021 revision 6).

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `place` | text |  | required |  | ascending_node (the first after the window's start or the burn before), argument_of_latitude (its first crossing) or half_revolution_later (half a turn after the burn before). |
| `argument_of_latitude` | quantity | deg, rad | `0 rad` |  | For argument_of_latitude. |
| `free_latitude` | true or false |  | `false` |  | For argument_of_latitude: the latitude is an unknown, from that value. |
| `direction` | text |  | `free` |  | free (the three components; optimised, the stereographic direction) or one axis: radial, along_track, cross_track. |

## PlanFinite

Finite burns of a thruster (spec 0027 increment 4): each burn centred on its place, its duration and direction optimised for the least propellant.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `thruster` | text |  | required |  | The thruster of the model's spacecraft block. |
| `thrust` | quantity | N, mN, kN | `0 kN` |  | The thrust; absent: the thruster's. |
| `max_duration` | quantity | s, min, h, d | `0 s` |  | Each burn's longest; absent: by max_delta_v, else a quarter of a revolution. |

## PlanTargets

What the burns are to reach (spec 0021 (9)); at least one.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `semi_major_axis` | [SemiMajorAxisTarget](#semimajoraxistarget) |  |  |  | The mean semi-major axis. |
| `eccentricity_vector` | [EccentricityVectorTarget](#eccentricityvectortarget) |  |  |  | The mean eccentricity vector. |
| `inclination` | [AngleTarget](#angletarget) |  |  |  | The mean inclination (revision 5). |
| `node` | [EpochAngleTarget](#epochangletarget) |  |  |  | The mean right ascension of the node at an epoch (revision 5). |
| `phase` | [EpochAngleTarget](#epochangletarget) |  |  |  | The mean argument of latitude at an epoch (revision 5). |
| `ground_track` | [GroundTrackTarget](#groundtracktarget) |  |  |  | An ascending node's geographic longitude (revision 5). |

## SemiMajorAxisTarget

The mean semi-major axis after the burns: a value, or the present plus a change.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `value` | quantity | km, m | `0 km` |  | The value; 0: none (then `delta`). |
| `delta` | quantity | km, m | `0 km` |  | The change from the present mean value. |
| `tolerance` | quantity | km, m | `0.001 km` |  | Met within this. |

## EccentricityVectorTarget

The mean eccentricity vector (e cos(omega), e sin(omega)) after the burns: values, or the present plus changes; a frozen orbit's values, for instance.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `ex` | number |  |  |  | e cos(omega). |
| `ey` | number |  |  |  | e sin(omega). |
| `delta_ex` | number |  |  |  | The change of e cos(omega) from the present. |
| `delta_ey` | number |  |  |  | The change of e sin(omega) from the present. |
| `tolerance` | number |  | `1e-07` |  | Each component met within this. |

## AngleTarget

An angle after the burns: the present one plus a change, or a value.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `delta` | quantity | deg, rad | `0 rad` |  | The change from the present value. |
| `value` | quantity | deg, rad | `0 rad` |  | The value, with absolute: true. |
| `absolute` | true or false |  | `false` |  | value rather than delta. |
| `tolerance` | quantity | deg, rad | `1e-07 rad` |  | Met within this. |

## EpochAngleTarget

A mean angle at an epoch after the burns (ICRF): the present one plus a change, or a value.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `epoch` | epoch (GPS) |  | required |  | The epoch (GPS). |
| `delta` | quantity | deg, rad | `0 rad` |  | The change from the value without the burns. |
| `value` | quantity | deg, rad | `0 rad` |  | The value, with absolute: true. |
| `absolute` | true or false |  | `false` |  | value rather than delta. |
| `tolerance` | quantity | deg, rad | `1e-07 rad` |  | Met within this. |

## GroundTrackTarget

The geographic longitude of an ascending node after the burns: the present one plus a change, or a value.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `revolution` | integer |  | `15` |  | Which ascending node after the burns. |
| `delta` | quantity | deg, rad | `0 rad` |  | The change from the longitude without the burns. |
| `value` | quantity | deg, rad | `0 rad` |  | The longitude, with absolute: true. |
| `absolute` | true or false |  | `false` |  | value rather than delta. |
| `tolerance` | quantity | deg, rad | `1e-06 rad` |  | Met within this. |

## PlanPrediction

The orbit with the plan's burns from the start (spec 0019 revision 3), and what its uncertainty comes from.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `duration` | quantity | s, min, h, d | `86400 s` |  | How far past the start. |
| `consider` | list of [NamedSigma](#namedsigma) |  |  |  | Consider parameters: standard deviations (Cd, for instance). |
| `burn_sigma` | [RtnVelocity](#rtnvelocity) |  |  |  | Each burn's execution standard deviations in RTN; none: none. |
| `thrust_sigma` | [ThrustVector](#thrustvector) |  |  |  | Finite burns (spec 0027 increment 4): each burn's thrust's execution standard deviations in RTN, in place of burn_sigma; none: none. |
| `covariance_scale` | number |  | `1` |  | k: the start's covariance times k squared. |

## NamedSigma

A model parameter's standard deviation, by name, in its own unit.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `name` | text |  | required |  | The parameter. |
| `sigma` | number |  | required |  | Its standard deviation. |

## RtnVelocity

Three velocities in the orbit's radial, along-track and cross-track axes; for a manoeuvre in ICRF (spec 0027), x, y and z instead.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `radial` | quantity | km/s, m/s | `0 km/s` |  | Radial. |
| `along_track` | quantity | km/s, m/s | `0 km/s` |  | Along-track. |
| `cross_track` | quantity | km/s, m/s | `0 km/s` |  | Cross-track. |
| `x` | quantity | km/s, m/s | `0 km/s` |  | ICRF x. |
| `y` | quantity | km/s, m/s | `0 km/s` |  | ICRF y. |
| `z` | quantity | km/s, m/s | `0 km/s` |  | ICRF z. |

## ThrustVector

A finite burn's thrust (spec 0027) in the orbit's radial, along-track and cross-track axes, or in ICRF (x, y, z), by the manoeuvre's frame.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `radial` | quantity | N, mN, kN | `0 kN` |  | Radial. |
| `along_track` | quantity | N, mN, kN | `0 kN` |  | Along-track. |
| `cross_track` | quantity | N, mN, kN | `0 kN` |  | Cross-track. |
| `x` | quantity | N, mN, kN | `0 kN` |  | ICRF x. |
| `y` | quantity | N, mN, kN | `0 kN` |  | ICRF y. |
| `z` | quantity | N, mN, kN | `0 kN` |  | ICRF z. |

## PlanProducts

The plan's products and where they go.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `directory` | path |  | `.` |  | Relative to the directory of the plan file; created if missing. |
| `plan` | path |  | `plan.json` |  | The plan document (JSON). |
| `oem` | [OemProduct](#oemproduct) |  |  |  | The orbit with the burns as an OEM; none: none. |

## OemProduct

The ephemeris as a CCSDS OEM (spec 0017, 'The product').

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `file` | path |  | required |  | The file, in the products' directory. |
| `object_name` | text |  | required |  | OBJECT_NAME. |
| `object_id` | text |  | `UNKNOWN` |  | OBJECT_ID, such as the international designator. |
| `originator` | text |  | required |  | ORIGINATOR. |
| `time_system` | text |  | `UTC` |  | UTC, TAI, TT, GPS or TDB. |
| `step` | quantity | s, min, h, d | `60 s` |  | Time tags every step, on whole multiples of it. |
| `covariance_every` | integer |  | `5` |  | A covariance at every n-th tag; 0: none. |
| `frame` | text |  | `GCRF` |  | GCRF or ITRF. |
| `covariance_frame` | text |  | `RTN` |  | RTN or REF_FRAME. |
| `interpolation_degree` | integer |  | `8` |  | LAGRANGE interpolation degree; 0: none. |
| `start` | epoch (GPS) |  |  |  | First tag (GPS); none: the prediction's start, or the arc's. |
| `stop` | epoch (GPS) |  |  |  | Last tag (GPS); none: the prediction's end, or the arc's. |
| `start_before_end` | quantity | s, min, h, d | `0 s` |  | The first tag this long before the arc's end, inside the arc, so that a consecutive run finds its t0; not with `start`. |
| `comments` | list of text |  |  |  | Comments in the metadata. |
