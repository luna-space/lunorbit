# The orbit determination run: `kind: run`

<!-- Made by tools/gen_reference.py from lunorbit's field tables (spec 0032 section 8.3); do not edit. -->

A quantity is written with its unit (`500 km`, `15 mN`), in any unit of its dimension; the units column lists the usual ones. An adjustable value is `[~|=] VALUE [in (MIN, MAX)] [| SCALE]` (spec 0032 section 1.2). Limits are in the internal unit. The document's root type comes first.

## Run

An OD run (spec 0018): the model, the arc, the fixes, what is estimated, the products.

A document: `kind: run`.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `name` | text |  |  |  | A name, in the result. |
| `model` | path |  | required |  | The model file (spec 0007); its relative paths resolve against its directory. |
| `arc` | [Arc](#arc) |  | required |  | The arc. |
| `segments` | [Segments](#segments) |  |  |  | Segments; none: one. |
| `fixes` | [Fixes](#fixes) |  | required |  | The fixes. |
| `x0` | [State](#state) |  |  |  | The initial state at t0; none: from the fixes (spec 0015, 'Initial state'). |
| `x0_sigma` | [State](#state) |  |  |  | A priori standard deviations of x0; none: no a priori. |
| `estimated` | list of [Estimated](#estimated) |  |  |  | The model parameters to estimate; the others stay nominal. |
| `antenna` | [Antenna](#antenna) |  |  |  | The fixes' offset from the centre of mass. |
| `manoeuvres` | list of [Manoeuvre](#manoeuvre) |  |  |  | Impulsive manoeuvres at epochs inside the arc (spec 0019). |
| `previous` | [Previous](#previous) |  |  |  | The previous run's products as the start and a priori. |
| `settings` | [Settings](#settings) |  |  |  | The estimator's settings. |
| `prediction` | [Prediction](#prediction) |  |  |  | The prediction past the arc. |
| `products` | [Products](#products) |  |  |  | The products. |

## Arc

The arc, in GPS time.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `start` | epoch (GPS) |  | required |  | First epoch; t0 is its TDB epoch. |
| `end` | epoch (GPS) |  | required |  | Last epoch; t1 is its TDB epoch. |

## Segments

The arc's segments (spec 0014): by a length from the start (a last segment shorter than half the length joins the one before it), or by boundaries.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `length` | quantity | s, min, h, d | `0 s` |  | Segment length; 0: boundaries. |
| `boundaries` | list of epoch (GPS) |  |  |  | Interior boundaries, increasing, inside the arc (GPS). |
| `min_fixes` | integer |  | `1` |  | Boundaries are removed, each segment merged into the one before it, until every segment has this many fixes. |

## Fixes

The navigation fixes: files, sampling and weighting.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `files` | list of path |  | required |  | SP3 files (with `satellite`) or fixes files (spec 0018), all of one kind, in time order; relative paths resolve against the directory of the run file. |
| `satellite` | text |  |  |  | The satellite's ID in the SP3 files, such as L47. |
| `step` | quantity | s, min, h, d | `0 s` |  | Sampling: a fix is kept when its GPS seconds from 2000-01-01T00:00:00 GPS are a whole multiple of the step, to a millisecond; 0: every fix. |
| `sigma_r` | quantity | km, m | required |  | Standard deviation of the positions, per axis. |
| `sigma_v` | quantity | km/s, m/s | `0 km/s` |  | Standard deviation of the velocities, per axis; needed with use_velocities. |
| `use_velocities` | true or false |  | `false` |  | Fit the velocities as well as the positions. |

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

## Estimated

A model parameter to estimate: one value for the arc, or one per segment; its initial value is also its a priori value.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `name` | text |  | required |  | The parameter. |
| `per_segment` | true or false |  | `false` |  | One value per segment. |
| `value` | number |  |  |  | Initial and a priori value; none: the model's nominal value. |
| `sigma` | number |  | `0` |  | A priori standard deviation, in the parameter's unit; 0: none. |
| `step` | quantity | s, min, h, d | `0 s` |  | With per_segment: one value per step of this length from the arc's start, for the segments whose middle the step holds (spec 0015 (4a)); none: one value per segment. |

## Antenna

The fixes' offset from the centre of mass in the orbit's RTN axes (spec 0015 (2a)): known, or estimated from these values as the initial and a priori values.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `radial` | quantity | km, m | required |  | Radial offset. |
| `along_track` | quantity | km, m | required |  | Along-track offset (barely observable: known, or with a sigma). |
| `cross_track` | quantity | km, m | required |  | Cross-track offset. |
| `estimated` | text |  |  |  | The components estimated, as letters of RTN, such as RN. |
| `sigma` | [Rtn](#rtn) |  |  |  | A priori standard deviations of the estimated components; 0: none. |

## Rtn

Three lengths in the orbit's radial, along-track and cross-track axes.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `radial` | quantity | km, m | required |  | Radial. |
| `along_track` | quantity | km, m | required |  | Along-track. |
| `cross_track` | quantity | km, m | required |  | Cross-track. |

## Manoeuvre

A manoeuvre (spec 0019) at an epoch inside the arc, estimated from these values as the initial and a priori values, or applied as given; after the arc's end, planned, applied in the prediction. Impulsive: the velocity change in the orbit's RTN axes, or in ICRF (x, y, z) with frame icrf; its mass change is delta_mass or comes from specific_impulse, with neither the mass stays. Finite, with a duration (spec 0027): the thrust of the spacecraft's thruster in the frame over the duration, with an optional profile of levels and an a priori of the velocity change executed; the propellant from the thruster's specific impulse.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `epoch` | epoch (GPS) |  | required |  | The epoch (GPS); of a finite burn, its start. |
| `frame` | text |  | `rtn` |  | rtn (the default) or icrf (wheel off-loading). |
| `radial` | quantity | km/s, m/s | `0 km/s` |  | Radial component. |
| `along_track` | quantity | km/s, m/s | `0 km/s` |  | Along-track component. |
| `cross_track` | quantity | km/s, m/s | `0 km/s` |  | Cross-track component. |
| `x` | quantity | km/s, m/s | `0 km/s` |  | ICRF x component (frame icrf). |
| `y` | quantity | km/s, m/s | `0 km/s` |  | ICRF y component. |
| `z` | quantity | km/s, m/s | `0 km/s` |  | ICRF z component. |
| `sigma` | [RtnVelocity](#rtnvelocity) |  |  |  | A priori standard deviations of the components; none: none. |
| `estimated` | true or false |  | `true` |  | Estimated (true) or applied as given. |
| `delta_mass` | quantity | kg, g | `0 kg` |  | The mass change of the burn, negative: the propellant spent as reported (spec 0019 (3)). |
| `specific_impulse` | quantity | s, min, h, d | `0 s` |  | The thruster's specific impulse: the mass change by the rocket equation from the burn's own velocity change, the estimated one where it is estimated (spec 0019 (4)). |
| `duration` | quantity | s, min, h, d | `0 s` |  | A finite burn's duration (spec 0027); absent: an impulse. |
| `thruster` | text |  |  |  | A finite burn's thruster, one of the model's spacecraft's. |
| `thrust` | [ThrustVector](#thrustvector) |  |  |  | A finite burn's thrust in the frame, at level 1. |
| `thrust_sigma` | [ThrustVector](#thrustvector) |  |  |  | A priori standard deviations of the thrust's components; none: from delta_v, or none. |
| `profile` | list of [ProfileStep](#profilestep) |  |  |  | The thrust's levels over the burn; none: level 1 throughout. |
| `delta_v` | [DeltaVPrior](#deltavprior) |  |  |  | An a priori of the velocity change executed. |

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

## ProfileStep

One level of a finite burn's thrust profile (spec 0027).

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `until` | quantity | s, min, h, d | `0 s` |  | Until this time after the burn's start; absent: the burn's end (the last step only). |
| `level` | number |  | required |  | The thrust's level, a share of the burn's thrust in [0, 1]. |

## DeltaVPrior

An a priori of the velocity change a finite burn executed (spec 0027): its thrust's magnitude by the rocket equation, the direction as given.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `value` | quantity | km/s, m/s | required |  | The velocity change. |
| `sigma` | quantity | km/s, m/s | required |  | Its standard deviation. |

## Previous

The previous run's products as this run's start and a priori (spec 0018): its result document, whose OEM (GCRF, with a covariance) must cover this run's t0.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `result` | path |  | required |  | The previous result document; relative to the directory of the run file. |
| `x0` | true or false |  | `true` |  | x0 from the previous OEM at t0. |
| `covariance` | true or false |  | `false` |  | The a priori covariance of x0 from the OEM's covariance nearest to t0. |
| `parameters` | list of text |  |  |  | Estimated parameters whose initial and a priori value is the previous estimate (the last segment's). |
| `antenna` | true or false |  | `false` |  | The offset's values from the previous estimate. |

## Settings

The estimator's settings (spec 0015).

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `integrator` | one of `dop853` ([Dop853](#dop853), or the type alone), `stormer_cowell` ([StormerCowell](#stormercowell), or the type alone) |  | `dop853` |  | The integrator. |
| `max_iterations` | integer |  | `10` |  | Gauss-Newton iterations; beyond them the last is the result, not converged (spec 0015 revision 8). |
| `epsilon` | number |  | `0.01` |  | Convergence: the largest step in formal standard deviations. |
| `edit` | number |  | `4` |  | Editing threshold k (spec 0015 (8)); 0: no editing. |
| `edit_iterations` | integer |  | `3` |  | Linearisations after the first that decide the edits; then they are frozen (spec 0015 revision 8). |
| `edit_cap` | number |  | `0.1` |  | The largest share of the fixes edited, those with the largest residuals; 0: no cap (spec 0015 revision 8). |

## Dop853

DOP853 (spec 0003) with relative and absolute tolerances.

An alternative: `type: dop853`.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `rtol` | number |  | `1e-12` |  | Relative tolerance. |
| `atol` | number |  | `1e-12` |  | Absolute tolerance. |

## StormerCowell

Stormer-Cowell at a fixed step (spec 0013).

An alternative: `type: stormer_cowell`.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `step` | quantity | s, min, h, d | `0 s` |  | The step; 0: the step rule. |
| `order` | integer |  | `10` |  | The order. |

## Prediction

The prediction past the arc and its covariance (spec 0017).

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `duration` | quantity | s, min, h, d | required |  | How far past `from` the prediction runs. |
| `from` | epoch (GPS) |  |  |  | Where it starts, inside the arc (GPS); none: the arc's end. |
| `values` | list of [NamedValue](#namedvalue) |  |  |  | Parameters given for the prediction (spec 0017 (3)). |
| `consider` | list of [Consider](#consider) |  |  |  | Consider parameters: standard deviations, not estimated (spec 0017 (4)). |
| `mean_over` | quantity | s, min, h, d | `21600 s` |  | A parameter estimated per segment: the mean over the segments of this time before `from`. |
| `covariance_scale` | number |  | `1` |  | k: the formal covariance times k squared. |

## NamedValue

A model parameter's value, by name, in the parameter's own unit.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `name` | text |  | required |  | The parameter. |
| `value` | number |  | required |  | Its value. |

## Consider

A consider parameter of the prediction (spec 0017 (4)): its standard deviation in its own unit, or a share of its value in the prediction (revision 2).

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `name` | text |  | required |  | The parameter. |
| `sigma` | number |  | `0` |  | Its standard deviation. |
| `relative` | number |  | `0` |  | Its standard deviation as a share of its value in the prediction (0.075: 7.5 %); in place of sigma. |

## Products

The products and where they go.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `directory` | path |  | `.` |  | Relative to the directory of the run file; created if missing. |
| `result` | path |  | `result.json` |  | The result document (JSON). |
| `residuals` | path |  | `residuals.csv` |  | The residuals table; empty: none. |
| `oem` | [OemProduct](#oemproduct) |  |  |  | The ephemeris as an OEM. |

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
