# The ground station passes: `kind: passes`

<!-- Made by tools/gen_reference.py from lunorbit's field tables (spec 0032 section 8.3); do not edit. -->

A quantity is written with its unit (`500 km`, `15 mN`), in any unit of its dimension; the units column lists the usual ones. An adjustable value is `[~|=] VALUE [in (MIN, MAX)] [| SCALE]` (spec 0032 section 1.2). Limits are in the internal unit. The document's root type comes first.

## Passes

Ground station passes (spec 0022): the orbit, the light time, the stations, the sampling, the products.

A document: `kind: passes`.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `name` | text |  |  |  | A name, in the passes document. |
| `orbit` | [PassesOrbit](#passesorbit) |  | required |  | The orbit. |
| `light_time` | text |  | `none` |  | none (geometric), receive (a downlink) or transmit (an uplink). |
| `earth_orientation` | [EarthOrientation](#earthorientation) |  |  |  | ITRF to ICRF (spec 0011); none: the model's (with `previous`). Needed for an orbit in GCRF and for light time. |
| `stations` | list of [Station](#station) |  | required |  | The stations. |
| `step` | quantity | s, min, h, d | `10 s` |  | The sampling step of the search (spec 0022, 'The method'). |
| `window` | [PassesWindow](#passeswindow) |  |  |  | A window narrower than the orbit. |
| `pointing` | [Pointing](#pointing) |  |  |  | The pointing table; none: none. |
| `products` | [PassesProducts](#passesproducts) |  |  |  | The products. |

## PassesOrbit

The orbit: an ephemeris (a CCSDS OEM), or a prediction from a run's result document with the model, written as an OEM beside the passes.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `ephemeris` | path |  |  |  | An OEM; relative to the directory of the passes file. |
| `previous` | path |  |  |  | A run's result document: its prediction is continued for `duration`. |
| `model` | path |  |  |  | The run's model file, with `previous`. |
| `duration` | quantity | s, min, h, d | `86400 s` |  | With `previous`: how far from the run's prediction start, at most 7 days. |

## EarthOrientation

The Earth's orientation, ITRF to ICRF (IERS Conventions 2010, spec 0011).

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `precession_nutation` | list of path |  | required |  | The IERS tables 5.2a, 5.2b and 5.2d (X, Y and s + XY/2 of IAU 2006/2000A), in this order. |
| `eop` | path |  | required |  | IERS finals2000A file (UT1 - UTC, pole coordinates, dX, dY). |

## Station

A ground station (spec 0022 (1), (6)): geodetic on WGS84, fixed in ITRF.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `name` | text |  | required |  | Its name, unique in the description. |
| `latitude` | quantity | deg, rad | required |  | Geodetic latitude. |
| `longitude` | quantity | deg, rad | required |  | Longitude, east of Greenwich. |
| `height` | quantity | km, m | required |  | Above the WGS84 ellipsoid. |
| `mask` | quantity | deg, rad | `0 rad` |  | The lowest elevation it tracks at. |
| `horizon` | list of [HorizonPoint](#horizonpoint) |  |  |  | The mask by azimuth instead: straight lines between the points, round through north. |
| `downlink_frequency` | quantity | Hz | `0 Hz` |  | For the pointing table's Doppler; 0: none. |

## HorizonPoint

A point of a station's horizon: the lowest elevation towards an azimuth.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `azimuth` | quantity | deg, rad | required |  | From north towards east. |
| `elevation` | quantity | deg, rad | required |  | The lowest elevation tracked there. |

## PassesWindow

A window narrower than the orbit.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `start` | epoch (GPS) |  | required |  | The window's start (GPS). |
| `end` | epoch (GPS) |  | required |  | The window's end (GPS). |

## Pointing

The pointing table: within each pass, on a grid from its start.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `step` | quantity | s, min, h, d | `10 s` |  | The table's step. |

## PassesProducts

The products and where they go.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `directory` | path |  | `.` |  | Relative to the directory of the passes file; created if missing. |
| `passes` | path |  | `passes.json` |  | The passes document (JSON). |
| `pointing` | path |  | `pointing.csv` |  | The pointing table (CSV), with `pointing`. |
| `oem` | [OemProduct](#oemproduct) |  |  |  | The predicted orbit's OEM; none: orbit.oem in GCRF and UTC. |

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
