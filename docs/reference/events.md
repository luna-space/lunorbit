# The orbit events: `kind: events`

<!-- Made by tools/gen_reference.py from lunorbit's field tables (spec 0032 section 8.3); do not edit. -->

A quantity is written with its unit (`500 km`, `15 mN`), in any unit of its dimension; the units column lists the usual ones. An adjustable value is `[~|=] VALUE [in (MIN, MAX)] [| SCALE]` (spec 0032 section 1.2). Limits are in the internal unit. The document's root type comes first.

## Events

Orbit events (spec 0024): eclipses, node crossings with the beta angle, orbits, the ground track.

A document: `kind: events`.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `name` | text |  |  |  | A name, in the events document. |
| `orbit` | [PassesOrbit](#passesorbit) |  | required |  | The orbit. |
| `ephemerides` | list of path |  |  |  | SPK files with the Sun and the Earth; with `orbit.previous` none takes the model's. |
| `earth_orientation` | [EarthOrientation](#earthorientation) |  |  |  | ITRF to ICRF (spec 0011); none: the model's (with `orbit.previous`). |
| `window` | [PassesWindow](#passeswindow) |  |  |  | A window narrower than the orbit. |
| `step` | quantity | s, min, h, d | `10 s` |  | The sampling step of the search (spec 0024, 'Finding the events'). |
| `first_orbit` | integer |  | `1` |  | The number of the orbit the first ascending node begins. |
| `ground_track` | [GroundTrack](#groundtrack) |  |  |  | The ground track's table; none: none. |
| `products` | [EventsProducts](#eventsproducts) |  |  |  | The products. |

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

## PassesWindow

A window narrower than the orbit.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `start` | epoch (GPS) |  | required |  | The window's start (GPS). |
| `end` | epoch (GPS) |  | required |  | The window's end (GPS). |

## GroundTrack

The ground track's table (spec 0024 (8), (9)): from each stretch's start every step, and at its end.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `step` | quantity | s, min, h, d | `60 s` |  | The table's step. |

## EventsProducts

The products and where they go.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `directory` | path |  | `.` |  | Relative to the directory of the events file; created if missing. |
| `events` | path |  | `events.json` |  | The events document (JSON). |
| `ground_track` | path |  | `ground_track.csv` |  | The ground track (CSV), with `ground_track`. |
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
