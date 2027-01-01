# The TLE fit: `kind: tle`

<!-- Made by tools/gen_reference.py from lunorbit's field tables (spec 0032 section 8.3); do not edit. -->

A quantity is written with its unit (`500 km`, `15 mN`), in any unit of its dimension; the units column lists the usual ones. An adjustable value is `[~|=] VALUE [in (MIN, MAX)] [| SCALE]` (spec 0032 section 1.2). Limits are in the internal unit. The document's root type comes first.

## Tle

SGP4's elements fitted to an ephemeris, written as a TLE and an OMM (spec 0023).

A document: `kind: tle`.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `name` | text |  |  |  | A name, in the document. |
| `orbit` | [TleOrbit](#tleorbit) |  | required |  | The orbit: an ephemeris, or a run's prediction continued. |
| `earth_orientation` | [EarthOrientation](#earthorientation) |  | required |  | ITRF to TEME's sidereal time and pole (spec 0011). |
| `fit` | [TleFit](#tlefit) |  |  |  | The fit. |
| `object` | [TleObject](#tleobject) |  |  |  | The object's identifiers. |
| `products` | [TleProducts](#tleproducts) |  |  |  | The products. |

## TleOrbit

The orbit the elements are fitted to: an ephemeris (a CCSDS OEM), or a run's prediction continued from its result document with the model and written as an OEM beside the elements; and the span.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `ephemeris` | path |  |  |  | An OEM; relative to the directory of the description. |
| `previous` | path |  |  |  | A run's result document: its prediction is continued for `duration`. |
| `model` | path |  |  |  | The run's model file, with `previous`. |
| `duration` | quantity | s, min, h, d | `172800 s` |  | With `previous`: how far from the run's prediction start, at most 7 days; two days when not given (the drag term needs more than one). |
| `start` | epoch (GPS) |  |  |  | The span's start (GPS); none: the orbit's. |
| `end` | epoch (GPS) |  |  |  | The span's end (GPS); none: the orbit's, or its first segment break. |

## EarthOrientation

The Earth's orientation, ITRF to ICRF (IERS Conventions 2010, spec 0011).

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `precession_nutation` | list of path |  | required |  | The IERS tables 5.2a, 5.2b and 5.2d (X, Y and s + XY/2 of IAU 2006/2000A), in this order. |
| `eop` | path |  | required |  | IERS finals2000A file (UT1 - UTC, pole coordinates, dX, dY). |

## TleFit

The fit (spec 0023 (3)).

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `step` | quantity | s, min, h, d | `60 s` |  | The ephemeris sampled every step. |
| `epoch` | epoch (GPS) |  |  |  | The elements' epoch (GPS), rounded to the TLE's 1e-8 day; none: the span's start. |
| `bstar` | text |  | `estimated` |  | estimated, or fixed at bstar_value. |
| `bstar_value` | number |  | `0` |  | B* [1/Earth radii]: held at, or the first guess. |

## TleObject

The object's identifiers in the TLE and the OMM.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `name` | text |  |  |  | The title line and OBJECT_NAME. |
| `norad_id` | integer |  | `99999` |  | The catalogue number (0 to 339 999; 99999: none). |
| `international_designator` | text |  |  |  | YYYY-NNNP{PP} (or the TLE's YYNNNP{PP}); empty: none. |
| `classification` | text |  | `U` |  | U, C or S. |
| `element_set` | integer |  | `1` |  | The element set number (0 to 9999). |
| `revolution` | integer |  | `0` |  | The revolution number at the epoch (0: unknown). |

## TleProducts

The products and where they go.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `directory` | path |  | `.` |  | Relative to the directory of the description; created if missing. |
| `document` | path |  | `tle.json` |  | The document (JSON). |
| `tle` | path |  | `elements.tle` |  | The TLE, three lines. |
| `omm` | path |  | `elements.omm` |  | The OMM (KVN). |
| `oem` | path |  | `orbit.oem` |  | With orbit.previous: the continued prediction (a CCSDS OEM, GCRF, UTC). |
| `omm_version` | text |  | `3.0` |  | 3.0 or 2.0. |
| `originator` | text |  | `LUNA SPACE` |  | The OMM's ORIGINATOR. |
