# The ephemeris conversion: `kind: ephemeris`

<!-- Made by tools/gen_reference.py from lunorbit's field tables (spec 0032 section 8.3); do not edit. -->

A quantity is written with its unit (`500 km`, `15 mN`), in any unit of its dimension; the units column lists the usual ones. An adjustable value is `[~|=] VALUE [in (MIN, MAX)] [| SCALE]` (spec 0032 section 1.2). Limits are in the internal unit. The document's root type comes first.

## Ephemeris

An ephemeris converted and a state of it as an OPM (spec 0025): at least one of `oem` and `opm`.

A document: `kind: ephemeris`.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `name` | text |  |  |  | A name, in the document. |
| `orbit` | [ConversionOrbit](#conversionorbit) |  | required |  | The orbit. |
| `earth_orientation` | [EarthOrientation](#earthorientation) |  |  |  | ITRF to ICRF (spec 0011): where a frame changes. |
| `originator` | text |  |  |  | ORIGINATOR of what is written; none: the ephemeris's. |
| `oem` | [ConvertedOem](#convertedoem) |  |  |  | The ephemeris written again; none: none. |
| `opm` | [Opm](#opm) |  |  |  | A state as an OPM; none: none. |
| `products` | [EphemerisProducts](#ephemerisproducts) |  |  |  | The products. |

## ConversionOrbit

The orbit: an ephemeris, or several joined.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `ephemeris` | path |  |  |  | A CCSDS OEM in GCRF or ITRF (spec 0017). |
| `ephemerides` | list of [EphemerisPiece](#ephemerispiece) |  |  |  | Several ephemerides, each with the piece of it written, in time order: joined into one OEM. |

## EphemerisPiece

One ephemeris of several joined (spec 0025, 'Several ephemerides'): the piece of it that is written.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `file` | path |  | required |  | A CCSDS OEM in GCRF or ITRF (spec 0017). |
| `start` | epoch (GPS) |  |  |  | The piece's start; none: the ephemeris's first tag. |
| `end` | epoch (GPS) |  |  |  | The piece's end, not included; none: to the ephemeris's last tag. |

## EarthOrientation

The Earth's orientation, ITRF to ICRF (IERS Conventions 2010, spec 0011).

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `precession_nutation` | list of path |  | required |  | The IERS tables 5.2a, 5.2b and 5.2d (X, Y and s + XY/2 of IAU 2006/2000A), in this order. |
| `eop` | path |  | required |  | IERS finals2000A file (UT1 - UTC, pole coordinates, dX, dY). |

## ConvertedOem

The ephemeris written again (spec 0025, 'The conversion'): its frame, its step, a window, its covariances.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `frame` | text |  |  |  | GCRF or ITRF (eqs. (1), (2)); none: each segment's own. |
| `itrf_name` | text |  | `ITRF2000` |  | REF_FRAME of a segment mapped to the Earth-fixed frame. |
| `step` | quantity | s, min, h, d | `0 s` |  | Time tags on whole multiples of it; none: the ephemeris's own. |
| `covariance` | true or false |  | `true` |  | The covariances between the tags written (eqs. (3), (4)), or none. |
| `window` | [PassesWindow](#passeswindow) |  |  |  | A window narrower than the ephemeris. |

## PassesWindow

A window narrower than the orbit.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `start` | epoch (GPS) |  | required |  | The window's start (GPS). |
| `end` | epoch (GPS) |  | required |  | The window's end (GPS). |

## Opm

A state of the ephemeris as a CCSDS Orbit Parameter Message (spec 0025, 'The OPM').

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `epoch` | epoch (GPS) |  | required |  | The state's epoch, inside the ephemeris. |
| `frame` | text |  |  |  | GCRF or ITRF (eqs. (1), (2)); none: the ephemeris's. |
| `itrf_name` | text |  | `ITRF2000` |  | REF_FRAME of a state mapped to the Earth-fixed frame. |
| `gm` | quantity | km^3/s^2 | `0 km^3/s^2` |  | The centre's GM: the osculating Keplerian elements are written with it (eq. (5)). |
| `covariance` | true or false |  | `true` |  | The covariance the ephemeris has at the epoch, if it has one. |
| `spacecraft` | [OpmSpacecraft](#opmspacecraft) |  |  |  | The spacecraft parameters. |
| `manoeuvres` | list of [OpmManoeuvre](#opmmanoeuvre) |  |  |  | Impulsive manoeuvres as the OPM's manoeuvre parameters, their epochs increasing; with one, spacecraft.mass must be given. |
| `comments` | list of text |  |  |  | Comment lines of the OPM's header, after lunorbit's own. |

## OpmSpacecraft

The OPM's spacecraft parameters: those given are written.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `mass` | quantity | kg, g | `0 kg` |  | MASS. |
| `drag_area` | quantity | m^2, km^2 | `0 km^2` |  | DRAG_AREA. |
| `drag_coefficient` | number |  |  |  | DRAG_COEFF. |
| `srp_area` | quantity | m^2, km^2 | `0 km^2` |  | SOLAR_RAD_AREA. |
| `srp_coefficient` | number |  |  |  | SOLAR_RAD_COEFF. |

## OpmManoeuvre

An impulsive manoeuvre written into the OPM (MAN_DURATION 0, MAN_REF_FRAME RTN): the velocity change in the orbit's RTN axes and the mass change, which the standard wants of every manoeuvre.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `epoch` | epoch (GPS) |  | required |  | MAN_EPOCH_IGNITION. |
| `radial` | quantity | km/s, m/s | `0 km/s` |  | MAN_DV_1. |
| `along_track` | quantity | km/s, m/s | `0 km/s` |  | MAN_DV_2. |
| `cross_track` | quantity | km/s, m/s | `0 km/s` |  | MAN_DV_3. |
| `delta_mass` | quantity | kg, g | required |  | MAN_DELTA_MASS: the mass change of the burn, negative. |

## EphemerisProducts

The products and where they go.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `directory` | path |  | `.` |  | Relative to the directory of the description; created if missing. |
| `document` | path |  | `ephemeris.json` |  | The document (JSON). |
| `oem` | path |  | `ephemeris.oem` |  | The ephemeris written (CCSDS OEM), with `oem`. |
| `opm` | path |  | `state.opm` |  | The state (CCSDS OPM), with `opm`. |
