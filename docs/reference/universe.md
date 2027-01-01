# The universe: `kind: universe`

<!-- Made by tools/gen_reference.py from lunorbit's field tables (spec 0032 section 8.3); do not edit. -->

A quantity is written with its unit (`500 km`, `15 mN`), in any unit of its dimension; the units column lists the usual ones. An adjustable value is `[~|=] VALUE [in (MIN, MAX)] [| SCALE]` (spec 0032 section 1.2). Limits are in the internal unit. The document's root type comes first.

## Universe

A lunorbit universe: the bodies, the spacecraft and the dynamics a scenario's trajectories fly in.

A document: `kind: universe`.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `name` | text |  | required |  | Its name, for messages and results. |
| `constants` | list of path |  |  |  | NAIF text kernels of the bodies' constants (BODYnnn_GM, BODYnnn_RADII); relative paths resolve against the directory of this file. |
| `ephemerides` | list of path |  |  |  | SPK files; relative paths resolve against the directory of this file. Later files take precedence. |
| `orientations` | list of path |  |  |  | Binary PCK files of bodies' orientation (spec 0034: the Moon's principal axes, moon_pa_de440_200625.bpc); relative paths as for the ephemerides. Later files take precedence. |
| `earth_orientation` | [EarthOrientation](#earthorientation) |  |  |  | The Earth's orientation, needed by spherical_harmonics and drag; relative paths as for the ephemerides. |
| `bodies` | list of [Body](#body), each by its name |  | required |  | The bodies. |
| `spacecraft` | list of [Spacecraft](#spacecraft), each by its name |  |  |  | The spacecraft. |
| `dynamics` | list of [UniverseDynamics](#universedynamics), each by its name |  | required |  | The dynamics. |
| `axes` | list of [Axes](#axes), each by its name |  |  |  | Named axes (a body's equator or its rotating axes), beside 'icrf'. |
| `stations` | list of [Station](#station), each by its name |  |  |  | Ground stations, whose look the problem's functions take. |

## EarthOrientation

The Earth's orientation, ITRF to ICRF (IERS Conventions 2010, spec 0011).

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `precession_nutation` | list of path |  | required |  | The IERS tables 5.2a, 5.2b and 5.2d (X, Y and s + XY/2 of IAU 2006/2000A), in this order. |
| `eop` | path |  | required |  | IERS finals2000A file (UT1 - UTC, pole coordinates, dX, dY). |

## Body

A body, by its name alone or with the constants that replace the kernels': its NAIF ID, gravitational parameter, gravity field and shape.

An entry of a list by name: `name` is its name.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `name` | text |  | required |  | Its name, unique among the bodies; forces and centres refer to the body by it. |
| `naif_id` | integer |  |  |  | NAIF ID in the ephemerides and the kernels; none: NAIF's id of the name. |
| `gm` | quantity | km^3/s^2 |  | > 0 km^3/s^2 | Gravitational parameter; none: BODYnnn_GM of the kernels. |
| `radius` | quantity | km, m |  | > 0 km | Reference radius of the gravity field; none: the first of BODYnnn_RADII of the kernels. |
| `j2` | number |  |  |  | Unnormalised J2 of the gravity field. |
| `shape` | [Shape](#shape) |  |  |  | Shape, for heights, stations, drag and shadows; none: the spheroid of BODYnnn_RADII of the kernels, where its first two radii are equal. |
| `sources` | [ConstantSources](#constantsources) |  |  |  | The kernels that gave its constants: written by resolution, read and ignored (resolution writes them anew). |

## Shape

A body's shape: an oblate spheroid about the z-axis of its axes.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `equatorial_radius` | quantity | km, m | required |  | Equatorial radius. |
| `flattening` | number |  | `0` |  | Flattening (a - b) / a (default 0: a sphere). |

## ConstantSources

The kernels that gave a body's constants, as resolution writes them.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `gm` | path |  |  |  | The kernel of its gm. |
| `radius` | path |  |  |  | The kernel of its radius. |
| `shape` | path |  |  |  | The kernel of its shape. |

## Spacecraft

A spacecraft: what does not change along a trajectory. Its mass is a state's (ADR-0032 decision 5).

An entry of a list by name: `name` is its name.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `name` | text |  | required |  | Its name, unique among the spacecraft; a trajectory names it. |
| `thrusters` | list of [Thruster](#thruster), each by its name |  |  |  | Its thrusters. |

## Thruster

A thruster: its thrust at the full setting and its specific impulse.

An entry of a list by name: `name` is its name.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `name` | text |  | required |  | Its name, unique among the spacecraft's thrusters; a thrust term names it. |
| `thrust` | adjustable quantity | N, mN, kN | required | > 0 kN | Thrust at the full setting. |
| `specific_impulse` | adjustable quantity | s, min, h, d | required | > 0 s | Specific impulse. |

## UniverseDynamics

A dynamics: force terms about a central body, with the parameters they name; an arc names it.

An entry of a list by name: `name` is its name.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `name` | text |  | required |  | Its name, unique among the dynamics; an arc names it. |
| `center` | name of a [Body](#body) |  | required |  | The central body, one of the bodies. |
| `span` | [Span](#span) |  |  |  | Time interval the dynamics covers. Without it, the common coverage of the ephemerides for the third bodies. |
| `parameters` | list of [Parameter](#parameter) |  |  |  | Parameters, by unique name, that the forces name. |
| `forces` | list of one of `point_mass` ([PointMass](#pointmass)), `zonal_j2` ([ZonalJ2](#zonalj2)), `third_body` ([ThirdBody](#thirdbody)), `spherical_harmonics` ([SphericalHarmonics](#sphericalharmonics)), `drag` ([Drag](#drag)), `solar_radiation_pressure` ([SolarRadiationPressure](#solarradiationpressure)), `empirical` ([Empirical](#empirical)), `solid_tides` ([SolidTides](#solidtides)), `thrust` ([Thrust](#thrust)), `cr3bp` ([CircularThreeBody](#circularthreebody)), `bicircular` ([Bicircular](#bicircular)) |  | required |  | Force terms, summed in this order. |

## Span

Time interval the model covers.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `start` | epoch (TDB) |  | required |  | First epoch. |
| `end` | epoch (TDB) |  | required |  | Last epoch. |

## Parameter

A model parameter: forces refer to it by name; its value can be changed, or differentiated, per run.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `name` | text |  | required |  | Unique name. |
| `value` | number |  | `1` |  | Nominal value (default 1). |

## PointMass

Point-mass gravity of the centre.

An alternative: `type: point_mass`.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `body` | text |  | required |  | The centre. |
| `scale` | text |  |  |  | Parameter that multiplies the acceleration. |

## ZonalJ2

J2 gravity of the centre; the centre needs a radius.

An alternative: `type: zonal_j2`.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `body` | text |  | required |  | The centre. |
| `scale` | text |  |  |  | Parameter that multiplies the acceleration. |

## ThirdBody

Point-mass perturbation of a third body, from the ephemerides.

An alternative: `type: third_body`.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `body` | text |  | required |  | The third body; not the centre. |
| `scale` | text |  |  |  | Parameter that multiplies the acceleration. |
| `indirect_oblateness` | true or false |  | `false` |  | Add the acceleration of the centre by the body through the centre's J2. |

## SphericalHarmonics

Spherical-harmonic gravity of the centre in its body-fixed axes, degrees 2 to `degree` (spec 0012): the Earth's in ITRF, another body's in the axes of its `model` (spec 0035).

An alternative: `type: spherical_harmonics`.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `body` | text |  | required |  | The centre. |
| `scale` | text |  |  |  | Parameter that multiplies the acceleration. |
| `field` | path |  | required |  | ICGEM .gfc file or PDS SHADR table, fully normalised; relative paths resolve against the directory of this file. |
| `degree` | integer |  | required |  | Highest degree (2 to 200). |
| `order` | integer |  | required |  | Highest order (at most the degree). |
| `epoch` | epoch (TDB) |  |  |  | Epoch of the time-variable coefficients (gfct with drifts). Without it, the start of the span. |
| `model` | one of `itrf`, `pa`, `me`, `iau` |  |  |  | The field's axes: the Earth's ITRF without it (from earth_orientation); another body's pa, me or iau, from the orientations and constants (the field's file states its frame: GL1800F's is pa). |

## Drag

Cannonball drag in the centre's atmosphere, co-rotating with ITRF (spec 0014); the centre (the Earth) needs a shape, and the model earth_orientation.

An alternative: `type: drag`.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `body` | text |  | required |  | The centre; the Earth. |
| `scale` | text |  |  |  | Parameter that multiplies the acceleration (cd: 1 and scale: Cd estimate cd). |
| `area` | quantity | m^2, km^2 | required |  | Cross-section area. |
| `mass` | quantity | kg, g | `0 kg` |  | Mass; none where the model has a spacecraft (spec 0027). |
| `cd` | number |  | required |  | Drag coefficient. |
| `atmosphere` | one of `exponential` ([ExponentialAtmosphere](#exponentialatmosphere)), `nrlmsise00` ([Nrlmsise00Atmosphere](#nrlmsise00atmosphere)) |  | required |  | Density model. |
| `mass_parameter` | text |  |  |  | Parameter that is the spacecraft's mass [kg] (spec 0026): the term acts on mass / its value; on every drag and radiation pressure term or on none. |

## ExponentialAtmosphere

Density reference_density exp( -( h - reference_height ) / scale_height ) on the geodetic height h.

An alternative: `type: exponential`.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `reference_height` | quantity | km, m | required |  | Height of the reference density. |
| `reference_density` | quantity | kg/m^3, kg/km^3 | required |  | Density at the reference height. |
| `scale_height` | quantity | km, m | required |  | Scale height. |

## Nrlmsise00Atmosphere

NRLMSISE-00's effective mass density for drag (spec 0016), with every switch on and the Ap array (or the daily Ap).

An alternative: `type: nrlmsise00`.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `space_weather` | path |  | required |  | CelesTrak's SW-All.csv; its daily rows must cover the span from four days before its start to a day after its end. Relative paths resolve against the directory of this file. |
| `daily_ap` | true or false |  | `false` |  | The magnetic activity from the day's Ap alone (NRL's SW(9) = 1) in place of the 3-hour Ap array (the default, false). |

## SolarRadiationPressure

Cannonball solar radiation pressure with a conical shadow (spec 0014); occulters and the Sun need a shape (their radii).

An alternative: `type: solar_radiation_pressure`.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `body` | text |  | required |  | The source; the Sun. |
| `scale` | text |  |  |  | Parameter that multiplies the acceleration (cr: 1 and scale: Cr estimate cr). |
| `area` | quantity | m^2, km^2 | required |  | Cross-section area. |
| `mass` | quantity | kg, g | `0 kg` |  | Mass; none where the model has a spacecraft (spec 0027). |
| `cr` | number |  | required |  | Reflectivity coefficient. |
| `occulters` | list of text |  |  |  | Bodies that cast shadows (at most four); the centre may be one. |
| `mass_parameter` | text |  |  |  | Parameter that is the spacecraft's mass [kg] (spec 0026): the term acts on mass / its value; on every drag and radiation pressure term or on none. |

## Empirical

Accelerations in the radial, along-track and cross-track directions about the centre (spec 0014): constant, and once per revolution (a cosine and a sine of the argument of latitude from the ascending node on ICRF's equator); each component is a parameter whose value is the acceleration in km/s^2.

An alternative: `type: empirical`.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `body` | text |  | required |  | The centre. |
| `radial` | text |  |  |  | Parameter of the radial component (km/s^2). |
| `along_track` | text |  |  |  | Parameter of the along-track component (km/s^2). |
| `cross_track` | text |  |  |  | Parameter of the cross-track component (km/s^2). |
| `radial_cos` | text |  |  |  | Parameter of the radial component's cosine amplitude (km/s^2). |
| `radial_sin` | text |  |  |  | Parameter of the radial component's sine amplitude (km/s^2). |
| `along_track_cos` | text |  |  |  | Parameter of the along-track component's cosine amplitude (km/s^2). |
| `along_track_sin` | text |  |  |  | Parameter of the along-track component's sine amplitude (km/s^2). |
| `cross_track_cos` | text |  |  |  | Parameter of the cross-track component's cosine amplitude (km/s^2). |
| `cross_track_sin` | text |  |  |  | Parameter of the cross-track component's sine amplitude (km/s^2). |

## SolidTides

The solid Earth tides of the IERS Conventions 2010 (spec 0016): the changes of the centre's geopotential coefficients of degree 2 to 4 raised by the tide-raising bodies; the centre (the Earth) needs the model's earth_orientation.

An alternative: `type: solid_tides`.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `body` | text |  | required |  | The centre; the Earth. |
| `scale` | text |  |  |  | Parameter that multiplies the acceleration. |
| `bodies` | list of text |  | required |  | The tide-raising bodies (the Moon and the Sun), each a body with a gm. |
| `frequency_dependence` | true or false |  | `true` |  | Step 2: the frequency dependence of the Love numbers k2m (IERS Tables 6.5a-c). |
| `pole_tide` | true or false |  | `true` |  | The solid Earth pole tide (IERS section 6.4). |

## Thrust

A thruster's thrust over the spacecraft's mass, with its mass flow (spec 0027): three components that are parameters whose values are the thrust in kN, held in the orbital frame (radial, along_track, cross_track: RTN about the centre) or fixed in ICRF (x, y, z); not both. With a spacecraft, the term names its thruster and gives no mass; without one, it gives its specific_impulse and mass.

An alternative: `type: thrust`.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `body` | text |  | required |  | The centre (the RTN axes are about it). |
| `radial` | text |  |  |  | Parameter of the radial component (kN). |
| `along_track` | text |  |  |  | Parameter of the along-track component (kN). |
| `cross_track` | text |  |  |  | Parameter of the cross-track component (kN). |
| `x` | text |  |  |  | Parameter of the ICRF x component (kN). |
| `y` | text |  |  |  | Parameter of the ICRF y component (kN). |
| `z` | text |  |  |  | Parameter of the ICRF z component (kN). |
| `thruster` | text |  |  |  | The spacecraft's thruster: its specific impulse. |
| `specific_impulse` | quantity | s, min, h, d | `0 s` |  | Specific impulse; none with a spacecraft. |
| `mass` | quantity | kg, g | `0 kg` |  | Mass; none where the model has a spacecraft. |
| `mass_parameter` | text |  |  |  | Parameter that is the spacecraft's mass [kg] (spec 0026); none where the model has a spacecraft. |

## CircularThreeBody

The circular restricted three-body problem (spec 0032 section 11): the primary and the secondary on circles about their barycentre, the dynamics' centre, in the plane of ICRF's x and y, the secondary on +x at the epoch; the dynamics' whole gravity, with thrust alone beside it.

An alternative: `type: cr3bp`.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `body` | text |  | required |  | The primary. |
| `secondary` | text |  | required |  | The secondary. |
| `distance` | quantity | km, m | required |  | The two bodies' distance. |
| `epoch` | epoch (TDB) |  | `2000-01-01T00:00:00 TDB` |  | Where the secondary is on ICRF's +x. |

## Bicircular

The bicircular model (spec 0032 section 11): the circular restricted three-body problem's two bodies and the Sun on a circle about their barycentre in their plane, at the Keplerian rate of the three gm; the dynamics' whole gravity, with thrust alone beside it.

An alternative: `type: bicircular`.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `body` | text |  | required |  | The primary. |
| `secondary` | text |  | required |  | The secondary. |
| `distance` | quantity | km, m | required |  | The two bodies' distance. |
| `epoch` | epoch (TDB) |  | `2000-01-01T00:00:00 TDB` |  | Where the secondary is on ICRF's +x. |
| `sun` | text |  | required |  | The Sun. |
| `sun_distance` | quantity | km, m | required |  | The Sun's distance from the barycentre. |
| `sun_angle` | quantity | deg, rad | `0 rad` |  | The Sun's angle from the secondary's direction at the epoch. |

## Axes

Named axes of orbital elements, Cartesian states, a fraction's arcs and node events (spec 0032 sections 7.1, 9.1 and 10.3); 'icrf' needs no entry.

An entry of a list by name: `name` is its name.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `name` | text |  | required |  | Its name, unique among the axes, not 'icrf'; elements, fractions and events name it. |
| `type` | one of `equator`, `body_fixed`, `rotating` |  | required |  | The axes' type. |
| `body` | name of a [Body](#body) |  | required |  | The body whose equator or rotating axes they are, or the first of two bodies'. |
| `model` | one of `itrf`, `pa`, `me`, `iau` |  |  |  | Where a body's equator or body-fixed axes come from; required but for the Earth's (ITRF, its equator the CIP's); none for two bodies' axes. |
| `secondary` | name of a [Body](#body) |  |  |  | The second of two bodies' axes (type rotating); none for the others. |
| `epoch` | epoch (TDB) |  |  |  | The axes fixed at this epoch; none: at the epoch of each use (of date). |

## Station

A ground station (spec 0032 section 9.3, spec 0022): geodetic on its body's ellipsoid, turning with the body's body-fixed axes.

An entry of a list by name: `name` is its name.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `name` | text |  | required |  | Its name, unique among the stations; its functions name it, as STATION.FUNCTION. |
| `body` | name of a [Body](#body) |  | required |  | The body it stands on, one of the universe's; the body's shape is its ellipsoid. |
| `axes` | name of a [Axes](#axes) |  | required |  | The body's body-fixed axes it turns with: the universe's, of type body_fixed. |
| `latitude` | quantity | deg, rad | required | ≥ -1.5707963267948966 rad, ≤ 1.5707963267948966 rad | Geodetic latitude. |
| `longitude` | quantity | deg, rad | required |  | Longitude, east. |
| `height` | quantity | km, m | required |  | Above the body's ellipsoid. |
| `mask` | quantity | deg, rad | `0 rad` | ≥ -1.5707963267948966 rad, ≤ 1.5707963267948966 rad | The lowest elevation it tracks at; none: 0 deg. |
| `horizon` | list of [HorizonPoint](#horizonpoint) |  |  |  | The mask by azimuth: points sorted by azimuth, joined by straight lines round through north (spec 0022 (6)); none: the constant mask. |

## HorizonPoint

A point of a station's horizon (spec 0022 (6)): the lowest elevation it tracks at towards an azimuth.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `azimuth` | quantity | deg, rad | required | ≥ 0 rad, < 6.283185307179586 rad | From north towards east, 0 to 360 deg. |
| `elevation` | quantity | deg, rad | required | ≥ -1.5707963267948966 rad, ≤ 1.5707963267948966 rad | The lowest elevation tracked there. |
