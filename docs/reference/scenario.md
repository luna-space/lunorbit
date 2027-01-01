# The scenario: `kind: scenario`

<!-- Made by tools/gen_reference.py from lunorbit's field tables (spec 0032 section 8.3); do not edit. -->

A quantity is written with its unit (`500 km`, `15 mN`), in any unit of its dimension; the units column lists the usual ones. An adjustable value is `[~|=] VALUE [in (MIN, MAX)] [| SCALE]` (spec 0032 section 1.2). Limits are in the internal unit. The document's root type comes first.

## Scenario

A scenario: a universe, a trajectory and optionally a problem, solved together.

A document: `kind: scenario`.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `universe` | path of its file, or [Universe](#universe) in place |  | required |  | The universe: the path of its file, relative to the scenario's, or the document in place. |
| `trajectory` | path of its file, or [Trajectory](#trajectory) in place |  | required |  | The trajectory: the path of its file, relative to the scenario's, or the document in place. |
| `problem` | path of its file, or [Problem](#problem) in place |  |  |  | The problem: the path of its file, relative to the scenario's, or the document in place. |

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

## Trajectory

A lunorbit trajectory: a spacecraft's timeline of control points, arcs and matches in time order, in a universe's dynamics (spec 0032 sections 6 and 12).

A document: `kind: trajectory`.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `name` | text |  | required |  | Its name, for messages and results. |
| `spacecraft` | name of a [Spacecraft](#spacecraft) |  |  |  | A spacecraft of the universe; none: a flight that needs no thruster, in dynamics where the mass does not act. |
| `timeline` | list of [TimelineEntry](#timelineentry), each by its name |  | required |  | The entries, in time order. |

## TimelineEntry

A timeline's entry in time order (spec 0032 section 12.1): a control point (a state), an arc in flight until its end, an impulse (section 7.3) or a match.

An entry of a list by name: `name` is its name.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `name` | text |  | required |  | Its name, unique in the timeline; addresses and constraints name it. |
| `type` | one of `flight`, `impulse`, `control`, `match` |  | `flight` |  | control, flight, impulse or match; left out: flight. |
| `epoch` | adjustable epoch (TDB) |  |  |  | A control point's epoch, in TDB. |
| `mass` | adjustable quantity | kg, g |  | > 0 kg | A control point's mass. |
| `orbit` | one of `keplerian` ([KeplerianOrbit](#keplerianorbit)), `cartesian` ([CartesianOrbit](#cartesianorbit)), `asymptote` ([AsymptoteOrbit](#asymptoteorbit)) |  |  |  | A control point's orbit, by its type. |
| `dynamics` | name of a [UniverseDynamics](#universedynamics) |  |  |  | An arc in flight's dynamics, one of the universe's. |
| `thrust` | [ArcThrust](#arcthrust) |  |  |  | An arc in flight's thrust; none: a coast. |
| `end` | an arc's end: its line or [EndCondition](#endcondition) |  |  |  | Where an arc in flight's propagation stops, flown forward or backward: a duration, an epoch or an event. |
| `delta_v` | adjustable quantity | km/s, m/s |  | ≥ 0 km/s | An impulse's speed change, 0 or more, along its law. |
| `law` | one of `along_track` ([AlongTrackLaw](#alongtracklaw), or the type alone), `spherical` ([SphericalLaw](#sphericallaw)), `stereographic` ([StereographicLaw](#stereographiclaw)), `costates` ([CostatesLaw](#costateslaw)) |  |  |  | An impulse's direction: in the axes of the state before it (rtn or tnw), or in icrf. |
| `thruster` | name of a [Thruster](#thruster) |  |  |  | An impulse's thruster: the mass after it by the rocket equation with its specific impulse. |
| `mass_drop` | adjustable quantity | kg, g |  | ≥ 0 kg | An impulse's mass dropped (a separation), 0 or more; not with a thruster. |

## KeplerianOrbit

An orbit by its Keplerian elements about a body.

An alternative: `type: keplerian`.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `center` | name of a [Body](#body) |  | required |  | The central body, one of the universe's: the arc's dynamics' centre. |
| `frame` | name of a [Axes](#axes) |  | required |  | The elements' axes: icrf, or the universe's named axes. |
| `semi_major_axis` | adjustable quantity | km, m |  |  | Semi-major axis, negative beyond e = 1; or 'periapsis_radius'. |
| `periapsis_radius` | adjustable quantity | km, m |  | > 0 km | Periapsis radius, for any eccentricity (the parabola too); or 'semi_major_axis'. |
| `eccentricity` | adjustable number or percentage |  | required | ≥ 0 | Eccentricity, 0 or more (not 1 with a semi-major axis). |
| `inclination` | adjustable quantity | deg, rad | required | ≥ 0 rad, ≤ 3.141592653589793 rad | Inclination, 0 to 180 deg. |
| `node` | adjustable quantity | deg, rad | required |  | Right ascension of the ascending node. |
| `argument_of_perigee` | adjustable quantity | deg, rad | required |  | Argument of perigee. |
| `true_anomaly` | adjustable quantity | deg, rad | required |  | True anomaly, inside the asymptotes beyond e = 1. |

## CartesianOrbit

A Cartesian state about a body (spec 0032 section 10.1): the position in its axes and the velocity relative to them (the transport term where the axes turn; axes fixed at an epoch, and ICRF's, give inertial components).

An alternative: `type: cartesian`.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `center` | name of a [Body](#body) |  | required |  | The central body, one of the universe's. |
| `frame` | name of a [Axes](#axes) |  | required |  | The components' axes: icrf, or the universe's named axes. |
| `x` | adjustable quantity | km, m | required |  | The position's x. |
| `y` | adjustable quantity | km, m | required |  | The position's y. |
| `z` | adjustable quantity | km, m | required |  | The position's z. |
| `vx` | adjustable quantity | km/s, m/s | required |  | The velocity's x, relative to the axes. |
| `vy` | adjustable quantity | km/s, m/s | required |  | The velocity's y, relative to the axes. |
| `vz` | adjustable quantity | km/s, m/s | required |  | The velocity's z, relative to the axes. |

## AsymptoteOrbit

A hyperbola about a body by its asymptote (spec 0036 section 2.2): the periapsis radius, the speed at infinity, the asymptote's direction in the frame's axes, the angle of B in the B-plane from T (along S x z) towards R, and the true anomaly.

An alternative: `type: asymptote`.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `center` | name of a [Body](#body) |  | required |  | The central body, one of the universe's. |
| `frame` | name of a [Axes](#axes) |  | required |  | The asymptote's axes, their z the B-plane's pole: icrf, or the universe's. |
| `direction` | one of `incoming`, `outgoing` |  | `incoming` |  | incoming (before the periapsis) or outgoing (after it). |
| `periapsis_radius` | adjustable quantity | km, m | required | > 0 km | Periapsis radius. |
| `v_infinity` | adjustable quantity | km/s, m/s | required | > 0 km/s | Speed at infinity. |
| `right_ascension` | adjustable quantity | deg, rad | required |  | The asymptote's right ascension. |
| `declination` | adjustable quantity | deg, rad | required | ≥ -1.5707963267948966 rad, ≤ 1.5707963267948966 rad | The asymptote's declination, -90 to 90 deg. |
| `b_plane_angle` | adjustable quantity | deg, rad | required |  | The angle of B from T towards R. |
| `true_anomaly` | adjustable quantity | deg, rad | required |  | True anomaly, 0 at the periapsis. |

## ArcThrust

An arc's thrust: a thruster, its law, its share of each revolution and what it does in the shadow.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `thruster` | name of a [Thruster](#thruster) |  | required |  | A thruster of the trajectory's spacecraft. |
| `law` | one of `along_track` ([AlongTrackLaw](#alongtracklaw), or the type alone), `spherical` ([SphericalLaw](#sphericallaw)), `stereographic` ([StereographicLaw](#stereographiclaw)), `costates` ([CostatesLaw](#costateslaw)) |  | required |  | The thrust's direction. |
| `fraction` | adjustable number or percentage |  |  | > 0, ≤ 1 | The share of each revolution with the engine on, the arcs centred on the nodes; none: 100 %. |
| `axes` | name of a [Axes](#axes) |  |  |  | With a fraction: the axes on whose equator's nodes its arcs are centred, icrf or the universe's. |
| `eclipses` | one of `thrust`, `coast` |  |  |  | In the shadow: thrust, or coast (the dynamics need the body's shadow: a radiation pressure term with occulters); none: thrust. |
| `light_threshold` | number or percentage |  |  | > 0, < 1 | With 'eclipses: coast': the shadow factor below which the engine is off, within ( 0, 1 ); none: 1/2. |

## AlongTrackLaw

Along the RTN axes' T: in the orbit's plane, perpendicular to the radius, with the motion. No parameters.

An alternative: `type: along_track`.

No fields.

## SphericalLaw

A direction by two angles in a frame: along it at zero, turned in the orbit's plane towards the outward axis, then out of the plane towards the orbital momentum.

An alternative: `type: spherical`.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `frame` | one of `rtn`, `tnw`, `icrf` |  | required |  | The axes: rtn or tnw of the state, or icrf, fixed in space. |
| `in_plane` | adjustable quantity | deg, rad | required |  | The angle in the orbit's plane, towards the outward axis; in icrf the right ascension. |
| `out_of_plane` | adjustable quantity | deg, rad | required |  | The angle out of the orbit's plane, towards the orbital momentum; in icrf the declination. |

## StereographicLaw

A direction by the stereographic projection about a frame's along axis: smooth for every ( u, w ), along the axis at zero, its opposite only at infinity.

An alternative: `type: stereographic`.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `frame` | one of `rtn`, `tnw`, `icrf` |  | required |  | The axes: rtn or tnw of the state, or icrf, fixed in space. |
| `u` | adjustable number |  | required |  | Towards the outward axis (about half the in-plane angle near zero). |
| `w` | adjustable number |  | required |  | Towards the orbital momentum (about half the out-of-plane angle near zero). |

## CostatesLaw

The averaged design's law (spec 0032 section 7.9): the thrust along the primer of the osculating equinoctial elements ( p, f, g, h, k ) in fixed axes, the costates at nodes equally spaced over the arc's duration, linear between them.

An alternative: `type: costates`.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `axes` | name of a [Axes](#axes) |  | required |  | The elements' axes: icrf, or the universe's axes fixed at an epoch. |
| `nodes` | list of a costate node: its line or [CostateNode](#costatenode) |  | required |  | Two nodes or more, the first at the arc's start and the last at its end: each the costates of ( ln p, f, g, h, k ), '~' or a scale freeing it on its sphere. |

## CostateNode

A costate node's long form: what its line says, key by key.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `costates` | 5 numbers |  | required |  | The costates of ( ln p, f, g, h, k ), not all zero. |
| `free` | true or false |  |  |  | true: it moves on its sphere (four unknowns about its direction); left out: true where a scale is given. |
| `scale` | number |  |  | > 0 | The scale of its four unknowns; none: 1. |

## EndCondition

Where an arc's propagation stops, one of a duration, an epoch and an event (spec 0032 section 12.1).

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `duration` | adjustable quantity | s, min, h, d |  | ≥ 0 s | How long it flies, ahead or back: 0 or more. |
| `epoch` | adjustable epoch (TDB) |  |  |  | When it stops, in TDB. |
| `event` | one of `apogee`, `perigee`, `ascending_node`, `descending_node`, `function` |  |  |  | The event that stops it, of the orbit about the arc's dynamics' centre, or a function's. |
| `function` | one of `semi_major_axis`, `eccentricity`, `perigee_radius`, `apogee_radius`, `inclination`, `node`, `argument_of_perigee`, `argument_of_latitude`, `true_anomaly`, `radius`, `speed`, `x`, `y`, `z`, `vx`, `vy`, `vz`, `radial_velocity`, `mass`, `epoch`, `longitude`, `latitude`, `height`, `elevation`, `azimuth`, `range`, `range_rate`, `above_mask`, `clearance`, `jacobi`, `c3`, `v_infinity`, `b_dot_r`, `b_dot_t`, `incoming_right_ascension`, `incoming_declination`, `outgoing_right_ascension`, `outgoing_declination`, `flight_path_angle`, `delta_v`, `light`, `penumbra`, `umbra`, `beta`, `right_ascension`, `declination` |  |  |  | A function's event: the function, the problem's catalogue's. |
| `body` | name of a [Body](#body) |  |  |  | A function's body, where it has one: the state taken about it. |
| `station` | name of a [Station](#station) |  |  |  | A station's look: the station. |
| `axes` | name of a [Axes](#axes) |  |  |  | A node's axes, whose equator it crosses, or a function's: icrf, or the universe's named axes. |
| `value` | value |  |  |  | A function's event: the value it reaches, in its unit. |
| `direction` | one of `rising`, `falling`, `either` |  |  |  | A function's event: rising, falling or either; none: either. |
| `occurrence` | integer |  |  | ≥ 1 | Which occurrence stops it, counted from where it starts in the way it flies; none: 1. |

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
| `body` | name of a [Body](#body) |  |  |  | The orbit's body, one of the universe's; a function of a state's orbit only. |
| `station` | name of a [Station](#station) |  |  |  | The station, one of the universe's; a station's look only (section 9.3). |
| `axes` | name of a [Axes](#axes) |  |  |  | The axes of a function that needs them: icrf, or the universe's named axes (the place: its body's body-fixed ones). |
| `mean` | true or false |  |  |  | The elements' mean in place of the osculating ones; none: false. |
| `at` | a point (ARC.start, ARC.end or a control point): its line or [ArcPoint](#arcpoint) |  |  |  | The point: ARC.start, ARC.end or a control point's name; none: delta_v's sum over the impulses. |
| `scale` | value |  |  |  | The objective's scale, in the function's unit (a duration for 'epoch'); none: the solver's objective_scale. |

## ArcPoint

A point of the trajectory: an arc's start or end, or a control point.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `arc` | name of a [TimelineEntry](#timelineentry) |  | required |  | An arc of the trajectory; or a control point, with the point 'state'. |
| `point` | one of `start`, `end`, `state` |  | required |  | Its start, its end or, a control point's, its state. |

## ConstraintForm

A constraint: a function at a point or over an arc within its relation (spec 0032 sections 1.3, 7.4).

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `function` | one of `semi_major_axis`, `eccentricity`, `perigee_radius`, `apogee_radius`, `inclination`, `node`, `argument_of_perigee`, `argument_of_latitude`, `true_anomaly`, `radius`, `speed`, `x`, `y`, `z`, `vx`, `vy`, `vz`, `radial_velocity`, `mass`, `epoch`, `longitude`, `latitude`, `height`, `elevation`, `azimuth`, `range`, `range_rate`, `above_mask`, `clearance`, `jacobi`, `c3`, `v_infinity`, `b_dot_r`, `b_dot_t`, `incoming_right_ascension`, `incoming_declination`, `outgoing_right_ascension`, `outgoing_declination`, `flight_path_angle`, `delta_v`, `light`, `penumbra`, `umbra`, `beta`, `right_ascension`, `declination` |  | required |  | The function (spec 0032 sections 7.4 and 9.2). |
| `body` | name of a [Body](#body) |  |  |  | The orbit's body, one of the universe's; a function of a state's orbit only. |
| `station` | name of a [Station](#station) |  |  |  | The station, one of the universe's; a station's look only (section 9.3). |
| `axes` | name of a [Axes](#axes) |  |  |  | The axes of a function that needs them: icrf, or the universe's named axes (the place: its body's body-fixed ones). |
| `mean` | true or false |  |  |  | The elements' mean in place of the osculating ones; none: false. |
| `equal` | value |  |  |  | The value it equals, in the function's unit (an epoch for 'epoch'). |
| `min` | value |  |  |  | Its lower bound, in the function's unit. |
| `max` | value |  |  |  | Its upper bound, in the function's unit. |
| `at` | a point (ARC.start, ARC.end or a control point): its line or [ArcPoint](#arcpoint) |  |  |  | The point at which it holds: ARC.start, ARC.end or a control point's name. |
| `since` | a point (ARC.start, ARC.end or a control point): its line or [ArcPoint](#arcpoint) |  |  |  | With 'at': the function's change from this point to that one is what the relation holds, an epoch's a duration (section 12.7). |
| `over` | name of a [TimelineEntry](#timelineentry) |  |  |  | The arc in flight over which it holds. |
| `tolerance` | value |  |  |  | Its tolerance, in the function's unit (a duration for 'epoch'). |
| `places` | number |  |  | ≥ 1 | Over an arc: its places per revolution (section 7.6); none: 8. |

## Matching

The tolerances of the rows that hold a meeting's two sides together (spec 0032 section 7.2).

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `at` | name of a [TimelineEntry](#timelineentry) |  |  |  | In 'matches' only: the meeting, its match or control point (spec 0032 section 12.2). |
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
