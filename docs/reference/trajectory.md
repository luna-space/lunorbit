# The trajectory: `kind: trajectory`

<!-- Made by tools/gen_reference.py from lunorbit's field tables (spec 0032 section 8.3); do not edit. -->

A quantity is written with its unit (`500 km`, `15 mN`), in any unit of its dimension; the units column lists the usual ones. An adjustable value is `[~|=] VALUE [in (MIN, MAX)] [| SCALE]` (spec 0032 section 1.2). Limits are in the internal unit. The document's root type comes first.

## Trajectory

A lunorbit trajectory: a spacecraft's timeline of control points, arcs and matches in time order, in a universe's dynamics (spec 0032 sections 6 and 12).

A document: `kind: trajectory`.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `name` | text |  | required |  | Its name, for messages and results. |
| `spacecraft` | name of a `Spacecraft` |  |  |  | A spacecraft of the universe; none: a flight that needs no thruster, in dynamics where the mass does not act. |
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
| `dynamics` | name of a `UniverseDynamics` |  |  |  | An arc in flight's dynamics, one of the universe's. |
| `thrust` | [ArcThrust](#arcthrust) |  |  |  | An arc in flight's thrust; none: a coast. |
| `end` | an arc's end: its line or [EndCondition](#endcondition) |  |  |  | Where an arc in flight's propagation stops, flown forward or backward: a duration, an epoch or an event. |
| `delta_v` | adjustable quantity | km/s, m/s |  | ≥ 0 km/s | An impulse's speed change, 0 or more, along its law. |
| `law` | one of `along_track` ([AlongTrackLaw](#alongtracklaw), or the type alone), `spherical` ([SphericalLaw](#sphericallaw)), `stereographic` ([StereographicLaw](#stereographiclaw)), `costates` ([CostatesLaw](#costateslaw)) |  |  |  | An impulse's direction: in the axes of the state before it (rtn or tnw), or in icrf. |
| `thruster` | name of a `Thruster` |  |  |  | An impulse's thruster: the mass after it by the rocket equation with its specific impulse. |
| `mass_drop` | adjustable quantity | kg, g |  | ≥ 0 kg | An impulse's mass dropped (a separation), 0 or more; not with a thruster. |

## KeplerianOrbit

An orbit by its Keplerian elements about a body.

An alternative: `type: keplerian`.

| Key | Type | Units | Default | Limits | Description |
|---|---|---|---|---|---|
| `center` | name of a `Body` |  | required |  | The central body, one of the universe's: the arc's dynamics' centre. |
| `frame` | name of a `Axes` |  | required |  | The elements' axes: icrf, or the universe's named axes. |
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
| `center` | name of a `Body` |  | required |  | The central body, one of the universe's. |
| `frame` | name of a `Axes` |  | required |  | The components' axes: icrf, or the universe's named axes. |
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
| `center` | name of a `Body` |  | required |  | The central body, one of the universe's. |
| `frame` | name of a `Axes` |  | required |  | The asymptote's axes, their z the B-plane's pole: icrf, or the universe's. |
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
| `thruster` | name of a `Thruster` |  | required |  | A thruster of the trajectory's spacecraft. |
| `law` | one of `along_track` ([AlongTrackLaw](#alongtracklaw), or the type alone), `spherical` ([SphericalLaw](#sphericallaw)), `stereographic` ([StereographicLaw](#stereographiclaw)), `costates` ([CostatesLaw](#costateslaw)) |  | required |  | The thrust's direction. |
| `fraction` | adjustable number or percentage |  |  | > 0, ≤ 1 | The share of each revolution with the engine on, the arcs centred on the nodes; none: 100 %. |
| `axes` | name of a `Axes` |  |  |  | With a fraction: the axes on whose equator's nodes its arcs are centred, icrf or the universe's. |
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
| `axes` | name of a `Axes` |  | required |  | The elements' axes: icrf, or the universe's axes fixed at an epoch. |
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
| `body` | name of a `Body` |  |  |  | A function's body, where it has one: the state taken about it. |
| `station` | name of a `Station` |  |  |  | A station's look: the station. |
| `axes` | name of a `Axes` |  |  |  | A node's axes, whose equator it crosses, or a function's: icrf, or the universe's named axes. |
| `value` | value |  |  |  | A function's event: the value it reaches, in its unit. |
| `direction` | one of `rising`, `falling`, `either` |  |  |  | A function's event: rising, falling or either; none: either. |
| `occurrence` | integer |  |  | ≥ 1 | Which occurrence stops it, counted from where it starts in the way it flies; none: 1. |
