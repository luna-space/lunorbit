# Scenario documents

A scenario says what to fly and what to ask of the flight in four YAML documents:

| Document | `kind` | What it holds |
|---|---|---|
| Universe | `universe` | The bodies and their constants, the spacecraft and their thrusters, named axes, the dynamics (forces about a centre) and ground stations: everything a trajectory refers to by name |
| Trajectory | `trajectory` | A timeline: control points (states), arcs flown in the universe's dynamics forward or backward from them, impulses and matches; values to adjust carry their bounds and scales |
| Problem | `problem` | Constraints on functions where the arcs start and stop or along whole arcs, and an objective |
| Scenario | `scenario` | The three, by path or in place, to be solved together |

Each document is read through the same field tables as the C++ and Python classes, so a file, the C++
descriptions and the Python classes never differ. The [reference](../reference/README.md) lists every key of every
kind. The complete example is [`examples/scenario/`](../../examples/scenario/), solved by
[`examples/scenario.py`](../../examples/scenario.py):

```
PYTHONPATH=build/gate/python python examples/scenario.py examples/scenario/scenario.yaml
```

An editor completes the keys, shows what each means and marks mistakes, once a document's first line names its schema,
one of [`schema/`](../../schema/)'s files by its path from the document. In VS Code this needs Red Hat's YAML
extension:

```yaml
# yaml-language-server: $schema=../../schema/trajectory.schema.json
```

The names a document takes from another, such as a trajectory's bodies, axes and dynamics from its universe, are not in
the schema: lunorbit checks them when it reads the two together.

The question it answers: on a polar orbit at 7000 km, when is the earliest time to give the spacecraft an
along-track kick that Kiruna sees, if the kick has to raise the semi-major axis to 7020 km?

## 1. The universe

The Earth's orientation is needed for the axes of date and the Earth-fixed
axes; its file paths are relative to the document:

<!-- example: examples/scenario/universe.yaml#orientation -->
```yaml
earth_orientation:
  precession_nutation:
    - ../../oracle/cache/tab5.2a.txt
    - ../../oracle/cache/tab5.2b.txt
    - ../../oracle/cache/tab5.2d.txt
  eop: ../../oracle/independent/data/finals2000A_2026.txt
```

Bodies by name, their NAIF id and constants from NAIF text kernels (`constants`) where they are not written, and the
spacecraft with their thrusters (needed for burns, and where drag or radiation pressure act on a mass). The
spacecraft's mass is not here: it belongs to the trajectory's states.

<!-- example: examples/scenario/universe.yaml#bodies -->
```yaml
bodies:
  - name: Earth
    gm: 398600.4415 km^3/s^2
    radius: 6378.1363 km
    j2: 1.0826359e-3
    shape:
      equatorial_radius: 6378.137 km
      flattening: 0.0033528106647474805
spacecraft:
  - name: sat
    thrusters:
      - name: hall
        thrust: 50 mN
        specific_impulse: 1500 s
```

Values carry their units (`km^3/s^2`, `mN`, `s`); the reader converts them to the internal units (km, s, kg, rad).

Axes are named, `icrf` always exists. `type: equator` is a body's equator of date (the Earth's pole is the CIP);
`type: body_fixed` turns with the body (the Earth's is ITRF). Give axes an `epoch` to freeze them there.

<!-- example: examples/scenario/universe.yaml#axes -->
```yaml
axes:
  - name: date
    type: equator
    body: Earth
  - name: itrf
    type: body_fixed
    body: Earth
```

A dynamics is a centre and its forces over a span. Each arc of a trajectory is flown in one of them.

<!-- example: examples/scenario/universe.yaml#dynamics -->
```yaml
dynamics:
  - name: j2
    center: Earth
    span:
      start: 2026-01-01T00:00:00 TDB
      end: 2026-01-08T00:00:00 TDB
    forces:
      - type: point_mass
        body: Earth
      - type: zonal_j2
        body: Earth
```

A station stands on a body's ellipsoid (its `shape`, or the kernels' radii) and turns with its body-fixed axes.
`mask` is the lowest elevation it tracks at; `horizon` gives the mask by azimuth instead.

<!-- example: examples/scenario/universe.yaml#stations -->
```yaml
stations:
  - name: kiruna
    body: Earth
    axes: itrf
    latitude: 67.857 deg
    longitude: 20.964 deg
    height: 402 m
    mask: 5 deg
```

## 2. The trajectory

A trajectory is a timeline, its entries in time order. A control point (`type: control`) is a state: an epoch, a mass
and an orbit about a centre, its elements in named axes. An arc in flight (the default type) is flown in a dynamics of
the universe, from the control point before it forward or from the one after it backward, and each arc continues
where its neighbour on that side stops.

<!-- example: examples/scenario/trajectory.yaml#coast -->
```yaml
- name: injection
  type: control
  epoch: 2026-01-02T00:00:00 TDB
  mass: 500 kg
  orbit:
    type: keplerian
    center: Earth
    frame: date
    semi_major_axis: 7000 km
    eccentricity: 0.001
    inclination: 98 deg
    node: 0 deg
    argument_of_perigee: 0 deg
    true_anomaly: 0 deg
- name: coast
  dynamics: j2
  end: 2 h in (1 min, 3 h) | 1 min
```

A value written alone is fixed. A value with bounds or a scale is free: the solver may change it. The form is
`VALUE [in (MIN, MAX)] [| SCALE]`, with `~` to free and `=` to fix a value whatever else is written, and a bound left
out as `(MIN, )` or `(, MAX)`. Here the coast lasts between a minute and three hours, two hours to begin with, and the
solver measures it in minutes. An arc's `end` is where its propagation stops: a duration (`2 h`), an epoch
(`2026-01-02T03:00:00 TDB`) or an event (`apogee`, `ascending_node(date)`, a function reaching a value: [the three-body
page](three-body.md), section 1). An arc flown backward from a control point after it stops at its `end` too, earlier in
time.

An impulse is an arc of its own, an instant. Its velocity change is along its law, in the axes of the state before
the burn; its thruster's specific impulse gives the mass it burns (or write a `mass_drop`). An impulse before a control
point is flown backward from it like any arc, its law still read in the state before the burn:

<!-- example: examples/scenario/trajectory.yaml#kick -->
```yaml
- name: kick
  type: impulse
  thruster: hall
  delta_v: 10 m/s in (0 m/s, 100 m/s) | 1 m/s
  law: along_track
```

<!-- example: examples/scenario/trajectory.yaml#drift -->
```yaml
- name: drift
  dynamics: j2
  end: 1 h
```

An arc in flight may thrust: `thrust` names a thruster and a law (`along_track`, angles in RTN or TNW, the costates of
an averaged design), and a `fraction` of each revolution.

Several control points make a trajectory of several pieces. Arcs flown forward from one control point meet the next
control point; between an arc flown forward and one flown backward a `type: match` entry marks where they meet. The
solver closes each meeting (the problem's `matching` says how closely), so a transfer may be written from its departure
and its arrival at once:

```yaml
timeline:
  - name: departure
    type: control
    ...
  - name: climb
    dynamics: full
    end: 60 d in (30 d, 90 d)
  - name: meet
    type: match
  - name: approach              # flown backward from the slot
    dynamics: full
    end: 30 d
  - name: slot
    type: control
    ...
```

## 3. The problem

<!-- example: examples/scenario/problem.yaml#problem -->
```yaml
objective:
  goal: minimise
  function: epoch
  at: kick.start
  scale: 1 min
constraints:
  seen: kiruna.above_mask >= 0 deg @ kick.start
  raised: Earth.semi_major_axis = 7020 km @ kick.end | 1 m
  high: Earth.height(itrf) >= 500 km over drift
```

A constraint's line is `[mean] PREFIX.FUNCTION[(AXES)] RELATION VALUE @ POINT [since POINT] [| TOLERANCE]`, or
`over ARC` in place of the point. A point is `ARC.start`, where the arc's propagation starts, or `ARC.end`, where it
stops, whichever way it is flown; or a control point's name alone, its own state (`maximise mass @ slot`). Then:

- The prefix is a body (`Earth.semi_major_axis`: the osculating element of the state about the Earth) or a station
  (`kiruna.above_mask`: the elevation less the station's mask at the azimuth). Mass and epoch take no prefix.
- Functions that depend on the axes name them: `Earth.inclination(date)`, `Earth.node(itrf)` (the longitude of the
  node). `mean` takes the mean element over a revolution in the point's dynamics.
- The relation is `=`, `>=`, `<=` or `in (MIN, MAX)`; the value carries its unit. The tolerance, in the same unit, is
  how far from the value the solver may stop; every function has a default.
- `@ POINT since POINT` is about the function's change from the second point to the first, both of which the solver may
  move: `epoch <= 120 h @ arrival.end since departure` limits a transfer's time, and
  `EMB.x(earth_moon) = 0 km @ revolution.end since start` is one of the rows that close an orbit
  ([the three-body page](three-body.md), section 2).
- `over ARC` holds the constraint along the whole arc: at places spread over the arc's revolutions, with more added
  where the function leaves its range between them. Here the drift stays 500 km above the ellipsoid
  (`Earth.height(itrf)` is geodetic).

The objective's long form is shown above; its line, `minimise epoch @ kick.start`, has no scale. Without an objective
the solver looks for a trajectory that meets the constraints.

The functions:

| Kind | Functions |
|---|---|
| Elements about a body | `semi_major_axis`, `eccentricity`, `perigee_radius`, `apogee_radius`, `true_anomaly`, `radius`, `speed`; with axes `inclination`, `node`, `argument_of_perigee`, `argument_of_latitude` |
| A state about a body | `radial_velocity` (zero at an apsis); with axes `x`, `y`, `z`, `vx`, `vy`, `vz` (the velocity relative to the axes as they turn) |
| The place over a body, in its body-fixed axes | `longitude`, `latitude`, `height` (geodetic on the body's shape) |
| A station's look | `elevation`, `azimuth`, `range`, `range_rate`, `above_mask` ; of the line past a body `clearance(BODY)` |
| Axes that turn with two bodies | `jacobi(AXES)`, the Jacobi constant (no body; the CR3BP's C in a three-body dynamics) |
| The spacecraft | `mass`, `epoch` |

## 4. The scenario

<!-- example: examples/scenario/scenario.yaml#scenario -->
```yaml
schema_version: 1
kind: scenario
universe: universe.yaml
trajectory: trajectory.yaml
problem: problem.yaml
```

Each of `universe`, `trajectory` and `problem` is a path relative to the scenario or the document itself in place.
Without a problem, a scenario is a trajectory to fly.

## 5. Solve it from Python

<!-- example: examples/scenario.py#load -->
```python
# The scenario and its three documents, read and checked together; each free value is an unknown of the solve.
s = pb.Scenario.load(path)
for v in s.variables():
    print(f"{v.path}: {v.value:.6g} in ({v.min:.6g}, {v.max:.6g}), scale {v.scale:.6g}")
```

```
timeline.coast.end: 7200 in (60, 10800), scale 60
timeline.kick.delta_v: 0.01 in (0, 0.1), scale 0.001
```

The free values are the solve's unknowns, by their paths in the documents, in internal units (s, km/s).

<!-- example: examples/scenario.py#solve -->
```python
# The solve, with a line per iteration; then why it stopped and each row at the answer.
solution = s.solve(progress=lambda i: print(f"  iteration {i.iteration}: infeasibility {i.infeasibility:.2e}"))
print(solution.stop, "after", solution.iterations, "iterations; constraints met:", solution.met)
for row in solution.rows:
    print(f"{row.name}: {row.value:.9g} (violation {row.violation:.2g})")
```

```
  iteration 0: infeasibility 1.82e+05
  iteration 1: infeasibility 3.08e+03
  iteration 2: infeasibility 1.85e+01
  iteration 3: infeasibility 6.22e-04
converged after 3 iterations; constraints met: True
constraints.seen: -6.2196262e-10 (violation 0.00062)
constraints.raised: 7020 (violation 1.5e-05)
constraints.high[0]: 636.556979 (violation 0)
...
```

The solver is LUNOPT's sparse SQP. The rows' derivatives come from the flight's partials, so each iteration is a few
flights. The kick moved from two hours after the start to the moment Kiruna's pass begins (its elevation reaches the
5 deg mask, `seen` is 0). A violation is in tolerances: below 1 a row is met. `high[k]` are the drift's places.

<!-- example: examples/scenario.py#write -->
```python
# The answer as a scenario document, its values in the units they were read in.
print(solution.scenario.write())
```

The answer is written as a scenario document, its values in the units they were read in, the free ones moved:

```yaml
    - name: coast
      dynamics: j2
      end: 2.068945609041461 h in (1 min, 3 h) | 1 min
```

The documents are also classes, so a problem can be changed or written in code:

<!-- example: examples/scenario.py#code -->
```python
# A problem changed in code: a higher target, by the constraint's member, and a constraint added by its line.
p = s.problem
p.constraints[1].equal = 7040.0
p.constraints.append(pb.Constraint.from_line("mass", "mass >= 498 kg @ kick.end"))
higher = pb.solve(s.universe, s.trajectory, p)
print(f"to 7040 km: {higher.variable('timeline.kick.delta_v').value * 1e3:.3f} m/s, {higher.row('constraints.mass').value:.3f} kg")
```

`pb` is `lunorbit.problem`. `pb.solve(universe, trajectory, problem)` (`lunorbit.solve` too) solves the parts as
they are, and `pb.Scenario(universe, trajectory, problem)` puts them together as a document. `Universe.read`,
`Trajectory.read` and `pb.Problem.read` read each document alone, and `problem.check(universe, trajectory)` lists a
problem's errors; [Problems](problems.md) is the page on a solve from Python. In C++ the same is
`lunorbit::problem::load_scenario` and `lunorbit::problem::solve` (`lunorbit/problem/host/scenario.hpp`).

## 6. Another centre

A function's body need not be its arc's dynamics' centre. With the universe's `ephemerides` (SPK files), the state is
taken about that body at the point's epoch: `Moon.semi_major_axis @ arrival.end` on an arc flown about the Earth, or
`kiruna.elevation @ coast.end` on an arc flown about the Moon. A state's `center` may likewise be another body: its
elements are read about that body and turned into a state about the dynamics' centre before the flight. The
derivatives carry the body's motion. A `mean` about another body is refused (the mean is a coasting flight in the
point's dynamics). Arcs about different centres may follow each other: the state is carried into the next arc's
centre along the ephemerides, and a meeting compares its two sides about the later side's centre.

## More pages on scenarios

| Page | What its scenarios are |
|---|---|
| [The three-body problem](three-body.md) | The axes that turn with the Earth and the Moon; the circular restricted problem, periodic orbits of every family, their manifolds |
| [About the Moon](moon.md) | The Moon's frames, a halo orbit in the ephemerides, transfers to the Moon, eclipses and the stations' contacts |
| [First guesses, scans and finite burns](guesses.md) | A tool of one's own that writes the documents, called at many departures; the window about the best one; impulses made finite burns |

## Things to know

- Errors are located: a typo gives the file, the line, the column and the key's path, and the names that were
  meant (`no Station named 'kirna' (defined: kiruna); did you mean 'kiruna'?`). Every error of a document is
  listed, not only the first.
- A station on another body than the Earth needs that body's body-fixed axes, which come with their first use.
- The reference pages ([universe](../reference/universe.md), [trajectory](../reference/trajectory.md),
  [problem](../reference/problem.md), [scenario](../reference/scenario.md)) and the JSON Schemas in `schema/` are made
  from the tables, so an editor that reads JSON Schema can check the documents as you type.
