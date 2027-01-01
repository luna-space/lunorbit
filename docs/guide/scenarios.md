# Scenario documents

A scenario says what to fly and what to ask of the flight in four YAML documents (prototype; spec 0032, ADR-0032):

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

The Earth's orientation (spec 0011) is needed for the axes of date and the Earth-fixed axes; its file paths are
relative to the document:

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
`VALUE [in (MIN, MAX)] [| SCALE]`, with `~` to free and `=` to fix a value whatever else is written, and a bound left out
as `(MIN, )` or `(, MAX)`. Here the coast lasts between a minute and three hours, two hours to begin with, and the
solver measures it in minutes. An arc's `end` is where its propagation stops: a duration (`2 h`), an epoch
(`2026-01-02T03:00:00 TDB`) or an event (`apogee`, `ascending_node(date)`, a function reaching a value: section 7).
An arc flown backward from a control point after it stops at its `end` too, earlier in time.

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
  `EMB.x(earth_moon) = 0 km @ revolution.end since start` is one of the rows that close an orbit (section 8).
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

## 7. The Earth and the Moon

The lunar work starts from the frames of the restricted three-body problem, taken in the ephemerides. The universe of
[`examples/scenario/earth_moon/`](../../examples/scenario/earth_moon/) reads the Earth and the Moon from DE440s (JPL's
DE440 from 1849 to 2150, the lunar work's ephemerides; CMake downloads NAIF's file into `oracle/cache` with the tests'
data), their gm and the Earth-Moon barycentre's (NAIF id 3) from DE440's constants, and names the axes that turn with
the two bodies: x from the Earth towards the Moon, z along the Moon's orbital angular momentum.

<!-- example: examples/scenario/earth_moon/universe.yaml#universe -->
```yaml
schema_version: 1
kind: universe
name: earth-moon
constants:
  - ../../../oracle/cache/gm_de440.tpc
ephemerides:
  - ../../../oracle/cache/de440s.bsp
bodies:
  - Earth
  - Moon
  - name: EMB
    naif_id: 3
spacecraft:
  - name: probe
axes:
  - name: earth_moon
    type: rotating
    body: Earth
    secondary: Moon
dynamics:
  - name: lunar
    center: Earth
    span:
      start: 2026-01-01T00:00:00 TDB
      end: 2026-01-15T00:00:00 TDB
    forces:
      - type: point_mass
        body: Earth
      - type: third_body
        body: Moon
```

A state may be Cartesian, about any body or barycentre, in any named axes; in turning axes its velocity is the one
seen in them. The arc below starts on the x axis, 60 000 km from the barycentre, moving along y, and ends where it
crosses the axis again: an `end` may be a function reaching a value, `[BODY.]FUNCTION[(AXES)] = VALUE [rising |
falling]`, with any of the problem's functions but the mass, the epoch and a mean. An angle is taken across its wrap,
so `Earth.true_anomaly = 0 deg` is the perigee.

<!-- example: examples/scenario/earth_moon/trajectory.yaml#half -->
```yaml
- name: x_axis
  type: control
  epoch: 2026-01-02T00:00:00 TDB
  mass: 500 kg
  orbit:
    type: cartesian
    center: EMB
    frame: earth_moon
    x: 60000 km
    y: 0 km
    z: 0 km
    vx: 0 km/s
    vy: 2.35 km/s | 0.1 km/s
    vz: 0 km/s
- name: half
  dynamics: lunar
  end: EMB.y(earth_moon) = 0 km falling
```

The problem asks for the crossing at a right angle, the condition of an orbit symmetric about the axis, as in the
three-body problem's periodic orbits. The event's epoch moves with the start's speed and carries its derivatives, so
one free value and one row make a Newton correction:

<!-- example: examples/scenario/earth_moon/problem.yaml#problem -->
```yaml
schema_version: 1
kind: problem
name: symmetric
constraints:
  perpendicular: EMB.vx(earth_moon) = 0 km/s @ half.end
```

<!-- example: examples/scenario_earth_moon.py#solve -->
```python
# The speed along y that crosses the x axis again at a right angle; the event's epoch moves with it.
s = pb.Scenario.load(path)
solution = s.solve()
vy = solution.variable("timeline.x_axis.orbit.vy").value
half = solution.scenario.trajectory.fly(solution.scenario.universe, dense=False).arcs[0]
print(f"{solution.stop} after {solution.iterations} iterations: vy {vy:.9f} km/s")
print(f"half a revolution in {(half.end.epoch - half.start.epoch) / 3600.0:.4f} h")
```

In code the event is a line or its parts by keyword, the value in the function's unit:

<!-- example: examples/scenario_earth_moon.py#event -->
```python
# The event in code: the line, or its parts by keyword (the value in the function's unit, km).
event = ArcEvent("EMB.y(earth_moon) = 0 km falling")
assert event == ArcEvent("function", function="y", body="EMB", axes="earth_moon", value=0.0, direction="falling")
print(event.line(), "|", event.function, event.body, event.axes, event.value, event.direction)
```

In the long form an event's later occurrence is `occurrence: 2`; YAML reads a plain `y` as a boolean, so the long form
writes `function: "y"`.

## 8. The three-body problem

The circular restricted three-body problem is one of the universe's dynamics: the Earth and the Moon on circles about
their barycentre, `type: cr3bp`, no ephemerides needed. The universe of
[`examples/scenario/cr3bp/`](../../examples/scenario/cr3bp/) gives the two bodies the gm of the units of JPL's
Three-Body Periodic Orbits catalogue, so that the catalogue's states are the model's: DE440's gm give a mass ratio
1.2e-9 off and a unit of time 1 ms off, which an unstable orbit shows within a revolution. The axes that turn with the
two bodies are section 7's, here on the model's circles. `type: bicircular` adds the Sun on a circle of its own.

<!-- example: examples/scenario/cr3bp/universe.yaml#universe -->
```yaml
schema_version: 1
kind: universe
name: earth-moon-cr3bp
bodies:
  - name: Earth
    gm: 398600.4328969395 km^3/s^2
  - name: Moon
    gm: 4902.800582147767 km^3/s^2
  - name: EMB
    naif_id: 3
spacecraft:
  - name: probe
axes:
  - name: earth_moon
    type: rotating
    body: Earth
    secondary: Moon
dynamics:
  - name: lunar
    center: EMB
    forces:
      - type: cr3bp
        body: Earth
        secondary: Moon
        distance: 389703.264829278 km
        epoch: 2026-01-01T00:00:00 TDB
```

The trajectory is half a revolution of the catalogue's L1 Lyapunov orbit at a Jacobi constant of 3.15001683280912,
from the x axis until it crosses it again, x and vy free:

<!-- example: examples/scenario/cr3bp/trajectory.yaml#half -->
```yaml
- name: x_axis
  type: control
  epoch: 2026-01-07T00:00:00 TDB
  mass: 500 kg
  orbit:
    type: cartesian
    center: EMB
    frame: earth_moon
    x: 317983.25859279046 km | 1000 km
    y: 0 km
    z: 0 km
    vx: 0 km/s
    vy: 0.2108583342892365 km/s | 0.01 km/s
    vz: 0 km/s
- name: half
  dynamics: lunar
  end: EMB.y(earth_moon) = 0 km falling
```

The problem holds the crossing at a right angle and the Jacobi constant at the start. `jacobi(AXES)` is
nondimensional, of the state about the two bodies' barycentre in axes that turn with them: the three-body problem's C,
constant along a coast; in the ephemerides the value of the moment.

<!-- example: examples/scenario/cr3bp/problem.yaml#problem -->
```yaml
schema_version: 1
kind: problem
name: lyapunov
constraints:
  perpendicular: EMB.vx(earth_moon) = 0 km/s @ half.end
  energy: jacobi(earth_moon) = 3.15001683280912 @ half.start
```

<!-- example: examples/scenario_cr3bp.py#solve -->
```python
# x and vy free, the half revolution perpendicular to the x axis at its end and C at its start.
s = pb.Scenario.load(folder / "scenario.yaml")
solution = s.solve(rtol=1e-13, atol=1e-13)
x = solution.variable("timeline.x_axis.orbit.x").value
vy = solution.variable("timeline.x_axis.orbit.vy").value
print(f"{solution.stop} after {solution.iterations} iterations: x {x:.6f} km, vy {vy:.12f} km/s")
```

A solve gives what a driver of periodic orbits builds on: the rows' Jacobian by the variables at the answer
(`Solution.jacobian`, a NumPy array in the internal units, a row each of `rows`, a column each of `variables`), and
linear rows on the unknowns given in code (`LinearRow`, of `LinearTerm`s: the sum of c_k ( u_k − u0_k ) equal to a
value). Pseudo-arclength continuation steps along the family: the tangent is the null vector of the perpendicular
row's Jacobian in the unknowns' scales, each member solved with a linear row along it. The energy row becomes a range,
so that the solution reports C without holding it:

<!-- example: examples/scenario_cr3bp.py#family -->
```python
# Pseudo-arclength continuation: the energy row a range, so that C is read, not held; each step a linear row along the
# family's tangent, from the perpendicular row's Jacobian in the unknowns' scales.
family = pb.Problem(
    name="family",
    constraints=[
        pb.Constraint.from_line("perpendicular", "EMB.vx(earth_moon) = 0 km/s @ half.end"),
        pb.Constraint.from_line("energy", "jacobi(earth_moon) in (3, 3.2) @ half.start"),
    ],
)
paths = ["timeline.x_axis.orbit.x", "timeline.x_axis.orbit.vy"]
scales = np.array([1000.0, 0.01])
member = pb.solve(solution.universe, solution.trajectory, family, rtol=1e-13, atol=1e-13)
previous = np.array([1.0, 0.0])
for step in range(4):
    j = member.jacobian[0]  # d(vx at the end) / d(x, vy)
    tangent = np.array([-j[1] * scales[1], j[0] * scales[0]])
    tangent *= np.sign(tangent @ previous) / np.linalg.norm(tangent)
    u0 = [member.variable(p).value for p in paths]
    row = pb.LinearRow("arclength", [pb.LinearTerm(p, t / k, u) for p, t, k, u in zip(paths, tangent, scales, u0)], 0.5)
    member = pb.solve(member.universe, member.trajectory, family, rtol=1e-13, atol=1e-13, linear=[row])
    previous = tangent
    c = member.row("constraints.energy").value
    print(f"step {step + 1}: {member.iterations} iterations, x {member.variable(paths[0]).value:.3f} km, C {c:.9f}")
```

The monodromy matrix is the Jacobian of a revolution's end in the turning axes by its start, the six components free,
with rows that the start already meets. An arc's own end partials (`trajectory.fly(universe, partials=True)`) are of the state
in ICRF's axes, whose eigenvalues are not the orbit's. The eigenvalues come in reciprocal pairs: the plane's, whose
largest gives JPL's stability index ½ ( |λ| + 1 / |λ| ) = 939.04; a pair at 1; and here a real pair out of the plane,
the orbit being past the halo family's bifurcation.

<!-- example: examples/scenario_cr3bp.py#monodromy -->
```python
# A whole revolution from the solved state, its six components free; its end's components in the turning axes as rows
# the start meets. The solve ends where it starts, and its Jacobian there is the monodromy matrix.
half = solution.trajectory.fly(solution.universe, rtol=1e-13, atol=1e-13, dense=False).arcs[0]
period = 2.0 * (half.end.epoch - half.start.epoch)
start = [x, 0.0, 0.0, 0.0, vy, 0.0]
names = ["x", "y", "z", "vx", "vy", "vz"]
orbit = CartesianOrbit(
    center="EMB",
    frame="earth_moon",
    **{n: free(v, scale=1000.0 if n in "xyz" else 0.01) for n, v in zip(names, start)},
)
whole = Trajectory(
    name="revolution",
    spacecraft="probe",
    timeline=[
        Control("start", half.start.epoch, 500.0, orbit),
        Arc("orbit", "lunar", EndCondition(duration=Adjustable(period))),
    ],
)
closing = pb.Problem(
    name="closing",
    constraints=[
        pb.Constraint.from_line(f"end_{n}", f"EMB.{n}(earth_moon) = {v!r} {'km' if n in 'xyz' else 'km/s'} @ orbit.end")
        for n, v in zip(names, start)
    ],
)
closed = pb.solve(solution.universe, whole, closing, rtol=1e-13, atol=1e-13)
eigenvalues = np.linalg.eigvals(closed.jacobian)
largest = max(abs(eigenvalues))
print(f"after {closed.iterations} iterations, the eigenvalues:", np.array2string(np.sort_complex(eigenvalues), precision=6))
print(f"stability index {(largest + 1.0 / largest) / 2.0:.6f}")
```

The same trajectory and problem fly in section 7's universe, whose `lunar` dynamics is the Earth's and the Moon's pull
from DE440s; a scenario file names the other universe:

<!-- example: examples/scenario/cr3bp/ephemeris.yaml#scenario -->
```yaml
schema_version: 1
kind: scenario
universe: ../earth_moon/universe.yaml
trajectory: trajectory.yaml
problem: problem.yaml
```

On 2026-01-07 the Moon is 379 500 km away and receding. In the ephemerides the symmetric half revolution at the same
C (of the moment) starts 375 km nearer the Earth and 41 m/s slower, and takes 6.59 days for 6.31. It is not periodic:
the transition to the ephemeris model, over many revolutions, comes next.

<!-- example: examples/scenario_cr3bp.py#ephemeris -->
```python
# The same trajectory and problem in section 7's universe: the Earth's and the Moon's pull from DE440s, C of the moment.
e = pb.Scenario.load(folder / "ephemeris.yaml")
moved = e.solve()
x_e = moved.variable(paths[0]).value
vy_e = moved.variable(paths[1]).value
half_e = moved.trajectory.fly(moved.universe, dense=False).arcs[0]
print(
    f"in the ephemerides: {moved.stop} after {moved.iterations} iterations, x {x_e - x:+.3f} km and vy "
    f"{1000.0 * (vy_e - vy):+.3f} m/s from the CR3BP's, half a revolution in "
    f"{(half_e.end.epoch - half_e.start.epoch) / 86400.0:.3f} days for {period / 2.0 / 86400.0:.3f}"
)
```

### Orbits of every family

`lunorbit.three_body` does this work for any periodic orbit of the Earth and the Moon. Two kinds of correction are behind
it. An orbit that crosses the x-z plane at right angles twice a revolution (Lyapunov, halo, distant retrograde) is
solved as above, by half a revolution. Any other (vertical, axial, about L4 and L5, most butterflies and resonant
orbits) is solved by a whole revolution that ends where it starts. The guess decides which.

The guesses come from JPL's catalogue, of which the wheel holds up to 64 orbits of each of its 42 families (NASA/JPL
Solar System Dynamics, Three-Body Periodic Orbits API, https://ssd.jpl.nasa.gov; data retrieved on 2026-12-13). The
program is
[`examples/scenario_periodic_orbits.py`](../../examples/scenario_periodic_orbits.py), run from the repository's root:

```
PYTHONPATH=build/gate/python python examples/scenario_periodic_orbits.py    # writes into ./orbits_out
```

<!-- example: examples/scenario_periodic_orbits.py#guess -->
```python
# The families JPL's catalogue has for the Earth and the Moon; then the vertical orbit about L1 whose period is 22 days:
# the catalogue's member nearest to it is the guess, written as files to read and to change before the solve.
system = three_body.System.of(Universe.load(universe_file))
print(", ".join(family.name for family in three_body.catalogue().families))
guess = three_body.seed(system, "vertical", 1, period=22.0 * day)
draft = three_body.orbit_draft(system, guess, period=22.0 * day)
path = draft.write(out / "vertical", universe_file)
print(f"{path}: from JPL's orbit of {guess.period / day:.3f} days")
```

The trajectory it writes is a whole revolution in two arcs. The second arc's start is free and met by the first, which
keeps the solve well behaved where an orbit passes close to the Moon:

<!-- example: examples/scenario/vertical/trajectory.yaml#trajectory -->
```yaml
# A periodic orbit of the circular three-body problem: a first guess by lunorbit.three_body.orbit_draft, to
# review and to solve. It is a whole revolution in 2 arcs, the start of each met by the one before it. The
# problem asks it to end where it started. The z at the start is held: it only says where along the orbit
# the revolution starts. vz needs no row, as the Jacobi constant gives it. The solve finds the member of the
# orbit's family whose period is 22.000000 days. `| SCALE` marks a free value.
schema_version: 2
kind: trajectory
name: revolution
spacecraft: probe
timeline:
  - name: start
    type: control
    epoch: 2026-01-01T00:00:00 TDB
    mass: 1000 kg
    orbit:
      type: cartesian
      center: EMB
      frame: earth_moon
      x: 337097.393594 km | 400 km
      y: 0 m | 400 km
      z: 0 km
      vx: 0 m/s | 10 m/s
      vy: 103.861496 m/s | 10 m/s
      vz: -539.160846 m/s | 10 m/s
  - name: part1
    dynamics: lunar
    end: 264 h
  - name: patch1
    type: control
    epoch: 2026-01-12T00:00:00 TDB
    mass: 1000 kg
    orbit:
      type: cartesian
      center: EMB
      frame: earth_moon
      x: 337097.393594 km | 400 km
      y: 0 m | 400 km
      z: 0 m | 400 km
      vx: 0 m/s | 10 m/s
      vy: 103.861496 m/s | 10 m/s
      vz: 539.160846 m/s | 10 m/s
  - name: part2
    dynamics: lunar
    end: 264 h
```

The problem closes it, each constraint a change `since` the start:

<!-- example: examples/scenario/vertical/problem.yaml#problem -->
```yaml
schema_version: 1
kind: problem
name: revolution
constraints:
  closes_x: EMB.x(earth_moon) = 0 km @ part2.end since start | 4e-5 m
  closes_y: EMB.y(earth_moon) = 0 km @ part2.end since start | 4e-5 m
  closes_z: EMB.z(earth_moon) = 0 km @ part2.end since start | 4e-5 m
  closes_vx: EMB.vx(earth_moon) = 0 m/s @ part2.end since start | 1e-10 m/s
  closes_vy: EMB.vy(earth_moon) = 0 m/s @ part2.end since start | 1e-10 m/s
matching:
  elements: cartesian
  position: 4e-5 m
  velocity: 1e-10 m/s
solver:
  max_iterations: 50
```

Solved from the files, it is the 22-day orbit:

<!-- example: examples/scenario_periodic_orbits.py#solve -->
```python
# The scenario as it is in the files now, with whatever was changed in them. three_body.correct( system, guess,
# period=22.0 * day ) is the same without the files.
solution = pb.Scenario.load(path).solve(rtol=1e-13, atol=1e-13)
orbit = three_body.periodic_orbit(system, solution)
stability = three_body.stability(orbit)
print(f"{solution.stop} after {solution.iterations} iterations: {orbit.period / day:.6f} days, C {orbit.jacobi:.9f}")
print(f"{orbit.nearest:.0f} to {orbit.farthest:.0f} km from the Moon, stability index {stability.index:.3f}")
```

It converges in 4 iterations to C 2.902880753, 47 828 to 135 018 km from the Moon, stability index 170.699.
`continue_family` follows its family from there: by default along the family's own arc length, which goes round the
places where the period or C turns back, or stepped in one value (`parameter="period"`, `"jacobi"`, `"x"`):

<!-- example: examples/scenario_periodic_orbits.py#family -->
```python
# The family followed from the orbit, to the 24-day ones: each member's period, C and stability, and where an index
# crosses 1 or -1, which is where another family branches off. The members go into a CSV file.
family = three_body.continue_family(
    orbit, 60, jacobi_direction=-1.0, bounds={"period": (None, 24.0 * day)}, stability=True
)
for member, s in list(zip(family.members, family.stabilities))[::4]:
    print(f"{member.period / day:7.3f} days  C {member.jacobi:.6f}  index {s.index:8.3f}")
for event in family.events:
    print(f"{event.kind} at {event.orbit.period / day:.3f} days, C {event.orbit.jacobi:.6f}")
three_body.write_family(family, out / "vertical" / "family.csv")
```

`correct` is the guess and the solve in one call, at a period, a Jacobi constant or a coordinate of the guess. Where it
finds no orbit, or one that is not the guess's, it raises `NotConverged` and says which:

<!-- example: examples/scenario_periodic_orbits.py#others -->
```python
# A near-rectilinear halo orbit, a butterfly and a distant retrograde orbit at a period, an axial orbit about L2 at a
# Jacobi constant, each from the catalogue's nearest member.
wanted = {
    "NRHO": (("halo", 2, "southern"), {"period": 6.5 * day}),
    "butterfly": (("butterfly", None, "southern"), {"period": 13.0 * day}),
    "distant retrograde": (("dro",), {"period": 14.0 * day}),
    "axial": (("axial", 2), {"jacobi": 3.0}),
}
orbits = {}
for name, (which, held) in wanted.items():
    o = orbits[name] = three_body.correct(system, three_body.seed(system, *which, **held), **held)
    print(f"{name}: {o.period / day:.3f} days, C {o.jacobi:.6f}, {o.nearest:.0f} to {o.farthest:.0f} km from the Moon")
```

### Ways in and out without a burn

Most of these orbits are unstable, which is also useful: there are trajectories that come to such an orbit without a burn
(its stable manifold) and trajectories that leave it without one (its unstable manifold). `lunorbit.manifolds` flies them.
Each starts a small `displacement` beside the orbit, 50 km unless you say otherwise, and is called a strand. The program
is [`examples/scenario_manifolds.py`](../../examples/scenario_manifolds.py):

```
PYTHONPATH=build/gate/python python examples/scenario_manifolds.py    # writes into ./manifolds_out
```

<!-- example: examples/scenario_manifolds.py#stable -->
```python
# The stable manifold of a southern halo orbit about L1: trajectories that end on the orbit without a burn, 200 places
# along it, both sides, flown back for 40 days or to a body's surface.
system = three_body.System.of(Universe.load(universe_file))
halo = three_body.correct(system, three_body.seed(system, "halo", 1, "southern", jacobi=3.1), jacobi=3.1)
surfaces = {"Earth": 6378.137, "Moon": 1737.4}  # km; this universe's bodies have no radius of their own
stable = manifolds.manifold(halo, "stable", strands=200, duration=40.0 * day, radii=surfaces)
from_moon = sum(strand.end == "Moon" for strand in stable.strands)
print(f"multiplier {stable.multiplier:.6f}; {from_moon} of {len(stable.strands)} come from the Moon's surface")
```

33 of the 400 come from the Moon's surface. `section` finds where the strands cross any surface you can write as a
constraint's function and value. Where the distance from the Earth stops changing are the perigees and apogees:

<!-- example: examples/scenario_manifolds.py#perigees -->
```python
# Their perigees and apogees, the last three before the orbit: where the distance from the Earth stops changing.
earth = np.array([-system.mu * system.length, 0.0, 0.0])
lowest = None
for crossing in (1, 2, 3):
    apsides = stable.section("Earth.radial_velocity = 0 km/s", crossing=crossing)
    distance = np.linalg.norm(apsides.states[:, :3] - earth, axis=1)
    k = int(np.argmin(distance))
    if lowest is None or distance[k] < lowest[0]:
        lowest = distance[k], apsides.time[k], stable.strands[apsides.strand[k]]
    manifolds.write_section(apsides, out / f"apsides_{crossing}.csv")
distance, time, strand = lowest
print(f"the lowest perigee: {distance:.0f} km from the Earth, {-time / day:.2f} days before the halo orbit")
(out / "lowest_perigee.yaml").write_text(strand.trajectory.write(), encoding="utf-8")
```

The lowest is 90 439 km from the Earth, 18.34 days before the halo orbit. So this halo orbit's free trajectories do not
come down to a low Earth orbit on their own: a spacecraft needs a burn on the way to join one. Each strand is a
trajectory document, so the one with the lowest perigee can be written and flown elsewhere.

Where one orbit's way out meets another's way in, a transfer costs almost nothing. `connections` finds these transfers between
two orbits in the plane of the Earth and the Moon that have the same Jacobi constant:

<!-- example: examples/scenario_manifolds.py#connection -->
```python
# Two Lyapunov orbits of the same Jacobi constant. What leaves the first for free and what comes to the second for free
# meet at the Moon's x in the same state: each such place is a transfer without a burn.
energy = 3.13
one, two = (
    three_body.correct(system, three_body.seed(system, "lyapunov", point, jacobi=energy), jacobi=energy)
    for point in (1, 2)
)
leaving = manifolds.manifold(one, "unstable", strands=100, duration=40.0 * day, radii=surfaces)
arriving = manifolds.manifold(two, "stable", strands=100, duration=40.0 * day, radii=surfaces)
found = manifolds.connections(leaving, arriving)
for c in found:
    print(f"{c.time / day:.3f} days: leaves at phase {c.departure.phase:.4f}, arrives at {c.arrival.phase:.4f}; "
          f"the halves miss by {1e3 * c.position_gap:.1g} m and {1e6 * c.velocity_gap:.1g} mm/s")  # fmt: skip
draft = found[0].draft()
path = draft.write(out / "connection", universe_file)
```

There are two here, of 26.808 and 26.900 days. The time runs from 50 km beside the first orbit to 50 km beside the
second, so a smaller displacement gives a longer time for the same transfer. Stepping off the one orbit and onto the
other at those places takes a few tenths of a metre per second each. The draft is the first transfer as files in
`manifolds_out/connection`, six arcs with free points between them, to review, to change, and to solve:

<!-- example: examples/scenario_manifolds.py#solve -->
```python
# The scenario as it is in the files now: the two ends held, the rest free.
solution = pb.Scenario.load(path).solve(rtol=1e-13, atol=1e-13)
print(f"{path}: {solution.stop} after {solution.iterations} iterations")
```

## 9. The Moon's frames, and an NRHO in the ephemerides

The Moon's body-fixed axes come from two NAIF files: DE440's lunar orientation, a binary PCK file of the principal
axes (PA), among the universe's `orientations`, and the frame kernel among its `constants`, which fixes the mean Earth
/ polar axis frame (ME, the maps' frame) in PA. Axes on the Moon name their `model`: `pa`, `me`, or `iau` (the IAU's
rotation model from a text PCK, within about 150 m of ME on the surface). The Moon's gravity field turns with its
axes too: a `spherical_harmonics` term about the Moon names its `model`, `pa` for GL1800F, GRAIL's field (a PDS table,
read as ICGEM's files are). GL1800F's whole table is 198 MB (`jggrx_1800f_sha.tab` on NASA's PDS Geosciences node,
degree and order 1 800); a universe names the file, or its first records to the degree flown, as the tests' copy is
(its first 2 476 844 bytes, to degree 200, which CMake downloads into `oracle/cache` beside EIGEN-5C). Its degree-2 and
degree-3 coefficients hold no permanent tide (its label), and lunorbit has no lunar tide. This universe is the Earth, the
Moon and the Sun from DE440s, about the Moon, with GL1800F to degree and order 8, the Moon's ME axes and a station near
its south pole:

<!-- example: examples/scenario/moon/universe.yaml#universe -->
```yaml
schema_version: 1
kind: universe
name: moon
constants:
  - ../../../oracle/cache/gm_de440.tpc
  - ../../../oracle/cache/pck00011.tpc
  - ../../../oracle/cache/moon_de440_250416.tf
ephemerides:
  - ../../../oracle/cache/de440s.bsp
orientations:
  - ../../../oracle/cache/moon_pa_de440_200625.bpc
bodies:
  - name: Earth
    shape:
      equatorial_radius: 6378.1366 km
      flattening: 0.0033528
  - name: Moon
    shape:
      equatorial_radius: 1737.4 km
  - Sun
  - name: EMB
    naif_id: 3
spacecraft:
  - name: probe
axes:
  - name: earth_moon
    type: rotating
    body: Earth
    secondary: Moon
  - name: moon_me
    type: body_fixed
    body: Moon
    model: me
  - name: earth_fixed
    type: body_fixed
    body: Earth
    model: iau
dynamics:
  - name: ephemeris
    center: Moon
    forces:
      - type: point_mass
        body: Moon
      - type: spherical_harmonics
        body: Moon
        field: ../../../oracle/cache/gl1800f_200_sha.tab
        degree: 8
        order: 8
        model: pa
      - type: third_body
        body: Earth
      - type: third_body
        body: Sun
stations:
  - name: south
    body: Moon
    axes: moon_me
    latitude: -89.45 deg
    longitude: -137.31 deg
    height: 1.5 km
  - name: canberra
    body: Earth
    axes: earth_fixed
    latitude: -35.398479 deg
    longitude: 148.981964 deg
    height: 692 m
    mask: 10 deg
```

NAIF's `pck00011.tpc` among the constants gives the bodies' radii (`BODYnnn_RADII`; the Moon's shape here is its
own), which section 11's shadows and a place over a body without a `shape` read. In the Moon's axes a state, elements, an event or a station are written as about the Earth: `frame: moon_me` on a
Cartesian or Keplerian state, `Moon.latitude(moon_me)` as a function, a station with `body: Moon` and `axes: moon_me`
(its place geodetic on the Moon's shape). The Moon's equator, an inclination's reference, is axes of `type: equator`
with the same `model`, of date or fixed at an `epoch`.

`lunorbit.three_body.to_ephemeris` takes a periodic orbit of section 8's CR3BP into such a universe. It places the orbit's
state at a few places a revolution in the axes that turn with the Earth and the Moon of the moment, scaled by their
distance and its rates there (`Universe.state`, a body's state about another at an epoch, in ICRF or along
the `axes=` named: the [universe's page](universe.md)), puts a control point at each with an arc from it, and
solves the arcs to meet the next control point. `ephemeris_draft`, with the same arguments, stops before the solve: its
draft writes the trajectory and the problem as files to review (section 12). Here the 9:2 near-rectilinear halo orbit
(NRHO), ten revolutions from an apolune on 2026-01-05:

<!-- example: examples/scenario_moon.py#nrho -->
```python
# The 9:2 southern NRHO in section 8's CR3BP: its apolune from its data sheet (JPL's units), the period held at 2/9 of
# the synodic month. Then ten revolutions in the ephemerides from an apolune on 2026-01-05, four patches a revolution
# meeting each other, their epochs free.
system = tb.System.of(Universe.load(folder.parent / "cr3bp" / "universe.yaml"))
apolune = system.to_km([1.0196625817475922, 0.0, -0.18041918731575562, 0.0, -0.09805982467069076, 0.0])
orbit = tb.correct(system, apolune, period=1.480456943704473 * system.time)
universe = Universe.load(folder / "universe.yaml")
nrho = tb.to_ephemeris(orbit, universe, "ephemeris", Epoch("2026-01-05T00:00:00 TDB"), 10, free_epochs=True)
gap = nrho.gaps[:, 0].max()
print(f"{nrho.solution.stop} after {nrho.solution.iterations} iterations, the largest gap {gap:.1e} km")
for perilune in nrho.perilunes[:3]:
    print(f"perilune {str(perilune.epoch)[:19]}: {perilune.radius:.1f} km from the Moon's centre")
```

With `free_epochs` the places' epochs move too and the revolutions settle. Over a year from the epoch of NASA's
reference 9:2 NRHO (D. Lee's 15-year file at NAIF) its 56 perilunes stay 3 240 to 3 540 km from the Moon's centre, as
the reference's do: within 80 km of their radii, 0.5 degrees of their directions and 3.5 hours of their epochs. The
field moves them by 2 km and 13 s at most over the year and leaves those differences as they were: the reference's
design has a small burn at every apolune, which this ballistic orbit does not. Fixed epochs hold the CR3BP's phase
instead, and the perilunes swing more (2 100 to 4 500 km over ten revolutions).

Where the perilunes are over the Moon: an arc from the patch before each, its end where the radial velocity rises
through zero, and rows that read (a range is met wherever the value lies in it, so a solve with nothing free reads
values):

<!-- example: examples/scenario_moon.py#frames -->
```python
# Each perilune's place over the Moon, in its mean Earth / polar axis frame: an arc from the patch before it (its state
# as solved, fixed) until the radial velocity rises through zero, and ranged rows that read the latitude, the longitude
# and the height. Nothing is free: the solve flies and reads.
place = pb.Problem(
    name="place",
    constraints=[
        pb.Constraint.from_line("latitude", "Moon.latitude(moon_me) in (-90 deg, 90 deg) @ down.end"),
        pb.Constraint.from_line("longitude", "Moon.longitude(moon_me) in (-180 deg, 180 deg) @ down.end"),
        pb.Constraint.from_line("height", "Moon.height(moon_me) in (0 km, 10000 km) @ down.end"),
    ],
)
until = ArcEvent.from_line("Moon.radial_velocity = 0 km/s rising")
for k in range(1, 12, 4):  # the patch before each of the first three perilunes
    components = dict(zip(("x", "y", "z", "vx", "vy", "vz"), nrho.states[k]))
    orbit = CartesianOrbit(center="EMB", frame="earth_moon", **components)
    start = Control("patch", nrho.epochs[k], 1000.0, orbit)
    down = Arc("down", "ephemeris", EndCondition(event=until))
    read = pb.solve(universe, Trajectory(name="down", spacecraft="probe", timeline=[start, down]), place)
    latitude, longitude, height = (r.value for r in read.rows)  # rad, rad, km
    print(f"over {math.degrees(latitude):.2f} deg N, {math.degrees(longitude):.2f} deg E at {height:.1f} km")
```

The perilunes pass within a few degrees of the Moon's north pole, 1 300 to 1 600 km up: the southern family's NRHO,
named for its apolunes over the south.

## 10. Transfers to the Moon

A transfer is designed from a first guess and then solved in the model it flies in. `lunorbit.orbits` has the first
guesses. `lambert_solutions` solves Lambert's problem by Izzo's method: the arcs from one position to another in a
given time about one body, with the slower arcs that go round first where the time allows (`lambert` gives one of
them, for many problems at once: [Orbits](orbits.md), section 5):

<!-- example: examples/scenario_transfer.py#lambert -->
```python
# From 7000 km on the x axis to a point 120 degrees on, in 10 000 s about the Earth: the direct arc's velocities at its
# ends [km/s], and with revolutions=1 the low and the high path that go once round first (the time allows them).
mu = 398600.4418
r1 = [7000.0, 0.0, 0.0]
r2 = [-4500.0, 7794.2, 0.0]
for s in orbits.lambert_solutions(r1, r2, 10000.0, mu, revolutions=1):
    print(f"{s.revolutions} revolutions: v1 {s.v1.round(4)}, v2 {s.v2.round(4)} km/s")
```

`patched_conic` is the textbook's direct transfer to a body on a circle (here the Moon in section 8's CR3BP): a
tangential burn on the departure's circle, a conic about the Earth to the Moon's sphere of influence, a hyperbola
about the Moon to its periapsis. It gives the departure's place and speed, the time of flight, the arrival's v∞ and
the burn there; by default the slowest transfer it reaches, which costs the least at the departure, or a given time of
flight (it says which times it reaches):

<!-- example: examples/scenario_transfer.py#patched -->
```python
# The patched conic from 167 km above the Earth to a periapsis 100 km above the Moon, counter-clockwise about it: by
# default the slowest such transfer, the least delta v at the departure.
system = tb.System.of(Universe.load(folder / "universe.yaml"))
gm = {b.name: b.gm for b in system.universe.bodies}
leo, llo = 6378.0 + 167.0, 1737.4 + 100.0
guess = orbits.patched_conic(gm["Earth"], gm["Moon"], system.length, leo, llo)
print(
    f"patched conic: {guess.departure_delta_v * 1e3:.1f} + {guess.arrival_delta_v * 1e3:.1f} m/s, "
    f"{guess.time_of_flight / 86400.0:.2f} days, v_infinity {guess.v_infinity:.3f} km/s at the Moon"
)
```

`lunorbit.three_body.two_impulse_transfer` solves the transfer in a three-body dynamics from that guess: a control point
on the circle about the Earth with its place free, an impulse, a coast until the perilune (the Moon's radial velocity
rising through zero, so that the rows read the closest approach wherever it moves), an impulse, each burn's size and
in-plane angle free; rows hold the circle about the Moon after the second burn (its radius, zero radial velocity, the
circular speed), and the objective is the delta v's sum (`minimise delta_v`):

<!-- example: examples/scenario_transfer.py#transfer -->
```python
# The two-impulse transfer in the CR3BP from that guess: the departure's place, both burns and their directions free,
# the coast until the perilune, the circle about the Moon held by rows, the delta v's sum the objective.
transfer = tb.two_impulse_transfer(system, leo, llo, guess)
print(
    f"two impulses: {transfer.departure_delta_v * 1e3:.2f} + {transfer.arrival_delta_v * 1e3:.2f} = "
    f"{transfer.delta_v * 1e3:.2f} m/s in {transfer.time_of_flight / 86400.0:.3f} days, departing "
    f"{math.degrees(transfer.departure_place):.2f} deg from the Moon's direction ({transfer.solution.iterations} "
    f"iterations)"
)
```

The patched conic leaves out the Moon's pull outside its sphere and the Earth's motion about the barycentre: the solve
moves its arrival burn by about 25 m/s and its time of flight by a few hours, its departure burn by less than 1 m/s. In de Almeida Jr et al.'s CR3BP (2021) it finds their optimum,
3 946.92 m/s (3 134.59 + 812.32) against the published 3 946.93, its two burns tangential though nothing asks them to
be, and their clockwise arrival's 3 952.00 m/s against 3 952.01, in about a second each. `transfer_draft` gives the
guess as files to review before the solve (section 12).

## 11. Eclipses, the Sun and the stations' contacts

A body's shadow is a point function: `Moon.light` is the share of the Sun's disc the Moon leaves visible from the point
(1 in full light, 0 in its umbra), `Moon.penumbra` and `Moon.umbra` the angles of its outer and inner contacts with the
Sun's disc, which cross zero at the penumbra's and the umbra's edges (spheres of the bodies' radii, a shape's
equatorial radius or `BODYnnn_RADII`; the Sun is the universe's body of NAIF id 10). Like any function they are
constraints, objectives and arcs' events (`until: Moon.umbra = 0 rad falling`). The Sun's geometry is too: `Moon.beta`,
the Sun's elevation above the orbit's plane about the Moon; `Moon.right_ascension(AXES)` and `Moon.declination(AXES)`,
the point's direction about a body in any axes; and a station's look at a body's centre in place of the point,
`south.elevation(Earth)` (the station's elevation, azimuth, range, range rate or `above_mask` of the Earth).

Along a flight, `flight.crossings` finds where functions cross a value and `flight.value` reads them at epochs (a
flight keeps the integrator's steps unless it is flown with `dense=False`). `lunorbit.events.eclipses` puts
the shadows' crossings together into each body's eclipses. A polar orbit 100 km above the Moon on the day of the total
lunar eclipse of 2026-03-03:

<!-- example: examples/scenario/moon/llo.yaml#trajectory -->
```yaml
schema_version: 2
kind: trajectory
name: llo
spacecraft: probe
timeline:
  - name: start
    type: control
    epoch: 2026-03-03T00:00:00 TDB
    mass: 500 kg
    orbit:
      type: keplerian
      center: Moon
      frame: icrf
      semi_major_axis: 1837.4 km
      eccentricity: 0.001
      inclination: 90 deg
      node: 0 deg
      argument_of_perigee: 0 deg
      true_anomaly: 0 deg
  - name: day
    dynamics: ephemeris
    end: 24 h
```

<!-- example: examples/scenario_eclipses.py#eclipses -->
```python
# The day flown, then each body's eclipses along it: the penumbra's and the umbra's
# contacts, the time between them and the depth.
universe = Universe.load(folder / "universe.yaml")
trajectory = Trajectory.load(folder / "llo.yaml", universe)
flight = trajectory.fly(universe)
found = events.eclipses(flight)
moon = [e for e in found if e.body == "Moon"]
earth = max((e for e in found if e.body == "Earth"), key=lambda e: e.duration)
print(
    f"{len(moon)} eclipses by the Moon, the longest {max(e.duration for e in moon) / 60.0:.1f} min; "
    f"the Earth's {earth.duration / 3600.0:.2f} h, {earth.umbra_duration / 3600.0:.2f} h of it total"
)
```

The orbit passes behind the Moon every revolution, 46 minutes each, and the Moon passes through the Earth's shadow
once: five hours in it, two and a quarter in its umbra. Each eclipse has its contacts (`entry`, `exit`, `umbra_entry`,
`umbra_exit`), its `depth` (1 less the least light, 1 where total) and whether the flight starts or ends inside it.
The contacts are found by sampling the functions at the integrator's steps and at most `step` apart (300 s by
default) and refining each sign change to a millisecond: a graze shorter than `step` can be missed, so look for short
ones with a smaller step. On NASA's reference NRHO (D. Lee's 15-year file at NAIF), its 156 eclipses flown from the
reference's states meet SPICE's `gfoclt` within 0.05 s.

Any function along the flight, at given epochs:

<!-- example: examples/scenario_eclipses.py#geometry -->
```python
# Any point function along the flight: the beta angle about the Moon and the Earth's elevation from the station near
# the south pole, every hour.
start = flight.arcs[0].start.epoch
hours = [start + 3600.0 * k for k in range(24)]
values = flight.value({"beta": "Moon.beta", "earth": "south.elevation(Earth)"}, hours)
beta, earth = np.degrees(values["beta"]), np.degrees(values["earth"])
print(
    f"beta {beta.min():.2f} to {beta.max():.2f} deg; the Earth {earth.min():.2f} to {earth.max():.2f} deg above the "
    "south station's horizon"
)
```

The beta angle is 15 to 16 degrees that day; from the station near the south pole the Earth stays just below the
horizon (half a degree to two degrees), where the Moon's librations keep it near the pole.

A station's contacts with the spacecraft are put together the same way (`lunorbit.events.contacts`): the times it
stands above the station's mask with no body in the way, each with what began and ended it.

<!-- example: examples/scenario_eclipses.py#contacts -->
```python
# When Canberra sees the spacecraft: above the station's mask of 10 deg, the Moon not in the way.
seen = events.contacts(flight, ["canberra"])
for c in seen:
    print(
        f"{str(c.start)[11:16]} to {str(c.end)[11:16]} TDB, {c.duration / 60.0:.0f} min, from the {c.starts_at} to the "
        f"{c.ends_at}, at most {math.degrees(c.highest):.0f} deg up"
    )
```

```
09:26 to 10:22 TDB, 55 min, from the mask to the Moon, at most 20 deg up
11:08 to 12:19 TDB, 72 min, from the Moon to the Moon, at most 39 deg up
13:06 to 14:17 TDB, 72 min, from the Moon to the Moon, at most 48 deg up
15:04 to 16:15 TDB, 72 min, from the Moon to the Moon, at most 48 deg up
17:02 to 18:13 TDB, 72 min, from the Moon to the Moon, at most 35 deg up
19:00 to 19:24 TDB, 24 min, from the Moon to the mask, at most 15 deg up
```

`canberra.clearance(Moon)` is the function behind it: how far the straight line from the station to the spacecraft
passes outside the Moon's sphere, negative where the Moon hides it. Like any function it can be a constraint, so that a
burn happens in view (`behind: canberra.clearance(Moon) >= 0 km @ loi.start` beside `up: canberra.above_mask >= 0 deg @
loi.start`), or an arc's event (`until: canberra.clearance(Moon) = 0 km rising`, the spacecraft coming out from behind
the Moon). `contacts` takes every station of the universe by default, and `events.intervals` joins their contacts into
the times some station sees the spacecraft. The geometry is straight lines at one time: the light takes 1.3 s from the
Moon, and the mask is the place for refraction and terrain.

The times a condition holds are an interval set (`flight.intervals`), and sets combine
([the flights' page](flights.md), section 7):

<!-- example: examples/scenario_eclipses.py#intervals -->
```python
# The times a condition holds are an interval set, and sets combine: in full sunlight, in Canberra's view, in both.
sunlit = flight.span - flight.intervals("Moon.penumbra <= 0 rad") - flight.intervals("Earth.penumbra <= 0 rad")
in_view = events.intervals(seen)
both = in_view & sunlit
print(
    f"in full sunlight {sunlit.total() / 3600.0:.2f} h of {flight.span.total() / 3600.0:.0f}; in Canberra's view "
    f"{in_view.total() / 60.0:.0f} min, {both.total() / 60.0:.0f} of them in sunlight, at most "
    f"{both.durations().max() / 60.0:.0f} min at a time"
)
```

```
in full sunlight 11.28 h of 24; in Canberra's view 365 min, 171 of them in sunlight, at most 71 min at a time
```

## 12. A first guess written by a tool, scanned, and with finite burns

The sections above write each trajectory by hand. A question that is asked many times (every departure of a day, every
launch of a month) wants a tool that writes the documents: a function from what varies to a trajectory and a problem.
`lunorbit.problem` has what such a tool is made of and what is done with its answers:

| Name | What it is |
|---|---|
| `ScenarioDraft` | What a guess tool returns: a trajectory and a problem as texts, to review, to write as files or to solve as they are |
| `readable`, `annotated` | A document in the units a person reads, a comment above each entry |
| `scan` | The tool called at many values, each draft solved, the points side by side on threads |
| `follow` | The window around one answer: a value of it held at steps either side |
| `finite_burns` | A solved trajectory's impulses made arcs of their thrusters, a draft again |

The example is small enough to check by hand. A spacecraft on a circle of 7000 km about the Earth is to be on the
circle of 8000 km at a given epoch, by two burns: when does it leave, and what does a late departure cost? The program
is [`examples/scenario_guess.py`](../../examples/scenario_guess.py), run from the repository's root:

```
PYTHONPATH=build/gate/python python examples/scenario_guess.py    # writes into ./guess_out
```

It is plain Python; its `# %%` lines make each step a cell, which VS Code and Jupyter run one by one as a notebook.
With lunorbit installed in the Python it runs with, it needs no `PYTHONPATH`. It needs no data files either: the
universe ([`examples/scenario/circles/universe.yaml`](../../examples/scenario/circles/universe.yaml)) is the Earth as a
point mass with its constants written in the document, and a spacecraft with one engine, 400 N at a specific impulse
of 320 s:

<!-- example: examples/scenario/circles/universe.yaml#universe -->
```yaml
schema_version: 1
kind: universe
name: two-circles
bodies:
  - name: Earth
    gm: 398600.4418 km^3/s^2
    radius: 6378.137 km
spacecraft:
  - name: tug
    thrusters:
      - name: main
        thrust: 400 N
        specific_impulse: 320 s
dynamics:
  - name: kepler
    center: Earth
    forces:
      - type: point_mass
        body: Earth
```

### The tool

<!-- example: examples/scenario_guess.py#tool -->
```python
LOW, HIGH = 7000.0, 8000.0  # the two circles' radii [km]
ARRIVAL = Epoch("2026-01-02T12:00:00 TDB")  # the spacecraft is to be on the upper circle then


@dataclasses.dataclass(frozen=True)
class Transfer:
    """A solved transfer's figures."""

    departure: Epoch
    burns: tuple[float, float]  # [km/s]
    time_of_flight: float  # [s]
    final_mass: float  # [kg]


@dataclasses.dataclass(frozen=True)
class TransferGuess(pb.ScenarioDraft):
    """The tool's draft: a trajectory and a problem as texts, and how its solutions are read."""

    def read(self, solution: pb.Solution) -> Transfer:
        flight = solution.trajectory.fly(solution.universe, dense=False)
        v = flight.value(
            {"first": "delta_v @ kick1.end", "second": "delta_v @ kick2.end", "flight": "epoch @ kick2.end since start"}
        )
        return Transfer(flight.arcs[0].start.epoch, (v["first"], v["second"]), v["flight"], flight.arcs[-1].end.mass)


def transfer_guess(universe: Universe, departure: Epoch, *, mass: float = 1000.0, free_departure: bool = False):
    """From the lower circle at `departure` to the upper one at ARRIVAL: Lambert's conic to the place 170 deg on, each
    burn free in its size and in its direction in the orbit's plane, the transfer's duration free, the most mass
    asked. A departure that is not before the arrival has no transfer: a ValueError."""
    tof = ARRIVAL - departure
    if not tof > 0.0:
        raise ValueError(f"transfer_guess: {departure} is not before the arrival, {ARRIVAL}")
    gm = next(b.gm for b in universe.bodies if b.name == "Earth")
    place = math.radians(170.0)
    r1, c1 = np.array([LOW, 0.0, 0.0]), math.sqrt(gm / LOW) * np.array([0.0, 1.0, 0.0])
    r2 = HIGH * np.array([math.cos(place), math.sin(place), 0.0])
    c2 = math.sqrt(gm / HIGH) * np.array([-math.sin(place), math.cos(place), 0.0])
    v1, v2 = orbits.lambert(r1, r2, tof, gm)

    def burn(name, impulse, velocity):
        # An impulse's direction in the axes of the state before it: the angle from the velocity towards T x W.
        along = velocity / np.linalg.norm(velocity)
        angle = math.atan2(impulse @ np.cross(along, [0.0, 0.0, 1.0]), impulse @ along)
        law = tj.SphericalLaw(frame="tnw", in_plane=tj.free(angle, scale=0.01), out_of_plane=0.0)
        size = tj.free(float(np.linalg.norm(impulse)), min=0.0, scale=1e-3)
        return tj.Impulse(name, delta_v=size, law=law, thruster="main")

    circle = orbits.KeplerianOrbit(
        center="Earth", frame="icrf", semi_major_axis=LOW, eccentricity=0.0, inclination=0.0, node=0.0,
        argument_of_perigee=0.0, true_anomaly=0.0,
    )  # fmt: skip
    epoch = tj.AdjustableEpoch(departure, free=free_departure, scale=60.0 if free_departure else None)
    trajectory = tj.Trajectory(
        name="two-circles",
        spacecraft="tug",
        timeline=[
            tj.Control("start", epoch, mass, circle),
            burn("kick1", v1 - c1, c1),
            tj.Arc("transfer", "kepler", tj.EndCondition(duration=tj.free(tof, min=0.0, scale=60.0))),
            burn("kick2", c2 - v2, v2),
        ],
    )
    problem = pb.Problem.read(f"""schema_version: 1
kind: problem
name: two-circles
objective: maximise mass @ kick2.end
constraints:
  arrived: epoch = {ARRIVAL} @ kick2.end | 0.001 s
  radius: Earth.radius = {HIGH} km @ kick2.end | 1 cm
  speed: Earth.speed = {math.sqrt(gm / HIGH)!r} km/s @ kick2.end | 0.01 mm/s
  level: Earth.radial_velocity = 0 km/s @ kick2.end | 0.01 mm/s
""", universe, trajectory)  # fmt: skip
    # The documents as a person reads them: the units, the guess's values rounded, a comment above each entry.
    sizes = " + ".join(f"{np.linalg.norm(k) * 1e3:.1f}" for k in (v1 - c1, c2 - v2))
    note = (
        f"# A first guess by transfer_guess, to review and to solve. A value with bounds or a scale is free.\n"
        f"# Lambert's conic to the place 170 deg on: {sizes} m/s in {tof / 60.0:.1f} min.\n"
    )
    text = pb.annotated(
        pb.readable(trajectory.write(), guess=True),
        {
            "start": "The lower circle, at the departure.",
            "kick1": "The burn that leaves it.",
            "transfer": "The way up. Its duration is free: the problem asks for the arrival's epoch.",
            "kick2": "The burn that enters the upper circle.",
        },
    )
    return TransferGuess(universe, note + text, pb.readable(problem.write()))
```

A guess tool is a function: `transfer_guess` takes the universe and the departure's epoch and returns a draft. What it
does is what every such tool does:

- **A first guess from something simple.** Here Lambert's conic (`lunorbit.orbits.lambert`: [Orbits](orbits.md),
  section 5) from the place of the departure to a place 170° on, in the time there is. It need not be the answer: it
  has to be near enough for the solver to start from, and it has to exist at every value the tool accepts.
- **The trajectory from the classes, the free values marked.** `tj.free(value, min=, scale=)` is a value the solver
  may change; anything else is fixed. Each burn's size is free from zero up, and its direction in the orbit's plane is
  free too, an angle of the `spherical` law in the axes `tnw` of the state before the burn. The transfer's duration is
  free, and the problem asks for the epoch at which it ends: the same two documents then hold with the departure
  free, and with burns that take time of their own (both below).
- **The problem from its text**, read with the universe and the trajectory, so that a name that is not there is an
  error at once. The burns name their thruster, so each takes its propellant from the mass, and the objective is the
  mass on the upper circle.
- **A draft to return.** `ScenarioDraft` holds the universe and the two texts. `pb.readable` writes a document in the
  units a person reads (degrees, m/s, hours); with `guess=True` it rounds the free values to what a first guess is
  worth, each kept within its own limits. `pb.annotated` puts a comment above each entry it is given a note for.
  `ScenarioDraft.of(universe, trajectory, problem, note)` makes a draft of descriptions as they are, every value to
  the bit, where no such text is wanted.
- **A way to read an answer.** A subclass's `read` turns a solution into the tool's own figures (here a `Transfer`),
  which a scan's columns are then written in. It flies the answer once and reads functions at its points
  (`flight.value`, the [flights' page](flights.md)).
- **A refusal where there is no transfer.** A `ValueError` says that the value has no guess: a scan records such a
  point as `refused`, with the message, and solves nothing there.

### One guess, as files

<!-- example: examples/scenario_guess.py#guess -->
```python
universe = Universe.load(universe_file)
guess = transfer_guess(universe, ARRIVAL - 3600.0)  # an hour before the arrival
path = guess.write(out / "guess", universe_file)
print(f"{path} written")
solution = pb.Scenario.load(path).solve()
transfer = guess.read(solution)
first, second = (1e3 * b for b in transfer.burns)
print(f"{solution.stop} after {solution.iterations} iterations: {first:.1f} + {second:.1f} = {first + second:.1f} m/s, "
      f"{transfer.final_mass:.2f} kg on the upper circle")  # fmt: skip
```

```
guess_out/guess/scenario.yaml written
converged after 12 iterations: 259.1 + 257.5 = 516.6 m/s, 848.21 kg on the upper circle
```

`write` puts the draft into a folder as `trajectory.yaml`, `problem.yaml` and a `scenario.yaml` that names them and
the universe's file: files to read, to change and to solve again, as any scenario's. `guess.solve()` solves the draft
without them, and `guess.gaps()` flies it as it is where its arcs have meetings to close. The trajectory the tool
wrote for a departure an hour before the arrival:

<!-- example: examples/scenario/circles/trajectory.yaml#trajectory -->
```yaml
# A first guess by transfer_guess, to review and to solve. A value with bounds or a scale is free.
# Lambert's conic to the place 170 deg on: 988.0 + 924.3 m/s in 60.0 min.
schema_version: 2
kind: trajectory
name: two-circles
spacecraft: tug
timeline:
  # The lower circle, at the departure.
  - name: start
    type: control
    epoch: 2026-01-02T11:00:00 TDB
    mass: 1000 kg
    orbit:
      type: keplerian
      center: Earth
      frame: icrf
      semi_major_axis: 7000 km
      eccentricity: 0
      inclination: 0 deg
      node: 0 deg
      argument_of_perigee: 0 deg
      true_anomaly: 0 deg
  # The burn that leaves it.
  - name: kick1
    type: impulse
    delta_v: 988.016847 m/s in (0 m/s, ) | 1 m/s
    law:
      type: spherical
      frame: tnw
      in_plane: 78.056308 deg | 0.01 rad
      out_of_plane: 0 deg
    thruster: main
  # The way up. Its duration is free: the problem asks for the arrival's epoch.
  - name: transfer
    dynamics: kepler
    end: 3600 s in (0 s, ) | 60 s
  # The burn that enters the upper circle.
  - name: kick2
    type: impulse
    delta_v: 924.341385 m/s in (0 m/s, ) | 1 m/s
    law:
      type: spherical
      frame: tnw
      in_plane: 79.972407 deg | 0.01 rad
      out_of_plane: 0 deg
    thruster: main
```

and its problem:

<!-- example: examples/scenario/circles/problem.yaml#problem -->
```yaml
schema_version: 1
kind: problem
name: two-circles
objective: maximise mass @ kick2.end
constraints:
  arrived: epoch = 2026-01-02T12:00:00 TDB @ kick2.end | 0.001 s
  radius: Earth.radius = 8000 km @ kick2.end | 0.01 m
  speed: Earth.speed = 7.0586865084801715 km/s @ kick2.end | 1e-5 m/s
  level: Earth.radial_velocity = 0 m/s @ kick2.end | 1e-5 m/s
```

The guess's burns are 988 and 924 m/s, far from the answer's 259 and 258: the place 170° on is a poor one for an hour's
transfer, and the solver moves it. A solve prints nothing by itself: `scenario.solve(progress=print)` under
`pb.sqp_heading()`'s line prints a line an iteration, where `objective` is the mass with a minus sign, as the solver
minimises, and `infeasible` the worst row in its tolerances, 1 or less where every row is met. `solution.scenario` is a
scenario like any other, its free values at the answer: `solution.scenario.save(path)` writes it, a guess for the
next question.

### Many departures

`scan` takes a function that gives the first guess at a value, and the values:

<!-- example: examples/scenario_guess.py#scan -->
```python
# The scan calls the tool at each departure and solves its draft, the points side by side on threads. The columns are
# figures of each answer: of what the draft's `read` gives, or a function at a point of its trajectory.
columns = {
    "burns [m/s]": lambda t: 1e3 * sum(t.burns),
    "apogee [km]": "Earth.apogee_radius @ transfer.start",
}
times = [ARRIVAL - 4800.0 + 300.0 * k for k in range(18)]
scan = pb.scan(lambda t: transfer_guess(universe, t), times, threads=4, columns=columns)
for p in scan.points:
    figures = p.reason  # of a point that is refused or failed: why
    if p.solved:
        figures = f"{p.objective:7.2f} kg {p.columns['burns [m/s]']:7.1f} m/s, apogee {p.columns['apogee [km]']:.0f} km"
    print(f"{str(p.value)[11:16]}  {p.status:7}  {figures}")
best = scan.best()
print(f"the best departure: {str(best.value)[11:16]}, {best.objective:.2f} kg")
for w in scan.windows(within=5.0):  # within 5 kg of the best
    print(f"within 5 kg of it: {str(w.opens)[11:19]} to {str(w.closes)[11:19]}")
table = scan.write(out / "scan", universe_file)  # scan.csv, and each solved point's scenario in a folder of its own
print(f"{table} written")
```

```
10:40  solved    742.35 kg   935.0 m/s, apogee 8343 km
10:45  solved    775.83 kg   796.5 m/s, apogee 8198 km
10:50  solved    805.99 kg   676.8 m/s, apogee 8100 km
10:55  solved    830.84 kg   581.5 m/s, apogee 8042 km
11:00  solved    848.21 kg   516.6 m/s, apogee 8011 km
11:05  solved    856.02 kg   487.9 m/s, apogee 8000 km
11:10  solved    853.00 kg   498.9 m/s, apogee 8004 km
11:15  solved    839.26 kg   549.9 m/s, apogee 8023 km
11:20  solved    815.71 kg   639.2 m/s, apogee 8058 km
11:25  solved    782.89 kg   768.1 m/s, apogee 8116 km
11:30  solved    740.01 kg   944.9 m/s, apogee 8205 km
11:35  solved    684.37 kg  1190.1 m/s, apogee 8341 km
11:40  solved    610.31 kg  1549.6 m/s, apogee 8559 km
11:45  solved    506.75 kg  2133.1 m/s, apogee 8948 km
11:50  solved    352.36 kg  3273.4 m/s, apogee 9837 km
11:55  solved    120.66 kg  6636.5 m/s, apogee 14009 km
12:00  refused  transfer_guess: 2026-01-02T12:00:00 TDB is not before the arrival, 2026-01-02T12:00:00 TDB
12:05  refused  transfer_guess: 2026-01-02T12:05:00 TDB is not before the arrival, 2026-01-02T12:00:00 TDB
the best departure: 11:05, 856.02 kg
within 5 kg of it: 11:01:47 to 11:10:43
guess_out/scan/scan.csv written
```

The best of these departures is 55 minutes before the arrival. Ten minutes earlier or later cost 17 to 25 kg of
propellant more, and the apogee's column shows the transfer's ellipse reaching above the upper circle there; in the
last quarter of an hour hardly any spacecraft arrives. Each point is `solved`, `refused` by the tool, or `failed`
where no solve converged with its constraints met; `reason` has the solver's stop or the tool's message. The answers
do not depend on the number of threads. What the scan gives:

- `scan.points` and `scan.solved`, each point with its `value`, `objective` (in the internal unit: kg, km/s),
  `columns`, `solution` and `draft`; `point.read()` is the draft's `read` of its solution.
- `scan.best()`, the point with the best objective, and `scan.windows(within=)`: the stretches of values whose
  objective is within that much of the best (`limit=` for a value of its own), each with where it `opens` and
  `closes`, interpolated between the last point inside and the first outside, and what ends it there (`"limit"`, a
  point `"refused"` or `"failed"`, or the `"scan"`'s own end).
- `scan.table()`, the points as a heading and rows, and `scan.write(folder, universe_file)`: `scan.csv` beside a
  folder for each solved point with its scenario as files.

A guess tool may return several drafts for one value (two branches of a geometry): the scan solves each and keeps the
best. Where a guess is poor at some values, `scan(..., carry=True)` solves each point again from its neighbours'
answers and keeps the better; `carry_margin=` carries only an answer better by more than that, and any to a point that
failed.

### The window about the best departure

<!-- example: examples/scenario_guess.py#follow -->
```python
# With the departure's epoch free the solver finds the best one itself. `follow` then holds that epoch at steps either
# side of the answer, each point solved from the one before, until the mass is below a limit.
free = transfer_guess(universe, best.value, free_departure=True)
answer = free.solve()
optimum = free.read(answer)
print(f"the best departure of all: {str(optimum.departure)[11:23]}, {optimum.time_of_flight / 60.0:.2f} min before the "
      f"arrival: {1e3 * sum(optimum.burns):.2f} m/s, {optimum.final_mass:.2f} kg")  # fmt: skip
around = pb.follow(answer, "timeline.start.epoch", 30.0, at_most=optimum.final_mass - 1.0, draft=free)
(window,) = around.windows(limit=optimum.final_mass - 1.0)
print(f"within 1 kg of it: {window.length:.0f} s, from {len(around.points)} points")
```

```
the best departure of all: 11:06:07.988, 53.87 min before the arrival: 486.82 m/s, 856.30 kg
within 1 kg of it: 254 s, from 11 points
```

The same tool with the departure's epoch free gives the best departure in one solve: 53.87 minutes before the arrival,
half a revolution of the ellipse that touches both circles, and 486.82 m/s, Hohmann's transfer. A scan's step cannot
resolve a window narrower than itself. `follow` starts from one answer and holds a value of its trajectory, named by
its path as a solution's variables are (`timeline.start.epoch`), at steps either side: each point is solved from the
one before, so it takes a few iterations, and it stops on each side at the first point worse than `at_most`. Its
result is a scan: here eleven points, and a window of 254 s for a kilogram.

### From impulses to finite burns

`finite_burns` takes a scenario whose impulses name their thrusters and makes each an arc of its thruster:

<!-- example: examples/scenario_guess.py#finite -->
```python
# Each impulse becomes an arc of the engine it names, lasting until it has the energy the impulse gave: a draft again,
# with the same problem, so the second burn ends at the arrival's epoch.
draft = pb.finite_burns(answer.scenario)
for b in draft.burns:
    print(f"{b.name}: {b.delta_v * 1e3:.1f} m/s is {b.duration:.0f} s of '{b.thruster}'")
finite = pb.Scenario.load(draft.write(out / "finite", universe_file)).solve()
lasting = [finite.variable(f"timeline.{b.name}.end").value for b in draft.burns]
print(f"{finite.stop} after {finite.iterations} iterations: burns of {lasting[0]:.0f} s and {lasting[1]:.0f} s, "
      f"{finite.objective:.2f} kg, {answer.objective - finite.objective:.2f} kg less than by impulses")  # fmt: skip
```

```
kick1: 247.5 m/s is 596 s of 'main'
kick2: 239.3 m/s is 532 s of 'main'
converged after 6 iterations: burns of 597 s and 530 s, 856.30 kg, 0.01 kg less than by impulses
```

It returns a draft too, so the finite burns are a trajectory and a problem to review before the solve. The names stay,
so the problem holds as it was: the second burn still ends on the upper circle at the arrival's epoch. Each impulse's
entry becomes an arc with a `thrust` of its thruster under the same law, whose axes now turn with the motion along the
burn, and a free duration, with a note above it that says what the impulse was. Each burn is flown before it is
written: it lasts until the spacecraft has the energy the impulse gave it, a little longer than the rocket equation
says, as a burn spends something against gravity; and it lies about the impulse so that the orbit it reaches points
where the impulse's did. Its time comes out of the coast beside it. The solve starts from the impulses' answer as it
is, with no steps of thrust in between. Here the engine's 0.04 of the spacecraft's weight makes burns of ten minutes,
a tenth of a revolution, and costs 10 g: the gravity losses of burns that short.

- An objective of `delta_v` is refused, as it counts impulses alone; ask for the final mass.
- A thrust too low to reach the impulse's orbit at all is an error that says so.
- `finite_burns(scenario, keep=[...])` leaves the impulses named as they are: another vehicle's burns, such as a
  launcher's injection.

A trajectory refers to its universe by names alone, so any universe with the same names takes it as it is: an answer
found with point masses is put into a fuller universe by `ScenarioDraft.of(fuller, solution.scenario.trajectory,
solution.scenario.problem)` and solved there from where it stands, before or after its burns are made finite.

## Things to know

- Errors are located: a typo gives the file, the line, the column and the key's path, and the names that were
  meant (`no Station named 'kirna' (defined: kiruna); did you mean 'kiruna'?`). Every error of a document is
  listed, not only the first.
- A station on another body than the Earth needs that body's body-fixed axes, which come with their first use.
- The reference pages ([universe](../reference/universe.md), [trajectory](../reference/trajectory.md),
  [problem](../reference/problem.md), [scenario](../reference/scenario.md)) and the JSON Schemas in `schema/` are made
  from the tables, so an editor that reads JSON Schema can check the documents as you type.
