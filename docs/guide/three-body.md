# The three-body problem

Trajectories of the Earth and the Moon, as [scenario documents](scenarios.md): in the axes that turn with the two bodies
on the ephemerides, and in the circular restricted three-body problem, whose periodic orbits `lunorbit.three_body`
finds, continues and follows into their families. What is computed, with its equations: [the three-body
problem](../methods/three-body.md).

## 1. The Earth and the Moon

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

## 2. The circular restricted problem

The circular restricted three-body problem is one of the universe's dynamics: the Earth and the Moon on circles about
their barycentre, `type: cr3bp`, no ephemerides needed. The universe of
[`examples/scenario/cr3bp/`](../../examples/scenario/cr3bp/) gives the two bodies the gm of the units of JPL's
Three-Body Periodic Orbits catalogue, so that the catalogue's states are the model's: DE440's gm give a mass ratio
1.2e-9 off and a unit of time 1 ms off, which an unstable orbit shows within a revolution. The axes that turn with the
two bodies are section 1's, here on the model's circles. `type: bicircular` adds the Sun on a circle of its own.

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
with rows that the start already meets. An arc's own end partials (`trajectory.fly(universe, partials=True)`) are of the
state in ICRF's axes, whose eigenvalues are not the orbit's. The eigenvalues come in reciprocal pairs: the plane's,
whose largest gives JPL's stability index ½ ( |λ| + 1 / |λ| ) = 939.04; a pair at 1; and here a real pair out of the
plane, the orbit being past the halo family's bifurcation.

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

The same trajectory and problem fly in section 1's universe, whose `lunar` dynamics is the Earth's and the Moon's pull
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
# The same trajectory and problem in the ephemerides: the Earth's and the Moon's pull from DE440s, C of the moment.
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

## 3. Orbits of every family

`lunorbit.three_body` does this work for any periodic orbit of the Earth and the Moon. Two kinds of correction are
behind it. An orbit that crosses the x-z plane at right angles twice a revolution (Lyapunov, halo, distant retrograde)
is solved as above, by half a revolution. Any other (vertical, axial, about L4 and L5, most butterflies and resonant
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

## 4. Ways in and out without a burn

Most of these orbits are unstable, which is also useful: there are trajectories that come to such an orbit without a
burn (its stable manifold) and trajectories that leave it without one (its unstable manifold). `lunorbit.manifolds`
flies them. Each starts a small `displacement` beside the orbit, 50 km unless you say otherwise, and is called a strand.
The program is [`examples/scenario_manifolds.py`](../../examples/scenario_manifolds.py):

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

Where one orbit's way out meets another's way in, a transfer costs almost nothing. `connections` finds these transfers
between two orbits in the plane of the Earth and the Moon that have the same Jacobi constant:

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
