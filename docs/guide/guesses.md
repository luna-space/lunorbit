# First guesses, scans and finite burns

[The scenario documents' page](scenarios.md) writes each trajectory by hand. A question that is asked many times (every
departure of a day, every launch of a month) wants a tool that writes the documents: a function from what varies to a
trajectory and a problem. `lunorbit.problem` has what such a tool is made of and what is done with its answers:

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

## 1. The tool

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

## 2. One guess, as files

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

## 3. Many departures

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

## 4. The window about the best departure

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

## 5. From impulses to finite burns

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
