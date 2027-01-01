# Problems

A [flight](flights.md) answers what a trajectory does. A problem asks the other way round: what the trajectory must be
for its flight to reach something. The trajectory says which of its values may move (a burn's size, an arc's length,
an element of a state), the problem says what is to hold (its constraints) and what to make least or most (its
objective), and the solve finds the values. In Python this is `lunorbit.problem`, with `Problem` and `solve` at the
top level too. The program behind this page, run from the repository's root:

```
PYTHONPATH=build/gate/python python examples/targeting.py
```

It uses the universe of [the flights' page](flights.md),
[`examples/scenario/orbit/universe.yaml`](../../examples/scenario/orbit/universe.yaml). How the documents are written
(free values, a constraint's line, the functions there are) is [the scenario documents' page](scenarios.md), sections 2
and 3; the design of what follows is spec 0042, section 4.5.

Values are in the internal units throughout: km, km/s, kg, s and rad.

## 1. A free value and a target

The timeline ([`examples/scenario/orbit/targeting.yaml`](../../examples/scenario/orbit/targeting.yaml)): at the perigee
of a low orbit a kick along the track with the chemical thruster, then a coast to the apogee after it. The kick's size
is free. `50 m/s` is where the solve starts, `in (0 m/s, 200 m/s)` are its bounds and `| 1 m/s` is its scale, a step
worth taking. A value written alone is fixed.

<!-- example: examples/scenario/orbit/targeting.yaml#timeline -->
```yaml
schema_version: 2
kind: trajectory
name: targeting
spacecraft: sat
timeline:
  - name: injection
    type: control
    epoch: 2026-03-01T00:00:00 TDB
    mass: 150 kg
    orbit:
      type: keplerian
      center: Earth
      frame: equator
      semi_major_axis: 6878 km
      eccentricity: 0.001
      inclination: 97.4 deg
      node: 30 deg
      argument_of_perigee: 0 deg
      true_anomaly: 0 deg
  - name: kick
    type: impulse
    thruster: chemical
    delta_v: 50 m/s in (0 m/s, 200 m/s) | 1 m/s
    law: along_track
  - name: transfer
    dynamics: leo
    end: apogee
```

<!-- example: examples/targeting.py#problem -->
```python
# A timeline whose burn has a free size, and what the burn is to reach: the radius at the apogee after it.
uni = lo.Universe.load(folder / "universe.yaml")
tra = Trajectory.load(folder / "targeting.yaml", uni)
for v in tra.variables(uni):
    print(f"{v.path}: {v.value * 1e3:g} m/s in ({v.min * 1e3:g}, {v.max * 1e3:g})")
apogee = Constraint.from_line("apogee", "Earth.radius = 7178 km @ transfer.end")
target = lo.Problem(name="apogee", constraints=[apogee])
print(target.check(uni, tra))
print(target.write())
```

```
timeline.kick.delta_v: 50 m/s in (0, 200)
[]
schema_version: 1
kind: problem
name: apogee
constraints:
  apogee: Earth.radius = 7178 km @ transfer.end
```

`tra.variables(uni)` lists the free values, each by its path in the document: they are the solve's unknowns. A
constraint has a name and a line, `FUNCTION RELATION VALUE @ POINT`: a function of the state as a flight's `value`
takes it, `=`, `>=`, `<=` or `in (MIN, MAX)`, a value with its unit, and the start or the end of an arc. The arc
`transfer` ends at its apogee, so its end's radius is the apogee's. `check` says what is wrong with a problem
against a universe and a trajectory, a text each, and `write()` gives the problem as its document.

## 2. The solve

<!-- example: examples/targeting.py#solve -->
```python
# The solve finds the free values; the answer says why it stopped, what each row is there and what each value became.
solution = lo.solve(uni, tra, target)
print(solution.stop, "after", solution.iterations, "iterations; constraints met:", solution.met)
row = solution.row("constraints.apogee")
burn = solution.variable("timeline.kick.delta_v").value
print(f"{row.name}: {row.value:.6f} km, the burn {burn * 1e3:.4f} m/s")
```

```
converged after 2 iterations; constraints met: True
constraints.apogee: 7178.000132 km, the burn 80.8450 m/s
```

`lo.solve(universe, trajectory, problem)` changes none of the three: the answer is a `Solution`.

| A solution's | Gives |
|---|---|
| `stop`, `converged`, `met`, `iterations`, `evaluations` | Why the solver stopped, whether it converged, whether every constraint is met, and the counts |
| `rows`, `row(name)` | Each constraint at the answer: its `value`, its `violation`, its bounds and its tolerance. A row's name is `constraints.NAME` |
| `variables`, `variable(path)` | Each free value at the answer, by its path |
| `trajectory`, `universe` | The trajectory and the universe with the free values at the answer |
| `scenario` | The three as one document (section 5) |
| `objective`, `history`, `jacobian` | The objective's value, the solver's iterations, and the rows' partials to the unknowns |

A row is met within its tolerance: the apogee is 13 cm from its target, and every function has a default tolerance (a
line's `| 1 m` sets another). A violation is counted in tolerances, so below 1 the row is met. The solver is LUNOPT's
sparse SQP, and the rows' derivatives come from the flight's partials, so an iteration is a few flights.

## 3. The answer, flown

<!-- example: examples/targeting.py#fly -->
```python
# The answer's trajectory is a trajectory like any other: written, flown and asked. Its free values stay free.
answer = solution.trajectory
print(answer.timeline["kick"].delta_v)
flight = answer.fly(solution.universe)
kick, coast = flight.arcs["kick"], flight.arcs["transfer"]
after = coast.end.epoch - coast.start.epoch
print(f"the apogee {after / 60.0:.2f} min after the burn, {kick.start.mass - kick.end.mass:.3f} kg used")
print(flight.value(["Earth.radius @ transfer.end", "Earth.eccentricity @ transfer.end"]))
```

```
Adjustable(0.08084500897990972, free=True, min=0, max=0.2, scale=0.001)
the apogee 48.79 min after the burn, 4.204 kg used
[7.17800013e+03 2.14361612e-02]
```

The answer's trajectory keeps its free values free, at their new values, so it is the next solve's start as it is.
Everything of [the flights' page](flights.md) applies to its flight. `answer.save(path)` writes it as a file.

## 4. Another target, from the answer

<!-- example: examples/targeting.py#again -->
```python
# Another target from the answer: a constraint is changed by its member, and one is added by its line. The solver
# reports each iteration as it ends.
target.constraints[0].equal = 7278.0
target.constraints.append(Constraint.from_line("mass", "mass >= 144 kg @ kick.end"))
print(sqp_heading())
higher = lo.solve(solution.universe, answer, target, progress=print)
print(f"to 7278 km: {higher.variable('timeline.kick.delta_v').value * 1e3:.4f} m/s")
for row in higher.rows:
    print(row)
```

```
 iter        objective  infeasible  stationary      step     alpha  regularised  H  evals     time
    0   0.00000000e+00    1.00e+05    3.13e+11  2.63e+01  1.0000 h     1.00e-04  *      2    0.00 s
    1   0.00000000e+00    8.91e+02    2.46e+08  3.49e-01  1.0000 h     1.00e-05         3    0.01 s
    2   0.00000000e+00    6.94e-02    0.00e+00  0.00e+00  0.0000       0.00e+00         3    0.01 s
to 7278 km: 106.8717 m/s
SolvedRow('constraints.apogee', value=7278.000069436997, violation=0.06943699736439157)
SolvedRow('constraints.mass', value=144.4677646354935, violation=0)
```

A problem is an object like the universe and the trajectory: its constraints are a list by name, a constraint's
members are its fields (`equal`, `min`, `max`, `tolerance`), and `Constraint.from_line` reads one from its line.
`progress` is called with each iteration as it ends; printed, an iteration is a line of the solver's log, whose
columns `sqp_heading()` names. The infeasibility is the largest violation, in tolerances.

A problem may also have an objective (`Objective.from_line("maximise mass @ transfer.end")`; `minimise delta_v`
is the sum over the impulses), constraints along a whole arc (`over ARC`), and the solver's settings (`problem.solver`:
the iterations' and the time's limits, the quasi-Newton update, `feasible_first`). Without an objective the solver
looks for a trajectory that meets the constraints. [The scenario documents' page](scenarios.md) has each of them at
work, and the [reference](../reference/problem.md) lists every field.

## 5. The documents

A problem is the third document beside a universe and a trajectory, and a scenario binds the three:

| Call | Gives |
|---|---|
| `Problem.load(path, universe, trajectory)`, `Problem.read(text, universe, trajectory)` | A problem from its file or its text, read with the universe and the trajectory whose names it uses |
| `problem.write()`, `problem.save(path)`, `Problem.schema()` | Its text, its file, and the JSON Schema of the kind |
| `problem.check(universe, trajectory)` | What is wrong with it against them; empty: it can be solved |
| `Scenario.load(path)`, `Scenario.read(text)` | A scenario document: its `universe`, `trajectory` and `problem`, each a path beside it or the document in place |
| `Scenario(universe, trajectory, problem)` | The three put together in code |
| `scenario.variables()`, `scenario.solve()` | Its free values, and `lo.solve` of its three parts |
| `scenario.write()`, `scenario.save(path)` | Its text and its file. A solution's `scenario` is written with its values in the units they were read in |

So a problem kept in files is solved in one line, `Scenario.load("scenario.yaml").solve()`, and its answer written in
another, `solution.scenario.save("answer.yaml")`.

## 6. Tools on a solve

`lunorbit.problem` also has what is built on solves, each shown on [the scenario documents' page](scenarios.md):

| Tool | What it does | There |
|---|---|---|
| `ScenarioDraft`, `readable`, `annotated` | A first guess as two commented documents, a trajectory and a problem: to review, to write as files, or to solve in one call | Section 12 |
| `finite_burns` | A solved trajectory's impulses made arcs of their thrusters, as a draft | Section 12 |
| `scan`, `follow` | A guess solved at many values of a parameter on threads, and the window around one answer | Section 12 |

## Things to know

- `lo.solve` takes the flight's settings as keywords (`rtol`, `atol`, `threads`, `device`, as `trajectory.fly`); the
  solver's own settings are the problem's (`problem.solver`), so that they are in its document.
- Without a problem, `lo.solve(universe, trajectory)` closes the trajectory's meetings alone: the places where arcs
  flown from two control points meet.
- A solve that does not converge still gives its answer: `stop` says why it ended (`"infeasible"`, the iterations'
  limit), `met` whether the constraints hold there, and the rows which do not.
- A universe keeps what its files are read into, and a solution's universe shares it: many solves and flights in one
  universe read its files once. The answer has a universe of its own because a universe has free values too (a
  thruster's thrust).
- Any field takes what its key holds in a document: `entry.delta_v = "10 m/s in (0 m/s, 100 m/s) | 1 m/s"`,
  `KeplerianOrbit( ..., semi_major_axis="7000 km" )`, `pb.Problem( objective="minimise epoch @ kick.start",
  constraints={ "up": "Earth.radius = 7000 km @ after.end" } )`. A number is in the internal unit; a constraint's own
  values (`constraint.equal`) are numbers alone, in its function's unit.
- `solution.fly()` flies the answer, `scenario.fly()` a scenario as it stands. With nothing free a solve flies and reads
  its rows: `"converged"` where they are met, `"infeasible"` where one is not.
- A value read from an answer is in internal units; written to a document it is in the units it was read in.
