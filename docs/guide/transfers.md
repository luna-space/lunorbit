# Low-thrust transfers

An electric thruster changes an orbit over hundreds of revolutions. A transfer of that kind is designed in the
averaged dynamics: the state is the mean orbit and the mass, a revolution is one step of the model, and the thrust's
direction around each revolution follows from five costates. The design finds the costates and the duration; its law
is then flown revolution by revolution in the full dynamics, as an arc of a [trajectory](flights.md). In Python this
is `lunorbit.transfer`. The program behind this page, run from the repository's root:

```
PYTHONPATH=build/release/python python examples/transfer.py
```

It uses the universe of [the flights' page](flights.md),
[`examples/scenario/orbit/universe.yaml`](../../examples/scenario/orbit/universe.yaml). The module is in every wheel;
of the development builds the `release` preset has it. The methods are specs 0028 to 0031, the module's design spec
0042, section 4.5.

Values are in the internal units throughout: km, km/s, kg, s and rad, and kN for a thrust.

## 1. The design

A 150 kg spacecraft on a 500 km circle at 51.6°, to be raised by 150 km and its plane turned to 51.9°, with the
universe's 80 mN thruster. Three things describe it. The model: the body's gm and J2, the thrust and the exhaust
velocity (the specific impulse times the standard gravity). The start: the mean orbit and the mass, made by
`averaged_state` from a, e, i, the node, the argument of perigee and the mass. The target: the mean elements at the
arrival, here a, e and i, the node and the perigee left free. `nodes` is the number of times at which the costates are
unknowns, linear between them.

<!-- example: examples/transfer.py#design -->
```python
# 150 kg on a 500 km circle at 51.6 deg, to a circle 150 km higher at 51.9 deg, with the universe's 80 mN thruster.
# The averaged model has the body's gm and J2, the thrust [kN] and the exhaust velocity [km/s]; the state is the mean
# orbit and the mass; the target says what the arrival's mean elements are (the node and the perigee left free).
uni = lo.Universe.load(folder / "universe.yaml")
gm = uni.bodies["Earth"].gm
hall = uni.spacecraft["sat"].thrusters["hall"]
MASS, A0, I0, A1, I1 = 150.0, 6878.0, math.radians(51.6), 7028.0, math.radians(51.9)

model = tr.AveragedModel(mu=gm, thrust=hall.thrust.value, exhaust=G0 * hall.specific_impulse.value, j2=J2,
                         radius=RADIUS)  # fmt: skip
start = tr.averaged_state(A0, 0.0, I0, 0.0, 0.0, MASS)  # a, e, i, raan, aop, mass
setup = tr.TransferSetup(model, start, tr.TransferTarget(a=A1, i=I1, e=0.0), nodes=6)
design = tr.collocated_transfer(setup, 40)
print(f"{design.stop} after {design.iterations} iterations: {design.duration / 86400.0:.3f} days, "
      f"{design.delta_v * 1e3:.2f} m/s, {design.propellant:.3f} kg")  # fmt: skip
```

```
converged after 5 iterations: 2.159 days, 99.82 m/s, 0.951 kg
```

`collocated_transfer( setup, intervals )` finds the fastest transfer: the averaged equations are held on a mesh of
`intervals` steps (a multiple of `nodes - 1`), and LUNOPT, lunorbit's optimiser, solves for the costates and the
duration. A design that did not converge is an answer, not an error: `converged`, `met` (the target reached within
its tolerances) and `stop` say how it ended, and `history` has the iterations.

## 2. The design, read

The result has the mesh (`times`, `states`), the law (`nodes`, the costates at the node times), the duration, the Δv
and the propellant. A state is the averaged one, ( p, f, g, h, k ) and the mass; `averaged_elements` gives it as a, e,
i, the node, the argument of perigee and the mass.

<!-- example: examples/transfer.py#read -->
```python
# The design along its mesh: the mean orbit at each time, and where on a revolution it thrusts (here everywhere:
# the model's thrust fraction is one). Edelbaum's formula for the same change with a constant yaw is the classic check.
for k in range(0, len(design.times), 20):
    el = tr.averaged_elements(design.states[k])
    print(f"day {design.times[k] / 86400.0:5.3f}: a {el['a']:8.3f} km, i {math.degrees(el['i']):7.4f} deg, "
          f"{el['mass']:7.3f} kg")  # fmt: skip
classic, yaw = tr.edelbaum(gm, A0, A1, I1 - I0)
print(f"Edelbaum's transfer: {classic * 1e3:.2f} m/s at a yaw of {math.degrees(yaw):.1f} deg")
```

```
day 0.000: a 6878.000 km, i 51.6000 deg, 150.000 kg
day 0.540: a 6915.025 km, i 51.6743 deg, 149.762 kg
day 1.080: a 6952.364 km, i 51.7490 deg, 149.524 kg
day 1.619: a 6990.021 km, i 51.8243 deg, 149.287 kg
day 2.159: a 7028.000 km, i 51.9000 deg, 149.049 kg
Edelbaum's transfer: 102.71 m/s at a yaw of 37.1 deg
```

Edelbaum's transfer holds one yaw angle around the revolution; the optimum turns the plane near the nodes, where it is
cheapest, and takes 99.82 m/s.

## 3. The law, flown

The design's law goes on an arc of a trajectory: `design_law( setup, design, axes )` gives the arc's `costates` law,
its duration and its thrust fraction. The flight is then a flight like any other, in the dynamics the universe names:
here the Earth's field to degree 8, the Moon, the Sun and the drag, of which the design knows J2 alone.

Two things connect the design to the flight. Its frame: the elements are about the Earth's equator at the start, so
the law's axes are an equator fixed at that epoch, added to a copy of the universe (a copy shares what the universe
has read). Its start: a mean orbit, which the flight begins from as the osculating state that has this mean
(`orbits.osculating_state`).

<!-- example: examples/transfer.py#fly -->
```python
# The law on an arc of a trajectory, flown in the universe's dynamics `leo`: the field to degree 8, the Moon, the
# Sun and the drag, of which the design has J2 alone. The design's frame is the Earth's equator at the start: axes of
# a copy of the universe, fixed at the epoch. Its start is a mean orbit, so the flight starts from that orbit's
# osculating state.
T0 = lo.Epoch("2026-03-01T00:00:00 TDB")
flown = uni.copy()
flown.axes.append(Axes(name="start", type="equator", body="Earth", epoch=T0))
law = tr.design_law(setup, design, "start", free=False)
state = orbits.osculating_state([A0, 0.0, 0.0, I0, 0.0, 0.0], gm, j2=J2, radius=RADIUS)  # a, ex, ey, i, raan, u
flight = propagate(flown, orbits.CartesianOrbit.of(state, center="Earth", frame="start"), T0, law.duration,
                   mass=MASS, dynamics="leo", spacecraft="sat", thrust=ArcThrust(thruster="hall", law=law.law))  # fmt: skip
end = flight.arcs[0].end
at_end = flight.state(end.epoch, center="Earth", axes="equator")  # the equator of date, as J2 is about it
mean = orbits.mean_elements(at_end, gm, j2=J2, radius=RADIUS)
print(f"flown for {(end.epoch - T0) / 86400.0:.3f} days: a mean a of {mean[0]:.3f} km, "
      f"i {math.degrees(mean[3]):.4f} deg, e {math.hypot(mean[1], mean[2]):.5f}, {end.mass:.3f} kg")  # fmt: skip
```

```
flown for 2.159 days: a mean a of 7027.879 km, i 51.8988 deg, e 0.00028, 149.049 kg
```

The flight arrives 121 m below the target's 7028 km and 0.0012° short in inclination: what the field beyond J2, the
Moon, the Sun and the drag do in two days, and the difference between a mean orbit and what the law sees, the
osculating one. The mass is the design's: the thrust is on throughout. Where the flight must arrive on the target,
the law's nodes are left free (`free=True`, the default) and the arc is solved as a [problem](problems.md) with the
target as its constraints; the trajectory is then a document like any other.

## 4. What else the module designs

| For | Use |
|---|---|
| The engine on a share of each revolution | `AveragedModel( fraction=0.8 )`: thrust arcs about the nodes, coasts between |
| The engine off in the shadow | `AveragedModel( eclipses=True, bodies=AveragedBodies( epoch ) )`; `design_law` says so in `eclipses` |
| The Sun's and the Moon's pull, J3, drag in the average | `AveragedModel( bodies=, j3=, drag=AveragedDrag( ... ) )` |
| An arrival at a given time, at the least propellant | `TransferSetup( duration=, fraction="one" )`: the thrust fraction is found |
| An end that is free or within a range, a start that is | `TransferTarget( a=None, a_min=, a_max= )`; `TransferSetup( start= )` |
| A target that drifts under J2 | `TransferTarget( raan=, node_rate= )`, with `j2_rates` |
| Limits along the way (the perigee's radius, the Sun's angle) | `TransferSetup( path=[ PathConstraint( ... ) ] )` |
| Several phases, a coast between them | `collocated_phases`, `PhasedSetup`, `overshoot` |
| A warm start from a design before | `collocated_transfer( ..., guess_nodes=, guess_duration= )` |
| The optimum's partials to the start and the thrust | `collocated_transfer( ..., sensitivity=True )` |
| What holds a design back | `collocated_transfer( ..., progress=print, diagnosis=True )` |
| The attitude that follows the law within a body's limits | `attitude_over_revolution`, `attitudes_along`, `attitude_transfer` |
| The points' work on a GPU | `device="gpu"` in a CUDA wheel |

Three more designs work in a built model's full dynamics (`hybrid_transfer`, `joint_transfer`, `full_shooting`), and
`fly_transfer` and `fly_samples` fly a law there without a trajectory.

## Things to know

- A design's elements are mean elements. A flight's are osculating: compare a flight with a design through
  `orbits.mean_elements`, as above, or through `transfer.coasting_mean` in a built model.
- The thrust is in kN, as everywhere in the engine: 80 mN is `8e-5`. A universe's thruster has it as
  `thruster.thrust.value`.
- What a call is about comes by position, every option by keyword: `collocated_transfer( setup, 40, threads=8 )`.
- `threads=0`, the default, uses every core; the answer has the same bits at any number.
- The six functions that take a built model (`equator_axes`, `fly_transfer`, `fly_samples`, `hybrid_transfer`,
  `joint_transfer`, `full_shooting`) will take the universe in its place in a coming version.
