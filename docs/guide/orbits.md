# Orbits

`lunorbit.orbits` is what a script needs about an orbit apart from flying it. It has two levels. With numbers in
hand, a state about a body of a given gm has elements in a form, and elements have a state; anomalies, the period,
the apsides and J2's secular rates are closed forms. With a [universe](universe.md), an orbit as a document writes
it, about a body along named axes, gives the state it is at an epoch. On top of both, Lambert's problem: the conic
between two positions in a given time, one or many, and the table of transfers between two bodies over departures
and arrivals. And an orbit asked for by its purpose, sun-synchronous with a ground track that repeats. The programs
behind this page, run from the repository's root:

```
PYTHONPATH=build/gate/python python examples/elements.py                 # sections 1 to 4
PYTHONPATH=build/gate/python python examples/porkchop.py [porkchop.png]  # sections 5 and 6
PYTHONPATH=build/gate/python python examples/sun_synchronous.py          # section 7
```

The first uses the universe of [the scenario documents' page](scenarios.md),
[`examples/scenario/universe.yaml`](../../examples/scenario/universe.yaml):
the Earth with its J2, the equator of date (`date`) and the Earth-fixed axes
(`itrf`).

Values are in the internal units throughout: km, km/s, s and rad.

## 1. A state's elements, and back

<!-- example: examples/elements.py#elements -->
```python
# Six numbers about a body of gm mu [km^3/s^2]: the state's elements in a form named, and the elements' state.
mu = earth.gm
x = [3637.420, 1974.975, 5733.371, -4.317796, -4.424624, 4.266369]   # km and km/s
a, e, i, raan, aop, ta = orbits.elements(x, mu)                      # Keplerian by default, the angles in rad
print(f"a {a:.2f} km, e {e:.5f}, i {math.degrees(i):.3f} deg, node {math.degrees(raan):.3f} deg")
for form, columns in orbits.FORMS.items():
    print(form, columns, orbits.elements(x, mu, form))
back = orbits.state([a, e, i, raan, aop, ta], mu)                    # and the state again
```

```
a 7078.00 km, e 0.00100, i 98.190 deg, node 40.000 deg
keplerian ('a', 'e', 'i', 'raan', 'aop', 'ta') [7.07800025e+03 1.00009998e-03 1.71373876e+00 6.98131681e-01
 6.43448166e-01 3.16482988e-01]
equinoctial ('p', 'f', 'g', 'h', 'k', 'L') [7.07799317e+03 2.27237283e-04 9.73942084e-04 8.84189957e-01
 7.41923437e-01 1.65806283e+00]
circular ('a', 'ex', 'ey', 'i', 'raan', 'u') [7.07800025e+03 8.00111751e-04 6.00017627e-04 1.71373876e+00
 6.98131681e-01 9.59931154e-01]
```

A state is six numbers, [x, y, z, vx, vy, vz], and so is a row of elements; `mu` is the body's gm. The form is named:

| Form | Columns | Use it for |
|---|---|---|
| `keplerian` (the default) | a, e, i, raan, aop, ta | Ellipses and hyperbolas (a is negative on a hyperbola); the parabola is refused |
| `equinoctial` | p, f, g, h, k, L | Any orbit but one of i = 180 deg: no singularity at the circle or the equator, and the parabola has its p |
| `circular` | a, ex = e cos aop, ey = e sin aop, i, raan, u = aop + ta | Near-circular orbits, where the perigee is ill defined |

`orbits.FORMS` holds each form's column names. The equator is the x-y plane of the axes the state is given in.
Angles are given back within (-pi, pi], the inclination within [0, pi], and taken with any number of turns. On a
circle the Keplerian argument of perigee is 0 and the true anomaly counts from the node; on an equatorial orbit the
node is whatever rounding leaves: the state reads back all the same, but for such orbits the other two forms say
more.

## 2. Anomalies and closed forms

<!-- example: examples/elements.py#closed -->
```python
# Anomalies, and the closed forms: the period, the apsides, what J2 does to the orbit on average.
mean = orbits.anomaly(ta, e, of="true", to="mean")
later = orbits.anomaly(mean + orbits.mean_motion(a, mu) * 600.0, e)  # the true anomaly ten minutes on, two bodies
period = orbits.period(a, mu)
periapsis, apoapsis = orbits.apsides(a, e)
node, perigee, anomaly = orbits.secular_rates(a, e, i, mu=mu, j2=earth.j2, radius=earth.radius)
print(f"period {period / 60.0:.2f} min, {periapsis - earth.radius:.0f} x {apoapsis - earth.radius:.0f} km")
per_day = math.degrees(lo.DAY)
print(f"the node moves by {node * per_day:+.4f} deg a day, the perigee by {perigee * per_day:+.3f}")
```

```
period 98.77 min, 693 x 707 km
the node moves by +0.9860 deg a day, the perigee by -3.109
```

`anomaly( value, e, of=, to= )` turns one of `true`, `eccentric` and `mean` into another; beyond e = 1 the
eccentric anomaly is the hyperbolic one. `mean_motion` takes a hyperbola's negative a too; `period` does not.
`apsides` gives infinity for a hyperbola's apoapsis. `secular_rates` are J2's first-order rates of the node, the
argument of perigee and the mean anomaly (the last with the mean motion itself), from the unnormalised J2 and the
field's radius: here the orbit is sun-synchronous, its node keeping up with the Sun's 0.9856 degrees a day. Each
takes numbers or arrays.

## 3. A document's orbit at an epoch

<!-- example: examples/elements.py#orbit -->
```python
# A document's orbit is about a body along a universe's axes: the state it is at an epoch, about any body and along
# any axes, is what a flight from it starts at.
t0 = lo.Epoch("2026-01-02T00:00:00 UTC")
orbit = orbits.KeplerianOrbit.of([a, e, i, raan, aop, ta], center="Earth", frame="icrf")
print(orbit.state(uni, t0))                                          # about the Earth in ICRF: x again
print(orbit.state(uni, t0, axes="itrf"))                             # along the Earth-fixed axes
of_date = orbits.KeplerianOrbit.of([a, e, i, raan, aop, ta], center="Earth", frame="date")
print(of_date.state(uni, t0))                                        # the same elements in the equator of date
flight = lo.propagate(uni, orbit, t0, lo.DAY)                        # a day in the universe's J2 dynamics
```

```
[ 3.637420e+03  1.974975e+03  5.733371e+03 -4.317796e+00 -4.424624e+00
  4.266369e+00]
[ 1.22569211e+03 -3.93988418e+03  5.74263746e+03 -3.77689005e+00
  5.02315553e+00  4.25526990e+00]
[ 3.65195635e+03  1.97515530e+03  5.72406061e+03 -4.30695647e+00
 -4.42448927e+00  4.27745076e+00]
```

`KeplerianOrbit`, `CartesianOrbit` and `AsymptoteOrbit` are the orbits a [trajectory](flights.md)'s control point
is written in: about a body (`center`), along axes of the universe (`frame`). `KeplerianOrbit.of( row, center=,
frame= )` and `CartesianOrbit.of( state, center=, frame="icrf" )` make one from numbers; their constructors take the
fields by name, with units and free values as the documents write them. `orbit.state( universe, epoch )` is the
state the orbit is at the epoch, about its own centre in ICRF: to the bit what a flight from it starts at. `center=`
names another body, `axes=` other axes (the velocity then relative to them, as `Universe.state` gives it), and a
list or a grid of epochs gives a row each. Keplerian elements in axes that move, like the equator of date, are
elements in those axes as they are at the epoch. The third state printed is the same six elements read in the
equator of date, 15 km from the first: elements say nothing without their axes.

## 4. Many states at once, and mean elements

<!-- example: examples/elements.py#rows -->
```python
# Rows in, rows out: the flight's states every minute as elements.
grid = lo.time.grid(t0, t0 + lo.DAY, step=60.0)
states = flight.state(grid, center="Earth")                          # n x 6, in ICRF
osculating = orbits.elements(states, mu, "circular")                 # a, ex, ey, i, raan, u: a row an epoch
print(f"the osculating a swings by {np.ptp(osculating[:, 0]):.2f} km over the day")
```

```
the osculating a swings by 18.32 km over the day
```

Every function of sections 1 and 2 takes rows: n x 6 states give n x 6 elements, each row what the single call
gives, to the bit. A flight's own functions (`flight.value( "Earth.semi_major_axis", grid )`,
[Flights](flights.md), section 3) give the same elements by name in any of the universe's axes; `orbits.elements`
is for states that are in hand.

<!-- example: examples/elements.py#mean -->
```python
# J2's short-period terms removed (Eckstein and Ustinov's mean elements, for near-circular orbits): the mean
# semi-major axis holds where the osculating one swings, and the mean node drifts at the secular rate. The states'
# x-y plane must be the equator J2 is about: ICRF's in this universe's dynamics.
means = orbits.mean_elements(states, mu, j2=earth.j2, radius=earth.radius)    # a, ex, ey, i, raan, aop + M
drift = math.degrees(means[-1, 4] - means[0, 4])
print(f"the mean a holds within {np.ptp(means[:, 0]) * 1e3:.1f} m; the mean node moved by {drift:+.4f} deg in the day")
again = orbits.osculating_state(means[0], mu, j2=earth.j2, radius=earth.radius)
```

```
the mean a holds within 1.3 m; the mean node moved by +0.9834 deg in the day
```

The osculating elements of an orbit in J2 swing twice a revolution. `mean_elements` removes those short-period
terms by Eckstein and Ustinov's theory, for near-circular orbits, and `osculating_state` puts them back. The row
is a, ex, ey, i, raan and the mean argument of latitude aop + M. The states' x-y plane must be the equator J2 is
about. For the Earth's field that is the equator of date: ask the flight for its states along axes of the type
`equator`. This universe's `zonal_j2` force is about ICRF's z, so here ICRF's x-y plane is the one; in the equator
of date, 0.15 degrees away in 2026, the mean a of this orbit would swing by 73 m.

## 5. Lambert's problem

The second program's universe,
[`examples/scenario/porkchop/universe.yaml`](../../examples/scenario/porkchop/universe.yaml), has the Sun, the Earth and
Mars from DE440. A universe has at least one dynamics, here the Sun's point mass, though this page flies nothing in it:

<!-- example: examples/scenario/porkchop/universe.yaml#universe -->
```yaml
schema_version: 1
kind: universe
name: planets
constants:
  - ../../../oracle/cache/gm_de440.tpc
ephemerides:
  - ../../../oracle/cache/de440s.bsp
bodies:
  - Sun
  - Earth
  - name: Mars
    naif_id: 4
dynamics:
  - name: heliocentric
    center: Sun
    forces:
      - type: point_mass
        body: Sun
```

<!-- example: examples/porkchop.py#lambert -->
```python
# Lambert's problem: the conic about a body from one position to another in a given time.
sun = uni.bodies["Sun"].gm
leave, arrive = lo.Epoch("2026-11-01T00:00:00 UTC"), lo.Epoch("2027-09-01T00:00:00 UTC")
earth = uni.state("Earth", leave, center="Sun")                      # x, y, z, vx, vy, vz in ICRF
mars = uni.state("Mars", arrive, center="Sun")
v1, v2 = orbits.lambert(earth[:3], mars[:3], arrive - leave, sun)
away, there = np.linalg.norm(v1 - earth[3:]), np.linalg.norm(v2 - mars[3:])
print(f"leaving the Earth at {away:.3f} km/s, reaching Mars at {there:.3f}")
# Given three times as long, the transfers that go once around the Sun on the way too: a low and a high path.
for s in orbits.lambert_solutions(earth[:3], mars[:3], 3.0 * (arrive - leave), sun, revolutions=1):
    print(s.revolutions, "low" if s.low_path else "high", f"{np.linalg.norm(s.v1 - earth[3:]):.3f} km/s")
# Many problems at once are rows: a position each, or one for all, and as many times.
days = np.arange(200.0, 400.0, 10.0)
v1s, v2s = orbits.lambert(earth[:3], mars[:3], days * lo.DAY, sun)
```

```
leaving the Earth at 3.038 km/s, reaching Mars at 2.588
0 low 13.740 km/s
1 low 4.364 km/s
1 high 16.012 km/s
```

`lambert( r1, r2, tof, mu )` gives the velocities at the two positions of the conic that takes `tof` seconds from
one to the other. Without a full revolution on the way there is one solution for a sense of motion: `prograde=True`
(the default) has its angular momentum along +z of the positions' axes, `prograde=False` the other way round. With
`revolutions=N` there are two, on the `low` and the `high` path (`path=`), where the time is long enough for N
revolutions; `lambert_solutions` lists every solution up to N, each a `LambertSolution` with `v1`, `v2`,
`revolutions` and `low_path`. One problem without the solution asked is an error; among rows its velocities are
NaN. Rows are solved on `threads` threads, to the same bits on any number of them. Positions along one line leave
the transfer's plane undefined and are refused.

## 6. A porkchop table

<!-- example: examples/porkchop.py#porkchop -->
```python
# The transfers from the Earth to Mars over departures and arrivals: a row a departure, a column an arrival.
departures = lo.time.grid(lo.Epoch("2026-08-01T00:00:00 UTC"), lo.Epoch("2027-02-01T00:00:00 UTC"), step=2 * lo.DAY)
arrivals = lo.time.grid(lo.Epoch("2027-03-01T00:00:00 UTC"), lo.Epoch("2028-01-01T00:00:00 UTC"), step=2 * lo.DAY)
table = orbits.porkchop(uni, "Earth", "Mars", departures, arrivals, threads=4)
i, j = table.best("c3")
print(f"{table.c3.shape[0]} departures by {table.c3.shape[1]} arrivals; the least C3 {table.c3[i, j]:.2f} km^2/s^2:")
print(f"leaving {departures[i]}, arriving {arrivals[j]} after {table.time_of_flight[i, j] / lo.DAY:.0f} days "
      f"at {table.v_infinity[i, j]:.2f} km/s")
```

```
93 departures by 154 arrivals; the least C3 9.18 km^2/s^2:
leaving 2026-11-01T00:00:00 UTC, arriving 2027-08-20T00:00:00 UTC after 292 days at 2.71 km/s
```

`porkchop( universe, departure, arrival, departures, arrivals )` solves the direct transfer from the first body at
each of the departure epochs to the second at each of the arrival epochs, as conics about `center` (the Sun by
default) between the bodies' positions from the universe's ephemerides. The `Porkchop` it gives holds arrays with a
row a departure and a column an arrival: `time_of_flight` [s], `v_departure` and `v_arrival` (the transfer's
velocity less the body's, in ICRF), and from them `c3` (the departure's energy, |v_departure|^2) and `v_infinity`
(the arrival's excess speed); `best( "c3" )` or `best( "v_infinity" )` gives the indices of the least. A cell whose
arrival is not after its departure is NaN. The table is a first look: the departure and the arrival are the
planets' centres, and the candidates it shows are what a [scenario](scenarios.md) then closes in the full dynamics.

<!-- example: examples/porkchop.py#plot -->
```python
# The table as the usual picture, where matplotlib is installed: C3's contours, the days of flight across them.
try:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except ImportError:
    print("no picture: matplotlib is not installed")
else:
    left = [(t - departures[0]) / lo.DAY for t in departures]
    up = [(t - departures[0]) / lo.DAY for t in arrivals]
    figure, axes = plt.subplots(figsize=(8, 7), layout="constrained")
    energy = axes.contour(left, up, table.c3.T, levels=[9, 10, 12, 15, 20, 30, 50], cmap="viridis")
    axes.clabel(energy, fmt="%g")
    days_of_flight = table.time_of_flight.T / lo.DAY
    flight = axes.contour(left, up, days_of_flight, levels=range(150, 451, 50), colors="grey", linewidths=0.6)
    axes.clabel(flight, fmt="%g d")
    axes.plot(left[i], up[j], "k+", markersize=12)
    axes.set(xlabel=f"departure [days from {departures[0]}]", ylabel="arrival [days from the same]",
             title="Earth to Mars: C3 [km^2/s^2]")
    if len(sys.argv) > 1:
        figure.savefig(sys.argv[1], dpi=120)
```

The picture has the two lobes of an opportunity either side of the ridge where the transfer turns half way about the
Sun and its plane, through two positions nearly along one line, tips out of the ecliptic.

## 7. An orbit by its purpose

An Earth observation orbit is asked for by what it does: at this height, its node at this local time, the same ground
track again after so many days. J2 gives all three, and these functions turn them into an orbit to fly.

<!-- example: examples/sun_synchronous.py#repeat -->
```python
# 227 revolutions in 15 days, each revolution's inclination the sun-synchronous one: the semi-major axis whose ground
# track closes, by J2's rates. Arrays give a table: the other repeats near 500 km.
earth = uni.bodies["Earth"]
field = {"mu": earth.gm, "j2": 1.0826e-3, "radius": earth.radius}
a = orbits.repeating_axis(227, 15, **field)
i = orbits.sun_synchronous_inclination(a, **field)
print(f"227 in 15 days: {a - earth.radius:.1f} km, {math.degrees(i):.3f} deg")
revolutions, days = [76, 106, 137, 167, 198], [5, 7, 9, 11, 13]
axes = orbits.repeating_axis(revolutions, days, **field)
tilts = orbits.sun_synchronous_inclination(axes, **field)
for n, d, height, tilt in zip(revolutions, days, axes - earth.radius, tilts):
    print(f"{n:3d} in {d:2d} days: {height:.1f} km, {math.degrees(tilt):.3f} deg")
```

```
227 in 15 days: 520.1 km, 97.478 deg
 76 in  5 days: 499.9 km, 97.401 deg
106 in  7 days: 517.2 km, 97.467 deg
137 in  9 days: 493.1 km, 97.376 deg
167 in 11 days: 505.4 km, 97.422 deg
198 in 13 days: 490.6 km, 97.366 deg
```

`sun_synchronous_inclination( a, e, mu=, j2=, radius= )` is the inclination at which J2 turns the node with the mean
Sun (`orbits.MEAN_SUN`, 0.9856123 degrees a day), so that the orbit keeps its local solar time. Above 12 353 km there
is none about the Earth, and the error says so. `repeating_axis( revolutions, days, i )` is the semi-major axis whose
ground track closes after that many revolutions; without `i`, each at its sun-synchronous inclination. Both are of the
mean elements, by the same first-order rates as `secular_rates`. Another `rate=` and `rotation=` serve another body.

<!-- example: examples/sun_synchronous.py#asked -->
```python
# The orbit to fly: that repeat, its descending node at 10:30 mean local time on the first day. Its inclination is
# from the equator the Earth's field turns about, the universe's axes `equator`.
t0 = lo.Epoch("2026-03-01T00:00:00 UTC")
orbit = orbits.sun_synchronous(uni, t0, axes="equator", repeat=(227, 15), local_time="10:30", descending=True)
print(f"a {orbit.semi_major_axis.value:.2f} km, i {math.degrees(orbit.inclination.value):.3f} deg, node",
      f"{math.degrees(orbit.node.value):.3f} deg: osculating elements at the epoch")
node = orbits.node_at(uni, t0, "10:30", axes="equator")             # the direction under which it is 10:30
print(f"10:30 is at {math.degrees(node):.3f} deg from x; the Sun's own time there is",
      f"{orbits.local_time(uni, t0, node, axes='equator', apparent=True):.3f} h")
```

```
a 6907.62 km, i 97.473 deg, node 135.979 deg: osculating elements at the epoch
10:30 is at -44.021 deg from x; the Sun's own time there is 10.293 h
```

`sun_synchronous( universe, epoch, axes=, local_time=, ... )` gives the `KeplerianOrbit` to fly: by its `height` above
the Earth's radius, its `semi_major_axis` or its `repeat`, one of the three, and the local time of its ascending node
(`descending=True`: of the descending one). What is asked holds for the mean orbit; the elements given are the
osculating ones at the epoch, J2's short-period terms added. `axes` is the equator J2 is about: the universe's axes of
the type `equator` for a field of harmonics, as here, or `icrf` for a dynamics with the `zonal_j2` force, whose pole is
ICRF's z. The two are 0.15 degrees apart, and the wrong one costs half an hour of local time in a year.

`local_time( universe, epoch, node, axes= )` is the local solar time [h] under a direction in the plane of `axes`, and
`node_at( universe, epoch, local_time, axes= )` the direction of a local time. The time is the mean Sun's, from UT1;
`apparent=True` counts from the Sun itself, which runs up to a quarter of an hour ahead or behind over the year. Both
need the universe's `earth_orientation`.

<!-- example: examples/sun_synchronous.py#flown -->
```python
# Two weeks in the field to degree 8 with the Sun and the Moon and no drag: the local time of each day's first
# descending node, and how far the track has moved from itself after the repeat.
del uni.dynamics["leo"].forces[-1]                                   # the last force is the drag
flight = lo.propagate(uni, orbit, t0, 15.1 * lo.DAY)
nodes = flight.crossings("Earth.latitude(itrf) = 0 deg falling")
epochs = [c.epoch for c in nodes]
longitude = flight.value("Earth.longitude(itrf)", epochs)
hours = orbits.local_time(uni, epochs, longitude, axes="itrf")
print(len(epochs), "descending nodes, from", f"{hours[0]:.4f} h to {hours[-1]:.4f} h")
miss = math.remainder(longitude[227] - longitude[0], 2.0 * math.pi) * earth.radius
print(f"after {(epochs[227] - epochs[0]) / lo.DAY:.5f} days the track is {miss:+.1f} km from itself")
```

```
229 descending nodes, from 10.4999 h to 10.4969 h
after 14.99995 days the track is -2.9 km from itself
```

The rest of the field, the Sun and the Moon move the track by kilometres in two weeks and the node's local time by
seconds. Drag moves it more: this orbit at 150 kg and 1 m² comes back 22 km away. What it takes to hold the track is
a manoeuvre plan's question ([its page](planning.md)).

## Things to know

- The gm goes with the numbers: `orbits.elements` and `orbits.state` know no universe. A document's orbit takes its
  centre's gm from the universe it is given.
- `lunorbit.model.mean_elements` averages a model's flight numerically, in any dynamics.
- Two orbits are compared along one's radial, transverse and normal axes by `orbits.rtn( states, reference )`;
  `orbits.rtn_axes( states )` are those axes.
- `patched_conic`, `PatchedConic` and `sphere_of_influence` (the textbook's direct transfer between two bodies on
  circles: [the page about the Moon](moon.md), section 2) are `lunorbit.orbits`' too.
- The partials of the conversions are not in Python yet; a flight's partials against its start are
  [Flights](flights.md), section 9.
