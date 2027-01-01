# Flights

A flight is a spacecraft's path through a [universe](universe.md): an orbit flown from a state, or a whole timeline
of coasts and burns. In Python it is one object. It knows the universe and the trajectory it was flown from, so it is
asked alone: where the spacecraft is at any epoch, about any body and along any axes; any function of its state
(heights, elements, a station's elevation, a body's shadow); its mass; when a function crosses a value; and the times
a condition holds, as sets of intervals that combine; and the partials of any of these against what it was flown
from, each side by its name. The programs behind this page, run from the repository's root:

```
PYTHONPATH=build/gate/python python examples/orbit.py [ground_track.png]     # sections 1 to 5
PYTHONPATH=build/gate/python python examples/burns.py                        # section 6
PYTHONPATH=build/gate/python python examples/contacts.py                     # sections 7 and 8
PYTHONPATH=build/gate/python python examples/partials.py                     # section 9
```

They share one universe, [`examples/scenario/orbit/universe.yaml`](../../examples/scenario/orbit/universe.yaml): the
Earth with its gravity field to degree and order 8 and an exponential atmosphere, the Moon and the Sun from DE440, a
spacecraft with a chemical and a Hall thruster, the Earth's equator and its body-fixed axes (`itrf`), and two ground
stations. Its one dynamics, `leo`, has the field, the two third bodies and the drag. How to write a universe is
[the scenario documents' page](scenarios.md), section 1; the design of what follows is spec 0042, section 4.3.

Values are in the internal units throughout: km, km/s, kg, s and rad. A text with a unit is taken as a document's is
(`semi_major_axis="7000 km"`).

## 1. An orbit flown from its elements

<!-- example: examples/orbit.py#propagate -->
```python
# A universe, an orbit by its elements, an epoch, and for how long: the flight.
uni = lo.Universe.load(folder / "universe.yaml")
orbit = KeplerianOrbit(
    center="Earth", frame="equator", semi_major_axis=6878.0, eccentricity=0.001, inclination=math.radians(97.4),
    node=math.radians(30.0), argument_of_perigee=0.0, true_anomaly=0.0,
)  # fmt: skip
t0 = lo.Epoch("2026-03-01T00:00:00 UTC")
flight = lo.propagate(uni, orbit, t0, 3 * lo.DAY, mass=150.0)
print(flight)
print(flight.end.epoch.utc(), flight.end.x)
```

```
Flight('orbit', 1 arc, 2026-03-01T00:01:09.185360 TDB to 2026-03-04T00:01:09.185406 TDB)
2026-03-04T00:00:00 UTC [-2.43312052e+03 -5.74132865e+02 -6.40112154e+03  5.81666331e+00
  4.17372955e+00 -2.58056144e+00]
```

`lo` is `import lunorbit as lo`. `lo.propagate( universe, orbit, epoch, until )` flies one orbit: the orbit is a set
of elements (or a Cartesian state) with its centre and axes, from `lunorbit.orbits` ([the orbits page](orbits.md)),
the epoch an `Epoch` of any scale or its text ([the time page](time.md)). The dynamics is the universe's first unless
`dynamics=` names another, and so the spacecraft. The mass is needed where it acts, here for the drag; where nothing
depends on it, it can be left out, and the universe needs no spacecraft.

A length for `until`, in seconds or as a text with its unit (`"3 d"`), ends the flight at `epoch + seconds`, counted
in the epoch's own scale: three days after a UTC midnight is a UTC midnight. The dynamics run in TDB, so the flight
above is printed in TDB.

## 2. Where the spacecraft is

<!-- example: examples/orbit.py#state -->
```python
# Where the spacecraft is, about a centre and along axes: six numbers at one epoch, a row an epoch at many.
t = t0 + 6 * lo.HOUR
print(flight.state(t, center="Earth"))                          # km and km/s in ICRF
grid = lo.time.grid(t0, t0 + 3 * lo.DAY, step=30.0)
fixed = flight.state(grid, center="Earth", axes="itrf")         # along the axes that turn with the Earth
moon = flight.state(grid, center="Moon")                        # about another body
print(fixed.shape, f"{np.linalg.norm(moon[:, :3], axis=1).min():.0f} km from the Moon at the nearest")
```

```
[ 1.67207257e+03  1.94358128e+03 -6.37422581e+03  6.32971583e+00
  3.28379769e+00  2.66269159e+00]
(8641, 6) 372671 km from the Moon at the nearest
```

`flight.state( epoch, center=..., axes="icrf" )` is the spacecraft's state as the universe gives a body's ([the
universe's page](universe.md), section 2): the centre may be any of the universe's bodies, and is the one of the
flight's dynamics where it is left out; the axes are `icrf` or the universe's own. In axes that turn, the velocity is
the one relative to them, so the rows along `itrf` are what a ground track or a Doppler calculation wants. One epoch
gives six numbers; a list of epochs or a grid gives a row for each, in one call.

The flight holds the integrator's steps and interpolates between them, to the integrator's accuracy. An epoch outside
the flight is an error, not an extrapolation.

## 3. Functions of the state

<!-- example: examples/orbit.py#functions -->
```python
# Any function of the state by its name, as a problem's constraints name them, in km, km/s and rad.
height = flight.value("Earth.height(itrf)", grid)
track = flight.value({"longitude": "Earth.longitude(itrf)", "latitude": "Earth.latitude(itrf)"}, grid)
elements = flight.value(["Earth.semi_major_axis", "Earth.eccentricity", "Earth.inclination(equator)"], t)
print(f"{height.min():.1f} to {height.max():.1f} km above the ellipsoid; at {t}: a, e, i = {elements}")
```

```
493.0 to 515.1 km above the ellipsoid; at 2026-03-01T06:00:00 UTC: a, e, i = [6.86136148e+03 1.34108576e-03 1.70015985e+00]
```

`flight.value( function, epoch )` reads any of the engine's point functions, by the name a problem's constraint
gives it ([the scenario documents' page](scenarios.md), section 4, has the list): `BODY.FUNCTION`, with the axes in
parentheses where the function needs them, or `STATION.FUNCTION`. One name gives a number, or an array over the
epochs; a list of names gives a column each; a dictionary gives a dictionary of the same names. An angle is in
( -π, π ].

A name that is not a function is refused with the nearest ones, and a function that lacks its axes with what it
needs:

```
>>> flight.value("Earth.hight(itrf)", t)
lunorbit.Error: 'Earth.hight(itrf)': unknown choice 'hight' (one of: semi_major_axis, eccentricity, ...); did you mean 'height'?
>>> flight.value("Earth.height", t)
lunorbit.Error: 'Earth.height': the function depends on the axes: name them, as FUNCTION(icrf) or the universe's
```

## 4. What a force does

<!-- example: examples/orbit.py#drag -->
```python
# What the drag does: the same orbit in a copy of the universe whose Cd is zero.
vacuum = uni.copy()
vacuum.dynamics["leo"].parameters[0].value = 0.0
without = lo.propagate(vacuum, orbit, t0, 3 * lo.DAY, mass=150.0)
apart = orbits.rtn(flight.state(grid), without.state(grid))  # along the radius, the track and the orbit's normal
print(f"after three days {apart[-1, 1]:.1f} km along the track, {apart[-1, 0]:.2f} km along the radius")
```

```
after three days 26.9 km along the track, -0.19 km along the radius
```

The drag lowers the orbit, and the lower orbit runs ahead. `orbits.rtn( states, reference )` gives the differences
along the reference's radial, transverse and normal axes: the positions' in the first three columns, the velocities'
in the last. They are the components of the straight line between the two, so that a spacecraft the distance s ahead
on the same circle is s^2 / 2r inwards as well: 0.05 km of the 0.19 here.

A universe is a value: `copy()` gives another, changed without touching the first, and a flight keeps the universe
it was flown in (`flight.universe`). Here the drag's coefficient, the dynamics' parameter `Cd`, is set to zero in the
copy. The same way a force is taken out (`del vacuum.dynamics["leo"].forces[4]`) or a field's degree changed.

## 5. Where a flight ends, and its document

<!-- example: examples/orbit.py#until -->
```python
# The end as an arc's is written: a time, an epoch, an event. An earlier epoch is flown backward.
revolution = lo.propagate(uni, orbit, t0, "ascending_node(equator)", mass=150.0)
back = lo.propagate(uni, orbit, t0, t0 - lo.HOUR, mass=150.0)
minutes = (revolution.end.epoch - t0) / 60.0
print(f"to the next ascending node {minutes:.2f} min; an hour back: {back.start.epoch.utc()}")
```

```
to the next ascending node 94.54 min; an hour back: 2026-02-28T23:00:00 UTC
```

`until` is an epoch, a length (seconds or a text, `"3 d"`), or an event as a trajectory writes an arc's end
(`"apogee"`, `"ascending_node(equator)"`, `"Moon.radial_velocity = 0 km/s rising"`: any function reaching a value). An
epoch before the start, a negative number of seconds or `backward=True` flies back from the state; the flight's `start`
is always its earliest end and `end` its latest, and the control point of a flight flown backward is named `end`.

<!-- example: examples/orbit.py#document -->
```python
# The flight's trajectory is a document: saved, read and flown again, it is the same flight.
print(flight.trajectory.write())
with tempfile.TemporaryDirectory() as d:
    flight.trajectory.save(pathlib.Path(d) / "orbit.yaml")
    again = Trajectory.load(pathlib.Path(d) / "orbit.yaml", uni).fly(uni)
```

```yaml
schema_version: 2
kind: trajectory
name: orbit
spacecraft: sat
timeline:
  - name: start
    type: control
    epoch: 2026-03-01T00:01:09.185360187712357349 TDB
    mass: 150 kg
    orbit:
      type: keplerian
      center: Earth
      frame: equator
      semi_major_axis: 6878 km
      eccentricity: 0.001
      inclination: 1.6999506914424771 rad
      node: 0.5235987755982988 rad
      argument_of_perigee: 0 rad
      true_anomaly: 0 rad
  - name: orbit
    dynamics: leo
    end: 2026-03-04T00:01:09.185405809323682812 TDB
```

`propagate` writes the one-arc trajectory a script would otherwise write and flies it; `flight.trajectory` is that
trajectory. A document's epochs are in TDB, exact to the attosecond, so the file flies to the same bits. Values set
from Python are written in the internal units; a file keeps the units it was read with.

The start may also be six numbers alone, the position and the velocity about the dynamics' centre along ICRF's axes: a
flight's own state, a message's or an estimate's is flown on as it is,
`lo.propagate( uni, flight.state( t ), t, lo.DAY, mass=150.0 )`.

Universes, trajectories, orbits and every other object a document describes are copied by Python's `copy.copy` and
`copy.deepcopy` and go through `pickle`, so a study of many flights runs in `multiprocessing`'s processes: each gets
the universe and its orbit, and gives back what it wants of the flight (a flight itself is not pickled: its
trajectory and its universe are). The files are read and the models built once in each process.

The last region of the program plots the ground track from section 3's longitudes and latitudes, where matplotlib is
installed.

## 6. A timeline with burns

A trajectory is a timeline: control points (a state at an epoch), arcs in flight, impulses. This one coasts to the
first apogee, kicks 15 m/s along the track with the chemical thruster, drifts three hours, thrusts two hours along the
track with the Hall thruster and coasts an hour more
([`examples/scenario/orbit/burns.yaml`](../../examples/scenario/orbit/burns.yaml); its fields are in the
[reference](../reference/trajectory.md)):

<!-- example: examples/scenario/orbit/burns.yaml#timeline -->
```yaml
schema_version: 2
kind: trajectory
name: burns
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
  - name: coast
    dynamics: leo
    end: apogee
  - name: kick
    type: impulse
    thruster: chemical
    delta_v: 15 m/s
    law: along_track
  - name: drift
    dynamics: leo
    end: 3 h
  - name: raise
    dynamics: leo
    end: 2 h
    thrust:
      thruster: hall
      law: along_track
  - name: after
    dynamics: leo
    end: 1 h
```

<!-- example: examples/burns.py#fly -->
```python
# A trajectory is read with its universe, whose names it uses, and flown.
uni = lo.Universe.load(folder / "universe.yaml")
tra = Trajectory.load(folder / "burns.yaml", uni)
print(tra.check(uni), tra.timeline.names())
flight = tra.fly(uni)
print(flight)
for arc in flight.arcs:
    start, end = arc.start, arc.end
    print(f"{arc.name:6} {start.epoch.text()} to {end.epoch.text()}  {start.mass:.3f} to {end.mass:.3f} kg")
```

```
[] ['injection', 'coast', 'kick', 'drift', 'raise', 'after']
Flight('burns', 5 arcs, 2026-03-01T00:00:00 TDB to 2026-03-01T06:47:11.879093 TDB)
coast  2026-03-01T00:00:00.000 TDB to 2026-03-01T00:47:11.879 TDB  150.000 to 150.000 kg
kick   2026-03-01T00:47:11.879 TDB to 2026-03-01T00:47:11.879 TDB  150.000 to 149.211 kg
drift  2026-03-01T00:47:11.879 TDB to 2026-03-01T03:47:11.879 TDB  149.211 to 149.211 kg
raise  2026-03-01T03:47:11.879 TDB to 2026-03-01T05:47:11.879 TDB  149.211 to 149.174 kg
after  2026-03-01T05:47:11.879 TDB to 2026-03-01T06:47:11.879 TDB  149.174 to 149.174 kg
```

`Trajectory.load( path, universe )` reads the file with its universe, whose dynamics, thrusters and axes it names,
and reports all of the file's errors at once. `check` lists what is wrong with it in that universe (nothing here),
and `fly` flies it. The trajectory has the methods a universe has (`read`, `write`, `save`, `schema`, `copy`), and
its timeline's entries are found by name: `tra.timeline["kick"].delta_v`.

The flight's arcs are in the timeline's order, by number or by name; each has its two ends, a `FlightEnd` with the
`epoch`, the state `x` about the arc's centre in ICRF and the `mass`. An impulse is an arc of no duration.

<!-- example: examples/burns.py#mass -->
```python
# The mass before and after each burn: the impulse's by the rocket equation of its thruster, the finite burn's by its
# thruster's flow over the time it is on.
kick, burn = flight.arcs["kick"], flight.arcs["raise"]
chemical, hall = (uni.spacecraft["sat"].thrusters[name] for name in ("chemical", "hall"))
print(f"kick: {kick.start.mass - kick.end.mass:.4f} kg, raise: {burn.start.mass - burn.end.mass:.4f} kg")
print(kick.start.mass * (1.0 - math.exp(-15.0 / (G0 * chemical.specific_impulse.value))))
print(1e3 * hall.thrust.value / (G0 * hall.specific_impulse.value) * burn.on_time)
```

```
kick: 0.7891 kg, raise: 0.0367 kg
0.7890763515998156
0.03670978366720542
```

An impulse takes its mass by the rocket equation of its thruster, m ( 1 − exp( −Δv / ( g₀ Isp ) ) ); an arc under
thrust loses its thruster's flow F / ( g₀ Isp ) for as long as the engine is on (`on_time`).

<!-- example: examples/burns.py#along -->
```python
# Along the flight: the mass and the orbit's size every minute. An epoch at a burn is after it.
grid = lo.time.grid(flight.start.epoch, flight.end.epoch, step=60.0)
mass = flight.mass(grid)
a = flight.value("Earth.semi_major_axis", grid)
at = flight.mass(kick.end.epoch)
rise = a[-60:].mean() - a[:60].mean()
print(f"{mass[0]:.3f} to {mass[-1]:.3f} kg, {at:.3f} kg at the kick; the semi-major axis {rise:.1f} km larger")
```

```
150.000 to 149.174 kg, 149.211 kg at the kick; the semi-major axis 25.9 km larger
```

`flight.mass( epoch )` is the mass at one epoch or many. At an epoch where two arcs meet, the flight answers for the
later one: the mass and the state after the kick.

## 7. When a condition holds

<!-- example: examples/contacts.py#intervals -->
```python
# The times a condition holds are an interval set: here the Earth covers some of the Sun, and a station sees the
# spacecraft above its mask.
shadow = flight.intervals("Earth.penumbra <= 0 rad")
kiruna = flight.intervals("kiruna.above_mask >= 0 rad")
print(len(shadow), f"{shadow.total() / 3600.0:.2f} h", shadow)
print(len(kiruna), kiruna.durations().round() / 60.0)
```

```
15 7.35 h Intervals([('2026-03-01T00:32:52.702626 TDB', '2026-03-01T01:02:18.010281 TDB'), ('2026-03-01T02:07:25.846034 TDB', '2026-03-01T02:36:51.134366 TDB'), ('2026-03-01T03:41:58.978150 TDB', '2026-03-01T04:11:24.239522 TDB'), ('2026-03-01T05:16:32.019675 TDB', '2026-03-01T05:45:57.252478 TDB'), ... 15 in all])
10 [4.7        8.68333333 9.21666667 7.98333333 6.01666667 5.16666667
 6.56666667 8.45       9.25       7.98333333]
```

The flight here is a day of section 1's orbit. A condition is a function within a relation, as a constraint is
written: `>=`, `<=` or `in (MIN, MAX)`, the values with their units. `flight.intervals( condition )` gives the times
it holds: an `Intervals`, a set of epochs held as intervals in time order, each a pair of `Epoch`s. `len`, indexing
and iteration give the intervals, `durations()` their lengths in seconds and `total()` the sum.

The function is sampled at the integrator's steps and at most `step` apart (300 s by default), and each change is
refined to `tolerance` (a millisecond): a condition that holds for less than the step can be missed, so look for
short ones with a smaller step. `flight.crossings( "Earth.penumbra = 0 rad" )` gives the instants themselves, each
with its direction; a line that ends with `rising` or `falling` has those alone
(`"Earth.radial_velocity = 0 km/s rising"`: the perigees).

<!-- example: examples/contacts.py#algebra -->
```python
# Sets combine: in either, in both, in one and not the other. The contacts of any station, and those in sunlight.
perth = flight.intervals("perth.above_mask >= 0 rad")
seen = kiruna | perth
sunlit = flight.span - shadow
lit = seen & sunlit
print(f"in view {seen.total() / 60.0:.1f} min in {len(seen)} passes, {lit.total() / 60.0:.1f} min of them in sunlight")
print("passes of five minutes or more in sunlight:", len(lit.lasting(5 * lo.MINUTE)))
noon = t0 + 12 * lo.HOUR
print(noon in sunlit, sunlit.contains(lo.time.grid(t0, t0 + lo.DAY, step=lo.HOUR)).sum())
```

```
in view 101.2 min in 14 passes, 82.9 min of them in sunlight
passes of five minutes or more in sunlight: 10
False 17
```

Sets combine with `|` (in either), `&` (in both) and `-` (in the first and not the second), exactly, on the epochs
themselves. `flight.span` is the set of times the flight covers, so `flight.span - shadow` is when the condition does
not hold. `lasting( seconds )` keeps the intervals at least that long; `epoch in s` asks about one epoch and
`s.contains( epochs )` about many. A set is also made from pairs of epochs or their texts,
`Intervals( [( "2026-03-01T08:00:00 UTC", "2026-03-01T17:00:00 UTC" )] )`: a station's working hours, to combine
with its contacts.

## 8. Eclipses and contacts

<!-- example: examples/contacts.py#records -->
```python
# The two analyses that say more than when: each eclipse with its umbra and depth, each contact with what began and
# ended it and its highest elevation. Their times are interval sets again.
for e in events.eclipses(flight, ["Earth"])[:2]:
    entry, exit_ = e.entry.utc().text(), e.exit.utc().text()
    print(f"{entry} to {exit_}: {e.duration / 60.0:.1f} min, {e.umbra_duration / 60.0:.1f} min in the umbra")
passes = events.contacts(flight)
for c in passes[:3]:
    start, up = c.start.utc().text(), math.degrees(c.highest)
    print(f"{c.station:6} {start} for {c.duration / 60.0:.1f} min, at most {up:.1f} deg up")
print(events.intervals(passes) == seen)
```

```
2026-03-01T00:31:43.517 UTC to 2026-03-01T01:01:08.825 UTC: 29.4 min, 28.9 min in the umbra
2026-03-01T02:06:16.661 UTC to 2026-03-01T02:35:41.949 UTC: 29.4 min, 28.9 min in the umbra
kiruna 2026-03-01T00:26:54.924 UTC for 4.7 min, at most 8.1 deg up
kiruna 2026-03-01T01:59:44.364 UTC for 8.7 min, at most 30.2 deg up
kiruna 2026-03-01T03:33:23.912 UTC for 9.2 min, at most 65.9 deg up
True
```

`lunorbit.events` has the two analyses that say more than when. `events.eclipses( flight, occulters )` gives each
body's eclipses (one by its name, or several; the Earth's and the Moon's by default): the penumbra's contacts
(`entry`, `exit`), the umbra's, the `depth` (1 where total) and whether the flight starts or ends inside one.
`events.contacts( flight, stations )` gives the contacts of a station by its name, of several, or of every one of the
universe by default: the times the spacecraft is above the station's mask with no body in the way, each with what
began and ended it (the mask, a body, the flight's end) and the highest elevation. `events.intervals( records )` is
their times as an interval set again, several stations' contacts joined.

[The scenario documents' page](scenarios.md), section 11, has the same on a lunar orbit, with the Sun's geometry and
a station on the Moon.

## 9. Partials

<!-- example: examples/partials.py#stm -->
```python
# The partials of what a flight holds against what it was flown from, each side by its name: the end's state against
# the start's is the state transition matrix.
phi = flight.partials("end", to="start")
print(phi.shape, f"determinant {np.linalg.det(phi):.6f}")
# A start 10 m further along x: where the flight then ends, to first order.
moved = phi @ [0.01, 0.0, 0.0, 0.0, 0.0, 0.0]
print(f"the end moves by {np.linalg.norm(moved[:3]):.3f} km")
```

```
(6, 6) determinant 0.999997
the end moves by 0.639 km
```

`flight.partials( of, to )` gives the partials of what the flight holds (`of`) against what it was flown from (`to`),
both said by name, as an array with a row each of `of` and a column each of `to`. Here `of` is a point of the
trajectory, six rows: the position and the velocity there about the arc's centre along ICRF. A point is named as a
problem names one: a control point, an arc's `ARC.start` or `ARC.end`, or `start` and `end`, the flight's own ends.
And `to` is a control point, six columns: its state as a whole, whatever form its orbit is written in. The flight of
section 1 has one control point, `start`, so the end against it is the state transition matrix. The flight is the
one of `propagate( uni, orbit, t0, 6 * lo.HOUR, mass=150.0 )`; nothing was asked of it when it was flown. Asked for
partials, a flight flies its trajectory again with them, to the same bits, and keeps that flight for the next call
with the same names.

<!-- example: examples/partials.py#parameter -->
```python
# Against a parameter of the dynamics, the start's epoch and its mass: a column each, in the order asked.
by = flight.partials("end", to=["Cd", "start.epoch", "start.mass"])
print(by.shape)
print(f"a Cd of 2.3 for 2.2: the end {1e3 * 0.1 * np.linalg.norm(by[:3, 0]):.1f} m away")
print(f"a start a second later: the end {np.linalg.norm(by[:3, 1]):.3f} km away")
```

```
(6, 3)
a Cd of 2.3 for 2.2: the end 8.5 m away
a start a second later: the end 7.611 km away
```

A column is also a parameter of the dynamics, by its name (`DYNAMICS.Cd` where two dynamics of the universe have one
of the name); a control point's epoch [s] and mass [kg], `POINT.epoch` and `POINT.mass`; and any value of the
documents by its path, as `flight.trajectory.variables( uni )` writes the free ones. A value need not be free in
the document: the partials are the same either way. The values are in the internal units, as everything on this
page.

<!-- example: examples/partials.py#functions -->
```python
# The partials of a function at a point of the trajectory, and of the state at epochs along the flight.
size = flight.partials("Earth.semi_major_axis @ orbit.end", to=["start", "Cd"])
grid = lo.time.grid(t0, t0 + 6 * lo.HOUR, step=600.0)
along = flight.partials(grid, to="Cd")  # an epoch, a component, a column
print(size.shape, along.shape)
print(f"in six hours the orbit is {-1e3 * size[0, 6]:.2f} m smaller for each unit of Cd")
print(f"and the spacecraft {np.linalg.norm(along[-1, :3, 0]):.3f} km further along")
```

```
(1, 7) (37, 6, 1)
in six hours the orbit is 4.57 m smaller for each unit of Cd
and the spacecraft 0.085 km further along
```

A row is also a function at a point, written as `flight.value` takes one without an epoch (`FUNCTION @ POINT`); a
list of points and functions gives their rows one after another. An epoch in `of`'s place gives the six rows of the
state at that epoch, the epoch held, and many epochs an array of n x 6 x columns: here the drag's effect along the
flight.

<!-- example: examples/partials.py#timeline -->
```python
# On a timeline every control point and every value of the documents has a name, free or fixed there: what the
# burns' sizes do to the last orbit and to the mass left.
tra = Trajectory.load(folder / "burns.yaml", uni)
burns = tra.fly(uni)
to = ["timeline.kick.delta_v", "timeline.raise.end", "spacecraft.sat.thrusters.hall.thrust"]
last = burns.partials(["Earth.semi_major_axis @ after.end", "mass @ after.end"], to=to)
print(last.shape)
metres, grams = 1e3 * last[0], -1e3 * last[1]
print(f"1 m/s more at the kick: the orbit {1e-3 * metres[0]:.0f} m larger for {1e-3 * grams[0]:.1f} g")
print(f"a minute more under the Hall thruster: {60.0 * metres[1]:.1f} m larger for {60.0 * grams[1]:.2f} g")
```

```
(2, 3)
1 m/s more at the kick: the orbit 1756 m larger for 52.5 g
a minute more under the Hall thruster: 536.1 m larger for 0.31 g
```

On [section 6's timeline](../../examples/scenario/orbit/burns.yaml) the kick's size, the Hall burn's duration and
the thruster's thrust are fixed values of the documents; each has a column by its path all the same. With them a
script sizes a correction or builds a covariance without a second flight. A solve's own partials, by the free values
alone, are the flight's with `fly( ..., partials=True )`, as before.
