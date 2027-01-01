# About the Moon

The Moon's frames and a halo orbit in the ephemerides, transfers from the Earth, and an orbit's eclipses and contacts
on one day: [scenario documents](scenarios.md) about the Moon.

## 1. The Moon's frames, and a halo orbit in the ephemerides

The Moon's body-fixed axes come from two NAIF files: DE440's lunar orientation, a binary PCK file of the principal axes
(PA), among the universe's `orientations`, and the frame kernel among its `constants`, which fixes the mean Earth /
polar axis frame (ME, the maps' frame) in PA. Axes on the Moon name their `model`: `pa`, `me`, or `iau` (the IAU's
rotation model from a text PCK, within about 150 m of ME on the surface). The Moon's gravity field turns with its axes
too: a `spherical_harmonics` term about the Moon names its `model`, `pa` for GL1800F, GRAIL's field (a PDS table, read
as ICGEM's files are). GL1800F's whole table is 198 MB (`jggrx_1800f_sha.tab` on NASA's PDS Geosciences node, degree and
order 1 800); a universe names the file, or its first records to the degree flown, as the tests' copy is (its first 2
476 844 bytes, to degree 200, which CMake downloads into `oracle/cache` beside EIGEN-5C). Its degree-2 and degree-3
coefficients hold no permanent tide (its label), and lunorbit has no lunar tide. This universe is the Earth, the Moon
and the Sun from DE440s, about the Moon, with GL1800F to degree and order 8, the Moon's ME axes and a station near its
south pole:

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

NAIF's `pck00011.tpc` among the constants gives the bodies' radii (`BODYnnn_RADII`; the Moon's shape here is its own),
which section 3's shadows and a place over a body without a `shape` read. In the Moon's axes a state, elements, an event
or a station are written as about the Earth: `frame: moon_me` on a Cartesian or Keplerian state,
`Moon.latitude(moon_me)` as a function, a station with `body: Moon` and `axes: moon_me` (its place geodetic on the
Moon's shape). The Moon's equator, an inclination's reference, is axes of `type: equator` with the same `model`, of date
or fixed at an `epoch`.

`lunorbit.three_body.to_ephemeris` takes a periodic orbit of [the circular problem](three-body.md) into such a universe.
It places the orbit's state at a few places a revolution in the axes that turn with the Earth and the Moon of the
moment, scaled by their distance and its rates there (`Universe.state`, a body's state about another at an epoch, in
ICRF or along the `axes=` named: the [universe's page](universe.md)), puts a control point at each with an arc from it,
and solves the arcs to meet the next control point. `ephemeris_draft`, with the same arguments, stops before the solve:
its draft writes the trajectory and the problem as files to review ([first guesses](guesses.md)). Here the 9:2
near-rectilinear halo orbit (NRHO), ten revolutions from an apolune on 2026-01-05:

<!-- example: examples/scenario_moon.py#nrho -->
```python
# The 9:2 southern NRHO in the circular problem: its apolune from its data sheet (JPL's units), the period held at 2/9
# of the synodic month. Then ten revolutions in the ephemerides from an apolune on 2026-01-05, four patches a revolution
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

## 2. Transfers to the Moon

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

`patched_conic` is the textbook's direct transfer to a body on a circle (here the Moon in [the circular
problem](three-body.md)): a tangential burn on the departure's circle, a conic about the Earth to the Moon's sphere of
influence, a hyperbola about the Moon to its periapsis. It gives the departure's place and speed, the time of flight,
the arrival's v∞ and the burn there; by default the slowest transfer it reaches, which costs the least at the departure,
or a given time of flight (it says which times it reaches):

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
moves its arrival burn by about 25 m/s and its time of flight by a few hours, its departure burn by less than 1 m/s. In
de Almeida Jr et al.'s CR3BP (2021) it finds their optimum, 3 946.92 m/s (3 134.59 + 812.32) against the published 3
946.93, its two burns tangential though nothing asks them to be, and their clockwise arrival's 3 952.00 m/s against 3
952.01, in about a second each. `transfer_draft` gives the guess as files to review before the solve ([first
guesses](guesses.md)).

## 3. Eclipses, the Sun and the stations' contacts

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
