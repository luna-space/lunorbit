# Getting started

lunorbit is a flight dynamics library used from Python: epochs and time scales, a universe of bodies, axes, stations
and dynamics, orbits flown with their partials, events as sets of intervals, problems solved on trajectories, orbit
determination from navigation fixes, orbit products, and low-thrust transfer design. This page installs it, flies a
first orbit twice (in a universe that needs no file, then in one with the Earth's gravity field, the Sun and the
Moon) and says where everything else is.

## Install

The wheel is for Linux on x86-64 with glibc 2.34 or later (Ubuntu 22.04, Debian 12, RHEL 9 and later) and
CPython 3.12 or later:

```bash
pip install lunorbit
python -c "import lunorbit; print(lunorbit.__version__)"
```

It needs NumPy and nothing else. It is built with CUDA 13: on a machine with an NVIDIA GPU (a driver for CUDA 13,
580 or later, and a device of compute capability 7.5, Turing, or later) the transfer design can run on the device,
and `lunorbit.cuda_devices()` lists the devices it finds. On any other machine the list is empty and everything
runs on the host.

## A first flight

Three things make a flight: a **universe** (the bodies, and the dynamics an orbit is flown in), an **orbit**
at an **epoch**, and for how long. The first universe is written in the script, the Earth's constants in it, so
nothing has to be downloaded:

<!-- example: examples/first.py#universe -->
```python
# A universe: the bodies, and the dynamics an orbit is flown in. This one needs no file: the Earth's constants are
# written in it.
uni = lo.Universe.read(
    """
schema_version: 1
kind: universe
name: first
bodies:
  - name: Earth
    gm: 398600.4418 km^3/s^2
    radius: 6378.137 km
    j2: 1.0826267e-3
dynamics:
  - name: j2
    center: Earth
    forces:
      - type: point_mass
        body: Earth
      - type: zonal_j2
        body: Earth
"""
)
```

A universe is a document: `lo.Universe.read` takes its text and `lo.Universe.load` its file, and every key is in
the [reference](../reference/universe.md). Values carry their units as text; what Python sees is in km, s, kg and rad.

<!-- example: examples/first.py#flight -->
```python
# An orbit by its elements (km and rad), an epoch, and for how long: the flight.
orbit = KeplerianOrbit(
    center="Earth", frame="icrf", semi_major_axis=7000.0, eccentricity=0.001, inclination=math.radians(98.0),
    node=0.0, argument_of_perigee=0.0, true_anomaly=0.0,
)  # fmt: skip
t0 = lo.Epoch("2026-03-01T12:00:00 UTC")
flight = lo.propagate(uni, orbit, t0, 2 * lo.DAY)
print(flight)
```

An epoch is made from text with its scale (UTC here; the flight says its span in TDB, the scale the dynamics run
in) and seconds are added to it: `lo.DAY`, `lo.HOUR` and `lo.MINUTE` are numbers of seconds. `lo.propagate` flies
one arc and gives a flight, which does not change afterwards and is asked whatever is wanted of it:

<!-- example: examples/first.py#ask -->
```python
# What a flight is asked: its state at an epoch or at many (km and km/s, a row an epoch), and any function of its
# state by name.
print(flight.state(t0 + 6 * lo.HOUR, center="Earth"))
grid = lo.time.grid(t0, t0 + 2 * lo.DAY, step=60.0)
states = flight.state(grid, center="Earth")
node = np.unwrap(flight.value("Earth.node(icrf)", grid))
print(f"{states.shape[0]} states; the node moves by {np.degrees(node[-1] - node[0]) / 2:.3f} deg a day")
```

`center=` is always said: a state is about a body, along axes (`axes="icrf"` unless another is named). A function of
the state is `BODY.name` or `BODY.name(axes)`: the same names a problem's constraints use, listed in the
[problem's reference](../reference/problem.md). The node moves by about a degree a day: with J2 alone this orbit is
close to Sun-synchronous.

## The public data, and the same orbit in a real universe

A universe names its files: ephemerides, constants, the Earth's orientation, a gravity field. The public ones are
fetched from their publishers (JPL's NAIF, the IERS, GFZ's ICGEM) into a directory you name, about 40 MB for the
Earth's set:

```bash
lunorbit-data fetch data          # or, in Python: lunorbit.data.fetch( "data" )
lunorbit-data list                # the catalogue: every file, its set, what it is and whose
```

A file that is there with its checksum is not fetched again; the Earth orientation parameters, which the IERS
updates daily, are fetched again when they are older than a week. Where a publisher does not answer, a second address
of the same file is tried where there is one, the other files are fetched, and the error names what is missing: the
same command later fetches that alone. Nothing is read from the environment: a universe
names its files relative to itself. Save this beside the `data` directory as `earth.yaml`:

<!-- example: examples/scenario/first/earth.yaml#universe -->
```yaml
schema_version: 1
kind: universe
name: earth
constants:
  - data/gm_de440.tpc
  - data/pck00011.tpc
ephemerides:
  - data/de440s.bsp
earth_orientation:
  precession_nutation:
    - data/tab5.2a.txt
    - data/tab5.2b.txt
    - data/tab5.2d.txt
  eop: data/finals2000A.all
bodies:
  - name: Earth
  - name: Moon
  - name: Sun
axes:
  - name: equator
    type: equator
    body: Earth
  - name: itrf
    type: body_fixed
    body: Earth
dynamics:
  - name: leo
    center: Earth
    span:
      start: 2026-02-27T00:00:00 TDB
      end: 2026-03-08T00:00:00 TDB
    forces:
      - type: point_mass
        body: Earth
      - type: spherical_harmonics
        body: Earth
        field: data/EIGEN-5C.gfc
        degree: 8
        order: 8
      - type: third_body
        body: Moon
      - type: third_body
        body: Sun
```

A dynamics that reads the Earth's orientation has a `span`, the dates it is good for: the orientation is read for
those alone. Keep it about the dates you fly: a gravity field with yearly rates is taken at the span's start, unless
it is given an `epoch` of its own ([The universe](universe.md)). The bodies' constants are the kernels': their
gravitational parameters, and the radii heights are measured from. The same orbit in it:

<!-- example: examples/first.py#earth -->
```python
# The same orbit in a universe of the public data files: the Earth's field to degree 8, the Sun and the Moon; axes
# that turn with the Earth, and the Sun's light.
earth = lo.Universe.load("earth.yaml")
flight = lo.propagate(earth, orbit, t0, 2 * lo.DAY)
height = flight.value("Earth.height(itrf)", grid)
sunlit = flight.span - flight.intervals("Earth.penumbra <= 0 rad")
print(f"{height.min():.1f} to {height.max():.1f} km above the ellipsoid")
print(f"in full sunlight {sunlit.total() / flight.span.total():.0%} of the time, in {len(sunlit)} intervals")
```

`flight.intervals` gives the times a condition holds as a set of intervals, and sets combine (`|`, `&`, `-`):
here the flight's span without the times the Earth covers any of the Sun.

## Where to go next

| To | Read |
|---|---|
| work with epochs, scales and grids | [Time](time.md) |
| build a universe and ask it where bodies and stations are | [The universe](universe.md) |
| fly orbits and trajectories with burns, take partials, find eclipses and contacts | [Flights](flights.md) |
| convert states and elements, solve Lambert's problem | [Orbits](orbits.md) |
| solve for a burn or a whole transfer | [Problems](problems.md), [Scenario documents](scenarios.md) |
| determine an orbit from navigation fixes | [Orbit determination in Python](od.md) |
| write orbit files, find passes, fit a TLE | [Orbit files, passes and TLEs](products.md) |
| design a low-thrust transfer | [Low-thrust transfers](transfers.md) |
| run the same from files, without Python | [The commands](commands.md) |
| find what you know from GODOT-1 | [Coming from GODOT-1](coming-from-godot1.md) |
