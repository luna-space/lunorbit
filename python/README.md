# lunorbit

Flight dynamics for Python: epochs and time scales, a universe of bodies, axes, stations and dynamics, orbits flown
with their partials, events as sets of intervals, problems solved on trajectories, orbit determination from
navigation fixes and ground stations' tracking, orbit products, and low-thrust transfer design. The engine is C++;
what you write is Python and YAML documents, or nothing but documents and the command line.

```bash
pip install lunorbit
```

Linux on x86-64 (glibc 2.34 or later), CPython 3.12 or later; NumPy is the one dependency. The wheel is built with
CUDA 13 and runs on the host where the machine has no NVIDIA GPU (the guide's
[Getting started](https://github.com/luna-space/lunorbit/blob/main/docs/guide/getting-started.md) has the details).

## A first flight

A universe, an orbit at an epoch, and for how long:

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

A flight does not change; it is asked what is wanted of it, at one epoch or at many:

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

With the public data files (`lunorbit-data fetch data`: ephemerides, the Earth's orientation, a gravity field) the
same orbit flies in the Earth's field with the Sun and the Moon, is sampled along the axes that turn with the Earth,
and says when it is in sunlight:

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

## What is in it

| Module | Holds | Guide |
|---|---|---|
| `lunorbit` | The few names every script uses: `Epoch`, `DAY`, `HOUR`, `MINUTE`, `Universe`, `Trajectory`, `Problem`, `propagate`, `solve`, `quantity` | [Getting started](https://github.com/luna-space/lunorbit/blob/main/docs/guide/getting-started.md) |
| `lunorbit.time` | Epochs in UTC, TAI, TT, TDB and GPS time, grids of epochs | [Time](https://github.com/luna-space/lunorbit/blob/main/docs/guide/time.md) |
| `lunorbit.universe` | The universe and its parts; where bodies and stations are; rotations between axes | [The universe](https://github.com/luna-space/lunorbit/blob/main/docs/guide/universe.md) |
| `lunorbit.trajectory` | The timeline of arcs and burns, its flight, the flight's states, functions and partials | [Flights](https://github.com/luna-space/lunorbit/blob/main/docs/guide/flights.md) |
| `lunorbit.events` | Interval sets and their algebra, eclipses, station contacts | [Flights](https://github.com/luna-space/lunorbit/blob/main/docs/guide/flights.md) |
| `lunorbit.orbits` | States and elements, their conversions, Lambert's problem, a porkchop table | [Orbits](https://github.com/luna-space/lunorbit/blob/main/docs/guide/orbits.md) |
| `lunorbit.problem` | Free values, constraints, an objective, the solve, scans | [Problems](https://github.com/luna-space/lunorbit/blob/main/docs/guide/problems.md), [Scenario documents](https://github.com/luna-space/lunorbit/blob/main/docs/guide/scenarios.md) |
| `lunorbit.od` | Orbit determination from navigation fixes and ground stations' tracking, the prediction, the run files | [Orbit determination in Python](https://github.com/luna-space/lunorbit/blob/main/docs/guide/od.md), [Orbits from ground stations](https://github.com/luna-space/lunorbit/blob/main/docs/guide/tracking.md) |
| `lunorbit.products` | Orbit files (CCSDS OEM), passes and pointing, TLEs | [Orbit files, passes and TLEs](https://github.com/luna-space/lunorbit/blob/main/docs/guide/products.md) |
| `lunorbit.plan` | The manoeuvre planner | [The manoeuvre planner](https://github.com/luna-space/lunorbit/blob/main/docs/guide/planning.md) |
| `lunorbit.transfer` | Low-thrust transfer design on averaged dynamics, its law flown and solved again | [Low-thrust transfers](https://github.com/luna-space/lunorbit/blob/main/docs/guide/transfers.md) |
| `lunorbit.three_body`, `lunorbit.manifolds` | The circular restricted three-body problem: periodic orbits, families, manifolds | [The three-body problem](https://github.com/luna-space/lunorbit/blob/main/docs/guide/three-body.md) |
| `lunorbit.config` | The documents' tables and schemas; tables of your own | [The reference](https://github.com/luna-space/lunorbit/blob/main/docs/reference/README.md) |
| `lunorbit.data` | The public data files, fetched from their publishers | [Getting started](https://github.com/luna-space/lunorbit/blob/main/docs/guide/getting-started.md) |
| `lunorbit.model` | The engine's model under a universe's dynamics | [The engine's model in Python](https://github.com/luna-space/lunorbit/blob/main/docs/guide/python.md) |

The commands `lunorbit-od`, `lunorbit-plan`, `lunorbit-passes`, `lunorbit-tle`, `lunorbit-events` and
`lunorbit-ephemeris` run the same from files, and `lunorbit-data` fetches the data:
[The commands](https://github.com/luna-space/lunorbit/blob/main/docs/guide/commands.md). Coming from GODOT-1:
[where things are](https://github.com/luna-space/lunorbit/blob/main/docs/guide/coming-from-godot1.md).

## Conventions

- Values are floats and NumPy arrays in km, s, kg and rad, a row an epoch where many are asked. Text with units is
  read where a document or `lunorbit.quantity` takes it.
- Everything described has a document: it reads from YAML text or a file and writes itself back, and a wrong
  document's errors come all at once, each at its key.
- Errors are `lunorbit.Error`, or Python's `ValueError` and `TypeError` for a wrong argument.
- A wheel with CUDA says so (`lunorbit.cuda`) and lists the devices it finds (`lunorbit.cuda_devices()`).

How the module and the wheels are built is in
[BUILDING.md](https://github.com/luna-space/lunorbit/blob/main/python/BUILDING.md).
