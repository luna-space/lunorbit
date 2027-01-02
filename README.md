# lunorbit

Flight dynamics for Python, by Luna Space: a universe of bodies, axes, stations and dynamics; orbits flown in it with
their partials; events as sets of intervals; problems solved on trajectories; orbit determination from navigation
fixes; orbit products; low-thrust transfer design. The engine is C++26. What you write is Python and YAML documents,
or nothing but documents and the command line.

- **Time.** Epochs held exactly in UTC, TAI, TT, TDB and GPS time, read from and written as text, with grids of
  epochs and the conversions between the scales.
- **The universe.** Bodies on JPL's ephemerides (SPK files), gravity fields in spherical harmonics, the Earth's
  orientation by the IAU 2006/2000A model with the IERS's parameters, the Moon's principal-axes and mean-Earth frames,
  axes fixed to a body, to its equator or turning with two bodies, ground stations with their masks. Where a body or
  a station is about another, along any axes, at one epoch or at many.
- **Dynamics.** Point masses and third bodies, gravity fields, solid tides (IERS 2010), drag in an exponential
  atmosphere or NRLMSISE-00 with space weather, solar radiation pressure with conical shadows, empirical
  accelerations, thrust; the circular restricted three-body problem and the bicircular model.
- **Flights.** A trajectory of arcs, impulses and finite burns, flown by DOP853 with dense output. A flight is asked
  for its state, or for any function of its state by name, at one epoch or at many, and for its partials to the
  start, to a parameter or to an epoch: forward-mode automatic differentiation in a second pass over the first one's
  steps, on threads.
- **Events.** When a condition holds, as a set of intervals with its algebra: eclipses, a station's contacts,
  crossings, anything a flight's functions say.
- **Problems.** Free values with bounds and scales, constraints at points and along arcs, an objective; solved by
  [LUNOPT](https://github.com/luna-space/lunopt)'s sparse SQP on the flights' exact first derivatives. Scans over a
  value; Lambert's problem and porkchop tables; periodic orbits of the three-body problem, their families and
  manifolds.
- **Orbit determination.** Batch least squares in square-root information form on GNSS navigation fixes and ground
  stations' ranges, range rates, angles and laser ranges, with drag and empirical accelerations per segment,
  impulsive manoeuvres, finite burns and the stations' biases estimated; the prediction with its covariance.
- **Products.** Orbit files (CCSDS OEM, with covariance), a state as an OPM, a station's passes and pointing with
  the Doppler shift, a TLE or OMM fitted to an orbit (SGP4), orbit events.
- **Low-thrust transfers.** Averaged dynamics under a costate law, transcribed by collocation with exact Hessians:
  coasts, eclipses, path constraints, the attitude along the transfer; the law flown and solved again in the full
  dynamics. On a GPU with the CUDA wheels.
- **Documents.** Everything described reads from YAML text or a file and writes itself back, with units in the
  values; a wrong document's errors come all at once, each at its key; JSON Schemas for editors.

## Install

```bash
pip install lunorbit
```

Linux on x86-64 (glibc 2.34 or later: Ubuntu 22.04, Debian 12, RHEL 9 and later), CPython 3.12 or later; NumPy is
the one dependency. [Getting started](docs/guide/getting-started.md) has the details, the public data files
(`lunorbit-data fetch data`: ephemerides, the Earth's orientation, a gravity field) and what the wheel does with a
GPU.

## A first flight

A universe, an orbit at an epoch, and for how long (`import lunorbit as lo`, with `math`, NumPy as `np` and
`KeplerianOrbit` from `lunorbit.orbits`):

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

The program is [`examples/first.py`](examples/first.py), run with the tests; it goes on to the same orbit in the
Earth's gravity field with the Sun and the Moon, sampled along the axes that turn with the Earth.

## Documentation

- [The guide](docs/guide/README.md): short pages by task, each walking through a program of
  [`examples/`](examples/) that the tests run, so the code on the pages runs.
- [Coming from GODOT-1](docs/guide/coming-from-godot1.md): where each thing a GODOT-1 user does is here, what is
  different on purpose, and what is not here.
- [Models and methods](docs/methods/README.md): the equations behind the results, with their sources, their accuracy
  and their limits.
- [The reference](docs/reference/README.md): every document's fields, made from the tables the reader uses.
- [The commands](docs/guide/commands.md): `lunorbit-od`, `lunorbit-plan`, `lunorbit-passes`, `lunorbit-tle`,
  `lunorbit-events` and `lunorbit-ephemeris` run from files; `lunorbit-data` fetches the public data.
- [`CHANGELOG.md`](CHANGELOG.md): what each release changed.

## Building from source

Nothing here is needed to use the wheel. The build needs CMake 3.30 or later, Ninja and GCC 16 (found in
`$LUNORBIT_GCC_ROOT/bin`, in `~/opt/gcc-16.2/bin`, or as `g++-16` on the path); Clang 22 for the second compiler, the
sanitizers and clang-tidy; optionally CUDA, and an ARM64 cross compiler with QEMU for the on-board profile. The other
dependencies are fetched by CMake at pinned versions with their checksums, or carried in `third_party/`
([`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md)); configuring with the tests on also downloads the public data
files they read (a JPL ephemeris among them) into `oracle/cache/`.

```bash
cmake --preset release && cmake --build --preset release && ctest --preset release
tools/check.sh          # the quick gate: the gate preset built and tested, clang-format, clang-tidy, the layering
tools/check.sh full     # every gate preset: gate release asan tsan cuda onboard-aarch64
```

| Preset | What it is |
|---|---|
| `release` | GCC 16, optimised, with the transfer design; the wheels are built this way |
| `gate` | GCC 16 at `-O2` with assertions and the hardened standard library: the quick gate's build and tests |
| `gcc`, `clang` | GCC 16 and Clang 22, debug: for a debugger |
| `asan`, `tsan` | AddressSanitizer with UBSan (Clang), ThreadSanitizer (GCC) |
| `cuda` | GCC 16 with nvcc: the device's code and its tests |
| `onboard-aarch64` | The on-board profile cross-built for ARM64, its tests under QEMU |

The Python module is built where `.venv-python` in the source directory is a Python environment with nanobind and
NumPy; [`python/BUILDING.md`](python/BUILDING.md) has that and how the wheels are made. The engine's components are
in `src/lunorbit-<component>/`, in layer order; the model code that also runs on a GPU and on board is a C++23
subset without exceptions, heap or virtual functions, compiled on its own for each target
(`tools/check_layering.py`). The numerical code is tested against references made independently of it, with SciPy,
SPICE, ERFA, mpmath and published results: their generators and data are in [`oracle/`](oracle/README.md).

## Status

lunorbit's interface is Python and the command line. Until 1.0.0 a release may change a public name (the list is
[`python/public_api.yaml`](python/public_api.yaml)), and [`CHANGELOG.md`](CHANGELOG.md) says what each release
changed; from 1.0.0 on a name leaves only through a release that warns first. The C++ headers are the engine's own
and may change with any release.

The wheel is for Linux on x86-64 and is built with CUDA 13. On a machine with an NVIDIA GPU (a driver for CUDA 13,
580 or later, and a device of compute capability 7.5, Turing, or later) the partials and the transfer design can
run on the device; on a GPU without full double-precision throughput they are correct and not faster. On any other
machine everything runs on the host.

## Roadmap

What is planned, without dates:

- Orbit determination from raw GNSS observations (code, then carrier phase), and the measurement types range,
  Doppler and inter-satellite links.
- The receiver antenna's place through an attitude profile, shared with attitude-dependent drag and radiation
  pressure areas.
- In problems: expressions, and functions registered from Python with their derivatives.
- In the transfer design: the power along the transfer, a frozen eccentricity as a target, boundaries in time and
  the phasing within a constellation.
- On board: a sequential filter on navigation fixes and guidance for electric orbit raising, from the same model
  code within the on-board stack budget.
- The engine's specifications and design records, published one by one.

## Licence

[MPL-2.0](LICENSE), © Luna Space Ltd. The third parties' code and data, with their terms, are in
[`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md). [`CONTRIBUTING.md`](CONTRIBUTING.md) says how to report a
problem and what a contribution needs; [`SECURITY.md`](SECURITY.md) how to report a vulnerability.
