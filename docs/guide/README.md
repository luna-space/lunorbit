# lunorbit user guide

Short, example-driven pages. Each walks through one program in [`examples/`](../../examples/). The programs are
run with the tests, and `tools/check_docs.py` checks that the code on these pages is copied from them exactly, so
the code here runs.

lunorbit is used from **Python** and from **the command line**: that is its interface, and the first three parts
below. The engine underneath is C++; its pages are the last part, for those who build it or work inside it.
Before 1.0.0 a release may change a name; [`CHANGELOG.md`](../../CHANGELOG.md) says what each release changed.

## Start here

| Page | What you learn |
|---|---|
| [Getting started](getting-started.md) | The wheel installed, a first orbit flown in a universe that needs no file, the public data fetched, the same orbit with the Earth's gravity field, the Sun and the Moon |
| [Coming from GODOT-1](coming-from-godot1.md) | Where each thing a GODOT-1 user does is here, what is different on purpose, what is not here |

## By task

| To | Page | Its program |
|---|---|---|
| make epochs from text in each scale, add seconds, take differences, make a grid, convert | [Time](time.md) | `time.py` |
| read a universe from a file; ask where a body or a station is about another, along any axes, at one epoch or a thousand; rotate between axes | [The universe](universe.md) | `universe.py` |
| turn a state into Keplerian, equinoctial or circular elements and back; periods, apsides, J2's rates, mean elements | [Orbits](orbits.md), sections 1 to 4 | `elements.py` |
| fly an orbit from its elements with a gravity field and drag, sample it in the Earth-fixed axes, plot its ground track | [Flights](flights.md), sections 1 to 5 | `orbit.py` |
| fly a timeline with an impulse and a finite burn, and read the mass before and after | [Flights](flights.md), section 6 | `burns.py` |
| find when a condition holds, eclipses and a station's contacts as interval sets, and combine them | [Flights](flights.md), sections 7 and 8 | `contacts.py` |
| take partials: to the start, to a parameter, to the start's epoch | [Flights](flights.md), section 9 | `partials.py` |
| solve for a burn so that the orbit reaches a target | [Problems](problems.md) | `targeting.py` |
| solve Lambert's problem over a grid of dates: a porkchop table | [Orbits](orbits.md), sections 5 and 6 | `porkchop.py` |
| determine an orbit from navigation fixes, read its residuals and covariance, predict it | [Orbit determination in Python](od.md) | `orbit_determination.py` |
| determine an orbit from stations' ranges, Doppler and angles, with a station's bias | [Orbits from ground stations](tracking.md) | `station_tracking.py` |
| determine an orbit to centimetres from laser ranges, a laser ranging file read | [Orbits from ground stations](tracking.md), section 7 | `laser_ranging.py` |
| determine an orbit about the Moon from the Earth's stations | [Orbits from ground stations](tracking.md), section 8 | `lunar_tracking.py` |
| write an orbit file, find a station's passes, fit a TLE | [Orbit files, passes and TLEs](products.md) | `products.py` |
| plan the burns that keep a height, turn a plane or meet a phase | [The manoeuvre planner](planning.md) | `planning.py` |
| write a first guess by a tool of your own, solve it at many departures, turn its impulses into burns | [First guesses, scans and finite burns](guesses.md) | `scenario_guess.py` |
| find a periodic orbit of the three-body problem, its family and its manifolds | [The three-body problem](three-body.md) | `scenario_cr3bp.py`, `scenario_periodic_orbits.py`, `scenario_manifolds.py` |
| fly a halo orbit in the ephemerides, a transfer to the Moon, an orbit about it with its eclipses and contacts | [About the Moon](moon.md) | `scenario_moon.py`, `scenario_transfer.py`, `scenario_eclipses.py` |
| design a low-thrust transfer and fly its law | [Low-thrust transfers](transfers.md) | `transfer.py` |

## Documents and commands

| Page | What you learn |
|---|---|
| [Scenario documents](scenarios.md) | A universe, a trajectory of arcs and a problem in YAML: free values with bounds and scales, constraints at points and along arcs, stations, another centre; solved from Python |
| [The commands](commands.md) | The wheel's seven commands: a run from its file, what it writes, how it fails; the public data fetched |
| [The Python interface](../api/README.md) | Every public name, by module |
| [The reference](../reference/README.md) | Every document's fields (universe, trajectory, problem, scenario, model, the runs' and the products' descriptions), made from the same tables the reader uses |

The equations behind all of it, their sources and their limits are in [Models and methods](../methods/README.md), and
every program of the guide is listed in [The example programs](examples.md).

## Inside the engine

For those who build lunorbit or work in its C++. None of this is needed to use the wheel.

| Page | What you learn |
|---|---|
| [The engine's model in Python](python.md) | `lunorbit.model`, the layer under a universe's dynamics: model descriptions and files, building, propagation with dense output, derivatives and segments |
| [Automatic differentiation](autodiff.md) | Derivatives, gradients and Jacobians of your code in one call (`lunorbit::ad`), and the dual numbers underneath |
| [Integration and orbit propagation](propagation.md) | Solve an ODE in one call (`lunorbit::integrate`); propagate an orbit with the Moon and Sun, get the state transition matrix and parameter derivatives, stop at events, find events afterwards, write your own dynamics |
| [Orbit determination](orbit-determination.md) | Fit an orbit to GNSS navigation fixes in C++: fixes from SP3 files or simulated, the initial state, batch least squares with drag and empirical accelerations, outlier editing, the result against the truth |
| [The bindings and the wheels](../../python/BUILDING.md) | How the Python module is built and tested, and how the wheels are made |

### Build and run the C++ examples

```
cmake --preset release
cmake --build --preset release
build/release/examples/example_autodiff
build/release/examples/example_propagation oracle/cache/de432s.bsp examples/earth_orbit.yaml examples/leo_drag.yaml \
    examples/leo_srp.yaml
build/release/examples/example_orbit_determination examples/leo_drag.yaml
```

Configuring with tests enabled (the default) downloads the JPL ephemeris
`de432s.bsp` into `oracle/cache/`.

### Using lunorbit in your own C++ program

lunorbit is header-only, except for the YAML reader. Link your target to the
component you use:

| Target | Headers | Content |
|---|---|---|
| `lunorbit::math` | `lunorbit/math/...` | scalar types, dual numbers, small vectors and matrices (Eigen) |
| `lunorbit::time_frames` | `lunorbit/time_frames/...` | exact epochs and time scales, JPL ephemerides (SPK) |
| `lunorbit::dynamics` | `lunorbit/dynamics/...` | force models, models built from descriptions, the DOP853 integrator, events |
| `lunorbit::config` | `lunorbit/host/config/...` | configuration files: YAML reading and writing, units, JSON Schema (a compiled library; needed for model files) |
| `lunorbit::estimation` | `lunorbit/estimation/...` | orbit determination from GNSS fixes: fixes, the simulator, batch least squares |

Headers under `.../host/` are host only (they may allocate or throw). All other
headers also compile for the GPU and on board. For printing with `std::format`,
include `lunorbit/math/host/format.hpp` (vectors, matrices, dual numbers),
`lunorbit/time_frames/host/format.hpp` (epochs, durations, time scales) and
`lunorbit/dynamics/host/format.hpp` (integration errors).

### Background

The pages explain how to use the code. The reasoning behind it and the
equations are in design documents of their own, which the code's comments cite
by number ("spec 0004", "ADR-0028"). They are not public yet; the pages do not
need them.
