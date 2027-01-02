# The example programs

Every page of the guide quotes a program of [`examples/`](../../examples/), which the tests run. Each starts on its
own, from a checkout: those that need data files take the folder that holds them as their first argument (the head of
each file says how it is run).

## First steps

| Program | What it does | The guide's page |
|---|---|---|
| [`first.py`](../../examples/first.py) | A first flight in a universe that needs no file, then the same orbit on the public data | [Getting started](getting-started.md) |
| [`time.py`](../../examples/time.py) | Epochs from text in each scale, their arithmetic, a grid | [Time](time.md) |
| [`universe.py`](../../examples/universe.py) | A universe from its file, bodies and stations about one another, rotations between axes | [The universe](universe.md) |
| [`elements.py`](../../examples/elements.py) | A state as elements and back, anomalies, the period, J2's rates | [Orbits](orbits.md) |

## Flights

| Program | What it does | The guide's page |
|---|---|---|
| [`orbit.py`](../../examples/orbit.py) | An orbit in a gravity field with drag, the Sun and the Moon; functions of its state; its ground track | [Flights](flights.md) |
| [`burns.py`](../../examples/burns.py) | A timeline with an impulse and a finite burn, the mass before and after | [Flights](flights.md) |
| [`contacts.py`](../../examples/contacts.py) | A day's eclipses and station contacts as interval sets, the contacts in sunlight | [Flights](flights.md) |
| [`partials.py`](../../examples/partials.py) | The state transition matrix, the partials to a parameter, an epoch and the mass | [Flights](flights.md) |

## Problems and transfers

| Program | What it does | The guide's page |
|---|---|---|
| [`targeting.py`](../../examples/targeting.py) | A burn solved so that the orbit reaches a target | [Problems](problems.md) |
| [`porkchop.py`](../../examples/porkchop.py) | Lambert's problem, and the transfers from the Earth to Mars over a grid of dates | [Orbits](orbits.md) |
| [`transfer.py`](../../examples/transfer.py) | A low-thrust transfer designed, its law flown | [Low-thrust transfers](transfers.md) |
| [`scenario.py`](../../examples/scenario.py) | A scenario read from its files, solved, written back with its answer | [Scenario documents](scenarios.md) |
| [`scenario_guess.py`](../../examples/scenario_guess.py) | A guess tool of one's own: drafts, a scan, a solution followed, finite burns | [First guesses, scans and finite burns](guesses.md) |
| [`scenario_transfer.py`](../../examples/scenario_transfer.py) | A two-impulse transfer from a low Earth orbit to a low lunar orbit | [About the Moon](moon.md) |

## The Earth and the Moon

| Program | What it does | The guide's page |
|---|---|---|
| [`scenario_earth_moon.py`](../../examples/scenario_earth_moon.py) | A symmetric orbit in the axes that turn with the Earth and the Moon | [The three-body problem](three-body.md) |
| [`scenario_cr3bp.py`](../../examples/scenario_cr3bp.py) | A Lyapunov orbit of the circular three-body problem, its family and its stability | [The three-body problem](three-body.md) |
| [`scenario_periodic_orbits.py`](../../examples/scenario_periodic_orbits.py) | Periodic orbits of any family from JPL's catalogue | [The three-body problem](three-body.md) |
| [`scenario_moon.py`](../../examples/scenario_moon.py) | The 9:2 near-rectilinear halo orbit in the ephemerides | [About the Moon](moon.md) |
| [`scenario_manifolds.py`](../../examples/scenario_manifolds.py) | The manifolds of two halo orbits, and a transfer between them without a burn | [The three-body problem](three-body.md) |
| [`scenario_eclipses.py`](../../examples/scenario_eclipses.py) | A low lunar orbit's eclipses, a lunar station's view of the Earth | [About the Moon](moon.md) |

## Operations

| Program | What it does | The guide's page |
|---|---|---|
| [`orbit_determination.py`](../../examples/orbit_determination.py) | An orbit determined from navigation fixes, its residuals, covariance and prediction | [Orbit determination in Python](od.md) |
| [`station_tracking.py`](../../examples/station_tracking.py) | An orbit, its drag and a station's bias from ranges, range rates and angles | [Orbits from ground stations](tracking.md) |
| [`laser_ranging.py`](../../examples/laser_ranging.py) | An orbit from laser ranges, with the air of light and the stations' tide | [Orbits from ground stations](tracking.md) |
| [`lunar_tracking.py`](../../examples/lunar_tracking.py) | An orbit about the Moon from the Earth's stations | [Orbits from ground stations](tracking.md) |
| [`planning.py`](../../examples/planning.py) | Two burns that raise a low orbit, the plane turned with and without the height | [The manoeuvre planner](planning.md) |
| [`products.py`](../../examples/products.py) | An orbit ephemeris message, a station's passes, a TLE fitted to the orbit | [Orbit files, passes and TLEs](products.md) |

## The engine

| Program | What it does | The guide's page |
|---|---|---|
| [`model.py`](../../examples/model.py) | The engine's model from a file, changed in Python, propagated with derivatives | [The engine's model in Python](python.md) |
| [`propagation.cpp`](../../examples/propagation.cpp) | The integrators and the force model from C++ | [Integration and orbit propagation](propagation.md) |
| [`autodiff.cpp`](../../examples/autodiff.cpp) | Dual numbers from C++ | [Automatic differentiation](autodiff.md) |
| [`orbit_determination.cpp`](../../examples/orbit_determination.cpp) | The estimator from C++ | [Orbit determination from GNSS fixes](orbit-determination.md) |
