# Changelog

Versions follow the tags `vX.Y.Z`. Until 1.0.0 a release may change a public name of the Python interface (the
names of `python/public_api.yaml`), and its section here says so; from 1.0.0 on a name leaves only through a release
that warns first. The C++ headers may change between releases.

## Unreleased

- `lunorbit-data` has a second address for the gravity field EIGEN-5C, the Internet Archive's copy, for when ICGEM's
  server does not answer; the build's configuration has it too.
- The checks against real laser ranges, to LAGEOS and to the reflectors on the Moon, are public:
  [the results](docs/methods/orbit-determination.md#against-real-laser-ranges) and the scripts in `oracle/slr`.

## 0.93.0 (2027-01-02)

- **An orbit about the Moon from the Earth's stations** ([the guide](docs/guide/tracking.md#8-about-the-moon)):
  `od.estimate` takes tracking in dynamics about another body than the Earth, within 10 million km of it, and
  `od.simulate_tracking` measures such a flight, estimate or prediction. A range is the geocentric frame's, about 10 m
  longer at the Moon than the plain difference of the ephemerides, which `simulate_tracking` gave until now
  ([the methods](docs/methods/orbit-determination.md#about-another-body)).
- `od.simulate_tracking` leaves out what the spacecraft does behind the body its orbit is about; `hidden_by=` names
  other bodies, or none with `()`.
- `tracking.within( start, end, margin=34.0 )`: the seconds left for the signal's way, 2 where not given, which hold to
  600 000 km. A tracking data message is read with ranges to 10 million km; they ended at 1 million.
- **`products.passes`, `pointing` and `fit_tle` read a flight, an estimate or a prediction itself**, at every epoch.
  They read a message of a state a minute made from it, so that a pass during an impulse was cut in two, with up to a
  minute between them, and one under way at the orbit's end stopped at its last whole minute. Elsewhere a rise or a set
  moves by less than the millisecond that it is found to. An `Oem` is read as before, but for an epoch that two of its
  segments share: `pointing` takes the state of the later one.
- `products.fit_tle` at an epoch that a break of an `Oem`'s segments has fits the segment that begins there, not the one
  that ends.
- **Tracking written as a message**: `tracking.save( "pass.tdm", spacecraft="2026-001A", originator="ME",
  two_way="whole" )` writes a CCSDS Tracking Data Message, which `od.Tracking.load` takes back; `write` gives its text.

## 0.92.0 (2027-01-02)

- **Laser ranges** ([the guide](docs/guide/tracking.md#7-laser-ranges)): `od.Tracking` has the kind `"laser_range"`,
  whose delay in the air is light's, by the weather that the station measures with it (`od.LaserLight`).
  `od.Tracking.load_crd( "points.crd", sigma=... )` reads the normal points of a Consolidated Laser Ranging Data file,
  each with its weather.
- **`station_tides=True`** in `od.estimate` and `od.simulate_tracking` moves the stations with the solid tide that the
  Moon and the Sun raise, by up to 0.4 m.
- **A station by its coordinates**: `universe.station_at( "7090", [ x, y, z ] )` gives the station at a position in the
  Earth-fixed axes, as the station solutions have them.
- Every range has the light's delay by the Earth's gravity, 4 to 20 mm.
- A dynamics' parameter by its name: `universe.dynamics["leo"].parameters["Cd"].value = 2.6`.

## 0.91.0 (2027-01-02)

- **Orbits from ground stations' tracking** ([the guide](docs/guide/tracking.md)): `od.estimate` takes an `od.Tracking`,
  alone with a first state or beside a receiver's fixes: two-way, three-way and one-way ranges, range rates counted or
  of an instant, azimuths and elevations, each with its sigma. `biases=[ od.Bias( "perth", "range", sigma=0.1 ) ]`
  estimates a station's bias with the orbit, or takes a known one off; `troposphere=True` models the air's delay and
  bending. `OdResult.tracking` has the residuals, by measurement and by station and kind, and `OdResult.biases` the
  biases.
- **A station's file**: `od.Tracking.load( "pass.tdm", sigma=..., two_way="whole" )` reads a CCSDS Tracking Data Message.
  What the standard leaves to an agreement with the station is asked for where the message needs it.
- **`od.simulate_tracking`**: what stations would measure of a flight, an estimate or an ephemeris.
- `od.estimate` takes 20 iterations by default, 10 until now; a run file's default stays 10. From tracking it finds the
  orbit from a first state tens of kilometres off, and says so where that is too far.
- The argument `fixes` of `od.estimate` is now `measurements`: a call that gives it by name changes, one that gives it by
  position does not.
- `OdResult.predict( "3 h" )` counts the length in the scale the arc's end was given in, as `propagate` does: it ended
  microseconds from the epoch its caller computes.
- The methods: [what is measured and how it is modelled](docs/methods/orbit-determination.md).

## 0.90.0 (2027-01-02)

- **Orbits by their purpose** ([the guide](docs/guide/orbits.md), section 7): `orbits.sun_synchronous( universe, epoch,
  axes=..., repeat=( 227, 15 ), local_time="10:30" )` gives the orbit to fly, by its height, its semi-major axis or the
  repeat of its ground track. With it `sun_synchronous_inclination`, `repeating_axis`, `local_time` (the local solar
  time, mean or apparent, under a node) and `node_at`, its inverse; `MEAN_SUN` and `EARTH_ROTATION`.
- **A station's passes, its pointing and a TLE of an estimate**: `products.passes`, `pointing` and `fit_tle` take an
  `OdResult` or a `Prediction`, with `universe=`; a station may be given as the universe's `Station` itself, in
  `events.contacts` too. `OdResult.start` and `.end` are the arc's.
- `events.contacts` and `events.eclipses` refuse what is no flight with what to do instead.
- **A gravity field's yearly rates follow the time** (EIGEN-5C has them for J2 and four more coefficients). They were
  taken once, at the start of the dynamics' span, so that a flight moved with the span: by 7 cm in two days of a low
  orbit for a span that starts three years early. Results with such a field change by less than a millimetre where the
  span starts within weeks of the flight; a force with an `epoch` of its own gives the results it gave.
- **`max_step`**, the largest step of DOP853 in seconds, in every function that integrates and in a run file's
  integrator. With a gravity field of high degree the tolerances alone leave an error: 465 mm in a day of a low orbit at
  70 × 70, and 0.1 mm with `max_step=60.0` ([the numbers](docs/methods/integration.md#accuracy)).
- **A vector is any sequence of its numbers**: `od.Manoeuvre( delta_v=[ 0.0, 1e-5, 0.0 ], ... )` where an array was
  asked for. What is given back is an array, as before.
- `zonal_j2` beside `spherical_harmonics` for one body is an error. The oblateness counted twice, and nothing said so.
- `products.run_ephemeris` and `lunorbit-ephemeris` convert a message in EME2000 to GCRF or ITRF.

## 0.89.0 (2027-01-01)

- **The documentation as a site**: every public name of the Python interface on its module's page
  ([`docs/api/`](docs/api/README.md)), and new pages on [the models and methods](docs/methods/README.md): the equations
  behind the results, their sources, their accuracy and their limits. Sphinx builds the site from the repository
  (`docs/conf.py`).
- **New pages in the guide**: [the manoeuvre planner](docs/guide/planning.md), and, divided from the page on scenario
  documents, [the three-body problem](docs/guide/three-body.md), [about the Moon](docs/guide/moon.md) and
  [first guesses, scans and finite burns](docs/guide/guesses.md).
- The texts that a user reads no longer cite the project's internal documents by number: the docstrings, the errors, the
  schemas' descriptions, the guide and the reference.
- The type stubs are valid Python: a class without a public constructor had one that did not parse.
- **A field takes what its key holds in a document**: `semi_major_axis="7000 km"`, `entry.delta_v = "10 m/s in (0 m/s,
  100 m/s) | 1 m/s"`, `Problem( objective="minimise epoch @ kick.start", constraints={ "up": "Earth.radius = 7000 km @
  after.end" } )`; `Control` and `Impulse` too. A number stays the internal unit's; a text that does not read is a
  `ValueError` with the field and the reason.
- **An operator's ephemeris fitted**: `od.fixes_of( message, universe=..., sigma_r=... )` gives the fixes of an orbit
  ephemeris message, or of a flight. `od.estimate`'s `end` and `predict`'s `until` may be a length from the start,
  `"12 h"` or seconds.
- `propagate( ..., "6 h" )` ends where `21600.0` does, at the start's epoch plus six hours. It counted in TDB, 4
  microseconds less from a start in UTC, and the flight refused its state at `START + 6 h`.
- **`solution.fly()` and `scenario.fly()`**, and `problem.constraints["up"]` by name.
- **Every public class has a printed form**: 51 printed as an object at an address.
- A solve with nothing free whose rows are not met stops as `"infeasible"`, not `"converged"`.
- A message in EME2000 was read as one in the GCRF by the passes, the pointing, the TLE fit and the events: its states
  are now turned by the frame bias (23 mas: 0.8 m at 7000 km, 4.7 m at the geostationary radius).

## 0.88.0 (2027-01-01)

What an ordinary day's scripts asked for, and did not get:

- **One name where names are taken** is that one, not its letters: `events.contacts( flight, "kiruna" )`, `hidden_by`,
  `events.eclipses`' occulters (which left out are the Earth and the Moon where the universe has them).
- **Copies and pickles**: `copy.copy`, `copy.deepcopy` and `pickle` on universes, trajectories, problems, scenarios,
  orbits and every other object a document describes, so that a study runs in `multiprocessing`'s processes.
- **Epochs as ISO 8601 writes them**: `2026-03-01T12:00:00Z`, and a space in the `T`'s place; `Epoch( moment )` of a
  `datetime` with a time zone.
- **A state is flown as it is**: `propagate` takes six numbers about the dynamics' centre along ICRF's axes, and
  `flight.state( epoch )` without `center` is about that centre.
- **`orbits.rtn` and `orbits.rtn_axes`**: two orbits compared along the radius, the track and the normal.
- **A crossing one way**: a line that ends with `rising` or `falling`, as an arc's end has it.
- **A text that does not read says why** where it is given: an epoch without its scale (`'2026-03-01T12:00:00' is not an
  epoch: ...`), an end of a flight, a field of a document's object. It is a `ValueError`; until now it was the
  `TypeError` of arguments that fit no overload, with their types.
- **The data's publishers may be away**: `lunorbit-data fetch` (and `lunorbit.data.fetch`) tries a file's other
  addresses (the IERS's tables and the Earth orientation parameters have one) and fetches the other files where one is
  not to be had; the error at the end names what is missing, and the next call fetches that alone.
- An arc that leaves its dynamics' span says which dynamics, its span and where the arc starts, and an integration that
  fails says in which arc. A universe prints as its name and the names of what it holds.

## 0.87.0 (2027-01-01)

- **A trajectory needs a spacecraft only where one acts**: `spacecraft` may be left out of a trajectory, and
  `lunorbit.propagate` and `lunorbit.three_body` take a universe that has none. A thruster, drag or radiation pressure
  without one is an error at its key.
- **A body's shape from the constants' kernels**: a body without a `shape` has the spheroid of its `BODYnnn_RADII`, as
  it has their gm and radius, so heights, stations, drag and shadows need no `shape` written. Written, it stays (WGS
  84's is 0.4 m from `pck00011.tpc`'s). A resolved universe's document says which kernel (`sources.shape`). A body
  given a `radius` by hand and no shape now casts its shadow by the kernel's radius.
- **An orbit message's `step` is a time like the others**: `products.oem` and a prediction's `oem` take `60.0` as well
  as `60`, and so `lunorbit.MINUTE`, which they refused.
- The guide says what a dynamics' `span` does to a gravity field with yearly rates: they are taken at its start.

## 0.86.0 (2027-01-01)

The first public release, under the Mozilla Public License 2.0: Luna Space's flight dynamics engine (C++26) with its
Python interface, its documents and its commands. `import lunorbit as lo`; the guide is in
[docs/guide](docs/guide/README.md).

- **Time** (`lunorbit.time`; `lo.Epoch`, `lo.DAY`, `lo.HOUR`, `lo.MINUTE`): one `Epoch`, held exactly in the scale
  it was written in (UTC, TAI, TT, TDB, GPS), read from and written as text; the conversions between the scales,
  grids of epochs.
- **The universe** (`lunorbit.universe`; `lo.Universe`): bodies on SPK ephemerides with their constants from NAIF's
  text kernels, gravity fields, the Earth's orientation (IAU 2006/2000A with the IERS's parameters), the Moon's
  principal-axes and mean-Earth frames from binary PCK files, axes of a body, of its equator or turning with two
  bodies, ground stations with their masks, spacecraft with their thrusters, and named dynamics. `state`, `rotation`
  and `transform` at one epoch or at many.
- **Dynamics**: point masses and third bodies, spherical harmonics, solid tides (IERS 2010), drag in an exponential
  atmosphere or NRLMSISE-00 with space weather, solar radiation pressure with conical shadows of up to four
  occulters, empirical accelerations constant or once per revolution, thrust; the circular restricted three-body
  problem and the bicircular model.
- **Orbits** (`lunorbit.orbits`): Keplerian, equinoctial and circular elements to and from states, in rows; the
  anomalies; mean elements, averaged and analytical; Lambert's problem with every solution, and porkchop tables; a
  patched conic.
- **Flights** (`lunorbit.trajectory`; `lo.propagate`, `lo.Trajectory`): a trajectory of arcs, impulses and finite
  burns between control points, flown by DOP853 with dense output, the shadow's contacts ending steps. A flight gives
  its state, its mass and any function of them by name at one epoch or at many, a function's crossings and the
  intervals over which a condition holds, and its partials to the start, to a parameter or to an epoch
  (`flight.partials( of, to )`: forward-mode automatic differentiation by [lunad](https://github.com/luna-space/lunad),
  a second pass over the first one's steps, on threads).
- **Events** (`lunorbit.events`): eclipses and a station's contacts as sets of intervals (`Intervals`) with their
  algebra.
- **Problems** (`lunorbit.problem`; `lo.Problem`, `lo.solve`): a trajectory's free values with bounds and scales,
  constraints at points and along arcs, an objective, solved by
  [LUNOPT](https://github.com/luna-space/lunopt)'s sparse SQP on the flights' exact first derivatives; scans over a
  value; first guesses as documents to review, burns from impulses.
- **Periodic orbits** (`lunorbit.three_body`, `lunorbit.manifolds`): the libration points, Lyapunov and halo orbits
  corrected and continued in families with their stability, a catalogue of Earth-Moon families as seeds, the orbits
  taken to the ephemeris model; invariant manifolds, their sections and the free connections between planar orbits.
- **Orbit determination** (`lunorbit.od`): batch least squares in square-root information form on GNSS navigation
  fixes (CSV or SP3), with drag and empirical accelerations per segment, the antenna's offset, impulsive manoeuvres
  and finite burns estimated, arcs chained on the previous one's covariance; the prediction with its covariance.
- **Manoeuvre plans** (`lunorbit.plan`): burns placed on an orbit against targets in the mean elements, the phase
  and the ground track, impulsive or finite, at the least delta-v.
- **Products** (`lunorbit.products`): orbit files (CCSDS OEM with covariance; converted between the inertial and the
  Earth-fixed frame, joined), a state as an OPM, a station's passes and pointing with the Doppler shift, a TLE or an
  OMM fitted to an orbit (SGP4), orbit events (eclipses, node crossings, the ground track).
- **Low-thrust transfer design** (`lunorbit.transfer`): averaged dynamics under a costate law with J2, J3, drag, the
  Sun and the Moon; the fastest transfer or the least propellant for a given arrival, by collocation with exact
  Hessians; thrust arcs and coasts, eclipses, path constraints, phases; the attitude along the transfer within a
  body's rate and acceleration limits; the law flown in the full dynamics and solved again there by multiple
  shooting; many samples of a commanded law flown at once. About the Earth or the Moon.
- **Documents** (`lunorbit.config`): everything described reads from YAML text or a file and writes itself back
  (`read`, `load`, `write`, `save`), with units in the values and the text as read kept; a wrong document's errors
  come all at once, each at its key, with the nearest name suggested. JSON Schemas for each kind in `schema/`, a
  reference page for each in [docs/reference](docs/reference/README.md), and tables of your own declared in Python.
- **The engine's model** (`lunorbit.model`): the built model under a universe's dynamics, its propagation with
  derivatives and in segments, for work below the flights.
- **Data** (`lunorbit.data`): the public data files a universe names (ephemerides, constants, the Earth's
  orientation, gravity fields, the Moon's frames, space weather), fetched from their publishers into a directory you
  name and checked against their checksums. The wheel carries none of them.
- **The commands**: `lunorbit-od`, `lunorbit-plan`, `lunorbit-passes`, `lunorbit-tle`, `lunorbit-events` and
  `lunorbit-ephemeris`, each a run described by a YAML file with a result document, and `lunorbit-data`.
- **On a GPU**: the partials' second pass, the collocation's points, the attitude's blocks and the samples' flights
  on a CUDA device, in the wheels built with CUDA (`lo.cuda`, `lo.cuda_devices`).
- **The guide** ([docs/guide](docs/guide/README.md)): getting started, a page per area, "Coming from GODOT-1" and
  the commands. Its code is the programs of [examples/](examples), which the tests build, run and check;
  `tools/check_docs.py` keeps the quoted code equal to them.
- **The wheels**: Linux on x86-64 (manylinux_2_34), CPython 3.12 or later; NumPy the one dependency. The third parties'
  notices and licences in `THIRD_PARTY_NOTICES.md` and `licenses/`.
