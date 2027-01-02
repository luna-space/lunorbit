# Coming from GODOT-1

lunorbit does the day-to-day work GODOT-1 is used for, and was written to be moved to from it without much
relearning: an epoch from text, a universe from a file, any point about any other along any axes, a trajectory of
arcs and manoeuvres, events as sets of intervals, a problem on top, partials to named parameters. It is not a copy:
the names and the documents are its own, and some things are different on purpose. This page says where each thing
you know is, what is different, and what is not here.

## Where things are

| In GODOT-1 you | Here | Page |
|---|---|---|
| make an epoch from text with its time scale, add seconds, take a difference, make a range of epochs | `lo.Epoch( "2026-03-01T12:00:00 UTC" )`, `t + 3 * lo.DAY`, `t1 - t0` in seconds, `lo.time.grid` | [Time](time.md) |
| configure a universe in YAML: constants, ephemerides, bodies, frames, gravity, atmosphere, stations | the universe document, `lo.Universe.load( file )` | [The universe](universe.md), its [reference](../reference/universe.md) |
| ask the frames for a vector from one point to another along axes at an epoch | `universe.state( point, epoch, center=, axes= )`, at one epoch or at many | [The universe](universe.md), sections 2 to 4 |
| ask for the rotation between two axes | `universe.rotation`, `universe.transform` | [The universe](universe.md), section 5 |
| configure a trajectory: control points, arcs, manoeuvres, what is propagated from where | the trajectory document, `lo.Trajectory.load( file ).fly( universe )`; one arc without a document by `lo.propagate` | [Flights](flights.md), sections 1 and 6 |
| read the computed trajectory at an epoch | `flight.state( epoch, center=, axes= )`, `flight.mass( epoch )` | [Flights](flights.md), section 2 |
| evaluate a named quantity along the trajectory | `flight.value( "Earth.height(itrf)", epochs )`: the functions of a state by name | [Flights](flights.md), section 3 |
| generate the intervals in which an event function is positive, and combine interval sets | `flight.intervals( "kiruna.above_mask >= 0 rad" )`, sets with `\|`, `&`, `-`, `durations()`, `total()` | [Flights](flights.md), section 7 |
| compute eclipses and station visibility | `lunorbit.events.eclipses`, `lunorbit.events.contacts` | [Flights](flights.md), section 8 |
| get partials through automatic differentiation, keyed by parameter name | `flight.partials( of, to )`: the partials of a state or a function to the start, to parameters, to an epoch | [Flights](flights.md), section 9 |
| free parameters, add constraints and an objective, and hand the problem to an optimiser | the problem document, `lo.Problem`, `lo.solve( universe, trajectory, problem )`; the optimiser is built in | [Problems](problems.md), [Scenario documents](scenarios.md) |
| convert between Cartesian states and elements, compute a period, solve Lambert's problem | `lunorbit.orbits.elements`, `state`, `period`, `lambert`, `porkchop` | [Orbits](orbits.md) |
| estimate an orbit from tracking data | `lunorbit.od.estimate` from navigation fixes, from stations' ranges, range rates and angles, or from both | [Orbit determination in Python](od.md), [Orbits from ground stations](tracking.md) |
| write an orbit file for someone else | `lunorbit.products.oem`, and passes, pointing and TLEs beside it | [Orbit files, passes and TLEs](products.md) |
| design a low-thrust transfer with the averaged tool beside it | `lunorbit.transfer`, and the tool `luneor` on it | [Low-thrust transfers](transfers.md) |

## What is different on purpose

**Names come from the document, not from a registry.** A universe's bodies, axes, stations, spacecraft and dynamics
are the entries of its document, found by their names. There is no store of models to register with and look up at
run time, and no plugins: a document's types are the ones the [reference](../reference/README.md) lists, and a
misspelt name is an error that says the nearest one.

**Plain numbers.** What Python sees is floats and NumPy arrays in km, s, kg and rad, a row an epoch where many are
asked. Units are written where a person writes them: in a document (`altitude: 500 km`), or read from such text by
`lo.quantity( "500 km", "km" )`.

**Partials are asked for by name, not carried by the values.** No dual number crosses the interface. A flight gives
the partials of what you name to what you name, and the engine is free in how it computes them (the variational
equations, in a second pass over the flight). For derivatives of your own functions there is
[lunad](https://github.com/luna-space/lunad), the automatic differentiation the engine itself uses.

**A flight is a value.** Flying a trajectory gives a flight that holds its universe and its trajectory and does not
change. A changed parameter is a changed document and another flight; nothing has to be recomputed in place or kept
in step.

**Free values belong to a problem.** A trajectory's document says what happens; which of its values the solver may
change, with their bounds and scales, is the problem's document. There is no parameter book shared by the universe
and the trajectory.

**No path in the environment.** A universe names its files, relative to itself. The public ones are fetched with
`lunorbit-data fetch DIRECTORY` to where you say ([Getting started](getting-started.md)).

**Everything has a document.** Whatever a script builds (a universe, a trajectory, a problem, a run) writes itself
as the YAML a file would hold and reads back the same, so a study can be kept, compared and handed on as files.

## What is not here

- **Other observables.** The orbit determination fits navigation fixes and ground stations' ranges, range rates and
  angles, and laser ranges, of a spacecraft about the Earth or the Moon, with the troposphere by climate (light's by the
  measured weather). It reads and writes CCSDS tracking data messages and reads laser ranging files. It has no
  ionosphere, and takes no optical right ascension and declination, inter-satellite link or interferometry.
- **Plotting helpers.** The guide plots with matplotlib from the arrays.
- **Other platforms.** The wheels are for Linux on x86-64.

## And what is here beside it

The circular restricted three-body problem with its periodic orbits, families and manifolds (`lunorbit.three_body`);
orbit products (passes, pointing, TLEs fitted to an orbit, CCSDS orbit messages); a manoeuvre planner
(`lunorbit.plan`); low-thrust transfer design by collocation on averaged dynamics, with the law flown and solved
again in the full dynamics; and command lines that run all of it from files ([The commands](commands.md)).
