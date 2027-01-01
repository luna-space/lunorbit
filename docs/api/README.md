# The Python interface

Every public name of the package, by module, from its docstring: the same text `help( lunorbit.orbits.elements )`
prints. [The guide](../guide/README.md) shows them at work.

| Module | What it holds |
|---|---|
| [`lunorbit`](lunorbit.md) | The names every script uses: `Epoch`, `Universe`, `Trajectory`, `Problem`, `propagate`, `solve`, `quantity`, `Error` |
| [`lunorbit.time`](time.md) | Grids of epochs |
| [`lunorbit.universe`](universe.md) | The universe: bodies, axes, stations, spacecraft, dynamics and their forces |
| [`lunorbit.orbits`](orbits.md) | States and elements, mean elements, Lambert's problem, porkchops |
| [`lunorbit.trajectory`](trajectory.md) | The trajectory's arcs and burns, its flight, partials by name |
| [`lunorbit.events`](events.md) | Eclipses, contacts, and the intervals a condition holds in |
| [`lunorbit.problem`](problem.md) | Free values, constraints and an objective; the solve; scans and first guesses |
| [`lunorbit.od`](od.md) | Orbit determination from navigation fixes, its prediction, its runs |
| [`lunorbit.plan`](plan.md) | The manoeuvre planner's run |
| [`lunorbit.products`](products.md) | Orbit files (CCSDS OEM, OPM, OMM), ground station passes, TLEs |
| [`lunorbit.transfer`](transfer.md) | Low-thrust transfers of many revolutions |
| [`lunorbit.three_body`](three_body.md) | The circular restricted three-body problem: libration points, periodic orbits and their families |
| [`lunorbit.manifolds`](manifolds.md) | The manifolds of a periodic orbit, their sections and connections |
| [`lunorbit.config`](config.md) | The documents' field tables as data, and readers for files of one's own |
| [`lunorbit.data`](data.md) | The public data files a universe names, fetched |
| [`lunorbit.model`](model.md) | The engine's model under a universe's dynamics |

Before 1.0.0 a release may change a name; the [changelog](../../CHANGELOG.md) says what each release changed.
