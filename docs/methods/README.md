# Models and methods

What lunorbit computes, with which equations, from which publications, and where it stops being valid. The
[guide](../guide/README.md) shows how to use it; these pages are for judging a result and for reproducing it.

| Page | What it covers |
|---|---|
| [Time and frames](time-and-frames.md) | How an epoch is held, the time scales, the inertial axes, the Earth's and the Moon's orientation, the ephemerides |
| [Forces](forces.md) | The equations of motion, gravity, tides, drag, radiation pressure, empirical accelerations, thrust and the mass |
| [Integration and events](integration.md) | The integrators and their error control, dense output, events, interval sets |
| [Partials](partials.md) | Automatic differentiation, the state transition matrix, derivatives to parameters and epochs, and through events |
| [Orbits](orbits.md) | States and elements, mean elements, J2's rates, Lambert's problem |
| [The three-body problem](three-body.md) | The circular restricted problem, periodic orbits and their families, manifolds, the way into the ephemerides |
| [Problems](problems.md) | From a trajectory with free values to a nonlinear programme, its solve and its diagnosis |
| [Orbit determination](orbit-determination.md) | Batch least squares on navigation fixes and ground stations' tracking, its covariance, the prediction |
| [Passes, events, TLEs and orbit files](products.md) | Light time, pointing and the Doppler shift, eclipses and crossings, SGP4 and its fit, the CCSDS messages, the manoeuvre planner |
| [Low-thrust transfers](low-thrust.md) | The averaged dynamics, the costates' law, the collocation, the attitude along the transfer |
