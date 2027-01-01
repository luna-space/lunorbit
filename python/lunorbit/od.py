# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Orbit determination from navigation fixes: the fixes, the estimate, its prediction, the run files (spec 0042
section 4.5, part 3).

An orbit is fitted to a receiver's navigation fixes (positions in ITRF at GPS epochs) by batch least squares in one
of a universe's dynamics (spec 0015):

    import lunorbit as lo
    from lunorbit import od

    uni = lo.Universe.load( "universe.yaml" )
    fixes = od.FixSet.load( "fixes.csv", sigma_r=2e-3 )   # or od.Sp3File.load( path ).satellite( id ).fixes( ... )
    fit = od.estimate( uni, start, end, fixes, dynamics="leo", mass=150.0, estimated=[ "Cd" ] )
    fit.converged, fit.rms, fit.x0, fit.parameters[ "Cd" ], fit.sigma, fit.covariance, fit.residuals_rtn
    fit.state( epoch )                                    # the fitted orbit, about the dynamics' centre in ICRF

    prediction = fit.predict( end + 6 * lo.HOUR, consider={ "Cd": 0.3 } )
    prediction.state( epoch ), prediction.covariance( epoch )
    oem = prediction.oem( end, end + 6 * lo.HOUR, object_name="SAT", originator="ME" )

The dynamics and the spacecraft are the universe's first where none is named, as `trajectory.propagate`'s; the mass
[kg] at the arc's start is needed where a term of the dynamics has one (drag, radiation pressure). The model is the
one a flight of the universe flies in: an estimated parameter is one of the dynamics' `parameters` by its name, and
a state the estimate gives, flown by `trajectory.propagate`, is the estimate's orbit. The universe needs its
`earth_orientation` (the fixes are in ITRF). Units are the engine's: km, km/s, s, kg.

The fixes: `FixSet` (`load` and `save` its file; `within`), `Sp3File` and `Sp3Satellite` (SP3-c and SP3-d),
`simulate_fixes` (an orbit's fixes with noise and outliers), `initial_state` (a state from the fixes alone).

The estimate: `estimate`, `Estimated` (a parameter per arc, per segment or per step, with an a priori sigma),
`segment_boundaries`, `Manoeuvre` (an impulse inside the arc, applied or estimated); the result `OdResult` with
`ManoeuvreResult`, `SegmentStatistics` and `Iteration`; its `predict` gives a `Prediction`, whose `oem` gives the
products' message.

Run files (spec 0018): `run` runs one (what `lunorbit-od` does) and gives a `RunResult`; `RunDescription` is the
file's document (`load`, `read`, `write`, `save`, `schema`) with its parts (`RunArc`, `State`, `Fixes`, `Segments`,
`Settings` with `Dop853` or `StormerCowell`, `Antenna`, `Rtn`, `NamedValue`, `NamedSigma`, `Consider`,
`PredictionDescription`, `OemProduct`, `Products`, `Previous`, `ManoeuvreDescription`, `RtnVelocity`,
`ThrustVector`, `ProfileStep`, `DeltaVPrior`); `read_result` and `read_error` read the documents a run leaves as
dictionaries, `result_schema` and `error_schema` are their JSON Schemas. A run file names a model file, as the
command line reads it.

`simulate_fixes`, `initial_state` and `estimate` also take a built `Model` in the universe's place, for the model
files' users, until the model has its place in the interface.
"""

from ._lunorbit._od import (
    Antenna,
    Consider,
    DeltaVPrior,
    Dop853,
    Estimated,
    Fixes,
    FixSet,
    Iteration,
    Manoeuvre,
    ManoeuvreDescription,
    ManoeuvreResult,
    NamedSigma,
    NamedValue,
    OdResult,
    OemProduct,
    Prediction,
    PredictionDescription,
    Previous,
    Products,
    ProfileStep,
    Rtn,
    RtnVelocity,
    RunArc,
    RunDescription,
    RunResult,
    SegmentStatistics,
    Segments,
    Settings,
    Sp3File,
    Sp3Satellite,
    State,
    StormerCowell,
    ThrustVector,
    error_schema,
    estimate,
    initial_state,
    read_error,
    read_result,
    result_schema,
    run,
    segment_boundaries,
    simulate_fixes,
)

__all__ = [
    "Antenna",
    "Consider",
    "DeltaVPrior",
    "Dop853",
    "Estimated",
    "FixSet",
    "Fixes",
    "Iteration",
    "Manoeuvre",
    "ManoeuvreDescription",
    "ManoeuvreResult",
    "NamedSigma",
    "NamedValue",
    "OdResult",
    "OemProduct",
    "Prediction",
    "PredictionDescription",
    "Previous",
    "Products",
    "ProfileStep",
    "Rtn",
    "RtnVelocity",
    "RunArc",
    "RunDescription",
    "RunResult",
    "SegmentStatistics",
    "Segments",
    "Settings",
    "Sp3File",
    "Sp3Satellite",
    "State",
    "StormerCowell",
    "ThrustVector",
    "error_schema",
    "estimate",
    "initial_state",
    "read_error",
    "read_result",
    "result_schema",
    "run",
    "segment_boundaries",
    "simulate_fixes",
]
