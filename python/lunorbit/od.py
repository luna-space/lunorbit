# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Orbit determination from navigation fixes and ground stations' tracking: the measurements, the estimate, its
prediction, the run files.

An orbit is fitted by batch least squares in one of a universe's dynamics to a receiver's navigation fixes (positions
in ITRF at GPS epochs), to what ground stations measure of the spacecraft, or to both:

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

    tracking = od.Tracking( epochs, "kiruna", "range", ranges, sigma=5e-3 ) + od.Tracking(
        epochs, "kiruna", "range_rate", rates, sigma=1e-6, count=1.0 )
    fit = od.estimate( uni, start, end, tracking, x0=state, mass=150.0,
                       biases=[ od.Bias( "kiruna", "range", sigma=0.02 ) ] )
    fit.tracking.statistics[ "kiruna.range" ], fit.biases[ "kiruna.range" ].value

The dynamics and the spacecraft are the universe's first where none is named, as `trajectory.propagate`'s; the mass
[kg] at the arc's start is needed where a term of the dynamics has one (drag, radiation pressure). The model is the
one a flight of the universe flies in: an estimated parameter is one of the dynamics' `parameters` by its name, and
a state the estimate gives, flown by `trajectory.propagate`, is the estimate's orbit. The universe needs its
`earth_orientation` (the fixes and the stations are in ITRF), and the stations a tracking names. Units are the
engine's: km, km/s, rad, s, kg.

The fixes: `FixSet` (`load` and `save` its file; `within`), `Sp3File` and `Sp3Satellite` (SP3-c and SP3-d),
`fixes_of` (an orbit's, a flight's or an ephemeris message's: an operator's ephemeris fitted as a receiver's data are),
`simulate_fixes` (an orbit's fixes with noise and outliers), `initial_state` (a state from the fixes alone).

The tracking: `Tracking` (ranges, range rates, azimuths, elevations and laser ranges by station; `within`, `of`, `+`;
`load` and `save` a CCSDS Tracking Data Message, `load_crd` a laser ranging file), `LaserLight` (a laser range's light
and weather), `Bias` (a constant offset of a station's measurements of one kind, estimated or applied),
`simulate_tracking` (what stations measure of an orbit, with noise and biases). Tracking alone needs a first state,
`estimate( x0= )`.

The estimate: `estimate`, `Estimated` (a parameter per arc, per segment or per step, with an a priori sigma),
`segment_boundaries`, `Manoeuvre` (an impulse inside the arc, applied or estimated); the result `OdResult` with
`ManoeuvreResult`, `SegmentStatistics`, `Iteration`, and of a tracking `TrackingFit` with `TrackingStatistics` and
`BiasResult`; its `predict` gives a `Prediction`, whose `oem` gives the products' message.

Run files: `run` runs one (what `lunorbit-od` does) and gives a `RunResult`; `RunDescription` is the file's document
(`load`, `read`, `write`, `save`, `schema`) with its parts (`RunArc`, `State`, `Fixes`, `Segments`, `Settings` with
`Dop853` or `StormerCowell`, `Antenna`, `Rtn`, `NamedValue`, `NamedSigma`, `Consider`, `PredictionDescription`,
`OemProduct`, `Products`, `Previous`, `ManoeuvreDescription`, `RtnVelocity`, `ThrustVector`, `ProfileStep`,
`DeltaVPrior`); `read_result` and `read_error` read the documents a run leaves as dictionaries, `result_schema` and
`error_schema` are their JSON Schemas. A run file names a model file, as the command line reads it.

`simulate_fixes`, `initial_state` and `estimate` also take a built `Model` in the universe's place, for the model
files' users, until the model has its place in the interface; not for tracking, whose stations are the universe's.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping

from ._lunorbit import _od
from ._lunorbit import _products as _native
from ._lunorbit._od import (
    Antenna,
    Bias,
    BiasResult,
    Consider,
    DeltaVPrior,
    Dop853,
    Estimated,
    Fixes,
    FixSet,
    Iteration,
    LaserLight,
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
    Tracking,
    TrackingFit,
    TrackingStatistics,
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
from ._lunorbit._products import Oem
from ._lunorbit.trajectory import Flight
from ._lunorbit.universe import Station
from .products import _earth, _itrf_axes, _station, _universe_of

__all__ = [
    "Antenna",
    "Bias",
    "BiasResult",
    "Consider",
    "DeltaVPrior",
    "Dop853",
    "Estimated",
    "FixSet",
    "Fixes",
    "Iteration",
    "LaserLight",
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
    "Tracking",
    "TrackingFit",
    "TrackingStatistics",
    "error_schema",
    "estimate",
    "fixes_of",
    "initial_state",
    "read_error",
    "read_result",
    "result_schema",
    "run",
    "segment_boundaries",
    "simulate_fixes",
    "simulate_tracking",
]


def fixes_of(
    orbit: Flight | Oem,
    epochs=None,
    *,
    universe=None,
    sigma_r: float = 0.0,
    sigma_v: float = 0.0,
    velocities: bool = False,
) -> FixSet:
    """The fixes an orbit gives: its positions in ITRF, with `velocities` its velocities too, with the standard
    deviations per axis given [km, km/s], so that an operator's ephemeris is fitted as a receiver's data are. `orbit`
    an `Oem` with its `universe`, in GCRF, EME2000 or ITRF, at its own time tags or at `epochs` (interpolated as it
    says); or a flight at `epochs` (a list or a grid). The states as they are: no noise is added (`simulate_fixes`
    adds it). The universe needs its `earth_orientation`."""
    if isinstance(orbit, Oem):
        if universe is None:
            raise TypeError("an orbit ephemeris message needs `universe`: the Earth's orientation is its")
        epochs, states = _native._itrf_states(orbit, universe, epochs)
    elif isinstance(orbit, Flight):
        if universe is not None:
            raise TypeError("a flight brings its universe: leave `universe` out")
        if epochs is None:
            raise TypeError("a flight's fixes need `epochs`: a list, or a grid (lunorbit.time.grid)")
        states = orbit.state(epochs, center=_earth(orbit.universe), axes=_itrf_axes(orbit.universe))
    else:
        raise TypeError(f"the orbit is a Flight or an Oem, not {type(orbit).__name__}")
    return FixSet(epochs, states[:, :3], states[:, 3:] if velocities else None, sigma_r=sigma_r, sigma_v=sigma_v)


def simulate_tracking(
    orbit: Flight | Oem | OdResult | Prediction,
    stations: str | Station | Iterable[str | Station],
    epochs,
    *,
    sigma: Mapping[str, float],
    universe=None,
    count: float = 1.0,
    biases: Iterable[Bias] = (),
    troposphere: bool = False,
    station_tides: bool = False,
    light: LaserLight | None = None,
    hidden_by: str | Iterable[str] | None = None,
    seed: int = 0,
) -> Tracking:
    """What `stations` measure of an orbit: at each of `epochs` (a list or a grid, the epochs of reception) where the
    spacecraft stands above a station's mask, one measurement of each kind in `sigma`, which gives the kinds' standard
    deviations: `{"range": 5e-3, "range_rate": 1e-6}` [km, km/s, rad]; the kinds are `Tracking`'s. `orbit` a flight,
    or with `universe` an `Oem`, an `OdResult` or a `Prediction`; `stations` the universe's, by name or themselves.
    `count`: the range rates' count [s], the spacecraft above the mask for the whole of it (looked at each 30 s), or
    there is no range rate; 0: the instant's rate.
    Gaussian noise, and the `biases` added to their station's measurements of their kind. Reproducible from the seed.
    `troposphere`: through the air, whose delay and bending are those of the climate of each station's place and day; a
    laser range's by its `light` and the weather in it. `station_tides`: from stations that move with the solid tide of
    the Moon and the Sun, which the universe then has. `hidden_by`: the body, or the bodies, behind which the
    spacecraft is not seen as its signal leaves; those its orbit is about where left out, the Earth apart, whose
    horizon is the mask's. A message does not say what its orbit is about: an `Oem`'s is taken as one about the Earth,
    hidden by what `hidden_by` names.
    A signal that met the spacecraft before the orbit's start is left out. Light times are solved. The universe needs
    its `earth_orientation`."""
    universe = _universe_of(orbit, universe)
    if isinstance(orbit, Flight):
        states = orbit._states(_earth(universe), seen=True)
    elif isinstance(orbit, Oem):
        states = _od._orbit_states(orbit, universe)
    else:
        states = _od._orbit_states(orbit, universe, seen=True)
    given = [stations] if isinstance(stations, (str, Station)) else list(stations)
    return _od._simulate_tracking(
        states,
        universe,
        [_station(station, universe) for station in given],
        epochs,
        sigma=dict(sigma),
        count=count,
        biases=list(biases),
        troposphere=troposphere,
        station_tides=station_tides,
        light=light,
        hidden_by=[hidden_by] if isinstance(hidden_by, str) else None if hidden_by is None else list(hidden_by),
        seed=seed,
    )
