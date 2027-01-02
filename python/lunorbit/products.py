# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Products of an orbit: orbit files, a station's passes and pointing, two-line elements.

From a flight, or from an orbit ephemeris message (a CCSDS OEM):

    import lunorbit as lo
    from lunorbit import products

    flight = lo.trajectory.propagate( universe, orbit, epoch, lo.DAY, mass=150.0 )
    message = products.oem( flight, object_name="SAT", originator="ME" )    # an Oem: a state a minute, in GCRF
    message.save( "sat.oem" )

    for p in products.passes( flight, "kiruna" ):                           # the station is the universe's
        p.aos.epoch, p.los.epoch, p.highest.elevation, p.duration
    products.pointing( flight, "kiruna", epochs )                           # azimuth, elevation, range, range rate, light time

    fit = products.fit_tle( flight, name="SAT", catalog=99999 )
    fit.tle.write(), fit.rms                                                # the lines; its error against the flight [km]

The orbit ephemeris message is `Oem` (`load` and `read` one, `write` and `save` it; `state` at epochs by its
interpolation), with `OemHeader`, `OemSegment`, `OemMetadata` and the segments' list. `oem` writes a flight's:
its states at time tags that are whole multiples of `step` seconds of the message's time system, about a body in
GCRF (ICRF's axes) or in ITRF (the universe's body-fixed axes of the Earth), a new segment after each impulse. A
prediction's message, with its covariance, is `lunorbit.od`'s `Prediction.oem`.

`passes`, `pointing` and `fit_tle` take a flight, or with `universe=` (the station and the Earth's orientation are the
universe's) an `Oem`, an estimate or its prediction (`lunorbit.od`'s `OdResult` and `Prediction`, over the arc and to
the prediction's end). A flight or an estimate is sampled as `oem( flight )` does, a state a minute about the Earth,
which the message's interpolation carries between the tags; for several products of one long flight, make its message
once and give that. The station's passes are found to a millisecond, with the light time where asked
(`light_time='receive'` or `'transmit'`), each a `Pass` of `PassPoint`s. The flight's own events (`lunorbit.events`:
contacts with the bodies in the way, eclipses) are found on its steps instead and need no sampling.

A two-line element set is `Tle` (`Tle.read` its lines, `write` them; `state`, SGP4's orbit from it); `fit_tle` fits
SGP4's elements to the orbit and gives a `TleFit`: the TLE, and its position errors against the orbit.

The products' run files (what the command lines `lunorbit-passes`, `lunorbit-tle`, `lunorbit-events`
and `lunorbit-ephemeris` read) are run by `run_passes`, `run_tle`, `run_events` and `run_ephemeris`, each giving its
document as a dictionary; `read_*_result` reads one back, `*_schema` and `*_result_schema` are the files' and the
documents' JSON Schemas. A run file names a model file or another run's result, as the command line reads it.

Units are the engine's: km, km/s, s, rad; a TLE's fields are in the units its lines write them in.
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np

from ._lunorbit import Epoch
from ._lunorbit import _od as _native_od
from ._lunorbit import _products as _native
from ._lunorbit._od import OdResult, Prediction
from ._lunorbit._products import (
    Oem,
    OemHeader,
    OemMetadata,
    OemSegment,
    OemSegmentList,
    Pass,
    PassPoint,
    Tle,
    TleFit,
    ephemeris_result_schema,
    ephemeris_schema,
    events_result_schema,
    events_schema,
    passes_result_schema,
    passes_schema,
    read_ephemeris_result,
    read_events_result,
    read_passes_result,
    read_tle_result,
    run_ephemeris,
    run_events,
    run_passes,
    run_tle,
    tle_result_schema,
    tle_schema,
)
from ._lunorbit.trajectory import Flight
from ._lunorbit.universe import Station

__all__ = [
    "Oem",
    "OemHeader",
    "OemMetadata",
    "OemSegment",
    "OemSegmentList",
    "Pass",
    "PassPoint",
    "Tle",
    "TleFit",
    "ephemeris_result_schema",
    "ephemeris_schema",
    "events_result_schema",
    "events_schema",
    "fit_tle",
    "oem",
    "passes",
    "passes_result_schema",
    "passes_schema",
    "pointing",
    "read_ephemeris_result",
    "read_events_result",
    "read_passes_result",
    "read_tle_result",
    "run_ephemeris",
    "run_events",
    "run_passes",
    "run_tle",
    "tle_result_schema",
    "tle_schema",
]


def _earth(universe) -> str:
    """The universe's name for the Earth."""
    for body in universe.bodies:
        if body.name.upper() == "EARTH":
            return body.name
    raise ValueError("the universe has no body named Earth: the passes and a TLE are of an orbit about it")


def _itrf_axes(universe) -> str:
    """The universe's body-fixed axes of the Earth by the Earth orientation: what an OEM's ITRF is."""
    earth = _earth(universe)
    for axes in universe.axes:
        if axes.type == "body_fixed" and axes.body == earth and axes.model in (None, "itrf"):
            return axes.name
    raise ValueError(
        "frame 'ITRF' needs the universe's body-fixed axes of the Earth (type: body_fixed, body: "
        f"{earth}, model: itrf)"
    )


def oem(
    flight: Flight,
    start: Epoch | str | None = None,
    stop: Epoch | str | None = None,
    *,
    object_name: str,
    originator: str,
    step: float = 60.0,
    center: str = "Earth",
    frame: str = "GCRF",
    time_system: str = "UTC",
    object_id: str = "UNKNOWN",
    creation_date: str | None = None,
    interpolation_degree: int = 8,
    itrf_name: str = "ITRF2000",
    version: str = "3.0",
    comments: Sequence[str] = (),
) -> Oem:
    """A flight as an orbit ephemeris message: its states from `start` to `stop` (the flight's start and end where
    left out) at time tags that are whole multiples of `step` seconds (a whole number) of `time_system` (UTC, TAI, TT,
    GPS or TDB), about the body `center` along ICRF's axes (`frame='GCRF'`) or in the universe's body-fixed axes of
    the Earth (`frame='ITRF'`, REF_FRAME `itrf_name`, the velocity relative to them). Each state is `flight.state` at
    its tag. An impulse of the trajectory starts a new segment at the first tag at or after it; LAGRANGE interpolation
    of `interpolation_degree` (0: none; a short segment has a lower one). No covariance: a flight has none.
    `creation_date` (UTC, text) defaults to now. The flight holds its steps (`dense=True`) and covers the span in one
    run of arcs."""
    if frame not in ("GCRF", "ITRF"):
        raise ValueError(f"frame '{frame}': 'GCRF' or 'ITRF'")
    first = Epoch(flight.start.epoch if start is None else start)
    last = Epoch(flight.end.epoch if stop is None else stop)
    if not any(a <= first and last <= b for a, b in flight.span):
        runs = ", ".join(f"{a} to {b}" for a, b in flight.span)
        raise ValueError(f"the flight does not cover {first} to {last} in one run of arcs: it covers {runs}")
    axes = "icrf" if frame == "GCRF" else _itrf_axes(flight.universe)
    epochs = _native._oem_epochs(first, last, step=step, time_system=time_system)
    states = np.atleast_2d(flight.state(epochs, center=center, axes=axes))
    breaks = [flight.arcs[e.name].start.epoch for e in flight.trajectory.timeline if e.type == "impulse"]
    return _native._states_oem(
        states,
        first,
        last,
        step=step,
        time_system=time_system,
        center=center,
        frame=frame,
        itrf_name=itrf_name,
        object_name=object_name,
        originator=originator,
        object_id=object_id,
        creation_date=creation_date,
        version=version,
        interpolation_degree=interpolation_degree,
        comments=list(comments),
        breaks=breaks,
    )


def _estimated(orbit: OdResult | Prediction, universe) -> Oem:
    """An estimate's or a prediction's orbit as a flight's message: a state a minute, no covariance, a new segment after
    each impulse. Its state at an impulse is the one before it, where a flight's is the one after: the break comes just
    behind it, so that a tag there closes the segment before."""
    first, last = orbit.start if isinstance(orbit, OdResult) else orbit.arc_start, orbit.end
    grid = {"step": 60.0, "time_system": "UTC"}
    return _native._states_oem(
        np.atleast_2d(orbit.state(_native._oem_epochs(first, last, **grid))),
        first,
        last,
        **grid,
        center=_earth(universe),
        frame="GCRF",
        itrf_name="ITRF2000",
        object_name="ESTIMATE",
        originator="LUNORBIT",
        object_id="UNKNOWN",
        creation_date=None,
        version="3.0",
        interpolation_degree=8,
        comments=[],
        breaks=[epoch + 1e-9 for epoch in _native_od._impulse_epochs(orbit)],
    )


def _universe_of(orbit, universe):
    """The universe of an orbit: a flight's own, or the one given with a message or an estimate."""
    if isinstance(orbit, Flight):
        if universe is not None:
            raise TypeError("a flight brings its universe: leave `universe` out")
        return orbit.universe
    if not isinstance(orbit, (Oem, OdResult, Prediction)):
        raise TypeError(f"the orbit is a Flight, an Oem, an OdResult or a Prediction, not {type(orbit).__name__}")
    if universe is None:
        what = "an orbit ephemeris message" if isinstance(orbit, Oem) else f"an orbit given as {type(orbit).__name__}"
        raise TypeError(f"{what} needs `universe`: the station and the Earth's orientation are its")
    return universe


def _orbit(orbit, universe):
    """The message and the universe of an orbit: a flight, or with its universe a message or an estimate."""
    universe = _universe_of(orbit, universe)
    if isinstance(orbit, Flight):
        return oem(orbit, center=_earth(universe), object_name="FLIGHT", originator="LUNORBIT"), universe
    return orbit if isinstance(orbit, Oem) else _estimated(orbit, universe), universe


def _station(station: str | Station, universe) -> str:
    """A station's name: itself, or a `Station` that is one of the universe's."""
    if not isinstance(station, Station):
        return station
    if station.name not in universe.stations or universe.stations[station.name] != station:
        raise ValueError(f"the station '{station.name}' is not one of the universe's as it is given: add it to "
                         "`universe.stations` first")  # fmt: skip
    return station.name


def passes(
    orbit: Flight | Oem | OdResult | Prediction,
    station: str | Station,
    *,
    universe=None,
    start: Epoch | str | None = None,
    end: Epoch | str | None = None,
    step: float = 10.0,
    light_time: str = "none",
) -> list[Pass]:
    """A station's passes over an orbit, in time order: `orbit` a flight, or with `universe` an `Oem`, an
    `OdResult` or a `Prediction`; `station` one of the universe's, by its name or itself, on the Earth. A pass lasts
    while the spacecraft stands at or above the station's mask (constant, or by azimuth): its rise (`aos`) and set
    (`los`) are found to a millisecond from samples `step` seconds apart, with the highest elevation and the least
    range between them; one under way where the orbit (or the window `start` to `end`) begins or ends is cut there, and
    has no `aos` or `los`. `light_time`: 'none' (geometric), 'receive' (the station receives at the epoch what the
    spacecraft sent a light time before) or 'transmit'. No refraction. The universe needs its `earth_orientation`."""
    message, universe = _orbit(orbit, universe)
    station = _station(station, universe)
    return _native._passes(message, universe, station, start=start, end=end, step=step, light_time=light_time)


def pointing(
    orbit: Flight | Oem | OdResult | Prediction,
    station: str | Station,
    epochs,
    *,
    universe=None,
    light_time: str = "none",
) -> np.ndarray:
    """What a station sees of an orbit at epochs: a row an epoch of the azimuth (from north towards east) and the
    elevation [rad], the range [km], the range rate [km/s] (positive while the spacecraft recedes) and the light time
    [s]; `epochs` a list or a grid, each the station's epoch. `orbit`, `station`, `universe` and `light_time` as
    `passes` takes them. The station's mask is not applied: an elevation may be negative."""
    message, universe = _orbit(orbit, universe)
    station = _station(station, universe)
    return _native._pointing(message, universe, station, epochs, light_time=light_time)


def fit_tle(
    orbit: Flight | Oem | OdResult | Prediction,
    *,
    universe=None,
    epoch: Epoch | str | None = None,
    start: Epoch | str | None = None,
    end: Epoch | str | None = None,
    step: float = 60.0,
    estimate_bstar: bool = True,
    bstar: float = 0.0,
    max_iterations: int = 30,
    name: str = "",
    catalog: int = 99999,
    classification: str = "U",
    international_designator: str = "",
    element_set: int = 1,
    revolution: int = 0,
) -> TleFit:
    """SGP4's elements fitted to an orbit: the mean elements at `epoch` (the span's start where left out) that bring
    SGP4's positions closest to the orbit's at samples `step` seconds apart from `start` to `end` (the orbit's), with
    B* estimated, or held at `bstar`. `orbit` a flight, or with `universe` an `Oem`, an `OdResult` or a `Prediction`;
    the universe needs its `earth_orientation`. The TLE has the identifiers given (`name` its title line; the
    international designator as a TLE writes it, `26001A`, or in full, `2026-001A`). Two days of a low orbit are a good
    span: a day is too short for B*. The span stops at a break of the orbit's segments (a burn: `cut`). Near-Earth
    orbits alone (a period under 225 minutes)."""
    message, universe = _orbit(orbit, universe)
    return _native._fit_tle(
        message,
        universe,
        epoch=epoch,
        start=start,
        end=end,
        step=step,
        estimate_bstar=estimate_bstar,
        bstar=bstar,
        max_iterations=max_iterations,
        name=name,
        catalog=catalog,
        classification=classification,
        international_designator=international_designator,
        element_set=element_set,
        revolution=revolution,
    )
