# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Orbits: six numbers and a body's gm, the documents' orbits, Lambert's problem.

Two levels. With numbers in hand, a state [x, y, z, vx, vy, vz] in km and km/s about a body of gm `mu` [km^3/s^2]
has elements in a form named, and elements have a state; a row a state, 6 numbers or n x 6:

    import lunorbit as lo
    from lunorbit import orbits

    mu = 398600.4418
    el = orbits.elements( [7000.0, 0.0, 0.0, 0.0, 7.6, 1.0], mu )     # a, e, i, raan, aop, ta
    x = orbits.state( el, mu )
    orbits.elements( x, mu, "equinoctial" )                           # p, f, g, h, k, L
    orbits.period( el[0], mu )

The equator is the x-y plane of the axes the state is given in; angles in radians. A flight's elements in named
axes are its functions (`flight.value( "Earth.semi_major_axis(equator)", epochs )`).

With a universe, an orbit of a document (`KeplerianOrbit`, `CartesianOrbit`, `AsymptoteOrbit`: what a control point
is written in) gives its state at an epoch, about any body along any axes:

    orbit = orbits.KeplerianOrbit.of( el, center="Earth", frame="icrf" )
    orbit.state( universe, "2026-03-01T00:00:00 UTC" )

`rtn` gives a state's difference from another along that one's radial, transverse and normal axes: two flights
compared along the track.

`sun_synchronous` gives the Earth orbit asked for by its height or its repeating ground track and the local time of its
node, to fly; `sun_synchronous_inclination` and `repeating_axis` are its numbers alone, `local_time` and `node_at` a
node's local solar time and the node of one.

`lambert` gives the conic between two positions in a time, `porkchop` the transfers between two bodies over a grid
of departures and arrivals, `patched_conic` the textbook's direct transfer between two bodies on circles.
"""

from __future__ import annotations

import dataclasses
import math
from collections.abc import Sequence

import numpy as np

from ._earth_orbits import (
    EARTH_ROTATION,
    MEAN_SUN,
    local_time,
    node_at,
    repeating_axis,
    sun_synchronous,
    sun_synchronous_inclination,
)
from ._lunorbit import Epoch
from ._lunorbit import _orbits as _native
from ._lunorbit._orbits import AsymptoteOrbit, CartesianOrbit, KeplerianOrbit, LambertSolution
from ._patched_conic import PatchedConic, patched_conic, sphere_of_influence

__all__ = [
    "EARTH_ROTATION",
    "FORMS",
    "MEAN_SUN",
    "AsymptoteOrbit",
    "CartesianOrbit",
    "KeplerianOrbit",
    "LambertSolution",
    "PatchedConic",
    "Porkchop",
    "anomaly",
    "apsides",
    "elements",
    "lambert",
    "lambert_solutions",
    "local_time",
    "mean_argument_of_latitude",
    "mean_elements",
    "mean_motion",
    "node_at",
    "osculating_state",
    "patched_conic",
    "period",
    "porkchop",
    "repeating_axis",
    "rtn",
    "rtn_axes",
    "secular_rates",
    "sphere_of_influence",
    "state",
    "sun_synchronous",
    "sun_synchronous_inclination",
]

#: Each form's six columns: `keplerian` (a, e, i, raan, aop, ta), `equinoctial` (p, f, g, h, k, L: the modified
#: equinoctial elements), `circular` (a, ex = e cos aop, ey = e sin aop, i, raan, u = aop + ta).
FORMS: dict[str, tuple[str, ...]] = _native._forms()


def _rows(values, width: int, what: str) -> tuple[np.ndarray, bool]:
    """`values` as rows of `width` numbers, and whether it was one row alone."""
    a = np.asarray(values, dtype=np.float64)
    if a.ndim == 1 and a.shape[0] == width:
        return np.ascontiguousarray(a.reshape(1, width)), True
    if a.ndim == 2 and a.shape[1] == width:
        return np.ascontiguousarray(a), False
    raise ValueError(f"{what} is {width} numbers, or n x {width}: got an array of shape {a.shape}")


def _number(out: np.ndarray):
    """An array of no dimension as a float."""
    return float(out) if out.ndim == 0 else out


def elements(state, mu: float, form: str = "keplerian") -> np.ndarray:
    """The elements of the state [x, y, z, vx, vy, vz] (km, km/s) about a body of gm `mu` [km^3/s^2], in the form
    named (`FORMS` has each form's columns); 6 numbers, or n x 6 for n x 6.

    `keplerian`: a [km] (negative on a hyperbola), e, i, raan, aop, ta; on a circle aop is 0 and ta the argument of
    latitude, on an equatorial orbit the node is what rounding gives: the state reads back all the same.
    `equinoctial`: p [km], f, g, h, k, L, for any orbit but one of i = 180 deg. `circular`: a, ex, ey, i, raan, u, for
    near-circular orbits. Angles in radians within (-pi, pi], i within [0, pi]. The parabola has no semi-major axis:
    `equinoctial` holds it.
    """
    rows, single = _rows(state, 6, "a state")
    out = _native._elements(rows, float(mu), form)
    return out[0] if single else out


def state(elements, mu: float, form: str = "keplerian") -> np.ndarray:
    """The state [x, y, z, vx, vy, vz] (km, km/s) of elements in the form named: the inverse of `elements`.
    Angles with any number of turns."""
    rows, single = _rows(elements, 6, "a row of elements")
    out = _native._state(rows, float(mu), form)
    return out[0] if single else out


def anomaly(value, e, of: str = "mean", to: str = "true"):
    """An anomaly [rad] of an orbit of eccentricity `e` as another: `true`, `eccentric` (the hyperbolic anomaly
    beyond e = 1) or `mean`. Kepler's equation by Newton's method, to rounding. Numbers or arrays (broadcast); an
    ellipse's anomalies are given back within (-pi, pi]."""
    v, ecc = np.broadcast_arrays(np.asarray(value, dtype=np.float64), np.asarray(e, dtype=np.float64))
    out = _native._anomaly(np.ascontiguousarray(v.ravel()), np.ascontiguousarray(ecc.ravel()), of, to)
    return _number(out.reshape(v.shape))


def _ellipse(a, mu: float) -> np.ndarray:
    a = np.asarray(a, dtype=np.float64)
    if not mu > 0.0:
        raise ValueError(f"mu {mu} km^3/s^2 must be positive")
    return a


def period(a, mu: float):
    """An ellipse's period 2 pi sqrt( a^3 / mu ) [s], from its semi-major axis [km]."""
    a = _ellipse(a, mu)
    if np.any(~(a > 0.0)):
        raise ValueError("period: an ellipse's semi-major axis is positive (a hyperbola has no period)")
    return _number(2.0 * math.pi * np.sqrt(a**3 / mu))


def mean_motion(a, mu: float):
    """The mean motion sqrt( mu / |a|^3 ) [rad/s]: an ellipse's or a hyperbola's (a negative)."""
    a = _ellipse(a, mu)
    if np.any(a == 0.0):
        raise ValueError("mean_motion: the semi-major axis is not zero")
    return _number(np.sqrt(mu / np.abs(a) ** 3))


def apsides(a, e):
    """The periapsis' and the apoapsis' radius [km] of a [km] and e: a hyperbola (a negative, e above 1) has no
    apoapsis, infinity."""
    a, e = np.broadcast_arrays(np.asarray(a, dtype=np.float64), np.asarray(e, dtype=np.float64))
    if np.any(~(((a > 0.0) & (e >= 0.0) & (e < 1.0)) | ((a < 0.0) & (e > 1.0)))):
        raise ValueError("apsides: an ellipse (a > 0, e < 1) or a hyperbola (a < 0, e > 1)")
    with np.errstate(invalid="ignore"):
        apoapsis = np.where(e < 1.0, a * (1.0 + e), np.inf)
    return _number(a * (1.0 - e)), _number(apoapsis)


def secular_rates(a, e, i, *, mu: float, j2: float, radius: float):
    """J2's first-order secular rates [rad/s] of an ellipse's node, argument of perigee and mean anomaly (the last
    with the mean motion), from a [km], e and i [rad]; `j2` unnormalised (1.0826e-3 for the Earth) and the field's
    `radius` [km]."""
    a, e, i = np.broadcast_arrays(*(np.asarray(v, dtype=np.float64) for v in (a, e, i)))
    if not mu > 0.0 or not radius > 0.0:
        raise ValueError(f"secular_rates: mu {mu} km^3/s^2 and radius {radius} km must be positive")
    if np.any(~((a > 0.0) & (e >= 0.0) & (e < 1.0))):
        raise ValueError("secular_rates: an ellipse (a > 0, e < 1)")
    n = np.sqrt(mu / a**3)
    k = j2 * (radius / (a * (1.0 - e * e))) ** 2
    cos_i = np.cos(i)
    node = -1.5 * n * k * cos_i
    perigee = 0.75 * n * k * (5.0 * cos_i * cos_i - 1.0)
    mean = n * (1.0 + 0.75 * k * np.sqrt(1.0 - e * e) * (3.0 * cos_i * cos_i - 1.0))
    return _number(node), _number(perigee), _number(mean)


def mean_elements(state, mu: float, *, j2: float, radius: float) -> np.ndarray:
    """The Eckstein-Ustinov mean elements of the state: J2's short-period terms removed (`j2` unnormalised, the
    field's `radius` [km]). Six numbers a row: a, ex, ey, i, raan and the mean argument of latitude aop + M. For
    near-circular orbits. The state's x-y plane must be the equator J2 is about: the Earth's equator of date (a
    flight's states along axes of the universe's type `equator`); ICRF's x-y plane for dynamics with the `zonal_j2`
    force, whose pole is ICRF's z."""
    rows, single = _rows(state, 6, "a state")
    out = _native._mean_elements(rows, float(mu), float(j2), float(radius))
    return out[0] if single else out


def osculating_state(mean, mu: float, *, j2: float, radius: float) -> np.ndarray:
    """The state of Eckstein-Ustinov mean elements (a, ex, ey, i, raan, aop + M): the inverse of `mean_elements`."""
    rows, single = _rows(mean, 6, "a row of mean elements")
    out = _native._osculating_state(rows, float(mu), float(j2), float(radius))
    return out[0] if single else out


def mean_argument_of_latitude(circular):
    """aop + M [rad] of `circular` elements (a, ex, ey, i, raan, u), without aop on its own: what stays defined
    on a circle."""
    rows, single = _rows(circular, 6, "a row of circular elements")
    out = _native._mean_argument_of_latitude(rows)
    return float(out[0]) if single else out


def rtn_axes(state) -> np.ndarray:
    """A state's radial, transverse and normal axes: the 3 x 3 matrix whose rows they are (n x 3 x 3 of n states), in
    the axes the state is given in. R = r / |r| points away from the centre, N = r x v / |r x v| along the orbit's
    momentum, and T = N x R completes them (along the velocity on a circle). `rtn_axes( x ) @ d` is a vector d
    along them."""
    rows, single = _rows(state, 6, "a state")
    r, v = rows[:, :3], rows[:, 3:]
    momentum = np.cross(r, v)
    size = np.linalg.norm(momentum, axis=1, keepdims=True)
    if not np.all(size > 0.0):
        raise ValueError("rtn_axes: a state whose position and velocity are along one line has no orbit plane")
    radial = r / np.linalg.norm(r, axis=1, keepdims=True)
    normal = momentum / size
    out = np.stack([radial, np.cross(normal, radial), normal], axis=1)
    return out[0] if single else out


def rtn(state, reference) -> np.ndarray:
    """A state's difference from a reference along the reference's radial, transverse and normal axes: [dR, dT, dN] in
    km, then the inertial velocities' difference along the same axes [km/s]. Both about one centre in one set of axes;
    6 numbers or n x 6 each, a reference alone standing for every row."""
    rows, single = _rows(state, 6, "a state")
    about, one = _rows(reference, 6, "a reference")
    if not one and single:
        rows = np.broadcast_to(rows, about.shape)
    elif not one and len(rows) != len(about):
        raise ValueError(f"rtn: {len(rows)} states and {len(about)} references")
    axes = np.broadcast_to(rtn_axes(about), (len(rows), 3, 3))
    d = rows - about
    out = np.concatenate([np.einsum("nij,nj->ni", axes, d[:, :3]), np.einsum("nij,nj->ni", axes, d[:, 3:])], axis=1)
    return out[0] if single and one else out


def _three(values, what: str) -> np.ndarray:
    a = np.asarray(values, dtype=np.float64)
    if a.shape[-1:] != (3,) or a.ndim not in (1, 2):
        raise ValueError(f"{what} is 3 numbers, or n x 3: got an array of shape {a.shape}")
    return a


def lambert(r1, r2, tof, mu: float, *, revolutions: int = 0, path: str = "low", prograde: bool = True,
            threads: int = 1) -> tuple[np.ndarray, np.ndarray]:
    """Lambert's problem: the velocities ( v1, v2 ) [km/s] at the positions r1 and r2 [km] of the conic about a body
    of gm `mu` that takes `tof` [s] from one to the other, with `revolutions` full revolutions on the `low` or the
    `high` path of that count's pair (one path without a revolution), its angular momentum along +z where `prograde`.

    Rows in, rows out: 3 numbers each and one time, or n x 3 with n times (a single position or time is every
    row's), on `threads` threads. One problem without a solution is an `Error`; among many its rows are NaN.
    """
    if path not in ("low", "high"):
        raise ValueError(f"lambert: the path is 'low' or 'high', not {path!r}")
    a, b, t = _three(r1, "r1"), _three(r2, "r2"), np.asarray(tof, dtype=np.float64)
    if t.ndim > 1:
        raise ValueError(f"lambert: the times are a number or a row, not an array of shape {t.shape}")
    low = path == "low"
    if a.ndim == 1 and b.ndim == 1 and t.ndim == 0:
        return _native._lambert_one(a, b, float(t), float(mu), int(revolutions), low, bool(prograde))
    n = max(a.shape[0] if a.ndim == 2 else 1, b.shape[0] if b.ndim == 2 else 1, t.shape[0] if t.ndim == 1 else 1)
    try:
        a, b, t = np.broadcast_to(a, (n, 3)), np.broadcast_to(b, (n, 3)), np.broadcast_to(t, (n,))
    except ValueError:
        raise ValueError("lambert: as many rows of r1 as of r2, and as many times") from None
    return _native._lambert_rows(np.ascontiguousarray(a), np.ascontiguousarray(b), np.ascontiguousarray(t),
                                 float(mu), int(revolutions), low, bool(prograde), int(threads))


def lambert_solutions(r1, r2, tof: float, mu: float, *, revolutions: int = 0,
                      prograde: bool = True) -> list[LambertSolution]:
    """Every solution of one Lambert problem with up to `revolutions` full revolutions: the direct one, then a low
    and a high path for each count the time allows."""
    return _native._lambert_solutions(np.asarray(r1, dtype=np.float64), np.asarray(r2, dtype=np.float64), float(tof),
                                      float(mu), int(revolutions), bool(prograde))


@dataclasses.dataclass(frozen=True)
class Porkchop:
    """The direct transfers between two bodies over departures and arrivals (`porkchop`): arrays with a row a
    departure and a column an arrival, NaN where the arrival is not after the departure or no conic was found."""

    departure: str
    arrival: str
    center: str
    departures: Sequence[Epoch]
    arrivals: Sequence[Epoch]
    time_of_flight: np.ndarray  #: [s], n x m
    v_departure: np.ndarray  #: the transfer's velocity less the departure body's, ICRF [km/s], n x m x 3
    v_arrival: np.ndarray  #: the transfer's velocity less the arrival body's, ICRF [km/s], n x m x 3

    @property
    def c3(self) -> np.ndarray:
        """The departure's characteristic energy |v_departure|^2 [km^2/s^2]."""
        return np.sum(self.v_departure**2, axis=-1)

    @property
    def v_infinity(self) -> np.ndarray:
        """The arrival's excess speed |v_arrival| [km/s]."""
        return np.linalg.norm(self.v_arrival, axis=-1)

    def best(self, by: str = "c3") -> tuple[int, int]:
        """The indices ( departure, arrival ) of the least `c3` or `v_infinity`."""
        if by not in ("c3", "v_infinity"):
            raise ValueError(f"Porkchop.best: by 'c3' or 'v_infinity', not {by!r}")
        values = getattr(self, by)
        if np.all(np.isnan(values)):
            raise ValueError("Porkchop.best: no transfer in the grid")
        i, j = np.unravel_index(np.nanargmin(values), values.shape)
        return int(i), int(j)


def _tdb_seconds(epochs, reference: Epoch) -> np.ndarray:
    return np.array([Epoch(e).tdb() - reference for e in epochs], dtype=np.float64)


def porkchop(universe, departure: str, arrival: str, departures, arrivals, *, center: str = "Sun",
             prograde: bool = True, threads: int = 1) -> Porkchop:
    """The direct transfers (no full revolution) from the body `departure` at each of the epochs `departures` to the
    body `arrival` at each of `arrivals`, as conics about `center`: a `Porkchop`. The bodies' states are the
    universe's ephemerides' (`Universe.state`), the gm the centre's; the universe resolved."""
    gm = universe.bodies[center].gm
    if gm is None:
        raise ValueError(f"porkchop: {center} has no gm: resolve the universe (Universe.load, resolved)")
    departures, arrivals = list(departures), list(arrivals)
    if not departures or not arrivals:
        raise ValueError("porkchop: at least one departure and one arrival")
    leaving = np.asarray(universe.state(departure, departures, center=center))
    arriving = np.asarray(universe.state(arrival, arrivals, center=center))
    reference = Epoch(departures[0]).tdb()
    tof = _tdb_seconds(arrivals, reference)[None, :] - _tdb_seconds(departures, reference)[:, None]
    n, m = tof.shape
    after = tof > 0.0
    i, j = np.nonzero(after)
    v1 = np.full((n, m, 3), np.nan)
    v2 = np.full((n, m, 3), np.nan)
    if i.size:
        v1[i, j], v2[i, j] = _native._lambert_rows(
            np.ascontiguousarray(leaving[i, :3]), np.ascontiguousarray(arriving[j, :3]),
            np.ascontiguousarray(tof[i, j]), float(gm), 0, True, bool(prograde), int(threads))
    return Porkchop(
        departure=departure, arrival=arrival, center=center, departures=departures, arrivals=arrivals,
        time_of_flight=np.where(after, tof, np.nan), v_departure=v1 - leaving[:, None, 3:],
        v_arrival=v2 - arriving[None, :, 3:])
