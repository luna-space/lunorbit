# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Orbits by their purpose, re-exported by lunorbit.orbits: the sun-synchronous inclination, the semi-major axis of a
repeating ground track, the local solar time of a node and the node of a local time, and the sun-synchronous orbit
asked for by its height or its repeat and its local time."""

# Spec 0042 section 4.12.

from __future__ import annotations

import math
import re

import numpy as np

from ._lunorbit import Epoch
from ._lunorbit import _orbits as _native
from ._lunorbit._orbits import KeplerianOrbit

#: The Earth rotation angle's rate [rad/s of UT1]: a turn in a sidereal day of 86164.0989 s (IERS Conventions 2010).
EARTH_ROTATION: float = 2.0 * math.pi * 1.00273781191135448 / 86400.0

#: The mean Sun's rate in axes that do not rotate [rad/s]: the Earth's rotation less a turn a day, 0.9856123 degrees a
#: day. A node that moves at it keeps its mean local solar time.
MEAN_SUN: float = 2.0 * math.pi * 0.00273781191135448 / 86400.0

# The Earth's J2, unnormalised, for a universe whose Earth gives none (its field of harmonics has its own): the digits
# that the fields since 1996 agree on.
_EARTH_J2 = 1.082626e-3


def _number(out):
    """An array of no dimension as a float."""
    return float(out) if np.ndim(out) == 0 else out


def _checked(what: str, mu: float, j2: float, radius: float) -> None:
    if not mu > 0.0 or not radius > 0.0:
        raise ValueError(f"{what}: mu {mu} km^3/s^2 and radius {radius} km must be positive")
    if not j2 > 0.0:
        raise ValueError(f"{what}: j2 {j2} must be positive, unnormalised (the Earth's is 1.0826e-3)")


def _inclination(a, e, mu: float, j2: float, radius: float, rate: float) -> np.ndarray:
    """cos i of the node rate; beyond 1 in size where no inclination has it."""
    kappa = j2 * (radius / (a * (1.0 - e * e))) ** 2
    return -rate / (1.5 * np.sqrt(mu / a**3) * kappa)


def _largest_axis(e, mu: float, j2: float, radius: float, rate: float):
    """The semi-major axis beyond which no inclination has that node rate."""
    return (1.5 * math.sqrt(mu) * j2 * radius**2 / (abs(rate) * (1.0 - e * e) ** 2)) ** (2.0 / 7.0)


def sun_synchronous_inclination(a, e=0.0, *, mu: float, j2: float, radius: float, rate: float = MEAN_SUN):
    """The inclination [rad] at which J2 turns an ellipse's node at `rate` [rad/s], the mean Sun's by default: the
    sun-synchronous one, whose node keeps its local solar time. From the mean a [km] and e; `j2` unnormalised
    (1.0826e-3 for the Earth) and the field's `radius` [km], J2's first-order rate as `secular_rates` gives it. Numbers
    or arrays. An orbit too high for J2 to turn it that fast (a circle beyond 12 353 km about the Earth) is a
    `ValueError`. About another body, `rate` is its mean motion about the Sun."""
    _checked("sun_synchronous_inclination", mu, j2, radius)
    a, e = np.broadcast_arrays(np.asarray(a, dtype=np.float64), np.asarray(e, dtype=np.float64))
    if np.any(~((a > 0.0) & (e >= 0.0) & (e < 1.0))):
        raise ValueError("sun_synchronous_inclination: an ellipse (a > 0, e < 1)")
    cos_i = _inclination(a, e, mu, j2, radius, rate)
    if np.any(~(np.abs(cos_i) <= 1.0)):
        worst = np.unravel_index(int(np.argmax(np.abs(cos_i))), cos_i.shape)
        limit = float(_largest_axis(e[worst], mu, j2, radius, rate))
        raise ValueError(
            f"sun_synchronous_inclination: no inclination turns the node at {rate:.6g} rad/s from a = "
            f"{float(a[worst]):.1f} km, e = {float(e[worst]):g}: the semi-major axis is at most {limit:.1f} km there"
        )
    return _number(np.arccos(cos_i))


def repeating_axis(revolutions, days, i=None, e=0.0, *, mu: float, j2: float, radius: float,
                   rotation: float = EARTH_ROTATION, rate: float = MEAN_SUN):
    """The mean semi-major axis [km] of an orbit whose ground track closes after `revolutions` from node to node in
    `days` days of the node, the turns of the body under the orbit's plane: 227 in 15 repeats every 15 days. At the
    inclination `i` [rad]; left out, at the sun-synchronous one of each semi-major axis (its node at `rate` [rad/s],
    its days then mean solar days). `j2`, `radius` as `secular_rates`, whose first-order rates these are; `rotation`
    the body's [rad/s]. Numbers or arrays."""
    _checked("repeating_axis", mu, j2, radius)
    if not rotation > 0.0:
        raise ValueError(f"repeating_axis: the body's rotation {rotation} rad/s must be positive")
    turns, days, e = np.broadcast_arrays(*(np.asarray(v, dtype=np.float64) for v in (revolutions, days, e)))
    if np.any(~((turns > 0.0) & (days > 0.0) & (e >= 0.0) & (e < 1.0))):
        raise ValueError("repeating_axis: revolutions and days are positive, and the orbit an ellipse (e < 1)")
    if i is not None:
        turns, days, e, i = np.broadcast_arrays(turns, days, e, np.asarray(i, dtype=np.float64))
    # revolutions ( rotation - node' ) = days ( perigee' + anomaly' ), solved for the mean motion in the mean anomaly's
    # rate with J2's parts at the last semi-major axis: each step gains a factor of the order of J2.
    a = np.cbrt(mu / (turns * rotation / days) ** 2)
    eta = np.sqrt(1.0 - e * e)
    for _ in range(60):
        kappa = j2 * (radius / (a * eta * eta)) ** 2
        n = np.sqrt(mu / a**3)
        if i is None:
            cos_i = _inclination(a, e, mu, j2, radius, rate)
            node = np.full(a.shape, rate)
        else:
            cos_i = np.cos(i)
            node = -1.5 * n * kappa * cos_i
        perigee = 0.75 * n * kappa * (5.0 * cos_i**2 - 1.0)
        motion = (turns * (rotation - node) / days - perigee) / (1.0 + 0.75 * kappa * eta * (3.0 * cos_i**2 - 1.0))
        with np.errstate(invalid="ignore"):
            after = np.cbrt(mu / motion**2)
        step = np.abs(after - a)
        a = after
        if np.all(step <= 4e-16 * a) or not np.all(np.isfinite(a)):
            break
    # The last bit may go back and forth; what is left beyond it has not converged.
    if not np.all(np.isfinite(a)) or np.any(step > 1e-12 * a):
        raise ValueError("repeating_axis: no semi-major axis found: J2's rates are no small part of the motion there")
    if i is None:
        sun_synchronous_inclination(a, e, mu=mu, j2=j2, radius=radius, rate=rate)  # refused beyond its limit
    return _number(a)


def _earth(universe):
    """The universe's Earth."""
    for body in universe.bodies:
        if body.name.upper() == "EARTH":
            return body
    raise ValueError("the universe has no body named Earth: a local solar time is of a place under its sky")


def _hours(value) -> np.ndarray:
    """A local time as hours of the day: a number, or text, '10:30' or '10:30:15'."""
    if isinstance(value, str):
        m = re.fullmatch(r"\s*(\d{1,2}):([0-5]\d)(?::([0-5]\d(?:\.\d*)?))?\s*", value)
        if m is None or int(m[1]) > 23:
            raise ValueError(f"'{value}' is not a local time: 'HH:MM' or 'HH:MM:SS', or hours as a number")
        return np.asarray(int(m[1]) + int(m[2]) / 60.0 + float(m[3] or 0.0) / 3600.0)
    hours = np.asarray(value, dtype=np.float64)
    if np.any(~((hours >= 0.0) & (hours < 24.0))):
        raise ValueError(f"a local time is hours from 0 to 24 (24 not among them), not {value}")
    return hours


def _sky(universe, epoch, axes: str, apparent: bool, dynamics: str | None):
    """At each epoch: the angle [rad] that local times count from, so that a longitude less it is 0 h, and the rotation
    from `axes` into ITRF; whether the epoch was one alone."""
    single = isinstance(epoch, (str, Epoch)) or not hasattr(epoch, "__len__")
    epochs = [Epoch(epoch)] if single else epoch
    _earth(universe)
    ut1, itrf = _native._earth_rotation(universe, epochs, dynamics)
    if apparent:
        names = {b.name.upper(): b.name for b in universe.bodies}
        if "SUN" not in names:
            raise ValueError("an apparent local time needs the universe's Sun: a body of that name, and its ephemeris")
        sun = np.asarray(universe.state(names["SUN"], epochs, center=_earth(universe).name))[:, :3]
        sun = np.einsum("nij,nj->ni", itrf, sun)
        midnight = np.arctan2(sun[:, 1], sun[:, 0]) + math.pi
    else:
        midnight = -ut1 * (2.0 * math.pi / 86400.0)
    if axes != "icrf":
        itrf = itrf @ np.asarray(universe.rotation(axes, "icrf", epochs, dynamics=dynamics))
    return midnight, itrf, single


def local_time(universe, epoch, node, *, axes: str = "icrf", apparent: bool = False, dynamics: str | None = None):
    """The local solar time [h, from 0 to 24] under a direction at an epoch: the one at the angle `node` [rad] from x in
    the x-y plane of `axes` (icrf, or the universe's: for an orbit's node, the axes its elements are in), such as an
    ascending node's. Mean solar time: UT1 and the direction's longitude in ITRF, 15 degrees an hour. `apparent=True`:
    the Sun's own, from its direction (the universe's ephemerides), up to a quarter of an hour from the mean one over
    the year. A list or a grid of epochs, an array of nodes, or as many of each. The universe needs its
    `earth_orientation`, read through `dynamics` (the first by default), whose span holds the epochs."""
    midnight, itrf, single = _sky(universe, epoch, axes, apparent, dynamics)
    node = np.asarray(node, dtype=np.float64)
    try:
        angle, _ = np.broadcast_arrays(node, midnight) if not single else (node, None)
    except ValueError:
        raise ValueError(f"local_time: {node.shape[0]} nodes and {len(midnight)} epochs") from None
    if single:
        midnight, itrf = midnight[0], itrf[0]
    x = itrf[..., 0, 0] * np.cos(angle) + itrf[..., 0, 1] * np.sin(angle)
    y = itrf[..., 1, 0] * np.cos(angle) + itrf[..., 1, 1] * np.sin(angle)
    hours = (np.arctan2(y, x) - midnight) * (12.0 / math.pi)
    hours = hours - 24.0 * np.floor(hours / 24.0)
    return _number(np.where(hours >= 24.0, 0.0, hours))


def node_at(universe, epoch, local_time, *, axes: str = "icrf", apparent: bool = False, dynamics: str | None = None):
    """The angle [rad, in (-pi, pi]] in the x-y plane of `axes` of the direction under which it is `local_time` at an
    epoch: the node of an orbit asked for by its local time, `local_time`'s inverse with the same settings. Hours as a
    number (or an array), or text: '10:30', '10:30:15'."""
    hours = _hours(local_time)
    midnight, itrf, single = _sky(universe, epoch, axes, apparent, dynamics)
    if single:
        midnight, itrf = midnight[0], itrf[0]
    try:
        longitude = hours * (math.pi / 12.0) + midnight
    except ValueError:
        raise ValueError(f"node_at: {hours.shape[0]} local times and {len(midnight)} epochs") from None
    # Of the plane's directions the one over that longitude: no part across the meridian, and not the opposite one.
    s, c = np.sin(longitude), np.cos(longitude)
    u = itrf[..., 1, 0] * c - itrf[..., 0, 0] * s
    v = itrf[..., 1, 1] * c - itrf[..., 0, 1] * s
    out = np.arctan2(-u, v)
    along = (itrf[..., 0, 0] * c + itrf[..., 1, 0] * s) * np.cos(out) + (
        itrf[..., 0, 1] * c + itrf[..., 1, 1] * s) * np.sin(out)
    out = np.where(along < 0.0, np.where(out > 0.0, out - math.pi, out + math.pi), out)
    return _number(out)


def sun_synchronous(universe, epoch, *, axes: str, local_time, height: float | None = None,
                    semi_major_axis: float | None = None, repeat: tuple[float, float] | None = None,
                    descending: bool = False, apparent: bool = False, eccentricity: float = 0.0,
                    argument_of_perigee: float = 0.0, argument_of_latitude: float = 0.0,
                    dynamics: str | None = None) -> KeplerianOrbit:
    """The sun-synchronous orbit about the Earth asked for, to fly from `epoch`: its plane turned by J2 at the mean
    Sun's rate, its ascending node (`descending=True`: its descending one) at the local time `local_time` at the epoch
    (`node_at`'s: hours or '10:30', mean solar or `apparent`).

    One of: `height` [km], its mean semi-major axis above the Earth's `radius`; `semi_major_axis` [km], the mean one;
    `repeat`, the revolutions and the days after which its ground track closes, (227, 15). Near-circular: a mean
    `eccentricity` and `argument_of_perigee` [rad]. At the epoch the spacecraft is at the mean `argument_of_latitude`
    [rad] from the ascending node.

    `axes` is the equator J2 is about: the universe's axes of the type `equator` where its dynamics has the Earth's
    field of harmonics, icrf where it has the `zonal_j2` force. What is asked for is the mean orbit's; the
    `KeplerianOrbit` given has the osculating elements (J2's short-period terms added, `osculating_state`), every value
    fixed. J2's first-order rates alone: the field's other harmonics, drag, the Sun and the Moon move the node and the
    track from there over weeks, and a flight shows by how much."""
    asked = {"height": height, "semi_major_axis": semi_major_axis, "repeat": repeat}
    given = [name for name, value in asked.items() if value is not None]
    if len(given) != 1:
        raise ValueError(f"sun_synchronous: give one of height, semi_major_axis and repeat, not "
                         f"{' and '.join(given) or 'none'}")
    earth = _earth(universe)
    if axes != "icrf":
        named = universe.axes[axes]
        if named.type != "equator" or named.body != earth.name:
            raise ValueError(f"sun_synchronous: the axes '{axes}' are not the equator J2 is about: axes of the type "
                             f"'equator' of {earth.name}, or icrf for a dynamics with zonal_j2")
    if earth.gm is None or earth.radius is None:
        raise ValueError(f"sun_synchronous: {earth.name} has no gm or no radius: resolve the universe (Universe.load, "
                         "resolved)")
    field = {"mu": earth.gm, "j2": _EARTH_J2 if earth.j2 is None else earth.j2, "radius": earth.radius}
    if repeat is not None:
        revolutions, days = repeat
        a = repeating_axis(revolutions, days, e=eccentricity, **field)
    else:
        a = float(semi_major_axis) if height is None else earth.radius + float(height)
    inclination = sun_synchronous_inclination(a, eccentricity, **field)
    if a * (1.0 - eccentricity) <= earth.radius:
        raise ValueError(f"sun_synchronous: the perigee is {a * (1.0 - eccentricity) - earth.radius:.1f} km above the "
                         "Earth's radius")
    node = node_at(universe, epoch, local_time, axes=axes, apparent=apparent, dynamics=dynamics)
    if descending:
        node += math.pi
    mean = [a, eccentricity * math.cos(argument_of_perigee), eccentricity * math.sin(argument_of_perigee), inclination,
            node, argument_of_latitude]
    state = _native._osculating_state(np.array([mean]), **field)
    return KeplerianOrbit.of(_native._elements(state, field["mu"], "keplerian")[0], center=earth.name, frame=axes)
