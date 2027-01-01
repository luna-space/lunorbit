#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Reference data for the orbit events (spec 0024 tests 1 to 4).

Writes, into data/:

- orbit_events.oem: a two-body orbit known in closed form (low and sun-synchronous: 434 km, 97.6 degrees), six hours
  every 30 s in GCRF, time system TDB, Lagrange degree 8;
- orbit_events_reference.txt: on that orbit, in seconds from its start, the contacts of every eclipse (penumbra
  start, umbra start, umbra end, penumbra end: zeros of spec 0024 (3)), the node crossings with their longitude,
  local apparent solar time and beta angle ((4) to (7)), the orbits from ascending node to ascending node with their
  time in eclipse and in the umbra, and at some epochs the ground point ((8), (9)): geodetic latitude, longitude and
  height, and the fraction of the Sun's disc in view.

Independent of lunorbit: the orbit is evaluated in closed form (not interpolated), the Sun is CSPICE's through SpiceyPy
(geometric, J2000 axes), the apparent discs and their overlap are written here with NumPy, the zeros are SciPy's
brentq (to 1e-10 s), ITRS comes from ERFA's IAU 2006/2000A CIO-based matrix with the EOP of the 2026 excerpt (as
gen_light_time_reference.py), the geodetic coordinates are ERFA's eraGc2gd on WGS84.

    cd oracle/independent && ../../.venv-oracle/bin/python gen_orbit_events_reference.py
"""

import math
import os

import erfa
import numpy as np
import spiceypy as sp
from scipy.optimize import brentq

from gen_earth_orientation_reference import EXCERPTS, read_excerpt
from gen_light_time_reference import DEGREE, T0, itrs_to_gcrs, kepler_state, tag

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
SPK = os.path.join(HERE, "..", "cache", "de432s.bsp")
R_SUN = 695700.0  # km
R_EARTH = 6378.137  # km
ELEMENTS = (6812.137, 0.001, 97.6, 90.0, 0.0, 10.0)  # a [km], e, i, node, argument of perigee, mean anomaly [deg]
STEP = 30.0
SPAN = 21600.0
GRID = 10.0


def sun(dt):
    """The Sun relative to the Earth's centre [km], J2000 axes, geometric; dt in seconds from T0."""
    position, _ = sp.spkpos("SUN", T0 + dt - 43200.0, "J2000", "NONE", "EARTH")
    return np.asarray(position)


def discs(dt):
    """Spec 0024 (2): the apparent radii of the Sun and the Earth and their separation, from the satellite."""
    r = kepler_state(ELEMENTS, dt)[:3]
    u, w = sun(dt) - r, -r
    a = math.asin(R_SUN / np.linalg.norm(u))
    b = math.asin(R_EARTH / np.linalg.norm(w))
    c = math.atan2(np.linalg.norm(np.cross(u, w)), float(u @ w))
    return a, b, c


def outer(dt):
    a, b, c = discs(dt)
    return c - (a + b)


def inner(dt):
    a, b, c = discs(dt)
    return c - abs(b - a)


def sun_fraction(dt):
    """The fraction of the Sun's disc the Earth leaves in view: two flat discs' overlap."""
    a, b, c = discs(dt)
    if c >= a + b:
        return 1.0
    if c <= b - a:
        return 0.0
    if c <= a - b:
        return 1.0 - b * b / (a * a)
    lens = (
        a * a * math.acos((c * c + a * a - b * b) / (2.0 * c * a))
        + b * b * math.acos((c * c + b * b - a * a) / (2.0 * c * b))
        - 0.5 * math.sqrt((-c + a + b) * (c + a - b) * (c - a + b) * (c + a + b))
    )
    return 1.0 - lens / (math.pi * a * a)


def crossings(function):
    """The zeros of a function over the span: (time, rising) by brentq between the grid's sign changes."""
    found = []
    times = np.arange(0.0, SPAN + 0.5 * GRID, GRID)
    values = [function(t) for t in times]
    for k in range(len(times) - 1):
        if values[k] == 0.0 or values[k] * values[k + 1] < 0.0:
            root = brentq(function, times[k], times[k + 1], xtol=1e-10, rtol=1e-15)
            found.append((float(root), values[k + 1] > values[k]))
    return found


def main():
    sp.furnsh(SPK)
    rows = read_excerpt(EXCERPTS["2026"])
    offsets = np.array([STEP * k for k in range(int(SPAN / STEP) + 1)])
    states = np.array([kepler_state(ELEMENTS, dt) for dt in offsets])
    lines = [
        "CCSDS_OEM_VERS = 2.0\n",
        "CREATION_DATE = 2026-11-17T00:00:00\n",
        "ORIGINATOR = LUNORBIT ORACLE\n",
        "\n",
        "META_START\n",
        "OBJECT_NAME = ORBIT-EVENTS\n",
        "OBJECT_ID = 2026-000A\n",
        "CENTER_NAME = EARTH\n",
        "REF_FRAME = GCRF\n",
        "TIME_SYSTEM = TDB\n",
        f"START_TIME = {tag(T0)}\n",
        f"STOP_TIME = {tag(T0 + SPAN)}\n",
        "INTERPOLATION = LAGRANGE\n",
        f"INTERPOLATION_DEGREE = {DEGREE}\n",
        "META_STOP\n",
        "\n",
    ]
    for dt, x in zip(offsets, states):
        lines.append(tag(T0 + dt) + " " + " ".join(repr(float(v)) for v in x) + "\n")
    with open(os.path.join(DATA, "orbit_events.oem"), "w") as f:
        f.writelines(lines)

    # Eclipses: the stretches with outer < 0, with the umbra's contacts inside them.
    out = crossings(outer)
    umbra = crossings(inner)
    eclipses = []
    start = None if outer(0.0) > 0.0 else "cut"
    pending = [] if start is None else [None]
    for t, rising in out:
        if not rising:
            pending = [t]
        else:
            first = pending[0] if pending else None
            inside = [u for u, _ in umbra if (first is None or u > first) and u < t]
            entry = next((u for u, up in umbra if not up and u in inside), None)
            leave = next((u for u, up in umbra if up and u in inside), None)
            eclipses.append([first, entry, leave, t])
            pending = []
    if pending:
        first = pending[0]
        inside = [u for u, _ in umbra if first is None or u > first]
        entry = next((u for u, up in umbra if not up and u in inside), None)
        leave = next((u for u, up in umbra if up and u in inside), None)
        eclipses.append([first, entry, leave, None])

    def itrs(dt):
        rotation = itrs_to_gcrs(rows, T0 + dt)
        return rotation.T @ kepler_state(ELEMENTS, dt)[:3], rotation

    nodes = []
    for t, rising in crossings(lambda dt: float(itrs(dt)[0][2])):
        position, rotation = itrs(t)
        state = kepler_state(ELEMENTS, t)
        s = sun(t)
        s_itrs = rotation.T @ s
        longitude = math.atan2(position[1], position[0])
        lst = (12.0 + (longitude - math.atan2(s_itrs[1], s_itrs[0])) * 12.0 / math.pi) % 24.0
        h = np.cross(state[:3], state[3:])
        beta = math.asin(float(s @ h) / (np.linalg.norm(s) * np.linalg.norm(h)))
        nodes.append({"t": t, "ascending": bool(rising), "longitude": longitude, "local_solar_time": lst, "beta": beta})

    def shadowed(function, a, b):
        """The time with function < 0 between a and b."""
        marks = [a] + [t for t, _ in crossings(function) if a < t < b] + [b]
        return sum(y - x for x, y in zip(marks, marks[1:]) if function(0.5 * (x + y)) < 0.0)

    ascending = [node for node in nodes if node["ascending"]]
    orbits = [
        {
            "start": first["t"],
            "end": second["t"],
            "period": second["t"] - first["t"],
            "eclipse": shadowed(outer, first["t"], second["t"]),
            "umbra": shadowed(inner, first["t"], second["t"]),
            "beta": first["beta"],
        }
        for first, second in zip(ascending, ascending[1:])
    ]

    track = []
    for k in range(1, 36):
        dt = 600.0 * k + 0.25
        if dt >= SPAN:
            break
        position, _ = itrs(dt)
        longitude, latitude, height = erfa.gc2gd(1, position * 1000.0)
        track.append({
            "t": dt,
            "latitude": float(latitude),
            "longitude": float(longitude),
            "height": float(height) / 1000.0,
            "sun_fraction": sun_fraction(dt),
        })
    # Epochs inside a penumbra, where the fraction is neither 0 nor 1.
    for eclipse in eclipses:
        if eclipse[0] is not None and eclipse[1] is not None:
            dt = 0.5 * (eclipse[0] + eclipse[1])
            position, _ = itrs(dt)
            longitude, latitude, height = erfa.gc2gd(1, position * 1000.0)
            track.append({
                "t": dt,
                "latitude": float(latitude),
                "longitude": float(longitude),
                "height": float(height) / 1000.0,
                "sun_fraction": sun_fraction(dt),
            })

    # One record a line, in seconds from the orbit's start and radians; nan where an eclipse has no such contact.
    number = lambda value: "nan" if value is None else repr(float(value))  # noqa: E731
    rows = []
    for eclipse in eclipses:
        rows.append("eclipse " + " ".join(number(v) for v in eclipse))
    for node in nodes:
        rows.append(
            f"node {node['t']!r} {int(node['ascending'])} {node['longitude']!r} "
            f"{node['local_solar_time']!r} {node['beta']!r}"
        )
    for orbit in orbits:
        rows.append(
            f"orbit {orbit['start']!r} {orbit['end']!r} {orbit['period']!r} {float(orbit['eclipse'])!r} "
            f"{float(orbit['umbra'])!r} {orbit['beta']!r}"
        )
    for point in track:
        rows.append(
            f"point {point['t']!r} {point['latitude']!r} {point['longitude']!r} {point['height']!r} "
            f"{point['sun_fraction']!r}"
        )
    with open(os.path.join(DATA, "orbit_events_reference.txt"), "w") as f:
        f.write("\n".join(rows) + "\n")
    print(f"{len(eclipses)} eclipses, {len(nodes)} nodes, {len(orbits)} orbits, {len(track)} ground points")
    for eclipse in eclipses:
        print("  eclipse", ["%.3f" % v if v is not None else None for v in eclipse])
    for node in nodes[:3]:
        print("  node", node)
    print("  orbit", orbits[0])
    print("  penumbra point", track[-1])


if __name__ == "__main__":
    main()
