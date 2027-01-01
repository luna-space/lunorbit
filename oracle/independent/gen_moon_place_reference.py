#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""SPICE reference values over the Moon (spec 0034 test 4's second part: the functions in the Moon's axes).

Writes data/moon_place_reference.txt: for two orbits about the Moon (a low polar one and an eccentric one, each given
by osculating elements in J2000 and written as its Cartesian state) at three epochs, the values of lunorbit's point
functions in the universe's lunar axes, each by CSPICE (SpiceyPy) with NAIF's moon_pa_de440_200625.bpc,
moon_de440_250416.tf and pck00011.tpc:

- the place over the Moon (longitude, latitude, height on the sphere of 1737.4 km) in MOON_ME, MOON_PA and IAU_MOON,
  by `recgeo` on `pxform`'s position;
- the state's components in MOON_ME, the velocity relative to the axes, by `sxform`;
- two stations on the Moon (one at 38 deg north, 105 deg east, 0.2 km up, below the low orbit's first point, and one
  near the south pole, 1.5 km up): elevation,
  azimuth (from north towards east), range and range rate of the orbit's point from the station fixed in MOON_ME;
- the osculating elements in the Moon's equator of date (z MOON_ME's pole, x J2000's x projected onto the equator,
  y = z x x; lunorbit's `equator_rows`) and in MOON_ME, by `oscltx` on the inertial state turned into the axes.

The epochs are whole ET seconds. Read by the C++ tests (`lunorbit-problem`'s test_moon_problem.cpp).

    cd oracle/independent && ../../.venv-oracle/bin/python -I gen_moon_place_reference.py
"""

import hashlib
import math
import os
from datetime import datetime

import numpy as np
import spiceypy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, "..", "cache")
BPC = os.path.join(CACHE, "moon_pa_de440_200625.bpc")
TF = os.path.join(CACHE, "moon_de440_250416.tf")
PCK = os.path.join(CACHE, "pck00011.tpc")
OUT = os.path.join(HERE, "data", "moon_place_reference.txt")

GM = 4902.800066  # km^3/s^2, the universe's
RADIUS = 1737.4  # km, the sphere of the place and the stations (pck00011's BODY301_RADII)
J2000_NOON = datetime(2000, 1, 1, 12, 0, 0)

EPOCHS = ["2026-01-05T00:00:00", "2026-03-20T06:00:00", "2031-07-01T00:00:00"]

# (name, a [km], e, i, node, argument of perigee, true anomaly [deg]) in J2000.
ORBITS = [
    ("low", 1837.4, 0.01, 90.0, 30.0, 45.0, 10.0),
    ("eccentric", 6142.4, 0.6, 57.1, 120.0, 90.0, 200.0),
]

# (name, latitude, longitude [deg], height [km]) in MOON_ME.
STATIONS = [
    ("north", 38.0, 105.0, 0.2),
    ("south", -89.45, -137.31, 1.5),
]


def et_of(text):
    return (datetime.fromisoformat(text) - J2000_NOON).total_seconds()


def state_of(a, e, i, node, argp, nu, et):
    # conics takes [rp, ecc, inc, lnode, argp, m0, t0, mu]: the mean anomaly at t0 = et from the true anomaly.
    nu = math.radians(nu)
    ea = 2.0 * math.atan(math.sqrt((1.0 - e) / (1.0 + e)) * math.tan(nu / 2.0))
    m0 = ea - e * math.sin(ea)
    elts = [a * (1.0 - e), e, math.radians(i), math.radians(node), math.radians(argp), m0, et, GM]
    return np.array(sp.conics(elts, et))


def place(r):
    lon, lat, alt = sp.recgeo(r, RADIUS, 0.0)
    return lon, lat, alt


def look(site, x):
    # The site fixed in MOON_ME; x the point's state in MOON_ME (the velocity relative to the axes).
    lat, lon, h = site
    p = np.array(sp.georec(lon, lat, h, RADIUS, 0.0))
    east = np.array([-math.sin(lon), math.cos(lon), 0.0])
    north = np.array([-math.sin(lat) * math.cos(lon), -math.sin(lat) * math.sin(lon), math.cos(lat)])
    up = np.array([math.cos(lat) * math.cos(lon), math.cos(lat) * math.sin(lon), math.sin(lat)])
    d = x[:3] - p
    rho = np.linalg.norm(d)
    elevation = math.asin(np.dot(d, up) / rho)
    azimuth = math.atan2(np.dot(d, east), np.dot(d, north)) % (2.0 * math.pi)
    return elevation, azimuth, rho, np.dot(d, x[3:]) / rho


def elements(q, x, et):
    r = q @ x[:3]
    v = q @ x[3:]
    e = sp.oscltx(np.concatenate([r, v]), et, GM)
    inc, node, argp, nu = e[2], e[3], e[4], e[8]
    return inc, node, (argp + nu) % (2.0 * math.pi)


def equator(et):
    p = np.array(sp.pxform("J2000", "MOON_ME", et))[2]
    x = np.array([1.0, 0.0, 0.0]) - p[0] * p
    x /= np.linalg.norm(x)
    return np.array([x, np.cross(p, x), p])


def sha256(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def main():
    for k in (PCK, BPC, TF):
        sp.furnsh(k)
    lines = [
        f"# {os.path.basename(BPC)} (SHA-256 {sha256(BPC)})",
        f"# {os.path.basename(TF)} (SHA-256 {sha256(TF)})",
        f"# {os.path.basename(PCK)} (SHA-256 {sha256(PCK)})",
        f"# via {sp.tkvrsn('TOOLKIT')}, SpiceyPy {sp.__version__}; gm {GM} km^3/s^2, the sphere {RADIUS} km",
        "# stations (name latitude longitude [deg] height [km], in MOON_ME): "
        + "; ".join(f"{n} {la} {lo} {h}" for n, la, lo, h in STATIONS),
        "# orbit et x y z vx vy vz (J2000, km, km/s), then name value pairs (angles in rad, lengths in km)",
    ]
    for text in EPOCHS:
        et = et_of(text)
        for name, a, e, i, node, argp, nu in ORBITS:
            x = state_of(a, e, i, node, argp, nu, et)
            values = []
            for frame, tag in (("MOON_ME", "me"), ("MOON_PA", "pa"), ("IAU_MOON", "iau")):
                lon, lat, alt = place(np.array(sp.pxform("J2000", frame, et)) @ x[:3])
                values += [(f"{tag}.longitude", lon), (f"{tag}.latitude", lat), (f"{tag}.height", alt)]
            fixed = np.array(sp.sxform("J2000", "MOON_ME", et)) @ x
            values += [(f"me.{c}", fixed[k]) for k, c in enumerate(("x", "y", "z", "vx", "vy", "vz"))]
            for s, la, lo, h in STATIONS:
                el, az, rho, rate = look((math.radians(la), math.radians(lo), h), fixed)
                values += [(f"{s}.elevation", el), (f"{s}.azimuth", az), (f"{s}.range", rho), (f"{s}.range_rate", rate)]
            for q, tag in ((equator(et), "equator"), (np.array(sp.pxform("J2000", "MOON_ME", et)), "me")):
                inc, n, u = elements(q, x, et)
                values += [(f"{tag}.inclination", inc), (f"{tag}.node", n), (f"{tag}.argument_of_latitude", u)]
            row = [name, f"{et:.1f}"] + [f"{v:.17e}" for v in x]
            row += [f"{k} {v:.17e}" for k, v in values]
            lines.append(" ".join(row))
    with open(OUT, "w") as f:
        f.write("\n".join(lines) + "\n")
    print(f"wrote {OUT}: {len(EPOCHS) * len(ORBITS)} cases")


if __name__ == "__main__":
    main()
