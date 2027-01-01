#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""SPICE and NumPy reference values of the Sun's geometry (spec 0037 test 5: the beta angle, a point's direction about a
body, a body's look from a station).

Writes data/sun_geometry_reference.txt: for spec 0034 test 4's two orbits about the Moon (gen_moon_place_reference.py's,
each given by osculating elements in J2000 and written as its Cartesian state) at its three epochs, by CSPICE (SpiceyPy)
with DE440s, NAIF's moon_pa_de440_200625.bpc, moon_de440_250416.tf and pck00011.tpc:

- `moon.beta`, `earth.beta`: asin( h . s ), h the unit normal of the state about the body (the state about the Earth the
  point's about the Moon plus the Moon's about the Earth), s the unit vector from the body to the Sun (`spkpos`, no
  aberration correction);
- the right ascension and declination of the point about the Moon in J2000 (`icrf.*`), in MOON_ME (`me.*`, `pxform`)
  and in the axes that turn with the Earth and the Moon (`turning.*`: x the Moon from the Earth, z along r x v of the
  Moon about the Earth, y = z x x, from `spkezr`), and of the point about the Sun in those axes (`sun.turning.*`);
- the Earth's and the Sun's look from gen_moon_place_reference.py's two lunar stations fixed in MOON_ME (`north.*` and
  `south.*` of `earth.` and `sun.`: elevation, azimuth from north towards east, range and range rate) by `azlcpo`
  (ELLIPSOID on the sphere of 1737.4 km, no aberration correction, the azimuth clockwise, the elevation positive up).

The right ascensions and azimuths in [0, 2 pi). The epochs are whole ET seconds. Read by `lunorbit-problem`'s
test_sun_geometry.cpp.

    cd oracle/independent && ../../.venv-oracle/bin/python -I gen_sun_geometry_reference.py
"""

import hashlib
import math
import os
from datetime import datetime

import numpy as np
import spiceypy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, "..", "cache")
DE440S = os.path.join(CACHE, "de440s.bsp")
BPC = os.path.join(CACHE, "moon_pa_de440_200625.bpc")
TF = os.path.join(CACHE, "moon_de440_250416.tf")
PCK = os.path.join(CACHE, "pck00011.tpc")
OUT = os.path.join(HERE, "data", "sun_geometry_reference.txt")

GM = 4902.800066  # km^3/s^2, the orbits' (gen_moon_place_reference.py's)
RADIUS = 1737.4  # km, the stations' sphere
J2000_NOON = datetime(2000, 1, 1, 12, 0, 0)
TWO_PI = 2.0 * math.pi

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
    nu = math.radians(nu)
    ea = 2.0 * math.atan(math.sqrt((1.0 - e) / (1.0 + e)) * math.tan(nu / 2.0))
    m0 = ea - e * math.sin(ea)
    elts = [a * (1.0 - e), e, math.radians(i), math.radians(node), math.radians(argp), m0, et, GM]
    return np.array(sp.conics(elts, et))


def unit(v):
    return v / np.linalg.norm(v)


def beta(x, sun):
    return math.asin(float(np.dot(unit(np.cross(x[:3], x[3:])), unit(sun))))


def direction(r):
    return math.atan2(r[1], r[0]) % TWO_PI, math.asin(r[2] / np.linalg.norm(r))


def turning(et):
    s = np.array(sp.spkezr("MOON", et, "J2000", "NONE", "EARTH")[0])
    x = unit(s[:3])
    z = unit(np.cross(s[:3], s[3:]))
    return np.array([x, np.cross(z, x), z])


def sha256(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def main():
    for k in (DE440S, PCK, BPC, TF):
        sp.furnsh(k)
    sp.pdpool("BODY301_RADII", [RADIUS, RADIUS, RADIUS])
    lines = [f"# {os.path.basename(k)} (SHA-256 {sha256(k)})" for k in (DE440S, BPC, TF, PCK)]
    lines += [
        f"# via {sp.tkvrsn('TOOLKIT')}, SpiceyPy {sp.__version__}; gm {GM} km^3/s^2, the stations' sphere {RADIUS} km",
        "# stations (name latitude longitude [deg] height [km], in MOON_ME): "
        + "; ".join(f"{n} {la} {lo} {h}" for n, la, lo, h in STATIONS),
        "# orbit et x y z vx vy vz (about the Moon, J2000, km, km/s), then name value pairs (angles in rad, lengths in "
        "km)",
    ]
    for text in EPOCHS:
        et = et_of(text)
        sun = np.array(sp.spkpos("SUN", et, "J2000", "NONE", "MOON")[0])
        moon = np.array(sp.spkezr("MOON", et, "J2000", "NONE", "EARTH")[0])
        sun_from_earth = np.array(sp.spkpos("SUN", et, "J2000", "NONE", "EARTH")[0])
        q = turning(et)
        me = np.array(sp.pxform("J2000", "MOON_ME", et))
        for name, a, e, i, node, argp, nu in ORBITS:
            x = state_of(a, e, i, node, argp, nu, et)
            values = [("moon.beta", beta(x, sun)), ("earth.beta", beta(x + moon, sun_from_earth))]
            for tag, r in (("icrf", x[:3]), ("me", me @ x[:3]), ("turning", q @ x[:3]), ("sun.turning", q @ (x[:3] - sun))):
                ra, dec = direction(r)
                values += [(f"{tag}.right_ascension", ra), (f"{tag}.declination", dec)]
            for s, la, lo, h in STATIONS:
                site = np.array(sp.georec(math.radians(lo), math.radians(la), h, RADIUS, 0.0))
                for target in ("EARTH", "SUN"):
                    look, _ = sp.azlcpo("ELLIPSOID", target, et, "NONE", False, True, site, "MOON", "MOON_ME")
                    tag = f"{s}.{target.lower()}"
                    values += [(f"{tag}.elevation", look[2]), (f"{tag}.azimuth", look[1] % TWO_PI),
                               (f"{tag}.range", look[0]), (f"{tag}.range_rate", look[3])]
            row = [name, f"{et:.1f}"] + [f"{v:.17e}" for v in x]
            row += [f"{k} {v:.17e}" for k, v in values]
            lines.append(" ".join(row))
    with open(OUT, "w") as f:
        f.write("\n".join(lines) + "\n")
    print(f"wrote {OUT}: {len(EPOCHS) * len(ORBITS)} cases")


if __name__ == "__main__":
    main()
