#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""A station's line past a body and its contacts (spec 0037 section 4.1, test 6), by SPICE, mpmath and SciPy.

Writes data/station_view_reference.txt:

(a) `past` lines: from gen_sun_geometry_reference.py's two lunar stations (fixed in MOON_ME, on the sphere of 1737.4 km)
    at its three epochs, points placed about the Earth: a share f of the way from the station to the Earth's centre and q
    of the Earth's radii (6378.1366 km) across it, each with how far the straight line from the station to the point
    passes outside the Earth's sphere. The least distance from the centre is searched for along the line in mpmath at 40
    digits (the squared distance's ternary search: no closed form), and where the line clears the sphere between its
    ends SPICE's npedln (a line and an ellipsoid) has to agree within a millimetre.
(b) `edge` lines: gen_eclipse_reference.py's low lunar orbit of 2026-03-03, the same flight, seen from three of the Deep
    Space Network's antennas (DSS 24, 34 and 54; DSN 810-005, 301, Rev. K, Table 5) fixed in IAU_EARTH on pck00011's
    ellipsoid: the windows in which the Moon, a sphere, hides the spacecraft (gfoclt, the target a point, the station an
    SPK segment of type 8 in IAU_EARTH), and those in which it stands above 10 deg (azlcpo's elevation, its roots by
    Brent's method).

No aberration correction anywhere. Times in TDB seconds from 2000-01-01T00:00:00, states about the Moon in J2000.

    cd oracle/independent && ../../.venv-oracle/bin/python -I gen_station_view_reference.py
"""

import math
import os
import sys
import tempfile

import mpmath as mp
import numpy as np
import spiceypy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # python -I leaves the script's folder out

import gen_eclipse_reference as llo  # noqa: E402
import gen_sun_geometry_reference as geometry  # noqa: E402

OUT = os.path.join(llo.HERE, "data", "station_view_reference.txt")
EARTH = 6378.1366  # km, pck00011's equatorial radius, the sphere's of the Earth as a body in the way
MOON = 1737.4
NOON = 43200.0

# (f, q): the share of the way to the Earth's centre, the Earth's radii across it.
PLACES = [(0.5, 0.0), (0.5, 0.02), (0.97, 0.5), (1.0, 1.01), (1.0, 3.0), (1.1, 0.0), (1.1, 0.5), (1.1, 1.05),
          (1.1, 1.2), (1.5, 1.4), (1.5, 1.6)]

# (name, latitude, longitude [deg], height [km]): degrees, minutes and seconds in the handbook's table.
ANTENNAS = [
    ("goldstone", 35 + 20 / 60 + 23.61416 / 3600, 243 + 7 / 60 + 30.74007 / 3600, 0.951499),
    ("canberra", -(35 + 23 / 60 + 54.52383 / 3600), 148 + 58 / 60 + 55.07191 / 3600, 0.692020),
    ("madrid", 40 + 25 / 60 + 32.23805 / 3600, 355 + 44 / 60 + 45.25141 / 3600, 0.837051),
]
MASK = math.radians(10.0)


def least_distance(site, point, body):
    """The least distance from `body` to the straight line from `site` to `point`, by a ternary search."""
    mp.mp.dps = 40
    s, p, b = ([mp.mpf(float(v)) for v in x] for x in (site, point, body))

    def squared(k):
        return sum((s[i] + k * (p[i] - s[i]) - b[i]) ** 2 for i in range(3))

    lo, hi = mp.mpf(0), mp.mpf(1)
    while hi - lo > mp.mpf(10) ** -20:
        third = (hi - lo) / 3
        if squared(lo + third) < squared(hi - third):
            hi -= third
        else:
            lo += third
    return min(mp.sqrt(squared(k)) for k in (mp.mpf(0), (lo + hi) / 2, mp.mpf(1)))


def past_the_earth():
    lines = []
    for text in geometry.EPOCHS:
        et = geometry.et_of(text)
        earth = np.array(sp.spkpos("EARTH", et, "J2000", "NONE", "MOON")[0])
        me = np.array(sp.pxform("MOON_ME", "J2000", et))
        for name, la, lo, h in geometry.STATIONS:
            site = me @ np.array(sp.georec(math.radians(lo), math.radians(la), h, MOON, 0.0))
            way = earth - site
            across = np.cross(way, [0.3, -0.5, 0.8])
            across /= np.linalg.norm(across)
            for f, q in PLACES:
                point = site + f * way + q * EARTH * across
                clearance = float(least_distance(site, point, earth) - mp.mpf(EARTH))
                u = point - site
                inside = 0.0 < np.dot(way, u) < np.dot(u, u)
                if clearance > 0.0 and inside:
                    _, d = sp.npedln(EARTH, EARTH, EARTH, site - earth, u)
                    assert abs(d - clearance) < 1e-6, (d, clearance)
                lines.append(
                    f"past {name} {et + NOON!r} " + " ".join(f"{v:.17e}" for v in point) + f" {clearance:.17e}"
                )
    return lines


def edges():
    sp.pdpool("BODY399_RADII", [EARTH, EARTH, 6356.7519])  # the stations' ellipsoid: pck00011's
    flattening = (EARTH - 6356.7519) / EARTH
    s = llo.body("SUN", llo.ET0)[:3]
    s /= np.linalg.norm(s)
    n = np.cross(s, [0.0, 0.0, 1.0])
    n /= np.linalg.norm(n)
    x0 = np.concatenate([llo.RADIUS * s, math.sqrt(llo.GM["MOON"] / llo.RADIUS) * n])
    grid = llo.ET0 + llo.SPACING * np.arange(int(llo.DAY / llo.SPACING) + 1)
    flown = solve_ivp(llo.rates, (grid[0], grid[-1]), x0, method="DOP853", rtol=1e-13, atol=1e-13, t_eval=grid)
    assert flown.success, flown.message
    lines = []
    with tempfile.TemporaryDirectory() as work:
        path = os.path.join(work, "view.bsp")
        handle = sp.spkopn(path, "VIEW", 0)
        sp.spkw13(handle, llo.SPACECRAFT, 301, "J2000", grid[0], grid[-1], "LLO", 7, len(grid), flown.y.T, grid)
        sites = {}
        for k, (name, la, lo, h) in enumerate(ANTENNAS):
            site = np.array(sp.georec(math.radians(lo), math.radians(la), h, EARTH, flattening))
            sites[name] = (399900 + k, site)
            fixed = np.tile(np.concatenate([site, np.zeros(3)]), (2, 1))
            sp.spkw08(handle, 399900 + k, 399, "IAU_EARTH", grid[0], grid[-1], name, 1, 2, fixed, grid[0], llo.DAY)
        sp.spkcls(handle)
        sp.furnsh(path)
        window = sp.cell_double(2)
        sp.wninsd(grid[0], grid[-1], window)
        for name, (code, site) in sites.items():
            result = sp.cell_double(2000)
            sp.gfoclt("ANY", "MOON", "ELLIPSOID", "IAU_MOON", str(llo.SPACECRAFT), "POINT", " ", "NONE", str(code), 60.0,
                      window, result)
            for i in range(sp.wncard(result)):
                a, b = sp.wnfetd(result, i)
                lines.append(f"edge {name} hidden {a + NOON!r} {b + NOON!r}")

            def above(et, site=site):
                look, _ = sp.azlcpo("ELLIPSOID", str(llo.SPACECRAFT), et, "NONE", False, True, site, "EARTH", "IAU_EARTH")
                return look[2] - MASK

            times = np.arange(grid[0], grid[-1] + 1.0, 300.0)
            values = [above(t) for t in times]
            inside = [float(times[0])] if values[0] >= 0.0 else []
            for a, b, va, vb in zip(times, times[1:], values, values[1:]):
                if (va >= 0.0) != (vb >= 0.0):
                    inside.append(brentq(above, a, b, xtol=1e-6))
            if len(inside) % 2:
                inside.append(float(times[-1]))
            for a, b in zip(inside[::2], inside[1::2]):
                lines.append(f"edge {name} above {a + NOON!r} {b + NOON!r}")
        sp.unload(path)
    return lines


def main():
    sp.kclear()
    for k in (geometry.DE440S, geometry.PCK, geometry.BPC, geometry.TF):
        sp.furnsh(k)
    lines = [
        "# spec 0037 test 6: a station's line past a body and its contacts (gen_station_view_reference.py); "
        f"SpiceyPy {sp.__version__}, mpmath {mp.__version__}",
        *[f"# {os.path.basename(k)} {llo.digest(k)}" for k in (geometry.DE440S, geometry.PCK, geometry.BPC, geometry.TF)],
        "# past STATION SECONDS x y z (the point about the Moon, J2000, km) CLEARANCE (of the line past the Earth, km)",
        "# edge STATION hidden|above ENTRY EXIT (by the Moon; above 10 deg)",
        *past_the_earth(),
        *edges(),
    ]
    with open(OUT, "w") as f:
        f.write("\n".join(lines) + "\n")
    print(f"wrote {OUT}: {len(lines) - 7} lines")


if __name__ == "__main__":
    main()
