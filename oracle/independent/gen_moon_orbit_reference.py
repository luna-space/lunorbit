#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""A low lunar orbit in GL1800F to 60 x 60, the Earth and the Sun over a day (spec 0035 test 5).

An independent right-hand side: the Moon's point mass (DE440's GM) and GL1800F's terms of degree 2 to 60 (the field's
own GM and radius) in spherical coordinates, unnormalised associated Legendre functions by the classical recursion
normalised with log-gamma factors, the gradient from the potential's partials in r, latitude and longitude; turned to
J2000 by CSPICE's pxform to MOON_PA (DE440's binary PCK through NAIF's frame kernel); the Earth and the Sun as point
masses from the tests' de440s.bsp by spkezr (no aberration correction), with DE440's GM. lunorbit's term is a normalised
Cartesian recursion (spec 0012) turned by its own reading of the PCK (spec 0034). SciPy's DOP853 at rtol and atol
1e-13 flies the state from a 100 km circular orbit 88 deg inclined to the Moon's PA equator (not exactly polar: the
spherical form divides by the latitude's cosine) at 2026-01-05T00:00:00 TDB.

Writes data/moon_orbit_reference.txt: the inputs' digests, the GMs, the start, and the state every hour for a day.

    cd oracle/independent && ../../.venv-oracle/bin/python -I gen_moon_orbit_reference.py
"""

import hashlib
import math
import os

import numpy as np
import spiceypy as sp
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, "..", "cache")
DE440S = os.path.join(CACHE, "de440s.bsp")
GM_DE440 = os.path.join(CACHE, "gm_de440.tpc")
MOON_PA = os.path.join(CACHE, "moon_pa_de440_200625.bpc")
MOON_FK = os.path.join(CACHE, "moon_de440_250416.tf")
FIELD = os.path.join(CACHE, "gl1800f_200_sha.tab")  # read to DEGREE
OUT = os.path.join(HERE, "data", "moon_orbit_reference.txt")
DEGREE = 60
ET0 = 9500.5 * 86400.0  # 2026-01-05T00:00:00 TDB: 9500.5 days after J2000 noon
HOURS = 24


def digest(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def read_shadr(path, degree):
    with open(path, newline="") as f:
        lines = f.read().split("\r\n")
    head = lines[0].split(",")
    radius, gm = float(head[0]), float(head[1])
    c = np.zeros((degree + 1, degree + 1))
    s = np.zeros((degree + 1, degree + 1))
    for line in lines[1:]:
        f = line.split(",")
        if len(f) < 4:
            continue
        n, m = int(f[0]), int(f[1])
        if 2 <= n <= degree:
            c[n, m], s[n, m] = float(f[2]), float(f[3])
    return gm, radius, c, s


class Field:
    """Degrees 2..N in spherical coordinates, P_nm unnormalised (no Condon-Shortley phase), normalised by
    sqrt((2 - delta_m0) (2n + 1) (n - m)! / (n + m)!)."""

    def __init__(self, gm, radius, c, s):
        self.gm, self.radius, self.c, self.s = gm, radius, c, s
        n_max = c.shape[0] - 1
        n = np.arange(n_max + 1)[:, None]
        m = np.arange(n_max + 1)[None, :]
        valid = m <= n
        log_norm = 0.5 * (np.log(np.where(m == 0, 1.0, 2.0)) + np.log(2 * n + 1)
                          + np.array([[math.lgamma(a - b + 1) - math.lgamma(a + b + 1) if b <= a else 0.0
                                       for b in range(n_max + 1)] for a in range(n_max + 1)]))
        self.norm = np.where(valid, np.exp(log_norm), 0.0)
        self.n_max = n_max

    def acceleration(self, x):
        r = np.linalg.norm(x)
        u = x[2] / r  # sin(latitude)
        w = math.hypot(x[0], x[1]) / r  # cos(latitude)
        lon = math.atan2(x[1], x[0])
        n_max = self.n_max
        p = np.zeros((n_max + 2, n_max + 1))
        for m in range(n_max + 1):
            p_mm = math.prod(range(1, 2 * m, 2)) * w ** m if m > 0 else 1.0
            p[m, m] = p_mm
            if m + 1 <= n_max:
                p[m + 1, m] = (2 * m + 1) * u * p_mm
            for n in range(m + 2, n_max + 1):
                p[n, m] = ((2 * n - 1) * u * p[n - 1, m] - (n + m - 1) * p[n - 2, m]) / (n - m)
        n = np.arange(n_max + 1)[:, None]
        m = np.arange(n_max + 1)[None, :]
        # dP_nm/dlat = cos(lat) dP/du = ((n + m) P_{n-1,m} - n u P_nm) / cos(lat)
        p_prev = np.vstack([np.zeros((1, n_max + 1)), p[:n_max]])
        dp = ((n + m) * p_prev - n * u * p[:n_max + 1]) / w
        cm, sm = np.cos(m * lon), np.sin(m * lon)
        q = (self.radius / r) ** n * self.norm
        term = self.c * cm + self.s * sm
        du_dr = -self.gm / r ** 2 * np.sum((n + 1) * q * p[:n_max + 1] * term)
        du_dlat = self.gm / r * np.sum(q * dp * term)
        du_dlon = self.gm / r * np.sum(q * p[:n_max + 1] * m * (self.s * cm - self.c * sm))
        er = x / r
        elon = np.array([-math.sin(lon), math.cos(lon), 0.0])
        elat = np.array([-u * math.cos(lon), -u * math.sin(lon), w])
        return du_dr * er + du_dlat / r * elat + du_dlon / (r * w) * elon


def main():
    for k in (DE440S, GM_DE440, MOON_PA, MOON_FK):
        sp.furnsh(k)
    gm_moon = sp.bodvrd("MOON", "GM", 1)[1][0]
    gm_earth = sp.bodvrd("EARTH", "GM", 1)[1][0]
    gm_sun = sp.bodvrd("SUN", "GM", 1)[1][0]
    gm_field, radius, c, s = read_shadr(FIELD, DEGREE)
    field = Field(gm_field, radius, c, s)

    def third(body, gm, et, x):
        d = sp.spkpos(body, et, "J2000", "NONE", "MOON")[0]
        rel = d - x
        return gm * (rel / np.linalg.norm(rel) ** 3 - d / np.linalg.norm(d) ** 3)

    def f(t, y):
        et = ET0 + t
        x = y[:3]
        q = sp.pxform("J2000", "MOON_PA", et)
        a = -gm_moon * x / np.linalg.norm(x) ** 3 + q.T @ field.acceleration(q @ x)
        a += third("EARTH", gm_earth, et, x) + third("SUN", gm_sun, et, x)
        return np.concatenate([y[3:], a])

    # The start: a circle 100 km up, 88 deg inclined to the PA equator, its node on PA's x axis, in J2000.
    r0 = 1838.0
    v0 = math.sqrt(gm_moon / r0)
    inc = math.radians(88.0)
    q0 = sp.pxform("J2000", "MOON_PA", ET0)
    x0 = np.concatenate([q0.T @ np.array([r0, 0.0, 0.0]), q0.T @ np.array([0.0, v0 * math.cos(inc), v0 * math.sin(inc)])])
    hours = np.arange(HOURS + 1) * 3600.0
    sol = solve_ivp(f, (0.0, hours[-1]), x0, method="DOP853", rtol=1e-13, atol=1e-13, t_eval=hours)
    assert sol.success, sol.message
    lines = [
        f"# gl1800f_200_sha.tab (SHA-256 {digest(FIELD)}) to {DEGREE} x {DEGREE}; de440s.bsp (SHA-256 {digest(DE440S)});\n",
        f"# {os.path.basename(MOON_PA)} (SHA-256 {digest(MOON_PA)}), {os.path.basename(MOON_FK)} (SHA-256 "
        f"{digest(MOON_FK)});\n",
        f"# gm_de440.tpc (SHA-256 {digest(GM_DE440)}); via {sp.tkvrsn('TOOLKIT')}, SpiceyPy {sp.__version__}, SciPy's "
        f"DOP853 at 1e-13 ({sol.nfev} evaluations)\n",
        f"gm {float(gm_moon)!r} {float(gm_earth)!r} {float(gm_sun)!r}\n",
        "# et [s] x y z [km] vx vy vz [km/s], J2000 about the Moon\n",
    ]
    for t, y in zip(sol.t, sol.y.T):
        lines.append(f"{float(ET0 + t)!r} " + " ".join(repr(float(v)) for v in y) + "\n")
    with open(OUT, "w") as out:
        out.writelines(lines)
    print(f"wrote {OUT} ({sol.nfev} evaluations)")


if __name__ == "__main__":
    main()
