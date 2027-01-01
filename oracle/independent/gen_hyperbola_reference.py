#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Hyperbolas: states from elements and the asymptotes' values at states (spec 0036 tests 1 and 2).

Part 1, Keplerian elements beyond e = 1: CSPICE's `conics` gives the state of elements (r_p, e, i, node, argument of
periapsis, the mean anomaly at the epoch) for (a, e, i, node, omega, nu) in lunorbit's form, the hyperbolic mean anomaly
M = e sinh F - F with tanh( F / 2 ) = sqrt( ( e - 1 ) / ( e + 1 ) ) tan( nu / 2 ); some ellipses beside them.

Part 2, the asymptotes: for each state, mpmath at 50 digits takes the conic's elements (h, the eccentricity vector)
and its points at the true anomaly within 1e-25 of each asymptote's (10^25 times the periapsis out): the velocity's
direction there is the asymptote's S (to 1e-25), and the position less its component along S is B. The B-plane's
T and R by spec 0036 (2) on that S with the axes' pole z. Independent of the closed forms lunorbit evaluates (spec 0036
section 3: S from the eccentricity's two components, B = |h| / v_inf ( S x h )).

Writes data/hyperbola_reference.txt:
    elements  mu a e i node omega nu  x y z vx vy vz
    asymptote mu x y z vx vy vz  c3 e  Sin(3) Sout(3)  b_dot_t b_dot_r

    cd oracle/independent && ../../.venv-oracle/bin/python -I gen_hyperbola_reference.py
"""

import math
import os

import mpmath as mp
import numpy as np
import spiceypy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "data", "hyperbola_reference.txt")
MU_MOON = 4902.800118
MU_EARTH = 398600.435436


def mean_anomaly(e, nu):
    if e < 1.0:
        E = 2.0 * math.atan(math.sqrt((1.0 - e) / (1.0 + e)) * math.tan(nu / 2.0))
        return E - e * math.sin(E)
    F = 2.0 * math.atanh(math.sqrt((e - 1.0) / (e + 1.0)) * math.tan(nu / 2.0))
    return e * math.sinh(F) - F


def elements_cases(rng):
    rows = []
    for mu in (MU_MOON, MU_EARTH):
        for _ in range(12):
            e = float(rng.choice([rng.uniform(1.02, 1.5), rng.uniform(1.5, 8.0), rng.uniform(0.0, 0.9)]))
            rp = float(rng.uniform(1.1, 3.0)) * (1800.0 if mu == MU_MOON else 6600.0)
            a = rp / (1.0 - e)
            i = float(rng.uniform(0.05, math.pi - 0.05))
            node = float(rng.uniform(-math.pi, math.pi))
            omega = float(rng.uniform(-math.pi, math.pi))
            limit = math.acos(-1.0 / e) if e > 1.0 else math.pi
            nu = float(rng.uniform(-0.9, 0.9)) * limit
            state = sp.conics([rp, e, i, node, omega, mean_anomaly(e, nu), 0.0, mu], 0.0)
            rows.append(("elements", mu, a, e, i, node, omega, nu, *[float(v) for v in state]))
    return rows


def asymptote_row(mu, x):
    mp.mp.dps = 50
    r = mp.matrix([mp.mpf(float(v)) for v in x[:3]])
    v = mp.matrix([mp.mpf(float(v)) for v in x[3:]])
    m = mp.mpf(mu)

    def cross(a, b):
        return mp.matrix([a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]])

    def dot(a, b):
        return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]

    def unit(a):
        return a / mp.sqrt(dot(a, a))

    h = cross(r, v)
    rn = mp.sqrt(dot(r, r))
    ev = cross(v, h) / m - r / rn
    e = mp.sqrt(dot(ev, ev))
    p = dot(h, h) / m
    P = unit(ev)
    Q = cross(unit(h), P)
    limit = mp.acos(-1 / e)

    def far(nu):
        radius = p / (1 + e * mp.cos(nu))
        pos = radius * (mp.cos(nu) * P + mp.sin(nu) * Q)
        vel = mp.sqrt(m / p) * (-mp.sin(nu) * P + (e + mp.cos(nu)) * Q)
        s = unit(vel)
        return s, pos - dot(pos, s) * s

    delta = mp.mpf("1e-25")
    s_in, b_in = far(-limit + delta)
    s_out, _ = far(limit - delta)
    t = unit(mp.matrix([s_in[1], -s_in[0], 0]))
    rr = cross(s_in, t)
    c3 = dot(v, v) - 2 * m / rn
    values = [c3, e, *s_in, *s_out, dot(b_in, t), dot(b_in, rr)]
    return ("asymptote", mu, *[float(c) for c in x], *[float(c) for c in values])


def asymptote_cases(rng):
    rows = []
    for mu in (MU_MOON, MU_EARTH):
        for _ in range(12):
            r = rng.normal(size=3)
            r *= float(rng.uniform(1900.0, 60000.0) if mu == MU_MOON else rng.uniform(6700.0, 4e5)) / np.linalg.norm(r)
            escape = math.sqrt(2.0 * mu / np.linalg.norm(r))
            v = rng.normal(size=3)
            v *= escape * float(rng.uniform(1.02, 3.0)) / np.linalg.norm(v)
            rows.append(asymptote_row(mu, np.concatenate([r, v])))
    return rows


def main():
    rng = np.random.default_rng(36)
    rows = elements_cases(rng) + asymptote_cases(rng)
    with open(OUT, "w", encoding="utf-8") as f:
        f.write("# spec 0036 tests 1 and 2: oracle/independent/gen_hyperbola_reference.py (CSPICE's conics; mpmath)\n")
        for row in rows:
            f.write(row[0] + " " + " ".join(repr(float(c)) for c in row[1:]) + "\n")
    print(f"wrote {len(rows)} rows to {OUT}")


if __name__ == "__main__":
    main()
