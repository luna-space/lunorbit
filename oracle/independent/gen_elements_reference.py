#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Elements of a state and back, and the anomalies (spec 0042 section 4.4, tests 1 and 2).

Part 1, the conversions: for elements (r_p, e, i, node, argument of periapsis, true anomaly) of ellipses (among them
near-circular, near-equatorial and retrograde ones) and hyperbolas, CSPICE's `conics` gives the state, and CSPICE's
`oscelt` the elements of that state again (its own way back: the node, the argument of periapsis and the mean anomaly
at the epoch). The other forms' values follow from those by their definitions, in mpmath at 40 digits: the modified
equinoctial elements p = r_p ( 1 + e ), f + i g = e exp( i ( omega + Omega ) ), h + i k = tan( i / 2 ) exp( i Omega ),
L = Omega + omega + nu, and the near-circular set a, e exp( i omega ), i, Omega, u = omega + nu.

Part 2, the anomalies: for an eccentricity and a mean anomaly, mpmath's root of Kepler's equation at 40 digits
(M = E - e sin E below e = 1, M = e sinh H - H beyond it) and the true anomaly from it.

Writes data/elements_reference.txt:
    elements mu  x y z vx vy vz  a e i node omega nu  M  p f g h k L  ex ey u   (the elements given to conics)
    oscelt   mu  x y z vx vy vz  rp e i node omega M                            (oscelt's of the same state)
    anomaly  e M E nu                                                           (E the hyperbolic anomaly beyond 1)

    cd oracle/independent && ../../.venv-oracle/bin/python -I gen_elements_reference.py
"""

import math
import os
import sys

import mpmath as mp
import numpy as np
import spiceypy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "data", "elements_reference.txt")
MU_MOON = 4902.800118
MU_EARTH = 398600.435436
MU_SUN = 132712440041.27942

mp.mp.dps = 40


def mean_of_true(e, nu):
    """The mean anomaly of a true anomaly, in mpmath: the closed forms."""
    e, nu = mp.mpf(e), mp.mpf(nu)
    if e < 1:
        big_e = 2 * mp.atan(mp.sqrt((1 - e) / (1 + e)) * mp.tan(nu / 2))
        return big_e - e * mp.sin(big_e), big_e
    big_h = 2 * mp.atanh(mp.sqrt((e - 1) / (e + 1)) * mp.tan(nu / 2))
    return e * mp.sinh(big_h) - big_h, big_h


def kinds(rng, mu):
    """Elements (rp, e, i, node, omega, nu) of each kind for a body: ordinary ellipses, near-circular, near-equatorial,
    retrograde, eccentric, hyperbolas."""
    radius = {MU_MOON: 1800.0, MU_EARTH: 6600.0, MU_SUN: 1.2e8}[mu]
    cases = []

    def angles():
        return float(rng.uniform(-math.pi, math.pi)), float(rng.uniform(-math.pi, math.pi))

    for _ in range(6):  # ordinary
        cases.append((rng.uniform(0.01, 0.6), rng.uniform(0.1, 1.4), *angles()))
    for _ in range(3):  # near-circular
        cases.append((10.0 ** rng.uniform(-6.0, -3.0), rng.uniform(0.1, 1.4), *angles()))
    for _ in range(3):  # near-equatorial
        cases.append((rng.uniform(0.01, 0.6), 10.0 ** rng.uniform(-6.0, -3.0), *angles()))
    for _ in range(3):  # retrograde
        cases.append((rng.uniform(0.01, 0.6), rng.uniform(1.7, 3.0), *angles()))
    for _ in range(3):  # eccentric
        cases.append((rng.uniform(0.9, 0.99), rng.uniform(0.1, 1.4), *angles()))
    for _ in range(6):  # hyperbolas
        cases.append((float(rng.choice([rng.uniform(1.02, 1.5), rng.uniform(1.5, 8.0)])), rng.uniform(0.1, 3.0), *angles()))
    rows = []
    for e, i, node, omega in cases:
        e, i = float(e), float(i)
        rp = float(rng.uniform(1.1, 3.0)) * radius
        limit = math.acos(-1.0 / e) if e > 1.0 else math.pi
        nu = float(rng.uniform(-0.9, 0.9)) * limit
        rows.append((rp, e, i, node, omega, nu))
    return rows


def element_rows(rng):
    rows = []
    for mu in (MU_EARTH, MU_MOON, MU_SUN):
        for rp, e, i, node, omega, nu in kinds(rng, mu):
            mean, _ = mean_of_true(e, nu)
            state = [float(v) for v in sp.conics([rp, e, i, node, omega, float(mean), 0.0, mu], 0.0)]
            a = rp / (1.0 - e)
            m = lambda v: mp.mpf(v)  # noqa: E731
            p = m(rp) * (1 + m(e))
            f = m(e) * mp.cos(m(omega) + m(node))
            g = m(e) * mp.sin(m(omega) + m(node))
            h = mp.tan(m(i) / 2) * mp.cos(m(node))
            k = mp.tan(m(i) / 2) * mp.sin(m(node))
            big_l = m(node) + m(omega) + m(nu)
            ex = m(e) * mp.cos(m(omega))
            ey = m(e) * mp.sin(m(omega))
            u = m(omega) + m(nu)
            rows.append(("elements", mu, *state, a, e, i, node, omega, nu, float(mean),
                         *[float(v) for v in (p, f, g, h, k, big_l, ex, ey, u)]))
            back = sp.oscelt(state, 0.0, mu)
            rows.append(("oscelt", mu, *state, *[float(v) for v in back[:6]]))
    return rows


def anomaly_rows(rng):
    rows = []
    eccentricities = [0.0, 1e-8, 0.001, 0.1, 0.5, 0.9, 0.99, 0.999, 1.001, 1.01, 1.5, 3.0, 10.0]
    for e in eccentricities:
        for _ in range(8):
            if e < 1.0:
                mean = mp.mpf(float(rng.uniform(-math.pi, math.pi)))
                big_e = mp.findroot(lambda x: x - e * mp.sin(x) - mean, mean)  # noqa: B023
                nu = 2 * mp.atan(mp.sqrt((1 + mp.mpf(e)) / (1 - mp.mpf(e))) * mp.tan(big_e / 2))
            else:
                mean = mp.mpf(float(rng.uniform(-20.0, 20.0)))
                start = mp.asinh(mean / e)
                big_e = mp.findroot(lambda x: e * mp.sinh(x) - x - mean, start)  # noqa: B023
                nu = 2 * mp.atan(mp.sqrt((mp.mpf(e) + 1) / (mp.mpf(e) - 1)) * mp.tanh(big_e / 2))
            rows.append(("anomaly", e, float(mean), float(big_e), float(nu)))
    return rows


def main():
    rng = np.random.default_rng(20261230)
    rows = element_rows(rng) + anomaly_rows(rng)
    with open(OUT, "w", encoding="utf-8") as out:
        out.write("# gen_elements_reference.py: CSPICE's conics and oscelt, mpmath (spec 0042 section 4.4)\n")
        for row in rows:
            out.write(" ".join([row[0]] + [repr(float(v)) for v in row[1:]]) + "\n")
    print(f"{OUT}: {len(rows)} rows")


if __name__ == "__main__":
    main()
