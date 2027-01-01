#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Lambert's problem: two states of one conic (spec 0042 section 4.4, test 7).

Each row is a conic's states at two epochs from CSPICE's `conics`, so the velocities at both ends are known without
any Lambert solver: a solver given the two positions and the time between them must have those velocities among its
solutions with the row's count of full revolutions. Ellipses (eccentricities from 0 to 0.97, up to four revolutions)
and hyperbolas about the Earth, the Moon and the Sun, in both senses about z; positions within 1e-3 rad of one line
are left out (the transfer's plane is not defined there, and a solver refuses them).

Writes data/lambert_reference.txt:
    lambert mu  x1 y1 z1  x2 y2 z2  tof  vx1 vy1 vz1  vx2 vy2 vz2  revolutions prograde
(prograde 1: the conic's angular momentum along +z.)

    cd oracle/independent && ../../.venv-oracle/bin/python -I gen_lambert_reference.py
"""

import math
import os
import random
import sys

import spiceypy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "data", "lambert_reference.txt")
SCALES = {398600.4418: 7000.0, 4902.800066: 1900.0, 1.32712440018e11: 1.0e8}  # gm [km^3/s^2]: a periapsis [km]


def rows():
    rng = random.Random(20261230)
    out = []
    for mu, scale in SCALES.items():
        for case in range(60):
            hyperbola = case % 6 == 5
            e = rng.uniform(1.05, 2.5) if hyperbola else rng.choice((0.0, 1e-4, 0.01, 0.2, 0.6, 0.9, 0.97))
            rp = scale * rng.uniform(1.0, 6.0)
            inc = math.radians(rng.choice((0.5, 28.5, 63.4, 89.0, 98.0, 120.0, 179.0)))
            node = rng.uniform(0.0, 2.0 * math.pi)
            argp = rng.uniform(0.0, 2.0 * math.pi)
            if hyperbola:
                a = rp / (e - 1.0)
                n = math.sqrt(mu / a**3)
                m1 = rng.uniform(-2.0, 1.0)
                dt = rng.uniform(0.3, 2.5) / n
                revolutions = 0
            else:
                a = rp / (1.0 - e)
                n = math.sqrt(mu / a**3)
                period = 2.0 * math.pi / n
                m1 = rng.uniform(0.0, 2.0 * math.pi)
                revolutions = (0, 0, 0, 1, 2, 4)[case % 6]
                dt = (revolutions + rng.uniform(0.07, 0.93)) * period
            elements = [rp, e, inc, node, argp, m1, 0.0, mu]
            s1 = sp.conics(elements, 0.0)
            s2 = sp.conics(elements, dt)
            # The solver's sense: the transfer's angular momentum along +z.
            prograde = 1 if sp.vcrss(s1[:3], s1[3:])[2] > 0.0 else 0
            across = sp.vnorm(sp.vcrss(s1[:3], s2[:3]))
            if across < 1e-3 * sp.vnorm(s1[:3]) * sp.vnorm(s2[:3]):
                continue
            numbers = " ".join(repr(float(v)) for v in (mu, *s1[:3], *s2[:3], dt, *s1[3:], *s2[3:]))
            out.append(f"lambert {numbers} {revolutions} {prograde}")
    return out


def main():
    lines = rows()
    with open(OUT, "w", encoding="utf-8", newline="\n") as out:
        out.write("# gen_lambert_reference.py: two states of one conic by CSPICE's conics (spec 0042 section 4.4)\n")
        out.write("\n".join(lines) + "\n")
    print(f"{OUT}: {len(lines)} rows")


if __name__ == "__main__":
    main()
