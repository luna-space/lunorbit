#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Reference data for the OPM's osculating Keplerian elements (spec 0025 test 4).

Writes data/opm_reference.txt: states [km, km/s] about the Earth and, by CSPICE's oscltx through SpiceyPy, their
semi-major axis [km], eccentricity, inclination, right ascension of the ascending node, argument of pericentre and
true anomaly [deg, 0 to 360); and one hyperbolic state, which has no such elements.

Independent of lunorbit: the states are numbers written here (a low near-circular orbit at 51.6 degrees, an eccentric
orbit, a near-polar one, a retrograde one), the elements are CSPICE's.

    cd oracle/independent && ../../.venv-oracle/bin/python gen_opm_reference.py
"""

import math
import os

import spiceypy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
GM = 398600.4415  # km^3/s^2
STATES = (
    ("ellipse", (-2775.03475, 4524.24941, 4207.43331, -3.641793804, -5.665088134, 3.679500667)),
    ("ellipse", (5102.50960, 6123.01152, 6378.13630, -4.74321960, 0.79053660, 5.53375619)),
    ("ellipse", (-1021.4, -6812.3, 915.2, 0.9871, -1.1532, -7.4526)),
    ("ellipse", (6778.137, 0.0, 12.5, 0.01, -4.7631, -5.9987)),
    ("hyperbola", (7000.0, 0.0, 0.0, 0.0, 9.0, 6.0)),
)


def main():
    lines = [
        "# kind x y z vx vy vz [km, km/s] gm [km^3/s^2] a [km] e i raan argp nu [deg]: gen_opm_reference.py",
    ]
    for kind, state in STATES:
        el = sp.oscltx(list(state), 0.0, GM)
        ecc, inc, node, argp, nu, a = el[1], el[2], el[3], el[4], el[8], el[9]
        assert (ecc < 1.0) == (kind == "ellipse"), (kind, ecc)
        angles = [math.degrees(x) % 360.0 for x in (inc, node, argp, nu)]
        numbers = list(state) + [GM, a, ecc] + angles
        lines.append(kind + " " + " ".join(repr(float(x)) for x in numbers))
    with open(os.path.join(HERE, "data", "opm_reference.txt"), "w", encoding="ascii", newline="\n") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
