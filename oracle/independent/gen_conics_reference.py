#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Reference data for a state's Cartesian form from its Keplerian elements (spec 0032 increment 3.4).

Writes data/conics_reference.txt: Keplerian elements (semi-major axis [km], eccentricity, inclination, right ascension
of the ascending node, argument of pericentre, true anomaly [deg]), the centre's gm [km^3/s^2], and the state [km,
km/s] from CSPICE's conics through SpiceyPy.

Independent of lunorbit: the elements are numbers written here (a low near-circular orbit, a transfer orbit, a near-polar
one, a retrograde one, a lunar one, a true anomaly past 180 deg). conics takes the mean anomaly: it comes from the true
anomaly by the eccentric anomaly here, and CSPICE's oscltx gives the true anomaly back from the state as a check.

    cd oracle/independent && ../../.venv-oracle/bin/python gen_conics_reference.py
"""

import math
import os

import spiceypy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
EARTH = 398600.4415  # km^3/s^2
MOON = 4902.800066  # km^3/s^2
ORBITS = (
    # a [km], e, i, raan, argp, nu [deg], gm
    (6878.0, 0.001, 53.0, 0.0, 0.0, 0.0, EARTH),
    (6878.0, 0.001, 53.0, 30.0, 45.0, 120.0, EARTH),
    (24396.0, 0.73, 7.0, 210.0, 178.0, 300.0, EARTH),
    (7078.0, 0.0012, 97.8, 135.0, 90.0, 200.0, EARTH),
    (7578.0, 0.02, 141.0, -60.0, 300.0, 45.0, EARTH),
    (1837.4, 0.05, 88.0, 10.0, 270.0, 179.0, MOON),
)


def mean_anomaly(e, nu):
    """The mean anomaly of the true anomaly nu [rad] on an ellipse of eccentricity e."""
    big_e = 2.0 * math.atan2(math.sqrt(1.0 - e) * math.sin(nu / 2.0), math.sqrt(1.0 + e) * math.cos(nu / 2.0))
    return big_e - e * math.sin(big_e)


def main():
    lines = [
        "# a [km] e i raan argp nu [deg] gm [km^3/s^2] x y z vx vy vz [km, km/s]: gen_conics_reference.py",
    ]
    for a, e, i, raan, argp, nu, gm in ORBITS:
        rad = [math.radians(x) for x in (i, raan, argp, nu)]
        elts = [a * (1.0 - e), e, rad[0], rad[1], rad[2], mean_anomaly(e, rad[3]), 0.0, gm]
        state = sp.conics(elts, 0.0)
        back = sp.oscltx(list(state), 0.0, gm)
        assert abs(math.remainder(back[8] - rad[3], 2.0 * math.pi)) < 1e-9, (back[8], rad[3])
        numbers = [a, e, i, raan, argp, nu, gm] + list(state)
        lines.append(" ".join(repr(float(x)) for x in numbers))
    with open(os.path.join(HERE, "data", "conics_reference.txt"), "w", encoding="ascii", newline="\n") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
