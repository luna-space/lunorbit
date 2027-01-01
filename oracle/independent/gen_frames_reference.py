#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""SPICE reference rotations for the IAU body orientation models (spec 0008, tests 2 and 3).

Writes data/iau_rotation_reference.txt: the state transformations J2000 -> IAU_<body> (sxform: the rotation R
and its rate dR/dt) from CSPICE (SpiceyPy) with NAIF's pck00011.tpc, and J2000 -> ECLIPJ2000, at dyadic ET
epochs (whole seconds plus 10 binary fraction bits, exact in every library), 1950 to 2050. Read by the C++
tests on every target.

    cd oracle/independent && ../../.venv-oracle/bin/python gen_frames_reference.py
"""

import hashlib
import os

import numpy as np
import spiceypy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
PCK = os.path.join(HERE, "..", "cache", "pck00011.tpc")
OUT = os.path.join(HERE, "data", "iau_rotation_reference.txt")

# NAIF ID and SPICE frame: the Sun, planets (Jupiter to Neptune with nutation-precession terms), the Moon.
BODIES = [
    (10, "IAU_SUN"),
    (199, "IAU_MERCURY"),
    (299, "IAU_VENUS"),
    (399, "IAU_EARTH"),
    (301, "IAU_MOON"),
    (499, "IAU_MARS"),
    (599, "IAU_JUPITER"),
    (699, "IAU_SATURN"),
    (799, "IAU_URANUS"),
    (899, "IAU_NEPTUNE"),
]


def dyadic(x):
    return float(round(float(x) * 1024.0)) / 1024.0


def main():
    sp.furnsh(PCK)
    sha = hashlib.sha256(open(PCK, "rb").read()).hexdigest()
    rng = np.random.default_rng(20261108)
    epochs = [0.0, dyadic(-1.5e9), dyadic(1.5e9)] + [dyadic(x) for x in rng.uniform(-1.5e9, 1.5e9, 60)]
    with open(OUT, "w") as f:
        f.write(f"# pck00011.tpc (SHA-256 {sha}) via {sp.tkvrsn('TOOLKIT')}, SpiceyPy {sp.__version__}\n")
        f.write("# body et  R (row-major, 9 values)  dR/dt (row-major, 9 values); body 0: ECLIPJ2000\n")
        for et in epochs:
            for body, frame in BODIES + [(0, "ECLIPJ2000")]:
                m = np.array(sp.sxform("J2000", frame, et))
                r, rdot = m[:3, :3], m[3:, :3]
                values = " ".join(f"{v:.17e}" for v in list(r.ravel()) + list(rdot.ravel()))
                f.write(f"{body} {et:.17e} {values}\n")
    print(f"wrote {OUT}: {len(epochs)} epochs x {len(BODIES) + 1} frames")


if __name__ == "__main__":
    main()
