#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""SPICE reference states for the in-house SPK reader (spec 0002, acceptance tests 2 and 8).

Writes data/de432s_states.txt: geometric states (no aberration, J2000 axes, km and km/s) from CSPICE
(SpiceyPy) for body pairs of de432s.bsp at dyadic epochs (whole seconds plus 10 binary fraction bits,
so the epoch is exact in every library). Read by the C++ tests on every target, including the
on-board build under QEMU, where CALCEPH is not linked.

    cd oracle/independent && ../../.venv-oracle/bin/python gen_spk_reference.py
"""

import hashlib
import os

import numpy as np
import spiceypy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
SPK = os.path.join(HERE, "..", "cache", "de432s.bsp")
OUT = os.path.join(HERE, "data", "de432s_states.txt")

TARGETS = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 199, 299, 301, 399]
CENTERS = [0, 399]
ET_2026 = 9496.5 * 86400.0  # 2026-01-01T00:00:00 TDB


def dyadic(x):
    return float(round(float(x) * 1024.0)) / 1024.0


def main():
    sp.furnsh(SPK)
    md5 = hashlib.md5(open(SPK, "rb").read()).hexdigest()
    rng = np.random.default_rng(20261106)
    # Inside the segments' span with a margin of one second at both ends.
    start, end = -1579435200.0 + 1.0, 1577966400.0 - 1.0
    epochs = [dyadic(x) for x in rng.uniform(start, end, 100)]
    epochs += [dyadic(x) for x in rng.uniform(ET_2026, ET_2026 + 365.25 * 86400.0, 50)]
    with open(OUT, "w") as f:
        f.write(f"# de432s.bsp (MD5 {md5}) states from {sp.tkvrsn('TOOLKIT')} via SpiceyPy {sp.__version__}\n")
        f.write("# geometric, J2000 axes; columns: target center et_tdb_s x y z vx vy vz (km, km/s)\n")
        for et in epochs:
            for c in CENTERS:
                for t in TARGETS:
                    if t == c:
                        continue
                    s, _ = sp.spkgeo(t, et, "J2000", c)
                    f.write(f"{t} {c} {et!r} " + " ".join(repr(float(v)) for v in s) + "\n")
    print("wrote", OUT, os.path.getsize(OUT), "bytes")


if __name__ == "__main__":
    main()
