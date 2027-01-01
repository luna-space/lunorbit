#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""SPICE reference states of bodies about others (spec 0034 test 5: Python's `Universe.state`, `scenario.body_state`
until 0.74.0).

Writes data/body_state_reference.txt: the Moon about the Earth and the Sun about the Earth-Moon barycentre by CSPICE's
spkezr (SpiceyPy; J2000, no aberration correction) from the tests' de440s.bsp (DE440, the lunar work's ephemerides),
at whole ET seconds over 2020 to 2040.
Read by python/tests/test_three_body.py.

    cd oracle/independent && ../../.venv-oracle/bin/python -I gen_body_state_reference.py
"""

import hashlib
import os

import spiceypy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
SPK = os.path.join(HERE, "..", "cache", "de440s.bsp")
OUT = os.path.join(HERE, "data", "body_state_reference.txt")

PAIRS = [("301", "399", "Moon", "Earth"), ("10", "3", "Sun", "EMB")]
# Whole ET seconds: 2020-01-01T12:00 TDB and every 397.3 days (rounded) after it, eighteen of them.
EPOCHS = [631195200.0 + round(397.3 * k) * 86400.0 + 3600.0 * k for k in range(18)]


def main():
    sp.furnsh(SPK)
    with open(SPK, "rb") as f:
        digest = hashlib.sha256(f.read()).hexdigest()
    lines = [
        f"# de440s.bsp (SHA-256 {digest}) via {sp.tkvrsn('TOOLKIT')}, SpiceyPy {sp.__version__}",
        "# body center et x y z vx vy vz (J2000, km, km/s)",
    ]
    for target, center, body, about in PAIRS:
        for et in EPOCHS:
            s, _ = sp.spkezr(target, et, "J2000", "NONE", center)
            lines.append(" ".join([body, about, f"{et:.1f}"] + [f"{v:.17e}" for v in s]))
    with open(OUT, "w") as f:
        f.write("\n".join(lines) + "\n")
    print(f"wrote {OUT}: {len(lines) - 2} states")


if __name__ == "__main__":
    main()
