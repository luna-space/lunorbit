#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The shadows' contacts on a low lunar orbit over a day (spec 0037 test 3), by SpiceyPy's gfoclt.

A circle 100 km above the Moon whose plane holds the Sun's direction at the start, flown from 2026-03-03T00:00:00 TDB
for a day (the total lunar eclipse of 2026-03-03: the Moon in the Earth's shadow for hours, beside the Moon's own every
revolution) by SciPy's DOP853 at rtol and atol 1e-13 in the Moon's point mass with the Earth and the Sun as third
bodies (de440s.bsp by spkezr, no aberration correction; the GMs below), written as an SPK of type 13 (states every 30
s, Hermite of degree 7) for a spacecraft of NAIF id -1037, and the occultations of the Sun by the Moon and by the Earth
seen from it found by gfoclt (no aberration correction; spheres of the equatorial radii, pck00011's for the Moon and the
Sun, the Earth's 6378.1366 km as a sphere, as spec 0014's occulters are; the search step 5 s, below the shortest
partial phase): each window of ANY (the penumbra's contacts) and FULL (the umbra's).

Writes data/eclipse_reference.txt: the inputs' digests, the GMs, the start (TDB seconds from 2000-01-01T00:00:00 and the
state about the Moon in J2000), then per line an occulter, a kind (penumbra or umbra), and its window's entry and exit
[TDB seconds from 2000-01-01T00:00:00].

    cd oracle/independent && ../../.venv-oracle/bin/python -I gen_eclipse_reference.py
"""

import hashlib
import math
import os
import tempfile

import numpy as np
import spiceypy as sp
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, "..", "cache")
DE440S = os.path.join(CACHE, "de440s.bsp")
PCK = os.path.join(CACHE, "pck00011.tpc")
OUT = os.path.join(HERE, "data", "eclipse_reference.txt")

GM = {"MOON": 4902.800118, "EARTH": 398600.435507, "SUN": 132712440041.279419}  # km^3/s^2, DE440's
RADIUS = 1837.4  # km: 100 km above the Moon's 1737.4
DAY = 86400.0
T0 = 9558 * DAY  # TDB seconds from 2000-01-01T00:00:00: 2026-03-03T00:00:00
ET0 = T0 - 43200.0
SPACING = 30.0  # s, the SPK's states
SPACECRAFT = -1037


def digest(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def body(target, et):
    return np.array(sp.spkezr(target, et, "J2000", "NONE", "MOON")[0])


def rates(et, x):
    r = x[:3]
    a = -GM["MOON"] * r / np.linalg.norm(r) ** 3
    for name in ("EARTH", "SUN"):
        b = body(name, et)[:3]
        d = r - b
        a -= GM[name] * (d / np.linalg.norm(d) ** 3 + b / np.linalg.norm(b) ** 3)
    return np.concatenate([x[3:], a])


def main():
    sp.kclear()
    sp.furnsh(DE440S)
    sp.furnsh(PCK)
    # The Earth a sphere of its equatorial radius (spec 0014's occulters).
    sp.pdpool("BODY399_RADII", [6378.1366, 6378.1366, 6378.1366])

    s = body("SUN", ET0)[:3]
    s /= np.linalg.norm(s)
    n = np.cross(s, [0.0, 0.0, 1.0])
    n /= np.linalg.norm(n)
    x0 = np.concatenate([RADIUS * s, math.sqrt(GM["MOON"] / RADIUS) * n])

    grid = ET0 + SPACING * np.arange(int(DAY / SPACING) + 1)
    flown = solve_ivp(rates, (grid[0], grid[-1]), x0, method="DOP853", rtol=1e-13, atol=1e-13, t_eval=grid)
    assert flown.success, flown.message
    states = flown.y.T

    lines = [
        "# spec 0037 test 3: the shadows' contacts on a low lunar orbit by gfoclt (gen_eclipse_reference.py); "
        f"SpiceyPy {sp.__version__}",
        f"# de440s.bsp {digest(DE440S)}",
        f"# pck00011.tpc {digest(PCK)}",
        "gm " + " ".join(f"{GM[k]!r}" for k in ("MOON", "EARTH", "SUN")),
        f"start {T0!r} " + " ".join(f"{v:.17e}" for v in x0),
    ]
    with tempfile.TemporaryDirectory() as work:
        path = os.path.join(work, "llo.bsp")
        handle = sp.spkopn(path, "LLO", 0)
        sp.spkw13(handle, SPACECRAFT, 301, "J2000", grid[0], grid[-1], "LLO", 7, len(grid), states, grid)
        sp.spkcls(handle)
        sp.furnsh(path)
        window = sp.cell_double(2)
        sp.wninsd(grid[0], grid[-1], window)
        for occulter in ("MOON", "EARTH"):
            for kind, occultation in (("penumbra", "ANY"), ("umbra", "FULL")):
                result = sp.cell_double(2000)
                sp.gfoclt(occultation, occulter, "ELLIPSOID", f"IAU_{occulter}", "SUN", "ELLIPSOID", "IAU_SUN",
                          "NONE", str(SPACECRAFT), 5.0, window, result)
                for i in range(sp.wncard(result)):
                    entry, exit_ = sp.wnfetd(result, i)
                    lines.append(f"{occulter.capitalize()} {kind} {entry + 43200.0!r} {exit_ + 43200.0!r}")
        sp.unload(path)
    with open(OUT, "w") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines[3:]))


if __name__ == "__main__":
    main()
