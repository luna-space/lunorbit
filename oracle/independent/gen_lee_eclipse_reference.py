#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The eclipses of Lee's 15-year 9:2 NRHO by the Moon and by the Earth (spec 0037 test 4), by SpiceyPy's gfoclt.

Over the whole of NAIF's sample NRHO (D. Lee, JSC; object -60000, 2020-01-02 to 2035-02-11): gfoclt's windows of ANY
(the penumbra's contacts) and FULL (the umbra's) for the Sun behind the Moon and behind the Earth, seen from the NRHO
(no aberration correction; spheres of the equatorial radii, pck00011's for the Moon and the Sun, the Earth's 6378.1366
km as a sphere, as spec 0014's occulters are; a search step of 60 s, below the shortest window). Each eclipse's depth
1 - light at its deepest by this script's own evaluation: the apparent radii and separation from spkezr's states, the
covered share of the Sun's disc by SciPy's quadrature of the overlap's chords, its least by a bounded scalar search
over the window, from the best of 200 samples (a sliver's quadrature may warn of its round-off). The summary printed
is set beside Davis et al.'s figures by spec 0037 test 4 (AAS GN&C 2020: the Moon's eclipses at most 76 minutes in
penumbra and 73 in umbra; the Earth's two partial ones in the baseline's fourteenth and fifteenth years).

Writes data/lee_eclipse_reference.txt: per eclipse a line `eclipse BODY ENTRY EXIT UMBRA_ENTRY UMBRA_EXIT DEPTH
DEEPEST` (TDB seconds from 2000-01-01T00:00:00; the umbra's `nan nan` where there is none), then `state T X Y Z VX VY
VZ`, Lee's state about the Moon in J2000 [km, km/s] at two hours before the entry (or the file's first epoch), from
which spec 0037 test 4 flies the eclipse.

    cd oracle/independent && ../../.venv-oracle/bin/python -I gen_lee_eclipse_reference.py \\
        ~/naif-lee/receding_horiz_3189_1burnApo_DiffCorr_15yr.bsp

(Lee's SPK as gen_lee_nrho_reference.py says.)
"""

import hashlib
import math
import os
import sys

import numpy as np
import spiceypy as sp
from scipy.integrate import quad
from scipy.optimize import minimize_scalar

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, "..", "cache")
DE440S = os.path.join(CACHE, "de440s.bsp")
PCK = os.path.join(CACHE, "pck00011.tpc")
OUT = os.path.join(HERE, "data", "lee_eclipse_reference.txt")
LEE = -60000
RADII = {"SUN": 695700.0, "EARTH": 6378.1366, "MOON": 1737.4}
STEP = 60.0
LEAD = 7200.0  # s before the entry: the flight's start


def digest(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def light(et, occulter):
    """The share of the Sun's disc the occulter leaves visible from Lee's NRHO at et."""
    p = sp.spkezr(str(LEE), et, "J2000", "NONE", "MOON")[0][:3]
    u = np.array(sp.spkezr("SUN", et, "J2000", "NONE", "MOON")[0][:3]) - p
    w = np.array(sp.spkezr(occulter, et, "J2000", "NONE", "MOON")[0][:3]) - p
    a = math.asin(RADII["SUN"] / np.linalg.norm(u))
    b = math.asin(min(1.0, RADII[occulter] / np.linalg.norm(w)))
    c = math.atan2(np.linalg.norm(np.cross(u, w)), float(np.dot(u, w)))
    lo, hi = max(-a, c - b), min(a, c + b)
    if lo >= hi:
        return 1.0

    def chord(x):
        return 2.0 * math.sqrt(max(0.0, min(a * a - x * x, b * b - (x - c) ** 2)))

    cut = (a * a - b * b + c * c) / (2.0 * c) if c > 0.0 else None
    points = [cut] if cut is not None and lo < cut < hi else None
    covered, _ = quad(chord, lo, hi, points=points, epsabs=1e-16, epsrel=1e-12, limit=200)
    return max(0.0, 1.0 - covered / (math.pi * a * a))


def deepest(entry, exit_, occulter):
    ts = np.linspace(entry, exit_, 200)
    values = [light(t, occulter) for t in ts]
    k = int(np.argmin(values))
    lo, hi = ts[max(k - 1, 0)], ts[min(k + 1, len(ts) - 1)]
    found = minimize_scalar(lambda t: light(t, occulter), bounds=(lo, hi), method="bounded",
                            options={"xatol": 1e-3})
    if found.fun <= values[k]:
        return float(1.0 - found.fun), float(found.x)
    return float(1.0 - values[k]), float(ts[k])


def windows(kind, occulter, cover):
    result = sp.cell_double(20000)
    sp.gfoclt(kind, occulter, "ELLIPSOID", f"IAU_{occulter}", "SUN", "ELLIPSOID", "IAU_SUN", "NONE", str(LEE), STEP,
              cover, result)
    return [sp.wnfetd(result, i) for i in range(sp.wncard(result))]


def main():
    lee = sys.argv[1]
    sp.kclear()
    sp.furnsh(DE440S)
    sp.furnsh(PCK)
    sp.furnsh(lee)
    sp.pdpool("BODY399_RADII", [6378.1366, 6378.1366, 6378.1366])
    cover = sp.spkcov(lee, LEE)
    first = sp.wnfetd(cover, 0)[0]
    lines = [
        f"# {os.path.basename(lee)} (SHA-256 {digest(lee)}), de440s.bsp (SHA-256 {digest(DE440S)}), pck00011.tpc "
        f"(SHA-256 {digest(PCK)})",
        f"# via {sp.tkvrsn('TOOLKIT')}, SpiceyPy {sp.__version__}; gfoclt ANY and FULL, step {STEP} s",
        "# eclipse body entry exit umbra_entry umbra_exit depth deepest (TDB s from 2000-01-01T00:00:00)",
        "# state t x y z vx vy vz (Lee's, about the Moon, J2000, km, km/s; the flight's start)",
    ]
    summary = {}
    for occulter in ("MOON", "EARTH"):
        anys = windows("ANY", occulter, cover)
        fulls = windows("FULL", occulter, cover)
        for entry, exit_ in anys:
            inner = [(a, b) for a, b in fulls if a >= entry and b <= exit_]
            depth, at = deepest(entry, exit_, occulter)
            u_entry, u_exit = (inner[0][0], inner[-1][1]) if inner else (math.nan, math.nan)
            lines.append(f"eclipse {occulter.capitalize()} {entry + 43200.0!r} {exit_ + 43200.0!r} "
                         f"{u_entry + 43200.0!r} {u_exit + 43200.0!r} {depth!r} {at + 43200.0!r}")
            start = max(first, entry - LEAD)
            x = sp.spkezr(str(LEE), start, "J2000", "NONE", "MOON")[0]
            lines.append(f"state {start + 43200.0!r} " + " ".join(f"{v:.17e}" for v in x))
        longest = max((b - a for a, b in anys), default=0.0)
        longest_umbra = max((b - a for a, b in fulls), default=0.0)
        summary[occulter] = (len(anys), len(fulls), longest / 60.0, longest_umbra / 60.0)
    with open(OUT, "w") as f:
        f.write("\n".join(lines) + "\n")
    for occulter, (n, m, longest, longest_umbra) in summary.items():
        print(f"{occulter}: {n} eclipses, {m} total; the longest {longest:.1f} min, in umbra {longest_umbra:.1f} min")
    for line in lines:
        if line.startswith("eclipse Earth"):
            f = line.split()
            print(f"  the Earth's: {sp.etcal(float(f[2]) - 43200.0)} TDB, "
                  f"{(float(f[3]) - float(f[2])) / 60.0:.1f} min, depth {100.0 * float(f[6]):.1f} %")


if __name__ == "__main__":
    main()
