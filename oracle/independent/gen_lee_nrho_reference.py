#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Lee's 15-year 9:2 NRHO's perilunes over its first year (spec 0034 test 7).

Writes data/lee_nrho_reference.txt: each perilune of NAIF's sample NRHO (D. Lee, JSC; object -60000 about the Earth,
2020-01-02 to 2035-02-11) in its first year, found by CSPICE's gfdist (a local minimum of the distance from the Moon,
a step of an hour) over the file's coverage, with the distance and the Moon-centred state in J2000 by spkezr (the
Moon from the tests' de440s.bsp, no aberration correction); the apolunes' epochs and distances between them. Read by
python/tests/test_three_body.py (spec 0034 tests 6 and 7).

Lee's SPK (41 MB) is not in oracle/cache: download it into a directory of its own and give its path,

    mkdir -p ~/naif-lee && curl -o ~/naif-lee/receding_horiz_3189_1burnApo_DiffCorr_15yr.bsp \\
        https://naif.jpl.nasa.gov/pub/naif/misc/MORE_PROJECTS/DSG/receding_horiz_3189_1burnApo_DiffCorr_15yr.bsp
    cd oracle/independent && ../../.venv-oracle/bin/python -I gen_lee_nrho_reference.py \\
        ~/naif-lee/receding_horiz_3189_1burnApo_DiffCorr_15yr.bsp
"""

import hashlib
import os
import sys

import spiceypy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
DE440S = os.path.join(HERE, "..", "cache", "de440s.bsp")
OUT = os.path.join(HERE, "data", "lee_nrho_reference.txt")
LEE = -60000
YEAR = 365.25 * 86400.0
STEP = 3600.0  # gfdist's step: far below the half revolution (3.3 days) between a perilune and an apolune


def digest(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def extrema(relate, window):
    result = sp.cell_double(2000)
    sp.gfdist(str(LEE), "NONE", "301", relate, 0.0, 0.0, STEP, 1000, window, result)
    return [sp.wnfetd(result, i)[0] for i in range(sp.wncard(result))]


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    spk = sys.argv[1]
    sp.furnsh(DE440S)
    sp.furnsh(spk)
    coverage = sp.spkcov(spk, LEE)
    start = sp.wnfetd(coverage, 0)[0]
    window = sp.cell_double(2)
    sp.wninsd(start, start + YEAR, window)
    # The file's micro-second gaps (its label) are not in the year's window: gfdist samples the coverage's inside.
    window = sp.wnintd(window, coverage)
    perilunes = extrema("LOCMIN", window)
    apolunes = extrema("LOCMAX", window)
    lines = [
        f"# {os.path.basename(spk)} (SHA-256 {digest(spk)}), de440s.bsp (SHA-256 {digest(DE440S)})",
        f"# via {sp.tkvrsn('TOOLKIT')}, SpiceyPy {sp.__version__}; the first year from ET {start:.6f}",
        "# perilune et r x y z vx vy vz (about the Moon, J2000, km, km/s); apolune et r",
    ]
    for et in perilunes:
        s, _ = sp.spkezr(str(LEE), et, "J2000", "NONE", "301")
        r = sp.vnorm(s[:3])
        lines.append(" ".join(["perilune", f"{et:.6f}", f"{r:.6f}"] + [f"{v:.17e}" for v in s]))
    for et in apolunes:
        s, _ = sp.spkezr(str(LEE), et, "J2000", "NONE", "301")
        lines.append(" ".join(["apolune", f"{et:.6f}", f"{sp.vnorm(s[:3]):.6f}"]))
    with open(OUT, "w") as f:
        f.write("\n".join(lines) + "\n")
    print(f"wrote {OUT}: {len(perilunes)} perilunes, {len(apolunes)} apolunes")


if __name__ == "__main__":
    main()
