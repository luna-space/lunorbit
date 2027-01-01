#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Reference data for the low-precision Sun and Moon of the averaged dynamics (spec 0028 test 55).

Writes data/bodies_reference.txt: every 2.5 days from 2026-01-01 to 2028-12-31 (TDB), the seconds of TDB past
J2000.0 (2000-01-01 12:00 TDB, SPICE's ET), and the geocentric positions [km] of the Sun and of the Moon in J2000
(EME2000) from DE432s by SpiceyPy: et, sun x y z, moon x y z.

Independent of lunorbit: SPICE reads the kernel itself (spkpos, no light time).

    cd oracle/independent && ../../.venv-oracle/bin/python gen_bodies_reference.py
"""

import os

import spiceypy

HERE = os.path.dirname(os.path.abspath(__file__))
KERNEL = os.path.join(HERE, "..", "cache", "de432s.bsp")
DAY = 86400.0
# ET of 2026-01-01T00:00:00 TDB: 26 years from 2000-01-01T12:00 TDB, less half a day.
START = (26 * 365 + 7) * DAY - 0.5 * DAY


def main() -> None:
    spiceypy.furnsh(KERNEL)
    lines = ["# et_tdb_s sun_x sun_y sun_z moon_x moon_y moon_z [km], J2000, geocentric, DE432s"]
    et = START
    end = START + (3 * 365 + 1) * DAY
    while et <= end:
        sun, _ = spiceypy.spkpos("10", et, "J2000", "NONE", "399")
        moon, _ = spiceypy.spkpos("301", et, "J2000", "NONE", "399")
        lines.append(" ".join(f"{v:.6f}" for v in (et, *sun, *moon)))
        et += 2.5 * DAY
    with open(os.path.join(HERE, "data", "bodies_reference.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    spiceypy.kclear()


if __name__ == "__main__":
    main()
