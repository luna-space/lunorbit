#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Reference data for SGP4 (spec 0023 test 1).

Writes data/sgp4_reference.txt, read by the C++ tests: for each object of the paper's verification set
(SGP4-VER.TLE, Vallado et al. 2006, as the `sgp4` package distributes it):

- elements: its elements as the package parses them (Kozai mean motion in rad/min, e, i, node, argument of perigee,
  mean anomaly in rad, B* in 1/Earth radii);
- deep: an object of SDP4's (a period of 225 minutes or more), which lunorbit refuses;
- state: the TEME position [km] and velocity [km/s] at the minutes since the epoch the test set names (its start,
  stop and step), from the `sgp4` package (Rhodes, MIT: Vallado's reference code, WGS-72, the improved mode);
- error: the package's error code where it stops (a decay).

The package's states are checked here against the paper's published output (tcppver.out, eight decimals): the largest
differences are printed.

And for TEME (spec 0023 test 3):

- gmst: ERFA's eraGmst82 at UT1 Julian dates 2451545.0 + n + f;
- teme: a state in TEME and the same in ITRF at a TDB epoch inside the 2026 EOP excerpt (2025-11-21 to 2026-01-20,
  as gen_earth_orientation_reference.py's matrices): r_ITRF = rpom R3( GMST82 ) r_TEME with ERFA's eraPom00 (xp, yp,
  s') and the EOP interpolated as there; v_PEF = R3 v_TEME - omega x r_PEF, omega = 7.292115146706979e-5 rad/s.

    cd oracle/independent && ../../.venv-oracle/bin/python gen_sgp4_reference.py
"""

import os
import pathlib

import erfa
import numpy as np
import sgp4
from sgp4.api import WGS72, Satrec

from gen_earth_orientation_reference import EXCERPTS, dyadic, eop_at, read_excerpt, tdb_minus_tt

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "data", "sgp4_reference.txt")
PACKAGE = pathlib.Path(sgp4.__file__).parent


def cases():
    """(line 1, line 2, start, stop, step) of the verification set."""
    lines = [line for line in (PACKAGE / "SGP4-VER.TLE").read_text().splitlines() if line[:2] in ("1 ", "2 ")]
    for first, second in zip(lines[0::2], lines[1::2]):
        start, stop, step = (float(v) for v in second[69:].split()[:3])
        yield first, second[:69], start, stop, step


def published():
    """The paper's output: {satellite: {minutes: (x, y, z, vx, vy, vz)}}."""
    out, current = {}, None
    for line in (PACKAGE / "tcppver.out").read_text().splitlines():
        parts = line.split()
        if len(parts) == 2 and parts[1] == "xx":
            current = out.setdefault(parts[0], {})
        elif current is not None and len(parts) >= 7:
            try:
                values = [float(v) for v in parts[:7]]
            except ValueError:
                continue
            current[values[0]] = tuple(values[1:7])
    return out


def times(start, stop, step):
    """The test driver's times: from start by step while before stop, then stop."""
    out, t = [], start
    while t < stop:
        out.append(t)
        t += step
    out.append(stop)
    return out


def teme_lines():
    rng = np.random.default_rng(23)
    out = []
    for n in [0.0, 9500.0] + [float(v) for v in rng.integers(9000, 10000, 20)]:
        for f in (0.0, 0.25, dyadic(rng.uniform(0.0, 1.0) * 1024.0) / 1024.0):
            out.append(f"gmst {n!r} {f!r} {float(erfa.gmst82(2451545.0 + n, f))!r}\n")
    rows = read_excerpt(EXCERPTS["2026"])
    lo, hi = (61000.0 - 51544.0) * 86400.0, (61060.0 - 51544.0) * 86400.0
    omega = 7.292115146706979e-5
    for d_tdb in [dyadic(x) for x in rng.uniform(lo, hi, 40)]:
        q = tdb_minus_tt((d_tdb - 43200.0) / 86400.0 / 36525.0)
        d_tt = d_tdb - q
        d_tai = d_tt - 32.184
        ut1_tai, xp, yp, _, _ = eop_at(rows, d_tai)
        ut1 = (d_tai + ut1_tai - 43200.0) / 86400.0
        n = float(np.floor(ut1))
        theta = erfa.gmst82(2451545.0 + n, ut1 - n)
        tt2 = (d_tt - 43200.0) / 86400.0
        rpom = erfa.pom00(xp, yp, erfa.sp00(2451545.0, tt2))
        r3 = erfa.rz(theta, np.eye(3))
        direction = rng.normal(size=3)
        r = direction / np.linalg.norm(direction) * rng.uniform(6700.0, 7500.0)
        v = rng.normal(size=3) * 4.0
        r_pef = r3 @ r
        v_pef = r3 @ v - np.cross([0.0, 0.0, omega], r_pef)
        x_itrf = np.concatenate([rpom @ r_pef, rpom @ v_pef])
        out.append(f"teme {d_tdb!r} " + " ".join(repr(float(x)) for x in (*r, *v, *x_itrf)) + "\n")
    return out


def main():
    paper = published()
    lines = [f"# sgp4 {sgp4.__version__} (Rhodes, MIT), WGS-72, improved mode; the paper's verification set\n"]
    worst_r = worst_v = 0.0
    near = 0
    for first, second, start, stop, step in cases():
        sat = Satrec.twoline2rv(first, second, WGS72)
        name = first[2:7].strip()
        elements = (sat.no_kozai, sat.ecco, sat.inclo, sat.nodeo, sat.argpo, sat.mo, sat.bstar)
        lines.append(f"elements {name} " + " ".join(repr(float(v)) for v in elements) + "\n")
        if sat.method == "d":  # the package's deep-space flag: a period of 225 minutes or more
            lines.append(f"deep {name}\n")
            continue
        near += 1
        for t in times(start, stop, step):
            error, r, v = sat.sgp4_tsince(t)
            if error:
                lines.append(f"error {name} {t!r} {error}\n")
                break
            lines.append(f"state {name} {t!r} " + " ".join(repr(float(x)) for x in (*r, *v)) + "\n")
            expected = paper.get(name.lstrip("0") or "0", paper.get(name, {})).get(round(t, 8))
            if expected:
                worst_r = max(worst_r, max(abs(a - b) for a, b in zip(r, expected[:3])))
                worst_v = max(worst_v, max(abs(a - b) for a, b in zip(v, expected[3:])))
    lines += teme_lines()
    with open(OUT, "w") as f:
        f.writelines(lines)
    print(f"wrote {OUT}: {near} near-Earth objects; the package against the paper's output: "
          f"{worst_r:.2e} km, {worst_v:.2e} km/s")


if __name__ == "__main__":
    main()
