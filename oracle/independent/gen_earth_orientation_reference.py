#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""PyERFA reference data for Earth orientation (spec 0011, tests 1 to 4 and 6).

Writes data/earth_orientation_reference.txt, read by the C++ tests on every target:

- series: X, Y, s (eraXys06a) and the 14 fundamental arguments (eraFa*03) at TT epochs, 1990 to 2050;
- era:    the Earth rotation angle (eraEra00) for UT1 Julian dates split into whole days and a fraction;
- sp:     s' (eraSp00);
- dtdb:   TDB - TT, geocentric (eraDtdb with the observer terms zero);
- eop:    4-point Lagrange interpolation of the finals2000A excerpts (UT1 - TAI, pole, dX, dY), done here
          independently of lunorbit, at TAI epochs, also across the leap second of 2016-12-31;
- c2t:    the ITRS -> GCRS matrix (eraC2tcio with eraC2ixys, eraEra00, eraPom00, transposed) at TDB epochs, with
          TDB - TT from USNO Circular 179 eq. 2.6 (as lunorbit) and the EOP interpolated here.

Epochs are dyadic (whole seconds plus 10 binary fraction bits), exact in every library.

    cd oracle/independent && ../../.venv-oracle/bin/python gen_earth_orientation_reference.py
"""

import math
import os

import erfa
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
OUT = os.path.join(DATA, "earth_orientation_reference.txt")
EXCERPTS = {"2016": "finals2000A_2016.txt", "2026": "finals2000A_2026.txt"}
AS2R = math.pi / 648000.0


def dyadic(x):
    return float(round(float(x) * 1024.0)) / 1024.0


def tdb_minus_tt(t):
    """USNO Circular 179 eq. 2.6 [s], t TT centuries (spec 0011 (2))."""
    return (0.001657 * math.sin(628.3076 * t + 6.2401) + 0.000022 * math.sin(575.3385 * t + 4.2970)
            + 0.000014 * math.sin(1256.6152 * t + 6.1969) + 0.000005 * math.sin(606.9777 * t + 4.0212)
            + 0.000005 * math.sin(52.9691 * t + 0.4444) + 0.000002 * math.sin(21.3299 * t + 5.5431)
            + 0.000010 * t * math.sin(628.3076 * t + 4.2490))


def read_excerpt(name):
    rows = []
    for line in open(os.path.join(DATA, name)):
        try:
            mjd = float(line[7:15])
            xp, yp, dut = float(line[18:27]), float(line[37:46]), float(line[58:68])
        except ValueError:
            continue
        dx = float(line[97:106]) if line[97:106].strip() else 0.0
        dy = float(line[116:125]) if line[116:125].strip() else 0.0
        rows.append((mjd, xp, yp, dut, dx, dy))
    return rows


def tai_minus_utc(mjd):
    """TAI - UTC for the UTC day of this MJD (ERFA's table)."""
    y, m, d, _ = erfa.jd2cal(2400000.5, mjd)
    return erfa.dat(y, m, d, 0.0)


def eop_at(rows, d_tai):
    """Spec 0011 'EOP': rows k-1..k+2 around the MJD (UTC) of the TAI epoch; UT1 - TAI interpolated."""
    day_tai = math.floor(d_tai / 86400.0)
    dat = tai_minus_utc(51544.0 + day_tai)
    x = 51544.0 + day_tai + (d_tai - day_tai * 86400.0 - dat) / 86400.0
    k = int(math.floor(x - rows[0][0]))
    assert 1 <= k and k + 2 < len(rows)
    pts = rows[k - 1:k + 3]
    w = [math.prod((x - pts[j][0]) / (pts[i][0] - pts[j][0]) for j in range(4) if j != i) for i in range(4)]
    ut1_tai = sum(w[i] * (pts[i][3] - tai_minus_utc(pts[i][0])) for i in range(4))
    xp = sum(w[i] * pts[i][1] for i in range(4)) * AS2R
    yp = sum(w[i] * pts[i][2] for i in range(4)) * AS2R
    dx = sum(w[i] * pts[i][4] for i in range(4)) * AS2R * 1e-3
    dy = sum(w[i] * pts[i][5] for i in range(4)) * AS2R * 1e-3
    return ut1_tai, xp, yp, dx, dy


def main():
    rng = np.random.default_rng(20261109)
    lines = [f"# PyERFA {erfa.__version__} (ERFA {erfa.version.erfa_version}); spec 0011. Units: rad, s, TT centuries.\n"]

    # Series, s', TDB - TT at TT epochs (seconds from 2000-01-01T00:00:00 TT), 1990 to 2050.
    for d_tt in [43200.0] + [dyadic(x) for x in rng.uniform(-3.2e8, 1.6e9, 200)]:
        days = (d_tt - 43200.0) / 86400.0
        t = days / 36525.0
        x, y, s = (float(v) for v in erfa.xys06a(2451545.0, days))
        args = [erfa.fal03(t), erfa.falp03(t), erfa.faf03(t), erfa.fad03(t), erfa.faom03(t), erfa.fame03(t),
                erfa.fave03(t), erfa.fae03(t), erfa.fama03(t), erfa.faju03(t), erfa.fasa03(t), erfa.faur03(t),
                erfa.fane03(t), erfa.fapa03(t)]
        ut = (days % 1.0)
        dtdb = erfa.dtdb(2451545.0, days, ut, 0.0, 0.0, 0.0)
        lines.append(f"series {d_tt!r} {x!r} {y!r} {s!r} " + " ".join(repr(float(a)) for a in args) + "\n")
        lines.append(f"sp {d_tt!r} {float(erfa.sp00(2451545.0, days))!r}\n")
        lines.append(f"dtdb {d_tt!r} {float(dtdb)!r}\n")

    # ERA for UT1 Julian dates 2451545.0 + n + f.
    for n in [0.0, -3650.0, 9500.0] + [float(v) for v in rng.integers(-9000, 18000, 60)]:
        for f in (0.0, 0.25, dyadic(rng.uniform(0.0, 1.0) * 1024.0) / 1024.0):
            lines.append(f"era {n!r} {f!r} {float(erfa.era00(2451545.0 + n, f))!r}\n")

    # EOP interpolation at TAI epochs (seconds from 2000-01-01T00:00:00 TAI).
    for tag, name in EXCERPTS.items():
        rows = read_excerpt(name)
        lo = (rows[1][0] - 51544.0) * 86400.0 + 40.0
        hi = (rows[-3][0] - 51544.0) * 86400.0 - 40.0
        epochs = [dyadic(x) for x in rng.uniform(lo, hi, 60)]
        if tag == "2016":  # around the leap second at the end of 2016-12-31 (UTC day 6209 since 2000)
            mid = (57754.0 - 51544.0) * 86400.0
            epochs += [mid + 36.0, mid + 36.5, mid + 37.0, mid + 37.5, mid - 3600.0, mid + 3600.0]
        for d in epochs:
            v = eop_at(rows, d)
            lines.append(f"eop {tag} {d!r} " + " ".join(repr(float(a)) for a in v) + "\n")

    # Full matrices at TDB epochs (seconds from 2000-01-01T00:00:00 TDB) inside the 2026 excerpt.
    rows = read_excerpt(EXCERPTS["2026"])
    lo = (61000.0 - 51544.0) * 86400.0  # 2025-11-21
    hi = (61060.0 - 51544.0) * 86400.0  # 2026-01-20
    for d_tdb in [dyadic(x) for x in rng.uniform(lo, hi, 100)]:
        q = tdb_minus_tt((d_tdb - 43200.0) / 86400.0 / 36525.0)
        d_tt = d_tdb - q
        d_tai = d_tt - 32.184
        ut1_tai, xp, yp, dx, dy = eop_at(rows, d_tai)
        tt2 = (d_tt - 43200.0) / 86400.0
        x, y, s = (float(v) for v in erfa.xys06a(2451545.0, tt2))
        rc2i = erfa.c2ixys(x + dx, y + dy, s)
        ut1 = (d_tai + ut1_tai - 43200.0) / 86400.0
        n = math.floor(ut1)
        era = erfa.era00(2451545.0 + n, ut1 - n)
        rpom = erfa.pom00(xp, yp, erfa.sp00(2451545.0, tt2))
        r = np.asarray(erfa.c2tcio(rc2i, era, rpom)).T
        lines.append(f"c2t {d_tdb!r} {q!r} " + " ".join(repr(float(v)) for v in r.reshape(9)) + "\n")

    with open(OUT, "w") as f:
        f.writelines(lines)
    print(f"wrote {OUT} ({len(lines)} lines)")


if __name__ == "__main__":
    main()
