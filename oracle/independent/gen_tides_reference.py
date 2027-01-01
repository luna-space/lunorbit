#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Reference data for the solid Earth tides (spec 0016, tests 1 to 3).

Writes data/tides_reference.txt, read by the C++ tests. Independent of lunorbit's code paths:

- the Moon and the Sun from SpiceyPy (DE432s, frame J2000 = ICRF for the DE ephemerides);
- the ITRS -> GCRS rotation from PyERFA as in gen_earth_orientation_reference.py (its EOP interpolation of the
  committed finals2000A excerpts);
- Step 1 (IERS 2010 eqs. (6.6), (6.7)) from the body-fixed latitude and longitude, with the Legendre functions by
  the unnormalised recursion (spec 0012's oracle), not lunorbit's Cartesian polynomials;
- Step 2 (eq. (6.8)) in its complex form eta_m sum (ip + i op) e^(i theta), with eraGmst06 and eraFa*03, the tables
  parsed here from data/iers2010_table6_5.txt;
- the pole tide (section 6.4) with the secular pole of chapter 7 (2018);
- the acceleration of the coefficient changes (degree 4) by mpmath's numerical differentiation of the potential
  (40 digits), rotated to ICRF.

The field: GM 398600.4415 km^3/s^2, R 6378.1363 km (the tests' Earth without a spherical-harmonic field), tide-free;
the Moon 4902.800066 and the Sun 132712440041.93938 km^3/s^2. Epochs: dyadic TDB seconds inside the two EOP excerpts.

    cd oracle/independent && ../../.venv-oracle/bin/python gen_tides_reference.py
"""

import cmath
import math
import os

import erfa
import mpmath as mp
import numpy as np
import spiceypy as sp

from gen_earth_orientation_reference import AS2R, EXCERPTS, dyadic, eop_at, read_excerpt, tdb_minus_tt

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
OUT = os.path.join(DATA, "tides_reference.txt")
KERNEL = os.path.join(HERE, "..", "cache", "de432s.bsp")
GM, RE = 398600.4415, 6378.1363
BODIES = {"MOON": 4902.800066, "SUN": 132712440041.93938}
LOVE2 = [complex(0.30190, 0.0), complex(0.29830, -0.00144), complex(0.30102, -0.00130)]
LOVE2_PLUS = [-0.00089, -0.00080, -0.00057]
LOVE3 = [0.093, 0.093, 0.093, 0.094]
mp.mp.dps = 40


def tables():
    """Tables 6.5a-c: per m, (Delaunay multipliers, ip, op) [1e-12], parsed from the excerpt."""
    out, section = {0: [], 1: [], 2: []}, None
    for line in open(os.path.join(DATA, "iers2010_table6_5.txt")):
        if line.startswith("#") or not line.strip():
            continue
        if line.startswith("["):
            section = line.strip()[1:-1]
            continue
        f = line.split()
        if section == "6.5a":  # ... Omega dkR dkI ip op
            g = f[-17:]
            out[1].append(([int(x) for x in g[8:13]], float(g[15]), float(g[16])))
        elif section == "6.5b":  # ... Omega dkR ip dkI op
            g = f[-17:]
            out[0].append(([int(x) for x in g[8:13]], float(g[14]), float(g[16])))
        elif section == "6.5c":  # ... Omega dkR ip
            g = f[-15:]
            out[2].append(([int(x) for x in g[8:13]], float(g[14]), 0.0))
    assert [len(out[m]) for m in (0, 1, 2)] == [21, 48, 2]
    return out


def legendre(n_max, u):
    """Fully normalised P_nm(u), n <= n_max, without the Condon-Shortley phase (spec 0012's oracle)."""
    w = mp.sqrt(1 - u * u)
    p = {}
    for m in range(0, n_max + 1):
        p_mm = mp.mpf(mp.fac2(2 * m - 1)) * w ** m if m > 0 else mp.mpf(1)
        prev, cur = mp.mpf(0), p_mm
        for n in range(m, n_max + 1):
            if n > m:
                prev, cur = cur, ((2 * n - 1) * u * cur - (n + m - 1) * prev) / (n - m)
            norm = mp.sqrt((2 - (1 if m == 0 else 0)) * (2 * n + 1) * mp.factorial(n - m) / mp.factorial(n + m))
            p[(n, m)] = norm * cur
    return p


def step1(bodies_bf):
    """Eqs. (6.6), (6.7): {(n, m): Delta C - i Delta S} for n = 2, 3 and n = 4 (m <= 2)."""
    out = {}
    sums = {}
    for (gm_j, b) in bodies_bf:
        r = mp.sqrt(sum(mp.mpf(x) ** 2 for x in b))
        lat = mp.asin(mp.mpf(b[2]) / r)
        lon = mp.atan2(mp.mpf(b[1]), mp.mpf(b[0]))
        p = legendre(3, mp.sin(lat))
        for n in (2, 3):
            for m in range(0, n + 1):
                term = (gm_j / GM) * (RE / r) ** (n + 1) * p[(n, m)] * mp.expj(-m * lon)
                sums[(n, m)] = sums.get((n, m), 0) + term
    for m in range(3):
        out[(2, m)] = LOVE2[m] / 5 * complex(sums[(2, m)])
        out[(4, m)] = LOVE2_PLUS[m] / 5 * complex(sums[(2, m)])
    for m in range(4):
        out[(3, m)] = LOVE3[m] / 7 * complex(sums[(3, m)])
    return out


def step2(tab, gmst, f):
    """Eq. (6.8): {(2, m): Delta C - i Delta S}; theta = m (gmst + pi) - N . F."""
    eta = {1: -1j, 2: 1.0}
    out = {}
    for m in (0, 1, 2):
        total = 0j
        for (n, ip, op) in tab[m]:
            theta = m * (gmst + math.pi) - sum(nk * fk for nk, fk in zip(n, f))
            total += complex(ip, op) * 1e-12 * cmath.exp(1j * theta)
        out[(2, m)] = complex(total.real, 0.0) if m == 0 else eta[m] * total
    return out


def pole(xp, yp, years):
    """Section 6.4 with the secular pole [mas] of chapter 7 eq. (21); x_p, y_p in rad."""
    m1 = xp / AS2R - 1e-3 * (55.0 + 1.677 * years)
    m2 = -(yp / AS2R - 1e-3 * (320.5 + 3.460 * years))
    return {(2, 1): complex(-1.333e-9 * (m1 + 0.0115 * m2), 1.333e-9 * (m2 - 0.0115 * m1))}  # C - iS


def potential(coef, x, y, z):
    r = mp.sqrt(x * x + y * y + z * z)
    p = legendre(4, z / r)
    lon = mp.atan2(y, x)
    total = mp.mpf(0)
    for (n, m), cs in coef.items():
        c, s = mp.mpf(cs.real), -mp.mpf(cs.imag)
        total += (RE / r) ** n * p[(n, m)] * (c * mp.cos(m * lon) + s * mp.sin(m * lon))
    return GM / r * total


def main():
    sp.furnsh(KERNEL)
    tab = tables()
    rng = np.random.default_rng(20261112)
    lines = [f"# PyERFA {erfa.__version__}, SpiceyPy {sp.__version__} (DE432s), mpmath {mp.__version__} at "
             f"{mp.mp.dps} digits; spec 0016. Coefficients as C S; accelerations km/s^2 in ICRF.\n",
             f"perm {4.4228e-8 * -0.31460 * 0.30190!r}\n"]
    for tag, name in EXCERPTS.items():
        rows = read_excerpt(name)
        lo = (rows[1][0] - 51544.0) * 86400.0 + 86400.0
        hi = (rows[-3][0] - 51544.0) * 86400.0 - 86400.0
        for d_tdb in [dyadic(x) for x in rng.uniform(lo, hi, 6)]:
            q = tdb_minus_tt((d_tdb - 43200.0) / 86400.0 / 36525.0)
            d_tt = d_tdb - q
            d_tai = d_tt - 32.184
            ut1_tai, xp, yp, dx, dy = eop_at(rows, d_tai)
            tt2 = (d_tt - 43200.0) / 86400.0
            x, y, s = (float(v) for v in erfa.xys06a(2451545.0, tt2))
            ut1 = (d_tai + ut1_tai - 43200.0) / 86400.0
            n = math.floor(ut1)
            era = erfa.era00(2451545.0 + n, ut1 - n)
            rpom = erfa.pom00(xp, yp, erfa.sp00(2451545.0, tt2))
            r = np.asarray(erfa.c2tcio(erfa.c2ixys(x + dx, y + dy, s), era, rpom)).T  # ITRS -> GCRS
            et = d_tdb - 43200.0
            bodies = [(gm, r.T @ np.asarray(sp.spkpos(name_j, et, "J2000", "NONE", "EARTH")[0]))
                      for name_j, gm in BODIES.items()]
            t = tt2 / 36525.0
            gmst = erfa.gmst06(2451545.0 + n, ut1 - n, 2451545.0, tt2)
            f = [erfa.fal03(t), erfa.falp03(t), erfa.faf03(t), erfa.fad03(t), erfa.faom03(t)]
            parts = {"step1": step1(bodies), "step2": step2(tab, gmst, f), "pole": pole(xp, yp, tt2 / 365.25)}
            total = {}
            for which, coef in parts.items():
                for (nn, m), v in sorted(coef.items()):
                    lines.append(f"coef {tag} {d_tdb!r} {which} {nn} {m} {v.real!r} {-v.imag!r}\n")
                    total[(nn, m)] = total.get((nn, m), 0j) + v
            for radius in (6600.0, 6878.0, 7200.0, 12000.0, 42164.0):
                v = rng.normal(size=3)
                p_icrf = radius * v / np.linalg.norm(v)
                pb = r.T @ p_icrf
                xb, yb, zb = (mp.mpf(float(c)) for c in pb)
                fn = lambda a, b, c: potential(total, a, b, c)  # noqa: E731
                grad = [mp.diff(fn, (xb, yb, zb), d) for d in ((1, 0, 0), (0, 1, 0), (0, 0, 1))]
                a_icrf = r @ np.array([float(g) for g in grad])
                lines.append(f"acc {tag} {d_tdb!r} " + " ".join(repr(float(c)) for c in p_icrf) + " "
                             + " ".join(repr(float(c)) for c in a_icrf) + "\n")
    with open(OUT, "w") as out:
        out.writelines(lines)
    print(f"wrote {OUT} ({len(lines)} lines)")


if __name__ == "__main__":
    main()
