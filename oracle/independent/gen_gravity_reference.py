#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""mpmath reference data for spherical-harmonic gravity (spec 0012, tests 3 and 4; spec 0035 test 3).

An independent formulation of the field: spherical coordinates, unnormalised associated Legendre functions by
the classical recursion in 40-digit arithmetic, normalised with exact factorials; the potential of the terms of
degree 2..N, and its gradient and Hessian by mpmath's numerical differentiation (also at 40 digits). lunorbit uses a
normalised Cartesian recursion in double (spec 0012 (1)-(9)).

Writes data/gravity_reference.txt: for EIGEN-5C (the gfc / gfct values at their reference epoch, drifts ignored)
truncated to N x M, at body-fixed points [km]: the acceleration [km/s^2] and the Hessian [1/s^2]. With `moon`,
data/moon_gravity_reference.txt in the same form for GL1800F to degree 200 (a PDS SHADR table, spec 0035: the file's
first records, downloaded by CMake into oracle/cache) at degrees 200, 60, 20 and 8, in the Moon's principal axes at
points 50 km to 70 000 km from it.

    cd oracle/independent && ../../.venv-oracle/bin/python -I gen_gravity_reference.py [moon] [--jobs=N]
"""

import concurrent.futures
import hashlib
import math
import os
import sys

import mpmath as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
FIELD = os.path.join(HERE, "..", "cache", "EIGEN-5C.gfc")
OUT = os.path.join(HERE, "data", "gravity_reference.txt")
CASES = [(70, 70), (8, 8), (2, 0)]
MOON_FIELD = os.path.join(HERE, "..", "cache", "gl1800f_200_sha.tab")
MOON_OUT = os.path.join(HERE, "data", "moon_gravity_reference.txt")
MOON_CASES = [(60, 60), (20, 20), (8, 8), (200, 200)]
mp.mp.dps = 40


def read_gfc(path, n_max, m_max):
    gm = r = None
    c, s = {}, {}
    in_head = True
    for line in open(path):
        f = line.split()
        if not f:
            continue
        if in_head:
            if f[0] == "earth_gravity_constant":
                gm = mp.mpf(f[1].replace("D", "E")) / 1e9  # km^3/s^2
            elif f[0] == "radius":
                r = mp.mpf(f[1].replace("D", "E")) / 1e3  # km
            elif f[0] == "end_of_head":
                in_head = False
            continue
        if f[0] in ("gfc", "gfct"):
            n, m = int(f[1]), int(f[2])
            if 2 <= n <= n_max and m <= m_max:
                c[(n, m)] = mp.mpf(f[3].replace("D", "E"))
                s[(n, m)] = mp.mpf(f[4].replace("D", "E"))
    return gm, r, c, s


def read_shadr(path, n_max, m_max):
    """A PDS SHADR table: a header line (radius, GM in km and km^3/s^2, ...), then n, m, C, S, sigmas per line."""
    with open(path, newline="") as f:
        lines = f.read().split("\r\n")
    head = lines[0].split(",")
    r, gm = mp.mpf(head[0].strip()), mp.mpf(head[1].strip())
    c, s = {}, {}
    for line in lines[1:]:
        f = [v.strip() for v in line.split(",")]
        if len(f) < 4:
            continue
        n, m = int(f[0]), int(f[1])
        if 2 <= n <= n_max and m <= m_max:
            c[(n, m)] = mp.mpf(f[2])
            s[(n, m)] = mp.mpf(f[3])
    assert len(c) == sum(min(n, m_max) + 1 for n in range(2, n_max + 1)), (path, n_max, m_max, len(c))
    return gm, r, c, s


def potential(field, x, y, z):
    gm, R, c, s, n_max, m_max = field
    r = mp.sqrt(x * x + y * y + z * z)
    u = z / r  # sin(latitude)
    w = mp.sqrt(1 - u * u)  # cos(latitude)
    lon = mp.atan2(y, x)
    total = mp.mpf(0)
    for m in range(0, m_max + 1):
        # Unnormalised P_nm(u) without the Condon-Shortley phase: P_mm = (2m-1)!! w^m, then the recursion in n.
        p_mm = mp.mpf(mp.fac2(2 * m - 1)) * w ** m if m > 0 else mp.mpf(1)
        prev, cur = mp.mpf(0), p_mm
        cm, sm = mp.cos(m * lon), mp.sin(m * lon)
        for n in range(m, n_max + 1):
            if n > m:
                nxt = ((2 * n - 1) * u * cur - (n + m - 1) * prev) / (n - m)
                prev, cur = cur, nxt
            if n < 2:
                continue
            norm = mp.sqrt((2 - (1 if m == 0 else 0)) * (2 * n + 1) * mp.factorial(n - m) / mp.factorial(n + m))
            total += (R / r) ** n * norm * cur * (c[(n, m)] * cm + s[(n, m)] * sm)
    return gm / r * total


def points(rng):
    out = []
    for radius in (6600.0, 6878.0, 7200.0, 8000.0, 12000.0, 26560.0, 42164.0):
        for _ in range(5):
            v = rng.normal(size=3)
            out.append(radius * v / np.linalg.norm(v))
    out.append(np.array([0.0, 0.0, 7000.0]) + np.array([1e-3, 2e-3, 0.0]))  # next to the north pole axis
    out.append(np.array([0.5, -0.25, -6900.0]))                              # next to the south pole axis
    out.append(np.array([7000.0, 0.0, 0.0]))                                 # on the equator, x axis
    out.append(np.array([0.0, -7100.0, 1.0]))                                # on the equator, -y axis
    out.append(np.array([4000.0, 4000.0, 4000.0]))
    return out


def moon_points(rng):
    out = []
    for radius in (1788.0, 1838.0, 1938.0, 2500.0, 5000.0, 20000.0, 70000.0):
        for _ in range(5):
            v = rng.normal(size=3)
            out.append(radius * v / np.linalg.norm(v))
    out.append(np.array([0.0, 0.0, 1838.0]) + np.array([1e-3, 2e-3, 0.0]))  # next to the north pole axis
    out.append(np.array([0.5, -0.25, -1800.0]))                              # next to the south pole axis
    out.append(np.array([1838.0, 0.0, 0.0]))                                 # on the equator, towards the Earth
    out.append(np.array([0.0, -1900.0, 1.0]))                                # on the equator, -y axis
    out.append(np.array([1100.0, 1100.0, 1100.0]))
    return out


_FIELDS = {}


def evaluate(task):
    """One line of the reference: the acceleration and the Hessian of a field's terms at a point (a worker's task)."""
    moon, path, n_max, m_max, p = task
    if (n_max, m_max) not in _FIELDS:
        _FIELDS[(n_max, m_max)] = (read_shadr if moon else read_gfc)(path, n_max, m_max)
    gm, R, c, s = _FIELDS[(n_max, m_max)]
    field = (gm, R, c, s, n_max, m_max)
    x, y, z = (mp.mpf(float(v)) for v in p)
    f = lambda a, b, cc: potential(field, a, b, cc)  # noqa: E731
    grad = [mp.diff(f, (x, y, z), d) for d in ((1, 0, 0), (0, 1, 0), (0, 0, 1))]
    hess = [[mp.diff(f, (x, y, z), tuple(int(i == k) + int(j == k) for k in range(3))) for j in range(3)]
            for i in range(3)]
    vals = [float(v) for v in p] + [float(g) for g in grad] + [float(h) for row in hess for h in row]
    print(f"{n_max}x{m_max} {[float(v) for v in p]} done", file=sys.stderr, flush=True)
    return f"{n_max} {m_max} " + " ".join(repr(v) for v in vals) + "\n"


def main():
    moon = "moon" in sys.argv[1:]
    jobs = int(next((a.split("=")[1] for a in sys.argv[1:] if a.startswith("--jobs=")), "1"))
    rng = np.random.default_rng(20261213 if moon else 20261109)
    path = MOON_FIELD if moon else FIELD
    sha = hashlib.sha256(open(path, "rb").read()).hexdigest()
    lines = [f"# {os.path.basename(path)} (SHA-256 {sha}), mpmath {mp.__version__} at {mp.mp.dps} digits; "
             + ("spec 0035.\n" if moon else "spec 0012.\n"),
             "# n_max m_max x y z [km]  a_x a_y a_z [km/s^2]  H (row-major, 9) [1/s^2]  (terms of degree 2..n_max)\n"]
    pts = moon_points(rng) if moon else points(rng)
    tasks = [(moon, path, n_max, m_max, p) for n_max, m_max in (MOON_CASES if moon else CASES) for p in pts]
    # The points over `jobs` processes, the lines in the tasks' order: the same file from any count.
    with concurrent.futures.ProcessPoolExecutor(max_workers=jobs) as pool:
        lines += list(pool.map(evaluate, tasks))
    out_path = MOON_OUT if moon else OUT
    with open(out_path, "w") as out:
        out.writelines(lines)
    print(f"wrote {out_path}", file=sys.stderr)


if __name__ == "__main__":
    main()
