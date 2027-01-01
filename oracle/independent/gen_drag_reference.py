#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""mpmath reference data for drag (spec 0014, tests 1 and 2).

Independent of lunorbit's formulation: the geodetic latitude by the classical fixed-point iteration
tan(phi) = z / ( p ( 1 - e^2 N / ( N + h ) ) ), run in 40-digit arithmetic until it no longer changes, instead of
Bowring's method; the drag acceleration from spec 0014 (2)-(6) in 40 digits with the same inputs lunorbit gets (the
rotation R, the angular velocity matrix W, the state, the term's constants), all exact doubles.

Writes data/drag_reference.txt:
    h  x y z [km]  h [km]  n_x n_y n_z            geodetic height and the ellipsoid normal (the height's gradient)
    a  R (9, row-major)  W (9) [1/s]  r [km]  v [km/s]  a [km/s^2]

    cd oracle/independent && ../../.venv-oracle/bin/python gen_drag_reference.py
"""

import os

import mpmath as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "data", "drag_reference.txt")
mp.mp.dps = 40

# WGS 84, and the stage-2 values of spec 0014 test 8 in internal units.
A_E = 6378.137
F = 1.0 / 298.257223563
BALLISTIC = 2.2 * 1e-6 / 100.0  # c_D A / m [km^2/kg], computed in double as lunorbit's build does
H0 = 400.0
RHO0 = 3.725e-3  # kg/km^3: "3.725e-12 kg/m^3" as the model file reader rounds it
SCALE_HEIGHT = 58.515
HEIGHTS = (0.0, 150.0, 400.0, 700.0, 1500.0, 20200.0, 35786.0)
LATITUDES = (-90.0, -89.999, -60.0, -30.0, -1e-6, 0.0, 15.0, 45.0, 75.0, 89.9, 90.0)
LONGITUDES = (0.0, 2.1)


def geodetic(x, y, z):
    """Height and latitude by the fixed-point iteration, to convergence at 40 digits."""
    a = mp.mpf(A_E)
    f = mp.mpf(F)
    e2 = f * (2 - f)
    x, y, z = mp.mpf(x), mp.mpf(y), mp.mpf(z)
    p = mp.sqrt(x * x + y * y)
    if p == 0:
        return abs(z) - a * (1 - f), mp.sign(z) * mp.pi / 2
    phi = mp.atan2(z, p * (1 - e2))
    for _ in range(200):
        n = a / mp.sqrt(1 - e2 * mp.sin(phi) ** 2)
        h = p / mp.cos(phi) - n
        nxt = mp.atan2(z, p * (1 - e2 * n / (n + h)))
        if abs(nxt - phi) < mp.mpf(10) ** -36:
            phi = nxt
            break
        phi = nxt
    else:
        raise RuntimeError("no convergence")
    n = a / mp.sqrt(1 - e2 * mp.sin(phi) ** 2)
    h = p * mp.cos(phi) + z * mp.sin(phi) - a * mp.sqrt(1 - e2 * mp.sin(phi) ** 2)
    return h, phi


def point(height, lat_deg, lon):
    """A body-fixed point at a geodetic height, latitude and longitude (exact doubles; mpmath for the height)."""
    a = mp.mpf(A_E)
    f = mp.mpf(F)
    e2 = f * (2 - f)
    phi = mp.radians(lat_deg)
    n = a / mp.sqrt(1 - e2 * mp.sin(phi) ** 2)
    x = (n + height) * mp.cos(phi) * mp.cos(lon)
    y = (n + height) * mp.cos(phi) * mp.sin(lon)
    z = (n * (1 - e2) + height) * mp.sin(phi)
    return float(x), float(y), float(z)


def heights(lines):
    for height in HEIGHTS:
        for lat in LATITUDES:
            for lon in LONGITUDES:
                x, y, z = point(height, lat, lon)
                h, phi = geodetic(x, y, z)
                lam = mp.atan2(y, x)
                normal = (mp.cos(phi) * mp.cos(lam), mp.cos(phi) * mp.sin(lam), mp.sin(phi))
                lines.append("h " + " ".join(repr(v) for v in (x, y, z)) + " " +
                             " ".join(mp.nstr(v, 20) for v in (h, *normal)))


def rotation(rng):
    """A random rotation as exact doubles (orthonormal to round-off)."""
    q, r = np.linalg.qr(rng.normal(size=(3, 3)))
    q = q @ np.diag(np.sign(np.diag(r)))
    if np.linalg.det(q) < 0:
        q[:, 0] = -q[:, 0]
    return q


def drag(lines, rng):
    for _ in range(40):
        rot = rotation(rng)
        # The Earth's angular velocity with small precession and nutation rates, as a skew matrix (exact doubles).
        w = np.array([2e-11 * rng.normal(), 2e-11 * rng.normal(), 7.2921150e-5 * (1 + 1e-9 * rng.normal())])
        wm = np.array([[0.0, -w[2], w[1]], [w[2], 0.0, -w[0]], [-w[1], w[0], 0.0]])
        u = rng.normal(size=3)
        u /= np.linalg.norm(u)
        r = u * (A_E + rng.uniform(150.0, 1500.0))
        t = np.cross(u, rng.normal(size=3))
        t /= np.linalg.norm(t)
        v = t * rng.uniform(6.8, 8.0) + rng.normal(size=3) * 0.05
        R = mp.matrix(rot.tolist())
        W = mp.matrix(wm.tolist())
        rv = mp.matrix(r.tolist())
        vv = mp.matrix(v.tolist())
        rb = R.T * rv
        h, _ = geodetic(rb[0], rb[1], rb[2])
        rho = mp.mpf(RHO0) * mp.exp(-(h - mp.mpf(H0)) / mp.mpf(SCALE_HEIGHT))
        vr = vv - W * rv
        a = -mp.mpf(1) / 2 * mp.mpf(BALLISTIC) * rho * mp.norm(vr) * vr
        lines.append("a " + " ".join(repr(float(x)) for x in (*rot.ravel(), *wm.ravel(), *r, *v)) + " " +
                     " ".join(mp.nstr(a[i], 20) for i in range(3)))


def main():
    rng = np.random.default_rng(14)
    lines = [
        f"# mpmath {mp.__version__} at 40 digits; spec 0014 tests 1 and 2. WGS 84 (a_e = {A_E!r} km, f = {F!r}); "
        f"drag: c_D A / m = {BALLISTIC!r} km^2/kg, h0 = {H0!r} km, rho0 = {RHO0!r} kg/km^3, H = {SCALE_HEIGHT!r} km.",
        "# h x y z [km] h [km] n_x n_y n_z  |  a R (9, row-major) W (9) [1/s] r [km] v [km/s] a [km/s^2]",
    ]
    heights(lines)
    drag(lines, rng)
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w") as f:
        f.write("\n".join(lines) + "\n")
    print(f"wrote {OUT}: {len(lines) - 2} records")


if __name__ == "__main__":
    main()
