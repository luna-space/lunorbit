#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""SciPy reference for spec 0027 test 5: a finite burn's arc, independent of lunorbit.

Two-body and J2 (spec 0001 eqs. (2), (3)) with a thrust over the burn, spec 0027 (1) and (2):
a_F = R F / m (F in kN, m in kg: km/s^2), R the RTN axes of (r, v) about the centre (radial r / |r|,
normal r x v / |r x v|, along-track normal x radial) or the identity (ICRF), and the mass flowing as
dm/dt = -|F| / (g0 Isp), g0 = 9.80665e-3 km/s^2. Written from the spec's equations; does not import lunorbit
or GODOT-1 (ADR-0020, ADR-0021).

    cd oracle/independent && ../../.venv-oracle/bin/python gen_thrust_reference.py

Output: data/thrust_reference.txt, one case per line:

    name frame t_on_s t_off_s t_end_s isp_s F[3] x0[7] x_end[7]

the coasts before and after the burn integrated separately, SciPy's DOP853 at rtol = atol = 1e-13 on
each piece. Floats are written with repr(), so they read back bitwise.
"""

import os

import numpy as np
import scipy
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "data", "thrust_reference.txt")

MU = 398600.4415
RADIUS = 6378.1363
J2 = 1.0826359e-3
G0 = 9.80665e-3
ISP = 220.0


def gravity(r):
    r2 = r @ r
    rn = np.sqrt(r2)
    z2 = r[2] ** 2 / r2
    k = -1.5 * J2 * MU * RADIUS**2 / (r2 * r2 * rn)
    return -MU * r / (r2 * rn) + k * np.array([r[0] * (1 - 5 * z2), r[1] * (1 - 5 * z2), r[2] * (3 - 5 * z2)])


def rtn(r, v):
    radial = r / np.linalg.norm(r)
    h = np.cross(r, v)
    normal = h / np.linalg.norm(h)
    along = np.cross(normal, radial)
    return np.column_stack([radial, along, normal])


def rhs(_t, x, force, frame):
    r, v, m = x[:3], x[3:6], x[6]
    a = gravity(r)
    flow = 0.0
    if force is not None:
        f = rtn(r, v) @ force if frame == "rtn" else force
        a = a + f / m
        flow = -np.linalg.norm(force) / (G0 * ISP)
    return np.concatenate([v, a, [flow]])


def piece(x, t_start, t_end, force, frame):
    s = solve_ivp(rhs, (t_start, t_end), x, method="DOP853", rtol=1e-13, atol=1e-13, args=(force, frame))
    assert s.success, s.message
    return s.y[:, -1]


def main():
    # 500 km, circular, 51.6 degrees; 120 kg.
    r = 6378.137 + 500.0
    speed = np.sqrt(MU / r)
    inc = np.radians(51.6)
    x0 = np.array([r, 0.0, 0.0, 0.0, speed * np.cos(inc), speed * np.sin(inc), 120.0])
    t_on, t_off, t_end = 1800.0, 2400.0, 7200.0
    cases = [
        ("rtn_along", "rtn", np.array([0.0, 1.0e-3, 0.0])),
        ("rtn_mixed", "rtn", np.array([2.0e-4, 8.0e-4, -3.0e-4])),
        ("icrf_mixed", "icrf", np.array([3.0e-4, 8.0e-4, -2.0e-4])),
    ]
    with open(OUT, "w", encoding="ascii") as out:
        out.write(f"# SciPy {scipy.__version__} DOP853 at 1e-13; spec 0027 test 5. mu {MU!r} R {RADIUS!r} J2 {J2!r} "
                  f"g0 {G0!r} km/s^2\n")
        out.write("# name frame t_on t_off t_end [s] isp [s] F [kN] (3) x0 (7: km, km/s, kg) x_end (7)\n")
        for name, frame, force in cases:
            x = piece(x0, 0.0, t_on, None, frame)
            x = piece(x, t_on, t_off, force, frame)
            x = piece(x, t_off, t_end, None, frame)
            fields = [name, frame, t_on, t_off, t_end, ISP, *force, *x0, *x]
            out.write(" ".join(f if isinstance(f, str) else repr(float(f)) for f in fields) + "\n")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
