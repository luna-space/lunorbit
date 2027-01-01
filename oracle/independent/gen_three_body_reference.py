#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""SciPy reference for spec 0032 increment 6.13: the CR3BP and the bicircular model, independent of lunorbit.

The models flown in their usual form, nondimensional and in the axes that turn with the two bodies (Simó et al.
1995; Koon, Lo, Marsden and Ross, "Dynamical systems, the three-body problem and space mission design", 2011): the
unit of length the bodies' distance l, of time 1 / n, the primary at ( -mu, 0, 0 ) and the secondary at
( 1 - mu, 0, 0 ), mu = mu_2 / ( mu_1 + mu_2 ):

    x'' - 2 y' = x - ( 1 - mu ) ( x + mu ) / r1^3 - mu ( x - 1 + mu ) / r2^3 + sun_x
    y'' + 2 x' = y - ( 1 - mu ) y / r1^3 - mu y / r2^3 + sun_y
    z''        = -( 1 - mu ) z / r1^3 - mu z / r2^3 + sun_z

and, in the bicircular model, the Sun of mass m_s = mu_S / ( mu_1 + mu_2 ) at a_s = a_S / l on its circle about the
bodies' barycentre at the angle theta_s = theta_s0 + w_s t, w_s = sqrt( ( 1 + m_s ) / a_s^3 ) - 1 (backward in these
axes), its pull less its pull on the barycentre:

    sun = -m_s ( ( r - r_s ) / |r - r_s|^3 + ( cos theta_s, sin theta_s, 0 ) / a_s^2 )

Written from the textbooks' equations, not from lunorbit's code or spec 0032 (11.1)'s inertial form; does not import
lunorbit or GODOT-1 (ADR-0020, ADR-0021). The states are turned into the inertial frame of spec 0032 (11.1), the
secondary on +x at t = 0 and the bodies turning about +z at n:

    r = l R( n t ) x~,   v = l n R( n t ) ( v~ + z^ x x~ )

    cd oracle/independent && ../../.venv-oracle/bin/python gen_three_body_reference.py

Output: data/three_body_reference.txt, one case per line:

    name mu_1 mu_2 l mu_S a_S theta_s0 t_end x0[6] x_end[6]

[km^3/s^2, km, rad, s, km and km/s], mu_S = 0 for the CR3BP; SciPy's DOP853 at rtol = atol = 1e-13 on the
nondimensional equations. Floats are written with repr(), so they read back bitwise.
"""

import os

import numpy as np
import scipy
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "data", "three_body_reference.txt")

# DE440's gm as NAIF's gm_de440.tpc gives them (BODY399_GM, BODY301_GM, BODY10_GM) and the distance of JPL's three-body
# periodic orbits.
MU_EARTH = 3.9860043550702266e05
MU_MOON = 4.9028001184575496e03
MU_SUN = 1.3271244004127942e11
DISTANCE = 389703.0
AU = 149597870.7


def rotating_rhs(_t, s, mu, m_s, a_s, theta_s0, w_s):
    x, y, z, vx, vy, vz = s
    r1 = np.sqrt((x + mu) ** 2 + y**2 + z**2)
    r2 = np.sqrt((x - 1.0 + mu) ** 2 + y**2 + z**2)
    ax = 2.0 * vy + x - (1.0 - mu) * (x + mu) / r1**3 - mu * (x - 1.0 + mu) / r2**3
    ay = -2.0 * vx + y - (1.0 - mu) * y / r1**3 - mu * y / r2**3
    az = -(1.0 - mu) * z / r1**3 - mu * z / r2**3
    if m_s > 0.0:
        theta = theta_s0 + w_s * _t
        sx, sy = a_s * np.cos(theta), a_s * np.sin(theta)
        rs = np.sqrt((x - sx) ** 2 + (y - sy) ** 2 + z**2)
        ax -= m_s * ((x - sx) / rs**3 + np.cos(theta) / a_s**2)
        ay -= m_s * ((y - sy) / rs**3 + np.sin(theta) / a_s**2)
        az -= m_s * z / rs**3
    return [vx, vy, vz, ax, ay, az]


def inertial(s, t, length, rate):
    """The rotating nondimensional state s at nondimensional time t in the inertial frame [km, km/s]."""
    c, d = np.cos(t), np.sin(t)
    turn = np.array([[c, -d, 0.0], [d, c, 0.0], [0.0, 0.0, 1.0]])
    r = s[:3]
    v = s[3:] + np.cross([0.0, 0.0, 1.0], r)
    return np.concatenate([length * turn @ r, length * rate * turn @ v])


def case(name, s0, t_end, mu_sun, theta_s0):
    mu = MU_MOON / (MU_EARTH + MU_MOON)
    rate = np.sqrt((MU_EARTH + MU_MOON) / DISTANCE**3)
    m_s = mu_sun / (MU_EARTH + MU_MOON)
    a_s = AU / DISTANCE
    w_s = np.sqrt((1.0 + m_s) / a_s**3) - 1.0
    tau = t_end * rate
    sol = solve_ivp(rotating_rhs, (0.0, tau), s0, method="DOP853", rtol=1e-13, atol=1e-13,
                    args=(mu, m_s, a_s, theta_s0, w_s), dense_output=True)
    assert sol.success, sol.message
    # Far from the bodies throughout: at least 0.02 l (7800 km) from either.
    samples = sol.sol(np.linspace(0.0, tau, 4001))
    r1 = np.linalg.norm(samples[:3] - np.array([[-mu], [0.0], [0.0]]), axis=0)
    r2 = np.linalg.norm(samples[:3] - np.array([[1.0 - mu], [0.0], [0.0]]), axis=0)
    assert r1.min() > 0.02 and r2.min() > 0.02, (name, r1.min(), r2.min())
    x0 = inertial(np.array(s0), 0.0, DISTANCE, rate)
    x_end = inertial(sol.y[:, -1], tau, DISTANCE, rate)
    return [name, MU_EARTH, MU_MOON, DISTANCE, mu_sun, AU, theta_s0, t_end, *x0, *x_end]


def main():
    # Near L1 and L2, out of the plane, about nine days (two nondimensional units).
    l2 = [1.17, 0.0, 0.03, 0.0, -0.17, 0.01]
    l1 = [0.82, 0.01, 0.05, 0.01, 0.12, -0.02]
    days = 9.0 * 86400.0
    cases = [
        case("cr3bp_l2", l2, days, 0.0, 0.0),
        case("bicircular_l2", l2, days, MU_SUN, 0.7),
        case("bicircular_l1", l1, days, MU_SUN, 2.9),
    ]
    with open(OUT, "w", encoding="ascii") as out:
        out.write(f"# SciPy {scipy.__version__} DOP853 at 1e-13 on the rotating nondimensional equations; spec 0032 "
                  "increment 6.13\n")
        out.write("# name mu_1 mu_2 [km^3/s^2] l [km] mu_S [km^3/s^2] a_S [km] theta_s0 [rad] t_end [s] x0 (6: km, km/s) x_end (6)\n")
        for fields in cases:
            out.write(" ".join(f if isinstance(f, str) else repr(float(f)) for f in fields) + "\n")


if __name__ == "__main__":
    main()
