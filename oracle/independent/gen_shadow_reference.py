#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The shadow's functions (spec 0037 test 1): the light a body leaves at a point and its two contacts, at points about
the Moon in the Moon's and the Earth's shadows, against an evaluation independent of lunorbit's: the Sun's, the Earth's and
the Moon's states from SpiceyPy (DE440s), the apparent radii and the separation in mpmath at 40 digits, and the light by
mpmath's quadrature of the Sun's disc under the occulter's (flat apparent discs of a uniform Sun, spec 0014's model, but
not its lens formula):

    covered = integral over x of 2 min( sqrt( a^2 - x^2 ), sqrt( b^2 - ( x - c )^2 ) ),  light = 1 - covered / ( pi a^2 )

(both discs on the x axis: each vertical chord of the overlap is the shorter of the two discs' chords), split where the
two chords are equal.

Each case is a point at a distance d behind the occulter along the Sun's shadow axis and rho off it, chosen across the
regions: full light, the penumbra, the umbra and, beyond the umbra's apex, the annulus. The point's velocity is the
Moon's orbital speed along a fixed direction (it does not enter the functions).

    (cd oracle/independent && ../../.venv-oracle/bin/python -I gen_shadow_reference.py)

writes data/shadow_reference.txt: per line the case's name, the occulter, the epoch in TDB seconds from 2000-01-01T00:00:00,
the point's state about the Moon in J2000 [km, km/s], then light, penumbra and umbra [rad].
"""

import pathlib

import mpmath as mp
import numpy as np
import spiceypy as sp

HERE = pathlib.Path(__file__).resolve().parent
CACHE = HERE.parent / "cache"
OUT = HERE / "data" / "shadow_reference.txt"

RADII = {"SUN": 695700.0, "EARTH": 6378.1366, "MOON": 1737.4}  # km, pck00011's equatorial radii
EPOCHS = [9506 * 86400.0, 9520.375 * 86400.0]  # TDB seconds from 2000-01-01T00:00:00 (2026-01-10, 2026-01-24T09:00)

mp.mp.dps = 40


def state(target, et):
    return np.array(sp.spkezr(target, et, "J2000", "NONE", "MOON")[0])


def light(a, b, c):
    """The share of the Sun's disc (radius a) the occulter's (radius b, its centre c away) leaves visible."""
    lo, hi = max(-a, c - b), min(a, c + b)
    if lo >= hi:
        return mp.mpf(1)

    def chord(x):
        ya = a * a - x * x
        yb = b * b - (x - c) ** 2
        return 2 * mp.sqrt(max(mp.mpf(0), min(ya, yb)))

    cuts = [lo, hi]
    if c > 0:
        x = (a * a - b * b + c * c) / (2 * c)
        if lo < x < hi:
            cuts = [lo, x, hi]
    covered = mp.quad(chord, cuts)
    return 1 - covered / (mp.pi * a * a)


def functions(r, sun, occulter, r_o):
    """light, penumbra and umbra at r with the Sun at `sun` and the occulter at `occulter` (all about the Moon)."""
    u = [mp.mpf(s) - mp.mpf(p) for s, p in zip(sun, r)]
    w = [mp.mpf(o) - mp.mpf(p) for o, p in zip(occulter, r)]
    nu = mp.sqrt(sum(x * x for x in u))
    nw = mp.sqrt(sum(x * x for x in w))
    a = mp.asin(RADII["SUN"] / nu)
    b = mp.asin(min(mp.mpf(1), r_o / nw))
    cross = [u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2], u[0] * w[1] - u[1] * w[0]]
    c = mp.atan2(mp.sqrt(sum(x * x for x in cross)), sum(x * y for x, y in zip(u, w)))
    return light(a, b, c), c - (a + b), c - abs(b - a)


def main():
    sp.kclear()
    sp.furnsh(str(CACHE / "de440s.bsp"))
    lines = [
        "# spec 0037 test 1: the shadow's functions about the Moon; SpiceyPy "
        f"{sp.__version__} on de440s.bsp, mpmath {mp.__version__} at {mp.mp.dps} digits (gen_shadow_reference.py)",
        "# name occulter t_tdb x y z vx vy vz light penumbra umbra",
    ]
    # (occulter, d behind it [km], rho off the axis [km], name)
    layouts = [
        ("MOON", 3000.0, 0.0, "moon-umbra-axis"),
        ("MOON", 3000.0, 1700.0, "moon-umbra"),
        ("MOON", 3000.0, 1730.0, "moon-penumbra-deep"),
        ("MOON", 3000.0, 1745.0, "moon-penumbra-shallow"),
        ("MOON", 3000.0, 1760.0, "moon-light"),
        ("MOON", -4000.0, 500.0, "moon-sunward"),
        ("MOON", 450000.0, 0.0, "moon-annulus-axis"),
        ("MOON", 450000.0, 300.0, "moon-annulus"),
        ("MOON", 450000.0, 1500.0, "moon-annulus-partial"),
        ("MOON", 450000.0, 5000.0, "moon-annulus-light"),
        ("EARTH", 380000.0, 0.0, "earth-umbra-axis"),
        ("EARTH", 380000.0, 3000.0, "earth-umbra"),
        ("EARTH", 380000.0, 5000.0, "earth-penumbra-deep"),
        ("EARTH", 380000.0, 7000.0, "earth-penumbra-shallow"),
        ("EARTH", 380000.0, 9000.0, "earth-light"),
    ]
    for k, t in enumerate(EPOCHS):
        et = t - 43200.0
        sun = state("SUN", et)[:3]
        bodies = {"MOON": np.zeros(3), "EARTH": state("EARTH", et)[:3]}
        for occ, d, rho, name in layouts:
            o = bodies[occ]
            axis = (o - sun) / np.linalg.norm(o - sun)
            side = np.cross(axis, [0.0, 0.0, 1.0])
            side /= np.linalg.norm(side)
            side = np.cos(0.7 * k) * side + np.sin(0.7 * k) * np.cross(axis, side)
            r = o + d * axis + rho * side
            v = 1.02 * np.cross([0.0, 0.0, 1.0], axis)
            nu, pen, umb = functions(r, sun, o, RADII[occ])
            values = " ".join(f"{float(x):.17e}" for x in (*r, *v))
            lines.append(
                f"{name}-{k} {occ.capitalize()} {t:.17g} {values} {mp.nstr(nu, 20)} {mp.nstr(pen, 20)} "
                f"{mp.nstr(umb, 20)}")
    OUT.write_text("\n".join(lines) + "\n")
    print(f"wrote {OUT} ({len(lines) - 2} cases)")


if __name__ == "__main__":
    main()
