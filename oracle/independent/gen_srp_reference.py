#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""mpmath reference data for solar radiation pressure (spec 0014, tests 9 and 10).

Independent of lunorbit's formulation: the apparent radii and separation of spec 0014 (8) in 60-digit arithmetic, then
the overlap of the two discs by numerical integration of the chords,

    A = int 2 min( sqrt( a^2 - x^2 ), sqrt( b^2 - ( x - c )^2 ) ) dx   over the Sun's disc,

instead of the closed form (10) (the integration is split where the two chords are equal). Gradients with respect to
the position by central differences of the same integral (h = 1e-20 km at 60 digits). The inputs are exact doubles.

Writes data/srp_reference.txt:
    s  r [km]  s_sun [km]  s_o [km]  R_sun R_o [km]  nu  dnu/dr [1/km]          one occulter (test 9)
    a  r [km]  s_sun [km]  s_moon [km]  k [km^2/kg]  a [km/s^2]  da/dr (9, row-major) [1/s^2]
       the term (7) with c_R A / m = k, the Earth (at the origin) and the Moon as occulters (test 10)

    cd oracle/independent && ../../.venv-oracle/bin/python gen_srp_reference.py
"""

import os

import mpmath as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "data", "srp_reference.txt")
mp.mp.dps = 60

AU = mp.mpf("149597870.7")  # km
P_SUN = mp.mpf("4.56e-3")  # kg / (km s^2): 4.56e-6 N/m^2
R_SUN = 695700.0
R_EARTH = 6378.137
R_MOON = 1737.4
BALLISTIC = 1.3 * 1e-6 / 100.0  # c_R A / m [km^2/kg], computed in double as lunorbit's build does
H = mp.mpf("1e-20")


def vec(x):
    return [mp.mpf(float(v)) for v in x]


def sub(p, q):
    return [p[i] - q[i] for i in range(3)]


def norm(p):
    return mp.sqrt(sum(v * v for v in p))


def dot(p, q):
    return sum(p[i] * q[i] for i in range(3))


def cross(p, q):
    return [p[1] * q[2] - p[2] * q[1], p[2] * q[0] - p[0] * q[2], p[0] * q[1] - p[1] * q[0]]


def overlap(a, b, c):
    """Area of the overlap of discs of radii a (centre 0) and b (centre c) by integrating the chords."""
    lo = max(-a, c - b)
    hi = min(a, c + b)
    if lo >= hi:
        return mp.mpf(0)

    def chord(x):
        sa = a * a - x * x
        sb = b * b - (x - c) ** 2
        return 2 * mp.sqrt(max(mp.mpf(0), min(sa, sb)))

    points = [lo, hi]
    if c > 0:
        xs = (c * c + a * a - b * b) / (2 * c)  # where the two chords are equal
        if lo < xs < hi:
            points = [lo, xs, hi]
    return mp.quad(chord, points)


def shadow(r, s_sun, s_o, r_sun, r_o):
    """nu of one occulter, spec 0014 (8)-(9), with the overlap by integration."""
    u = sub(s_sun, r)
    w = sub(s_o, r)
    a = mp.asin(mp.mpf(r_sun) / norm(u))
    b = mp.asin(min(mp.mpf(r_o) / norm(w), mp.mpf(1)))
    c = mp.atan2(norm(cross(u, w)), dot(u, w))
    return 1 - overlap(a, b, c) / (mp.pi * a * a)


def gradient(f, r):
    out = []
    for i in range(3):
        rp = list(r)
        rm = list(r)
        rp[i] += H
        rm[i] -= H
        out.append((f(rp) - f(rm)) / (2 * H))
    return out


def srp(r, s_sun, s_moon):
    d = sub(r, s_sun)
    dn = norm(d)
    nu = shadow(r, s_sun, [0, 0, 0], R_SUN, R_EARTH) * shadow(r, s_sun, s_moon, R_SUN, R_MOON)
    k = mp.mpf(BALLISTIC) * P_SUN * AU * AU * nu / (dn ** 3)
    return [k * d[i] for i in range(3)]


def unit(x):
    return x / np.linalg.norm(x)


def rotate(axis, x, angle):
    """x rotated about the unit axis by angle (Rodrigues), in double."""
    return (x * np.cos(angle) + np.cross(axis, x) * np.sin(angle) + axis * (axis @ x) * (1 - np.cos(angle)))


def sun_position(rng):
    return unit(rng.normal(size=3)) * rng.uniform(1.47e8, 1.52e8)


def earth_cases(rng):
    """Spacecraft in LEO near the Earth's shadow: the apparent separation c of the Sun and the Earth placed at
    b + a tau, tau in ( -1, 1 ) across the penumbra ( b - a, b + a ), near the contacts, in the umbra and in
    sunlight."""
    taus = [-0.999999999, -0.9, -0.5, -0.1, 0.0, 0.3, 0.7, 0.99, 0.999999999, -3.0, -50.0, 2.0, 400.0]
    out = []
    for tau in taus:
        for _ in range(3):
            s = sun_position(rng)
            radius = 6378.137 + rng.uniform(250.0, 800.0)
            b = np.arcsin(R_EARTH / radius)
            axis = unit(np.cross(s, rng.normal(size=3)))
            psi = b + np.arcsin(R_SUN / np.linalg.norm(s)) * tau
            for _ in range(8):  # psi is the angle from the anti-Sun axis; the separation c differs by the parallax
                r = rotate(axis, -unit(s), psi) * radius
                u, w = s - r, -r
                a = np.arcsin(R_SUN / np.linalg.norm(u))
                c = np.arctan2(np.linalg.norm(np.cross(u, w)), u @ w)
                psi += b + a * tau - c
            r = rotate(axis, -unit(s), psi) * radius
            out.append((r, s, np.zeros(3), R_EARTH))
    return out


def moon_cases(rng):
    """The Moon in front of the Sun: annular (far Moon) and total (near Moon) occultations, partial and none."""
    out = []
    for distance in (405000.0, 357000.0):
        for frac in (0.0, 0.02, 0.5, 0.97, 1.0, 1.5, 1.98, 2.5):
            s = sun_position(rng)
            r = unit(rng.normal(size=3)) * (6378.137 + rng.uniform(250.0, 800.0))
            u = unit(s - r)
            a = np.arcsin(R_SUN / np.linalg.norm(s - r))
            b = np.arcsin(R_MOON / distance)
            # Separation as a fraction of a + b, the Moon's direction rotated from the Sun's by it.
            c = frac * 0.5 * (a + b) if frac <= 1.0 else (a + b) * (0.5 + 0.5 * (frac - 1.0))
            axis = unit(np.cross(u, rng.normal(size=3)))
            s_moon = r + rotate(axis, u, c) * distance
            out.append((r, s, s_moon, R_MOON))
    return out


def srp_cases(rng):
    """Sunlit, penumbra and umbra states for the whole term: Earth cases with a Moon far from the line of sight,
    and Moon occultations with the Earth not in the way."""
    out = []
    for r, s, _, _ in earth_cases(rng)[::2]:
        s_moon = unit(rng.normal(size=3)) * 384400.0
        if np.dot(unit(s_moon - r), unit(s - r)) > 0.99:
            s_moon = -s_moon
        out.append((r, s, s_moon))
    for r, s, s_moon, _ in moon_cases(rng)[::2]:
        out.append((r, s, s_moon))
    return out


def fmt(xs):
    return " ".join(mp.nstr(x, 25) for x in xs)


def main():
    rng = np.random.default_rng(1414)
    lines = [
        f"# mpmath {mp.__version__} at {mp.mp.dps} digits; spec 0014 tests 9 and 10. R_sun = {R_SUN!r} km, "
        f"R_earth = {R_EARTH!r} km, R_moon = {R_MOON!r} km; P = 4.56e-3 kg/(km s^2), AU = 149597870.7 km; "
        f"c_R A / m = {BALLISTIC!r} km^2/kg.",
        "# s r s_sun s_o R_sun R_o nu dnu/dr  |  a r s_sun s_moon k a da/dr (row-major)",
    ]
    for r, s, s_o, r_o in earth_cases(rng) + moon_cases(rng):
        sv, ov = vec(s), vec(s_o)
        nu = shadow(vec(r), sv, ov, R_SUN, r_o)
        g = gradient(lambda x: shadow(x, sv, ov, R_SUN, r_o), vec(r))
        lines.append("s " + " ".join(repr(float(x)) for x in (*r, *s, *s_o, R_SUN, r_o)) + " " + fmt([nu, *g]))
    for r, s, s_moon in srp_cases(rng):
        sv, mv = vec(s), vec(s_moon)
        acc = srp(vec(r), sv, mv)
        jac = []
        for i in range(3):
            rp = vec(r)
            rm = vec(r)
            rp[i] += H
            rm[i] -= H
            ap = srp(rp, sv, mv)
            am = srp(rm, sv, mv)
            jac.append([(ap[k] - am[k]) / (2 * H) for k in range(3)])
        flat = [jac[j][i] for i in range(3) for j in range(3)]  # row i: d a_i / d r_j
        lines.append("a " + " ".join(repr(float(x)) for x in (*r, *s, *s_moon, BALLISTIC)) + " " + fmt([*acc, *flat]))
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w") as f:
        f.write("\n".join(lines) + "\n")
    print(f"wrote {OUT}: {len(lines) - 2} records")


if __name__ == "__main__":
    main()
