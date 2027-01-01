#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""mpmath reference for the costates' law and its average over a revolution (spec 0028 test 3).

The rates of the modified equinoctial elements ( p, f, g, h, k, L ) and of the mass under a thrust steered by five
costates (spec 0028 (8)), at points of five orbits, and the rates' time average over a revolution of two smooth
laws (spec 0028 (9)), found without the closed forms the library has:

- the elements from a Cartesian state by their definitions (5): the plane's angles from the angular momentum, the
  eccentricity vector turned by the node, the longitude counted from the node;
- Gauss's matrix B as the elements' partials by the velocity, by central differences of that conversion in 40
  digits, along the radial, transverse and normal axes (not the closed form (7));
- the law's direction, the unit vector along B^T lambda with p's row over p;
- the average as a mean over points uniform in the mean anomaly (Kepler's equation by Newton's method), which
  converges geometrically for these laws: 1024 points against 512 is asserted (not the quadrature (10) in the
  eccentric longitude).

    python -I gen_averaged_reference.py     (in this folder, with the oracle environment's Python: ../README.md;
                                             half a minute)

Output: data/averaged_reference.json with `instant` (equi: p, f, g, h, k, L; mass; adjoint; rates: p, f, g, h, k, L,
m) and `time_averages` (equi: p, f, g, h, k; mass; adjoint; time_average in the rates' order). Units km, s, kg, kN.
Floats are written with repr(), so they read back bitwise.
"""

import json
import math
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "data", "averaged_reference.json")
mp.mp.dps = 40

MU = 398600.4415
RADIUS = 6378.137
THRUST = 1.5e-5  # kN: 15 mN
EXHAUST = 9.80665e-3 * 1500.0  # km/s
MASS = 150.0
POINTS = 1024


def equinoctial(a, e, i_deg, raan_deg, lon_peri_deg):
    i = math.radians(i_deg)
    raan = math.radians(raan_deg)
    w = math.radians(lon_peri_deg)  # the longitude of perigee, omega + Omega
    t = math.tan(i / 2.0)
    return [a * (1.0 - e * e), e * math.cos(w), e * math.sin(w), t * math.cos(raan), t * math.sin(raan)]


ORBITS = [
    ("circular 500 km, 53 deg", equinoctial(6878.137, 0.0, 53.0, 30.0, 0.0)),
    ("e 0.001, 97.4 deg", equinoctial(6878.137, 0.001, 97.4, -60.0, 40.0)),
    ("e 0.05, 0.5 deg", equinoctial(7378.137, 0.05, 0.5, 120.0, -100.0)),
    ("e 0.3, 28.5 deg", equinoctial(12000.0, 0.3, 28.5, 10.0, 200.0)),
    ("e 0.7, 7 deg (GTO-like)", equinoctial(24400.0, 0.7, 7.0, 45.0, 180.0)),
]
LAWS = [
    ("tangential", [1.0, 0.0, 0.0, 0.0, 0.0]),
    ("in plane", [1e-3, 1.0, -0.5, 0.0, 0.0]),
    ("mixed", [1e-3, 0.3, 0.2, 20.0, -10.0]),
    ("out of plane", [0.0, 0.0, 0.0, 1.0, 2.0]),
]
SMOOTH = ("tangential", "in plane")
LONGITUDES = (0.4, 2.3, 4.9)  # [rad], moved on by each case's number


def cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def norm(a):
    return mp.sqrt(dot(a, a))


def plane(node, inclination):
    """The node's direction, the direction a quarter revolution on in the plane, and the plane's normal."""
    n = [mp.cos(node), mp.sin(node), mp.mpf(0)]
    w = [mp.sin(inclination) * mp.sin(node), -mp.sin(inclination) * mp.cos(node), mp.cos(inclination)]
    return n, cross(w, n), w


def elements(r, v):
    """(5) from a state, by the definitions."""
    h = cross(r, v)
    hn = norm(h)
    w = [c / hn for c in h]
    inclination = mp.acos(w[2])
    node = mp.atan2(w[0], -w[1])
    n, m, _ = plane(node, inclination)
    rn = norm(r)
    vh = cross(v, h)
    e = [vh[i] / MU - r[i] / rn for i in range(3)]
    en, em = dot(e, n), dot(e, m)  # e cos omega, e sin omega
    t = mp.tan(inclination / 2)
    return [hn * hn / MU, en * mp.cos(node) - em * mp.sin(node), en * mp.sin(node) + em * mp.cos(node),
            t * mp.cos(node), t * mp.sin(node), node + mp.atan2(dot(r, m), dot(r, n))]


def state(x, longitude):
    """The state of (5), by the conic's relations in the plane."""
    p, f, g, h, k = (mp.mpf(c) for c in x)
    node = mp.atan2(k, h)
    n, m, _ = plane(node, 2 * mp.atan(mp.hypot(h, k)))
    u = longitude - node
    w = 1 + f * mp.cos(longitude) + g * mp.sin(longitude)
    radial = [mp.cos(u) * n[i] + mp.sin(u) * m[i] for i in range(3)]
    transverse = [-mp.sin(u) * n[i] + mp.cos(u) * m[i] for i in range(3)]
    q = mp.sqrt(MU / p)
    vr = q * (f * mp.sin(longitude) - g * mp.cos(longitude))
    return [p / w * c for c in radial], [vr * radial[i] + q * w * transverse[i] for i in range(3)]


def gauss(r, v):
    """B: the six elements' partials by the velocity along the radial, transverse and normal axes."""
    rn = norm(r)
    h = cross(r, v)
    normal = [c / norm(h) for c in h]
    radial = [c / rn for c in r]
    axes = [radial, cross(normal, radial), normal]
    step = norm(v) * mp.mpf(10) ** -14
    columns = []
    for axis in axes:
        ahead = elements(r, [v[i] + step * axis[i] for i in range(3)])
        behind = elements(r, [v[i] - step * axis[i] for i in range(3)])
        d = [ahead[i] - behind[i] for i in range(6)]
        d[5] = mp.atan2(mp.sin(d[5]), mp.cos(d[5]))
        columns.append([c / (2 * step) for c in d])
    return [[columns[j][i] for j in range(3)] for i in range(6)]


def rates(x, longitude, law):
    """The rates of ( p, f, g, h, k, L, m ) under the law (8) at one point of the orbit."""
    r, v = state(x, longitude)
    b = gauss(r, v)
    scaled = [[c / mp.mpf(x[0]) for c in b[0]]] + b[1:5]
    d = [sum(scaled[i][j] * mp.mpf(law[i]) for i in range(5)) for j in range(3)]
    dn = norm(d)
    acceleration = mp.mpf(THRUST) / MASS
    out = [acceleration * dot(row, d) / dn for row in b]
    out[5] += norm(cross(r, v)) / dot(r, r)
    return out + [-mp.mpf(THRUST) / EXHAUST]


def longitude_at(x, mean_anomaly):
    """The true longitude at a mean anomaly (Kepler's equation by Newton's method)."""
    e = mp.hypot(x[1], x[2])
    perigee = mp.atan2(x[2], x[1]) if e > 0 else mp.mpf(0)
    eccentric = mean_anomaly
    for _ in range(60):
        eccentric -= (eccentric - e * mp.sin(eccentric) - mean_anomaly) / (1 - e * mp.cos(eccentric))
    true = 2 * mp.atan2(mp.sqrt(1 + e) * mp.sin(eccentric / 2), mp.sqrt(1 - e) * mp.cos(eccentric / 2))
    return perigee + true


def time_average(x, law):
    """The rates' mean over a revolution, POINTS uniform in the mean anomaly, and its distance from half of them."""
    values = [rates(x, longitude_at(x, 2 * mp.pi * j / POINTS), law) for j in range(POINTS)]
    full = [sum(v[i] for v in values) / POINTS for i in range(7)]
    half = [sum(v[i] for v in values[::2]) / (POINTS // 2) for i in range(7)]
    scale = mp.mpf(THRUST) / MASS * mp.sqrt(mp.mpf(x[0]) / MU)
    worst = max(abs(full[0] - half[0]) / (2 * x[0] * scale), *(abs(full[i] - half[i]) / scale for i in range(1, 5)))
    return full, worst


def main():
    instant = []
    for o, (name, x) in enumerate(ORBITS):
        for n, (law_name, law) in enumerate(LAWS):
            for longitude in LONGITUDES:
                at = longitude + 0.37 * o + 0.11 * n
                instant.append({"state": name, "adjoint_name": law_name, "equi": x + [at], "mass": MASS,
                                "adjoint": law, "rates": [float(v) for v in rates(x, mp.mpf(at), law)]})
    averages = []
    convergence = 0.0
    for name, x in ORBITS:
        for law_name, law in LAWS:
            if law_name in SMOOTH:
                mean, worst = time_average(x, law)
                convergence = max(convergence, float(worst))
                averages.append({"state": name, "adjoint_name": law_name, "equi": x, "mass": MASS, "adjoint": law,
                                 "time_average": [float(v) for v in mean]})
    print(f"the averages at {POINTS} points against {POINTS // 2}: {convergence:.1e} of the rates' scale",
          file=sys.stderr)
    assert convergence < 1e-25, convergence
    out = {
        "meta": {
            "generator": "oracle/independent/gen_averaged_reference.py",
            "versions": {"mpmath": mp.__version__},
            "spec": "0028 test 3",
            "digits": mp.mp.dps,
            "points": POINTS,
            "convergence": convergence,
        },
        "mu": MU, "radius": RADIUS, "thrust": THRUST, "exhaust": EXHAUST,
        "instant": instant,
        "time_averages": averages,
    }
    with open(OUT, "w") as f:
        json.dump(out, f, indent=1)
        f.write("\n")
    print(f"wrote {OUT}: {len(instant)} points, {len(averages)} averages", file=sys.stderr)


if __name__ == "__main__":
    main()
