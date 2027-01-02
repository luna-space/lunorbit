#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Reference data for tracking a spacecraft about the Moon from the Earth's stations (spec 0043 test 19).

Writes data/geocentric_reference.txt: made-up motions on circles (the Earth about a Sun at rest, the Moon about the
Earth, a spacecraft about the Moon and one 1.5 million km from the Earth), each

    circle NAME RADIUS INCLINATION NODE PHASE RATE [km, rad, rad/s]

an angle PHASE + RATE dt from the node at dt seconds of TDB after 2026-01-10T00:00:00, the Sun's gm, and lines

    KIND ORBIT RECEIVER SENDER t COUNT VALUE

as gen_tracking_reference.py has them: range, range_one_way [km], range_rate [km/s]; t the TDB of the reception, the
Earth's centre's at the same TT.

Independent of lunorbit, which solves the light times about the Earth on a spacecraft's place turned into the geocentric
coordinates: here they are solved in the barycentric frame (TCB), the stations' places turned into it by IAU 2000
resolution B1.3, each leg with the delays by the Sun's and the Earth's fields, and the station's clock reads TT along
its way there by the same resolution. mpmath at 30 digits; the stations' rotation as gen_tracking_reference.py has it.

    cd oracle/independent && ../../.venv-oracle/bin/python gen_geocentric_reference.py
"""

import math
import os

import erfa
import mpmath as mp
import numpy as np

from gen_earth_orientation_reference import EXCERPTS, read_excerpt
from gen_tracking_reference import C, DATA, GM, STATIONS, T0, distance, rotation

GM_SUN = mp.mpf("1.32712440041279419e11")  # km^3/s^2
L_B = mp.mpf("1.550519768e-8")  # TDB = ( 1 - L_B ) TCB, lengths as well
L_G = mp.mpf("6.969290134e-10")  # TT = ( 1 - L_G ) TCG
AU = mp.mpf("149597870.7")

CIRCLES = {  # km, deg, deg, deg, rad/s
    "earth": (AU, 23.4, 0.0, 109.0, mp.sqrt(GM_SUN / AU**3)),
    "moon": (mp.mpf(384400), 28.0, 5.0, 200.0, 2 * mp.pi / (mp.mpf("27.32") * 86400)),
    "orbiter": (mp.mpf(1838), 95.0, 70.0, 10.0, mp.sqrt(mp.mpf("4902.8") / mp.mpf(1838) ** 3)),
    "far": (mp.mpf(1500000), 20.0, 300.0, 50.0, 2 * mp.pi / (mp.mpf(180) * 86400)),
}
ORBITS = {"orbiter": ("moon", "orbiter"), "far": ("far",)}  # about the Earth, one on the other


def circle(name, dt):
    """Place, velocity and acceleration at dt seconds of TDB."""
    radius, i, node, phase, rate = CIRCLES[name]
    i, node, angle = mp.radians(mp.mpf(i)), mp.radians(mp.mpf(node)), mp.radians(mp.mpf(phase)) + rate * dt
    along = mp.matrix([mp.cos(node), mp.sin(node), 0])
    across = mp.matrix([-mp.sin(node) * mp.cos(i), mp.cos(node) * mp.cos(i), mp.sin(i)])
    x = radius * (mp.cos(angle) * along + mp.sin(angle) * across)
    return x, radius * rate * (mp.cos(angle) * across - mp.sin(angle) * along), -rate**2 * x


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


# Below, times and places are TCB's: an ephemeris is read at the TDB of one, its lengths made TCB's.
def earth(t):
    x, v, a = circle("earth", t * (1 - L_B))
    return x / (1 - L_B), v, a * (1 - L_B)


U = GM_SUN / AU  # of the Sun at the Earth, which its circle keeps
K = (U + GM_SUN / AU / 2) / C**2  # how much slower the Earth's centre's clock (TCG) is than TCB


def ahead(v, r):
    """How much later than about the barycentre is what is at r from the Earth's centre simultaneous with it about the
    Earth [s]: the resolution's V . r / c^2 with its term of 1 / c^4, 1.4 mm of light at the Moon; by TCB."""
    return dot(v, r) / C**2 * (1 + (dot(v, v) / 2 + 3 * U) / C**2) / (1 - K)


def spacecraft(orbit, t):
    dt = t * (1 - L_B)
    about = mp.matrix([0, 0, 0])
    for name in ORBITS[orbit]:
        about += circle(name, dt)[0]
    return earth(t)[0] + about / (1 - L_B)


def of_station(y, s):
    """The barycentric event of a station at y [km, TCG's] in GCRS at the TCG of the Earth's centre's TCB s."""
    t, r = s, y
    for _ in range(12):
        _, v, a = earth(t)
        r = y - (v * dot(v, r) / 2 + U * r + r * dot(a, r) - a * dot(r, r) / 2) / C**2
        t = s + ahead(v, r)
    return t, earth(t)[0] + r


def delayed(t1, x1, t2, x2):
    """The path of light between two events by the fields of the Sun, at the origin, and of the Earth [km]."""
    zero, way, out = mp.matrix([0, 0, 0]), distance(x1, x2), mp.mpf(0)
    far = distance(x1, zero) + distance(x2, zero)
    out += 2 * GM_SUN / C**2 * mp.log((far + way) / (far - way))
    far = distance(x1, earth(t1)[0]) + distance(x2, earth(t2)[0])
    return way + out + 2 * GM / C**2 * mp.log((far + way) / (far - way))


def legs(rows, orbit, receiver, sender, s):
    """The path of the way down and of both by the station's clock [km], received at the Earth's centre's TCB s."""

    def event(place, at):
        return of_station(rotation(rows, at * (1 - L_B)) * place / (1 - L_G), at)

    t, x = event(receiver, s)
    down = mp.mpf(0)
    for _ in range(40):
        down, last = delayed(t, x, t - down, spacecraft(orbit, t - down)) / C, down
        if abs(down - last) < mp.mpf("1e-21"):
            break
    met, place = t - down, spacecraft(orbit, t - down)
    sent = s - 2 * down
    for _ in range(12):  # the rotation's nutation is in doubles
        t1, x1 = event(sender, sent)
        sent += met - delayed(t1, x1, met, place) / C - t1
    # One way: the spacecraft's event at the TT of the Earth's centre simultaneous with it about the Earth.
    e, v, _ = earth(met)
    s_met = met - ahead(v, place - e)
    clock = C * (1 - K) * (1 - L_G)
    return clock * (s - s_met), clock * (s - sent)


def main():
    rows = read_excerpt(EXCERPTS["2026"])
    places = {name: mp.matrix((np.asarray(erfa.gd2gc(1, math.radians(lon), math.radians(lat), h * 1000.0)) / 1000.0)
                              .tolist()) for name, (lat, lon, h) in STATIONS.items()}
    lines = [f"gm_sun {mp.nstr(GM_SUN, 20)}\n"]
    for name, (lat, lon, h) in STATIONS.items():
        lines.append(f"station {name} {math.radians(lat)!r} {math.radians(lon)!r} {h!r}\n")
    for name, (radius, i, node, phase, rate) in CIRCLES.items():
        angles = " ".join(repr(math.radians(v)) for v in (i, node, phase))
        lines.append(f"circle {name} {mp.nstr(radius, 20)} {angles} {mp.nstr(rate, 20)}\n")
    pairs = [("kiruna", "kiruna"), ("malargue", "malargue"), ("kourou", "malargue")]
    for orbit in ORBITS:
        for k in range(6):
            dt = mp.mpf(9000 * (k + 1)) + mp.mpf(0.25)
            receiver, sender = pairs[k % 3]

            def line(kind, count, value, up):
                lines.append(f"{kind} {orbit} {receiver} {up} {T0 + float(dt)!r} {count!r} {mp.nstr(value, 20)}\n")

            def rho(at):
                return legs(rows, orbit, places[receiver], places[sender], at / (1 - L_B))[1] / 2

            line("range", 0.0, rho(dt), sender)
            line("range_one_way", 0.0, legs(rows, orbit, places[receiver], places[sender], dt / (1 - L_B))[0], "-")
            line("range_rate", 60.0, (rho(dt) - rho(dt - 60)) / 60, sender)
            table = [(rho(dt + h) - rho(dt - h)) / (2 * h) for h in (mp.mpf(8), mp.mpf(4), mp.mpf(2), mp.mpf(1))]
            for order in range(1, len(table)):  # Richardson's
                f = mp.mpf(4) ** order
                table = [(f * table[j + 1] - table[j]) / (f - 1) for j in range(len(table) - 1)]
            line("range_rate", 0.0, table[0], sender)
    out = os.path.join(DATA, "geocentric_reference.txt")
    with open(out, "w") as f:
        f.writelines(lines)
    print(f"wrote {out} ({len(lines)} lines)")


if __name__ == "__main__":
    main()
