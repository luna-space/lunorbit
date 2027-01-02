#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Reference data for tracking from ground stations (spec 0043 test 1).

Writes data/tracking_reference.txt: two orbits about the Earth as Keplerian elements at an epoch (a near-polar LEO, a
geosynchronous one and one 5900 km high), three stations, and for epochs of reception t, whether or not the station
could see the spacecraft (the equations do not care), a line a measurement:

    KIND ORBIT RECEIVER SENDER t COUNT VALUE

range (two-way, half the way up and down), range_one_way [km], range_rate (the mean rate of the two-way range over a
count that ends at t, or the instant's where the count is 0) [km/s], azimuth and elevation [rad]; the ranges and their
rates with the light's delay by the Earth's field (2 gm / c^2 ln( ( r1 + r2 + d ) / ( r1 + r2 - d ) ) a leg). Where the
spacecraft is above 10 degrees, also laser_range, through the air of light too, with the wavelength [um], the pressure
[hPa], the temperature [K] and the humidity [%] behind the value.

Independent of lunorbit: Kepler's equation and the light times in mpmath at 30 digits, each light time iterated to a
fixed point (lunorbit takes Newton's steps); the stations' ITRF positions from ERFA's eraGd2gc; ICRF from ERFA's IAU
2006/2000A matrices with the EOP of the 2026 excerpt (as gen_earth_orientation_reference.py), the Earth rotation angle
in mpmath, since a double of seconds since 2000 resolves 0.1 us, in which a station moves 50 um. The instant's rate is
the range's derivative by central differences extrapolated three times (Richardson).

    cd oracle/independent && ../../.venv-oracle/bin/python gen_tracking_reference.py
"""

import math
import os

import erfa
import mpmath as mp
import numpy as np

from gen_earth_orientation_reference import EXCERPTS, eop_at, read_excerpt, tdb_minus_tt
from gen_laser_reference import mapping, vapour_pressure, zenith

mp.mp.dps = 30
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
C = mp.mpf("299792.458")  # km/s
GM = mp.mpf("398600.4418")  # km^3/s^2
# 2026-01-10T00:00:00 TDB in seconds from 2000-01-01T00:00:00 TDB (lunorbit's origin, ADR-0014).
T0 = (61050.0 - 51544.0) * 86400.0

STATIONS = {  # deg, deg, km
    "kiruna": (67.857128, 20.964325, 0.402),
    "malargue": (-35.776011, -69.398123, 1.550),
    "kourou": (5.251439, -52.804664, -0.0147),
}
ORBITS = {  # a [km], e, i, node, argument of perigee, mean anomaly at T0 [deg]
    "leo": (6878.137, 0.001, 97.4, 30.0, 25.0, 10.0),
    "geo": (42164.2, 0.02, 3.0, 120.0, 40.0, 75.0),
    "mid": (12270.0, 0.004, 109.8, 200.0, 250.0, 20.0),
}


def position(elements, dt):
    """Kepler's orbit at T0 + dt, dt an mpf [km]."""
    a, e = mp.mpf(elements[0]), mp.mpf(elements[1])
    i, node, w, m0 = (mp.radians(mp.mpf(v)) for v in elements[2:])
    m = m0 + mp.sqrt(GM / a**3) * dt
    ea = m
    for _ in range(60):
        ea = ea - (ea - e * mp.sin(ea) - m) / (1 - e * mp.cos(ea))
    x, y = a * (mp.cos(ea) - e), a * mp.sqrt(1 - e * e) * mp.sin(ea)
    cw, sw, cn, sn, ci, si = mp.cos(w), mp.sin(w), mp.cos(node), mp.sin(node), mp.cos(i), mp.sin(i)
    along, across = x * cw - y * sw, x * sw + y * cw
    return mp.matrix([along * cn - across * sn * ci, along * sn + across * cn * ci, across * si])


def rotation(rows, dt):
    """ERFA's ITRS -> GCRS at T0 + dt (TDB), the Earth rotation angle in mpmath."""
    d_tdb = T0 + float(dt)
    q = tdb_minus_tt((d_tdb - 43200.0) / 86400.0 / 36525.0)
    d_tt = d_tdb - q
    ut1_tai, xp, yp, dx, dy = eop_at(rows, d_tt - 32.184)
    tt2 = (d_tt - 43200.0) / 86400.0
    x, y, s = (float(v) for v in erfa.xys06a(2451545.0, tt2))
    rc2i = erfa.c2ixys(x + dx, y + dy, s)
    rpom = erfa.pom00(xp, yp, erfa.sp00(2451545.0, tt2))
    ut1 = (mp.mpf(T0) + dt - mp.mpf(q) - mp.mpf("32.184") + mp.mpf(ut1_tai) - 43200) / 86400  # days from J2000.0
    era = 2 * mp.pi * mp.frac(mp.mpf("0.7790572732640") + mp.mpf("1.00273781191135448") * ut1)
    c, s_ = mp.cos(era), mp.sin(era)
    turn = mp.matrix([[c, s_, 0], [-s_, c, 0], [0, 0, 1]])  # R3( era ): CIRS -> TIRS
    return (mp.matrix(rpom.tolist()) * turn * mp.matrix(rc2i.tolist())).T


def distance(a, b):
    return mp.sqrt(sum((a[k] - b[k]) ** 2 for k in range(3)))


def legs(rows, elements, receiver, sender, dt):
    """The light times down and up of a signal received at T0 + dt, each by its fixed point."""
    s = rotation(rows, dt) * receiver
    down = mp.mpf(0)
    for _ in range(40):
        down, last = distance(position(elements, dt - down), s) / C, down
        if abs(down - last) < mp.mpf("1e-20"):
            break
    r = position(elements, dt - down)
    up = down
    # The rotation's nutation is in doubles, 1e-12 km of a station: the fixed point is met to that.
    for _ in range(12):
        up = distance(r, rotation(rows, dt - down - up) * sender) / C
    return down, up, r, s


def field(a, b):
    """How much longer light takes from a to b by the Earth's field [km]."""
    zero = mp.matrix([0, 0, 0])
    far, way = distance(a, zero) + distance(b, zero), distance(a, b)
    return 2 * GM / C**2 * mp.log((far + way) / (far - way))


def two_way(rows, elements, receiver, sender, dt):
    down, up, r, s = legs(rows, elements, receiver, sender, dt)
    sent = rotation(rows, dt - down - up) * sender
    return (C * (down + up) + field(r, s) + field(r, sent)) / 2


def sine_of_elevation(rows, dt, r, place, station):
    """Over the plane across the ellipsoid's normal at the station."""
    lat, lon, _ = (mp.mpf(math.radians(v)) for v in STATIONS[station])
    turn = rotation(rows, dt)
    away = turn.T * (r - turn * place)
    normal = [mp.cos(lat) * mp.cos(lon), mp.cos(lat) * mp.sin(lon), mp.sin(lat)]
    return sum(n * a for n, a in zip(normal, away)) / mp.sqrt(sum(a * a for a in away))


LIGHT = tuple(mp.mpf(x) for x in ("0.532", "985.5", "279.15", "65"))  # um, hPa, K, %


def laser_range(rows, elements, place, station, dt):
    """Half the way up and down through the field and the air of light; None below 10 degrees."""
    down, up, r, _ = legs(rows, elements, place, place, dt)
    sines = [sine_of_elevation(rows, at, r, place, station) for at in (dt, dt - down - up)]
    if min(sines) < mp.sin(mp.radians(10)):
        return None
    lat, metres = mp.mpf(math.radians(STATIONS[station][0])), 1000 * mp.mpf(STATIONS[station][2])
    um, p, t, humidity = LIGHT
    above = zenith(um, p, vapour_pressure(p, t, humidity), lat, metres) / 1000
    air = sum(above * mapping(t, lat, metres, sine) for sine in sines)
    return two_way(rows, elements, place, place, dt) + air / 2


def main():
    rows = read_excerpt(EXCERPTS["2026"])
    places = {name: mp.matrix((np.asarray(erfa.gd2gc(1, math.radians(lon), math.radians(lat), h * 1000.0)) / 1000.0)
                              .tolist()) for name, (lat, lon, h) in STATIONS.items()}
    lines = [f"station {name} {math.radians(lat)!r} {math.radians(lon)!r} {h!r}\n"
             for name, (lat, lon, h) in STATIONS.items()]
    for name, (a, e, *angles) in ORBITS.items():
        lines.append(f"orbit {name} {a!r} {e!r} " + " ".join(repr(math.radians(v)) for v in angles) + "\n")
    pairs = [("kiruna", "kiruna"), ("malargue", "malargue"), ("kourou", "malargue")]
    for orbit, elements in ORBITS.items():
        for k in range(6):
            dt = mp.mpf(900 * (k + 1)) + mp.mpf(0.25)
            receiver, sender = pairs[k % 3]

            def line(kind, count, value, up):
                lines.append(f"{kind} {orbit} {receiver} {up} {T0 + float(dt)!r} {count!r} {mp.nstr(value, 20)}\n")

            down, _, r, s = legs(rows, elements, places[receiver], places[sender], dt)

            def rho(at):
                return two_way(rows, elements, places[receiver], places[sender], at)

            line("range", 0.0, rho(dt), sender)
            line("range_one_way", 0.0, C * down + field(r, s), "-")
            for count in (60.0, 10.0):
                line("range_rate", count, (rho(dt) - rho(dt - count)) / count, sender)
            # Central differences at 8, 4, 2, 1 s, extrapolated.
            table = [(rho(dt + h) - rho(dt - h)) / (2 * h) for h in (mp.mpf(8), mp.mpf(4), mp.mpf(2), mp.mpf(1))]
            for order in range(1, len(table)):
                f = mp.mpf(4) ** order
                table = [(f * table[j + 1] - table[j]) / (f - 1) for j in range(len(table) - 1)]
            line("range_rate", 0.0, table[0], sender)
            lat, lon, _ = (mp.mpf(math.radians(v)) for v in STATIONS[receiver])
            away = rotation(rows, dt).T * (r - s)
            east = -mp.sin(lon) * away[0] + mp.cos(lon) * away[1]
            north = (-mp.sin(lat) * (mp.cos(lon) * away[0] + mp.sin(lon) * away[1]) + mp.cos(lat) * away[2])
            up = mp.cos(lat) * (mp.cos(lon) * away[0] + mp.sin(lon) * away[1]) + mp.sin(lat) * away[2]
            line("azimuth", 0.0, mp.atan2(east, north) % (2 * mp.pi), "-")
            line("elevation", 0.0, mp.atan2(up, mp.sqrt(east**2 + north**2)), "-")
        seen = 0
        for k in range(1440):  # each minute a station, until six are seen
            station = list(STATIONS)[k % 3]
            dt = mp.mpf(60 * k) + mp.mpf(0.5)
            value = laser_range(rows, elements, places[station], station, dt)
            if value is not None and seen < 6:
                seen += 1
                weather = " ".join(mp.nstr(x, 10) for x in LIGHT)
                at = f"{T0 + float(dt)!r} 0.0 {mp.nstr(value, 20)}"
                lines.append(f"laser_range {orbit} {station} {station} {at} {weather}\n")
            if seen == 6:
                break
    out = os.path.join(DATA, "tracking_reference.txt")
    with open(out, "w") as f:
        f.writelines(lines)
    print(f"wrote {out} ({len(lines)} lines)")


if __name__ == "__main__":
    main()
