#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Reference data for light time (spec 0022 test 10).

Writes, into data/:

- light_time_leo.oem, light_time_moon.oem: two orbits in GCRF as OEMs (time system TDB, Lagrange degree 8), from a
  two-body propagation here (a near-polar LEO at 500 km over two hours, every 30 s; an orbit at the Moon's distance
  over a day, every 10 minutes);
- light_time_reference.txt: for a station at Kiruna and epochs t of each orbit, the light time tau of a downlink
  (receive: tau = | r( t - tau ) - r_s( t ) | / c) and of an uplink (transmit: t + tau), iterated to convergence, and
  the line of sight rho in ITRF (rotated with the matrix at t), with the geometric rho beside them; and for three
  stations (polar, mid-latitude, equatorial) the geometric look angles of the LEO through the Earth orientation
  (spec 0022 test 2's frame part): azimuth, elevation, range and range rate, the ITRF velocity with the matrix's rate
  by central differences.

Independent of lunorbit: the orbit is interpolated here with NumPy (Lagrange of degree 8 on the 9 states around the
epoch, chosen as spec 0017 says, in seconds from the orbit's start so that a double resolves them to 1e-11 s), the
station's ITRF position is ERFA's eraGd2gc and its GCRF position comes from
ERFA's IAU 2006/2000A CIO-based matrix with the EOP of the 2026 excerpt (as gen_earth_orientation_reference.py).

    cd oracle/independent && ../../.venv-oracle/bin/python gen_light_time_reference.py
"""

import math
import os

import erfa
import numpy as np

from gen_earth_orientation_reference import EXCERPTS, eop_at, read_excerpt, tdb_minus_tt
from gen_station_reference import look

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
C = 299792.458  # km/s
GM = 398600.4418  # km^3/s^2
DEGREE = 8
# 2026-01-10T00:00:00 TDB in seconds from 2000-01-01T00:00:00 TDB (lunorbit's origin, ADR-0014).
T0 = (61050.0 - 51544.0) * 86400.0
KIRUNA = (67.857128, 20.964325, 0.402)  # deg, deg, km
LOOK_STATIONS = {  # spec 0022 test 2: polar, mid-latitude, equatorial
    "kiruna": KIRUNA,
    "malargue": (-35.776011, -69.398123, 1.550),
    "kourou": (5.251439, -52.804664, -0.0147),
}

ORBITS = {  # name: (a [km], e, i, node, argument of perigee, mean anomaly [deg]), step [s], span [s]
    "leo": ((6878.137, 0.001, 87.4, 30.0, 0.0, 10.0), 30.0, 7200.0),
    "moon": ((384400.0, 0.05, 28.0, 120.0, 40.0, 75.0), 600.0, 86400.0),
}


def kepler_state(elements, dt):
    a, e, i, node, w, m0 = elements
    i, node, w, m0 = (math.radians(v) for v in (i, node, w, m0))
    n = math.sqrt(GM / a**3)
    m = m0 + n * dt
    ea = m
    for _ in range(50):
        ea -= (ea - e * math.sin(ea) - m) / (1.0 - e * math.cos(ea))
    cos_e, sin_e = math.cos(ea), math.sin(ea)
    fac = math.sqrt(1.0 - e * e)
    r_pf = np.array([a * (cos_e - e), a * fac * sin_e, 0.0])
    edot = n / (1.0 - e * cos_e)
    v_pf = np.array([-a * sin_e * edot, a * fac * cos_e * edot, 0.0])
    cw, sw, cn, sn, ci, si = math.cos(w), math.sin(w), math.cos(node), math.sin(node), math.cos(i), math.sin(i)
    rot = np.array([
        [cn * cw - sn * sw * ci, -cn * sw - sn * cw * ci, sn * si],
        [sn * cw + cn * sw * ci, -sn * sw + cn * cw * ci, -cn * si],
        [sw * si, cw * si, ci],
    ])
    return np.concatenate([rot @ r_pf, rot @ v_pf])


def tag(seconds):
    """A TDB time tag of seconds from 2000-01-01T00:00:00 TDB (whole and binary fractions only)."""
    days, rest = divmod(seconds, 86400.0)
    y, mo, d, _ = erfa.jd2cal(2451544.5 + days, 0.0)
    h, rest = divmod(rest, 3600.0)
    mi, s = divmod(rest, 60.0)
    return f"{int(y):04d}-{int(mo):02d}-{int(d):02d}T{int(h):02d}:{int(mi):02d}:{s:09.6f}"


def write_oem(name, epochs, states):
    path = os.path.join(DATA, f"light_time_{name}.oem")
    lines = [
        "CCSDS_OEM_VERS = 2.0\n",
        "CREATION_DATE = 2026-11-16T00:00:00\n",
        "ORIGINATOR = LUNORBIT ORACLE\n",
        "\n",
        "META_START\n",
        f"OBJECT_NAME = LIGHT-TIME-{name.upper()}\n",
        "OBJECT_ID = 2026-000A\n",
        "CENTER_NAME = EARTH\n",
        "REF_FRAME = GCRF\n",
        "TIME_SYSTEM = TDB\n",
        f"START_TIME = {tag(epochs[0])}\n",
        f"STOP_TIME = {tag(epochs[-1])}\n",
        "INTERPOLATION = LAGRANGE\n",
        f"INTERPOLATION_DEGREE = {DEGREE}\n",
        "META_STOP\n",
        "\n",
    ]
    for t, x in zip(epochs, states):
        lines.append(tag(t) + " " + " ".join(repr(float(v)) for v in x) + "\n")
    with open(path, "w") as f:
        f.writelines(lines)
    return path


def interpolate(epochs, states, t):
    """Spec 0017, "Interpolation": the degree + 1 states around t, the first state after t in the window's middle."""
    nodes = DEGREE + 1
    upper = int(np.searchsorted(epochs, t, side="right"))
    lo = min(max(upper - nodes // 2, 0), len(epochs) - nodes)
    x = epochs[lo:lo + nodes] - epochs[lo]
    tt = t - epochs[lo]
    if tt in x:
        return states[lo + int(np.flatnonzero(x == tt)[0])]
    w = np.array([1.0 / np.prod([x[j] - x[k] for k in range(nodes) if k != j]) for j in range(nodes)])
    c = w / (tt - x)
    return (c @ states[lo:lo + nodes]) / c.sum()


def itrs_to_gcrs(rows, d_tdb):
    """ERFA's matrix ITRS -> GCRS at a TDB epoch (seconds from 2000-01-01T00:00:00 TDB), TDB - TT as lunorbit's."""
    q = tdb_minus_tt((d_tdb - 43200.0) / 86400.0 / 36525.0)
    d_tt = d_tdb - q
    d_tai = d_tt - 32.184
    ut1_tai, xp, yp, dx, dy = eop_at(rows, d_tai)
    tt2 = (d_tt - 43200.0) / 86400.0
    x, y, s = (float(v) for v in erfa.xys06a(2451545.0, tt2))
    rc2i = erfa.c2ixys(x + dx, y + dy, s)
    ut1 = (d_tai + ut1_tai - 43200.0) / 86400.0
    n = math.floor(ut1)
    era = erfa.era00(2451545.0 + n, ut1 - n)
    rpom = erfa.pom00(xp, yp, erfa.sp00(2451545.0, tt2))
    return np.asarray(erfa.c2tcio(rc2i, era, rpom)).T


def main():
    rows = read_excerpt(EXCERPTS["2026"])
    lat, lon, h = KIRUNA
    station = np.asarray(erfa.gd2gc(1, math.radians(lon), math.radians(lat), h * 1000.0)) / 1000.0
    lines = [f"station {math.radians(lat)!r} {math.radians(lon)!r} {h!r}\n"]
    for name, (elements, step, span) in ORBITS.items():
        # Times from T0: seconds since 2000 in a double resolve only 1.2e-7 s, 40 ns of LEO motion is 0.3 mm.
        offsets = np.array([step * k for k in range(int(span / step) + 1)])
        states = np.array([kepler_state(elements, dt) for dt in offsets])
        write_oem(name, T0 + offsets, states)
        # Ten epochs inside, away from the ends by more than the light time, with a binary fraction.
        for k in range(1, 11):
            dt = math.floor(span * k / 11.0) + 0.25
            t = T0 + dt  # exact: a whole number and a binary fraction
            r = itrs_to_gcrs(rows, t)
            s_gcrs = r @ station
            geometric = r.T @ interpolate(offsets, states, dt)[:3] - station
            lines.append(f"{name} none {t!r} 0.0 " + " ".join(repr(float(v)) for v in geometric) + "\n")
            for mode, sign in (("receive", -1.0), ("transmit", 1.0)):
                tau = 0.0
                for _ in range(30):
                    x = interpolate(offsets, states, dt + sign * tau)
                    nxt = float(np.linalg.norm(x[:3] - s_gcrs)) / C
                    done = abs(nxt - tau) < 1e-18
                    tau = nxt
                    if done:
                        break
                rho = r.T @ (interpolate(offsets, states, dt + sign * tau)[:3] - s_gcrs)
                lines.append(f"{name} {mode} {t!r} {tau!r} " + " ".join(repr(float(v)) for v in rho) + "\n")
    # The geometric look angles of the LEO from three stations, every 6 minutes.
    elements, step, span = ORBITS["leo"]
    offsets = np.array([step * k for k in range(int(span / step) + 1)])
    states = np.array([kepler_state(elements, dt) for dt in offsets])
    for name, (lat_deg, lon_deg, height) in LOOK_STATIONS.items():
        lat, lon = math.radians(lat_deg), math.radians(lon_deg)
        position = np.asarray(erfa.gd2gc(1, lon, lat, height * 1000.0)) / 1000.0
        for k in range(1, 20):
            dt = 360.0 * k + 0.125
            t = T0 + dt
            r = itrs_to_gcrs(rows, t)
            rate = (itrs_to_gcrs(rows, t + 0.5) - itrs_to_gcrs(rows, t - 0.5)) / 1.0
            x = interpolate(offsets, states, dt)
            r_itrf = r.T @ x[:3]
            v_itrf = r.T @ x[3:] + rate.T @ x[:3]
            azimuth, elevation, distance, range_rate = look(position, lat, lon, r_itrf, v_itrf)
            lines.append(f"look {name} {lat!r} {lon!r} {height!r} {t!r} {azimuth!r} {elevation!r} {distance!r} "
                         f"{range_rate!r}\n")
    out = os.path.join(DATA, "light_time_reference.txt")
    with open(out, "w") as f:
        f.writelines(lines)
    print(f"wrote {out} ({len(lines)} lines) and the two OEMs")


if __name__ == "__main__":
    main()
