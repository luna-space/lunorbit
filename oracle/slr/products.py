# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The laser ranging service's weekly products: the station solution (SINEX) and the satellites' orbits (SP3)."""

import datetime as dt
import gzip
import pathlib

import numpy as np


def station_solution(path, code):
    """A week's solution: the stations' places [km] (the a priori ones, at the week's middle, with the laser's offset
    from its marker), their range biases and the satellite's centre of mass beyond its reflectors [m], and the pole the
    places go with: (modified Julian date, x, y [mas]) a day."""
    block, xyz, estimate, bias, target, marker, pole = None, {}, {}, {}, {}, {}, {}
    for line in gzip.decompress(pathlib.Path(path).read_bytes()).decode().splitlines():
        if line[0] in "+-":
            block = line[1:].strip() if line[0] == "+" else None
            continue
        if line[0] == "*" or block is None:
            continue
        w = line.split()
        if block == "SOLUTION/APRIORI" and w[1][:3] == "STA":
            xyz[int(w[2]), "XYZ".index(w[1][3])] = w[8]
        elif block == "SOLUTION/ESTIMATE" and w[1][:3] == "STA":
            estimate[int(w[2]), "XYZ".index(w[1][3])] = float(w[8])
        elif block == "SOLUTION/APRIORI" and w[1] in ("XPO", "YPO"):
            pole.setdefault(w[5], []).append(float(w[8]))
        elif block == "SITE/ECCENTRICITY":
            if w[6] != "XYZ":
                raise ValueError(line)
            marker[int(w[0])] = np.array([float(x) for x in w[7:10]]) * 1e-3
        elif block == "MODEL/RANGE_BIAS" and w[1] == code:
            bias[int(w[0])] = float(w[7]) * {"mm": 1e-3, "m": 1.0}[w[9]] if len(w) > 9 else float(w[7]) * 1e-3
        elif block == "MODEL/TARGET_SIGNATURE_GEOMETRY" and w[1] == code:
            target[int(w[0])] = float(w[7])
    places = {}
    for (number, axis), text in xyz.items():
        value = float(text)
        if text.startswith("-.") and text[2] == text[3] and abs(value - estimate[number, axis]) > 2.0:
            value = float("-." + text[3:])  # this file writes a negative value's first digit twice
        if abs(value - estimate[number, axis]) > 2.0:
            raise ValueError(f"{number}: a priori {text}, estimate {estimate[number, axis]}")
        places.setdefault(number, np.zeros(3))[axis] = value * 1e-3
    days = []
    for when, (x, y) in pole.items():
        year, day, second = map(int, when.split(":"))
        mjd = (dt.date(2000 + year, 1, 1) - dt.date(1858, 11, 17)).days + day - 1 + second / 86400
        days.append((mjd, x, y))
    return {n: r + marker.get(n, 0.0) for n, r in places.items()}, bias, target, np.array(days)


def pole_offset(finals, days):
    """The mean of a solution's pole less that of an IERS file (finals2000A) on the same days [mas]."""
    ours = []
    with open(finals) as f:
        for line in f:
            try:
                ours.append((float(line[7:15]), float(line[18:27]), float(line[37:46])))
            except ValueError:  # a comment, or a day without a pole yet
                continue
    ours = np.array(ours)
    if days[0, 0] < ours[0, 0] or days[-1, 0] > ours[-1, 0]:
        raise ValueError(f"{finals} does not cover the solution's days")
    return np.mean([days[:, k] - 1e3 * np.interp(days[:, 0], ours[:, 0], ours[:, k]) for k in (1, 2)], axis=1)


def sp3(path, start):
    """Seconds after `start` (UTC), positions [km], velocities [km/s], in ITRF."""
    t, r, v, now = [], [], [], None
    with gzip.open(path, "rt") as f:
        for line in f:
            if line[0] == "*":
                y, mo, d, h, mi, s = line[1:].split()
                now = (dt.datetime(int(y), int(mo), int(d), int(h), int(mi)) - start).total_seconds() + float(s)
            elif line[:2] == "PL":
                t.append(now)
                r.append([float(x) for x in line[4:46].split()])
            elif line[:2] == "VL":
                v.append([float(x) * 1e-4 for x in line[4:46].split()])
    return np.array(t), np.array(r), np.array(v)
