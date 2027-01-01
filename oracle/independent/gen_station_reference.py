#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Reference data for ground stations (spec 0022, tests 1 and 2).

Writes data/station_reference.txt, read by the C++ tests:

- station: geodetic latitude, longitude [rad], height [km] -> ITRF position [km] by ERFA's eraGd2gc (WGS84);
- look:    a station and a satellite's ITRF position and velocity -> azimuth, elevation [rad], range [km] and range
           rate [km/s], computed here with NumPy from rotation matrices (R1(pi/2 - phi) R3(lambda + pi/2), the
           horizon system as a rotation of the ITRF axes): a formulation independent of lunorbit's unit vectors.

    cd oracle/independent && ../../.venv-oracle/bin/python gen_station_reference.py
"""

import math
import os

import erfa
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "data", "station_reference.txt")

STATIONS = [  # name, latitude [deg], longitude [deg], height [m]
    ("kiruna", 67.857128, 20.964325, 402.0),
    ("svalbard", 78.229772, 15.407786, 497.0),
    ("malargue", -35.776011, -69.398123, 1550.0),
    ("kourou", 5.251439, -52.804664, -14.7),
    ("pole", 89.999, 0.0, 2835.0),
    ("dateline", -12.5, 179.99, 30.0),
]


def r1(angle):
    c, s = math.cos(angle), math.sin(angle)
    return np.array([[1.0, 0.0, 0.0], [0.0, c, s], [0.0, -s, c]])


def r3(angle):
    c, s = math.cos(angle), math.sin(angle)
    return np.array([[c, s, 0.0], [-s, c, 0.0], [0.0, 0.0, 1.0]])


def look(station, lat, lon, r, v):
    """Azimuth, elevation, range and range rate: the ITRF axes rotated about z by lambda + 90 degrees and then
    about the new x by 90 degrees - phi give east, north, up."""
    to_enu = r1(math.pi / 2 - lat) @ r3(lon + math.pi / 2)
    rho = r - station
    east, north, up = to_enu @ rho
    distance = float(np.linalg.norm(rho))
    azimuth = math.atan2(east, north) % (2 * math.pi)
    return azimuth, math.asin(up / distance), distance, float(rho @ v) / distance


def main():
    rng = np.random.default_rng(22)
    lines = [f"# PyERFA {erfa.__version__} (eraGd2gc, WGS84) and NumPy {np.__version__}; spec 0022. km, km/s, rad."]
    for name, lat_deg, lon_deg, height_m in STATIONS:
        lat, lon = math.radians(lat_deg), math.radians(lon_deg)
        position = np.asarray(erfa.gd2gc(1, lon, lat, height_m)) / 1000.0
        lines.append(f"station {name} {lat!r} {lon!r} {height_m / 1000.0!r} "
                     + " ".join(repr(float(x)) for x in position))
        for _ in range(8):
            # A satellite 300 to 2500 km from the station, above or below its horizon, LEO speeds.
            direction = rng.normal(size=3)
            direction /= np.linalg.norm(direction)
            r = position + direction * rng.uniform(300.0, 2500.0)
            v = rng.normal(size=3) * 4.0
            azimuth, elevation, distance, rate = look(position, lat, lon, r, v)
            lines.append(f"look {name} " + " ".join(repr(float(x)) for x in (*r, *v))
                         + f" {azimuth!r} {elevation!r} {distance!r} {rate!r}")
    with open(OUT, "w") as handle:
        handle.write("\n".join(lines) + "\n")
    print(f"wrote {OUT}: {len(lines) - 1} lines")


if __name__ == "__main__":
    main()
