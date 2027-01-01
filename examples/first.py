# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The program behind docs/guide/getting-started.md and the package's own page (python/README.md): a first flight in a
universe that needs no file; then, with a folder as its argument, the same orbit in a universe of the public data
files, whose file `earth.yaml` (examples/scenario/first/) and directory `data/` (`lunorbit-data fetch data`) are in
that folder. Run by ctest when the Python bindings are built, the second part in a folder the build makes of
oracle/cache's files:

    PYTHONPATH=build/gate/python python examples/first.py [FOLDER]
"""

import math
import os
import sys

import numpy as np

import lunorbit as lo
from lunorbit.orbits import KeplerianOrbit, secular_rates

# [universe]
# A universe: the bodies, a spacecraft, and the dynamics it is flown in. This one needs no file: the Earth's
# constants are written in it.
uni = lo.Universe.read(
    """
schema_version: 1
kind: universe
name: first
bodies:
  - name: Earth
    gm: 398600.4418 km^3/s^2
    radius: 6378.137 km
    j2: 1.0826267e-3
spacecraft:
  - name: sat
dynamics:
  - name: j2
    center: Earth
    forces:
      - type: point_mass
        body: Earth
      - type: zonal_j2
        body: Earth
"""
)
# [universe]

# [flight]
# An orbit by its elements (km and rad), an epoch, and for how long: the flight.
orbit = KeplerianOrbit(
    center="Earth", frame="icrf", semi_major_axis=7000.0, eccentricity=0.001, inclination=math.radians(98.0),
    node=0.0, argument_of_perigee=0.0, true_anomaly=0.0,
)  # fmt: skip
t0 = lo.Epoch("2026-03-01T12:00:00 UTC")
flight = lo.propagate(uni, orbit, t0, 2 * lo.DAY)
print(flight)
# [flight]
assert flight.end.epoch == t0 + 2 * lo.DAY

# [ask]
# What a flight is asked: its state at an epoch or at many (km and km/s, a row an epoch), and any function of its
# state by name.
print(flight.state(t0 + 6 * lo.HOUR, center="Earth"))
grid = lo.time.grid(t0, t0 + 2 * lo.DAY, step=60.0)
states = flight.state(grid, center="Earth")
node = np.unwrap(flight.value("Earth.node(icrf)", grid))
print(f"{states.shape[0]} states; the node moves by {np.degrees(node[-1] - node[0]) / 2:.3f} deg a day")
# [ask]
rate = secular_rates(7000.0, 0.001, math.radians(98.0), mu=398600.4418, j2=1.0826267e-3, radius=6378.137)[0]
assert states.shape == (2881, 6) and np.array_equal(states[360], flight.state(t0 + 6 * lo.HOUR, center="Earth"))
assert abs((node[-1] - node[0]) / (2 * lo.DAY) / rate - 1.0) < 0.01, (node[-1] - node[0]) / (2 * lo.DAY) / rate

if len(sys.argv) < 2:
    sys.exit(0)  # the first part alone: no data files at hand
os.chdir(sys.argv[1])

# [earth]
# The same orbit in a universe of the public data files: the Earth's field to degree 8, the Sun and the Moon; axes
# that turn with the Earth, and the Sun's light.
earth = lo.Universe.load("earth.yaml")
flight = lo.propagate(earth, orbit, t0, 2 * lo.DAY)
height = flight.value("Earth.height(itrf)", grid)
sunlit = flight.span - flight.intervals("Earth.penumbra <= 0 rad")
print(f"{height.min():.1f} to {height.max():.1f} km above the ellipsoid")
print(f"in full sunlight {sunlit.total() / flight.span.total():.0%} of the time, in {len(sunlit)} intervals")
# [earth]
assert 600.0 < height.min() < height.max() < 650.0 and 0.6 < sunlit.total() / flight.span.total() < 0.7
