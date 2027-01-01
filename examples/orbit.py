# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The program behind docs/guide/flights.md, sections 1 to 5 (the interface's acceptance script A4, ADR-0036): an orbit
flown from its elements in a field of degree 8 with drag, the Sun and the Moon; where it is at epochs, in the
Earth-fixed axes; functions of its state; what the drag does; its ground track plotted. Run by ctest when the Python
bindings are built:

    PYTHONPATH=build/gate/python python examples/orbit.py [ground_track.png]
"""

import math
import pathlib
import sys
import tempfile

import numpy as np

import lunorbit as lo
from lunorbit import orbits
from lunorbit.orbits import KeplerianOrbit
from lunorbit.trajectory import Trajectory

folder = pathlib.Path(__file__).resolve().parent / "scenario" / "orbit"

# [propagate]
# A universe, an orbit by its elements, an epoch, and for how long: the flight.
uni = lo.Universe.load(folder / "universe.yaml")
orbit = KeplerianOrbit(
    center="Earth", frame="equator", semi_major_axis=6878.0, eccentricity=0.001, inclination=math.radians(97.4),
    node=math.radians(30.0), argument_of_perigee=0.0, true_anomaly=0.0,
)  # fmt: skip
t0 = lo.Epoch("2026-03-01T00:00:00 UTC")
flight = lo.propagate(uni, orbit, t0, 3 * lo.DAY, mass=150.0)
print(flight)
print(flight.end.epoch.utc(), flight.end.x)
# [propagate]
assert flight.dense and flight.arcs.names() == ["orbit"] and flight.end.epoch == t0 + 3 * lo.DAY

# [state]
# Where the spacecraft is, about a centre and along axes: six numbers at one epoch, a row an epoch at many.
t = t0 + 6 * lo.HOUR
print(flight.state(t, center="Earth"))                          # km and km/s in ICRF
grid = lo.time.grid(t0, t0 + 3 * lo.DAY, step=30.0)
fixed = flight.state(grid, center="Earth", axes="itrf")         # along the axes that turn with the Earth
moon = flight.state(grid, center="Moon")                        # about another body
print(fixed.shape, f"{np.linalg.norm(moon[:, :3], axis=1).min():.0f} km from the Moon at the nearest")
# [state]
inertial = flight.state(grid, center="Earth")
assert fixed.shape == (8641, 6) and np.array_equal(inertial[720], flight.state(t, center="Earth"))
assert np.allclose(np.linalg.norm(fixed[:, :3], axis=1), np.linalg.norm(inertial[:, :3], axis=1))

# [functions]
# Any function of the state by its name, as a problem's constraints name them, in km, km/s and rad.
height = flight.value("Earth.height(itrf)", grid)
track = flight.value({"longitude": "Earth.longitude(itrf)", "latitude": "Earth.latitude(itrf)"}, grid)
elements = flight.value(["Earth.semi_major_axis", "Earth.eccentricity", "Earth.inclination(equator)"], t)
print(f"{height.min():.1f} to {height.max():.1f} km above the ellipsoid; at {t}: a, e, i = {elements}")
# [functions]
assert 470.0 < height.min() < height.max() < 540.0 and abs(math.degrees(elements[2]) - 97.4) < 0.05
assert np.degrees(np.abs(track["latitude"]).max()) < 83.0

# [drag]
# What the drag does: the same orbit in a copy of the universe whose Cd is zero.
vacuum = uni.copy()
vacuum.dynamics["leo"].parameters[0].value = 0.0
without = lo.propagate(vacuum, orbit, t0, 3 * lo.DAY, mass=150.0)
apart = orbits.rtn(flight.state(grid), without.state(grid))  # along the radius, the track and the orbit's normal
print(f"after three days {apart[-1, 1]:.1f} km along the track, {apart[-1, 0]:.2f} km along the radius")
# [drag]
assert 5.0 < apart[-1, 1] < 100.0 and apart[-1, 0] < 0.0 and abs(apart[-1, 2]) < 0.1

# [until]
# The end as an arc's is written: a time, an epoch, an event. An earlier epoch is flown backward.
revolution = lo.propagate(uni, orbit, t0, "ascending_node(equator)", mass=150.0)
back = lo.propagate(uni, orbit, t0, t0 - lo.HOUR, mass=150.0)
minutes = (revolution.end.epoch - t0) / 60.0
print(f"to the next ascending node {minutes:.2f} min; an hour back: {back.start.epoch.utc()}")
# [until]
assert 90.0 < minutes < 100.0 and back.start.epoch == t0 - lo.HOUR

# [document]
# The flight's trajectory is a document: saved, read and flown again, it is the same flight.
print(flight.trajectory.write())
with tempfile.TemporaryDirectory() as d:
    flight.trajectory.save(pathlib.Path(d) / "orbit.yaml")
    again = Trajectory.load(pathlib.Path(d) / "orbit.yaml", uni).fly(uni)
# [document]
assert np.array_equal(again.end.x, flight.end.x)

# [plot]
# The ground track over the first six hours, where matplotlib is installed.
try:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except ImportError:
    print("no picture: matplotlib is not installed")
else:
    first = slice(0, 721)
    figure, axes = plt.subplots(figsize=(10, 5), layout="constrained")
    axes.plot(np.degrees(track["longitude"][first]), np.degrees(track["latitude"][first]), ".", markersize=2)
    axes.set(xlabel="longitude [deg]", ylabel="latitude [deg]", xlim=(-180, 180), ylim=(-90, 90))
    axes.grid(True)
    if len(sys.argv) > 1:
        figure.savefig(sys.argv[1], dpi=120)
# [plot]
