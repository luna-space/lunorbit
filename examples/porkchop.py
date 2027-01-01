# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The program behind docs/guide/orbits.md, sections 5 and 6 (the interface's acceptance script A9, ADR-0036):
Lambert's problem between two positions, one solution, every solution and many problems at once; the transfers from
the Earth to Mars over a grid of departures and arrivals, their least departure energy, and the table plotted. Run
by ctest when the Python bindings are built:

    PYTHONPATH=build/gate/python python examples/porkchop.py [porkchop.png]
"""

import pathlib
import sys

import numpy as np

import lunorbit as lo
from lunorbit import orbits

uni = lo.Universe.load(pathlib.Path(__file__).resolve().parent / "scenario" / "porkchop" / "universe.yaml")

# [lambert]
# Lambert's problem: the conic about a body from one position to another in a given time.
sun = uni.bodies["Sun"].gm
leave, arrive = lo.Epoch("2026-11-01T00:00:00 UTC"), lo.Epoch("2027-09-01T00:00:00 UTC")
earth = uni.state("Earth", leave, center="Sun")                      # x, y, z, vx, vy, vz in ICRF
mars = uni.state("Mars", arrive, center="Sun")
v1, v2 = orbits.lambert(earth[:3], mars[:3], arrive - leave, sun)
away, there = np.linalg.norm(v1 - earth[3:]), np.linalg.norm(v2 - mars[3:])
print(f"leaving the Earth at {away:.3f} km/s, reaching Mars at {there:.3f}")
# Given three times as long, the transfers that go once around the Sun on the way too: a low and a high path.
for s in orbits.lambert_solutions(earth[:3], mars[:3], 3.0 * (arrive - leave), sun, revolutions=1):
    print(s.revolutions, "low" if s.low_path else "high", f"{np.linalg.norm(s.v1 - earth[3:]):.3f} km/s")
# Many problems at once are rows: a position each, or one for all, and as many times.
days = np.arange(200.0, 400.0, 10.0)
v1s, v2s = orbits.lambert(earth[:3], mars[:3], days * lo.DAY, sun)
# [lambert]
assert 2.5 < np.linalg.norm(v1 - earth[3:]) < 4.5 and 2.0 < np.linalg.norm(v2 - mars[3:]) < 4.5
assert len(orbits.lambert_solutions(earth[:3], mars[:3], 3.0 * (arrive - leave), sun, revolutions=1)) == 3
assert v1s.shape == (20, 3) and np.array_equal(v1s[3], orbits.lambert(earth[:3], mars[:3], 230.0 * lo.DAY, sun)[0])

# [porkchop]
# The transfers from the Earth to Mars over departures and arrivals: a row a departure, a column an arrival.
departures = lo.time.grid(lo.Epoch("2026-08-01T00:00:00 UTC"), lo.Epoch("2027-02-01T00:00:00 UTC"), step=2 * lo.DAY)
arrivals = lo.time.grid(lo.Epoch("2027-03-01T00:00:00 UTC"), lo.Epoch("2028-01-01T00:00:00 UTC"), step=2 * lo.DAY)
table = orbits.porkchop(uni, "Earth", "Mars", departures, arrivals, threads=4)
i, j = table.best("c3")
print(f"{table.c3.shape[0]} departures by {table.c3.shape[1]} arrivals; the least C3 {table.c3[i, j]:.2f} km^2/s^2:")
print(f"leaving {departures[i]}, arriving {arrivals[j]} after {table.time_of_flight[i, j] / lo.DAY:.0f} days "
      f"at {table.v_infinity[i, j]:.2f} km/s")
# [porkchop]
assert table.c3.shape == (len(departures), len(arrivals)) == (93, 154) and not np.isnan(table.c3).any()
assert 8.0 < table.c3[i, j] < 12.0 and 0 < i < 92 and 0 < j < 153
single = orbits.lambert(
    uni.state("Earth", departures[i], center="Sun")[:3], uni.state("Mars", arrivals[j], center="Sun")[:3],
    table.time_of_flight[i, j], sun)  # fmt: skip
assert np.array_equal(single[0] - uni.state("Earth", departures[i], center="Sun")[3:], table.v_departure[i, j])

# [plot]
# The table as the usual picture, where matplotlib is installed: C3's contours, the days of flight across them.
try:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except ImportError:
    print("no picture: matplotlib is not installed")
else:
    left = [(t - departures[0]) / lo.DAY for t in departures]
    up = [(t - departures[0]) / lo.DAY for t in arrivals]
    figure, axes = plt.subplots(figsize=(8, 7), layout="constrained")
    energy = axes.contour(left, up, table.c3.T, levels=[9, 10, 12, 15, 20, 30, 50], cmap="viridis")
    axes.clabel(energy, fmt="%g")
    days_of_flight = table.time_of_flight.T / lo.DAY
    flight = axes.contour(left, up, days_of_flight, levels=range(150, 451, 50), colors="grey", linewidths=0.6)
    axes.clabel(flight, fmt="%g d")
    axes.plot(left[i], up[j], "k+", markersize=12)
    axes.set(xlabel=f"departure [days from {departures[0]}]", ylabel="arrival [days from the same]",
             title="Earth to Mars: C3 [km^2/s^2]")
    if len(sys.argv) > 1:
        figure.savefig(sys.argv[1], dpi=120)
# [plot]
