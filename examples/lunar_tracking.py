# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""An orbit about the Moon from the Earth's stations (docs/guide/tracking.md, "About the Moon"): ranges and range rates
of three stations where the Moon does not hide the spacecraft, the orbit found from them, and its error against the
truth."""

import math
import pathlib

import numpy as np

import lunorbit as lo
from lunorbit import od
from lunorbit.orbits import KeplerianOrbit

examples = pathlib.Path(__file__).resolve().parent

# [simulate]
# Half a day of a polar orbit 100 km above the Moon, and what three stations measure of it each minute: ranges to 2 m,
# range rates counted over the minute to 0.1 mm/s. Behind the Moon the spacecraft is not seen.
uni = lo.Universe.load(examples / "scenario" / "lunar_tracking" / "universe.yaml")
START = lo.Epoch("2026-03-01T00:00:00 UTC")
END = START + 12 * lo.HOUR
orbit = KeplerianOrbit(
    center="Moon", frame="icrf", semi_major_axis=1837.4, eccentricity=0.001, inclination=math.radians(85.0),
    node=math.radians(40.0), argument_of_perigee=0.0, true_anomaly=0.0,
)  # fmt: skip
flight = lo.propagate(uni, orbit, START, END)
tracking = od.simulate_tracking(
    flight, ["canberra", "goldstone", "madrid"], lo.time.grid(START, END, step=60.0),
    sigma={"range": 2e-3, "range_rate": 1e-7}, count=60.0, seed=5,
)  # fmt: skip
print(tracking)
# [simulate]

# [estimate]
# The first state is about the Moon's centre, a kilometre off.
first = orbit.state(uni, START) + np.array([1.0, -0.5, 0.7, 5e-4, -3e-4, 2e-4])
fit = od.estimate(uni, START, END, tracking, x0=first)
print(f"converged: {fit.converged} in {fit.iterations} iterations, {fit.measurements} measurements used, "
      f"{fit.edited} edited, rms {fit.rms:.3f}")
times = lo.time.grid(START, END, step=300.0)
apart = np.linalg.norm(fit.state(times)[:, :3] - flight.state(times)[:, :3], axis=1)
print(f"position error over the arc: {apart.max() * 1e3:.2f} m at most")
# [estimate]
assert fit.converged and apart.max() < 0.02, apart.max()
