# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The program behind docs/guide/flights.md, section 9 (the interface's acceptance script A5, ADR-0036): a flight's
partials by name. The state transition matrix of an orbit; the end against a parameter of the dynamics, the start's
epoch and the mass; a function's and the state's along the flight; on a timeline, against the burns' values. Each is
checked against a second flight. Run by ctest when the Python bindings are built:

    PYTHONPATH=build/gate/python python examples/partials.py
"""

import math
import pathlib

import numpy as np

import lunorbit as lo
from lunorbit.orbits import CartesianOrbit, KeplerianOrbit
from lunorbit.trajectory import Trajectory

folder = pathlib.Path(__file__).resolve().parent / "scenario" / "orbit"

uni = lo.Universe.load(folder / "universe.yaml")
orbit = KeplerianOrbit(
    center="Earth", frame="equator", semi_major_axis=6878.0, eccentricity=0.001, inclination=math.radians(97.4),
    node=math.radians(30.0), argument_of_perigee=0.0, true_anomaly=0.0,
)  # fmt: skip
t0 = lo.Epoch("2026-03-01T00:00:00 UTC")
flight = lo.propagate(uni, orbit, t0, 6 * lo.HOUR, mass=150.0)

# [stm]
# The partials of what a flight holds against what it was flown from, each side by its name: the end's state against
# the start's is the state transition matrix.
phi = flight.partials("end", to="start")
print(phi.shape, f"determinant {np.linalg.det(phi):.6f}")
# A start 10 m further along x: where the flight then ends, to first order.
moved = phi @ [0.01, 0.0, 0.0, 0.0, 0.0, 0.0]
print(f"the end moves by {np.linalg.norm(moved[:3]):.3f} km")
# [stm]
x0 = flight.start.x + [0.01, 0.0, 0.0, 0.0, 0.0, 0.0]
start = CartesianOrbit(center="Earth", frame="icrf", **dict(zip(("x", "y", "z", "vx", "vy", "vz"), x0, strict=True)))
again = lo.propagate(uni, start, t0, 6 * lo.HOUR, mass=150.0)
assert phi.shape == (6, 6) and abs(np.linalg.det(phi) - 1.0) < 1e-4
assert np.linalg.norm(again.end.x[:3] - flight.end.x[:3] - moved[:3]) < 1e-3 * np.linalg.norm(moved[:3])

# [parameter]
# Against a parameter of the dynamics, the start's epoch and its mass: a column each, in the order asked.
by = flight.partials("end", to=["Cd", "start.epoch", "start.mass"])
print(by.shape)
print(f"a Cd of 2.3 for 2.2: the end {1e3 * 0.1 * np.linalg.norm(by[:3, 0]):.1f} m away")
print(f"a start a second later: the end {np.linalg.norm(by[:3, 1]):.3f} km away")
# [parameter]
thicker = uni.copy()
thicker.dynamics["leo"].parameters[0].value = 2.3
other = lo.propagate(thicker, orbit, t0, 6 * lo.HOUR, mass=150.0)
assert by.shape == (6, 3)
assert np.linalg.norm(other.end.x[:3] - flight.end.x[:3] - 0.1 * by[:3, 0]) < 1e-3 * 0.1 * np.linalg.norm(by[:3, 0])
# The drag is over the mass: a heavier spacecraft is moved less.
assert np.allclose(by[:, 2], -2.2 / 150.0 * by[:, 0], rtol=1e-5, atol=1e-12)

# [functions]
# The partials of a function at a point of the trajectory, and of the state at epochs along the flight.
size = flight.partials("Earth.semi_major_axis @ orbit.end", to=["start", "Cd"])
grid = lo.time.grid(t0, t0 + 6 * lo.HOUR, step=600.0)
along = flight.partials(grid, to="Cd")  # an epoch, a component, a column
print(size.shape, along.shape)
print(f"in six hours the orbit is {-1e3 * size[0, 6]:.2f} m smaller for each unit of Cd")
print(f"and the spacecraft {np.linalg.norm(along[-1, :3, 0]):.3f} km further along")
# [functions]
assert size.shape == (1, 7) and along.shape == (37, 6, 1) and size[0, 6] < 0.0
assert np.allclose(along[-1, :, 0], by[:, 0], rtol=0, atol=1e-9) and not along[0].any()

# [timeline]
# On a timeline every control point and every value of the documents has a name, free or fixed there: what the
# burns' sizes do to the last orbit and to the mass left.
tra = Trajectory.load(folder / "burns.yaml", uni)
burns = tra.fly(uni)
to = ["timeline.kick.delta_v", "timeline.raise.end", "spacecraft.sat.thrusters.hall.thrust"]
last = burns.partials(["Earth.semi_major_axis @ after.end", "mass @ after.end"], to=to)
print(last.shape)
metres, grams = 1e3 * last[0], -1e3 * last[1]
print(f"1 m/s more at the kick: the orbit {1e-3 * metres[0]:.0f} m larger for {1e-3 * grams[0]:.1f} g")
print(f"a minute more under the Hall thruster: {60.0 * metres[1]:.1f} m larger for {60.0 * grams[1]:.2f} g")
# [timeline]
more = tra.copy()
more.timeline["kick"].delta_v = 0.016
larger = more.fly(uni).value(["Earth.semi_major_axis @ after.end", "mass @ after.end"])
nominal = burns.value(["Earth.semi_major_axis @ after.end", "mass @ after.end"])
assert last.shape == (2, 3)
assert np.allclose(larger - nominal, 1e-3 * last[:, 0], rtol=2e-2)
