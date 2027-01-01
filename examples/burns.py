# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The program behind docs/guide/flights.md, section 6 (the interface's acceptance script A7, ADR-0036): a timeline
with an impulse and a finite burn read from its file and flown, its arcs by name, the mass before and after each burn
against the rocket equation, the orbit's rise. Run by ctest when the Python bindings are built:

    PYTHONPATH=build/gate/python python examples/burns.py
"""

import math
import pathlib

import numpy as np

import lunorbit as lo
from lunorbit.trajectory import Trajectory

folder = pathlib.Path(__file__).resolve().parent / "scenario" / "orbit"
G0 = 9.80665  # m/s^2

# [fly]
# A trajectory is read with its universe, whose names it uses, and flown.
uni = lo.Universe.load(folder / "universe.yaml")
tra = Trajectory.load(folder / "burns.yaml", uni)
print(tra.check(uni), tra.timeline.names())
flight = tra.fly(uni)
print(flight)
for arc in flight.arcs:
    start, end = arc.start, arc.end
    print(f"{arc.name:6} {start.epoch.text()} to {end.epoch.text()}  {start.mass:.3f} to {end.mass:.3f} kg")
# [fly]
assert tra.check(uni) == [] and flight.arcs.names() == ["coast", "kick", "drift", "raise", "after"]

# [mass]
# The mass before and after each burn: the impulse's by the rocket equation of its thruster, the finite burn's by its
# thruster's flow over the time it is on.
kick, burn = flight.arcs["kick"], flight.arcs["raise"]
chemical, hall = (uni.spacecraft["sat"].thrusters[name] for name in ("chemical", "hall"))
print(f"kick: {kick.start.mass - kick.end.mass:.4f} kg, raise: {burn.start.mass - burn.end.mass:.4f} kg")
print(kick.start.mass * (1.0 - math.exp(-15.0 / (G0 * chemical.specific_impulse.value))))
print(1e3 * hall.thrust.value / (G0 * hall.specific_impulse.value) * burn.on_time)
# [mass]
assert abs(kick.start.mass * math.exp(-15.0 / (G0 * chemical.specific_impulse.value)) - kick.end.mass) < 1e-9
flow = 1e3 * hall.thrust.value / (G0 * hall.specific_impulse.value)
assert abs(burn.start.mass - burn.end.mass - flow * 7200.0) < 1e-9 and burn.on_time == 7200.0

# [along]
# Along the flight: the mass and the orbit's size every minute. An epoch at a burn is after it.
grid = lo.time.grid(flight.start.epoch, flight.end.epoch, step=60.0)
mass = flight.mass(grid)
a = flight.value("Earth.semi_major_axis", grid)
at = flight.mass(kick.end.epoch)
rise = a[-60:].mean() - a[:60].mean()
print(f"{mass[0]:.3f} to {mass[-1]:.3f} kg, {at:.3f} kg at the kick; the semi-major axis {rise:.1f} km larger")
# [along]
assert at == kick.end.mass and np.all(np.diff(mass) <= 0.0) and mass[-1] == flight.end.mass and 20.0 < rise < 60.0
