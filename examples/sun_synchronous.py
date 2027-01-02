# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The program behind docs/guide/orbits.md, section 7: orbits by their purpose. The semi-major axis of a ground track
that repeats and the sun-synchronous inclination; the orbit asked for by its repeat and its local time; two weeks of it
flown in a gravity field with the Sun and the Moon, its node's local time and its ground track. Run by ctest when the
Python bindings are built:

    PYTHONPATH=build/gate/python python examples/sun_synchronous.py
"""

import math
import pathlib

import numpy as np

import lunorbit as lo
from lunorbit import orbits

uni = lo.Universe.load(pathlib.Path(__file__).resolve().parent / "scenario" / "orbit" / "universe.yaml")
uni.dynamics["leo"].span = lo.universe.Span(start="2026-02-27T00:00:00 TDB", end="2026-03-20T00:00:00 TDB")

# [repeat]
# 227 revolutions in 15 days, each revolution's inclination the sun-synchronous one: the semi-major axis whose ground
# track closes, by J2's rates. Arrays give a table: the other repeats near 500 km.
earth = uni.bodies["Earth"]
field = {"mu": earth.gm, "j2": 1.0826e-3, "radius": earth.radius}
a = orbits.repeating_axis(227, 15, **field)
i = orbits.sun_synchronous_inclination(a, **field)
print(f"227 in 15 days: {a - earth.radius:.1f} km, {math.degrees(i):.3f} deg")
revolutions, days = [76, 106, 137, 167, 198], [5, 7, 9, 11, 13]
axes = orbits.repeating_axis(revolutions, days, **field)
tilts = orbits.sun_synchronous_inclination(axes, **field)
for n, d, height, tilt in zip(revolutions, days, axes - earth.radius, tilts):
    print(f"{n:3d} in {d:2d} days: {height:.1f} km, {math.degrees(tilt):.3f} deg")
# [repeat]
assert abs(a - earth.radius - 520.0) < 0.5 and abs(math.degrees(i) - 97.478) < 0.002
assert np.all(np.abs(axes - earth.radius - 530.0) < 60.0)

# [asked]
# The orbit to fly: that repeat, its descending node at 10:30 mean local time on the first day. Its inclination is
# from the equator the Earth's field turns about, the universe's axes `equator`.
t0 = lo.Epoch("2026-03-01T00:00:00 UTC")
orbit = orbits.sun_synchronous(uni, t0, axes="equator", repeat=(227, 15), local_time="10:30", descending=True)
print(f"a {orbit.semi_major_axis.value:.2f} km, i {math.degrees(orbit.inclination.value):.3f} deg, node",
      f"{math.degrees(orbit.node.value):.3f} deg: osculating elements at the epoch")
node = orbits.node_at(uni, t0, "10:30", axes="equator")             # the direction under which it is 10:30
print(f"10:30 is at {math.degrees(node):.3f} deg from x; the Sun's own time there is",
      f"{orbits.local_time(uni, t0, node, axes='equator', apparent=True):.3f} h")
# [asked]

# [flown]
# Two weeks in the field to degree 8 with the Sun and the Moon and no drag: the local time of each day's first
# descending node, and how far the track has moved from itself after the repeat.
del uni.dynamics["leo"].forces[-1]                                   # the last force is the drag
flight = lo.propagate(uni, orbit, t0, 15.1 * lo.DAY)
nodes = flight.crossings("Earth.latitude(itrf) = 0 deg falling")
epochs = [c.epoch for c in nodes]
longitude = flight.value("Earth.longitude(itrf)", epochs)
hours = orbits.local_time(uni, epochs, longitude, axes="itrf")
print(len(epochs), "descending nodes, from", f"{hours[0]:.4f} h to {hours[-1]:.4f} h")
miss = math.remainder(longitude[227] - longitude[0], 2.0 * math.pi) * earth.radius
print(f"after {(epochs[227] - epochs[0]) / lo.DAY:.5f} days the track is {miss:+.1f} km from itself")
# [flown]
assert np.abs(hours - 10.5).max() < 0.01 and abs(miss) < 15.0
