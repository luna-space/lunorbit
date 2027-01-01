# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The program behind docs/guide/universe.md (the interface's acceptance script A2, ADR-0036): a universe from its
file, its entries by name, a body about another at one epoch and at a thousand, a station as a point, the axes'
rotations and transforms, the document changed and written again. Run by ctest when the Python bindings are built:

    PYTHONPATH=build/gate/python python examples/universe.py
"""

import math
import pathlib
import tempfile

import numpy as np

import lunorbit as lo

folder = pathlib.Path(__file__).resolve().parent / "scenario" / "moon"

# [load]
# A universe is read from its file: the bodies, the axes, the stations, the dynamics and the data files behind them.
uni = lo.Universe.load(folder / "universe.yaml")
print(uni.name, uni.bodies.names(), uni.axes.names(), uni.stations.names())
moon = uni.bodies["Moon"]                       # an entry by its name
print(moon.naif_id, moon.gm, moon.shape.equatorial_radius, "Mars" in uni.bodies)
# [load]
assert moon.naif_id == 301 and abs(moon.gm - 4902.8) < 1e-2 and "Mars" not in uni.bodies

# [state]
# The Moon about the Earth in ICRF: [x, y, z, vx, vy, vz] in km and km/s.
t = lo.Epoch("2026-03-01T12:00:00 UTC")
x = uni.state("Moon", t, center="Earth")
print(x, np.linalg.norm(x[:3]))
# Along other axes: the ones that turn with the Earth and the Moon, where the Moon stays on +x.
print(uni.state("Moon", t, center="Earth", axes="earth_moon"))
# [state]
turning = uni.state("Moon", t, center="Earth", axes="earth_moon")
assert x.shape == (6,) and 3.5e5 < turning[0] < 4.1e5 and np.abs(turning[1:3]).max() < 1e-9

# [many]
# A thousand epochs in one call are a thousand rows. The universe keeps the files it read: no call reads them again.
month = lo.time.grid(t, t + 27.5 * lo.DAY, count=1000)
rows = uni.state("Moon", month, center="Earth")
distance = np.linalg.norm(rows[:, :3], axis=1)
print(rows.shape, f"{distance.min():.0f} to {distance.max():.0f} km")
print("perigee:", month[int(distance.argmin())].utc().text(0))
# [many]
assert rows.shape == (1000, 6) and 3.56e5 < distance.min() < 3.71e5 and 4.04e5 < distance.max() < 4.07e5
assert np.array_equal(rows[0], x)

# [station]
# A station is a point as a body is. The Earth from the Moon's south pole, along the Moon's mean Earth axes: its
# height above the horizon over the month, by the place's own vertical.
earth = uni.state("Earth", month, center="south", axes="moon_me")[:, :3]
up = uni.state("south", t, center="Moon", axes="moon_me")[:3]
elevation = np.degrees(np.arcsin(earth @ up / (np.linalg.norm(earth, axis=1) * np.linalg.norm(up))))
print(f"the Earth from the south pole: {elevation.min():.2f} to {elevation.max():.2f} deg")
# Canberra's antenna from there, in km.
print(np.linalg.norm(uni.state("canberra", t, center="south")[:3]))
# [station]
assert -8.0 < elevation.min() < 0.0 < elevation.max() < 8.0
assert np.array_equal(uni.state("south", month, center="Moon", axes="moon_me")[:, 3:], np.zeros((1000, 3)))

# [rotation]
# From one set of axes into another: R takes a vector's components, v_target = R v_source.
r = uni.rotation("icrf", "moon_me", t)
pole = r[2]                                     # the Moon's pole in ICRF: the axes' z is R's third row
print(f"the Moon's pole is {np.degrees(np.arccos(pole[2])):.2f} deg from ICRF's z")
# The 6 x 6 transform takes a state with its velocity, which is then the one relative to the target axes.
transform = uni.transform("moon_me", "earth_moon", t)
in_me = uni.state("Earth", t, center="Moon", axes="moon_me")
print(transform @ in_me)                        # uni.state("Earth", t, center="Moon", axes="earth_moon")
print(uni.rotation("icrf", "moon_me", month).shape, uni.transform("icrf", "moon_me", month).shape)
# [rotation]
assert 21.5 < np.degrees(np.arccos(pole[2])) < 25.5
assert np.allclose(transform @ in_me, uni.state("Earth", t, center="Moon", axes="earth_moon"), rtol=0, atol=1e-9)
assert np.array_equal(transform[:3, :3], uni.rotation("moon_me", "earth_moon", t))
assert uni.rotation("icrf", "moon_me", month).shape == (1000, 3, 3)

# [write]
# The universe is its document: built or changed in Python, written, read back. ESA's antenna at Malargüe added.
mine = uni.copy()
mine.name = "moon-with-malargue"
mine.stations.append(
    lo.universe.Station(
        name="malargue", body="Earth", axes="earth_fixed",
        latitude=math.radians(-35.776), longitude=math.radians(-69.398), height=1.55, mask=math.radians(10.0),
    )
)
text = mine.write()
print(text[text.index("  - name: malargue"):])
with tempfile.TemporaryDirectory() as out:
    mine.save(pathlib.Path(out) / "universe.yaml")
    again = lo.Universe.load(pathlib.Path(out) / "universe.yaml")
print(lo.Universe.read(text) == mine, np.linalg.norm(again.state("malargue", t, center="canberra")[:3]))
# [write]
assert lo.Universe.read(text) == mine and "malargue" in again.stations
assert 9.0e3 < np.linalg.norm(again.state("malargue", t, center="canberra")[:3]) < 1.1e4

# [errors]
# A name the universe does not have is answered with the ones it has.
for ask in (lambda: uni.bodies["Mon"], lambda: uni.state("Moon", t, center="Erath"), lambda: uni.rotation("icrf", "me", t)):
    try:
        ask()
    except (KeyError, lo.Error) as error:
        print(type(error).__name__, error)
# [errors]
