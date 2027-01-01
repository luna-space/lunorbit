# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The program behind docs/guide/moon.md section 1: the 9:2 near-rectilinear halo orbit of the Earth and the Moon
corrected in the circular problem, its revolutions solved in the ephemerides, and its perilunes' places over the Moon in
its mean Earth / polar axis frame. Run by ctest when the Python bindings are built:

    PYTHONPATH=build/gate/python python examples/scenario_moon.py examples/scenario/moon
"""

import math
import pathlib
import sys

from lunorbit import Epoch
from lunorbit import problem as pb
from lunorbit.orbits import CartesianOrbit
from lunorbit import three_body as tb
from lunorbit.universe import Universe
from lunorbit.trajectory import Arc, ArcEvent, Control, EndCondition, Trajectory

folder = pathlib.Path(sys.argv[1])

# [nrho]
# The 9:2 southern NRHO in the circular problem: its apolune from its data sheet (JPL's units), the period held at 2/9
# of the synodic month. Then ten revolutions in the ephemerides from an apolune on 2026-01-05, four patches a revolution
# meeting each other, their epochs free.
system = tb.System.of(Universe.load(folder.parent / "cr3bp" / "universe.yaml"))
apolune = system.to_km([1.0196625817475922, 0.0, -0.18041918731575562, 0.0, -0.09805982467069076, 0.0])
orbit = tb.correct(system, apolune, period=1.480456943704473 * system.time)
universe = Universe.load(folder / "universe.yaml")
nrho = tb.to_ephemeris(orbit, universe, "ephemeris", Epoch("2026-01-05T00:00:00 TDB"), 10, free_epochs=True)
gap = nrho.gaps[:, 0].max()
print(f"{nrho.solution.stop} after {nrho.solution.iterations} iterations, the largest gap {gap:.1e} km")
for perilune in nrho.perilunes[:3]:
    print(f"perilune {str(perilune.epoch)[:19]}: {perilune.radius:.1f} km from the Moon's centre")
# [nrho]
assert nrho.solution.met and len(nrho.perilunes) == 10
assert all(3000.0 < a.radius < 3700.0 for a in nrho.perilunes)

# [frames]
# Each perilune's place over the Moon, in its mean Earth / polar axis frame: an arc from the patch before it (its state
# as solved, fixed) until the radial velocity rises through zero, and ranged rows that read the latitude, the longitude
# and the height. Nothing is free: the solve flies and reads.
place = pb.Problem(
    name="place",
    constraints=[
        pb.Constraint.from_line("latitude", "Moon.latitude(moon_me) in (-90 deg, 90 deg) @ down.end"),
        pb.Constraint.from_line("longitude", "Moon.longitude(moon_me) in (-180 deg, 180 deg) @ down.end"),
        pb.Constraint.from_line("height", "Moon.height(moon_me) in (0 km, 10000 km) @ down.end"),
    ],
)
until = ArcEvent.from_line("Moon.radial_velocity = 0 km/s rising")
for k in range(1, 12, 4):  # the patch before each of the first three perilunes
    components = dict(zip(("x", "y", "z", "vx", "vy", "vz"), nrho.states[k]))
    orbit = CartesianOrbit(center="EMB", frame="earth_moon", **components)
    start = Control("patch", nrho.epochs[k], 1000.0, orbit)
    down = Arc("down", "ephemeris", EndCondition(event=until))
    read = pb.solve(universe, Trajectory(name="down", spacecraft="probe", timeline=[start, down]), place)
    latitude, longitude, height = (r.value for r in read.rows)  # rad, rad, km
    print(f"over {math.degrees(latitude):.2f} deg N, {math.degrees(longitude):.2f} deg E at {height:.1f} km")
# [frames]
assert read.met and 80.0 < math.degrees(latitude) < 90.0 and 1000.0 < height < 2000.0
