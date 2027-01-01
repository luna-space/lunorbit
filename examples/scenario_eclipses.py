# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The program behind docs/guide/scenarios.md section 11: a low lunar orbit's eclipses on the day of the total lunar
eclipse of 2026-03-03, its beta angle, the Earth's elevation seen from a station near the Moon's south pole and a
station's contacts with it. Run by ctest when the Python bindings are built:

    PYTHONPATH=build/gate/python python examples/scenario_eclipses.py examples/scenario/moon
"""

import math
import pathlib
import sys

import numpy as np

from lunorbit import events
from lunorbit.universe import Universe
from lunorbit.trajectory import Trajectory

folder = pathlib.Path(sys.argv[1])

# [eclipses]
# The day flown, then each body's eclipses along it: the penumbra's and the umbra's
# contacts, the time between them and the depth.
universe = Universe.load(folder / "universe.yaml")
trajectory = Trajectory.load(folder / "llo.yaml", universe)
flight = trajectory.fly(universe)
found = events.eclipses(flight)
moon = [e for e in found if e.body == "Moon"]
earth = max((e for e in found if e.body == "Earth"), key=lambda e: e.duration)
print(
    f"{len(moon)} eclipses by the Moon, the longest {max(e.duration for e in moon) / 60.0:.1f} min; "
    f"the Earth's {earth.duration / 3600.0:.2f} h, {earth.umbra_duration / 3600.0:.2f} h of it total"
)
# [eclipses]
assert len(moon) >= 12 and earth.total and 3.0 < earth.duration / 3600.0 < 6.0

# [geometry]
# Any point function along the flight: the beta angle about the Moon and the Earth's elevation from the station near
# the south pole, every hour.
start = flight.arcs[0].start.epoch
hours = [start + 3600.0 * k for k in range(24)]
values = flight.value({"beta": "Moon.beta", "earth": "south.elevation(Earth)"}, hours)
beta, earth = np.degrees(values["beta"]), np.degrees(values["earth"])
print(
    f"beta {beta.min():.2f} to {beta.max():.2f} deg; the Earth {earth.min():.2f} to {earth.max():.2f} deg above the "
    "south station's horizon"
)
# [geometry]
assert abs(beta).max() < 20.0 and abs(earth).max() < 10.0

# [contacts]
# When Canberra sees the spacecraft: above the station's mask of 10 deg, the Moon not in the way.
seen = events.contacts(flight, ["canberra"])
for c in seen:
    print(
        f"{str(c.start)[11:16]} to {str(c.end)[11:16]} TDB, {c.duration / 60.0:.0f} min, from the {c.starts_at} to the "
        f"{c.ends_at}, at most {math.degrees(c.highest):.0f} deg up"
    )
# [contacts]
assert 5 <= len(seen) <= 7 and seen[0].starts_at == "mask" and all(c.ends_at == "Moon" for c in seen[:-1])

# [intervals]
# The times a condition holds are an interval set, and sets combine: in full sunlight, in Canberra's view, in both.
sunlit = flight.span - flight.intervals("Moon.penumbra <= 0 rad") - flight.intervals("Earth.penumbra <= 0 rad")
in_view = events.intervals(seen)
both = in_view & sunlit
print(
    f"in full sunlight {sunlit.total() / 3600.0:.2f} h of {flight.span.total() / 3600.0:.0f}; in Canberra's view "
    f"{in_view.total() / 60.0:.0f} min, {both.total() / 60.0:.0f} of them in sunlight, at most "
    f"{both.durations().max() / 60.0:.0f} min at a time"
)
# [intervals]
assert 0.0 < both.total() <= in_view.total() < sunlit.total()
