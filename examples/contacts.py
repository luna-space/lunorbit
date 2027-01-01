# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The program behind docs/guide/flights.md, sections 7 and 8 (the interface's acceptance script A6, ADR-0036): a day
in low Earth orbit, the times it is in the Earth's shadow and in two stations' view as interval sets, the contacts in
sunlight, and the eclipses and contacts with what else they say. Run by ctest when the Python bindings are built:

    PYTHONPATH=build/gate/python python examples/contacts.py
"""

import math
import pathlib

import lunorbit as lo
from lunorbit import events
from lunorbit.orbits import KeplerianOrbit

folder = pathlib.Path(__file__).resolve().parent / "scenario" / "orbit"

uni = lo.Universe.load(folder / "universe.yaml")
orbit = KeplerianOrbit(
    center="Earth", frame="equator", semi_major_axis=6878.0, eccentricity=0.001, inclination=math.radians(97.4),
    node=math.radians(30.0), argument_of_perigee=0.0, true_anomaly=0.0,
)  # fmt: skip
t0 = lo.Epoch("2026-03-01T00:00:00 UTC")
flight = lo.propagate(uni, orbit, t0, lo.DAY, mass=150.0)

# [intervals]
# The times a condition holds are an interval set: here the Earth covers some of the Sun, and a station sees the
# spacecraft above its mask.
shadow = flight.intervals("Earth.penumbra <= 0 rad")
kiruna = flight.intervals("kiruna.above_mask >= 0 rad")
print(len(shadow), f"{shadow.total() / 3600.0:.2f} h", shadow)
print(len(kiruna), kiruna.durations().round() / 60.0)
# [intervals]
assert 14 <= len(shadow) <= 16 and 8 <= len(kiruna) <= 12 and shadow[0][0] in shadow

# [algebra]
# Sets combine: in either, in both, in one and not the other. The contacts of any station, and those in sunlight.
perth = flight.intervals("perth.above_mask >= 0 rad")
seen = kiruna | perth
sunlit = flight.span - shadow
lit = seen & sunlit
print(f"in view {seen.total() / 60.0:.1f} min in {len(seen)} passes, {lit.total() / 60.0:.1f} min of them in sunlight")
print("passes of five minutes or more in sunlight:", len(lit.lasting(5 * lo.MINUTE)))
noon = t0 + 12 * lo.HOUR
print(noon in sunlit, sunlit.contains(lo.time.grid(t0, t0 + lo.DAY, step=lo.HOUR)).sum())
# [algebra]
assert abs(sunlit.total() + shadow.total() - flight.span.total()) < 1e-6 and 0.0 < lit.total() < seen.total()
assert abs((seen - shadow).total() - lit.total()) < 1e-9 and len(seen) <= len(kiruna) + len(perth)

# [records]
# The two analyses that say more than when: each eclipse with its umbra and depth, each contact with what began and
# ended it and its highest elevation. Their times are interval sets again.
for e in events.eclipses(flight, ["Earth"])[:2]:
    entry, exit_ = e.entry.utc().text(), e.exit.utc().text()
    print(f"{entry} to {exit_}: {e.duration / 60.0:.1f} min, {e.umbra_duration / 60.0:.1f} min in the umbra")
passes = events.contacts(flight)
for c in passes[:3]:
    start, up = c.start.utc().text(), math.degrees(c.highest)
    print(f"{c.station:6} {start} for {c.duration / 60.0:.1f} min, at most {up:.1f} deg up")
print(events.intervals(passes) == seen)
# [records]
assert len(events.eclipses(flight, ["Earth"])) == len(shadow)
assert len(events.intervals(passes)) == len(seen)
