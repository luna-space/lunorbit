# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The program behind docs/guide/three-body.md section 1: a symmetric orbit in the Earth and the Moon's turning axes,
the half revolution's end found by its event and its start's speed by the solve. Run by ctest when the Python bindings
are built:

    PYTHONPATH=build/gate/python python examples/scenario_earth_moon.py examples/scenario/earth_moon/scenario.yaml
"""

import sys

from lunorbit import problem as pb
from lunorbit.trajectory import ArcEvent

path = sys.argv[1]

# [solve]
# The speed along y that crosses the x axis again at a right angle; the event's epoch moves with it.
s = pb.Scenario.load(path)
solution = s.solve()
vy = solution.variable("timeline.x_axis.orbit.vy").value
half = solution.scenario.trajectory.fly(solution.scenario.universe, dense=False).arcs[0]
print(f"{solution.stop} after {solution.iterations} iterations: vy {vy:.9f} km/s")
print(f"half a revolution in {(half.end.epoch - half.start.epoch) / 3600.0:.4f} h")
# [solve]
assert solution.converged and solution.met
assert 2.2 < vy < 2.4

# [event]
# The event in code: the line, or its parts by keyword (the value in the function's unit, km).
event = ArcEvent("EMB.y(earth_moon) = 0 km falling")
assert event == ArcEvent("function", function="y", body="EMB", axes="earth_moon", value=0.0, direction="falling")
print(event.line(), "|", event.function, event.body, event.axes, event.value, event.direction)
# [event]
