# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The program behind docs/guide/moon.md section 2: Lambert's problem, the patched conic of a direct transfer to
the Moon, and the least delta v two-impulse transfer from a low Earth orbit to a low lunar orbit solved in the circular
three-body problem. Run by ctest when the Python bindings are built:

    PYTHONPATH=build/gate/python python examples/scenario_transfer.py examples/scenario/cr3bp
"""

import math
import pathlib
import sys

from lunorbit import orbits
from lunorbit import three_body as tb
from lunorbit.universe import Universe

folder = pathlib.Path(sys.argv[1])

# [lambert]
# From 7000 km on the x axis to a point 120 degrees on, in 10 000 s about the Earth: the direct arc's velocities at its
# ends [km/s], and with revolutions=1 the low and the high path that go once round first (the time allows them).
mu = 398600.4418
r1 = [7000.0, 0.0, 0.0]
r2 = [-4500.0, 7794.2, 0.0]
for s in orbits.lambert_solutions(r1, r2, 10000.0, mu, revolutions=1):
    print(f"{s.revolutions} revolutions: v1 {s.v1.round(4)}, v2 {s.v2.round(4)} km/s")
# [lambert]

# [patched]
# The patched conic from 167 km above the Earth to a periapsis 100 km above the Moon, counter-clockwise about it: by
# default the slowest such transfer, the least delta v at the departure.
system = tb.System.of(Universe.load(folder / "universe.yaml"))
gm = {b.name: b.gm for b in system.universe.bodies}
leo, llo = 6378.0 + 167.0, 1737.4 + 100.0
guess = orbits.patched_conic(gm["Earth"], gm["Moon"], system.length, leo, llo)
print(
    f"patched conic: {guess.departure_delta_v * 1e3:.1f} + {guess.arrival_delta_v * 1e3:.1f} m/s, "
    f"{guess.time_of_flight / 86400.0:.2f} days, v_infinity {guess.v_infinity:.3f} km/s at the Moon"
)
# [patched]

# [transfer]
# The two-impulse transfer in the CR3BP from that guess: the departure's place, both burns and their directions free,
# the coast until the perilune, the circle about the Moon held by rows, the delta v's sum the objective.
transfer = tb.two_impulse_transfer(system, leo, llo, guess)
print(
    f"two impulses: {transfer.departure_delta_v * 1e3:.2f} + {transfer.arrival_delta_v * 1e3:.2f} = "
    f"{transfer.delta_v * 1e3:.2f} m/s in {transfer.time_of_flight / 86400.0:.3f} days, departing "
    f"{math.degrees(transfer.departure_place):.2f} deg from the Moon's direction ({transfer.solution.iterations} "
    f"iterations)"
)
# [transfer]
