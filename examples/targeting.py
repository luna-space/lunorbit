# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The program behind docs/guide/problems.md (the interface's acceptance script A8, ADR-0036): a burn solved so that
the orbit reaches a target. A timeline with an impulse whose size is free, the apogee after it as a problem's
constraint, the solve, the burn's size read, the answer flown, and another target from the answer. Run by ctest when
the Python bindings are built:

    PYTHONPATH=build/gate/python python examples/targeting.py
"""

import pathlib

import lunorbit as lo
from lunorbit.problem import Constraint, sqp_heading
from lunorbit.trajectory import Trajectory

folder = pathlib.Path(__file__).resolve().parent / "scenario" / "orbit"

# [problem]
# A timeline whose burn has a free size, and what the burn is to reach: the radius at the apogee after it.
uni = lo.Universe.load(folder / "universe.yaml")
tra = Trajectory.load(folder / "targeting.yaml", uni)
for v in tra.variables(uni):
    print(f"{v.path}: {v.value * 1e3:g} m/s in ({v.min * 1e3:g}, {v.max * 1e3:g})")
apogee = Constraint.from_line("apogee", "Earth.radius = 7178 km @ transfer.end")
target = lo.Problem(name="apogee", constraints=[apogee])
print(target.check(uni, tra))
print(target.write())
# [problem]
assert target.check(uni, tra) == [] and [v.path for v in tra.variables(uni)] == ["timeline.kick.delta_v"]

# [solve]
# The solve finds the free values; the answer says why it stopped, what each row is there and what each value became.
solution = lo.solve(uni, tra, target)
print(solution.stop, "after", solution.iterations, "iterations; constraints met:", solution.met)
row = solution.row("constraints.apogee")
burn = solution.variable("timeline.kick.delta_v").value
print(f"{row.name}: {row.value:.6f} km, the burn {burn * 1e3:.4f} m/s")
# [solve]
assert solution.converged and solution.met and abs(row.value - 7178.0) < 1e-3 and 0.07 < burn < 0.09

# [fly]
# The answer's trajectory is a trajectory like any other: written, flown and asked. Its free values stay free.
answer = solution.trajectory
print(answer.timeline["kick"].delta_v)
flight = answer.fly(solution.universe)
kick, coast = flight.arcs["kick"], flight.arcs["transfer"]
after = coast.end.epoch - coast.start.epoch
print(f"the apogee {after / 60.0:.2f} min after the burn, {kick.start.mass - kick.end.mass:.3f} kg used")
print(flight.value(["Earth.radius @ transfer.end", "Earth.eccentricity @ transfer.end"]))
# [fly]
assert abs(flight.value("Earth.radius @ transfer.end") - 7178.0) < 1e-3 and kick.end.mass < 150.0

# [again]
# Another target from the answer: a constraint is changed by its member, and one is added by its line. The solver
# reports each iteration as it ends.
target.constraints[0].equal = 7278.0
target.constraints.append(Constraint.from_line("mass", "mass >= 144 kg @ kick.end"))
print(sqp_heading())
higher = lo.solve(solution.universe, answer, target, progress=print)
print(f"to 7278 km: {higher.variable('timeline.kick.delta_v').value * 1e3:.4f} m/s")
for row in higher.rows:
    print(row)
# [again]
assert higher.converged and higher.met and higher.variable("timeline.kick.delta_v").value > burn
