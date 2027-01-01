# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The program behind docs/guide/scenarios.md: a scenario read from its files, its free values, the solve, the answer
written back in the units as read, and a problem changed in code. Run by ctest when the Python bindings are built:

    PYTHONPATH=build/gate/python python examples/scenario.py examples/scenario/scenario.yaml
"""

import math
import sys

from lunorbit import problem as pb

path = sys.argv[1]

# [load]
# The scenario and its three documents, read and checked together; each free value is an unknown of the solve.
s = pb.Scenario.load(path)
for v in s.variables():
    print(f"{v.path}: {v.value:.6g} in ({v.min:.6g}, {v.max:.6g}), scale {v.scale:.6g}")
# [load]

# [solve]
# The solve, with a line per iteration; then why it stopped and each row at the answer.
solution = s.solve(progress=lambda i: print(f"  iteration {i.iteration}: infeasibility {i.infeasibility:.2e}"))
print(solution.stop, "after", solution.iterations, "iterations; constraints met:", solution.met)
for row in solution.rows:
    print(f"{row.name}: {row.value:.9g} (violation {row.violation:.2g})")
# [solve]
assert solution.converged and solution.met
seen = solution.row("constraints.seen")
assert seen.value > -1e-6

# [write]
# The answer as a scenario document, its values in the units they were read in.
print(solution.scenario.write())
# [write]

# [code]
# A problem changed in code: a higher target, by the constraint's member, and a constraint added by its line.
p = s.problem
p.constraints[1].equal = 7040.0
p.constraints.append(pb.Constraint.from_line("mass", "mass >= 498 kg @ kick.end"))
higher = pb.solve(s.universe, s.trajectory, p)
print(f"to 7040 km: {higher.variable('timeline.kick.delta_v').value * 1e3:.3f} m/s, {higher.row('constraints.mass').value:.3f} kg")
# [code]
assert higher.converged and higher.met
assert abs(higher.row("constraints.raised").value - 7040.0) < 1e-3
