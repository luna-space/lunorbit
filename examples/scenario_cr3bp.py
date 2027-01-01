# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The program behind docs/guide/scenarios.md section 8: JPL's L1 Lyapunov orbit of the Earth and the Moon in the
circular restricted three-body problem, solved at its Jacobi constant, continued along its family, its monodromy matrix
and stability; then the same documents in the ephemerides. Run by ctest when the Python bindings are built:

    PYTHONPATH=build/gate/python python examples/scenario_cr3bp.py examples/scenario/cr3bp
"""

import pathlib
import sys

import numpy as np

from lunorbit import problem as pb
from lunorbit.orbits import CartesianOrbit
from lunorbit.trajectory import Adjustable, Arc, Control, EndCondition, free, Trajectory

folder = pathlib.Path(sys.argv[1])

# [solve]
# x and vy free, the half revolution perpendicular to the x axis at its end and C at its start.
s = pb.Scenario.load(folder / "scenario.yaml")
solution = s.solve(rtol=1e-13, atol=1e-13)
x = solution.variable("timeline.x_axis.orbit.x").value
vy = solution.variable("timeline.x_axis.orbit.vy").value
print(f"{solution.stop} after {solution.iterations} iterations: x {x:.6f} km, vy {vy:.12f} km/s")
# [solve]
assert solution.converged and solution.met
assert abs(x - 317983.25859279046) < 1e-3 and abs(vy - 0.2108583342892365) < 1e-10

# [family]
# Pseudo-arclength continuation: the energy row a range, so that C is read, not held; each step a linear row along the
# family's tangent, from the perpendicular row's Jacobian in the unknowns' scales.
family = pb.Problem(
    name="family",
    constraints=[
        pb.Constraint.from_line("perpendicular", "EMB.vx(earth_moon) = 0 km/s @ half.end"),
        pb.Constraint.from_line("energy", "jacobi(earth_moon) in (3, 3.2) @ half.start"),
    ],
)
paths = ["timeline.x_axis.orbit.x", "timeline.x_axis.orbit.vy"]
scales = np.array([1000.0, 0.01])
member = pb.solve(solution.universe, solution.trajectory, family, rtol=1e-13, atol=1e-13)
previous = np.array([1.0, 0.0])
for step in range(4):
    j = member.jacobian[0]  # d(vx at the end) / d(x, vy)
    tangent = np.array([-j[1] * scales[1], j[0] * scales[0]])
    tangent *= np.sign(tangent @ previous) / np.linalg.norm(tangent)
    u0 = [member.variable(p).value for p in paths]
    row = pb.LinearRow("arclength", [pb.LinearTerm(p, t / k, u) for p, t, k, u in zip(paths, tangent, scales, u0)], 0.5)
    member = pb.solve(member.universe, member.trajectory, family, rtol=1e-13, atol=1e-13, linear=[row])
    previous = tangent
    c = member.row("constraints.energy").value
    print(f"step {step + 1}: {member.iterations} iterations, x {member.variable(paths[0]).value:.3f} km, C {c:.9f}")
# [family]
assert member.met

# [monodromy]
# A whole revolution from the solved state, its six components free; its end's components in the turning axes as rows
# the start meets. The solve ends where it starts, and its Jacobian there is the monodromy matrix.
half = solution.trajectory.fly(solution.universe, rtol=1e-13, atol=1e-13, dense=False).arcs[0]
period = 2.0 * (half.end.epoch - half.start.epoch)
start = [x, 0.0, 0.0, 0.0, vy, 0.0]
names = ["x", "y", "z", "vx", "vy", "vz"]
orbit = CartesianOrbit(
    center="EMB",
    frame="earth_moon",
    **{n: free(v, scale=1000.0 if n in "xyz" else 0.01) for n, v in zip(names, start)},
)
whole = Trajectory(
    name="revolution",
    spacecraft="probe",
    timeline=[
        Control("start", half.start.epoch, 500.0, orbit),
        Arc("orbit", "lunar", EndCondition(duration=Adjustable(period))),
    ],
)
closing = pb.Problem(
    name="closing",
    constraints=[
        pb.Constraint.from_line(f"end_{n}", f"EMB.{n}(earth_moon) = {v!r} {'km' if n in 'xyz' else 'km/s'} @ orbit.end")
        for n, v in zip(names, start)
    ],
)
closed = pb.solve(solution.universe, whole, closing, rtol=1e-13, atol=1e-13)
eigenvalues = np.linalg.eigvals(closed.jacobian)
largest = max(abs(eigenvalues))
print(f"after {closed.iterations} iterations, the eigenvalues:", np.array2string(np.sort_complex(eigenvalues), precision=6))
print(f"stability index {(largest + 1.0 / largest) / 2.0:.6f}")
# [monodromy]
assert abs((largest + 1.0 / largest) / 2.0 / 939.039374736312 - 1.0) < 1e-9

# [ephemeris]
# The same trajectory and problem in section 7's universe: the Earth's and the Moon's pull from DE440s, C of the moment.
e = pb.Scenario.load(folder / "ephemeris.yaml")
moved = e.solve()
x_e = moved.variable(paths[0]).value
vy_e = moved.variable(paths[1]).value
half_e = moved.trajectory.fly(moved.universe, dense=False).arcs[0]
print(
    f"in the ephemerides: {moved.stop} after {moved.iterations} iterations, x {x_e - x:+.3f} km and vy "
    f"{1000.0 * (vy_e - vy):+.3f} m/s from the CR3BP's, half a revolution in "
    f"{(half_e.end.epoch - half_e.start.epoch) / 86400.0:.3f} days for {period / 2.0 / 86400.0:.3f}"
)
# [ephemeris]
assert moved.converged and moved.met
assert abs(x_e - x) < 1000.0 and abs(vy_e - vy) < 0.1
