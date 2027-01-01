# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The invariant manifolds of two orbits of the Earth-Moon three-body problem: how close to the Earth the trajectories
that come to a halo orbit for free pass, and a transfer from an orbit about L1 to one about L2 without a burn, written
as scenario files to review, then solved. The program behind docs/guide/scenarios.md section 8, "Ways in and out without
a burn".

    PYTHONPATH=build/gate/python python examples/scenario_manifolds.py            # writes into ./manifolds_out
    PYTHONPATH=build/gate/python python examples/scenario_manifolds.py --out DIR

The `# %%` lines make each step a cell: VS Code and Jupyter run them one by one, as a notebook. Run by ctest when the
Python bindings are built.
"""

# %% The folders
import argparse
import pathlib

import numpy as np

from lunorbit import manifolds, three_body
from lunorbit import problem as pb
from lunorbit.universe import Universe

parser = argparse.ArgumentParser(description="Invariant manifolds of the Earth-Moon three-body problem.")
parser.add_argument("--out", type=pathlib.Path, default=pathlib.Path("manifolds_out"), help="where the files go")
out = parser.parse_known_args()[0].out  # in a notebook the arguments are the kernel's
out.mkdir(parents=True, exist_ok=True)
universe_file = pathlib.Path(__file__).resolve().parent / "scenario" / "cr3bp" / "universe.yaml"
day = 86400.0

# %% 1. The trajectories that come to a halo orbit for free
# [stable]
# The stable manifold of a southern halo orbit about L1: trajectories that end on the orbit without a burn, 200 places
# along it, both sides, flown back for 40 days or to a body's surface.
system = three_body.System.of(Universe.load(universe_file))
halo = three_body.correct(system, three_body.seed(system, "halo", 1, "southern", jacobi=3.1), jacobi=3.1)
surfaces = {"Earth": 6378.137, "Moon": 1737.4}  # km; this universe's bodies have no radius of their own
stable = manifolds.manifold(halo, "stable", strands=200, duration=40.0 * day, radii=surfaces)
from_moon = sum(strand.end == "Moon" for strand in stable.strands)
print(f"multiplier {stable.multiplier:.6f}; {from_moon} of {len(stable.strands)} come from the Moon's surface")
# [stable]
assert len(stable.strands) == 400 and 0.0 < stable.multiplier < 1.0 and from_moon > 0

# %% 2. Where they pass the Earth
# [perigees]
# Their perigees and apogees, the last three before the orbit: where the distance from the Earth stops changing.
earth = np.array([-system.mu * system.length, 0.0, 0.0])
lowest = None
for crossing in (1, 2, 3):
    apsides = stable.section("Earth.radial_velocity = 0 km/s", crossing=crossing)
    distance = np.linalg.norm(apsides.states[:, :3] - earth, axis=1)
    k = int(np.argmin(distance))
    if lowest is None or distance[k] < lowest[0]:
        lowest = distance[k], apsides.time[k], stable.strands[apsides.strand[k]]
    manifolds.write_section(apsides, out / f"apsides_{crossing}.csv")
distance, time, strand = lowest
print(f"the lowest perigee: {distance:.0f} km from the Earth, {-time / day:.2f} days before the halo orbit")
(out / "lowest_perigee.yaml").write_text(strand.trajectory.write(), encoding="utf-8")
# [perigees]
assert 80000.0 < distance < 100000.0

# %% 3. From an orbit about L1 to one about L2
# [connection]
# Two Lyapunov orbits of the same Jacobi constant. What leaves the first for free and what comes to the second for free
# meet at the Moon's x in the same state: each such place is a transfer without a burn.
energy = 3.13
one, two = (
    three_body.correct(system, three_body.seed(system, "lyapunov", point, jacobi=energy), jacobi=energy)
    for point in (1, 2)
)
leaving = manifolds.manifold(one, "unstable", strands=100, duration=40.0 * day, radii=surfaces)
arriving = manifolds.manifold(two, "stable", strands=100, duration=40.0 * day, radii=surfaces)
found = manifolds.connections(leaving, arriving)
for c in found:
    print(f"{c.time / day:.3f} days: leaves at phase {c.departure.phase:.4f}, arrives at {c.arrival.phase:.4f}; "
          f"the halves miss by {1e3 * c.position_gap:.1g} m and {1e6 * c.velocity_gap:.1g} mm/s")  # fmt: skip
draft = found[0].draft()
path = draft.write(out / "connection", universe_file)
# [connection]
assert len(found) >= 1 and all(c.velocity_gap < 1e-8 for c in found)

# %% 4. The files read back and solved
# [solve]
# The scenario as it is in the files now: the two ends held, the rest free.
solution = pb.Scenario.load(path).solve(rtol=1e-13, atol=1e-13)
print(f"{path}: {solution.stop} after {solution.iterations} iterations")
# [solve]
assert solution.met

# %% 5. A picture, where matplotlib is installed
try:
    import matplotlib.pyplot as plt
except ImportError:
    print("no picture: matplotlib is not installed")
else:

    def around(orbit):
        """An orbit symmetric about the x-z plane, half of it flown, in the turning axes about the Earth [1000 km]."""
        flight = orbit.trajectory.fly(system.universe, rtol=1e-12, atol=1e-12)
        begin, end = flight.arcs[0].start.epoch, flight.arcs[-1].end.epoch
        epochs = [begin + (end - begin) * float(s) for s in np.linspace(0.0, 1.0, 500)]
        functions = {c: f"Earth.{c}({system.axes})" for c in "xy"}
        values = flight.value(functions, epochs)
        half = np.column_stack([values["x"], values["y"]]) / 1e3
        return np.vstack([half, half[::-1] * [1.0, -1.0]])

    figure, (wide, near) = plt.subplots(1, 2, figsize=(14, 7), layout="constrained")
    for s in stable.strands[::4]:
        x, y = (s.states(1000)[1][:, :2] - earth[:2]).T / 1e3
        wide.plot(x, y, color="#2a78d6", linewidth=0.5, alpha=0.35)
    x, y = (strand.states(2000)[1][:, :2] - earth[:2]).T / 1e3
    wide.plot(x, y, color="#eb6834", linewidth=2, label="the strand with the lowest perigee")
    wide.plot([], [], color="#2a78d6", label="strands that come to the halo orbit")
    wide.plot(*around(halo).T, color="0.1", linewidth=2, label="halo orbit about L1")
    wide.plot(0.0, 0.0, "o", color="0.1")
    wide.annotate("Earth", (0.0, 0.0), textcoords="offset points", xytext=(8, 6), color="0.3")
    out_of, into = (found[0].departure, "#2a78d6", "leaves L1's orbit"), (found[0].arrival, "#eb6834", "comes to L2's")
    for half, color, name in (out_of, into):
        x, y = (half.states(3000)[1][:, :2] - earth[:2]).T / 1e3
        near.plot(x, y, color=color, linewidth=2, label=f"{name}: {abs(half.time) / day:.1f} days")
    for k, orbit in enumerate((one, two)):
        near.plot(*around(orbit).T, color="0.1", linewidth=2, label=None if k else "Lyapunov orbits about L1 and L2")
    moon = system.length / 1e3
    for axes, title in ((wide, f"Stable manifold of a halo orbit, C {halo.jacobi:.2f}"),
                        (near, f"A transfer without a burn, C {energy:.2f}")):  # fmt: skip
        axes.plot(moon, 0.0, "o", color="0.5", markersize=4)
        axes.annotate("Moon", (moon, 0.0), textcoords="offset points", xytext=(6, 6), color="0.3")
        axes.set(title=title, xlabel="x from the Earth, towards the Moon [1000 km]", ylabel="y [1000 km]",
                 aspect="equal")  # fmt: skip
        axes.grid(color="0.92")
        axes.legend(loc="upper center", bbox_to_anchor=(0.5, -0.1), frameon=False)
    figure.savefig(out / "manifolds.png", dpi=150)
    print(f"{out / 'manifolds.png'} written")
