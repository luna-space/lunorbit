# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Periodic orbits of the Earth-Moon three-body problem, of any family: a guess from JPL's catalogue written as scenario
files to review, then solved; the family followed from it; another family in one call. The program behind
docs/guide/scenarios.md section 8, "Orbits of every family".

    PYTHONPATH=build/gate/python python examples/scenario_periodic_orbits.py            # writes into ./orbits_out
    PYTHONPATH=build/gate/python python examples/scenario_periodic_orbits.py --out DIR

The `# %%` lines make each step a cell: VS Code and Jupyter run them one by one, as a notebook. Run by ctest when the
Python bindings are built.
"""

# %% The folders
import argparse
import pathlib

import numpy as np

from lunorbit import problem as pb
from lunorbit import three_body
from lunorbit.universe import Universe

parser = argparse.ArgumentParser(description="Periodic orbits of the Earth-Moon three-body problem.")
parser.add_argument("--out", type=pathlib.Path, default=pathlib.Path("orbits_out"), help="where the files go")
out = parser.parse_known_args()[0].out  # in a notebook the arguments are the kernel's
universe_file = pathlib.Path(__file__).resolve().parent / "scenario" / "cr3bp" / "universe.yaml"
day = 86400.0

# %% 1. A guess, written as files
# [guess]
# The families JPL's catalogue has for the Earth and the Moon; then the vertical orbit about L1 whose period is 22 days:
# the catalogue's member nearest to it is the guess, written as files to read and to change before the solve.
system = three_body.System.of(Universe.load(universe_file))
print(", ".join(family.name for family in three_body.catalogue().families))
guess = three_body.seed(system, "vertical", 1, period=22.0 * day)
draft = three_body.orbit_draft(system, guess, period=22.0 * day)
path = draft.write(out / "vertical", universe_file)
print(f"{path}: from JPL's orbit of {guess.period / day:.3f} days")
# [guess]

# %% 2. The files read back and solved
# [solve]
# The scenario as it is in the files now, with whatever was changed in them. three_body.correct( system, guess,
# period=22.0 * day ) is the same without the files.
solution = pb.Scenario.load(path).solve(rtol=1e-13, atol=1e-13)
orbit = three_body.periodic_orbit(system, solution)
stability = three_body.stability(orbit)
print(f"{solution.stop} after {solution.iterations} iterations: {orbit.period / day:.6f} days, C {orbit.jacobi:.9f}")
print(f"{orbit.nearest:.0f} to {orbit.farthest:.0f} km from the Moon, stability index {stability.index:.3f}")
# [solve]
assert solution.met and abs(orbit.period / day - 22.0) < 1e-9
assert abs(orbit.period / three_body.correct(system, guess, period=22.0 * day).period - 1.0) < 1e-12

# %% 3. The family
# [family]
# The family followed from the orbit, to the 24-day ones: each member's period, C and stability, and where an index
# crosses 1 or -1, which is where another family branches off. The members go into a CSV file.
family = three_body.continue_family(
    orbit, 60, jacobi_direction=-1.0, bounds={"period": (None, 24.0 * day)}, stability=True
)
for member, s in list(zip(family.members, family.stabilities))[::4]:
    print(f"{member.period / day:7.3f} days  C {member.jacobi:.6f}  index {s.index:8.3f}")
for event in family.events:
    print(f"{event.kind} at {event.orbit.period / day:.3f} days, C {event.orbit.jacobi:.6f}")
three_body.write_family(family, out / "vertical" / "family.csv")
# [family]
assert len(family.members) > 5 and family.stop.startswith("period")

# %% 4. Other families in one call
# [others]
# A near-rectilinear halo orbit, a butterfly and a distant retrograde orbit at a period, an axial orbit about L2 at a
# Jacobi constant, each from the catalogue's nearest member.
wanted = {
    "NRHO": (("halo", 2, "southern"), {"period": 6.5 * day}),
    "butterfly": (("butterfly", None, "southern"), {"period": 13.0 * day}),
    "distant retrograde": (("dro",), {"period": 14.0 * day}),
    "axial": (("axial", 2), {"jacobi": 3.0}),
}
orbits = {}
for name, (which, held) in wanted.items():
    o = orbits[name] = three_body.correct(system, three_body.seed(system, *which, **held), **held)
    print(f"{name}: {o.period / day:.3f} days, C {o.jacobi:.6f}, {o.nearest:.0f} to {o.farthest:.0f} km from the Moon")
# [others]
assert all(o.residual < 1e-9 for o in orbits.values())
assert orbits["NRHO"].branch == orbits["butterfly"].branch == "southern"

# %% 5. A picture, where matplotlib is installed
try:
    import matplotlib.pyplot as plt
except ImportError:
    print("no picture: matplotlib is not installed")
else:

    def path_of(o):
        """The orbit about the Moon in the turning axes [1000 km], many places along it."""
        flight = o.trajectory.fly(system.universe, rtol=1e-12, atol=1e-12)
        begin, end = flight.arcs[0].start.epoch, flight.arcs[-1].end.epoch
        epochs = [begin + (end - begin) * float(s) for s in np.linspace(0.0, 1.0, 1000)]
        functions = {c: f"Moon.{c}({system.axes})" for c in "xyz"}
        values = flight.value(functions, epochs)
        flown = np.column_stack([values[c] for c in "xyz"]) / 1e3
        # A symmetric orbit is flown for half a revolution: the other half is its mirror image.
        return np.vstack([flown, flown[::-1] * [1.0, -1.0, 1.0]]) if o.form == "half" else flown

    figure, (side, above) = plt.subplots(1, 2, figsize=(13, 7), layout="constrained")
    for name, o in {"L1 vertical": orbit, **orbits}.items():
        x, y, z = path_of(o).T
        side.plot(x, z, label=name)
        above.plot(x, y, label=name)
    for axes, title, up in ((side, "From the side", "z"), (above, "From above", "y")):
        axes.plot(0.0, 0.0, "o", color="0.4", label="Moon")
        axes.set(title=title, xlabel="x from the Moon, away from the Earth [1000 km]", ylabel=f"{up} [1000 km]",
                 aspect="equal")  # fmt: skip
        axes.grid(color="0.9")
    figure.legend(*side.get_legend_handles_labels(), loc="outside lower center", ncols=6, frameon=False)
    figure.savefig(out / "orbits.png", dpi=150)
    print(f"{out / 'orbits.png'} written")
