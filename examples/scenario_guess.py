# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""A guess tool of one's own, scanned: a transfer between two circles about the Earth by two burns that is to be
complete at a given epoch. The tool writes its first guess as a draft of scenario documents; the draft is reviewed as
files and solved, scanned over the departure, the window about the best departure followed, and the best transfer's
impulses made finite burns. The program behind docs/guide/scenarios.md section 12.

    PYTHONPATH=build/gate/python python examples/scenario_guess.py            # writes into ./guess_out
    PYTHONPATH=build/gate/python python examples/scenario_guess.py --out DIR

The `# %%` lines make each step a cell: VS Code and Jupyter run them one by one, as a notebook. Run by ctest when the
Python bindings are built.
"""

# %% The folders
import argparse
import dataclasses
import math
import pathlib

import numpy as np

from lunorbit import Epoch, orbits
from lunorbit import problem as pb
from lunorbit import trajectory as tj
from lunorbit.universe import Universe

parser = argparse.ArgumentParser(description="A guess tool of one's own, scanned.")
parser.add_argument("--out", type=pathlib.Path, default=pathlib.Path("guess_out"), help="where the files go")
out = parser.parse_known_args()[0].out  # in a notebook the arguments are the kernel's
out.mkdir(parents=True, exist_ok=True)
folder = pathlib.Path(__file__).resolve().parent / "scenario" / "circles"
universe_file = folder / "universe.yaml"

# %% 1. The guess tool
# [tool]
LOW, HIGH = 7000.0, 8000.0  # the two circles' radii [km]
ARRIVAL = Epoch("2026-01-02T12:00:00 TDB")  # the spacecraft is to be on the upper circle then


@dataclasses.dataclass(frozen=True)
class Transfer:
    """A solved transfer's figures."""

    departure: Epoch
    burns: tuple[float, float]  # [km/s]
    time_of_flight: float  # [s]
    final_mass: float  # [kg]


@dataclasses.dataclass(frozen=True)
class TransferGuess(pb.ScenarioDraft):
    """The tool's draft: a trajectory and a problem as texts, and how its solutions are read."""

    def read(self, solution: pb.Solution) -> Transfer:
        flight = solution.trajectory.fly(solution.universe, dense=False)
        v = flight.value(
            {"first": "delta_v @ kick1.end", "second": "delta_v @ kick2.end", "flight": "epoch @ kick2.end since start"}
        )
        return Transfer(flight.arcs[0].start.epoch, (v["first"], v["second"]), v["flight"], flight.arcs[-1].end.mass)


def transfer_guess(universe: Universe, departure: Epoch, *, mass: float = 1000.0, free_departure: bool = False):
    """From the lower circle at `departure` to the upper one at ARRIVAL: Lambert's conic to the place 170 deg on, each
    burn free in its size and in its direction in the orbit's plane, the transfer's duration free, the most mass
    asked. A departure that is not before the arrival has no transfer: a ValueError."""
    tof = ARRIVAL - departure
    if not tof > 0.0:
        raise ValueError(f"transfer_guess: {departure} is not before the arrival, {ARRIVAL}")
    gm = next(b.gm for b in universe.bodies if b.name == "Earth")
    place = math.radians(170.0)
    r1, c1 = np.array([LOW, 0.0, 0.0]), math.sqrt(gm / LOW) * np.array([0.0, 1.0, 0.0])
    r2 = HIGH * np.array([math.cos(place), math.sin(place), 0.0])
    c2 = math.sqrt(gm / HIGH) * np.array([-math.sin(place), math.cos(place), 0.0])
    v1, v2 = orbits.lambert(r1, r2, tof, gm)

    def burn(name, impulse, velocity):
        # An impulse's direction in the axes of the state before it: the angle from the velocity towards T x W.
        along = velocity / np.linalg.norm(velocity)
        angle = math.atan2(impulse @ np.cross(along, [0.0, 0.0, 1.0]), impulse @ along)
        law = tj.SphericalLaw(frame="tnw", in_plane=tj.free(angle, scale=0.01), out_of_plane=0.0)
        size = tj.free(float(np.linalg.norm(impulse)), min=0.0, scale=1e-3)
        return tj.Impulse(name, delta_v=size, law=law, thruster="main")

    circle = orbits.KeplerianOrbit(
        center="Earth", frame="icrf", semi_major_axis=LOW, eccentricity=0.0, inclination=0.0, node=0.0,
        argument_of_perigee=0.0, true_anomaly=0.0,
    )  # fmt: skip
    epoch = tj.AdjustableEpoch(departure, free=free_departure, scale=60.0 if free_departure else None)
    trajectory = tj.Trajectory(
        name="two-circles",
        spacecraft="tug",
        timeline=[
            tj.Control("start", epoch, mass, circle),
            burn("kick1", v1 - c1, c1),
            tj.Arc("transfer", "kepler", tj.EndCondition(duration=tj.free(tof, min=0.0, scale=60.0))),
            burn("kick2", c2 - v2, v2),
        ],
    )
    problem = pb.Problem.read(f"""schema_version: 1
kind: problem
name: two-circles
objective: maximise mass @ kick2.end
constraints:
  arrived: epoch = {ARRIVAL} @ kick2.end | 0.001 s
  radius: Earth.radius = {HIGH} km @ kick2.end | 1 cm
  speed: Earth.speed = {math.sqrt(gm / HIGH)!r} km/s @ kick2.end | 0.01 mm/s
  level: Earth.radial_velocity = 0 km/s @ kick2.end | 0.01 mm/s
""", universe, trajectory)  # fmt: skip
    # The documents as a person reads them: the units, the guess's values rounded, a comment above each entry.
    sizes = " + ".join(f"{np.linalg.norm(k) * 1e3:.1f}" for k in (v1 - c1, c2 - v2))
    note = (
        f"# A first guess by transfer_guess, to review and to solve. A value with bounds or a scale is free.\n"
        f"# Lambert's conic to the place 170 deg on: {sizes} m/s in {tof / 60.0:.1f} min.\n"
    )
    text = pb.annotated(
        pb.readable(trajectory.write(), guess=True),
        {
            "start": "The lower circle, at the departure.",
            "kick1": "The burn that leaves it.",
            "transfer": "The way up. Its duration is free: the problem asks for the arrival's epoch.",
            "kick2": "The burn that enters the upper circle.",
        },
    )
    return TransferGuess(universe, note + text, pb.readable(problem.write()))
# [tool]


# %% 2. One guess: its files, and the solve
# [guess]
universe = Universe.load(universe_file)
guess = transfer_guess(universe, ARRIVAL - 3600.0)  # an hour before the arrival
path = guess.write(out / "guess", universe_file)
print(f"{path} written")
solution = pb.Scenario.load(path).solve()
transfer = guess.read(solution)
first, second = (1e3 * b for b in transfer.burns)
print(f"{solution.stop} after {solution.iterations} iterations: {first:.1f} + {second:.1f} = {first + second:.1f} m/s, "
      f"{transfer.final_mass:.2f} kg on the upper circle")  # fmt: skip
# [guess]
assert solution.converged and solution.met
for name in ("trajectory", "problem"):  # the files the guide shows are the tool's
    shown = (folder / f"{name}.yaml").read_text(encoding="utf-8").split(f"# [{name}]\n")[1]
    assert shown == (out / "guess" / f"{name}.yaml").read_text(encoding="utf-8"), name

# %% 3. The departures of an hour and a half, every five minutes
# [scan]
# The scan calls the tool at each departure and solves its draft, the points side by side on threads. The columns are
# figures of each answer: of what the draft's `read` gives, or a function at a point of its trajectory.
columns = {
    "burns [m/s]": lambda t: 1e3 * sum(t.burns),
    "apogee [km]": "Earth.apogee_radius @ transfer.start",
}
times = [ARRIVAL - 4800.0 + 300.0 * k for k in range(18)]
scan = pb.scan(lambda t: transfer_guess(universe, t), times, threads=4, columns=columns)
for p in scan.points:
    figures = p.reason  # of a point that is refused or failed: why
    if p.solved:
        figures = f"{p.objective:7.2f} kg {p.columns['burns [m/s]']:7.1f} m/s, apogee {p.columns['apogee [km]']:.0f} km"
    print(f"{str(p.value)[11:16]}  {p.status:7}  {figures}")
best = scan.best()
print(f"the best departure: {str(best.value)[11:16]}, {best.objective:.2f} kg")
for w in scan.windows(within=5.0):  # within 5 kg of the best
    print(f"within 5 kg of it: {str(w.opens)[11:19]} to {str(w.closes)[11:19]}")
table = scan.write(out / "scan", universe_file)  # scan.csv, and each solved point's scenario in a folder of its own
print(f"{table} written")
# [scan]
assert [p.status for p in scan.points] == ["solved"] * 16 + ["refused"] * 2
assert (best.value, w.opened_by, w.closed_by) == (times[5], "limit", "limit")

# %% 4. The departure free, and the window about it
# [follow]
# With the departure's epoch free the solver finds the best one itself. `follow` then holds that epoch at steps either
# side of the answer, each point solved from the one before, until the mass is below a limit.
free = transfer_guess(universe, best.value, free_departure=True)
answer = free.solve()
optimum = free.read(answer)
print(f"the best departure of all: {str(optimum.departure)[11:23]}, {optimum.time_of_flight / 60.0:.2f} min before the "
      f"arrival: {1e3 * sum(optimum.burns):.2f} m/s, {optimum.final_mass:.2f} kg")  # fmt: skip
around = pb.follow(answer, "timeline.start.epoch", 30.0, at_most=optimum.final_mass - 1.0, draft=free)
(window,) = around.windows(limit=optimum.final_mass - 1.0)
print(f"within 1 kg of it: {window.length:.0f} s, from {len(around.points)} points")
# [follow]
hohmann = math.pi * math.sqrt((0.5 * (LOW + HIGH)) ** 3 / 398600.4418)
assert abs(optimum.time_of_flight - hohmann) < 1e-2 and (window.opened_by, window.closed_by) == ("limit", "limit")

# %% 5. The impulses made finite burns
# [finite]
# Each impulse becomes an arc of the engine it names, lasting until it has the energy the impulse gave: a draft again,
# with the same problem, so the second burn ends at the arrival's epoch.
draft = pb.finite_burns(answer.scenario)
for b in draft.burns:
    print(f"{b.name}: {b.delta_v * 1e3:.1f} m/s is {b.duration:.0f} s of '{b.thruster}'")
finite = pb.Scenario.load(draft.write(out / "finite", universe_file)).solve()
lasting = [finite.variable(f"timeline.{b.name}.end").value for b in draft.burns]
print(f"{finite.stop} after {finite.iterations} iterations: burns of {lasting[0]:.0f} s and {lasting[1]:.0f} s, "
      f"{finite.objective:.2f} kg, {answer.objective - finite.objective:.2f} kg less than by impulses")  # fmt: skip
# [finite]
assert finite.converged and finite.met and 0.0 < answer.objective - finite.objective < 1.0

# %% 6. A picture, where matplotlib is installed
try:
    import matplotlib.pyplot as plt
except ImportError:
    print("no picture: matplotlib is not installed")
else:
    figure, axes = plt.subplots(figsize=(7.2, 4.2), layout="constrained")
    minutes = [(ARRIVAL - p.value) / 60.0 for p in scan.solved]
    axes.plot(minutes, [p.objective for p in scan.solved], "o", color="#2a78d6", markersize=5)
    axes.set(xlabel="departure, minutes before the arrival", ylabel="mass on the upper circle [kg]",
             title="Two burns between two circles, by the departure")  # fmt: skip
    axes.invert_xaxis()
    axes.grid(color="0.9")
    axes.spines[["top", "right"]].set_visible(False)
    figure.savefig(out / "scan.png", dpi=130)
    print(f"{out / 'scan.png'} written")
