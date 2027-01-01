# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""lunorbit.problem's problems, scenarios and solve (spec 0032 increment 4.8, spec 0042 section 4.5): the problem's
classes from their field tables, the objective's and a constraint's lines, the problem's files, the scenario document, the solve and its
solution written in the units as read; the C++ tests' documents through Python."""

import datetime
import math
import os
import tempfile
import unittest

import lunorbit
from lunorbit import problem as pb
from lunorbit.universe import Universe
from lunorbit.trajectory import EndCondition, Trajectory

GM = 398600.4415


def rad(text):
    """An angle as the reader reads it."""
    return lunorbit.quantity(text, "rad")


# The C++ problem tests' universe, raise and problem (test_problem_config.cpp).
EARTH = """schema_version: 1
kind: universe
name: earth
bodies:
  - name: Earth
    gm: 398600.4415 km^3/s^2
    radius: 6378.1363 km
  - name: Moon
    gm: 4902.8 km^3/s^2
  - name: Sun
    gm: 1.32712440018e11 km^3/s^2
spacecraft:
  - name: sat
    thrusters:
      - name: hall
        thrust: 46 mN
        specific_impulse: 1300 s
dynamics:
  - name: full
    center: Earth
    forces:
      - type: point_mass
        body: Earth
      - type: third_body
        body: Moon
"""

RAISE = """schema_version: 2
kind: trajectory
name: raise
spacecraft: sat
timeline:
  - name: injection
    type: control
    epoch: 2030-03-01T00:00:00 TDB
    mass: 1042 kg
    orbit:
      type: keplerian
      center: Earth
      frame: icrf
      semi_major_axis: 6878 km
      eccentricity: 0.001
      inclination: 53 deg
      node: 0 deg
      argument_of_perigee: 0 deg
      true_anomaly: 0 deg
  - name: coast
    dynamics: full
    end: apogee
  - name: raise
    dynamics: full
    thrust:
      thruster: hall
      law: along_track
    end: 150 d in (90 d, 240 d) | 10 d
  - name: kick
    type: impulse
    delta_v: 10 m/s
    law: along_track
    thruster: hall
"""

MAX_MASS = """schema_version: 1
kind: problem
name: max-mass

objective: maximise mass @ raise.end

constraints:
  target_sma:    Earth.semi_major_axis = 7578 km @ raise.end | 100 m
  target_node:   Earth.node(icrf) = 30 deg @ raise.end | 0.01 deg
  stay_circular: Earth.eccentricity <= 0.002 @ raise.end
  perigee_floor: Earth.perigee_radius >= 6850 km over raise
  inclined:      mean Earth.inclination(icrf) in (52.9 deg, 53.1 deg) @ raise.end
  arrival:       epoch <= 2030-09-01T00:00:00 TDB @raise.end | 1 min
  dry:
    function: mass
    min: 520 kg
    at:
      arc: kick
      point: end

solver:
  max_iterations: 300
  update: damped_bfgs
"""

# The C++ scenario tests' Kepler universe and a raise of a free duration to a target a (test_scenario.cpp).
KEPLER = """schema_version: 1
kind: universe
name: earth
bodies:
  - name: Earth
    gm: 398600.4415 km^3/s^2
    radius: 6378.1363 km
spacecraft:
  - name: sat
    thrusters:
      - name: hall
        thrust: 1 N
        specific_impulse: 1500 s
dynamics:
  - name: kepler
    center: Earth
    span:
      start: 2026-01-01T00:00:00 TDB
      end: 2026-01-08T00:00:00 TDB
    forces:
      - type: point_mass
        body: Earth
"""

START = """  - name: start
    type: control
    epoch: 2026-01-02T00:00:00 TDB
    mass: 500 kg
    orbit:
      type: keplerian
      center: Earth
      frame: icrf
      semi_major_axis: 7000 km
      eccentricity: 0
      inclination: 30 deg
      node: 20 deg
      argument_of_perigee: 0 deg
      true_anomaly: 0 deg
"""

BURN = (
    """schema_version: 2
kind: trajectory
name: raise
spacecraft: sat
timeline:
"""
    + START
    + """  - name: first
    dynamics: kepler
    end: 600 s
  - name: burn
    dynamics: kepler
    thrust:
      thruster: hall
      law: along_track
    end: 2000 s in (0 s, 8000 s) | 60 s
"""
)

TARGET = """schema_version: 1
kind: problem
name: raise
constraints:
  target: Earth.semi_major_axis = 7010 km @ burn.end | 1 m
"""

# Hohmann's transfer from the circle of 7000 km to that of 8000 km: two impulses, the first's pitch free, and a free
# coast between, then a quarter revolution of the circle reached (test_scenario_solve.cpp).
QUARTER = 0.5 * math.pi * math.sqrt(8000.0**3 / GM)
HOHMANN = (
    """schema_version: 2
kind: trajectory
name: hohmann
spacecraft: sat
timeline:
"""
    + START
    + f"""  - name: first
    dynamics: kepler
    end: 600 s
  - name: kick1
    type: impulse
    delta_v: 200 m/s in (0 m/s, 1000 m/s) | 10 m/s
    law:
      type: spherical
      frame: tnw
      in_plane: 0.1 rad in (-0.5 rad, 0.5 rad) | 0.01 rad
      out_of_plane: 0 rad
    thruster: hall
  - name: transfer
    dynamics: kepler
    end: 3000 s in (1000 s, 6000 s) | 60 s
  - name: kick2
    type: impulse
    delta_v: 200 m/s in (0 m/s, 1000 m/s) | 10 m/s
    law: along_track
    thruster: hall
  - name: circle
    dynamics: kepler
    end: {QUARTER!r} s
"""
)

HOHMANN_PROBLEM = """schema_version: 1
kind: problem
name: hohmann
objective: maximise mass @ circle.end
constraints:
  a:     Earth.semi_major_axis = 8000 km @ kick2.end | 1 mm
  r:     Earth.radius = 8000 km @ kick2.end | 1 mm
  later: Earth.radius = 8000 km @ circle.end | 1 mm
"""


def indented(text):
    """A document under a scenario's key, its header (schema_version and kind) left out."""
    lines = text.splitlines()[2:]
    return "".join(f"  {line}\n" if line else "\n" for line in lines)


def in_place(universe, trajectory, problem):
    return (
        "schema_version: 1\nkind: scenario\nuniverse:\n"
        + indented(universe)
        + "trajectory:\n"
        + indented(trajectory)
        + "problem:\n"
        + indented(problem)
    )


def documents():
    u = Universe.read(EARTH, file="earth.yaml")
    t = Trajectory.read(RAISE, u, file="raise.yaml")
    return u, t


class Problems(unittest.TestCase):
    def test_read(self):
        u, t = documents()
        p = pb.Problem.read(MAX_MASS, u, t, file="max-mass.yaml")
        self.assertEqual(p.name, "max-mass")
        self.assertEqual((p.objective.goal, p.objective.function), ("maximise", "mass"))
        self.assertEqual(p.objective.at, pb.ArcPoint("raise", "end"))
        self.assertEqual(p.objective.line(), "maximise mass @ raise.end")
        # A control point's name alone is its state (spec 0032 section 12.6).
        self.assertEqual(pb.ArcPoint("injection"), pb.ArcPoint("injection", "state"))
        self.assertEqual(repr(pb.ArcPoint("injection")), "ArcPoint('injection')")
        self.assertEqual(pb.Objective("maximise", "mass", at="injection").line(), "maximise mass @ injection")
        names = [c.name for c in p.constraints]
        self.assertEqual(
            names, ["target_sma", "target_node", "stay_circular", "perigee_floor", "inclined", "arrival", "dry"]
        )
        sma = p.constraints[0]
        self.assertEqual((sma.function, sma.body, sma.equal, sma.tolerance), ("semi_major_axis", "Earth", 7578.0, 0.1))
        self.assertEqual(sma.at, pb.ArcPoint("raise.end"))
        node = p.constraints[1]
        self.assertEqual((node.axes, node.equal, node.tolerance), ("icrf", rad("30 deg"), rad("0.01 deg")))
        self.assertEqual(p.constraints[3].over, "raise")
        inclined = p.constraints[4]
        self.assertTrue(inclined.mean)
        self.assertEqual((inclined.min, inclined.max), (rad("52.9 deg"), rad("53.1 deg")))
        arrival = p.constraints[5]
        self.assertEqual((arrival.function, arrival.tolerance), ("epoch", 60.0))
        # An epoch's value: its seconds from 2000-01-01T00:00:00 TDB (days of 86400 s in TDB).
        self.assertEqual(arrival.max, (datetime.date(2030, 9, 1) - datetime.date(2000, 1, 1)).days * 86400.0)
        dry = p.constraints[6]
        self.assertEqual((dry.function, dry.min, dry.at), ("mass", 520.0, pb.ArcPoint("kick", "end")))
        self.assertEqual((p.solver.max_iterations, p.solver.update), (300, "damped_bfgs"))
        self.assertEqual(p.check(u, t), [])
        # Written and read back; as a dictionary and back.
        self.assertEqual(pb.Problem.read(p.write(), u, t), p)
        self.assertEqual(pb.Problem.from_dict(p.to_dict()), p)
        self.assertIn('"kind"', pb.Problem.schema())

    def test_built_in_code(self):
        u, t = documents()
        p = pb.Problem(
            name="max-mass",
            objective=pb.Objective("maximise", "mass", "raise.end"),
            constraints=pb.ConstraintList(
                [
                    pb.Constraint.from_line("target_sma", "Earth.semi_major_axis = 7578 km @ raise.end | 100 m"),
                    pb.Constraint(
                        name="target_node",
                        function="node",
                        body="Earth",
                        axes="icrf",
                        equal=rad("30 deg"),
                        at="raise.end",
                        tolerance=rad("0.01 deg"),
                    ),
                    pb.Constraint.from_line("stay_circular", "Earth.eccentricity <= 0.002 @ raise.end"),
                    pb.Constraint.from_line("perigee_floor", "Earth.perigee_radius >= 6850 km over raise"),
                    pb.Constraint.from_line(
                        "inclined", "mean Earth.inclination(icrf) in (52.9 deg, 53.1 deg) @ raise.end"
                    ),
                    pb.Constraint.from_line("arrival", "epoch <= 2030-09-01T00:00:00 TDB @ raise.end | 1 min"),
                    pb.Constraint(name="dry", function="mass", min=520.0, at=pb.ArcPoint("kick", "end")),
                ]
            ),
            solver=pb.Solver(max_iterations=300, update="damped_bfgs"),
        )
        self.assertEqual(p.check(u, t), [])
        self.assertEqual(p, pb.Problem.read(MAX_MASS, u, t))
        # A constraint's line in the internal units, and back.
        self.assertEqual(p.constraints[0].line(), "Earth.semi_major_axis = 7578 km @ raise.end | 0.1 km")
        self.assertEqual(pb.Constraint.from_line("target_sma", p.constraints[0].line()), p.constraints[0])
        self.assertEqual(pb.Objective.from_line(p.objective.line()), p.objective)
        # Changed through its members.
        p.constraints[0].equal = 7600.0
        p.objective.goal = "minimise"
        again = pb.Problem.read(p.write(), u, t)
        self.assertEqual((again.constraints[0].equal, again.objective.goal), (7600.0, "minimise"))

    def test_errors(self):
        u, t = documents()
        with self.assertRaises(lunorbit.Error) as e:
            pb.Problem.read(MAX_MASS.replace("arc: kick", "arc: kik"), u, t, file="p.yaml")
        self.assertIn("p.yaml:", str(e.exception))
        self.assertIn("did you mean 'kick'?", str(e.exception))
        with self.assertRaises(lunorbit.Error) as e:
            pb.Constraint.from_line("x", "Earth.semi_major_axs = 7000 km @ raise.end")
        self.assertIn("Constraint 'Earth.semi_major_axs = 7000 km @ raise.end'", str(e.exception))
        self.assertIn("did you mean 'semi_major_axis'?", str(e.exception))
        with self.assertRaises(TypeError) as e:
            pb.Constraint(function="semi_major_axs")
        self.assertIn("did you mean 'semi_major_axis'?", str(e.exception))
        p = pb.Problem.read(MAX_MASS, u, t)
        p.constraints[0].at = "rise.end"
        messages = p.check(u, t)
        self.assertEqual(len(messages), 1)
        self.assertIn("did you mean 'raise'?", messages[0])


class Scenarios(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.TemporaryDirectory()
        d = self.dir.name
        for name, text in (("earth.yaml", KEPLER), ("raise.yaml", BURN), ("target.yaml", TARGET)):
            with open(os.path.join(d, name), "w") as f:
                f.write(text)
        self.path = os.path.join(d, "scenario.yaml")
        with open(self.path, "w") as f:
            f.write("schema_version: 1\nkind: scenario\nuniverse: earth.yaml\ntrajectory: raise.yaml\nproblem: target.yaml\n")

    def tearDown(self):
        self.dir.cleanup()

    def test_read(self):
        by_paths = pb.Scenario.load(self.path)
        here = pb.Scenario.read(in_place(KEPLER, BURN, TARGET), file=os.path.join(self.dir.name, "here.yaml"))
        self.assertEqual(by_paths.trajectory, here.trajectory)
        self.assertEqual(by_paths.problem, here.problem)
        self.assertEqual(by_paths.universe.name, "earth")
        self.assertEqual(repr(here), "Scenario(universe='earth', trajectory='raise', problem='raise')")
        v = here.variables()
        self.assertEqual([x.path for x in v], ["timeline.burn.end"])
        self.assertEqual((v[0].value, v[0].scale, v[0].min, v[0].max), (2000.0, 60.0, 0.0, 8000.0))
        # Built in code from its parts.
        s = pb.Scenario(here.universe, here.trajectory, here.problem)
        self.assertEqual(s.trajectory, here.trajectory)
        s.trajectory.timeline[2].end = EndCondition("2500 s in (0 s, 8000 s) | 60 s")
        self.assertEqual(s.variables()[0].value, 2500.0)
        self.assertIsNone(pb.Scenario(here.universe, here.trajectory).problem)
        with self.assertRaises(lunorbit.Error) as e:
            pb.Scenario.read(in_place(KEPLER, BURN, TARGET).replace("dynamics: kepler", "dynamics: keplr", 1), file="s.yaml")
        self.assertIn("did you mean 'kepler'?", str(e.exception))
        self.assertIn('"scenario"', pb.Scenario.schema())

    def test_solve(self):
        s = pb.Scenario.read(in_place(KEPLER, BURN, TARGET), file=os.path.join(self.dir.name, "here.yaml"))
        heard = []
        solution = s.solve(progress=heard.append)
        self.assertTrue(solution.converged)
        self.assertTrue(solution.met)
        self.assertEqual(len(heard), len(solution.history))
        self.assertGreater(len(heard), 0)
        self.assertEqual(solution.stop, "converged")
        target = solution.row("constraints.target")
        self.assertAlmostEqual(target.value, 7010.0, delta=1e-3)
        self.assertLessEqual(target.violation, 1.0)
        duration = solution.variable("timeline.burn.end").value
        self.assertGreater(duration, 2500.0)
        self.assertLess(duration, 2900.0)
        self.assertEqual(solution.trajectory.timeline[2].end.duration.value, duration)
        # Written in its units as read, read back the same, written again the same.
        written = solution.scenario.write()
        self.assertIn("      semi_major_axis: 7000 km\n", written)
        self.assertIn("      inclination: 30 deg\n", written)
        self.assertIn(" s in (0 s, 8000 s) | 60 s\n", written)
        self.assertIn("  target: Earth.semi_major_axis = 7010 km @ burn.end | 1 m\n", written)
        back = pb.Scenario.read(written, file=os.path.join(self.dir.name, "written.yaml"))
        self.assertEqual(back.trajectory, solution.trajectory)
        self.assertEqual(back.write(), written)
        # The same from the three descriptions: the same answer; its scenario without texts, in the internal units.
        same = pb.solve(s.universe, s.trajectory, s.problem)
        self.assertEqual(same.variables[0].value, duration)
        self.assertIn("inclination: 0.5235987755982989 rad", same.scenario.write())
        # Without a problem: nothing to solve but the meetings, none here.
        alone = pb.solve(s.universe, s.trajectory)
        self.assertTrue(alone.met)
        self.assertEqual(alone.rows, [])
        self.assertEqual(alone.variables[0].value, 2000.0)  # unmoved: its bits kept
        self.assertEqual(repr(alone), "Solution(stop='converged', iterations=0, met=True)")

    def test_where_arcs_stop(self):
        # Spec 0032 section 12: an arc flown backward from the control point after it starts there and stops 10
        # minutes earlier; one flown forward from it stops at an epoch. Ranged rows read each point's epoch (nothing
        # free: the solve flies and reads).
        u = Universe.read(KEPLER).resolved()
        timeline = (
            "schema_version: 2\nkind: trajectory\nname: both\nspacecraft: sat\ntimeline:\n"
            + "  - name: before\n    dynamics: kepler\n    end: 600 s\n"
            + START
            + "  - name: after\n    dynamics: kepler\n    end: 2026-01-02T00:20:00 TDB\n"
        )
        t = Trajectory.read(timeline, u)
        self.assertEqual(t.timeline[2].end.epoch.value, lunorbit.Epoch("2026-01-02T00:20:00 TDB"))
        window = "epoch in (2026-01-01T00:00:00 TDB, 2026-01-03T00:00:00 TDB)"
        p = pb.Problem(
            name="read",
            constraints=[
                pb.Constraint.from_line(name, f"{window} @ {point}")
                for name, point in (("started", "before.start"), ("stopped", "before.end"), ("later", "after.end"))
            ],
        )
        s = pb.solve(u, t, p)
        self.assertTrue(s.met)
        t0 = lunorbit.Epoch("2026-01-02T00:00:00 TDB") - lunorbit.Epoch("2000-01-01T00:00:00 TDB")
        self.assertEqual(s.row("constraints.started").value, t0)
        self.assertEqual(s.row("constraints.stopped").value, t0 - 600.0)
        self.assertEqual(s.row("constraints.later").value, t0 + 1200.0)
        # The flight keeps time order: the backward arc's start is its earlier state.
        before, after = t.fly(u, dense=False).arcs
        self.assertEqual(before.direction, "backward")
        self.assertEqual(before.start.epoch, lunorbit.Epoch("2026-01-01T23:50:00 TDB"))
        self.assertEqual(after.end.epoch, lunorbit.Epoch("2026-01-02T00:20:00 TDB"))
        # An epoch on the wrong side of the arc's origin is the flight's error at the arc's end.
        t.timeline[2].end = "2026-01-01T23:00:00 TDB"
        with self.assertRaises(lunorbit.Error) as e:
            t.fly(u, dense=False)
        self.assertIn("timeline.after.end", str(e.exception))

    def test_hohmann(self):
        u = Universe.read(KEPLER).resolved()
        t = Trajectory.read(HOHMANN, u)
        p = pb.Problem.read(HOHMANN_PROBLEM, u, t)
        s = pb.solve(u, t, p)
        self.assertTrue(s.converged)
        self.assertTrue(s.met)
        r1, r2 = 7000.0, 8000.0
        dv1 = math.sqrt(GM / r1) * (math.sqrt(2.0 * r2 / (r1 + r2)) - 1.0)
        dv2 = math.sqrt(GM / r2) * (1.0 - math.sqrt(2.0 * r1 / (r1 + r2)))
        half = math.pi * math.sqrt((0.5 * (r1 + r2)) ** 3 / GM)
        self.assertAlmostEqual(s.variable("timeline.kick1.delta_v").value, dv1, delta=1e-7)
        self.assertAlmostEqual(s.variable("timeline.kick2.delta_v").value, dv2, delta=1e-7)
        self.assertAlmostEqual(s.variable("timeline.kick1.law.in_plane").value, 0.0, delta=1e-4)
        self.assertAlmostEqual(s.variable("timeline.transfer.end").value, half, delta=1e-2)
        self.assertAlmostEqual(s.objective, 500.0 * math.exp(-(dv1 + dv2) / (9.80665e-3 * 1500.0)), delta=1e-6)
        # Spec 0036 section 4: the same transfer as the least delta v, the objective without a point; each impulse's
        # delta_v at its point.
        p = pb.Problem.read(HOHMANN_PROBLEM.replace("maximise mass @ circle.end", "minimise delta_v"), u, t)
        self.assertIsNone(p.objective.at)
        self.assertEqual(p.objective.line(), "minimise delta_v")
        self.assertEqual(pb.Objective.from_line("minimise delta_v"), p.objective)
        self.assertEqual(pb.Objective("minimise", "delta_v"), p.objective)
        p.constraints = pb.ConstraintList(
            list(p.constraints) + [pb.Constraint.from_line("first", "delta_v <= 1 km/s @ kick1.end")]
        )
        s = pb.solve(u, t, p)
        self.assertTrue(s.converged)
        self.assertAlmostEqual(s.objective, dv1 + dv2, delta=1e-7)
        self.assertAlmostEqual(s.row("constraints.first").value, dv1, delta=1e-7)


if __name__ == "__main__":
    unittest.main()
