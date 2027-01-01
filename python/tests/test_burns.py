# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""lunorbit.problem's drafts (spec 0036 section 9.4) and finite burns (section 10, tests 11 and 14), about the Earth
alone: a draft's texts, files and added constraints; a trajectory's impulses made finite burns, each burn's orbit
against its impulse's, the masses and the two-body orbit by hand, the solve against the impulses' answer, what is
refused."""

import math
import pathlib
import tempfile
import unittest

import numpy as np

import lunorbit
from lunorbit import Epoch, _drafts
from lunorbit import problem as pb
from lunorbit.orbits import CartesianOrbit, KeplerianOrbit
from lunorbit.universe import Universe
from lunorbit import trajectory as tj
from lunorbit.trajectory import (
    AdjustableEpoch, AlongTrackLaw, Arc, ArcThrust, Control, EndCondition, Impulse, SphericalLaw, Trajectory,
)

GM = 398600.4415
EXHAUST = 9.80665e-3 * 320.0  # [km/s]
R1, R2 = 7000.0, 8000.0
START = Epoch("2026-01-02T00:00:00 TDB")
TRANSFER = math.pi * math.sqrt((0.5 * (R1 + R2)) ** 3 / GM)
KICK1 = math.sqrt(GM / R1) * (math.sqrt(2.0 * R2 / (R1 + R2)) - 1.0)
KICK2 = math.sqrt(GM / R2) * (1.0 - math.sqrt(2.0 * R1 / (R1 + R2)))


def universe(thrust=1000.0, specific_impulse=320.0):
    return Universe.read(f"""schema_version: 1
kind: universe
name: earth
bodies:
  - name: Earth
    gm: {GM} km^3/s^2
    radius: 6378.1363 km
spacecraft:
  - name: sat
    thrusters:
      - name: main
        thrust: {thrust} N
        specific_impulse: {specific_impulse} s
dynamics:
  - name: kepler
    center: Earth
    forces:
      - type: point_mass
        body: Earth
""").resolved()


def start(eccentricity=0.0, anomaly=0.0):
    orbit = KeplerianOrbit(
        center="Earth", frame="icrf", semi_major_axis=R1 / (1.0 - eccentricity), eccentricity=eccentricity,
        inclination=0.5, node=0.3, argument_of_perigee=0.0, true_anomaly=anomaly,
    )  # fmt: skip
    return Control("start", START, 1000.0, orbit)


def kick(name, delta_v, thruster="main"):
    law = SphericalLaw(frame="tnw", in_plane=tj.free(0.0, scale=0.01), out_of_plane=0.0)
    return Impulse(name, delta_v=tj.free(delta_v, min=0.0, scale=0.01), law=law, thruster=thruster)


def conic(x):
    """A state's C3 and its eccentricity vector."""
    r, v = np.asarray(x)[:3], np.asarray(x)[3:]
    return v @ v - 2.0 * GM / np.linalg.norm(r), np.cross(v, np.cross(r, v)) / GM - r / np.linalg.norm(r)


def hohmann(thrust=1000.0, first=None, coast=TRANSFER, entries=None, specific_impulse=320.0):
    """Hohmann's transfer between two circles by impulses, at the most mass after it."""
    u = universe(thrust, specific_impulse)
    t = Trajectory(
        name="hohmann",
        spacecraft="sat",
        timeline=entries
        or [
            first or start(),
            kick("kick1", KICK1),
            Arc("transfer", "kepler", EndCondition(duration=tj.free(coast, scale=10.0))),
            kick("kick2", KICK2),
        ],
    )
    p = pb.Problem.read(f"""schema_version: 1
kind: problem
name: hohmann
objective: maximise mass @ kick2.end
constraints:
  radius: Earth.radius = {R2} km @ kick2.end | 1 cm
  speed: Earth.speed = {math.sqrt(GM / R2)!r} km/s @ kick2.end | 0.01 mm/s
  level: Earth.radial_velocity = 0 km/s @ kick2.end | 0.01 mm/s
""", u, t)
    return pb.Scenario(u, t, p)


class Readable(unittest.TestCase):
    """lunorbit.problem.readable: the units a person reads, what is asked for to the bit, a guess's free values rounded."""

    def test_exact(self):
        # Those that take more than a dozen digits in the unit a person reads stay in the engine's.
        values = [0.5, math.radians(28.5), 1.0 / 3.0, -math.radians(153.82), 1e-9, 6578.1366, 0.001, 7200.0, 62729.828]
        for v in values:
            orbit = KeplerianOrbit(
                center="Earth", frame="icrf", semi_major_axis=7000.0 + v, eccentricity=0.0, inclination=abs(v) % 3.0,
                node=v % 3.0 * math.copysign(1.0, v), argument_of_perigee=0.0, true_anomaly=tj.free(v % 6.0, scale=0.1),
            )  # fmt: skip
            u = universe()
            t = Trajectory(name="t", spacecraft="sat", timeline=[
                Control("start", START, 1000.0 / 3.0, orbit),
                Arc("coast", "kepler", EndCondition(duration=abs(v) + 0.1)),
            ])  # fmt: skip
            text = t.write()
            back = Trajectory.read(pb.readable(text), u)
            self.assertEqual(back.write(), text)
        text = pb.readable(hohmann().trajectory.write())
        self.assertIn("inclination: 0.5 rad\n", text)
        self.assertIn("semi_major_axis: 7000 km\n", text)
        self.assertIn("in_plane: 0 deg | 0.01 rad\n", text)

    def test_guess(self):
        line = "node: {}\n"
        limit = math.radians(60.2994435)  # rounded, it would lie beyond itself
        for written, read in (
            ("-2.5060427726736626 rad | 0.0017453292519943296 rad", "-143.585674 deg | 0.1 deg"),
            (f"{math.radians(28.5)!r} rad", "28.5 deg"),
            ("62729.82812345 s in (0 s, ) | 60 s", "17.4249523 h in (0 s, ) | 60 s"),
            ("3.1339996123 km/s in (0 km/s, 3.3 km/s) | 0.001 km/s", "3133.999612 m/s in (0 m/s, 3300 m/s) | 1 m/s"),
            ("~ 0.00012345678 km", "~ 0.123 m"),
            ("2026-03-06T01:18:48.3001234 TDB | 60 s", "2026-03-06T01:18:48.300 TDB | 60 s"),
            ("398600.4415 km^3/s^2", "398600.4415 km^3/s^2"),
            ("0.0010000001 in (0, 0.1)", "0.0010000001 in (0, 0.1)"),
            (f"{limit!r} rad in (, {limit!r} rad) | 0.01 rad", "60.2994435 deg in (, 60.2994435 deg) | 0.01 rad"),
            (f"{limit!r} rad in (0 rad, 2 rad) | 0.01 rad", "60.299444 deg in (0 deg, 2 rad) | 0.01 rad"),
        ):
            self.assertEqual(pb.readable(line.format(written), guess=True), line.format(read))

    def test_paths(self):
        for path in ("moon.yaml", "../../universes/moon-full.yaml", "my study/universes/Föld 2.yml"):
            self.assertEqual(_drafts._path_text(path), path)
        for path, written in (("a: b.yaml", '"a: b.yaml"'), ("a #1.yaml", '"a #1.yaml"'), ("- x.yaml", '"- x.yaml"'),
                              (" x.yaml", '" x.yaml"'), ("moon", '"moon"'), ('a"b.yaml', '"a\\"b.yaml"')):  # fmt: skip
            self.assertEqual(_drafts._path_text(path), written)


class Drafts(unittest.TestCase):
    """lunorbit.problem.ScenarioDraft and annotated: what a guess tool returns."""

    NOTE = "Hohmann's transfer between two circles.\nBy two impulses."

    def draft(self):
        s = hohmann()
        return pb.ScenarioDraft.of(s.universe, s.trajectory, s.problem, self.NOTE)

    def test_texts_files_and_solve(self):
        # The descriptions' texts to the bit under the note; the files, which a scenario loads and solves as the draft.
        d, s = self.draft(), hohmann()
        self.assertTrue(d.trajectory_text.startswith("# Hohmann's transfer between two circles.\n# By two impulses.\n"))
        self.assertEqual(d.trajectory, s.trajectory)
        self.assertEqual(d.problem.write(), s.problem.write())
        self.assertEqual(d.gaps(), [])  # no match in it
        answer = d.solve()
        self.assertTrue(answer.converged and answer.met, answer.stop)
        with tempfile.TemporaryDirectory() as folder:
            universe_file = pathlib.Path(folder) / "universes" / "the earth.yaml"
            universe_file.parent.mkdir()
            d.universe.save(universe_file)
            path = d.write(pathlib.Path(folder) / "drafts" / "hohmann", universe_file)
            self.assertEqual(path.name, "scenario.yaml")
            self.assertIn("universe: ../../universes/the earth.yaml\n", path.read_text(encoding="utf-8"))
            self.assertEqual((path.parent / "trajectory.yaml").read_text(encoding="utf-8"), d.trajectory_text)
            again = pb.Scenario.load(path).solve()
        self.assertEqual((again.objective, again.iterations), (answer.objective, answer.iterations))

    def test_annotated(self):
        # A comment above each entry named, wrapped; an entry that is not there gets none; the document reads the same.
        text = hohmann().trajectory.write()
        long = "The burn that leaves the lower circle, along the velocity. " * 4
        noted = pb.annotated(text, {"kick1": long, "transfer": "The way up.", "nothing": "No such entry."})
        self.assertIn("\n  # The way up.\n  - name: transfer\n", noted)
        self.assertNotIn("No such entry", noted)
        comment = noted.split("  - name: kick1\n")[0].split("\n")[-4:-1]
        self.assertTrue(all(line.startswith("  # ") and len(line) <= 116 for line in comment), comment)
        self.assertEqual(" ".join(line[4:] for line in comment), long.strip())
        self.assertEqual(Trajectory.read(noted, universe()), hohmann().trajectory)

    def test_constraints_added(self):
        d = self.draft()
        quick = 0.9 * TRANSFER
        limited = d.with_constraints({"quick": f"epoch <= {quick!r} s @ kick2.end since start"})
        self.assertEqual({c.name for c in limited.problem.constraints}, {"quick", "radius", "speed", "level"})
        self.assertEqual(len(d.problem.constraints), 3)
        with self.assertRaisesRegex(ValueError, "has a constraint 'quick' already"):
            limited.with_constraints({"quick": "epoch <= 1 h @ kick2.end since start"})
        with self.assertRaisesRegex(lunorbit.Error, "constraints.light"):
            d.with_constraints({"light": "moonlight >= 1 @ kick2.end"}).problem
        # Solved with it: the transfer takes the time it is given, for less mass than Hohmann's.
        answer, slower = limited.solve(), d.solve()
        self.assertTrue(answer.converged and answer.met, answer.stop)
        self.assertAlmostEqual(answer.variable("timeline.transfer.end").value, quick, delta=1e-3)
        self.assertTrue(0.1 < slower.objective - answer.objective < 10.0)
        # A draft keeps its own class and figures; one without constraints gains the section.
        finite = pb.finite_burns(hohmann()).with_constraints({"quick": "epoch <= 1 h @ kick2.end since start"})
        self.assertIsInstance(finite, pb.FiniteBurnDraft)
        self.assertEqual([b.name for b in finite.burns], ["kick1", "kick2"])
        bare = pb.ScenarioDraft(d.universe, d.trajectory_text, "schema_version: 1\nkind: problem\nname: bare\n")
        above = bare.with_constraints({"above": "Earth.radius >= 7000 km @ kick2.end"})
        self.assertEqual([c.name for c in above.problem.constraints], ["above"])


class FiniteBurns(unittest.TestCase):
    def test_the_burns(self):
        scenario = hohmann()
        draft = pb.finite_burns(scenario)
        self.assertEqual([b.name for b in draft.burns], ["kick1", "kick2"])
        mass = 1000.0
        for burn, delta_v in zip(draft.burns, (KICK1, KICK2)):
            self.assertEqual(burn.thruster, "main")
            self.assertAlmostEqual(burn.delta_v, delta_v, places=14)
            self.assertAlmostEqual(burn.mass_before, mass, places=9)
            # The flow of 1 kN; longer than the rocket equation's burn by the gravity losses, a little.
            self.assertAlmostEqual(burn.mass_before - burn.mass_after, burn.duration / EXHAUST, places=9)
            rocket = mass * (1.0 - math.exp(-delta_v / EXHAUST)) * EXHAUST
            self.assertTrue(rocket < burn.duration < 1.01 * rocket, (rocket, burn.duration))
            mass = burn.mass_after
        # The same entries in the same order, the problem as it was.
        names = [e.name for e in scenario.trajectory.timeline]
        self.assertEqual([e.name for e in draft.trajectory.timeline], names)
        self.assertEqual(draft.problem.write(), scenario.problem.write())
        self.assertEqual(draft.problem.objective.line(), "maximise mass @ kick2.end")
        begin, kick1, transfer, kick2 = draft.trajectory.timeline
        for arc, burn in zip((kick1, kick2), draft.burns):
            self.assertEqual((arc.dynamics, arc.thrust.thruster), ("kepler", "main"))
            self.assertAlmostEqual(arc.end.duration.value, burn.duration, delta=1e-3)
            self.assertTrue(arc.end.duration.free and arc.end.duration.min == 0.0)
            self.assertTrue(arc.thrust.law.in_plane.free and not arc.thrust.law.out_of_plane.free)
        # The time between the impulses kept: the second burn, to a circle, which points nowhere, is centred.
        after_first = kick1.end.duration.value - (START - begin.epoch.value)
        self.assertAlmostEqual(
            after_first + transfer.end.duration.value + 0.5 * draft.burns[1].duration, TRANSFER, delta=3e-3
        )
        # Flown: the orbit after each burn is its impulse's, in energy and, where it has one, in direction.
        flight, impulses = (s.trajectory.fly(s.universe, dense=False) for s in (draft, scenario))
        for k, burn in zip((0, 2), draft.burns):
            self.assertAlmostEqual(flight.arcs[k].end.mass, burn.mass_after, delta=2e-3)
            made, wanted = conic(flight.arcs[k].end.x), conic(impulses.arcs[k].end.x)
            self.assertAlmostEqual(made[0], wanted[0], delta=1e-4 if k == 0 else 1e-2)
            if k == 0:
                self.assertLess(np.linalg.norm(np.cross(made[1], wanted[1])) / (made[1] @ wanted[1]), 1e-5)
        # The file says what each burn was.
        self.assertIn("  # 247.5 m/s as an impulse: ", draft.trajectory_text)

    def test_across_the_velocity(self):
        # A turn of the plane changes no energy: the rocket equation's duration, centred on the impulse.
        turn = Impulse("turn", delta_v=0.2, thruster="main",
                          law=SphericalLaw(frame="tnw", in_plane=0.0, out_of_plane=0.5 * math.pi))  # fmt: skip
        u = universe()
        after = Arc("after", "kepler", EndCondition(duration=3000.0))
        t = Trajectory(name="turn", spacecraft="sat", timeline=[start(), turn, after])
        draft = pb.finite_burns(pb.Scenario(u, t, pb.Problem(name="none")))
        (burn,) = draft.burns
        self.assertAlmostEqual(burn.duration, 1000.0 * (1.0 - math.exp(-0.2 / EXHAUST)) * EXHAUST, places=9)
        self.assertAlmostEqual(START - draft.trajectory.timeline[0].epoch.value, 0.5 * burn.duration, delta=1e-3)

    def test_the_control_point_moved(self):
        # An ellipse, either side of its perigee and past the half turn: the burn starts from the orbit's own place some
        # time earlier, from which a coast of that time comes back to the place the impulse had.
        for anomaly in (0.7, -0.05, 3.1, -3.12, 6.5):
            with self.subTest(anomaly=anomaly):
                scenario = hohmann(first=start(0.1, anomaly))
                draft = pb.finite_burns(scenario)
                moved = draft.trajectory.timeline[0]
                self.assertTrue(0.0 < START - moved.epoch.value < draft.burns[0].duration)
                self.assertRegex(draft.trajectory_text, r"epoch: 2026-01-01T23:\d\d:\d\d\.\d{1,3} TDB\n")
                self.assertLess(abs(moved.orbit.true_anomaly.value - anomaly), 1.0)  # no turn added
                self.assertEqual(moved.orbit.true_anomaly.free, False)
                back = Trajectory(
                    name="back", spacecraft="sat",
                    timeline=[moved, Arc("coast", "kepler", EndCondition(duration=START - moved.epoch.value))],
                )  # fmt: skip
                there = back.fly(scenario.universe, dense=False).arcs[0].end.x
                wanted = scenario.trajectory.fly(scenario.universe, dense=False).arcs[0].start.x
                self.assertLess(np.linalg.norm(np.asarray(there)[:3] - np.asarray(wanted)[:3]), 1e-6)

    def test_a_cartesian_control_point_moved(self):
        # A coast flown back from a state in Cartesian components, all free, where a burn starts (test 14).
        u = universe()
        coast = Arc("coast", "kepler", EndCondition(duration=10.0))
        orbit = Trajectory(name="orbit", spacecraft="sat", timeline=[start(0.1, 2.0), coast])
        at = orbit.fly(u, dense=False).arcs[0].start.x
        free = {n: tj.free(float(x), scale=1.0) for n, x in zip(("x", "y", "z", "vx", "vy", "vz"), at)}
        state = Control("burning", AdjustableEpoch(START, free=True, scale=10.0), tj.free(900.0, scale=1.0),
                           CartesianOrbit(center="Earth", frame="icrf", **free))  # fmt: skip
        timeline = [
            Arc("before", "kepler", EndCondition(duration=1500.0)),
            state,
            kick("kick", 0.3),
            Arc("after", "kepler", EndCondition(duration=2000.0)),
        ]
        t = Trajectory(name="held", spacecraft="sat", timeline=timeline)
        draft = pb.finite_burns(pb.Scenario(u, t, pb.Problem(name="none")))
        entries = {e.name: e for e in draft.trajectory.timeline}
        early = START - entries["burning"].epoch.value
        self.assertTrue(0.0 < early < draft.burns[0].duration)
        self.assertTrue(entries["burning"].orbit.x.free and entries["burning"].orbit.x.scale == 1.0)
        self.assertTrue(entries["burning"].epoch.free and entries["burning"].mass.free)
        # The coast before it starts where it did, and ends as much earlier.
        self.assertAlmostEqual(entries["before"].end.duration.value, 1500.0 - early, delta=1e-9)
        was, now = (t.fly(s, dense=False).arcs[0] for s, t in ((u, t), (u, draft.trajectory)))
        self.assertAlmostEqual(now.start.epoch - was.start.epoch, 0.0, delta=1e-6)
        off = np.asarray(now.start.x) - np.asarray(was.start.x)
        self.assertLess(np.linalg.norm(off[:3]), 2e-5)  # the draft's millimetre and micrometre a second, flown on
        # One whose components are not all free has no orbit to move along.
        held = state.copy()
        held.orbit = CartesianOrbit(center="Earth", frame="icrf", **{**free, "x": tj.fixed(free["x"].value)})
        timeline[1] = held
        fixed = Trajectory(name="held", spacecraft="sat", timeline=timeline)
        with self.assertRaisesRegex(ValueError, "a Cartesian state with its six components free"):
            pb.finite_burns(pb.Scenario(u, fixed, pb.Problem(name="none")))

    def test_the_momentum_turned_over(self):
        # At the apogee of a long ellipse, against the velocity and more than it: the axes of the state would turn over
        # in the burn (test 14).
        speed = math.sqrt(GM / R1 * 0.04**2 / 1.96)  # the apogee's, e = 0.96, 343 000 km from the Earth: 0.22 km/s
        first = start(0.96, math.pi)
        law = SphericalLaw(frame="tnw", in_plane=tj.free(math.pi, scale=0.02), out_of_plane=tj.fixed(0.1))
        back = Impulse("back", delta_v=1.5 * speed, law=law, thruster="main")
        after = Arc("after", "kepler", EndCondition(duration=2000.0))
        t = Trajectory(name="back", spacecraft="sat", timeline=[first, back, after])
        scenario = pb.Scenario(universe(), t, pb.Problem(name="none"))
        draft = pb.finite_burns(scenario)
        (burn,) = draft.burns
        self.assertTrue(burn.turned_over)
        self.assertIn("  # It turns the orbital momentum over", draft.trajectory_text)
        self.assertAlmostEqual(burn.duration, 1000.0 * (1.0 - math.exp(-1.5 * speed / EXHAUST)) * EXHAUST, places=9)
        made = draft.trajectory.timeline[1].thrust.law
        self.assertEqual((made.frame, made.in_plane.free, made.in_plane.scale), ("icrf", True, 0.02))
        # Flown: the impulse's change of velocity, but for the Earth's pull on the way.
        flown, kicked = (s.trajectory.fly(s.universe, dense=False).arcs[0] for s in (draft, scenario))
        lost = GM / (R1 * 1.96 / 0.04) ** 2 * burn.duration
        change = np.asarray(flown.end.x)[3:] - np.asarray(kicked.end.x)[3:]
        self.assertLess(np.linalg.norm(change), lost)
        momenta = [np.cross(x[:3], x[3:]) for x in (np.asarray(flown.start.x), np.asarray(flown.end.x))]
        self.assertLess(momenta[0] @ momenta[1], 0.0)
        # The first burn of a Hohmann transfer does not, and keeps its law.
        self.assertFalse(pb.finite_burns(hohmann()).burns[0].turned_over)

    def test_the_solve(self):
        impulsive = hohmann().solve()
        self.assertTrue(impulsive.converged and impulsive.met)
        self.assertAlmostEqual(impulsive.objective, 1000.0 * math.exp(-(KICK1 + KICK2) / EXHAUST), delta=1e-4)
        losses = []
        for thrust in (1000.0, 2000.0):
            solution = pb.finite_burns(hohmann(thrust)).solve()
            self.assertTrue(solution.converged and solution.met, solution.stop)
            losses.append(impulsive.objective - solution.objective)
        print(f"  finite burns of 1 and 2 kN: {losses[0] * 1e3:.1f} and {losses[1] * 1e3:.1f} g more than impulses")
        # A burn costs more than its impulse, in the second order of its duration.
        self.assertGreater(losses[1], 0.0)
        self.assertAlmostEqual(losses[0] / losses[1], 4.0, delta=0.1)

    def test_the_mass_along_a_flight(self):
        """The mass at any time of a flown trajectory (spec 0037 section 3): the arc's on a coast, the propellant used
        at the thruster's rate in a burn; an arc whose engine goes on and off is an error, not a number."""
        u = universe()
        law = AlongTrackLaw()
        timeline = [
            start(),
            Arc("before", "kepler", EndCondition(duration=600.0)),
            Arc("burn", "kepler", EndCondition(duration=900.0), thrust=ArcThrust(thruster="main", law=law)),
            Arc("after", "kepler", EndCondition(duration=600.0)),
        ]
        t = Trajectory(name="burn", spacecraft="sat", timeline=timeline)
        flight = t.fly(u)
        times = [START + s for s in (0.0, 300.0, 600.0, 900.0, 1400.0, 1500.0, 2000.0)]
        mass = flight.value({"mass": "mass"}, times)["mass"]
        rate = 1.0 / EXHAUST  # 1 kN over the exhaust speed [kg/s]
        np.testing.assert_allclose(
            mass, [1000.0 - rate * s for s in (0.0, 0.0, 0.0, 300.0, 800.0, 900.0, 900.0)], rtol=1e-12
        )
        (half,) = flight.crossings({"half": f"mass = {1000.0 - 450.0 * rate!r} kg"})
        self.assertLess(abs((half.epoch - START) - 1050.0), 2e-3)
        self.assertFalse(half.rising)
        timeline[2] = Arc(
            "burn", "kepler", EndCondition(duration=20000.0),
            thrust=ArcThrust(thruster="main", law=law, fraction=0.5, axes="icrf"),
        )  # fmt: skip
        t = Trajectory(name="burn", spacecraft="sat", timeline=timeline)
        u = universe(thrust=1.0)
        flight = t.fly(u)
        self.assertGreater(flight.arcs[1].switches, 0)
        # Spec 0041 (5): the engine's state at the origin, then at each switch, alternating; none where it never switches.
        engine = flight.arcs[1].engine
        self.assertEqual(len(engine), flight.arcs[1].switches + 1)
        self.assertEqual(engine[0][0], flight.arcs[1].start.epoch)
        self.assertTrue(all(a[1] != b[1] for a, b in zip(engine, engine[1:])))
        self.assertTrue(all(a[0] < b[0] for a, b in zip(engine, engine[1:])))
        self.assertEqual((flight.arcs[0].engine, flight.arcs[2].engine), ([], []))
        with self.assertRaisesRegex(lunorbit.Error, "its arc's engine goes on and off"):
            flight.value({"mass": "mass"}, [START + 5000.0])
        self.assertEqual(flight.value({"mass": "mass"}, [START + 100.0])["mass"][0], 1000.0)

    def test_refusals(self):
        def refused(message, scenario):
            with self.assertRaisesRegex(ValueError, message):
                pb.finite_burns(scenario)

        counted = hohmann()
        problem = counted.problem
        problem.objective = pb.Objective.from_line("minimise delta_v")
        refused("the objective delta_v counts impulses alone",
                pb.Scenario(counted.universe, counted.trajectory, problem))  # fmt: skip
        bounded = hohmann()
        problem = bounded.problem
        problem.constraints = [pb.Constraint.from_line("small", "delta_v <= 300 m/s @ kick1.end")]
        refused("the constraint small is on an impulse's delta_v",
                pb.Scenario(bounded.universe, bounded.trajectory, problem))  # fmt: skip
        coast = Arc("transfer", "kepler", EndCondition(duration=TRANSFER))
        last = kick("kick2", KICK2)
        refused("kick1 names no thruster", hohmann(entries=[start(), kick("kick1", KICK1, None), coast, last]))
        refused("transfer lasts 100 s, less than", hohmann(thrust=100.0, coast=100.0))
        state = CartesianOrbit(center="Earth", frame="icrf", x=R1, y=0.0, z=0.0, vx=0.0, vy=7.5, vz=0.0)
        refused("the burn at start starts from the control point itself",
                hohmann(first=Control("start", START, 1000.0, state)))  # fmt: skip
        drop = Impulse("stage", mass_drop=50.0)
        only = [start(), coast, drop, Arc("kick2", "kepler", EndCondition(duration=10.0))]
        refused("the trajectory has no impulse with a delta v", hohmann(entries=only))
        refused("kick1 with 1000 N does not reach the orbit of its impulse", hohmann(specific_impulse=10.0))
        # A drop beside the burns stays an impulse.
        kept = hohmann(entries=[start(), kick("kick1", KICK1), coast, drop,
                                Arc("wait", "kepler", EndCondition(duration=600.0)), last])  # fmt: skip
        draft = pb.finite_burns(kept)
        self.assertEqual([e.name for e in draft.trajectory.timeline if e.type == "impulse"], ["stage"])
        self.assertAlmostEqual(draft.burns[1].mass_before, draft.burns[0].mass_after - 50.0, places=9)

    def test_impulses_kept(self):
        """Another vehicle's burn stays an impulse (`keep`), with a thruster or without; the others are flown."""
        coast = Arc("transfer", "kepler", EndCondition(duration=tj.free(TRANSFER, scale=10.0)))
        for thruster in ("main", None):
            with self.subTest(thruster=thruster):
                given = hohmann(entries=[start(), kick("kick1", KICK1, thruster), coast, kick("kick2", KICK2)])
                draft = pb.finite_burns(given, keep=["kick1"])
                kinds = {e.name: e.type for e in draft.trajectory.timeline}
                self.assertEqual((kinds["kick1"], kinds["kick2"]), ("impulse", "flight"))
                self.assertEqual([b.name for b in draft.burns], ["kick2"])
                # The burn starts from the mass that the impulse left: all of it where it names no thruster.
                after = 1000.0 * math.exp(-KICK1 / (9.80665e-3 * 320.0)) if thruster else 1000.0
                self.assertAlmostEqual(draft.burns[0].mass_before, after, places=6)
                solution = draft.solve()
                self.assertTrue(solution.converged)
                kept = next(e for e in solution.trajectory.timeline if e.name == "kick1")
                self.assertAlmostEqual(kept.delta_v.value, KICK1, delta=2e-3)
        with self.assertRaisesRegex(ValueError, "keep names kick3, and the trajectory's impulses"):
            pb.finite_burns(hohmann(), keep=["kick3"])
        with self.assertRaisesRegex(ValueError, "no impulse with a delta v to fly"):
            pb.finite_burns(hohmann(), keep=["kick1", "kick2"])


if __name__ == "__main__":
    unittest.main()
