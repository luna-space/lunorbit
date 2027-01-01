# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""What a document says, Python takes (spec 0042 section 4.10): a field given as its key holds it in a document, a
constraint by its name, a scenario and an answer flown, a solve with nothing free, a determination's span by its
length and its fixes from an orbit, and a printed form for every public class."""

import importlib
import inspect
import keyword
import math
import os
import pathlib
import unittest

import numpy as np

import lunorbit as lo
from lunorbit import od, products
from lunorbit import problem as pb
from lunorbit import trajectory as tr
from lunorbit.orbits import KeplerianOrbit

SOURCE = pathlib.Path(os.environ.get("LUNORBIT_SOURCE_DIR", pathlib.Path(__file__).resolve().parents[2]))
SCENARIO = SOURCE / "examples" / "scenario"
ORBIT = SCENARIO / "orbit"
START = lo.Epoch("2026-03-01T00:00:00Z")
MASS = 150.0


def orbit(**changed):
    elements = dict(semi_major_axis=6878.0, eccentricity=0.001, inclination=math.radians(97.5), node=0.3,
                    argument_of_perigee=0.0, true_anomaly=0.0)
    return KeplerianOrbit(center="Earth", frame="icrf", **{**elements, **changed})


def described(value, seen):
    """Every object with a field table under a document, itself first."""
    if hasattr(type(value), "table") and hasattr(value, "to_dict"):
        document = value.to_dict()
        if isinstance(document, str):  # a constraint is a line
            return seen
        seen.append(value)
        for key in document:
            described(getattr(value, key + "_" * keyword.iskeyword(key), None), seen)
    elif not isinstance(value, (str, bytes, dict, np.ndarray)) and hasattr(value, "__iter__"):
        for entry in value:
            described(entry, seen)
    return seen


class Fields(unittest.TestCase):
    """(1): a field takes what its key holds in a document."""

    def test_quantities(self):
        of = orbit(semi_major_axis="6878 km", inclination="97.5 deg")
        self.assertEqual(of.semi_major_axis, tr.Adjustable(6878.0))
        self.assertAlmostEqual(float(of.inclination), math.radians(97.5), places=15)
        of.semi_major_axis = "7000 km in (6900 km, 7100 km) | 10 km"
        self.assertEqual(of.semi_major_axis, tr.Adjustable(7000.0, free=True, min=6900.0, max=7100.0, scale=10.0))
        of.semi_major_axis = 6900  # a number is the internal unit's, as it was
        self.assertEqual(float(of.semi_major_axis), 6900.0)

    def test_entries(self):
        burn = tr.Impulse("burn", "10 m/s in (0 m/s, 100 m/s) | 1 m/s", law="along_track", mass_drop="2 kg")
        self.assertEqual(burn.delta_v, tr.Adjustable(0.01, free=True, min=0.0, max=0.1, scale=0.001))
        self.assertEqual(float(burn.mass_drop), 2.0)
        burn.delta_v = "20 m/s"
        self.assertEqual(burn.delta_v, tr.Adjustable(0.02))
        burn.delta_v = None
        self.assertIsNone(burn.delta_v)
        start = tr.Control("start", "2026-03-01T00:00:00 TDB in (, 2026-03-02T00:00:00 TDB)", "500 kg", orbit())
        self.assertEqual(float(start.mass), 500.0)
        self.assertTrue(start.epoch.free)
        self.assertEqual(start.epoch.max, lo.Epoch("2026-03-02T00:00:00 TDB"))
        self.assertEqual(start, tr.Control("start", start.epoch, 500.0, orbit().to_dict() | {"type": "keplerian"}))

    def test_a_problem_in_its_lines(self):
        p = pb.Problem(name="raise", objective="minimise epoch @ burn.start",
                       constraints={"up": "Earth.radius = 7000 km @ after.end | 1 m",
                                    "high": "Earth.height(itrf) >= 500 km over after"})
        self.assertEqual(p.objective, pb.Objective.from_line("minimise epoch @ burn.start"))
        self.assertEqual([c.name for c in p.constraints], ["up", "high"])
        self.assertEqual(p.constraints[0], pb.Constraint.from_line("up", "Earth.radius = 7000 km @ after.end | 1 m"))
        self.assertEqual(p.constraints["high"], p.constraints[1])
        p.constraints["up"].equal = 7050.0  # the problem's own
        self.assertEqual(float(p.constraints[0].equal), 7050.0)
        self.assertIn("up", p.constraints)
        with self.assertRaisesRegex(KeyError, "no constraint named 'upp' .defined: up, high.; did you mean 'up'"):
            p.constraints["upp"]
        p.constraints = {"up": "Earth.radius = 7100 km @ after.end"}
        self.assertEqual([float(c.equal) for c in p.constraints], [7100.0])

    def test_every_field_of_the_documents(self):
        """Each described object of the example documents, built again from its fields as the document writes them."""
        s = pb.Scenario.load(SCENARIO / "scenario.yaml")
        uni = lo.Universe.load(ORBIT / "universe.yaml")
        found = described([s.universe, s.trajectory, s.problem, uni, tr.Trajectory.load(ORBIT / "burns.yaml", uni)], [])
        self.assertGreater(len({type(v) for v in found}), 20)
        for value in found:
            with self.subTest(type=type(value).__name__):
                fields = {k + "_" * keyword.iskeyword(k): v for k, v in value.to_dict().items() if hasattr(value, k)}
                self.assertEqual(type(value)(**fields), value)
                again = type(value)()
                for key, v in fields.items():
                    setattr(again, key, v)
                self.assertEqual(again, value)

    def test_refusals(self):
        with self.assertRaisesRegex(ValueError, "KeplerianOrbit: semi_major_axis: .*'deg' is an angle, expected a le"):
            orbit(semi_major_axis="7000 deg")
        entry = tr.Impulse("burn", 0.01, law="along_track")
        with self.assertRaisesRegex(ValueError, "TimelineEntry: delta_v: .*unit 'km' is a length"):
            entry.delta_v = "10 km"
        with self.assertRaisesRegex(ValueError, "Impulse: delta_v: "):
            tr.Impulse("burn", "fast")
        with self.assertRaisesRegex(ValueError, "Problem: constraints.up: at 7: unknown choice 'radios'"):
            pb.Problem(constraints={"up": "Earth.radios = 7000 km @ after.end"})
        with self.assertRaisesRegex(ValueError, "constraints.a: .*; constraints.b: "):
            pb.Problem(constraints={"a": "Earth.radios = 1 km @ x.end", "b": "nothing"})
        # A field whose key holds a plain number in a document takes no text, there as here.
        uni = lo.Universe.load(ORBIT / "universe.yaml")
        with self.assertRaisesRegex(TypeError, "cannot take 'much'"):
            uni.dynamics["leo"].forces[1].degree = "much"


class Flown(unittest.TestCase):
    """(3) and (4): a scenario and its answer flown, a solve with nothing free."""

    def setUp(self):
        self.scenario = pb.Scenario.load(SCENARIO / "scenario.yaml")

    def test_flown(self):
        s = self.scenario
        np.testing.assert_array_equal(s.fly().end.x, s.trajectory.fly(s.universe).end.x)
        answer = s.solve()
        flown = answer.fly(rtol=1e-11)
        np.testing.assert_array_equal(flown.end.x, answer.trajectory.fly(answer.universe, rtol=1e-11).end.x)
        self.assertTrue(answer.met)

    def test_nothing_free(self):
        s = self.scenario
        t = s.trajectory.copy()
        for entry in t.timeline:
            if entry.delta_v is not None:
                entry.delta_v = float(entry.delta_v)
            if entry.end is not None:
                entry.end = f"{float(entry.end.duration)} s"
        met = lo.solve(s.universe, t, pb.Problem(constraints={"up": "Earth.radius >= 6000 km @ kick.end"}))
        self.assertEqual((met.stop, met.converged, met.met), ("converged", True, True))
        for line in ("Earth.radius = 8000 km @ kick.end", "Earth.radius >= 8000 km @ kick.end"):
            missed = lo.solve(s.universe, t, pb.Problem(constraints={"up": line}))
            self.assertEqual((missed.stop, missed.converged, missed.met), ("infeasible", False, False))
            self.assertGreater(missed.row("constraints.up").violation, 1.0)


class Determined(unittest.TestCase):
    """(5): an orbit's own fixes, and the span by its length."""

    @classmethod
    def setUpClass(cls):
        cls.uni = lo.Universe.load(ORBIT / "universe.yaml")
        cls.flight = lo.propagate(cls.uni, orbit(), START, lo.DAY / 4, mass=MASS)
        cls.grid = lo.time.grid(START, START + lo.DAY / 4, step=60.0)

    def fit(self, fixes, end=lo.DAY / 4):
        return od.estimate(self.uni, START, end, fixes, mass=MASS)

    def test_a_flight_s(self):
        fixes = od.fixes_of(self.flight, self.grid, sigma_r=1e-3)
        self.assertEqual(len(fixes), 361)
        self.assertIsNone(fixes.velocities)
        fit = self.fit(fixes)
        self.assertLess(np.abs(fit.x0 - self.flight.start.x)[:3].max(), 1e-6)
        for end in ("6 h", START + lo.DAY / 4, str(START + lo.DAY / 4)):
            np.testing.assert_array_equal(self.fit(fixes, end).x0, fit.x0)
        later = START + 1.5 * (lo.DAY / 4) - 1.0
        np.testing.assert_allclose(fit.predict("3 h").state(later), fit.predict(later).state(later), atol=1e-9)
        with self.assertRaisesRegex(TypeError, "need `epochs`"):
            od.fixes_of(self.flight)

    def test_a_length_is_its_seconds(self):
        """A flight of '6 h' ends where one of 21600 s does, at the start's epoch plus that."""
        for end in ("6 h", "0.25 d"):
            flight = lo.propagate(self.uni, orbit(), START, end, mass=MASS)
            self.assertEqual(flight.end.epoch, self.flight.end.epoch)
            np.testing.assert_array_equal(flight.state(START + lo.DAY / 4), self.flight.state(START + lo.DAY / 4))

    def test_a_message_s(self):
        for frame in ("GCRF", "ITRF"):
            message = products.oem(self.flight, object_name="A", originator="B", frame=frame)
            fixes = od.fixes_of(message, universe=self.uni, sigma_r=1e-3, sigma_v=1e-6, velocities=True)
            self.assertEqual(len(fixes), 361)
            self.assertEqual(fixes.velocities.shape, (361, 3))
            self.assertLess(np.abs(self.fit(fixes).x0 - self.flight.start.x)[:3].max(), 1e-6)
            between = od.fixes_of(message, lo.time.grid(START + 30.0, START + 600.0, step=60.0), universe=self.uni)
            there = self.flight.state(between.epochs, center="Earth", axes="itrf")
            self.assertLess(np.abs(between.positions - there[:, :3]).max(), 1e-6)
        with self.assertRaisesRegex(TypeError, "needs `universe`"):
            od.fixes_of(message)

    def test_eme2000(self):
        """A message in EME2000 is the same one in the GCRF turned by the frame bias, 23 mas."""
        message = products.oem(self.flight, object_name="A", originator="B")
        direct = od.fixes_of(message, universe=self.uni).positions
        text = message.write(epoch_digits=9).replace("GCRF", "EME2000")
        named = od.fixes_of(products.Oem.read(text), universe=self.uni).positions
        off = np.linalg.norm(named - direct, axis=1) / np.linalg.norm(direct, axis=1)
        self.assertLess(off.max(), math.radians(23.148e-3 / 3600.0))
        self.assertGreater(off.max(), math.radians(23.0e-3 / 3600.0))

    def test_refusals(self):
        fixes = od.fixes_of(self.flight, self.grid, sigma_r=1e-3)
        with self.assertRaisesRegex(lo.Error, r"fix 61 at .* is outside the arc, .* to .*fixes.within\( start, end \)"):
            self.fit(fixes, lo.HOUR)
        self.assertTrue(self.fit(fixes.within(START, START + lo.HOUR), lo.HOUR).converged)
        with self.assertRaisesRegex(ValueError, "'6 hh' is no epoch and no duration: "):
            self.fit(fixes, "6 hh")
        with self.assertRaisesRegex(ValueError, "'2026-03-01T06:00:00' is not an epoch"):
            self.fit(fixes, "2026-03-01T06:00:00")


class Printed(unittest.TestCase):
    """(6): what an object prints says what it is."""

    def test_every_public_class(self):
        bare = []
        for name in ("", ".time", ".universe", ".trajectory", ".events", ".orbits", ".problem", ".transfer", ".od",
                     ".plan", ".products", ".model", ".data"):
            try:
                module = importlib.import_module("lunorbit" + name)
            except ImportError as e:
                self.assertIn("LUNORBIT_TRANSFER_DESIGN", str(e))  # a build without the transfer design
                continue
            for key in getattr(module, "__all__", dir(module)):
                value = getattr(module, key)
                if inspect.isclass(value) and value.__module__.startswith("lunorbit") and not key.startswith("_"):
                    if value.__repr__ in (object.__repr__, BaseException.__repr__) and not issubclass(value, Exception):
                        bare.append(f"lunorbit{name}.{key}")
        self.assertEqual(bare, [])

    def test_a_few(self):
        uni = lo.Universe.load(ORBIT / "universe.yaml")
        flight = lo.propagate(uni, orbit(), START, 600.0, mass=MASS)
        self.assertRegex(repr(flight.end),
                         r"^FlightEnd\(epoch=2026-03-01T00:1\d:\d\d\S* (UTC|TDB), x=\[.*\], mass=150\)$")
        fixes = od.fixes_of(flight, lo.time.grid(START, START + 600.0, step=60.0), sigma_r=2e-3)
        self.assertRegex(repr(fixes), r"^FixSet\(epochs=<11, .* GPS to .* GPS>, sigma_r=0.002, sigma_v=0\)$")
        scenario = pb.Scenario.load(SCENARIO / "scenario.yaml")
        self.assertEqual(repr(scenario.variables()[1]),
                         "Variable(path='timeline.kick.delta_v', value=0.01, min=0, max=0.1, scale=0.001)")


if __name__ == "__main__":
    unittest.main()
