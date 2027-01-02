# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""What a day's use asks (spec 0042 section 4.9): a name alone where names are taken, documents' objects copied and
pickled, a state flown as it is, a flight about its own centre and outside its span, two orbits compared along the
track, what is printed. The epoch's spellings are test_time.py's."""

import copy
import math
import multiprocessing
import os
import pathlib
import pickle
import unittest

import numpy as np

import lunorbit as lo
from lunorbit import events, orbits
from lunorbit.orbits import CartesianOrbit, KeplerianOrbit
from lunorbit.problem import ArcPoint, Constraint, Objective, Scenario
from lunorbit.trajectory import Adjustable, Trajectory, free

SOURCE = pathlib.Path(os.environ.get("LUNORBIT_SOURCE_DIR", pathlib.Path(__file__).resolve().parents[2]))
SCENARIO = SOURCE / "examples" / "scenario"
ORBIT = SCENARIO / "orbit"
START = lo.Epoch("2026-03-01T00:00:00Z")
MASS = 150.0


def orbit(**changed):
    elements = dict(semi_major_axis=6878.0, eccentricity=0.001, inclination=math.radians(97.5), node=0.3,
                    argument_of_perigee=0.0, true_anomaly=0.0)
    return KeplerianOrbit(center="Earth", frame="icrf", **{**elements, **changed})


def end_of(job):
    """A study's one flight, in a process of its own: the universe and the orbit come pickled."""
    universe, start, until = job
    return lo.propagate(universe, start, START, until, mass=MASS).end.x


class Leo(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.uni = lo.Universe.load(ORBIT / "universe.yaml")
        cls.flight = lo.propagate(cls.uni, orbit(), START, lo.DAY / 2, mass=MASS)


class Names(Leo):
    """(1): one name alone is that one, not its letters."""

    def test_a_station(self):
        found = events.contacts(self.flight, "kiruna")
        self.assertGreater(len(found), 0)
        self.assertEqual(found, events.contacts(self.flight, ["kiruna"]))
        self.assertEqual(events.contacts(self.flight, "kiruna", "Moon"),
                         events.contacts(self.flight, ["kiruna"], ["Moon"]))
        with self.assertRaisesRegex(ValueError, "no station kirna in the universe"):
            events.contacts(self.flight, "kirna")

    def test_an_occulter(self):
        found = events.eclipses(self.flight, "Earth")
        self.assertGreater(len(found), 0)
        self.assertEqual(found, events.eclipses(self.flight, ["Earth"]))

    def test_the_occulters_the_universe_has(self):
        """Left out, the Earth and the Moon are those of them the universe has."""
        u = self.uni.copy()
        u.dynamics["leo"].forces = [f for f in u.dynamics["leo"].forces if getattr(f, "body", "") != "Moon"]
        u.bodies = [b for b in u.bodies if b.name != "Moon"]
        flight = lo.propagate(u, orbit(), START, lo.DAY / 8, mass=MASS)
        self.assertEqual(events.eclipses(flight), events.eclipses(flight, "Earth"))


class Copies(Leo):
    """(2): copied and pickled as Python's own objects are."""

    def same(self, value):
        for other in (copy.copy(value), copy.deepcopy(value), pickle.loads(pickle.dumps(value))):
            self.assertIsInstance(other, type(value))
            self.assertEqual(other, value)
            self.assertIsNot(other, value)
        return pickle.loads(pickle.dumps(value))

    def test_values_and_orbits(self):
        self.same(Adjustable(7000.1, free=True, min=6900.0, scale=100.0))
        self.same(orbit(semi_major_axis=free(6878.1, 6800.0, 7000.0), inclination=1.0 / 3.0))
        self.same(CartesianOrbit.of([7000.1, 1e-17, -0.0, 0.1, 7.5, 1.0 / 3.0], center="Earth"))
        changed = copy.deepcopy(start := orbit())
        changed.semi_major_axis = 7000.0
        self.assertEqual(start, orbit())

    def test_a_universe_s_parts(self):
        for part in (self.uni.bodies["Earth"], self.uni.axes["itrf"], self.uni.stations["kiruna"],
                     self.uni.spacecraft["sat"], self.uni.dynamics["leo"], *self.uni.dynamics["leo"].forces):
            self.same(part)

    def test_documents(self):
        u = self.same(self.uni)
        np.testing.assert_array_equal(lo.propagate(u, orbit(), START, lo.DAY / 2, mass=MASS).end.x,
                                      self.flight.end.x)
        burns = Trajectory.load(ORBIT / "burns.yaml", self.uni)
        self.same(burns)
        self.same(burns.timeline[0])

    def test_a_problem_and_a_scenario(self):
        s = Scenario.load(SCENARIO / "scenario.yaml")
        self.same(s.problem)
        self.same(Constraint.from_line("apogee", "Earth.radius = 7178 km @ drift.end"))
        self.same(Objective.from_line("minimise mass @ drift.end"))
        self.same(ArcPoint("drift", "end"))
        for other in (copy.copy(s), copy.deepcopy(s), pickle.loads(pickle.dumps(s))):
            self.assertEqual((other.universe, other.trajectory, other.problem), (s.universe, s.trajectory, s.problem))
        self.assertEqual(pickle.loads(pickle.dumps(s)).solve().stop, s.solve().stop)

    def test_a_flight(self):
        with self.assertRaisesRegex(TypeError, "pickle its trajectory and its universe"):
            pickle.dumps(self.flight)

    def test_a_study_in_processes(self):
        jobs = [(self.uni, orbit(true_anomaly=0.1 * k), lo.HOUR) for k in range(3)]
        with multiprocessing.get_context("spawn").Pool(2) as pool:
            there = pool.map(end_of, jobs)
        np.testing.assert_array_equal(there, [end_of(job) for job in jobs])


class States(Leo):
    """(4) and (5): a flight's state is flown on as it is."""

    def test_flown_on(self):
        half = START + lo.DAY / 4
        x = self.flight.state(half)
        np.testing.assert_array_equal(x, self.flight.state(half, center="Earth"))
        on = lo.propagate(self.uni, x, half, lo.DAY / 4, mass=MASS)
        self.assertLess(np.abs((on.end.x - self.flight.end.x)[:3]).max(), 1e-6)
        said = lo.propagate(self.uni, CartesianOrbit.of(x, center="Earth"), half, lo.DAY / 4, mass=MASS)
        np.testing.assert_array_equal(on.end.x, said.end.x)
        np.testing.assert_array_equal(
            lo.propagate(self.uni, list(x), half, lo.DAY / 4, mass=MASS, dynamics="leo").end.x, on.end.x)

    def test_refusals(self):
        with self.assertRaisesRegex(ValueError, "a state is 6 numbers: got 3"):
            lo.propagate(self.uni, [7000.0, 0.0, 0.0], START, 60.0, mass=MASS)
        with self.assertRaisesRegex(lo.Error, "no UniverseDynamics named 'loe'"):
            lo.propagate(self.uni, self.flight.end.x, START, 60.0, mass=MASS, dynamics="loe")

    def test_several_centres(self):
        u = self.uni.copy()
        about = copy.deepcopy(u.dynamics["leo"])
        about.name, about.center, about.parameters = "moon", "Moon", []
        about.forces = [lo.universe.PointMass(body="Moon"), lo.universe.ThirdBody(body="Earth")]
        u.dynamics.append(about)
        text = self.flight.trajectory.write() + (
            "  - name: about_moon\n    type: flight\n    dynamics: moon\n    end: 1 h\n")
        flight = Trajectory.read(text, u).fly(u)
        with self.assertRaisesRegex(TypeError, r"several centres \(Earth, Moon\): give center="):
            flight.state(START)
        self.assertEqual(flight.state(START, center="Moon").shape, (6,))


class LargestStep(Leo):
    """Spec 0042 section 4.13 (1): a flight's steps held below a length."""

    def test_flights(self):
        held = lo.propagate(self.uni, orbit(), START, lo.HOUR, mass=MASS, max_step=20.0)
        free = lo.propagate(self.uni, orbit(), START, lo.HOUR, mass=MASS)
        self.assertFalse(np.array_equal(held.end.x, free.end.x))
        self.assertLess(np.abs(held.end.x - free.end.x)[:3].max(), 1e-6)
        np.testing.assert_array_equal(held.trajectory.fly(self.uni, max_step=20.0).end.x, held.end.x)
        # The partials are flown at the flight's own steps: the same state.
        scenario = Scenario(self.uni, held.trajectory)
        np.testing.assert_array_equal(scenario.fly(max_step=20.0, partials=True).end.x, held.end.x)
        np.testing.assert_array_equal(scenario.solve(max_step=20.0).fly(max_step=20.0).end.x, held.end.x)

    def test_refused(self):
        for step in (0.0, -60.0, math.inf):
            with self.subTest(step=step), self.assertRaisesRegex(lo.Error, "max_step .*a positive number of seconds"):
                lo.propagate(self.uni, orbit(), START, lo.HOUR, mass=MASS, max_step=step)


class Span(Leo):
    """(6): which dynamics, its span, and where the arc starts."""

    def test_outside_and_out_of_it(self):
        span = (r"the span of its dynamics 'leo', 2026-02-27T00:00:00\.0+ TDB to 2026-03-08T00:00:00\.0+ TDB")
        with self.assertRaisesRegex(
                lo.Error, r"timeline\.orbit: the arc starts at 2030-01-01T00:00:00\.0+ TDB, outside " + span):
            lo.propagate(self.uni, orbit(), "2030-01-01T00:00:00 TDB", lo.DAY, mass=MASS)
        for end in (lo.DAY, "Earth.radius = 6378 km"):  # to an epoch outside it, and to an event never met inside it
            with self.assertRaisesRegex(
                    lo.Error, r"timeline\.orbit: the arc starts at 2026-03-07T12:00:00\.0+ TDB and leaves " + span):
                lo.propagate(self.uni, orbit(), "2026-03-07T12:00:00 TDB", end, mass=MASS)

    def test_no_number(self):
        with self.assertRaisesRegex(ValueError, "a state is 6 finite numbers: got nan"):
            lo.propagate(self.uni, [7000.0, 0.0, 0.0, 0.0, np.nan, 0.0], START, lo.DAY, mass=MASS)
        # At the Earth's centre: the forces there are none.
        with self.assertRaisesRegex(lo.Error, r"timeline\.orbit: the arc from .* cannot be flown: its state, or a "
                                              "force on it, is not a finite number"):
            lo.propagate(self.uni, [0.0, 0.0, 0.0, 1.0, 0.0, 0.0], START, lo.DAY, mass=MASS)


class Texts(Leo):
    """(9): a text that does not read says why, wherever it is given."""

    def test_an_epoch(self):
        bare = "2026-03-01T06:00:00"
        why = f"'{bare}' is not an epoch: .* SCALE one of UTC, TAI, TT, TDB, GPS"
        for call in (lambda: lo.propagate(self.uni, orbit(), bare, lo.DAY, mass=MASS),
                     lambda: lo.propagate(self.uni, orbit(), START, bare, mass=MASS),
                     lambda: self.flight.state(bare),
                     lambda: self.flight.value("Earth.radius", bare),
                     lambda: self.uni.state("Moon", bare, center="Earth"),
                     lambda: lo.universe.Span(start=bare, end=START)):
            with self.assertRaisesRegex(ValueError, why):
                call()
        with self.assertRaisesRegex(ValueError, "epoch 1 of 2: " + why):
            self.flight.state([str(START), bare])
        with self.assertRaisesRegex(ValueError, "invalid calendar date"):
            self.flight.state("2026-13-01T00:00:00 UTC")

    def test_an_end(self):
        for end, why in (("Earth.altitude = 0 km", "at 1: unknown choice 'altitude'"), ("3 days", "at 1: .*'days'"),
                         ("nonsense", "unknown choice 'nonsense' .one of: apogee, perigee")):
            with self.assertRaisesRegex(ValueError, f"propagate: until: '{end}' is no arc's end: .*{why[6:]}"):
                lo.propagate(self.uni, orbit(), START, end, mass=MASS)
        with self.assertRaisesRegex(ValueError, "TimelineEntry: end: .*unknown choice 'nonsense'"):
            lo.trajectory.TimelineEntry(name="a", type="flight", dynamics="leo", end="nonsense")
        entry = lo.trajectory.TimelineEntry(name="a", type="flight", dynamics="leo", end="3 d")
        with self.assertRaisesRegex(ValueError, "TimelineEntry: end: .*unknown choice 'nonsense'"):
            entry.end = "nonsense"
        with self.assertRaisesRegex(TypeError, "TimelineEntry: end: cannot take 3.5"):
            entry.end = 3.5
        with self.assertRaises(TypeError):
            entry.name = None
        entry.end = "4 d"
        self.assertEqual(entry.end, lo.trajectory.EndCondition("4 d"))
        entry.end = None
        self.assertIsNone(entry.end)

    def test_a_number(self):
        with self.assertRaisesRegex(TypeError, r"^KeplerianOrbit: semi_major_axis: cannot take \[7000.0\]$"):
            lo.orbits.KeplerianOrbit(semi_major_axis=[7000.0])

    def test_what_reads_still_does(self):
        hour = lo.propagate(self.uni, orbit(), START, lo.HOUR, mass=MASS).end
        for end in ("1 h", str((START + lo.HOUR).tdb()), (START + lo.HOUR).tdb(), lo.trajectory.EndCondition("1 h")):
            at = lo.propagate(self.uni, orbit(), START, end, mass=MASS).end
            self.assertLess(abs(at.epoch - hour.epoch), 1e-4)
        self.assertLess(lo.propagate(self.uni, orbit(), START, "perigee", mass=MASS).end.epoch, START + 2 * lo.HOUR)


class AlongTheTrack(unittest.TestCase):
    """(7): R, T and N of a reference, and a state's difference along them."""

    def setUp(self):
        mu = 398600.4418
        rng = np.random.default_rng(20270101)
        elements = np.column_stack([rng.uniform(7e3, 4e4, 20), rng.uniform(0.0, 0.7, 20), rng.uniform(0.1, 3.0, 20),
                                    *(rng.uniform(-3.0, 3.0, 20) for _ in range(3))])
        self.x = orbits.state(elements, mu)
        self.elements, self.mu = elements, mu

    def test_axes(self):
        axes = orbits.rtn_axes(self.x)
        self.assertEqual(axes.shape, (20, 3, 3))
        np.testing.assert_allclose(axes @ axes.transpose(0, 2, 1), np.broadcast_to(np.eye(3), (20, 3, 3)), atol=1e-14)
        np.testing.assert_allclose(np.linalg.det(axes), 1.0, atol=1e-14)
        # The position along R; the velocity's radial part and its transverse one, h / r; no normal one.
        r, v = self.x[:, :3], self.x[:, 3:]
        radius = np.linalg.norm(r, axis=1)
        h = np.linalg.norm(np.cross(r, v), axis=1)
        np.testing.assert_allclose(np.einsum("nij,nj->ni", axes, r), np.outer(radius, [1.0, 0.0, 0.0]), atol=1e-10)
        along = np.einsum("nij,nj->ni", axes, v)
        np.testing.assert_allclose(along[:, 0], np.sum(r * v, axis=1) / radius, atol=1e-12)
        np.testing.assert_allclose(along[:, 1], h / radius, rtol=1e-13)
        np.testing.assert_allclose(along[:, 2], 0.0, atol=1e-13)
        np.testing.assert_array_equal(orbits.rtn_axes(self.x[3]), axes[3])
        with self.assertRaisesRegex(ValueError, "no orbit plane"):
            orbits.rtn_axes([7000.0, 0.0, 0.0, 1.0, 0.0, 0.0])

    def test_differences(self):
        # A little further on a circle: along T, and R the sagitta.
        angle = 1e-4
        a, b = (orbits.state([7000.0, 0.0, 1.0, 0.2, 0.0, u], self.mu) for u in (0.5, 0.5 + angle))
        d = orbits.rtn(b, a)
        np.testing.assert_allclose(d[:3], [7000.0 * (math.cos(angle) - 1.0), 7000.0 * math.sin(angle), 0.0], atol=1e-10)
        v = math.sqrt(self.mu / 7000.0)
        np.testing.assert_allclose(d[3:], [-v * math.sin(angle), v * (math.cos(angle) - 1.0), 0.0], atol=1e-13)
        # Rows against rows, against one reference, one state against many; lengths kept.
        y = self.x + 0.01
        many = orbits.rtn(y, self.x)
        self.assertEqual(many.shape, (20, 6))
        np.testing.assert_allclose(np.linalg.norm(many[:, :3], axis=1), 0.01 * math.sqrt(3.0), rtol=1e-9)
        np.testing.assert_array_equal(orbits.rtn(y[4], self.x[4]), many[4])
        np.testing.assert_array_equal(orbits.rtn(y, self.x[4])[4], many[4])
        np.testing.assert_array_equal(orbits.rtn(y[4], self.x)[4], many[4])
        with self.assertRaisesRegex(ValueError, "3 states and 20 references"):
            orbits.rtn(y[:3], self.x)


class Printed(Leo):
    """(8): a universe's short form, and a crossing one way."""

    def test_a_universe(self):
        self.assertEqual(
            repr(self.uni),
            "Universe('low-earth-orbit': bodies Earth, Moon, Sun; axes equator, itrf; stations kiruna, perth; "
            "spacecraft sat; dynamics leo)")
        self.assertEqual(repr(lo.Universe(name="bare")), "Universe('bare')")

    def test_perigees(self):
        line = "Earth.radial_velocity = 0 km/s"
        both = self.flight.crossings(line)
        up, down = (self.flight.crossings(f"{line} {way}") for way in ("rising", "falling"))
        self.assertGreater(len(up), 2)
        self.assertEqual([c.epoch for c in up], [c.epoch for c in both if c.rising])
        self.assertEqual([c.epoch for c in down], [c.epoch for c in both if not c.rising])
        self.assertEqual({c.function for c in up}, {line + " rising"})
        named = self.flight.crossings({"perigee": line + " rising", "apogee": line + " falling"})
        self.assertEqual([c.epoch for c in named], [c.epoch for c in both])
        self.assertTrue(all(c.rising == (c.function == "perigee") for c in named))


if __name__ == "__main__":
    unittest.main()
