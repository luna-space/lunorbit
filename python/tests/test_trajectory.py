# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The trajectory and the flight as objects (spec 0042 section 4.3, tests 1 to 6 and 11): the documents' methods, `fly`,
`propagate`, a flight's arcs by name, its state, mass and functions' values at epochs, on the guide's documents
(examples/scenario, examples/scenario/orbit). The crossings and the interval sets: test_flight_events.py."""

import json
import math
import os
import pathlib
import tempfile
import unittest

import numpy as np

import lunorbit as lo
from lunorbit.orbits import CartesianOrbit, KeplerianOrbit
from lunorbit.trajectory import Arc, ArcThrust, EndCondition, Flight, Trajectory, propagate

SOURCE = pathlib.Path(os.environ.get("LUNORBIT_SOURCE_DIR", pathlib.Path(__file__).resolve().parents[2]))
SCENARIO = SOURCE / "examples" / "scenario"
ORBIT = SCENARIO / "orbit"
START = lo.Epoch("2026-01-02T00:00:00 TDB")


def kick():
    """The guide's universe (the Earth with J2, a station) and its trajectory: a coast, a kick, a drift."""
    u = lo.Universe.load(SCENARIO / "universe.yaml")
    return u, Trajectory.load(SCENARIO / "trajectory.yaml", u)


def circle(frame="date", **changed):
    elements = dict(semi_major_axis=7000.0, eccentricity=0.001, inclination=math.radians(98.0), node=0.0,
                    argument_of_perigee=0.0, true_anomaly=0.0)
    return KeplerianOrbit(center="Earth", frame=frame, **{**elements, **changed})


class Documents(unittest.TestCase):
    """Test 1: the functions beside the trajectory as its methods."""

    def test_read_write_save_load(self):
        u, t = kick()
        text = (SCENARIO / "trajectory.yaml").read_text(encoding="utf-8")
        self.assertEqual(Trajectory.read(text, u), t)
        self.assertEqual(Trajectory.read(t.write(), u), t)
        with tempfile.TemporaryDirectory() as d:
            path = pathlib.Path(d) / "kick.yaml"
            t.save(path)
            self.assertEqual(path.read_text(encoding="utf-8"), t.write())
            self.assertEqual(Trajectory.load(path, u), t)
            with self.assertRaisesRegex(lo.Error, "no-such-folder"):
                t.save(pathlib.Path(d) / "no-such-folder" / "kick.yaml")
        with self.assertRaisesRegex(lo.Error, "kick.yaml:3"):
            Trajectory.read("schema_version: 2\nkind: trajectory\nnam: kick\n", u, file="kick.yaml")
        schema = json.loads((SOURCE / "schema" / "trajectory.schema.json").read_text(encoding="utf-8"))
        self.assertEqual(json.loads(Trajectory.schema()), schema)

    def test_check_plan_variables(self):
        u, t = kick()
        self.assertEqual(t.check(u), [])
        wrong = t.copy()
        wrong.timeline["coast"].dynamics = "j3"
        findings = wrong.check(u)
        self.assertEqual(len(findings), 1)
        self.assertIn("j3", findings[0])
        plan = t.plan()
        self.assertEqual([a.direction for a in plan.arcs], ["forward"] * 3)
        paths = [v.path for v in t.variables(u)]
        self.assertEqual(paths[:2], ["timeline.coast.end", "timeline.kick.delta_v"])
        moved_universe, moved = t.with_values(u, {"timeline.kick.delta_v": 0.02})
        self.assertEqual(moved.timeline["kick"].delta_v.value, 0.02)
        self.assertEqual(t.timeline["kick"].delta_v.value, 0.01)
        self.assertEqual(moved_universe, u)
        with self.assertRaisesRegex(ValueError, "no free value at 'timeline.kick.delta'"):
            t.with_values(u, {"timeline.kick.delta": 0.02})


class Flights(unittest.TestCase):
    """Tests 2, 4 and 6: the flight, its arcs, its state and its functions."""

    @classmethod
    def setUpClass(cls):
        cls.u, cls.t = kick()
        cls.flight = cls.t.fly(cls.u)

    def test_dense_or_its_ends_alone(self):
        bare = self.t.fly(self.u, dense=False)
        self.assertIsInstance(bare, Flight)
        self.assertTrue(self.flight.dense)
        self.assertFalse(bare.dense)
        for a, b in zip(self.flight.arcs, bare.arcs, strict=True):
            np.testing.assert_array_equal(a.end.x, b.end.x)
            self.assertEqual((a.name, a.end.epoch, a.end.mass), (b.name, b.end.epoch, b.end.mass))
        self.assertEqual(self.flight.trajectory, self.t)
        self.assertEqual(self.flight.universe, self.u)
        self.assertIn(f"Flight('kick', 3 arcs, {START} to {START + 3 * lo.HOUR})", repr(self.flight))
        self.assertIn("its ends alone", repr(bare))
        # What it was flown from is its own: the trajectory changed afterwards is another.
        changed = self.t.copy()
        changed.timeline["kick"].delta_v = 0.05
        self.assertEqual(self.flight.trajectory.timeline["kick"].delta_v.value, 0.01)

    def test_arcs_by_name(self):
        arcs = self.flight.arcs
        self.assertEqual(len(arcs), 3)
        self.assertEqual(arcs.names(), ["coast", "kick", "drift"])
        self.assertEqual(arcs["drift"].name, "drift")
        self.assertEqual(arcs[-1].name, "drift")
        self.assertEqual([a.name for a in arcs[:2]], ["coast", "kick"])
        # A slice's arcs are the flight's own, as the ones by number and by name: one object an arc while it is held.
        rest = arcs[1:]
        self.assertIs(rest[-1], arcs[-1])
        self.assertIs(rest[0], arcs["kick"])
        self.assertEqual([a.name for a in arcs[::-1]], [a.name for a in reversed(list(arcs))])
        self.assertIn("kick", arcs)
        self.assertNotIn("burn", arcs)
        with self.assertRaisesRegex(KeyError, "no arc named 'kik'.*did you mean 'kick'"):
            arcs["kik"]
        with self.assertRaises(IndexError):
            arcs[3]
        self.assertEqual(self.flight.start.epoch, START)
        self.assertEqual(self.flight.start.epoch, arcs["coast"].start.epoch)
        self.assertEqual(self.flight.end.epoch, arcs["drift"].end.epoch)
        self.assertEqual(self.flight.end.epoch - START, 3 * lo.HOUR)

    def test_state(self):
        coast, drift = self.flight.arcs["coast"], self.flight.arcs["drift"]
        # At an arc's ends the ends' states; an epoch at two arcs' boundary is the later arc's (after the kick).
        np.testing.assert_allclose(self.flight.state(START, center="Earth"), coast.start.x, rtol=0, atol=1e-9)
        np.testing.assert_allclose(self.flight.state(drift.end.epoch, center="Earth"), drift.end.x, rtol=0, atol=1e-9)
        np.testing.assert_allclose(self.flight.state(coast.end.epoch, center="Earth"), drift.start.x, rtol=0,
                                   atol=1e-9)
        # (4): the six component functions; one epoch is the row of many, a grid its epochs one by one (test 11).
        t = START + 1234.5
        one = self.flight.state(t, center="Earth", axes="date")
        self.assertEqual(one.shape, (6,))
        heads = [f"Earth.{c}(date)" for c in ("x", "y", "z", "vx", "vy", "vz")]
        np.testing.assert_array_equal(one, self.flight.value(heads, t))
        grid = lo.time.grid(START, START + 3 * lo.HOUR, count=37)
        rows = self.flight.state(grid, center="Earth", axes="date")
        self.assertEqual(rows.shape, (37, 6))
        np.testing.assert_array_equal(rows, self.flight.state(list(grid), center="Earth", axes="date"))
        for k in (0, 5, 36):
            np.testing.assert_array_equal(rows[k], self.flight.state(grid[k], center="Earth", axes="date"))
        self.assertEqual(self.flight.state(grid[:0], center="Earth").shape, (0, 6))
        # In axes that turn the velocity is relative to them: the central difference of the positions.
        h = 0.5
        before, at, after = (self.flight.state(t + s, center="Earth", axes="itrf") for s in (-h, 0.0, h))
        np.testing.assert_allclose((after[:3] - before[:3]) / (2.0 * h), at[3:], rtol=0, atol=1e-6)
        self.assertLess(abs(np.linalg.norm(at[3:]) - 7.5), 1.0)
        # The same position along either axes.
        self.assertAlmostEqual(np.linalg.norm(at[:3]), np.linalg.norm(one[:3]), delta=1e-9)

    def test_state_errors(self):
        with self.assertRaises(lo.Error) as raised:
            self.flight.state(START, center="Erth")
        self.assertEqual(str(raised.exception).count("Erth"), 1)  # said once, not for each component
        self.assertIn("Earth", str(raised.exception))
        with self.assertRaisesRegex(lo.Error, "is outside the flight"):
            self.flight.state(START - 60.0, center="Earth")
        with self.assertRaisesRegex(ValueError, "dense=True"):
            self.t.fly(self.u, dense=False).state(START, center="Earth")
        with self.assertRaisesRegex(ValueError, "'noon' is not an epoch"):
            self.flight.state("noon", center="Earth")

    def test_state_about_the_flight_s_own_centre(self):
        """Spec 0042 section 4.9 (5)."""
        grid = lo.time.grid(START, START + lo.HOUR, count=3)
        np.testing.assert_array_equal(self.flight.state(START), self.flight.state(START, center="Earth"))
        np.testing.assert_array_equal(self.flight.state(grid, axes="date"),
                                      self.flight.state(grid, center="Earth", axes="date"))

    def test_values(self):
        t = START + 600.0
        grid = lo.time.grid(START, START + lo.HOUR, count=7)
        a = self.flight.value("Earth.semi_major_axis", t)
        self.assertIsInstance(a, float)
        self.assertLess(abs(a - 7000.0), 15.0)
        many = self.flight.value("Earth.semi_major_axis", grid)
        self.assertEqual(many.shape, (7,))
        np.testing.assert_array_equal(many, [self.flight.value("Earth.semi_major_axis", e) for e in grid])
        heads = ["Earth.semi_major_axis", "Earth.inclination(date)", "kiruna.elevation"]
        row = self.flight.value(heads, t)
        self.assertEqual(row.shape, (3,))
        self.assertEqual(row[0], a)
        table = self.flight.value(heads, grid)
        self.assertEqual(table.shape, (7, 3))
        np.testing.assert_array_equal(table[:, 0], many)
        named = self.flight.value({"a": heads[0], "i": heads[1]}, grid)
        self.assertEqual(list(named), ["a", "i"])
        np.testing.assert_array_equal(named["i"], table[:, 1])
        self.assertEqual(self.flight.value({"a": heads[0]}, t), {"a": a})
        # At a point of the trajectory, which a flight without its steps answers too.
        line = "Earth.semi_major_axis @ kick.end"
        at_point = self.flight.value(line)
        bare = self.t.fly(self.u, dense=False)
        self.assertEqual(bare.value(line), at_point)
        self.assertEqual(bare.value({"a": line}), {"a": at_point})
        np.testing.assert_array_equal(bare.value([line, "mass @ drift.end"]), [at_point, bare.end.mass])
        with self.assertRaisesRegex(ValueError, "dense=True"):
            bare.value("Earth.semi_major_axis", t)
        with self.assertRaisesRegex(lo.Error, "'Earth.hight\\(itrf\\)': .*height"):
            self.flight.value("Earth.hight(itrf)", t)
        with self.assertRaisesRegex(lo.Error, "'Earth.height': .*axes"):
            self.flight.value("Earth.height", t)

    def test_mass(self):
        # The kick by the Hall thruster's rocket equation: the mass before it, after it, and at its epoch (after).
        kicked = self.flight.arcs["kick"]
        hall = self.u.spacecraft["sat"].thrusters["hall"]
        after = 500.0 * math.exp(-0.01 / (9.80665e-3 * hall.specific_impulse.value))
        self.assertAlmostEqual(kicked.end.mass, after, delta=1e-9)
        self.assertEqual(self.flight.mass(START), 500.0)
        self.assertEqual(self.flight.mass(kicked.end.epoch), kicked.end.mass)
        grid = lo.time.grid(START, START + 3 * lo.HOUR, count=7)
        np.testing.assert_array_equal(self.flight.mass(grid), [500.0] * 4 + [kicked.end.mass] * 3)


class Propagated(unittest.TestCase):
    """Test 3: one orbit flown from a state."""

    @classmethod
    def setUpClass(cls):
        cls.u, cls.t = kick()

    def test_the_trajectory_written_by_hand(self):
        flight = propagate(self.u, circle(), START, 2 * lo.HOUR, mass=500.0)
        by_hand = self.t.fly(self.u).arcs["coast"]
        np.testing.assert_array_equal(flight.end.x, by_hand.end.x)
        self.assertEqual(flight.arcs.names(), ["orbit"])
        self.assertEqual([e.name for e in flight.trajectory.timeline], ["start", "orbit"])
        self.assertEqual((flight.trajectory.spacecraft, flight.trajectory.timeline["orbit"].dynamics), ("sat", "j2"))
        self.assertIs(lo.propagate, lo.propagate)
        np.testing.assert_array_equal(lo.propagate(self.u, circle(), START, 2 * lo.HOUR).end.x, flight.end.x)
        # Its trajectory is a document that flies to the same bits.
        again = Trajectory.read(flight.trajectory.write(), self.u).fly(self.u)
        np.testing.assert_array_equal(again.end.x, flight.end.x)
        self.assertEqual(again.end.epoch, flight.end.epoch)

    def test_until(self):
        seconds = propagate(self.u, circle(), START, 7200.0)
        for until in (START + 7200.0, "2026-01-02T02:00:00 TDB", "2 h", EndCondition(duration=7200.0)):
            other = propagate(self.u, circle(), START, until)
            np.testing.assert_array_equal(other.end.x, seconds.end.x)
        apogee = propagate(self.u, circle(), START, "apogee")
        self.assertLess(abs(apogee.value("Earth.true_anomaly", apogee.end.epoch)) - math.pi, 1e-6)
        self.assertGreater(abs(apogee.value("Earth.true_anomaly", apogee.end.epoch)), 3.14)
        named = propagate(self.u, circle(), START, 600.0, name="parking", dynamics="j2", spacecraft="sat")
        self.assertEqual(named.arcs.names(), ["parking"])
        with self.assertRaisesRegex(lo.Error, "j3"):
            propagate(self.u, circle(), START, 600.0, dynamics="j3")
        with self.assertRaises(TypeError):
            propagate(self.u, circle(), START)

    def test_without_a_spacecraft(self):
        # A universe without one flies a ballistic orbit to the same bits; what needs one says so.
        alone = self.u.copy()
        alone.spacecraft = []
        flight = propagate(alone, circle(), START, 2 * lo.HOUR)
        np.testing.assert_array_equal(flight.end.x, propagate(self.u, circle(), START, 2 * lo.HOUR).end.x)
        self.assertEqual(flight.trajectory.spacecraft, "")
        self.assertNotIn("spacecraft", flight.trajectory.write())
        again = Trajectory.read(flight.trajectory.write(), alone).fly(alone)
        np.testing.assert_array_equal(again.end.x, flight.end.x)
        thrust = ArcThrust(thruster="hall")
        with self.assertRaisesRegex(lo.Error, "thruster 'hall' is a spacecraft's"):
            propagate(alone, circle(), START, 600.0, mass=500.0, thrust=thrust)

    def test_seconds_in_the_epoch_s_scale(self):
        # A length, a number of seconds or its text, is `epoch + seconds` in the epoch's own scale: from a UTC epoch
        # the flight ends at that UTC epoch, microseconds from as many seconds of TDB (the dynamics' time, which an
        # arc's duration counts).
        utc = lo.Epoch("2026-01-02T00:00:00 UTC")
        flight = propagate(self.u, circle(), utc, 3 * lo.DAY)
        self.assertEqual((flight.start.epoch, flight.end.epoch), (utc, utc + 3 * lo.DAY))
        grid = lo.time.grid(utc, utc + 3 * lo.DAY, step=lo.HOUR)
        self.assertEqual(flight.state(grid, center="Earth").shape, (73, 6))
        np.testing.assert_array_equal(flight.state(grid[-1], center="Earth"), flight.end.x)
        self.assertEqual(propagate(self.u, circle(), utc, "3 d").end.epoch, flight.end.epoch)
        in_tdb = propagate(self.u, circle(), utc, lo.trajectory.EndCondition("3 d"))
        apart = in_tdb.end.epoch - flight.end.epoch
        self.assertGreater(abs(apart), 1e-6)
        self.assertLess(abs(apart), 1e-3)
        back = propagate(self.u, circle(), utc, lo.HOUR, backward=True)
        self.assertEqual((back.start.epoch, back.end.epoch), (utc - lo.HOUR, utc))
        self.assertEqual(propagate(self.u, circle(), utc, -lo.HOUR).start.epoch, utc - lo.HOUR)
        # From an epoch in TDB the arc's end is the duration, as a document writes it.
        self.assertEqual(propagate(self.u, circle(), START, 3 * lo.DAY).trajectory.timeline["orbit"],
                         Arc("orbit", dynamics="j2", end="3 d"))

    def test_backward(self):
        back = [propagate(self.u, circle(), START, until, **given)
                for until, given in ((-3600.0, {}), (START - 3600.0, {}), (3600.0, {"backward": True}))]
        for flight in back:
            self.assertEqual(flight.arcs[0].direction, "backward")
            self.assertEqual((flight.start.epoch, flight.end.epoch), (START - 3600.0, START))
            np.testing.assert_array_equal(flight.start.x, back[0].start.x)
            # Flown backward the control point is the flight's later end, and named so (spec 0042 part 3).
            self.assertEqual([e.name for e in flight.trajectory.timeline], ["orbit", "end"])
        # There and back: from the forward flight's end, an hour back, is the start to the integrator's tolerance.
        tight = propagate(self.u, circle(), START, lo.HOUR, rtol=1e-12, atol=1e-12)
        state = CartesianOrbit(center="Earth", frame="icrf",
                                  **dict(zip(("x", "y", "z", "vx", "vy", "vz"), tight.end.x)))
        returned = propagate(self.u, state, tight.end.epoch, START, rtol=1e-12, atol=1e-12)
        np.testing.assert_allclose(returned.start.x[:3], tight.start.x[:3], rtol=0, atol=1e-6)

    def test_a_conic(self):
        # Without J2 the orbit closes: after a period the state is the start's, to the integrator's tolerance.
        u = self.u.copy()
        del u.dynamics["j2"].forces[1]
        period = 2.0 * math.pi * math.sqrt(7000.0**3 / u.bodies["Earth"].gm)
        flight = propagate(u, circle(), START, period, rtol=1e-12, atol=1e-12)
        np.testing.assert_allclose(flight.end.x[:3], flight.start.x[:3], rtol=0, atol=1e-5)
        np.testing.assert_allclose(flight.state(START + period / 2.0, center="Earth")[:3],
                                   -flight.start.x[:3] * (1.001 / 0.999), rtol=0, atol=1e-5)

    def test_the_mass_where_it_acts(self):
        u = lo.Universe.load(ORBIT / "universe.yaml")
        epoch = lo.Epoch("2026-03-01T00:00:00 UTC")
        low = circle("equator", semi_major_axis=6878.0)
        with self.assertRaisesRegex(lo.Error, "mass"):
            propagate(u, low, epoch, 600.0)  # the dynamics has drag
        light, heavy = (propagate(u, low, epoch, 6 * lo.HOUR, mass=m) for m in (50.0, 500.0))
        self.assertGreater(np.linalg.norm(light.end.x[:3] - heavy.end.x[:3]), 0.01)
        # Another centre through the universe's ephemerides: the Moon's own state taken away.
        t = epoch + lo.HOUR
        about_moon = heavy.state(t, center="Moon")
        difference = heavy.state(t, center="Earth") - u.state("Moon", t, center="Earth")
        np.testing.assert_allclose(about_moon, difference, rtol=0, atol=1e-6)
        # Under thrust: an arc's thrust, the mass falling by the thruster's flow.
        thrust = ArcThrust(thruster="hall", law="along_track")
        with self.assertRaisesRegex(lo.Error, "mass"):
            propagate(u, low, epoch, lo.HOUR, thrust=thrust)
        burn = propagate(u, low, epoch, lo.HOUR, mass=150.0, thrust=thrust)
        hall = u.spacecraft["sat"].thrusters["hall"]
        flow = hall.thrust.value / (9.80665e-3 * hall.specific_impulse.value)
        self.assertAlmostEqual(burn.end.mass, 150.0 - flow * 3600.0, delta=1e-9)
        self.assertAlmostEqual(burn.mass(epoch + 1800.0), 150.0 - flow * 1800.0, delta=1e-9)
        entry = burn.trajectory.timeline["orbit"]
        self.assertEqual((entry.type, entry.thrust.thruster, entry.thrust.law), ("flight", "hall", thrust.law))
        self.assertEqual(entry.end, EndCondition(epoch=epoch + lo.HOUR))  # from a UTC epoch: to epoch + seconds


class Burns(unittest.TestCase):
    """Test 5: the mass across an impulse and a finite burn (the guide's timeline, examples/scenario/orbit)."""

    def test_the_mass(self):
        u = lo.Universe.load(ORBIT / "universe.yaml")
        flight = Trajectory.load(ORBIT / "burns.yaml", u).fly(u)
        chemical, hall = (u.spacecraft["sat"].thrusters[n] for n in ("chemical", "hall"))
        kick, burn = flight.arcs["kick"], flight.arcs["raise"]
        self.assertEqual(kick.start.mass, 150.0)
        self.assertAlmostEqual(kick.end.mass, 150.0 * math.exp(-0.015 / (9.80665e-3 * chemical.specific_impulse.value)),
                               delta=1e-9)
        flow = hall.thrust.value / (9.80665e-3 * hall.specific_impulse.value)
        self.assertAlmostEqual(burn.start.mass - burn.end.mass, flow * 7200.0, delta=1e-9)
        self.assertEqual(burn.on_time, 7200.0)
        middle = burn.start.epoch + 3600.0
        self.assertAlmostEqual(flight.mass(middle), burn.start.mass - flow * 3600.0, delta=1e-9)
        self.assertEqual(flight.mass(flight.end.epoch), burn.end.mass)
        self.assertEqual(flight.mass(kick.end.epoch), kick.end.mass)
        grid = lo.time.grid(flight.start.epoch, flight.end.epoch, step=300.0)
        self.assertTrue(np.all(np.diff(flight.mass(grid)) <= 0.0))


if __name__ == "__main__":
    unittest.main()
