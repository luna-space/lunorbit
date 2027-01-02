# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Products of a flight (spec 0042 section 4.5, part 4, tests 4 to 7): its orbit ephemeris message against the flight
itself, a station's passes and pointing against the flight's own contacts and functions (another method, on the
flight's steps), a TLE fitted to it against SGP4's states from the TLE, and the module's surface."""

import math
import os
import pathlib
import tempfile
import unittest

import numpy as np

import lunorbit as lo
from lunorbit import events, products
from lunorbit.orbits import KeplerianOrbit

SOURCE = pathlib.Path(os.environ.get("LUNORBIT_SOURCE_DIR", pathlib.Path(__file__).resolve().parents[2]))
FOLDER = SOURCE / "examples" / "scenario" / "orbit"
START = lo.Epoch("2026-03-01T00:00:00 UTC")


def low_orbit():
    return KeplerianOrbit(
        center="Earth", frame="equator", semi_major_axis=6878.0, eccentricity=0.001, inclination=math.radians(97.4),
        node=math.radians(30.0), argument_of_perigee=0.0, true_anomaly=0.0,
    )  # fmt: skip


class Shared(unittest.TestCase):
    """A day of the flights' guide's low orbit, and its message."""

    @classmethod
    def setUpClass(cls):
        cls.universe = lo.Universe.load(FOLDER / "universe.yaml")
        cls.flight = lo.propagate(cls.universe, low_orbit(), START, lo.DAY, mass=150.0)
        cls.message = products.oem(cls.flight, object_name="SAT", originator="TEST",
                                   creation_date="2026-03-01T00:00:00")


class FlightOem(Shared):
    def test_states_and_tags(self):
        self.assertEqual(len(self.message.segments), 1)
        s = self.message.segments[0]
        m = s.metadata
        self.assertEqual((m.object_name, m.center_name, m.ref_frame, m.time_system), ("SAT", "EARTH", "GCRF", "UTC"))
        self.assertEqual((m.interpolation, m.interpolation_degree), ("LAGRANGE", 8))
        self.assertEqual(self.message.header.originator, "TEST")
        self.assertEqual(len(s.epochs), 1441)
        self.assertEqual(s.epochs[0], "2026-03-01T00:00:00.000000000")
        self.assertEqual(s.epochs[-1], "2026-03-02T00:00:00.000000000")
        self.assertEqual(len(s.covariances), 0)
        # Each state is the flight's at its tag, to the bit.
        tags = [START + 60.0 * k for k in range(1441)]
        np.testing.assert_array_equal(s.states, self.flight.state(tags, center="Earth"))
        self.assertEqual(self.message.start, START)
        self.assertEqual(self.message.stop, START + lo.DAY)
        self.assertEqual(
            repr(self.message),
            "Oem(SAT, 1 segment, 1441 states, 2026-03-01T00:00:00.000000000 to 2026-03-02T00:00:00.000000000 UTC)",
        )
        # A message made by hand has nothing to say yet, and says so.
        empty = products.Oem()
        self.assertEqual(repr(empty), "Oem(0 segments, 0 states)")
        with self.assertRaisesRegex(lo.Error, "without segments"):
            empty.start
        with self.assertRaisesRegex(lo.Error, "without segments"):
            empty.state(START)

    def test_between_the_tags(self):
        # Spec 0017 test 6's interpolation on a low orbit: within a millimetre of the flight between the tags.
        epochs = [START + 30.0 + 600.0 * k for k in range(140)]
        there = self.message.state(epochs)
        flown = self.flight.state(epochs, center="Earth")
        self.assertLess(np.abs(there[:, :3] - flown[:, :3]).max(), 1e-6)
        self.assertLess(np.abs(there[:, 3:] - flown[:, 3:]).max(), 1e-8)
        np.testing.assert_array_equal(self.message.state(epochs[3]), there[3])
        with self.assertRaises(lo.Error):
            self.message.state(START - 60.0)

    def test_text_and_file(self):
        text = self.message.write()
        back = products.Oem.read(text)
        np.testing.assert_allclose(back.segments[0].states, self.message.segments[0].states, rtol=1e-13)
        with tempfile.TemporaryDirectory() as folder:
            path = pathlib.Path(folder) / "sat.oem"
            self.message.save(path, epoch_digits=3)
            self.assertEqual(path.read_text(), self.message.write(epoch_digits=3))
            self.assertEqual(products.Oem.load(path).segments[0].epochs, self.message.segments[0].epochs)

    def test_the_step_a_time(self):
        """A step is a time like the others, in seconds: the package's constants are (floats)."""
        hour = START, START + lo.HOUR
        by_time = products.oem(self.flight, *hour, object_name="SAT", originator="TEST", step=10 * lo.MINUTE)
        by_number = products.oem(self.flight, *hour, object_name="SAT", originator="TEST", step=600)
        self.assertEqual(len(by_time.segments[0].epochs), 7)
        self.assertEqual(by_time.segments[0].epochs, by_number.segments[0].epochs)

    def test_window_step_and_frame(self):
        first, last = START + 3600.0 + 7.0, START + 7200.0
        itrf = products.oem(self.flight, first, last, object_name="SAT", originator="TEST", step=30, frame="ITRF",
                            time_system="GPS", interpolation_degree=5, comments=["a window"])
        s = itrf.segments[0]
        self.assertEqual((s.metadata.ref_frame, s.metadata.time_system), ("ITRF2000", "GPS"))
        self.assertEqual((s.metadata.interpolation_degree, s.metadata.comments), (5, ["a window"]))
        # Whole multiples of the step in the message's time system (GPS is 18 s ahead of UTC), inside the window.
        self.assertEqual(s.epochs[0], "2026-03-01T01:00:30.000000000")
        self.assertEqual(s.epochs[-1], "2026-03-01T02:00:00.000000000")
        self.assertEqual(len(s.epochs), 120)
        tags = [s.epoch(k) for k in range(len(s.epochs))]
        np.testing.assert_array_equal(s.states, self.flight.state(tags, center="Earth", axes="itrf"))
        # The velocity is the one relative to the Earth's surface, v'^2 = v^2 - 2 w h_z + w^2 ( x^2 + y^2 ) about the
        # Earth's pole (ICRF's z to 0.15 deg in 2026): faster than the inertial one in this retrograde orbit.
        x = self.flight.state(tags[0], center="Earth")
        w, hz = 7.292115e-5, x[0] * x[4] - x[1] * x[3]
        relative = math.sqrt(x[3:] @ x[3:] - 2.0 * w * hz + w * w * (x[0] ** 2 + x[1] ** 2))
        self.assertAlmostEqual(np.linalg.norm(s.states[0, 3:]), relative, delta=5e-3)
        self.assertGreater(np.linalg.norm(s.states[0, 3:]), np.linalg.norm(x[3:]) + 0.05)
        self.assertAlmostEqual(np.linalg.norm(s.states[0, :3]), np.linalg.norm(x[:3]), delta=1e-9)

    def test_refusals(self):
        with self.assertRaises(ValueError):
            products.oem(self.flight, object_name="SAT", originator="TEST", frame="EME2000")
        with self.assertRaises(ValueError):  # beyond the flight
            products.oem(self.flight, START, START + 2 * lo.DAY, object_name="SAT", originator="TEST")
        with self.assertRaises(TypeError):  # the options by keyword alone
            products.oem(self.flight, START, START + lo.HOUR, "SAT", "TEST")
        with self.assertRaises(TypeError):
            products.oem(self.flight)
        with self.assertRaises(lo.Error):  # the standard's required fields
            products.oem(self.flight, object_name="", originator="TEST")
        with self.assertRaisesRegex(lo.Error, "step 90.5 s: the time tags are a whole number of seconds apart"):
            products.oem(self.flight, object_name="SAT", originator="TEST", step=90.5)

    def test_an_impulse_starts_a_segment(self):
        uni = lo.Universe.load(FOLDER / "universe.yaml")
        trajectory = lo.trajectory.Trajectory.load(FOLDER / "burns.yaml", uni)
        flight = trajectory.fly(uni)
        impulses = [e.name for e in trajectory.timeline if e.type == "impulse"]
        self.assertGreater(len(impulses), 0)
        message = products.oem(flight, object_name="SAT", originator="TEST")
        self.assertEqual(len(message.segments), len(impulses) + 1)
        burn = flight.arcs[impulses[0]].start.epoch
        first, second = message.segments[0], message.segments[1]
        self.assertLess(first.epoch(len(first.epochs) - 1), burn)
        self.assertGreaterEqual(second.epoch(0), burn)
        self.assertLess(second.epoch(0) - burn, 60.0)
        # The states either side are the flight's: the message follows the burn.
        np.testing.assert_array_equal(second.states[0], flight.state(second.epoch(0), center="Earth"))
        jump = np.linalg.norm(flight.arcs[impulses[0]].end.x[3:] - flight.arcs[impulses[0]].start.x[3:])
        self.assertGreater(jump, 1e-4)


class Passes(Shared):
    def test_against_the_flights_contacts(self):
        found = products.passes(self.flight, "kiruna")
        contacts = [c for c in events.contacts(self.flight, ["kiruna"], hidden_by=[]) if c.station == "kiruna"]
        self.assertGreaterEqual(len(found), 8)
        self.assertEqual(len(found), len(contacts))
        for p, c in zip(found, contacts):
            self.assertFalse(p.cut_start or p.cut_end)
            # Two methods: the message's interpolation and Brent's method to 1 ms, the flight's steps and crossings.
            self.assertLess(abs(p.aos.epoch - c.start), 0.05)
            self.assertLess(abs(p.los.epoch - c.end), 0.05)
            # The contacts' highest is the best of samples a third of a second apart, the pass's is located.
            self.assertAlmostEqual(p.highest.elevation, c.highest, delta=5e-5)
            self.assertGreaterEqual(p.highest.elevation, c.highest - 1e-9)
            self.assertLess(abs(p.highest.epoch - c.highest_at), 0.5)
            own = self.flight.value("kiruna.elevation", [p.highest.epoch])
            self.assertAlmostEqual(p.highest.elevation, float(np.ravel(own)[0]), delta=1e-9)
            self.assertAlmostEqual(p.duration, c.duration, delta=0.1)
            self.assertAlmostEqual(p.aos.elevation, math.radians(5.0), delta=1e-6)
            self.assertLessEqual(p.closest.range, p.highest.range + 1e-6)
            self.assertEqual(p.start.epoch, p.aos.epoch)
            self.assertIn("Pass(2026-03-0", repr(p))

    def test_of_the_message(self):
        ours = products.passes(self.flight, "perth")
        same = products.passes(self.message, "perth", universe=self.universe)
        self.assertEqual(len(ours), len(same))
        # The flight's own states against the message's interpolated ones: a millimetre is a tenth of a microsecond.
        for a, b in zip(ours, same):
            self.assertLess(abs(a.aos.epoch - b.aos.epoch), 1e-6)
            self.assertAlmostEqual(a.highest.elevation, b.highest.elevation, delta=1e-8)

    def test_window_and_light_time(self):
        every = products.passes(self.flight, "kiruna")
        inside = every[2].highest.epoch
        cut = products.passes(self.flight, "kiruna", start=inside, end=every[4].highest.epoch)
        self.assertEqual(len(cut), 3)
        self.assertTrue(cut[0].cut_start and cut[-1].cut_end)
        self.assertIsNone(cut[0].aos)
        self.assertIsNone(cut[-1].los)
        self.assertEqual(cut[0].start.epoch, inside)
        # Sampled from the window's start, a rise is located from other samples: the same to the method's millisecond.
        self.assertLess(abs(cut[1].aos.epoch - every[3].aos.epoch), 2e-3)
        received = products.passes(self.flight, "kiruna", light_time="receive")
        self.assertEqual(len(received), len(every))
        # The station sees the rise a light time after it happens: later by about the range over c.
        delay = received[1].aos.epoch - every[1].aos.epoch
        self.assertAlmostEqual(received[1].aos.light_time, every[1].aos.range / 299792.458, delta=1e-6)
        self.assertGreater(delay, 0.0)
        self.assertLess(delay, 0.05)
        self.assertEqual(every[1].aos.light_time, 0.0)

    def test_pointing(self):
        p = products.passes(self.flight, "kiruna")[1]
        epochs = lo.time.grid(p.aos.epoch, p.los.epoch, step=30.0)
        rows = products.pointing(self.flight, "kiruna", epochs)
        self.assertEqual(rows.shape, (len(epochs), 5))
        flown = self.flight.value(
            ["kiruna.azimuth", "kiruna.elevation", "kiruna.range", "kiruna.range_rate"], epochs)
        turn = np.angle(np.exp(1j * (rows[:, 0] - flown[:, 0])))
        self.assertLess(np.abs(turn).max(), 1e-6)
        self.assertLess(np.abs(rows[:, 1] - flown[:, 1]).max(), 1e-6)
        self.assertLess(np.abs(rows[:, 2] - flown[:, 2]).max(), 1e-5)
        self.assertLess(np.abs(rows[:, 3] - flown[:, 3]).max(), 1e-7)
        self.assertTrue((rows[:, 4] == 0.0).all())
        self.assertGreaterEqual(rows[:, 1].min(), math.radians(5.0) - 1e-6)
        one = products.pointing(self.message, "kiruna", [p.highest.epoch], universe=self.universe)
        self.assertAlmostEqual(one[0, 1], p.highest.elevation, delta=1e-9)
        # The mask is not applied: below the horizon half a revolution on.
        below = products.pointing(self.flight, "kiruna", [p.highest.epoch + 47.0 * lo.MINUTE])
        self.assertLess(below[0, 1], 0.0)

    def test_refusals(self):
        with self.assertRaises(TypeError):  # a message without its universe
            products.passes(self.message, "kiruna")
        with self.assertRaises(TypeError):  # a flight with another universe
            products.passes(self.flight, "kiruna", universe=self.universe)
        with self.assertRaises(TypeError):
            products.passes("sat.oem", "kiruna")
        with self.assertRaisesRegex(lo.Error, "kiruna"):  # an unknown station says the names
            products.passes(self.flight, "kourou")
        with self.assertRaises(lo.Error):
            products.passes(self.flight, "kiruna", light_time="both")
        with self.assertRaises(lo.Error):
            products.passes(self.flight, "kiruna", step=0.0)
        with self.assertRaises(lo.Error):  # outside the orbit
            products.pointing(self.flight, "kiruna", [START - lo.HOUR])
        moon = products.oem(self.flight, START, START + lo.HOUR, object_name="SAT", originator="TEST", center="Moon")
        with self.assertRaisesRegex(lo.Error, "MOON"):
            products.passes(moon, "kiruna", universe=self.universe)


class PassesThroughABurn(unittest.TestCase):
    """Spec 0042 section 4.14: the flight's own states on either side of an impulse, in a pass of a station that stands
    under the spacecraft two minutes before the burn."""

    @classmethod
    def setUpClass(cls):
        cls.universe = lo.Universe.load(FOLDER / "universe.yaml")
        trajectory = lo.trajectory.Trajectory.load(FOLDER / "burns.yaml", cls.universe)
        flown = trajectory.fly(cls.universe)
        cls.burn = flown.arcs["kick"].start.epoch
        under = flown.value(["Earth.longitude(itrf)", "Earth.latitude(itrf)"], [cls.burn - 120.0])[0]
        below = cls.universe.stations["kiruna"].copy()
        below.name, below.longitude, below.latitude = "below", float(under[0]), float(under[1])
        cls.universe.stations.append(below)
        cls.flight = lo.trajectory.Trajectory.load(FOLDER / "burns.yaml", cls.universe).fly(cls.universe)
        cls.passes = products.passes(cls.flight, "below")

    def test_one_pass(self):
        contacts = events.contacts(self.flight, ["below"], hidden_by=[])
        self.assertEqual(len(self.passes), len(contacts))
        p, c = self.passes[0], contacts[0]
        self.assertLess(p.aos.epoch, self.burn)
        self.assertLess(self.burn, p.los.epoch)
        self.assertLess(abs(p.aos.epoch - c.start), 2e-3)
        self.assertLess(abs(p.los.epoch - c.end), 2e-3)
        # A message has a segment either side of the burn, and nothing between its last tag before and its first after.
        message = products.oem(self.flight, object_name="SAT", originator="TEST")
        before, after = products.passes(message, "below", universe=self.universe)[:2]
        self.assertTrue(before.cut_end and after.cut_start)
        self.assertLess(before.end.epoch, self.burn)
        self.assertLess(self.burn, after.start.epoch)

    def test_pointing_at_the_burn(self):
        """Each side of the burn is the flight's; its own epoch is the state after it, whatever else is asked for."""
        epochs = [self.burn - 1.0, self.burn - 1e-3, self.burn, self.burn + 1e-3, self.burn + 1.0]
        rows = products.pointing(self.flight, "below", epochs)
        flown = self.flight.value(["below.elevation", "below.range", "below.range_rate"], epochs)
        np.testing.assert_allclose(rows[:, 1:4], flown, rtol=0, atol=1e-8)
        self.assertGreater(abs(rows[2, 3] - rows[1, 3]), 5e-3)
        np.testing.assert_array_equal(products.pointing(self.flight, "below", [self.burn])[0], rows[2])

    def test_a_tle_stops_at_the_burn(self):
        fit = products.fit_tle(self.flight, estimate_bstar=False)
        self.assertTrue(fit.cut)
        self.assertLessEqual(fit.end, self.burn)

    def test_a_pass_cut_by_the_flights_ends(self):
        """A flight from inside one pass to inside the same: the pass is from its first epoch to its last."""
        first, last = self.passes[0].highest.epoch - 61.5, self.passes[0].highest.epoch + 32.25
        orbit = lo.orbits.CartesianOrbit.of(self.flight.state(first, center="Earth"), center="Earth")
        flight = lo.propagate(self.universe, orbit, first, last, mass=150.0)
        (only,) = products.passes(flight, "below")
        self.assertTrue(only.cut_start and only.cut_end)
        self.assertLess(abs(only.start.epoch - first), 1e-6)
        self.assertLess(abs(only.end.epoch - last), 1e-6)
        rows = products.pointing(flight, "below", [first, last])
        np.testing.assert_allclose(rows[:, 1:4], self.flight.value(
            ["below.elevation", "below.range", "below.range_rate"], [first, last]), rtol=0, atol=1e-7)  # fmt: skip


class TleAtABurn(unittest.TestCase):
    def test_it_is_of_the_orbit_after_it(self):
        # A TLE's epoch is written to 864 us, so the one nearest a burn's may lie before it.
        universe = lo.Universe.load(FOLDER / "universe.yaml")
        timeline = (FOLDER / "burns.yaml").read_text().split("\n  - name: raise")[0]
        for micro in (0, 200, 400, 600, 800):
            with self.subTest(microseconds=micro):
                text = timeline.replace("end: apogee", f"end: {3000.0 + 1e-6 * micro:.6f} s")
                flight = lo.Trajectory.read(text, universe).fly(universe)
                burn = flight.arcs["kick"].start.epoch
                for given in ({"epoch": burn}, {"start": burn}):
                    fit = products.fit_tle(flight, estimate_bstar=False, **given)
                    self.assertLess(abs(fit.start - burn), 1e-9)
                    self.assertLess(abs(fit.epoch - burn), 1e-3)
                    self.assertGreaterEqual(fit.epoch, burn)


class FittedTle(unittest.TestCase):
    """Two days of the low orbit: a day is too short a span for B* (spec 0023 revision 5)."""

    @classmethod
    def setUpClass(cls):
        cls.universe = lo.Universe.load(FOLDER / "universe.yaml")
        cls.flight = lo.propagate(cls.universe, low_orbit(), START, 2 * lo.DAY, mass=150.0)
        cls.fit = products.fit_tle(cls.flight, name="SAT", catalog=12345, international_designator="26001A",
                                   element_set=7, revolution=42)

    def test_the_fit(self):
        fit = self.fit
        self.assertTrue(fit.converged)
        self.assertFalse(fit.cut)
        self.assertEqual(fit.samples, 2881)
        self.assertLess(abs(fit.epoch - START), 1e-3)
        self.assertEqual(fit.end, START + 2 * lo.DAY)
        self.assertLess(fit.rms, 2.0)  # SGP4 follows two days of a low orbit to a kilometre or two
        self.assertLessEqual(fit.fitted_rms, fit.rms + 1e-9)
        self.assertGreaterEqual(fit.largest, fit.rms)
        self.assertAlmostEqual(float(np.linalg.norm(fit.rms_rtn)), fit.rms, delta=1e-9)
        tle = fit.tle
        self.assertEqual((tle.name, tle.catalog, tle.international_designator), ("SAT", 12345, "26001A"))
        self.assertEqual((tle.element_set, tle.revolution, tle.classification), (7, 42, "U"))
        self.assertAlmostEqual(tle.inclination, 97.4, delta=0.1)
        # Kozai's mean motion, not the osculating orbit's: J2 moves it by a part in a thousand.
        self.assertAlmostEqual(tle.mean_motion, 86400.0 / (2 * math.pi * math.sqrt(6878.0**3 / 398600.4418)), delta=0.05)
        self.assertLess(abs(tle.epoch - fit.epoch), 1e-9)
        self.assertEqual(tle.epoch.scale, "UTC")
        self.assertIn("TleFit(converged, 2881 samples", repr(fit))

    def test_lines(self):
        tle = self.fit.tle
        text = tle.write()
        lines = text.splitlines()
        self.assertEqual((len(lines), lines[0]), (3, "SAT"))
        self.assertEqual((len(lines[1]), len(lines[2])), (69, 69))
        self.assertEqual(tuple(lines[1:]), tuple(tle.lines))
        back = products.Tle.read(text)
        self.assertEqual(back, products.Tle.read(back.write()))
        self.assertEqual(back.write(), text)
        self.assertAlmostEqual(back.inclination, tle.inclination, delta=0.5e-4)
        self.assertEqual(back.name, "SAT")
        nameless = products.Tle.read("\n".join(lines[1:]))
        self.assertEqual((nameless.name, len(nameless.write().splitlines())), ("", 2))
        with self.assertRaises(lo.Error):
            products.Tle.read(lines[1])
        wide = products.Tle.read(text)
        wide.international_designator = "2026-001ABC"
        with self.assertRaises(lo.Error):
            wide.write()

    def test_states_against_the_flight(self):
        # The TLE as its lines round it, flown by SGP4 and taken to GCRF: the fit's own errors against the flight.
        written = products.Tle.read(self.fit.tle.write())
        epochs = lo.time.grid(START, START + 2 * lo.DAY, step=60.0)
        gcrf = written.state(epochs, frame="GCRF", universe=self.universe)
        flown = self.flight.state(epochs, center="Earth")
        errors = np.linalg.norm(gcrf[:, :3] - flown[:, :3], axis=1)
        self.assertAlmostEqual(float(np.sqrt((errors**2).mean())), self.fit.rms, delta=2e-3 * self.fit.rms + 1e-6)
        self.assertAlmostEqual(float(errors.max()), self.fit.largest, delta=2e-3 * self.fit.largest + 1e-6)
        # TEME and ITRF are the same positions turned.
        teme = written.state(epochs[:5])
        itrf = written.state(epochs[:5], frame="ITRF", universe=self.universe)
        np.testing.assert_allclose(np.linalg.norm(teme[:, :3], axis=1), np.linalg.norm(itrf[:, :3], axis=1), rtol=1e-13)
        np.testing.assert_allclose(np.linalg.norm(gcrf[:5, :3], axis=1), np.linalg.norm(itrf[:, :3], axis=1), rtol=1e-13)
        np.testing.assert_allclose(np.linalg.norm(gcrf[:5, 3:], axis=1), np.linalg.norm(teme[:, 3:], axis=1), rtol=1e-5)
        with self.assertRaises(lo.Error):
            written.state(epochs[0], frame="GCRF")
        with self.assertRaises(lo.Error):
            written.state(epochs[0], frame="J2000")

    def test_of_the_message_and_options(self):
        message = products.oem(self.flight, object_name="SAT", originator="TEST")
        same = products.fit_tle(message, universe=self.universe, name="SAT", catalog=12345,
                                international_designator="26001A", element_set=7, revolution=42)
        self.assertEqual(same.tle.write(), self.fit.tle.write())
        held = products.fit_tle(message, universe=self.universe, estimate_bstar=False, bstar=1e-4,
                                end=START + lo.DAY, step=120.0)
        self.assertEqual(held.tle.bstar, 1e-4)
        self.assertEqual(held.samples, 721)
        self.assertEqual(held.end, START + lo.DAY)
        later = products.fit_tle(message, universe=self.universe, epoch=START + lo.DAY)
        self.assertLess(abs(later.epoch - (START + lo.DAY)), 1e-3)
        with self.assertRaises(TypeError):
            products.fit_tle(message)
        with self.assertRaises(lo.Error):
            products.fit_tle(message, universe=self.universe, classification="UU")
        with self.assertRaises(lo.Error):
            products.fit_tle(message, universe=self.universe, international_designator="2026-001ABCD")


class Surface(unittest.TestCase):
    def test_names(self):
        self.assertEqual(len(products.__all__), 29)
        for name in products.__all__:
            self.assertTrue(hasattr(products, name), name)
        for name in ("Oem", "OemSegment", "read_oem", "parse_oem", "format_oem", "write_oem", "parse_tle",
                     "sgp4_teme", "run_passes", "run_tle", "run_events", "run_ephemeris", "passes_schema"):
            self.assertFalse(hasattr(lo, name), name)
        self.assertIs(lo.products, products)
        with self.assertRaises(TypeError):  # the runs' directory by keyword alone
            products.run_passes("passes.yaml", "out")


if __name__ == "__main__":
    unittest.main()
