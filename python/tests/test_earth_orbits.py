# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Orbits by their purpose (spec 0042 section 4.12): the sun-synchronous inclination and the repeating semi-major axis
by J2's rates and against flown missions' published orbits; the local solar time of a node against the independent
reference of the node crossings (CSPICE's Sun, ERFA's rotation) and the IERS's UT1; the orbit asked for, by its mean
elements and by flights whose node keeps its local time and whose ground track closes."""

import math
import os
import pathlib
import unittest

import numpy as np

import lunorbit as lo
from lunorbit import orbits

SOURCE = pathlib.Path(os.environ.get("LUNORBIT_SOURCE_DIR", pathlib.Path(__file__).resolve().parents[2]))
DATA = SOURCE / "oracle" / "independent" / "data"
EARTH = {"mu": 398600.4415, "j2": 1.0826359e-3, "radius": 6378.1363}
T0 = lo.Epoch("2026-01-02T00:00:00 UTC")


def turns(angle):
    """An angle brought within (-pi, pi]."""
    return math.remainder(angle, 2.0 * math.pi)


def hours_apart(a, b):
    return (np.asarray(a) - np.asarray(b) + 12.0) % 24.0 - 12.0


def j2_universe(days: float):
    """The scenario guide's universe, its dynamics of J2 about ICRF's z, over `days` from 2026-01-01."""
    universe = lo.Universe.load(SOURCE / "examples" / "scenario" / "universe.yaml")
    start = lo.Epoch("2026-01-01T00:00:00 TDB")
    universe.dynamics["j2"].span = lo.universe.Span(start=start, end=start + days * lo.DAY)
    return universe


def low_orbit_universe():
    """The flights' guide's universe, with the Sun and the equator of date, over the reference's days."""
    universe = lo.Universe.load(SOURCE / "examples" / "scenario" / "orbit" / "universe.yaml")
    universe.dynamics["leo"].span = lo.universe.Span(start="2026-01-08T00:00:00 TDB", end="2026-02-20T00:00:00 TDB")
    return universe


class Rates(unittest.TestCase):
    """Part 1: the inclination and the semi-major axis, by the rates they are made from."""

    def test_the_inclination_turns_the_node_with_the_sun(self):
        a = np.array([6778.0, 7078.0, 9000.0, 12000.0])
        e = np.array([0.0, 0.001, 0.1, 0.05])
        i = orbits.sun_synchronous_inclination(a, e, **EARTH)
        node, _, _ = orbits.secular_rates(a, e, i, **EARTH)
        np.testing.assert_allclose(node, orbits.MEAN_SUN, rtol=1e-14)
        self.assertTrue(np.all((i > math.pi / 2) & (i < math.pi)))
        one = orbits.sun_synchronous_inclination(7078.0, 0.001, **EARTH)
        self.assertIsInstance(one, float)
        self.assertEqual(one, i[1])
        # The Earth's rotation less a turn a day, which UT1 holds to the mean Sun along the equator: 360 degrees in a
        # sidereal year (365.25636 days) but for the 4 arcseconds a year that the two differ by.
        apart = math.degrees(orbits.MEAN_SUN) * 86400.0 - 360.0 / 365.25636
        self.assertAlmostEqual(apart * 365.25 * 3600.0, 4.2, delta=0.1)
        self.assertAlmostEqual(orbits.EARTH_ROTATION, orbits.MEAN_SUN + 2.0 * math.pi / 86400.0, delta=1e-19)
        # A node that stands the other way: prograde.
        self.assertLess(orbits.sun_synchronous_inclination(7078.0, rate=-orbits.MEAN_SUN, **EARTH), math.pi / 2)

    def test_the_limit(self):
        # At the largest semi-major axis the orbit is equatorial and retrograde; above it there is none.
        with self.assertRaisesRegex(ValueError, r"at most 1235\d\.\d km") as raised:
            orbits.sun_synchronous_inclination([7000.0, 13000.0], **EARTH)
        limit = float(str(raised.exception).split("at most ")[1].split(" km")[0])
        self.assertAlmostEqual(orbits.sun_synchronous_inclination(limit - 0.1, **EARTH), math.pi, delta=0.02)
        with self.assertRaises(ValueError):
            orbits.sun_synchronous_inclination(limit + 0.1, **EARTH)
        for bad in ({"a": -7000.0}, {"a": 7000.0, "e": 1.0}):
            with self.assertRaisesRegex(ValueError, "an ellipse"):
                orbits.sun_synchronous_inclination(**bad, **EARTH)
        with self.assertRaisesRegex(ValueError, "j2"):
            orbits.sun_synchronous_inclination(7000.0, mu=EARTH["mu"], j2=0.0, radius=EARTH["radius"])

    def closes(self, revolutions, days, a, e, i):
        node, perigee, anomaly = orbits.secular_rates(a, e, i, **EARTH)
        left = revolutions * (orbits.EARTH_ROTATION - node)
        np.testing.assert_allclose(days * (perigee + anomaly), left, rtol=3e-15)

    def test_the_track_closes(self):
        # At inclinations given, an array of them, and eccentric.
        i = np.radians([0.0, 51.6, 90.0, 97.4, 120.0])
        a = orbits.repeating_axis(15, 1, i, 0.001, **EARTH)
        self.assertEqual(a.shape, (5,))
        self.closes(15, 1, a, 0.001, i)
        self.closes(2, 1, orbits.repeating_axis(2, 1, math.radians(63.4), 0.7, **EARTH), 0.7, math.radians(63.4))
        # Sun-synchronous, its inclination solved with it: the track of 227 revolutions closes after 15 solar days.
        a = orbits.repeating_axis(227, 15, **EARTH)
        self.assertIsInstance(a, float)
        i = orbits.sun_synchronous_inclination(a, **EARTH)
        self.closes(227, 15, a, 0.0, i)
        _, perigee, anomaly = orbits.secular_rates(a, 0.0, i, **EARTH)
        self.assertAlmostEqual(227 * 2.0 * math.pi / (perigee + anomaly), 15 * 86400.0, delta=1e-8)
        self.assertEqual(orbits.repeating_axis(454, 30, **EARTH), a)
        # A revolution a day on the equator: the geostationary radius, two kilometres above two bodies' by J2.
        self.assertAlmostEqual(orbits.repeating_axis(1, 1, 0.0, **EARTH), 42166.26, delta=0.01)

    def test_missions_flown(self):
        # Published: Sentinel-2, 143 revolutions in 10 days at a mean height of 786 km; Landsat 8, 233 in 16 days at
        # 705 km (over the equator), 98.2 degrees. J2 alone, a height above one radius: within 6 km.
        sentinel = orbits.repeating_axis(143, 10, **EARTH)
        self.assertAlmostEqual(sentinel - EARTH["radius"], 786.0, delta=1.0)
        landsat = orbits.repeating_axis(233, 16, **EARTH)
        self.assertAlmostEqual(landsat - EARTH["radius"], 705.0, delta=6.0)
        self.assertAlmostEqual(math.degrees(orbits.sun_synchronous_inclination(landsat, **EARTH)), 98.2, delta=0.05)

    def test_no_answer(self):
        with self.assertRaisesRegex(ValueError, "at most"):  # four revolutions a day: too high to be sun-synchronous
            orbits.repeating_axis(4, 1, **EARTH)
        for bad in ((0, 1), (15, 0)):
            with self.assertRaisesRegex(ValueError, "positive"):
                orbits.repeating_axis(*bad, **EARTH)
        with self.assertRaisesRegex(ValueError, "rotation"):
            orbits.repeating_axis(15, 1, rotation=0.0, **EARTH)


class LocalTimes(unittest.TestCase):
    """Part 2: the local solar time under a direction, and the direction of a local time."""

    @classmethod
    def setUpClass(cls):
        cls.universe = low_orbit_universe()

    def test_apparent_against_the_node_crossings(self):
        # The reference's crossings: seconds from 2026-01-10T00:00:00 TDB, rising or not, longitude, local time, beta.
        rows = [line.split()[1:] for line in (DATA / "orbit_events_reference.txt").read_text().splitlines()
                if line.startswith("node ")]
        self.assertGreater(len(rows), 5)
        start = lo.Epoch("2026-01-10T00:00:00 TDB")
        epochs = [start + float(r[0]) for r in rows]
        longitude = np.array([float(r[2]) for r in rows])
        given = np.array([float(r[3]) for r in rows])
        ours = orbits.local_time(self.universe, epochs, longitude, axes="itrf", apparent=True)
        # A millisecond of local time: the Sun of DE440 against that of DE432.
        self.assertLess(np.abs(hours_apart(ours, given)).max() * 3600.0, 1e-3)
        # The same direction by its angle on the equator of date.
        turned = self.universe.rotation("itrf", "equator", epochs)
        d = np.stack([np.cos(longitude), np.sin(longitude), np.zeros(len(rows))], axis=1)
        d = np.einsum("nij,nj->ni", turned, d)
        again = orbits.local_time(self.universe, epochs, np.arctan2(d[:, 1], d[:, 0]), axes="equator", apparent=True)
        self.assertLess(np.abs(hours_apart(again, given)).max() * 3600.0, 2e-3)

    def test_mean_is_ut1(self):
        # At midnight UTC on the meridian the local time is UT1 - UTC, the IERS's number for the day.
        for mjd, day in ((61050, "2026-01-10"), (61075, "2026-02-04")):
            row = next(line for line in (DATA / "finals2000A_2026.txt").read_text().splitlines()
                       if line[7:12] == str(mjd))
            dut1 = float(row[58:68])
            ours = orbits.local_time(self.universe, f"{day}T00:00:00 UTC", 0.0, axes="itrf")
            self.assertAlmostEqual(float(hours_apart(ours, 0.0)) * 3600.0, dut1, delta=2e-6)
        # An hour every 15 degrees to the east.
        noon = "2026-01-10T12:00:00 UTC"
        east = orbits.local_time(self.universe, noon, np.radians([0.0, 15.0, 90.0, 180.0, -150.0]), axes="itrf")
        np.testing.assert_allclose(east - east[0], [0.0, 1.0, 6.0, -12.0, -10.0], rtol=0, atol=1e-5)

    def test_the_equation_of_time(self):
        # The Sun's own time is behind the mean by 14.2 minutes on 11 February, its most of the year.
        t = "2026-02-11T12:00:00 UTC"
        apart = hours_apart(orbits.local_time(self.universe, t, 1.0, apparent=True),
                            orbits.local_time(self.universe, t, 1.0))
        self.assertAlmostEqual(float(apart) * 60.0, -14.2, delta=0.1)

    def test_a_node_at_a_local_time(self):
        t = lo.Epoch("2026-01-20T05:00:00 UTC")
        hours = np.linspace(0.0, 23.9, 48)
        for axes in ("icrf", "equator", "itrf"):
            for apparent in (False, True):
                node = orbits.node_at(self.universe, t, hours, axes=axes, apparent=apparent)
                self.assertTrue(np.all(np.abs(node) <= math.pi))
                back = orbits.local_time(self.universe, t, node, axes=axes, apparent=apparent)
                self.assertLess(np.abs(hours_apart(back, hours)).max(), 1e-10)
        one = orbits.node_at(self.universe, t, "10:30")
        self.assertIsInstance(one, float)
        self.assertEqual(one, orbits.node_at(self.universe, t, 10.5))
        self.assertAlmostEqual(orbits.node_at(self.universe, t, "10:30:36"), orbits.node_at(self.universe, t, 10.51),
                               delta=1e-14)
        # Epochs as a grid, a node each or one for all; a fixed direction's time runs with the stars: 3 min 57 s a day.
        days = lo.time.grid(t, t + 4 * lo.DAY, step=lo.DAY)
        later = orbits.local_time(self.universe, days, one)
        self.assertEqual(later.shape, (5,))
        np.testing.assert_allclose(hours_apart(np.diff(later), 0.0) * 3600.0, -236.55, rtol=0, atol=0.1)
        nodes = orbits.node_at(self.universe, days, "10:30")
        np.testing.assert_allclose(np.diff(np.unwrap(nodes)), orbits.MEAN_SUN * lo.DAY, rtol=1e-3)
        np.testing.assert_allclose(orbits.local_time(self.universe, days, nodes), 10.5, rtol=0, atol=1e-10)

    def test_what_is_refused(self):
        for bad in ("25:00", "10.30", "10:60", "noon"):
            with self.assertRaisesRegex(ValueError, "HH:MM"):
                orbits.node_at(self.universe, T0, bad)
        with self.assertRaisesRegex(ValueError, "hours from 0 to 24"):
            orbits.node_at(self.universe, "2026-01-20T00:00:00 UTC", 24.0)
        with self.assertRaisesRegex(lo.Error, "no Earth orientation at .* 'leo'"):
            orbits.local_time(self.universe, "2026-04-01T00:00:00 UTC", 0.0)
        with self.assertRaisesRegex(ValueError, "3 nodes and 2 epochs"):
            orbits.local_time(self.universe, ["2026-01-20T00:00:00 UTC", "2026-01-21T00:00:00 UTC"], [0.0, 1.0, 2.0])
        bare = self.universe.copy()
        bare.earth_orientation = None
        with self.assertRaisesRegex(lo.Error, "earth_orientation"):
            orbits.local_time(bare, "2026-01-20T00:00:00 UTC", 0.0)
        sunless = j2_universe(7.0)
        with self.assertRaisesRegex(ValueError, "the universe's Sun"):
            orbits.local_time(sunless, T0, 0.0, apparent=True)


class TheOrbitAskedFor(unittest.TestCase):
    """Part 3: the orbit by its height or its repeat and its node's local time."""

    def mean(self, universe, orbit, epoch, axes):
        earth = universe.bodies["Earth"]
        return orbits.mean_elements(orbit.state(universe, epoch, axes=axes), earth.gm,
                                    j2=earth.j2 or 1.082626e-3, radius=earth.radius)

    def test_its_mean_elements(self):
        universe = j2_universe(7.0)
        earth = universe.bodies["Earth"]
        field = {"mu": earth.gm, "j2": earth.j2, "radius": earth.radius}
        orbit = orbits.sun_synchronous(universe, T0, axes="icrf", height=500.0, local_time="10:30",
                                       eccentricity=0.001, argument_of_perigee=math.radians(90.0),
                                       argument_of_latitude=0.3)
        self.assertIsInstance(orbit, orbits.KeplerianOrbit)
        self.assertEqual((orbit.center, orbit.frame, orbit.semi_major_axis.free), ("Earth", "icrf", False))
        a, ex, ey, i, node, latitude = self.mean(universe, orbit, T0, "icrf")
        self.assertAlmostEqual(a, earth.radius + 500.0, delta=1e-6)
        self.assertAlmostEqual(ex, 0.0, delta=1e-9)
        self.assertAlmostEqual(ey, 0.001, delta=1e-9)
        self.assertAlmostEqual(i, orbits.sun_synchronous_inclination(a, 0.001, **field), delta=1e-9)
        self.assertAlmostEqual(latitude, 0.3, delta=1e-9)
        self.assertAlmostEqual(orbits.local_time(universe, T0, node), 10.5, delta=1e-8)
        # By its repeat, and by the semi-major axis itself; the descending node at the time asked.
        orbit = orbits.sun_synchronous(universe, T0, axes="icrf", repeat=(143, 10), local_time=10.5, descending=True)
        mean = self.mean(universe, orbit, T0, "icrf")
        self.assertAlmostEqual(mean[0], orbits.repeating_axis(143, 10, **field), delta=1e-6)
        self.assertAlmostEqual(orbits.local_time(universe, T0, mean[4]), 22.5, delta=1e-8)
        orbit = orbits.sun_synchronous(universe, T0, axes="icrf", semi_major_axis=7000.0, local_time=18.0)
        self.assertAlmostEqual(self.mean(universe, orbit, T0, "icrf")[0], 7000.0, delta=1e-6)

    def test_about_the_equator_of_date(self):
        # A field of harmonics, whose universe gives no J2: the Earth's; apparent time from the universe's Sun.
        universe = low_orbit_universe()
        self.assertIsNone(universe.bodies["Earth"].j2)
        t = "2026-01-20T00:00:00 UTC"
        orbit = orbits.sun_synchronous(universe, t, axes="equator", height=500.0, local_time="18:00", apparent=True)
        node = self.mean(universe, orbit, t, "equator")[4]
        self.assertAlmostEqual(orbits.local_time(universe, t, node, axes="equator", apparent=True), 18.0, delta=1e-8)

    def test_a_node_that_keeps_its_time(self):
        # Thirty days in J2 alone. The rates are of the first order in J2: what is left of the node's 30 degrees is a
        # thousandth: 6 s of local time.
        universe = j2_universe(40.0)
        orbit = orbits.sun_synchronous(universe, T0, axes="icrf", height=500.0, local_time="10:30")
        flight = lo.propagate(universe, orbit, T0, 30 * lo.DAY, rtol=1e-12, atol=1e-12)
        earth = universe.bodies["Earth"]
        days = lo.time.grid(T0, T0 + 30 * lo.DAY, step=lo.DAY)
        mean = orbits.mean_elements(flight.state(days, center="Earth"), earth.gm, j2=earth.j2, radius=earth.radius)
        seconds = hours_apart(orbits.local_time(universe, days, mean[:, 4]), 10.5) * 3600.0
        self.assertLess(np.abs(seconds).max(), 8.0)
        # An inclination off by a tenth of a degree, for scale: minutes.
        off = orbit.copy()
        off.inclination = orbit.inclination.value + math.radians(0.1)
        end = lo.propagate(universe, off, T0, 30 * lo.DAY).state(T0 + 30 * lo.DAY, center="Earth")
        node = orbits.mean_elements(end, earth.gm, j2=earth.j2, radius=earth.radius)[4]
        drift = float(hours_apart(orbits.local_time(universe, T0 + 30 * lo.DAY, node), 10.5)) * 60.0
        self.assertTrue(1.0 < abs(drift) < 3.0, drift)

    def test_a_track_that_closes(self):
        # 227 revolutions in 15 days in J2 alone: the track is back over itself within 0.8 km of its 40 000 along the
        # equator, the terms of the second order that the rates leave out.
        universe = j2_universe(20.0)
        orbit = orbits.sun_synchronous(universe, T0, axes="icrf", repeat=(227, 15), local_time="10:30",
                                       argument_of_latitude=-0.1)
        flight = lo.propagate(universe, orbit, T0, 15.1 * lo.DAY, rtol=1e-12, atol=1e-12)
        rising = flight.crossings("Earth.latitude(itrf) = 0 deg rising")
        self.assertGreaterEqual(len(rising), 228)
        first, last = rising[0].epoch, rising[227].epoch
        self.assertAlmostEqual(last - first, 15 * lo.DAY, delta=5.0)
        over = flight.value("Earth.longitude(itrf)", [first, last])
        miss = abs(turns(over[1] - over[0])) * 6378.137
        self.assertLess(miss, 1.0)

    def test_what_is_refused(self):
        universe = j2_universe(7.0)
        ask = dict(axes="icrf", local_time="10:30")
        with self.assertRaisesRegex(ValueError, "not none"):
            orbits.sun_synchronous(universe, T0, **ask)
        with self.assertRaisesRegex(ValueError, "not height and repeat"):
            orbits.sun_synchronous(universe, T0, height=500.0, repeat=(227, 15), **ask)
        with self.assertRaisesRegex(ValueError, "not the equator J2 is about"):
            orbits.sun_synchronous(universe, T0, axes="itrf", local_time="10:30", height=500.0)
        with self.assertRaisesRegex(KeyError, "no axes named 'dat'"):
            orbits.sun_synchronous(universe, T0, axes="dat", local_time="10:30", height=500.0)
        with self.assertRaisesRegex(ValueError, "the perigee"):
            orbits.sun_synchronous(universe, T0, height=500.0, eccentricity=0.1, **ask)
        with self.assertRaisesRegex(ValueError, "at most"):
            orbits.sun_synchronous(universe, T0, height=7000.0, **ask)
        with self.assertRaises(TypeError):  # what an orbit is for is said, not assumed
            orbits.sun_synchronous(universe, T0, height=500.0, axes="icrf")


if __name__ == "__main__":
    unittest.main()
