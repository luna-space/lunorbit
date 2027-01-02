# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Laser ranges in Python (spec 0043, "Laser ranges"): the light and its weather as a column, the stations' tide and the
air in the simulator and the estimate, a laser ranging file read, a station placed by its coordinates, what is refused.
The models themselves against independent references are the engine's tests (test_laser.cpp, test_crd.cpp). On the
flights' universe (examples/scenario/orbit)."""

import copy
import math
import os
import pathlib
import tempfile
import unittest

import numpy as np

import lunorbit as lo
from lunorbit import od
from lunorbit.orbits import KeplerianOrbit

SOURCE = pathlib.Path(os.environ.get("LUNORBIT_SOURCE_DIR", pathlib.Path(__file__).resolve().parents[2]))
UNIVERSE = SOURCE / "examples" / "scenario" / "orbit" / "universe.yaml"
START = lo.Epoch("2026-03-01T00:00:00 UTC")
END = START + 6 * lo.HOUR
MASS = 150.0
ORBIT = KeplerianOrbit(
    center="Earth", frame="equator", semi_major_axis=6878.0, eccentricity=0.001, inclination=math.radians(97.4),
    node=math.radians(310.0), argument_of_perigee=0.0, true_anomaly=0.0,
)  # fmt: skip
STATIONS = ["kiruna", "perth"]
GREEN = od.LaserLight(wavelength=0.532, pressure=980.0, temperature=285.0, humidity=60.0)
# Two sessions, the first over midnight, its second point's epoch the bounce's; the second without weather.
CRD = """H1 CRD  2 2026 03 10 01
H2 ALPHA      7001 11 01  4 TEST
H3 ball       0000001 0001 00000001 0 1 1
H4  1 2026 03 09 23 50 00 2026 03 10 00 10 00  0 0 0 0 1 0 2 0
C0 0 532.000 std
20 85800.000  900.00 280.00  50. 1
20   600.000  910.00 290.00  60. 1
11 86000.000000000000 0.040000000000 std 2 120.0 500 40.0 0.1 0.0 0.0 0.0 0
11   100.000000000000 0.050000000000 std 1 120.0 500 40.0 0.1 0.0 0.0 0.0 0
H8
H1 CRD  2 2026 03 10 02
H2 BRAVO      7002 11 01  4 TEST
H3 ball       0000001 0001 00000001 0 1 1
H4  1 2026 03 10 01 00 00 2026 03 10 01 10 00  0 0 0 0 1 0 2 0
C0 0 1064.0 ir
11  3700.000000000000 0.045000000000 ir 2 120.0 500 40.0 0.1 0.0 0.0 0.0 0
H8
H9
"""


class Light(unittest.TestCase):
    """The light and the weather of a measurement."""

    def test_the_light(self):
        """Its numbers by name, printed and copied."""
        self.assertEqual((GREEN.wavelength, GREEN.pressure, GREEN.temperature, GREEN.humidity), (0.532, 980, 285, 60))
        self.assertEqual(repr(GREEN), "LaserLight(wavelength=0.532, pressure=980, temperature=285, humidity=60)")
        for same in (copy.copy(GREEN), copy.deepcopy(GREEN)):
            self.assertEqual(repr(same), repr(GREEN))
        with self.assertRaises(TypeError):
            od.LaserLight(0.532, 980.0, 285.0, 60.0)  # four numbers that nobody could tell apart

    def test_column(self):
        """One for all the laser ranges, or one an epoch; none for the other kinds."""
        epochs = lo.time.grid(START, START + 90.0, step=30.0)
        kinds = ["laser_range", "elevation"] * 2
        t = od.Tracking(epochs, "kiruna", kinds, [900.0, 0.5, 850.0, 0.6], 1e-5, light=GREEN)
        self.assertEqual([None if light is None else light.pressure for light in t.light], [980.0, None, 980.0, None])
        infrared = od.LaserLight(wavelength=1.064, pressure=960.0, temperature=280.0, humidity=20.0)
        t = od.Tracking(epochs, "kiruna", "laser_range", 900.0, 1e-5, light=[GREEN, infrared, GREEN, None])
        wavelengths = [None if light is None else light.wavelength for light in t.light]
        self.assertEqual(wavelengths, [0.532, 1.064, 0.532, None])
        inside = t.within(epochs[1] - 3.0, epochs[2])  # two seconds are left for the way
        self.assertEqual([light.wavelength for light in inside.light], [1.064, 0.532])
        with self.assertRaisesRegex(lo.Error, "4 epochs and 1 of `light`"):
            od.Tracking(epochs, "kiruna", "laser_range", 900.0, 1e-5, light=[GREEN])


class Estimated(unittest.TestCase):
    """An orbit from two lasers, through the air and from stations that the tide moves."""

    @classmethod
    def setUpClass(cls):
        cls.uni = lo.Universe.load(UNIVERSE)
        cls.truth = copy.deepcopy(cls.uni)
        cls.truth.dynamics["leo"].parameters["Cd"].value = 2.6
        cls.flight = lo.propagate(cls.truth, ORBIT, START, END, mass=MASS, rtol=1e-12, atol=1e-12)
        cls.x_true = cls.flight.state(START)
        cls.epochs = lo.time.grid(START + 60, END - 60, step=30.0)
        cls.tracking = cls.simulated(station_tides=True, troposphere=True, light=GREEN)
        cls.guess = cls.x_true + np.array([1.0, -1.0, 1.0, 1e-3, 1e-3, -1e-3])

    @classmethod
    def simulated(cls, sigma=1e-5, **with_):
        return od.simulate_tracking(cls.flight, STATIONS, cls.epochs, sigma={"laser_range": sigma}, seed=3, **with_)

    def fit(self, tracking=None, **with_):
        return od.estimate(self.uni, START, END, self.tracking if tracking is None else tracking, x0=self.guess,
                           mass=MASS, estimated=["Cd"], rtol=1e-12, atol=1e-12, **with_)

    def test_recovered(self):
        """To the centimetres of the ranges with the models they were made with; metres off without either."""
        self.assertGreater(len(self.tracking), 50)
        self.assertEqual({light.wavelength for light in self.tracking.light}, {0.532})
        fit = self.fit(troposphere=True, station_tides=True)
        self.assertTrue(fit.converged)
        self.assertAlmostEqual(fit.rms, 1.0, delta=0.2)
        self.assertLess((np.abs(fit.x0 - self.x_true) / fit.sigma[:6]).max(), 4.5)
        self.assertLess(np.linalg.norm(fit.x0[:3] - self.x_true[:3]), 2e-4)
        self.assertIn("perth.laser_range", fit.tracking.statistics)
        rigid = self.fit(troposphere=True)
        self.assertGreater(rigid.rms, 1.5 * fit.rms)

    def test_beside_fixes(self):
        """A receiver's fixes alone have no station to move: the same estimate."""
        fixes = od.simulate_fixes(self.truth, ORBIT, START, lo.time.grid(START, START + lo.HOUR, step=60.0), mass=MASS,
                                  sigma_r=5e-3, velocities=False, seed=11)
        plain, moved = (od.estimate(self.uni, START, START + lo.HOUR, fixes, mass=MASS, station_tides=tides)
                        for tides in (False, True))
        np.testing.assert_array_equal(plain.x0, moved.x0)

    def test_what_each_adds(self):
        """The air lengthens a range by metres, the tide moves a station by decimetres."""
        vacuum = self.simulated(sigma=1e-9)
        air = self.simulated(sigma=1e-9, troposphere=True, light=GREEN)
        tide = self.simulated(sigma=1e-9, station_tides=True)
        self.assertEqual(len(vacuum), len(air))
        longer = air.values - vacuum.values
        self.assertGreater(longer.min(), 2.0e-3)
        self.assertLess(longer.max(), 0.03)
        moved = np.abs(tide.values[:40] - vacuum.values[:40])
        self.assertGreater(moved.max(), 2e-5)
        self.assertLess(moved.max(), 5e-4)

    def test_refused(self):
        """The air without the weather, the tide without the bodies that raise it."""
        dark = self.simulated()
        self.assertEqual(set(dark.light), {None})
        with self.assertRaisesRegex(lo.Error, "light"):
            self.fit(dark, troposphere=True)
        alone = copy.deepcopy(self.uni)
        alone.bodies = [alone.bodies["Earth"], alone.bodies["Sun"]]
        alone.dynamics["leo"].forces = [f for f in alone.dynamics["leo"].forces if getattr(f, "body", "") != "Moon"]
        with self.assertRaisesRegex(lo.Error, "the Moon and the Sun among the universe's bodies"):
            od.estimate(alone, START, END, dark, x0=self.guess, mass=MASS, station_tides=True)


class File(unittest.TestCase):
    """A Consolidated Laser Ranging Data file."""

    def test_read(self):
        """Every station by its number, or those named; each point at its reception with its weather."""
        t = od.Tracking.read_crd(CRD, sigma=2e-5)
        self.assertEqual(t.stations, ["7001", "7002"])
        self.assertEqual(t.kind, ["laser_range"] * 3)
        np.testing.assert_allclose(t.values, np.array([0.04, 0.05, 0.045]) * 299792.458 / 2, rtol=1e-15)
        self.assertLess(abs(t.epochs[0] - lo.Epoch("2026-03-09T23:53:20.040 UTC")), 1e-7)
        self.assertAlmostEqual(t.light[0].pressure, 900.0 + 10.0 / 6.0, places=9)
        self.assertIsNone(t.light[2])
        one = od.Tracking.read_crd(
            CRD, sigma=2e-5, stations={"7001": "alpha"}, satellite="ball", centre_of_mass=2.51e-4
        )
        self.assertEqual(one.station, ["alpha"] * 2)
        np.testing.assert_allclose(one.values - t.values[:2], 2.51e-4, rtol=0, atol=1e-11)

    def test_load(self):
        """From a file; what is no such file says so."""
        with tempfile.TemporaryDirectory() as folder:
            path = pathlib.Path(folder) / "ball.np2"
            path.write_text(CRD)
            self.assertEqual(len(od.Tracking.load_crd(path, sigma=2e-5)), 3)
            with self.assertRaisesRegex(lo.Error, "none.np2"):
                od.Tracking.load_crd(pathlib.Path(folder) / "none.np2", sigma=2e-5)
        with self.assertRaises(lo.Error):
            od.Tracking.read_crd("CCSDS_TDM_VERS = 2.0\n", sigma=2e-5)


class Placed(unittest.TestCase):
    """A station by its coordinates."""

    def test_station_at(self):
        """Its place on the universe's own ellipsoid, so that its coordinates are the ones given."""
        uni = lo.Universe.load(UNIVERSE)
        r = np.array([-2389.0064, 5043.3302, -3078.5259])
        station = uni.station_at("7090", r, mask=math.radians(10))
        self.assertEqual((station.name, station.body, station.axes), ("7090", "Earth", "itrf"))
        self.assertAlmostEqual(station.mask, math.radians(10))
        uni.stations.append(station)
        back = uni.state("7090", START, center="Earth", axes="itrf")
        np.testing.assert_allclose(back[:3], r, rtol=0, atol=1e-9)
        kiruna = uni.stations["kiruna"]
        again = uni.station_at("again", uni.state("kiruna", START, center="Earth", axes="itrf")[:3], axes="itrf")
        np.testing.assert_allclose(
            [again.latitude, again.longitude, again.height], [kiruna.latitude, kiruna.longitude, kiruna.height],
            rtol=0, atol=1e-9)  # fmt: skip

    def test_refused(self):
        """Metres for kilometres' place, axes that are none, a universe without any."""
        uni = lo.Universe.load(UNIVERSE)
        with self.assertRaisesRegex(ValueError, "no body-fixed axes 'equator'"):
            uni.station_at("s", [6378.0, 0.0, 0.0], axes="equator")
        with self.assertRaisesRegex(ValueError, "coordinates in km"):
            uni.station_at("s", [-2389006.4, 5043330.2, -3078525.9])
        with self.assertRaisesRegex(ValueError, "coordinates in km"):
            uni.station_at("s", [0.0, 0.0, 0.0])
        uni.axes = [uni.axes["equator"]]
        with self.assertRaisesRegex(ValueError, "no body-fixed axes"):
            uni.station_at("s", [6378.0, 0.0, 0.0])


if __name__ == "__main__":
    unittest.main()
