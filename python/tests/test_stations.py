# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Ground station geometry from Python (spec 0022, increment 1): the bindings against the C++ tests' reference data
(PyERFA's gd2gc for the station, an independent NumPy formulation for the look angles), the mask and its errors."""

import math
import os
import pathlib
import unittest

import numpy as np

import lunorbit

SOURCE = pathlib.Path(os.environ.get("LUNORBIT_SOURCE_DIR", pathlib.Path(__file__).resolve().parents[2]))
REFERENCE = SOURCE / "oracle" / "independent" / "data" / "station_reference.txt"


def reference():
    stations, looks = {}, []
    for line in REFERENCE.read_text().splitlines():
        if line.startswith("#"):
            continue
        kind, name, *values = line.split()
        values = [float(x) for x in values]
        if kind == "station":
            stations[name] = (values[:3], np.array(values[3:]))
        else:
            looks.append((name, np.array(values[:3]), np.array(values[3:6]), values[6:]))
    return stations, looks


class StationTest(unittest.TestCase):
    def test_position_and_look_angles(self):
        stations, looks = reference()
        for name, (geodetic, position) in stations.items():
            np.testing.assert_allclose(lunorbit.universe.station_position(*geodetic), position, rtol=0, atol=1e-9, err_msg=name)
        for name, r, v, (azimuth, elevation, distance, rate) in looks:
            a = lunorbit.universe.look_angles(r, v, *stations[name][0])
            self.assertLess(abs(math.remainder(a.azimuth - azimuth, 2 * math.pi)), 1e-8)
            self.assertAlmostEqual(a.elevation, elevation, delta=1e-8)
            self.assertAlmostEqual(a.range, distance, delta=1e-6)
            self.assertAlmostEqual(a.range_rate, rate, delta=1e-6)
        self.assertIn("LookAngles(azimuth=", repr(a))

    def test_axes(self):
        axes = lunorbit.universe.topocentric_axes(math.radians(67.857), math.radians(20.964))
        np.testing.assert_allclose(axes @ axes.T, np.eye(3), atol=1e-15)
        self.assertAlmostEqual(axes[2][2], math.sin(math.radians(67.857)), delta=1e-15)

    def test_doppler_and_mask(self):
        self.assertAlmostEqual(lunorbit.universe.doppler_shift(-7.5, 2.2e9), 7.5 * 2.2e9 / lunorbit.universe.speed_of_light, delta=1e-6)
        deg = math.radians
        horizon = [(deg(340), deg(2)), (deg(30), deg(4))]  # any order: the binding sorts them
        self.assertAlmostEqual(lunorbit.universe.mask_elevation(0.0, 0.0, horizon), deg(2.8), delta=1e-15)
        self.assertEqual(lunorbit.universe.mask_elevation(1.0, deg(5)), deg(5))
        with self.assertRaisesRegex(lunorbit.Error, "twice"):
            lunorbit.universe.mask_elevation(0.0, 0.0, [(1.0, 0.1), (1.0, 0.2)])
        with self.assertRaisesRegex(lunorbit.Error, "azimuths"):
            lunorbit.universe.mask_elevation(0.0, 0.0, [(-0.1, 0.1), (1.0, 0.2)])
        with self.assertRaisesRegex(lunorbit.Error, "ellipsoid"):
            lunorbit.universe.station_position(0.0, 0.0, 0.0, flattening=1.5)


if __name__ == "__main__":
    unittest.main()
