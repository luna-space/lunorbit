# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Units from Python (spec 0007 revision 7): a value with its unit read in the unit the caller asks for, as lunorbit's
files read units."""

import math
import unittest

import lunorbit


class QuantityTest(unittest.TestCase):
    def test_values(self):
        self.assertEqual(lunorbit.quantity("10000 km", "km"), 10000.0)
        self.assertEqual(lunorbit.quantity("53.5 deg", "deg"), 53.5)  # its own unit: exact
        self.assertEqual(lunorbit.quantity("0.3 N", "mN"), 300.0)
        self.assertEqual(lunorbit.quantity("42164137 m", "km"), 42164.137)
        self.assertEqual(lunorbit.quantity("1 d", "s"), 86400.0)
        self.assertEqual(lunorbit.quantity("7.5 km/s", "m/s"), 7500.0)
        self.assertAlmostEqual(lunorbit.quantity("90 deg", "rad"), math.pi / 2, delta=1e-16)

    def test_errors(self):
        with self.assertRaisesRegex(ValueError, r"'500' needs a unit of length \(km\)"):
            lunorbit.quantity("500", "km")
        with self.assertRaisesRegex(ValueError, r"unit 'km' is a length, expected an angle \(deg\)"):
            lunorbit.quantity("500 km", "deg")
        with self.assertRaisesRegex(ValueError, "unknown symbol 'furlong'"):
            lunorbit.quantity("1 furlong", "km")


if __name__ == "__main__":
    unittest.main()
