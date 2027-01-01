# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The patched conic of a direct transfer (spec 0036 section 6; test 6), `lunorbit.orbits.patched_conic`: its two
legs flown to their ends by the engine's DOP853 at 1e-13 about a point mass (the integrator against SciPy's in spec
0003). Lambert's problem: test_orbits.py."""

import math
import unittest

import numpy as np

import lunorbit
from lunorbit import _patched_conic as conics  # the module behind lunorbit.orbits' names, for its private parts
from lunorbit import orbits

T0 = lunorbit.Epoch("2026-01-01T00:00:00 TDB")

# de Almeida Jr et al. (2021)'s Earth and Moon (spec 0036 test 7): their distance and rate, the mass ratio.
DISTANCE = 384405.0
RATE = 2.66186135e-6
MASS_RATIO = 0.0121506683
MU_EARTH = (1.0 - MASS_RATIO) * RATE**2 * DISTANCE**3
MU_MOON = MASS_RATIO * RATE**2 * DISTANCE**3


def flown(r, v, duration, mu):
    """The state (r, v) flown `duration` seconds about a point mass of gm `mu`."""
    description = lunorbit.model.ModelDescription(
        bodies=[lunorbit.model.Body(name="Earth", naif_id=399, gm=mu, radius=1.0)],
        dynamics=lunorbit.model.Dynamics(center="Earth", forces=[lunorbit.universe.PointMass(body="Earth")]),
    )
    model = description.build()
    trajectory = lunorbit.model.propagate(model, T0, np.concatenate([r, v]), T0 + duration, rtol=1e-13, atol=1e-13)
    return np.asarray(trajectory.state(T0 + duration))


class PatchedConic(unittest.TestCase):
    def check_legs(self, p, r0, rf):
        """Both legs flown: the primary's from the departure to the sphere, where the secondary is; the secondary's
        from there to its periapsis, at the radius asked with no radial velocity."""
        n = math.sqrt((MU_EARTH + MU_MOON) / DISTANCE**3)
        theta = p.departure_angle
        x0 = r0 * np.array([math.cos(theta), math.sin(theta), 0.0])
        v0 = p.departure_speed * np.array([-math.sin(theta), math.cos(theta), 0.0])
        at_sphere = flown(x0, v0, p.sphere_time, MU_EARTH)
        angle = n * p.sphere_time
        moon = DISTANCE * np.array([math.cos(angle), math.sin(angle), 0.0])
        moon_v = n * DISTANCE * np.array([-math.sin(angle), math.cos(angle), 0.0])
        rs = conics.sphere_of_influence(MU_EARTH, MU_MOON, DISTANCE)
        self.assertAlmostEqual(np.linalg.norm(at_sphere[:3] - moon), rs, delta=1e-6)
        end = flown(at_sphere[:3] - moon, at_sphere[3:] - moon_v, p.time_of_flight - p.sphere_time, MU_MOON)
        self.assertAlmostEqual(np.linalg.norm(end[:3]), rf, delta=1e-6)
        self.assertAlmostEqual(float(end[:3] @ end[3:]) / rf, 0.0, delta=1e-9)  # the radial velocity
        self.assertAlmostEqual(math.hypot(*end[3:]), math.sqrt(p.v_infinity**2 + 2.0 * MU_MOON / rf), delta=1e-9)
        self.assertEqual(np.cross(end[:3], end[3:])[2] > 0.0, p.prograde)
        periapsis = math.atan2(end[1], end[0])
        self.assertAlmostEqual(math.remainder(periapsis - p.periapsis_angle, 2.0 * math.pi), 0.0, delta=1e-9)

    def test_crossings_on_arrays(self):
        # Spec 0040 test 1: the search's grid of crossing angles as one array holds what each leg by itself says.
        grid = np.linspace(-math.pi, math.pi, 181)
        escape = math.sqrt(2.0 * MU_EARTH / 6545.0)
        reached = 0
        for share in (0.5, 0.99, 0.9925, 1.0, 1.05, 1.2):
            signed = conics._signed_periapses(MU_EARTH, MU_MOON, DISTANCE, 6545.0, share * escape, grid)
            for lam, value in zip(grid, signed, strict=True):
                leg = conics._leg(MU_EARTH, MU_MOON, DISTANCE, 6545.0, share * escape, float(lam))
                self.assertEqual(leg is None, bool(np.isnan(value)), (share, lam))
                if leg is not None:
                    reached += 1
                    self.assertAlmostEqual(value / leg.signed_periapsis, 1.0, delta=1e-9)
        self.assertGreater(reached, 100)

    def test_direct_transfer(self):
        r0, rf = 6378.0 + 167.0, 1738.0 + 100.0
        self.assertIs(orbits.patched_conic, conics.patched_conic)
        self.assertIs(orbits.PatchedConic, conics.PatchedConic)
        self.assertIs(orbits.sphere_of_influence, conics.sphere_of_influence)
        slowest = conics.patched_conic(MU_EARTH, MU_MOON, DISTANCE, r0, rf)
        self.check_legs(slowest, r0, rf)
        self.assertTrue(slowest.prograde)
        # de Almeida et al.'s optimum in the CR3BP: 3134.60 and 812.33 m/s in 4.554 days.
        self.assertAlmostEqual(slowest.departure_delta_v, 3.1343, delta=1e-4)
        self.assertAlmostEqual(slowest.arrival_delta_v, 0.7854, delta=1e-4)
        self.assertAlmostEqual(slowest.time_of_flight / 86400.0, 4.704, delta=1e-3)
        quicker = conics.patched_conic(MU_EARTH, MU_MOON, DISTANCE, r0, rf, 3.0 * 86400.0)
        self.check_legs(quicker, r0, rf)
        self.assertAlmostEqual(quicker.time_of_flight, 3.0 * 86400.0, delta=1e-3)
        self.assertGreater(quicker.departure_delta_v, slowest.departure_delta_v)
        clockwise = conics.patched_conic(MU_EARTH, MU_MOON, DISTANCE, r0, rf, prograde=False)
        self.check_legs(clockwise, r0, rf)
        self.assertFalse(clockwise.prograde)
        with self.assertRaisesRegex(ValueError, r"no direct transfer of 5 days .* reaches 0\.57\d+ to 4\.70\d+ days"):
            conics.patched_conic(MU_EARTH, MU_MOON, DISTANCE, r0, rf, 5.0 * 86400.0)


if __name__ == "__main__":
    unittest.main()
