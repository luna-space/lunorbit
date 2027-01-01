# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The averaged design's tables in Python (spec 0032 increment 3.9): the setups' classes keep their constructors and
gain the described classes' methods: ==, copy, to_dict, from_dict."""

import math
import unittest

import numpy as np

import lunorbit
from lunorbit import transfer as tr

MU = 398600.4415
DEG = math.pi / 180.0


def model():
    bodies = tr.AveragedBodies(lunorbit.Epoch("2030-03-01T00:00:00 TDB"), moon=False)
    drag = tr.AveragedDrag(2.2e-5, 400.0, 3.7e-3, 58.5, rotation=7.292115e-5, flattening=1 / 298.257)
    return tr.AveragedModel(
        mu=MU,
        thrust=1.5e-5,
        exhaust=14.7,
        j2=1.0826359e-3,
        radius=6378.1363,
        fraction=0.8,
        placement="effectivity",
        pointing=[1e-3, -2e-3, 3e-3],
        drag=drag,
        bodies=bodies,
        eclipses=True,
        sun_exclusion=10 * DEG,
    )


class Tables(unittest.TestCase):
    def test_model(self):
        m = model()
        d = m.to_dict()
        self.assertEqual(d["placement"], "effectivity")
        # Quantities are written in the internal units, as the C++ writer does.
        self.assertEqual(d["thrust"], "1.5e-05 kN")
        self.assertEqual(lunorbit.quantity(d["thrust"], "N"), 0.015)
        back = tr.AveragedModel.from_dict(d)
        self.assertEqual(back, m)
        self.assertEqual(back.placement, "effectivity")
        self.assertEqual(back.bodies.epoch, lunorbit.Epoch("2030-03-01T00:00:00 TDB"))
        self.assertEqual(back.drag.scale_height, 58.5)
        c = m.copy()
        self.assertEqual(c, m)
        self.assertIsNot(c, m)
        self.assertNotEqual(tr.AveragedModel(mu=MU, thrust=1e-5, exhaust=15.0), m)

    def test_bodies_about_the_moon(self):
        # Spec 0041 (5), (6): about the Moon the Sun and the Earth pull by default; the Moon's pull refused there and
        # the Earth's about the Earth; the centre written and read back by name.
        epoch = lunorbit.Epoch("2030-03-01T00:00:00 TDB")
        earth = tr.AveragedBodies(epoch)
        self.assertEqual((earth.center, earth.earth_gm), ("earth", 0.0))
        self.assertGreater(earth.moon_gm, 0.0)
        moon = tr.AveragedBodies(epoch, center="moon")
        self.assertEqual((moon.center, moon.moon_gm, moon.earth_gm), ("moon", 0.0, 398600.435436))
        self.assertEqual(tr.AveragedBodies(epoch, center="moon", earth=False).earth_gm, 0.0)
        self.assertEqual(tr.AveragedBodies(epoch, center="moon", moon=False).moon_gm, 0.0)
        for wrong in ({"center": "moon", "moon": True}, {"earth": True}, {"center": "mars"}):
            with self.subTest(**wrong), self.assertRaises(lunorbit.Error):
                tr.AveragedBodies(epoch, **wrong)
        d = moon.to_dict()
        self.assertEqual(d["center"], "moon")
        self.assertEqual(tr.AveragedBodies.from_dict(d), moon)
        self.assertNotIn("center", earth.to_dict())

    def test_target(self):
        t = tr.TransferTarget(42164.0, None, e=1e-4, raan=1.2, i_max=0.1 * DEG)
        d = t.to_dict()
        # The free and open values are left out: i is free within its range.
        self.assertEqual(set(d), {"a", "e", "raan", "i_max"})
        back = tr.TransferTarget.from_dict(d)
        self.assertEqual(back, t)
        self.assertIsNone(back.aop)
        self.assertIsNone(back.a_min)
        self.assertIsNone(back.i)
        self.assertEqual(back.i_max, 0.1 * DEG)
        self.assertEqual(back.raan, 1.2)
        free = tr.TransferTarget(None, 0.0)
        self.assertNotIn("a", free.to_dict())
        self.assertIsNone(tr.TransferTarget.from_dict(free.to_dict()).a)

    def test_setups(self):
        x0 = tr.averaged_state(6878.0, 1e-3, 53 * DEG, 0.3, 0.2, 1000.0)
        target = tr.TransferTarget(7178.0, 53 * DEG, e=1e-3)
        path = [tr.PathConstraint("perigee_radius", min=6578.0), tr.PathConstraint("sun_angle", min=10 * DEG)]
        s = tr.TransferSetup(model(), x0, target, nodes=8, duration=86400.0 * 90, fraction="nodes", path=path)
        d = s.to_dict()
        self.assertEqual(d["fraction"], "nodes")
        self.assertEqual(len(d["x0"]), 6)
        back = tr.TransferSetup.from_dict(d)
        self.assertEqual(back, s)
        self.assertEqual(back.fraction, "nodes")
        self.assertEqual([p.function for p in back.path], ["perigee_radius", "sun_angle"])
        self.assertIsNone(back.path[0].max)
        self.assertTrue(np.array_equal(back.x0, x0))

        guess = np.arange(15.0).reshape(3, 5) / 10.0
        thrust = tr.PhaseSetup(model(), nodes=3, intervals=12, fraction="one", guess_nodes=guess)
        coast = tr.PhaseSetup(tr.AveragedModel(mu=MU, thrust=0.0, exhaust=15.0), nodes=0, intervals=4)
        phased = tr.PhasedSetup(x0, target, [thrust, coast], duration=86400.0 * 120)
        d = phased.to_dict()
        self.assertEqual(len(d["phases"]), 2)
        self.assertEqual(len(d["phases"][0]["guess_nodes"]), 3)
        back = tr.PhasedSetup.from_dict(d)
        self.assertEqual(back, phased)
        self.assertTrue(np.array_equal(back.phases[0].guess_nodes, guess))
        self.assertEqual(tr.PhaseSetup.from_dict(d["phases"][1]), coast)

    def test_errors(self):
        with self.assertRaises(lunorbit.Error) as e:
            tr.PathConstraint.from_dict({"function": "perigee_radiu"})
        self.assertIn("did you mean 'perigee_radius'?", str(e.exception))


if __name__ == "__main__":
    unittest.main()
