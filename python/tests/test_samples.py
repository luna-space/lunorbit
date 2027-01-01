# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Spec 0031 increments 2 and 3: a commanded law flown by many samples (tr.fly_samples), each the same bits as
fly_transfer of its own start, mass and spacecraft (on the host's threads, alone or as one batch), and on the device to
its rounding: the small raise of the full shooting's test (1.2 km at 80 %)."""

import math
import unittest

import numpy as np

import lunorbit
from lunorbit import transfer as tr

MU = 398600.4415
RADIUS = 6378.137
J2 = 1.0826359e-3
THRUST = 1.5e-5
EXHAUST = 9.80665e-3 * 1500.0


def averaged(thrust=THRUST, exhaust=EXHAUST, pointing=(0.0, 0.0, 0.0)) -> tr.AveragedModel:
    return tr.AveragedModel(
        mu=MU, thrust=thrust, exhaust=exhaust, j2=J2, radius=RADIUS, samples=32, fraction=0.8, pointing=pointing
    )


class SamplesTest(unittest.TestCase):
    def test_each_sample_is_fly_transfer(self):
        model = lunorbit.model.ModelDescription(
            bodies=[lunorbit.model.Body(name="Earth", naif_id=399, gm=MU, radius=RADIUS, j2=J2)],
            dynamics=lunorbit.model.Dynamics(center="Earth", forces=[lunorbit.universe.PointMass(body="Earth"), lunorbit.universe.ZonalJ2(body="Earth")]),
        ).build()
        x0 = tr.averaged_state(RADIUS + 500.0, 0.0, math.radians(53.0), math.radians(30.0), 0.0, 150.0)
        target = tr.TransferTarget(a=RADIUS + 501.2, i=math.radians(53.0005), e=None)
        setup = tr.TransferSetup(averaged(), x0, target, nodes=2)
        design = tr.collocated_transfer(setup, intervals=4)
        self.assertTrue(design.met)
        t0 = lunorbit.Epoch("2026-01-02T00:00:00 TDB")
        start = tr.coasting_state(model, t0, x0, mu=MU).x
        starts = np.array([start, start + [0.001, 0.0, 0.0, 0.0, 1e-6, 0.0], start])
        masses = np.array([150.0, 149.9, 150.05])
        pointing = (0.001, -0.002, 0.0005)
        spacecraft = np.array([[1.0, 1.0, 0.0, 0.0, 0.0], [1.01, 0.99, *pointing], [0.995, 1.0, 0.0, 0.0, 0.0]])
        until = np.array([0.0, 0.0, 0.5 * design.duration])
        flown = tr.fly_samples(
            model, t0, starts, masses, setup, design.nodes, design.duration, spacecraft=spacecraft, until=until,
            threads=2,
        )  # fmt: skip
        self.assertEqual(flown.ends.shape, (3, 6))
        self.assertEqual(flown.failures, ["", "", ""])
        for k in range(3):
            x = np.array(x0)
            x[5] = masses[k]
            own = tr.TransferSetup(
                averaged(THRUST * spacecraft[k, 0], EXHAUST * spacecraft[k, 1], tuple(spacecraft[k, 2:])), x, target,
                nodes=2,
            )  # fmt: skip
            alone = tr.fly_transfer(
                model, t0, starts[k], own, design.nodes, design.duration, until=until[k] or None
            )
            np.testing.assert_array_equal(flown.ends[k], alone.end)
            self.assertEqual(flown.masses[k], alone.end_mass)
            self.assertEqual(flown.steps[k], alone.steps)
        # Their spacecraft and starts make them differ.
        self.assertGreater(np.linalg.norm(flown.ends[1] - flown.ends[0]), 1e-3)
        # Increment 3: the samples as one batch on the host's threads, the same bits; on the device, the same to the
        # rounding of its elementary functions.
        batch = tr.fly_samples(
            model, t0, starts, masses, setup, design.nodes, design.duration, spacecraft=spacecraft, until=until,
            threads=2, device="cpu-batch",
        )  # fmt: skip
        np.testing.assert_array_equal(batch.ends, flown.ends)
        np.testing.assert_array_equal(batch.masses, flown.masses)
        np.testing.assert_array_equal(batch.steps, flown.steps)
        self.assertEqual(batch.failures, ["", "", ""])
        if lunorbit.cuda and lunorbit.cuda_devices():
            device = tr.fly_samples(
                model, t0, starts, masses, setup, design.nodes, design.duration, spacecraft=spacecraft, until=until,
                device="gpu",
            )  # fmt: skip
            self.assertEqual(device.failures, ["", "", ""])
            for k in range(3):
                for part in (slice(0, 3), slice(3, 6)):
                    size = np.linalg.norm(flown.ends[k, part])
                    self.assertLess(np.linalg.norm(device.ends[k, part] - flown.ends[k, part]), 1e-9 * size)
            np.testing.assert_array_equal(device.masses, flown.masses)
        elif not lunorbit.cuda:
            with self.assertRaises(lunorbit.Error):
                tr.fly_samples(
                    model, t0, starts, masses, setup, design.nodes, design.duration, spacecraft=spacecraft,
                    device="gpu",
                )  # fmt: skip
        with self.assertRaises(lunorbit.Error):
            tr.fly_samples(model, t0, starts, masses[:2], setup, design.nodes, design.duration, spacecraft=spacecraft)
        with self.assertRaises(lunorbit.Error):
            tr.fly_samples(
                model, t0, starts, masses, setup, design.nodes, design.duration, spacecraft=spacecraft, device="tpu"
            )


if __name__ == "__main__":
    unittest.main()
