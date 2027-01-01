# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""A transfer solved again in a model's full dynamics by multiple shooting (spec 0030, increment 4): the small raise
of the C++ test (1.2 km in 2.3 hours on point mass and J2, 80 % of each revolution thrusting, the eccentricity free)
from the collocation's law; and with the engine off in the Earth's shadow (spec 0041 test 4)."""

import math
import os
import unittest

import numpy as np

import lunorbit
from lunorbit import transfer as tr

MU = 398600.4415
RADIUS = 6378.137
J2 = 1.0826359e-3


class FullShootingTest(unittest.TestCase):
    def test_small_raise(self):
        model = lunorbit.model.ModelDescription(
            bodies=[lunorbit.model.Body(name="Earth", naif_id=399, gm=MU, radius=RADIUS, j2=J2)],
            dynamics=lunorbit.model.Dynamics(center="Earth", forces=[lunorbit.universe.PointMass(body="Earth"), lunorbit.universe.ZonalJ2(body="Earth")]),
        ).build()
        averaged = tr.AveragedModel(
            mu=MU, thrust=1.5e-5, exhaust=9.80665e-3 * 1500.0, j2=J2, radius=RADIUS, samples=32, fraction=0.8
        )
        x0 = tr.averaged_state(RADIUS + 500.0, 0.0, math.radians(53.0), math.radians(30.0), 0.0, 150.0)
        target = tr.TransferTarget(a=RADIUS + 501.2, i=math.radians(53.0005), e=None)
        setup = tr.TransferSetup(averaged, x0, target, nodes=2)
        design = tr.collocated_transfer(setup, intervals=4)
        self.assertTrue(design.met)
        t0 = lunorbit.Epoch("2026-01-02T00:00:00 TDB")
        start = tr.coasting_state(model, t0, x0, mu=MU)
        heard = []
        r = tr.full_shooting(
            model, t0, start.x, setup, design.nodes, design.duration, segments=3, threads=2, optimality=1e-5,
            progress=heard.append,
        )  # fmt: skip
        self.assertTrue(r.converged and r.met)
        self.assertEqual(r.stop, "converged")
        self.assertEqual(len(heard), len(r.history))
        self.assertEqual(r.nodes.shape, (2, 5))
        self.assertEqual(r.states.shape, (4, 6))
        self.assertEqual(len(r.masses), 4)
        # The segments' boundaries are at the first guess's node passes, within a quarter of a revolution of thirds.
        self.assertEqual(r.times[0], 0.0)
        self.assertAlmostEqual(r.times[-1], r.duration, delta=1e-9)
        np.testing.assert_allclose(r.times, r.duration * np.arange(4) / 3.0, atol=0.26 * 5700.0)
        self.assertTrue(np.all(np.diff(r.times) > 0.0))
        np.testing.assert_array_equal(r.states[0], start.x)
        # The full dynamics' answer is the averaged design's within 2 %, the target's a met at the last state's mean.
        self.assertLess(abs(r.duration / design.duration - 1.0), 0.02)
        a = r.arrival[0] / (1.0 - r.arrival[1] ** 2 - r.arrival[2] ** 2)
        self.assertLess(abs(a - (RADIUS + 501.2)), 1e-3)
        reached = tr.coasting_mean(model, t0 + r.duration, r.states[-1], mu=MU, mass=r.masses[-1])
        np.testing.assert_allclose(reached[:5], r.arrival[:5], rtol=1e-6, atol=1e-8)
        # The mass is the start's less the engine's flow over its time on.
        self.assertAlmostEqual(r.propellant, 1.5e-5 / (9.80665e-3 * 1500.0) * r.on_time, delta=1e-6)
        self.assertAlmostEqual(r.on_time / r.duration, 0.8, delta=0.02)
        self.assertGreaterEqual(r.switches, 4)
        self.assertGreater(r.values, 0)
        self.assertGreater(r.derivatives, 0)
        self.assertEqual((r.nodes_evaluated, r.jacobian_seconds), (0, 0.0))
        # The values call's flights kept for the partials at the same point: taken nearly every time, the same bits.
        self.assertGreater(r.kept_flights, r.derivatives // 2)
        unkept = tr.full_shooting(
            model, t0, start.x, setup, design.nodes, design.duration, segments=3, threads=2, optimality=1e-5,
            keep_flights=False,
        )  # fmt: skip
        self.assertEqual(unkept.kept_flights, 0)
        np.testing.assert_array_equal(unkept.states, r.states)
        # Spec 0030 increment 5: pass 2 from the model's node Jacobians in one batch a call: on the host's threads the
        # same bits; on the device (a CUDA build with one) the same answer to the rounding.
        batched = tr.full_shooting(
            model, t0, start.x, setup, design.nodes, design.duration, segments=3, threads=2, optimality=1e-5,
            device="cpu-batch",
        )  # fmt: skip
        self.assertEqual((batched.iterations, batched.duration), (r.iterations, r.duration))
        np.testing.assert_array_equal(batched.states, r.states)
        self.assertGreater(batched.nodes_evaluated, 100 * batched.derivatives)
        self.assertGreater(batched.jacobian_seconds, 0.0)  # pass 1 the values call's: kept_flights
        self.assertGreater(batched.pass2_seconds, 0.0)
        if lunorbit.cuda_devices():
            device = tr.full_shooting(
                model, t0, start.x, setup, design.nodes, design.duration, segments=3, threads=2, optimality=1e-5,
                device="gpu",
            )  # fmt: skip
            self.assertTrue(device.converged and device.met)
            self.assertAlmostEqual(device.duration, r.duration, delta=1e-6)
            self.assertGreater(device.nodes_evaluated, 0)
        elif not lunorbit.cuda:
            with self.assertRaises(lunorbit.Error):
                tr.full_shooting(model, t0, start.x, setup, design.nodes, design.duration, device="gpu")
        with self.assertRaises(lunorbit.Error):
            tr.full_shooting(model, t0, start.x, setup, design.nodes, design.duration, device="tpu")
        for update in ("rank_one", "damped_bfgs"):
            other = tr.full_shooting(
                model, t0, start.x, setup, design.nodes, design.duration, segments=3, threads=2, optimality=1e-5,
                update=update, max_iterations=60,
            )  # fmt: skip
            self.assertTrue(other.met)
        self.assertEqual(r.node, 0.0)
        # Every row by name with its violation over its tolerance; LUNOPT's diagnosis where asked.
        self.assertEqual(len(r.rows), 14 + 2)  # the two inner boundaries' defects, the target's rows
        self.assertEqual((r.rows[0], r.rows[-1]), ("defect[0].p", "tan2_half_i"))
        self.assertLessEqual(max(abs(v) for v in r.violations), 1.0)
        self.assertIsNone(r.diagnosis)
        diagnosed = tr.full_shooting(
            model, t0, start.x, setup, design.nodes, design.duration, segments=3, threads=2, optimality=1e-5,
            stages=2, diagnosis=True,
        )  # fmt: skip
        self.assertTrue(diagnosed.converged)
        # Two stages for their targets alone, then the optimisation.
        self.assertEqual((diagnosed.stages, len(diagnosed.stage_iterations)), (2, 3))
        self.assertIn("rank 16 of 16", str(diagnosed.diagnosis))
        self.assertAlmostEqual(diagnosed.duration, r.duration, delta=1.0)
        # The start's node free, the target's given 0.02 deg from the start's: the start turned to arrive in the plane
        # (J2 takes it 0.45 deg the other way meanwhile).
        slot = tr.TransferTarget(a=RADIUS + 501.2, i=math.radians(53.0005), e=None, raan=math.radians(30.02))
        turned = tr.full_shooting(
            model, t0, start.x, tr.TransferSetup(averaged, x0, slot, nodes=2), design.nodes, design.duration,
            segments=3, threads=2, optimality=1e-5, free_node=True,
        )  # fmt: skip
        self.assertTrue(turned.converged and turned.met)
        self.assertAlmostEqual(math.degrees(turned.node), 0.47, delta=0.05)
        self.assertAlmostEqual(math.atan2(turned.arrival[4], turned.arrival[3]), math.radians(30.02), delta=2e-6)
        with self.assertRaises(lunorbit.Error):
            tr.full_shooting(
                model, t0, start.x, setup, design.nodes, design.duration, free_node=True
            )  # the target's node free too
        with self.assertRaises(lunorbit.Error):
            tr.full_shooting(model, t0, start.x, setup, design.nodes, design.duration, update="newton")
        timed = tr.TransferSetup(averaged, x0, target, nodes=2, duration=design.duration * 1.2, fraction="one")
        with self.assertRaises(lunorbit.Error):
            tr.full_shooting(model, t0, start.x, timed, design.nodes, design.duration)

    def test_small_raise_in_the_shadow(self):
        # Spec 0041 test 4 from Python: the design with eclipses (the Sun's place at the start, no pull), its law
        # solved again with the engine off where the flight model's shadow factor is below one half (J2 with the
        # Earth's shadow: radiation pressure on a negligible area). On 2026-01-02 a third of each revolution is dark.
        t0 = lunorbit.Epoch("2026-01-02T00:00:00 TDB")
        model = lunorbit.model.ModelDescription(
            ephemerides=[os.environ["LUNORBIT_DE432S"]],
            parameters=[lunorbit.universe.Parameter(name="Cr", value=1.0)],
            bodies=[
                lunorbit.model.Body(name="Earth", naif_id=399, gm=MU, radius=RADIUS, j2=J2,
                              shape=lunorbit.universe.Shape(equatorial_radius=RADIUS, flattening=0.0)),
                lunorbit.model.Body(name="Sun", naif_id=10, gm=132712440041.93938,
                              shape=lunorbit.universe.Shape(equatorial_radius=695700.0, flattening=0.0)),
            ],
            dynamics=lunorbit.model.Dynamics(
                center="Earth",
                span=lunorbit.universe.Span(start=t0 + -86400.0, end=t0 + 2 * 86400.0),
                forces=[
                    lunorbit.universe.PointMass(body="Earth"),
                    lunorbit.universe.ZonalJ2(body="Earth"),
                    lunorbit.universe.SolarRadiationPressure(body="Sun", scale="Cr", area=1e-12, mass=150.0, cr=1.0,
                                                    occulters=["Earth"]),
                ],
            ),
        ).build()  # fmt: skip
        averaged = tr.AveragedModel(
            mu=MU, thrust=1.5e-5, exhaust=9.80665e-3 * 1500.0, j2=J2, radius=RADIUS, samples=64, eclipses=True,
            bodies=tr.AveragedBodies(t0, sun=False, moon=False),
        )  # fmt: skip
        x0 = tr.averaged_state(RADIUS + 500.0, 0.0, math.radians(53.0), math.radians(30.0), 0.0, 150.0)
        target = tr.TransferTarget(a=RADIUS + 501.2, i=math.radians(53.0005), e=None)
        setup = tr.TransferSetup(averaged, x0, target, nodes=2)
        design = tr.collocated_transfer(setup, intervals=4)
        self.assertTrue(design.met)
        start = tr.coasting_state(model, t0, x0, mu=MU)
        r = tr.full_shooting(
            model, t0, start.x, setup, design.nodes, design.duration, segments=3, threads=2, optimality=1e-5
        )
        self.assertTrue(r.converged and r.met)
        a = r.arrival[0] / (1.0 - r.arrival[1] ** 2 - r.arrival[2] ** 2)
        self.assertLess(abs(a - (RADIUS + 501.2)), 1e-3)
        # The engine off in the shadow: on about two thirds of the time, its mass its own (spec 0041 (4)).
        self.assertGreater(r.switches, 2)
        self.assertAlmostEqual(r.on_time / r.duration, 0.62, delta=0.05)
        self.assertAlmostEqual(r.propellant, 1.5e-5 / (9.80665e-3 * 1500.0) * r.on_time, delta=1e-6)
        self.assertLess(abs(r.duration / design.duration - 1.0), 0.05)
        # The answer's law flown with the engine's own switch (spec 0041 2.3): where the segments end, its mass its
        # own; the design's switch counts the engine on throughout.
        own = tr.fly_transfer(model, t0, start.x, setup, r.nodes, r.duration, switch="engine")
        self.assertLess(np.linalg.norm(own.end[:3] - r.states[-1][:3]), 1e-5)
        self.assertEqual(own.switches, r.switches)
        self.assertAlmostEqual(own.on_time, r.on_time, delta=0.01)
        self.assertAlmostEqual(own.end_mass, 150.0 - 1.5e-5 / (9.80665e-3 * 1500.0) * own.on_time, delta=1e-12)
        designed = tr.fly_transfer(model, t0, start.x, setup, r.nodes, r.duration)
        self.assertEqual((designed.on_time, designed.switches), (0.0, 0))
        self.assertLess(designed.end_mass, own.end_mass - 1e-3)
        with self.assertRaises(lunorbit.Error):
            tr.fly_transfer(model, t0, start.x, setup, r.nodes, r.duration, switch="dimmer")
        # A later switch (a threshold nearer the umbra) keeps the engine on longer; outside ( 0, 1 ) it is refused.
        late = tr.full_shooting(
            model, t0, start.x, setup, design.nodes, design.duration, segments=3, threads=2, optimality=1e-5,
            light_threshold=0.01,
        )  # fmt: skip
        self.assertTrue(late.converged)
        self.assertGreater(late.on_time / late.duration, r.on_time / r.duration)
        with self.assertRaises(lunorbit.Error):
            tr.full_shooting(model, t0, start.x, setup, design.nodes, design.duration, light_threshold=1.0)
        # A model without the body's shadow cannot switch the engine by it.
        plain = lunorbit.model.ModelDescription(
            bodies=[lunorbit.model.Body(name="Earth", naif_id=399, gm=MU, radius=RADIUS, j2=J2)],
            dynamics=lunorbit.model.Dynamics(center="Earth", forces=[lunorbit.universe.PointMass(body="Earth"), lunorbit.universe.ZonalJ2(body="Earth")]),
        ).build()
        with self.assertRaisesRegex(lunorbit.Error, "shadow"):
            tr.full_shooting(plain, t0, start.x, setup, design.nodes, design.duration)


if __name__ == "__main__":
    unittest.main()
