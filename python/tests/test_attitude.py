# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The attitude along a low-thrust transfer from Python (spec 0029): a design point's revolution (option 1), the
attitudes along a collocated transfer, and the transfer and the attitudes together (option 2); the device setting."""

import math
import unittest

import numpy as np

import lunorbit
from lunorbit import transfer as tr

MU = 398600.4415
RADIUS = 6378.137
J2 = 1.0826359e-3
DEG = math.pi / 180.0


def raise_point(beta_deg: float):
    """Spec 0029 tests 1 and 2's design point: a circle at 500 km, 53 deg, the node at 30 deg, the law tangential, the
    Sun beta off the orbit's plane along the node's line."""
    model = tr.AveragedModel(mu=MU, thrust=1.5e-5, exhaust=9.80665e-3 * 1500.0, radius=RADIUS)
    t = math.tan(26.5 * DEG)
    node = 30.0 * DEG
    state = np.array([RADIUS + 500.0, 0.0, 0.0, t * math.cos(node), t * math.sin(node), 150.0])
    line = np.array([math.cos(node), math.sin(node), 0.0])
    normal = np.array([math.sin(53 * DEG) * math.sin(node), -math.sin(53 * DEG) * math.cos(node), math.cos(53 * DEG)])
    beta = beta_deg * DEG
    return model, state, np.array([1.0, 0.0, 0.0, 0.0, 0.0]), math.cos(beta) * line + math.sin(beta) * normal


def gto_to_geo(nodes: int) -> tr.TransferSetup:
    """Spec 0028 test 23's GTO (250 x 35786 km, 6 degrees) to GEO: 1000 kg, 300 mN, 1600 s; 64 samples."""
    model = tr.AveragedModel(mu=MU, thrust=3e-4, exhaust=9.80665e-3 * 1600.0, j2=J2, radius=RADIUS, samples=64)
    rp, ra = RADIUS + 250.0, RADIUS + 35786.0
    x0 = tr.averaged_state(0.5 * (rp + ra), (ra - rp) / (ra + rp), math.radians(6.0), 0.0, math.radians(178.0), 1000.0)
    return tr.TransferSetup(model, x0, tr.TransferTarget(a=42164.137, i=0.0), nodes=nodes)


SUN = np.array([-0.18, 0.9, 0.39])  # about 2027-01-01's, in EME2000
SUN = SUN / np.linalg.norm(SUN)


class AttitudeTests(unittest.TestCase):
    def test_a_revolution(self):
        model, state, costates, sun = raise_point(2.0)
        r = tr.attitude_over_revolution(model, state, costates, sun=sun, intervals=64)
        self.assertTrue(r.converged, r.stop)
        self.assertLess(r.power, 1.0)
        self.assertGreater(r.power, r.first_power)
        self.assertGreater(r.ideal_rate, tr.AttitudeLimits().rate)
        self.assertLess(r.mesh_pointing, 1e-6)
        self.assertLess(r.pointing, 1.5 * tr.mesh_cone(64))  # (30): the midpoints within the cone
        n = 128
        for name, shape in [("q", (n, 4)), ("rates", (n, 3)), ("positions", (n, 3)), ("thrust", (n, 3)),
                            ("body_y", (n, 3)), ("body_z", (n, 3))]:
            self.assertEqual(getattr(r, name).shape, shape, name)
        for name in ["longitudes", "times", "true_longitudes", "yaw", "ideal_yaw", "node_power", "weights"]:
            self.assertEqual(getattr(r, name).shape, (n,), name)
        # +Z along the law's direction at the mesh points (the even ones) and within the cone at the midpoints (30),
        # the limits held, the power at the points within (0, 1].
        self.assertLess(np.max(np.linalg.norm((r.body_z - r.thrust)[0::2], axis=1)), 1e-6)
        self.assertLess(np.max(np.linalg.norm(r.body_z - r.thrust, axis=1)), 1.5 * tr.mesh_cone(64))
        # (29): a midpoint's acceleration is its neighbours' mean.
        np.testing.assert_allclose(r.accelerations[1:-1:2], 0.5 * (r.accelerations[0:-2:2] + r.accelerations[2::2]),
                                   rtol=0, atol=1e-18)
        self.assertLessEqual(np.max(np.abs(r.rates)), tr.AttitudeLimits().rate * (1 + 1e-9))
        self.assertTrue(np.all(r.node_power <= 1.0 + 1e-12) and np.all(r.node_power > 0.99))
        # The positions on the mean orbit: 500 km up.
        self.assertAlmostEqual(float(np.linalg.norm(r.positions[0])), RADIUS + 500.0, places=6)

    def test_attitudes_along_a_transfer(self):
        setup = gto_to_geo(4)
        transfer = tr.collocated_transfer(setup, 6)
        self.assertTrue(transfer.converged)
        suns = np.tile(SUN, (3, 1))
        rs = tr.attitudes_along(setup, transfer, intervals=16, suns=suns, points=[0, 6, 12])
        self.assertEqual(len(rs), 3)
        for r in rs:
            self.assertTrue(r.met, r.stop)
            self.assertLess(r.mesh_pointing, 1e-6)
            self.assertLess(r.pointing, 1.5 * tr.mesh_cone(16))  # (30): the midpoints within the cone
            self.assertEqual(r.q.shape, (32, 4))
        # The default body follows yaw steering: the yaw flown is the ideal's, within a degree (at 64 intervals: at 16
        # the midpoints' cone is 2.7 deg, spec 0029 (30), and the yaw is that far from the ideal's).
        fine = tr.attitudes_along(setup, transfer, intervals=64, suns=suns[:1], points=[12])
        self.assertLess(np.max(np.abs(fine[0].yaw - fine[0].ideal_yaw)), math.radians(1.0))
        with self.assertRaises(lunorbit.Error):
            tr.attitudes_along(setup, transfer, suns=suns, points=[0, 6])
        # Revision 7: each point's solve within the limits given (one iteration: the points stop there, or the
        # feasibility fallback after them finishes one).
        cut = tr.attitudes_along(setup, transfer, intervals=16, suns=suns, points=[0, 6, 12], max_iterations=1)
        self.assertTrue(any(r.stop == "iterations" for r in cut))
        self.assertTrue(all(r.history[1].iteration == 1 for r in cut))

    def test_the_solves_records(self):
        # Revision 6: each point's solve as the SQP reported it, its evaluations, stationarity and seconds.
        model, state, costates, sun = raise_point(2.0)
        r = tr.attitude_over_revolution(model, state, costates, sun=sun, intervals=32)
        self.assertTrue(r.converged, r.stop)
        self.assertEqual(len(r.history), r.iterations + 1)
        self.assertEqual([it.iteration for it in r.history], list(range(r.iterations + 1)))
        last = r.history[-1]
        self.assertIsInstance(last, lunorbit.problem.SqpIteration)
        self.assertLessEqual(last.infeasibility, 1.0)
        # Converged: the answer is the last iteration's point, its violation the one reported there.
        self.assertAlmostEqual(r.infeasibility, last.infeasibility, delta=1e-12 * max(1.0, last.infeasibility))
        self.assertEqual(last.stationarity, r.stationarity)
        self.assertEqual(last.evaluations, r.evaluations)
        self.assertGreater(r.evaluations, r.iterations)
        self.assertGreaterEqual(r.seconds, last.seconds)
        self.assertGreater(r.seconds, 0.0)

    def test_progress_along_a_transfer(self):
        # Revision 6: progress hears every point once, as its solve ends, on the calling thread; the answers are the
        # same on one thread or three, with or without it.
        setup = gto_to_geo(4)
        transfer = tr.collocated_transfer(setup, 6)
        points = list(range(13))
        suns = np.tile(SUN, (len(points), 1))
        heard = []

        def progress(k, r):
            heard.append((k, r))

        threaded = tr.attitudes_along(setup, transfer, intervals=16, suns=suns, threads=3, progress=progress)
        self.assertEqual(sorted(k for k, _ in heard), points)
        alone = tr.attitudes_along(setup, transfer, intervals=16, suns=suns, points=points, threads=1)
        for k, r in heard:
            for a in (threaded[k], alone[k]):
                self.assertEqual(r.iterations, a.iterations)
                self.assertEqual(r.evaluations, a.evaluations)
                self.assertEqual(r.stop, a.stop)
                self.assertEqual(r.stationarity, a.stationarity)
                self.assertEqual(r.infeasibility, a.infeasibility)
                np.testing.assert_array_equal(r.q, a.q)
                self.assertEqual([it.objective for it in r.history], [it.objective for it in a.history])
            self.assertEqual(r.seconds, threaded[k].seconds)
            self.assertEqual(len(r.history), r.iterations + 1)
            self.assertGreater(r.seconds, 0.0)
        # An exception raised by progress stops the points not yet begun and is raised.
        calls = []

        def stop(k, r):
            calls.append(k)
            raise RuntimeError(f"stopped at {k}")

        with self.assertRaisesRegex(RuntimeError, "stopped at"):
            tr.attitudes_along(setup, transfer, intervals=16, suns=suns, threads=3, progress=stop)
        self.assertEqual(len(calls), 1)
        # A point that fails is lunorbit.Error as before, with progress too.
        with self.assertRaisesRegex(lunorbit.Error, "point 20"):
            tr.attitudes_along(setup, transfer, intervals=16, suns=suns[:2], points=[0, 20], progress=progress)

    def test_the_transfer_and_the_attitude_together(self):
        setup = gto_to_geo(4)
        limits = tr.AttitudeLimits(rate=0.1 * DEG, acceleration=2e-4 * DEG)
        r = tr.attitude_transfer(setup, 6, revolution=8, limits=limits, sun=SUN)
        self.assertTrue(r.met, r.stop)
        self.assertEqual(len(r.attitudes), 13)
        self.assertLess(r.mesh_pointing, 1e-6)
        self.assertLess(r.pointing, 1.5 * tr.mesh_cone(8))  # (30): the midpoints within the cone
        self.assertLessEqual(r.rate, limits.rate * (1 + 1e-9))
        self.assertGreaterEqual(r.transfer.duration, r.alone_duration * (1 - 1e-9))
        # Revision 6: the points solved together carry the joint solve's verdict and counts (its iterations are the
        # AttitudeTransfer's), and their first guess's figures, option 1's at the joint optimum's states.
        alone = tr.attitudes_along(setup, r.transfer, intervals=8, limits=limits, suns=np.tile(SUN, (13, 1)))
        for a, b in zip(r.attitudes, alone, strict=True):
            self.assertEqual((a.converged, a.met, a.stop), (r.converged, r.met, r.stop))
            self.assertEqual((a.iterations, a.evaluations), (r.iterations, r.evaluations))
            self.assertEqual(a.infeasibility, r.attitudes[0].infeasibility)
            self.assertLessEqual(a.infeasibility, 1.0)
            self.assertEqual((len(a.history), a.seconds), (0, 0.0))
            self.assertGreater(a.ideal_rate, 0.0)
            np.testing.assert_allclose(
                [a.ideal_rate, a.ideal_acceleration, a.first_power],
                [b.ideal_rate, b.ideal_acceleration, b.first_power],
                rtol=1e-12,
            )
        self.assertGreater(len(r.history), 0)

    def test_revolutions_at_times_and_places(self):
        # Spec 0029 revision 13, test 21: option 1 at times of its own (34): at a point's time that point's revolution
        # to the bit; between points the state the law flown from the point before (law_states), the costates linear
        # between the law's nodes.
        setup = gto_to_geo(4)
        transfer = tr.collocated_transfer(setup, 6)
        self.assertTrue(transfer.converged)
        suns = SUN.reshape(1, 3)
        at_point = tr.attitudes_along(setup, transfer, intervals=16, suns=suns, points=[5])[0]
        at_time = tr.attitudes_along(setup, transfer, intervals=16, suns=suns, times=[transfer.times[5]])[0]
        np.testing.assert_array_equal(at_point.q, at_time.q)
        np.testing.assert_array_equal(at_point.rates, at_time.rates)
        t = 0.3 * transfer.times[5] + 0.7 * transfer.times[6]
        between = tr.attitudes_along(setup, transfer, intervals=16, suns=suns, times=[t])[0]
        start = tr.TransferSetup(setup.model, transfer.states[5], setup.target, nodes=4)
        x = tr.law_states(start, transfer.nodes, transfer.duration, [t], start=transfer.times[5])[0]
        span = t / transfer.duration * 3
        j = min(int(span), 2)
        theta = span - j
        costates = (1.0 - theta) * transfer.nodes[j] + theta * transfer.nodes[j + 1]
        alone = tr.attitude_over_revolution(setup.model, x, costates, time=t, sun=SUN, intervals=16)
        np.testing.assert_allclose(between.q, alone.q, rtol=0, atol=1e-12)
        with self.assertRaises(lunorbit.Error):
            tr.attitudes_along(setup, transfer, suns=suns, points=[5], times=[t])
        # Option 2 at places of its own (35): the revolutions where they are asked, their inputs lifted; at every
        # point's share the points' optimum. (Elsewhere the power lost is averaged over other revolutions, so the
        # trade with the duration is another: on this transfer 0.058 days at the points, 0.006 at the four places.)
        points = tr.attitude_transfer(setup, 6, revolution=8, sun=SUN)
        np.testing.assert_allclose(points.shares, np.arange(13) / 12, rtol=0, atol=1e-15)
        every = tr.attitude_transfer(setup, 6, revolution=8, sun=SUN, places=list(np.arange(13) / 12))
        self.assertTrue(every.converged, every.stop)
        self.assertLess(abs(every.transfer.duration - points.transfer.duration), 1e-9 * points.transfer.duration)
        self.assertLess(abs(every.power - points.power), 1e-9)
        places = [0.1, 0.25, 0.5, 0.9]
        joint = tr.attitude_transfer(setup, 6, revolution=8, sun=SUN, places=places)
        self.assertTrue(joint.converged, joint.stop)
        self.assertEqual(len(joint.attitudes), 4)
        self.assertEqual(list(joint.shares), places)
        self.assertGreaterEqual(joint.transfer.duration, joint.alone_duration * (1 - 1e-9))

    def test_the_first_solves_heard(self):
        # Revision 12: each point's attitude alone, the joint solve's first guess, heard as its solve ends; the joint
        # answer the same with or without it; an exception it raises stops the points and is raised.
        setup = gto_to_geo(4)
        heard = []
        r = tr.attitude_transfer(
            setup, 3, revolution=8, sun=SUN, threads=2, first_progress=lambda k, a: heard.append((k, a))
        )
        self.assertEqual(sorted(k for k, _ in heard), list(range(7)))
        for _, a in heard:
            self.assertGreater(len(a.history), 0)  # its iterations (a restoration's rows among them)
            self.assertGreater(a.seconds, 0.0)
            self.assertGreater(a.ideal_rate, 0.0)
        quiet = tr.attitude_transfer(setup, 3, revolution=8, sun=SUN, threads=2)
        self.assertEqual((r.iterations, r.stop), (quiet.iterations, quiet.stop))
        np.testing.assert_array_equal(r.transfer.nodes, quiet.transfer.nodes)
        self.assertEqual(r.transfer.duration, quiet.transfer.duration)
        calls = []

        def stop(k, a):
            calls.append(k)
            raise RuntimeError(f"stopped at {k}")

        with self.assertRaisesRegex(RuntimeError, "stopped at"):
            tr.attitude_transfer(setup, 3, revolution=8, sun=SUN, threads=2, first_progress=stop)
        self.assertEqual(len(calls), 1)

    def test_coasts(self):
        # Revision 7 (increment 4): with coasts +Z is on the law wherever the engine thrusts and free elsewhere. A GTO
        # point with the thrust on for 0.8 of the revolution, the coasts at the antinodes.
        setup = gto_to_geo(4)
        transfer = tr.collocated_transfer(setup, 6)
        self.assertTrue(transfer.converged)
        slow = tr.AttitudeLimits(rate=0.1 * DEG, acceleration=2e-4 * DEG)
        r = tr.attitude_over_revolution(setup.model, transfer.states[0], transfer.nodes[0], sun=SUN, intervals=32,
                                          limits=slow, fraction=0.8)
        self.assertTrue(r.met, r.stop)
        self.assertLess(r.weights.min(), 1e-3)
        self.assertLess(r.mesh_pointing, 1e-4)
        self.assertLess(r.pointing, 1.5 * tr.mesh_cone(32))  # (30): the midpoints within the cone
        self.assertGreater(r.coast_pointing, 1e-2)
        angles = np.arccos(np.clip(np.sum(r.body_z * r.thrust, axis=1), -1.0, 1.0))
        thrusting = r.weights >= 0.5  # revision 15: +Z on the law where the engine is on
        self.assertLess(angles[0::2][thrusting[0::2]].max(), 2e-4)  # the mesh points; arccos keeps half the digits
        self.assertLess(angles[thrusting].max(), 1.5 * tr.mesh_cone(32))
        # A wider margin holds +Z on the law over more of each coast.
        wide = tr.attitude_over_revolution(setup.model, transfer.states[0], transfer.nodes[0], sun=SUN, intervals=32,
                                             limits=slow, fraction=0.8, margin=60.0)
        self.assertLess(wide.coast_pointing, r.coast_pointing)
        # Without coasts there is none to leave the law on.
        held = tr.attitude_over_revolution(setup.model, transfer.states[0], transfer.nodes[0], sun=SUN, intervals=32,
                                             limits=slow)
        self.assertEqual(held.coast_pointing, 0.0)
        # The profile along a transfer whose model coasts, and the two together (the engine off for a fifth of each
        # revolution where the thrust is least effective).
        model = tr.AveragedModel(mu=MU, thrust=3e-4, exhaust=9.80665e-3 * 1600.0, j2=J2, radius=RADIUS, samples=64,
                                   fraction=0.8, placement="effectivity")
        coasting = tr.TransferSetup(model, setup.x0, tr.TransferTarget(a=42164.137, i=0.0), nodes=4)
        alone = tr.collocated_transfer(coasting, 6)
        self.assertTrue(alone.converged)
        rs = tr.attitudes_along(coasting, alone, intervals=16, suns=np.tile(SUN, (3, 1)), points=[0, 6, 12])
        for a in rs:
            self.assertTrue(a.met, a.stop)
            self.assertLess(a.mesh_pointing, 1e-4)
            self.assertLess(a.pointing, 1.5 * tr.mesh_cone(16))  # (30): the midpoints within the cone
        self.assertLess(min(a.weights.min() for a in rs), 1e-3)
        joint = tr.attitude_transfer(coasting, 6, revolution=8, sun=SUN)
        self.assertTrue(joint.met, joint.stop)
        self.assertLess(joint.mesh_pointing, 1e-4)
        self.assertLess(joint.pointing, 1.5 * tr.mesh_cone(8))  # (30): the midpoints within the cone
        self.assertGreaterEqual(joint.coast_pointing, max(a.coast_pointing for a in joint.attitudes) * (1 - 1e-12))
        self.assertLess(min(a.weights.min() for a in joint.attitudes), 1e-3)
        self.assertGreaterEqual(joint.transfer.duration, joint.alone_duration * (1 - 1e-6))

    def test_what_the_pointing_asks(self):
        # Revision 15, (38): from one mesh point holding +Z on the law to the next, the law's turn over the time
        # between them; more than `refusal` (1, revision 16) times what the body reaches across +Z (sqrt 2 times the
        # rate limit an axis) is answered at once, unsolved, "infeasible".
        setup = gto_to_geo(4)
        transfer = tr.collocated_transfer(setup, 6)
        self.assertTrue(transfer.converged)
        body = tr.AttitudeLimits(rate=0.1 * DEG, acceleration=2e-4 * DEG)

        def over(limits, **settings):
            return tr.attitude_over_revolution(setup.model, transfer.states[0], transfer.nodes[0], sun=SUN,
                                                 intervals=32, limits=limits, fraction=0.8, **settings)

        r = over(body)
        self.assertTrue(r.met, r.stop)
        self.assertFalse(r.refused)
        self.assertAlmostEqual(r.demand_available, math.sqrt(2.0) * body.rate, delta=1e-18)
        self.assertGreater(r.demand_rate, 0.0)
        self.assertLess(r.demand_rate, r.demand_available)
        self.assertGreater(r.demand_duration, 0.0)
        self.assertLess(r.demand_time, r.times[-1])
        # The law's turn from that mesh point to the next one holding +Z, by hand.
        held = [k for k in range(0, len(r.weights), 2) if r.weights[k] >= 0.5]
        first = min(held, key=lambda k: abs(r.times[k] - r.demand_time))
        after = held[(held.index(first) + 1) % len(held)]
        u, v = r.thrust[first] / np.linalg.norm(r.thrust[first]), r.thrust[after] / np.linalg.norm(r.thrust[after])
        angle = math.atan2(np.linalg.norm(np.cross(u, v)), float(u @ v))
        self.assertAlmostEqual(r.demand_rate, angle / r.demand_duration, delta=1e-12)
        self.assertEqual(r.demand_coast, (after - first) % len(r.weights) > 2)
        # A body a thousandth as fast as the law turns: no solve, the first guess back, the reason in the figures.
        slow = tr.AttitudeLimits(rate=1e-3 * r.demand_rate, acceleration=body.acceleration)
        refused = over(slow)
        self.assertTrue(refused.refused)
        self.assertEqual((refused.stop, refused.iterations, refused.converged, refused.met),
                         ("infeasible", 0, False, False))
        self.assertEqual(refused.demand_rate, r.demand_rate)
        self.assertGreater(refused.demand_rate, refused.demand_available)
        self.assertEqual(refused.q.shape, r.q.shape)
        self.assertEqual(len(refused.history), 0)
        # An infinite refusal has it solved all the same; less than 1 is refused as a setting.
        tried = over(slow, refusal=math.inf, max_iterations=1)
        self.assertFalse(tried.refused)
        self.assertGreaterEqual(tried.iterations, 1)
        with self.assertRaises(lunorbit.Error):
            over(body, refusal=0.5)
        # Along a transfer: the same setting, each point's own answer.
        along = tr.attitudes_along(setup, transfer, intervals=16, limits=slow, suns=np.tile(SUN, (2, 1)),
                                     points=[0, 12])
        self.assertTrue(all(a.refused and a.stop == "infeasible" for a in along))
        solved = tr.attitudes_along(setup, transfer, intervals=16, limits=slow, suns=np.tile(SUN, (1, 1)),
                                      points=[12], refusal=math.inf, max_iterations=1)
        self.assertFalse(solved[0].refused)

    def test_the_smoothing_against_the_revolution(self):
        # Revision 14, (36): the slewing's and the jerk's accelerations over the lesser of the body's limit and
        # `smoothing` (500) times the mean motion squared. A GTO to GEO design's last point, near GEO, with the thrust
        # on for 0.8 of the revolution and a body of 0.01 deg/s^2, 66 times 500 n^2 there: the weights 4300 times.
        setup = gto_to_geo(4)
        transfer = tr.collocated_transfer(setup, 6)
        self.assertTrue(transfer.converged)
        x, costates = transfer.states[-1], transfer.nodes[-1]
        a = x[0] / (1.0 - x[1] ** 2 - x[2] ** 2)
        body = tr.AttitudeLimits(rate=0.1 * DEG, acceleration=0.01 * DEG)
        factor = (body.acceleration / (500.0 * MU / a**3)) ** 2
        self.assertGreater(factor, 4000.0)

        def over(**settings):
            return tr.attitude_over_revolution(setup.model, x, costates, sun=SUN, intervals=16, limits=body,
                                                 fraction=0.8, **settings)

        r = over()
        self.assertTrue(r.met, r.stop)
        # The same problem: the limit alone with the weights times the factor (the factor here to a rounding of the
        # engine's, which takes the mean motion's square root first). The two solves start in step, the objectives
        # of their first iterations equal to 1e-13, and end at the same answer within the solver's reach (revision
        # 15: on the coasts, free from the switch's middle, only the smoothing chooses the attitude, and the rounding
        # grows from the seventh iteration: 14 and 16 iterations, the quaternions 8e-8 apart; equal counts before).
        same = over(smoothing=math.inf, slewing=1e-6 * factor, jerk=1e-5 * factor)
        self.assertTrue(same.converged, same.stop)
        np.testing.assert_allclose([it.objective for it in same.history[:4]],
                                   [it.objective for it in r.history[:4]], rtol=1e-9, atol=0.0)
        self.assertAlmostEqual(same.power, r.power, delta=1e-12)
        np.testing.assert_allclose(same.q, r.q, rtol=0.0, atol=1e-5)
        # The limit alone with the weights as given is another problem: its smoothing terms 4300 times smaller.
        alone = over(smoothing=math.inf)
        self.assertNotEqual(alone.history[0].objective, r.history[0].objective)
        self.assertGreater(float(np.max(np.abs(alone.q - r.q))), 1e-3)
        with self.assertRaises(lunorbit.Error):
            over(smoothing=0.0)
        # In LEO the body's limit is the lesser: nothing changes.
        model, state, law, sun = raise_point(2.0)
        low = tr.attitude_over_revolution(model, state, law, sun=sun, intervals=16)
        limit = tr.attitude_over_revolution(model, state, law, sun=sun, intervals=16, smoothing=math.inf)
        np.testing.assert_array_equal(low.q, limit.q)
        # Along a transfer and with the transfer: the same setting.
        along = tr.attitudes_along(setup, transfer, intervals=16, limits=body, suns=np.tile(SUN, (1, 1)),
                                     points=[12], smoothing=math.inf)
        self.assertEqual(len(along), 1)
        joint = tr.attitude_transfer(setup, 6, revolution=8, limits=body, sun=SUN, smoothing=1000.0)
        self.assertTrue(joint.met, joint.stop)

    def test_the_sun_at_the_epoch(self):
        # A design's model with its epoch and frame but neither the Sun's pull nor eclipses: the Sun by the
        # low-precision series at the epoch plus the point's time.
        epoch = lunorbit.Epoch("2027-01-01T00:00:00 TDB")
        _, state, costates, _ = raise_point(2.0)
        model = tr.AveragedModel(mu=MU, thrust=1.5e-5, exhaust=9.80665e-3 * 1500.0, radius=RADIUS,
                                   bodies=tr.AveragedBodies(epoch, sun=False, moon=False))
        with self.assertRaises(lunorbit.Error):
            tr.attitude_over_revolution(model, state, costates, intervals=16)
        r = tr.attitude_over_revolution(model, state, costates, intervals=16, time=86400.0, sun_at_epoch=True)
        later = lunorbit.Epoch("2027-01-02T00:00:00 TDB")
        sun, _ = tr.low_precision_bodies(later)
        self.assertLess(np.linalg.norm(r.sun - sun / np.linalg.norm(sun)), 1e-12)

    def test_the_device(self):
        setup = gto_to_geo(4)
        with self.assertRaises(lunorbit.Error):
            tr.collocated_transfer(setup, 6, device="tpu")
        if not lunorbit.cuda:
            self.assertEqual(lunorbit.cuda_devices(), [])
            with self.assertRaises(lunorbit.Error):
                tr.collocated_transfer(setup, 6, device="gpu")
            return
        if not lunorbit.cuda_devices():
            self.skipTest("a CUDA build on a machine without a CUDA device")
        # A CUDA build (the wheel with CUDA): the points' partials and curvature on the device, the host's answer
        # (spec 0029 increment 2: the same iterations to the same duration).
        first = lunorbit.cuda_devices()[0]
        self.assertGreater(first["memory_bytes"], 0)
        self.assertRegex(first["compute_capability"], r"^\d+\.\d+$")
        host = tr.collocated_transfer(setup, 6, threads=2)
        device = tr.collocated_transfer(setup, 6, threads=2, device="gpu")
        self.assertEqual(device.converged, host.converged)
        self.assertEqual(device.iterations, host.iterations)
        self.assertAlmostEqual(device.duration, host.duration, delta=1e-9 * host.duration)
        # With coasts (spec 0029 increment 5): spec 0028 test 32's raise at 80 %, the device's answer the host's.
        model = tr.AveragedModel(mu=MU, thrust=1.5e-5, exhaust=9.80665e-3 * 1500.0, j2=J2, radius=RADIUS,
                                   samples=128, fraction=0.8)
        x0 = tr.averaged_state(RADIUS + 500.0, 0.0, math.radians(53.0), math.radians(30.0), 0.0, 150.0)
        coasting = tr.TransferSetup(model, x0, tr.TransferTarget(a=RADIUS + 1000.0, i=math.radians(53.1)),
                                      nodes=10)
        host = tr.collocated_transfer(coasting, 36, threads=2)
        device = tr.collocated_transfer(coasting, 36, threads=2, device="gpu")
        self.assertTrue(host.converged and device.converged)
        self.assertEqual(device.iterations, host.iterations)
        self.assertAlmostEqual(device.duration, host.duration, delta=1e-8 * host.duration)


if __name__ == "__main__":
    unittest.main()
