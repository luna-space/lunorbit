# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Low-thrust transfers from Python (spec 0028 increments 1, 2 and 4): the averaged state of mean elements and back,
Edelbaum's transfer, the fastest transfer by collocation against the C++ tests' figures, and the law flown; the mean
elements by numerical averaging and back, and the law flown in a model's dynamics (spec 0028 (27) to (29)); a thrust
fraction per revolution with its coasts (spec 0028 (30) to (35))."""

import math
import unittest

import numpy as np

import lunorbit
from lunorbit import transfer as tr

MU = 398600.4415
RADIUS = 6378.137
J2 = 1.0826359e-3


def case_one(inclination_change_deg: float, j2: float = 0.0) -> tr.TransferSetup:
    """Spec 0028 case 1: 150 kg, 15 mN, 1500 s from a circle at 500 km and 53 degrees to 1000 km."""
    model = tr.AveragedModel(mu=MU, thrust=1.5e-5, exhaust=9.80665e-3 * 1500.0, j2=j2, radius=RADIUS)
    x0 = tr.averaged_state(RADIUS + 500.0, 0.0, math.radians(53.0), math.radians(30.0), 0.0, 150.0)
    target = tr.TransferTarget(a=RADIUS + 1000.0, i=math.radians(53.0 + inclination_change_deg))
    return tr.TransferSetup(model, x0, target, nodes=10)


def j2_model() -> lunorbit.model.Model:
    description = lunorbit.model.ModelDescription(
        bodies=[lunorbit.model.Body(name="Earth", naif_id=399, gm=MU, radius=RADIUS, j2=J2)],
        dynamics=lunorbit.model.Dynamics(center="Earth", forces=[lunorbit.universe.PointMass(body="Earth"), lunorbit.universe.ZonalJ2(body="Earth")]),
    )
    return description.build()


def gto_to_geo() -> tr.TransferSetup:
    """Spec 0028 test 23's GTO (250 x 35786 km, 6 degrees) to GEO: 1000 kg, 300 mN, 1600 s."""
    model = tr.AveragedModel(mu=MU, thrust=3e-4, exhaust=9.80665e-3 * 1600.0, j2=J2, radius=RADIUS)
    rp, ra = RADIUS + 250.0, RADIUS + 35786.0
    x0 = tr.averaged_state(0.5 * (rp + ra), (ra - rp) / (ra + rp), math.radians(6.0), 0.0, math.radians(178.0), 1000.0)
    return tr.TransferSetup(model, x0, tr.TransferTarget(a=42164.137, i=0.0), nodes=10)


class TransfersTest(unittest.TestCase):
    def test_the_module(self):
        # Spec 0042 section 4.5, part 2: the design is lunorbit.transfer's and nothing of it is at the top level; what
        # a call is about by position, an option by keyword alone. 50 names, and since 0.84.0 the Moon's equator
        # (moon_equator_axes, section 4.6).
        self.assertEqual(len(tr.__all__), 51)
        self.assertIn("moon_equator_axes", tr.__all__)
        for name in tr.__all__:
            self.assertTrue(hasattr(tr, name), name)
            self.assertFalse(hasattr(lunorbit, name), name)
        setup = case_one(0.0)
        with self.assertRaises(TypeError):
            tr.collocated_transfer(setup, 36, 4)  # threads
        with self.assertRaises(TypeError):
            tr.overshoot(setup, 6)  # nodes
        x = tr.averaged_state(7000.0, 0.01, 0.9, 0.5, 1.2, 150.0)
        with self.assertRaises(TypeError):
            tr.averaged_rates(setup.model, x, np.array([1.0, 0.0, 0.0, 0.0, 0.0]), 0.8)  # fraction
        with self.assertRaises(TypeError):
            tr.averaged_state(7000.0, 0.01, 0.9, 0.5, argp=1.2, mass=150.0)  # aop

    def test_averaged_state_round_trip(self):
        x = tr.averaged_state(7000.0, 0.01, 0.9, 0.5, 1.2, 150.0)
        el = tr.averaged_elements(x)
        self.assertAlmostEqual(el["a"], 7000.0, delta=1e-9)
        self.assertAlmostEqual(el["e"], 0.01, delta=1e-15)
        self.assertAlmostEqual(el["i"], 0.9, delta=1e-15)
        self.assertAlmostEqual(el["raan"], 0.5, delta=1e-15)
        self.assertAlmostEqual(el["aop"], 1.2, delta=1e-13)
        self.assertEqual(el["mass"], 150.0)
        with self.assertRaises(lunorbit.Error):
            tr.averaged_state(7000.0, 1.5, 0.9, 0.5, 1.2, 150.0)

    def test_target_forms(self):
        circular = tr.TransferTarget(a=7378.0, i=0.9)
        self.assertEqual(circular.constraints, ["a", "tan2_half_i", "f", "g"])
        self.assertIsNone(circular.aop)
        size = tr.TransferTarget(a=7378.0, i=0.9, e=0.1)
        self.assertEqual(size.constraints, ["a", "tan2_half_i", "e2"])
        rotated = tr.TransferTarget(a=7378.0, i=0.9, e=0.1, aop=1.0)
        self.assertEqual(rotated.constraints, ["a", "tan2_half_i", "e_cos_aop", "e_sin_aop"])
        geo = tr.TransferTarget(a=42164.0, i=0.0)
        self.assertEqual(geo.constraints, ["a", "h", "k", "f", "g"])
        plane = tr.TransferTarget(a=7378.0, i=0.9, e=0.1, aop=1.0, raan=0.5)
        self.assertEqual(plane.constraints, ["a", "h", "k", "f", "g"])
        with self.assertRaises(lunorbit.Error):
            tr.TransferTarget(a=7378.0, i=0.9, e=1.2)

    def test_edelbaum(self):
        dv, yaw = tr.edelbaum(MU, RADIUS + 500.0, RADIUS + 1000.0, 0.0)
        self.assertAlmostEqual(dv, math.sqrt(MU / (RADIUS + 500.0)) - math.sqrt(MU / (RADIUS + 1000.0)), delta=1e-12)
        self.assertEqual(yaw, 0.0)

    def test_design_law(self):
        # Spec 0032 section 7.9: a design's law for a trajectory's arc: its nodes in the axes named, free or fixed, its
        # duration and fraction; a design the flight cannot fly as designed refused.
        setup = case_one(0.0)
        t = tr.collocated_transfer(setup, intervals=36)
        d = tr.design_law(setup, t, "icrf")
        self.assertIsInstance(d.law, lunorbit.trajectory.CostatesLaw)
        self.assertEqual(d.law.axes, "icrf")
        self.assertEqual(len(d.law.nodes), 10)
        np.testing.assert_array_equal(d.law.nodes[3].value, t.nodes[3])
        self.assertTrue(all(n.free for n in d.law.nodes))
        self.assertEqual((d.duration, d.fraction, d.eclipses), (t.duration, 1.0, False))
        self.assertFalse(tr.design_law(setup, t, "icrf", free=False).law.nodes[0].free)
        per_node = tr.TransferSetup(setup.model, setup.x0, setup.target, nodes=10, fraction="nodes")
        with self.assertRaises(lunorbit.Error):
            tr.design_law(per_node, t, "icrf")

    def test_collocated_transfer(self):
        # The C++ test 17's optimum: 278.4537 m/s at 0.5 degrees.
        setup = case_one(0.5)
        t = tr.collocated_transfer(setup, intervals=36)
        self.assertTrue(t.converged)
        self.assertTrue(t.met)
        self.assertEqual(t.stop, "converged")
        self.assertAlmostEqual(t.delta_v * 1e3, 278.4537, delta=1e-4)
        self.assertEqual(t.nodes.shape, (10, 5))
        np.testing.assert_allclose(np.linalg.norm(t.nodes, axis=1), 1.0, rtol=0, atol=1e-14)
        self.assertEqual(t.states.shape, (73, 6))
        self.assertEqual(t.times.shape, (73,))
        self.assertEqual(t.times[0], 0.0)
        self.assertAlmostEqual(t.times[-1], t.duration, delta=1e-9)
        np.testing.assert_array_equal(t.states[-1], t.end)
        self.assertAlmostEqual(t.propellant, 150.0 - t.end[5], delta=1e-12)
        end = tr.averaged_elements(t.end)
        self.assertAlmostEqual(end["a"], RADIUS + 1000.0, delta=1e-3)
        self.assertAlmostEqual(end["i"], math.radians(53.5), delta=1e-6)
        self.assertIn("CollocatedTransfer(converged=True", repr(t))
        # The law flown by the integrator arrives where the collocation says (test 18: 0.11 m at 10 intervals of 11
        # nodes; here 36 intervals of 10 nodes).
        flown = tr.law_end(setup, t.nodes, t.duration)
        self.assertLess(abs(tr.averaged_elements(flown)["a"] - end["a"]), 1e-3)

    def test_sun_angle(self):
        # Spec 0028 (88) to (90): the Sun's line as a path constraint (its solves are the C++ tests 72 and 73).
        held = tr.PathConstraint("sun_angle", min=math.radians(10.0))
        self.assertEqual(held.function, "sun_angle")
        self.assertAlmostEqual(held.margin, math.radians(2.0))
        self.assertAlmostEqual(tr.PathConstraint("sun_angle", min=0.2, margin=0.01).margin, 0.01)
        model = tr.AveragedModel(mu=MU, j2=J2, radius=RADIUS, thrust=1.5e-5, exhaust=9.80665e-3 * 1500.0)
        x0 = tr.averaged_state(RADIUS + 500.0, 0.0, math.radians(53.0), 0.3, 0.0, 150.0)
        target = tr.TransferTarget(a=RADIUS + 550.0, i=math.radians(53.0))
        setup = tr.TransferSetup(model, x0, target, path=[held])
        self.assertEqual([c.function for c in setup.path], ["sun_angle"])
        # The path read from a setup is a copy: assigning the setup's again leaves it whole (def_rw's list referred
        # into the setup's vector, freed by the assignment; found by the analysis, which dropped the Sun's row for a
        # first solve and put it back). The start likewise.
        path = setup.path
        setup.path = []
        setup.path = [tr.PathConstraint("inclination", min=0.1, max=0.2)]
        self.assertEqual((path[0].function, path[0].min), ("sun_angle", math.radians(10.0)))
        setup.path = path
        self.assertEqual([(c.function, c.min) for c in setup.path], [("sun_angle", math.radians(10.0))])
        setup.start = tr.TransferTarget(a=RADIUS + 500.0, i=math.radians(53.0))
        start = setup.start
        setup.start = None
        self.assertAlmostEqual(start.a, RADIUS + 500.0)
        # A min alone, within ( 0, pi / 2 ), and a margin within it.
        with self.assertRaisesRegex(lunorbit.Error, "a min alone"):
            tr.PathConstraint("sun_angle", max=0.2)
        with self.assertRaisesRegex(lunorbit.Error, "a min alone"):
            tr.PathConstraint("sun_angle", min=2.0)
        with self.assertRaisesRegex(lunorbit.Error, "a min alone"):
            tr.PathConstraint("sun_angle", min=0.2, margin=-0.1)

    def test_path_constraints(self):
        # Spec 0028 (82), (83): test 66's GTO to GEO with its apogee held 3500 km below the free optimum's highest.
        model = tr.AveragedModel(mu=MU, j2=J2, radius=RADIUS, thrust=3e-4, exhaust=9.80665e-3 * 1600.0, samples=64)
        rp, ra = RADIUS + 250.0, RADIUS + 35786.0
        x0 = tr.averaged_state(0.5 * (rp + ra), (ra - rp) / (ra + rp), math.radians(6.0), 0.0, math.radians(178.0), 1000.0)
        target = tr.TransferTarget(a=42164.137, i=0.0)
        free = tr.collocated_transfer(tr.TransferSetup(model, x0, target), intervals=72)
        e = np.hypot(free.states[:, 1], free.states[:, 2])
        ceiling = (free.states[:, 0] / (1.0 - e)).max() - 3500.0
        path = [tr.PathConstraint("perigee_radius", min=rp), tr.PathConstraint("apogee_radius", max=ceiling)]
        self.assertEqual(path[1].function, "apogee_radius")
        self.assertIsNone(path[1].min)
        self.assertEqual(path[1].max, ceiling)
        self.assertIn("PathConstraint('perigee_radius'", repr(path[0]))
        setup = tr.TransferSetup(model, x0, target, path=path)
        self.assertEqual([c.function for c in setup.path], ["perigee_radius", "apogee_radius"])
        held = tr.collocated_transfer(setup, intervals=72, diagnosis=True)
        self.assertTrue(held.converged and held.met)
        e = np.hypot(held.states[:, 1], held.states[:, 2])
        self.assertLess((held.states[:, 0] / (1.0 - e)).max(), ceiling + 1e-3)
        self.assertGreater(held.duration, free.duration)
        self.assertEqual(held.path_excursions.shape, (2,))
        self.assertEqual(held.path_excursions[0], 0.0)
        self.assertLess(held.path_excursions[1], 1.0)  # km between the points
        self.assertEqual(free.path_excursions.shape, (0,))
        self.assertIn("path.apogee_radius", [f.family for f in held.diagnosis.constraint_families])
        # Refused: no bound, a bound its function cannot take, a fixed start outside, another method.
        with self.assertRaisesRegex(lunorbit.Error, "a min, a max or both"):
            tr.PathConstraint("eccentricity")
        with self.assertRaisesRegex(lunorbit.Error, "below 1"):
            tr.PathConstraint("eccentricity", max=1.5)
        with self.assertRaisesRegex(lunorbit.Error, "'perigee_radius'"):
            tr.PathConstraint("perigee")
        with self.assertRaisesRegex(lunorbit.Error, "outside the path constraint"):
            tr.collocated_transfer(
                tr.TransferSetup(model, x0, target, path=[tr.PathConstraint("perigee_radius", min=rp + 50.0)]),
                intervals=72,
            )
        with self.assertRaisesRegex(lunorbit.Error, "path constraints"):
            tr.collocated_transfer(setup, intervals=72, sensitivity=True)

    def test_mesh_must_fit_the_nodes(self):
        with self.assertRaises(lunorbit.Error):
            tr.collocated_transfer(case_one(0.5), intervals=40)  # 40 is not a multiple of 9


class ForcesTest(unittest.TestCase):
    def test_j3_and_drag_in_the_average(self):
        # Spec 0028 tests 51 and 53 in Python: drag on a circle at rest decays a at -rho c_D A / m sqrt( mu a ); J3
        # forces a circle's eccentricity along its node; the model keeps both.
        drag = tr.AveragedDrag(
            cd_area=2.2e-6, reference_height=500.0, reference_density=6.967e-4, scale_height=63.822
        )
        model = tr.AveragedModel(mu=MU, thrust=0.0, exhaust=14.7, radius=RADIUS, samples=256, drag=drag)
        self.assertEqual(model.drag.cd_area, 2.2e-6)
        self.assertEqual(model.j3, 0.0)
        a = RADIUS + 500.0
        x = tr.averaged_state(a, 0.0, math.radians(53.0), math.radians(30.0), 0.0, 150.0)
        rates = tr.averaged_rates(model, x, np.array([1.0, 0.0, 0.0, 0.0, 0.0]))
        expected = -6.967e-4 * 2.2e-6 / 150.0 * math.sqrt(MU * a)
        self.assertAlmostEqual(rates[0] / expected, 1.0, delta=1e-10)
        zonal = tr.AveragedModel(mu=MU, thrust=0.0, exhaust=14.7, j2=J2, radius=RADIUS, samples=256, j3=-2.53254e-6)
        self.assertIsNone(zonal.drag)
        forced = tr.averaged_rates(zonal, x, np.array([1.0, 0.0, 0.0, 0.0, 0.0]))
        self.assertGreater(math.hypot(forced[1], forced[2]), 1e-11)
        self.assertAlmostEqual(math.atan2(forced[2], forced[1]), math.radians(30.0), delta=1e-6)
        with self.assertRaises(lunorbit.Error):
            tr.AveragedModel(
                mu=MU, thrust=0.0, exhaust=14.7, radius=RADIUS, drag=tr.AveragedDrag(1e-6, 500.0, 1e-3, 0.0)
            )


class BodiesTest(unittest.TestCase):
    def test_the_sun_and_the_moon_in_the_average(self):
        # Spec 0028 revision 23 in Python: the bodies at an epoch, the rates in time, a transfer near GEO with them.
        epoch = lunorbit.Epoch("2026-01-02T00:00:00 TDB")
        bodies = tr.AveragedBodies(epoch)
        self.assertEqual(bodies.epoch, epoch)
        self.assertGreater(bodies.sun_gm, 1e11)
        sun, moon = tr.low_precision_bodies(epoch)
        self.assertAlmostEqual(np.linalg.norm(sun) / 1.496e8, 1.0, delta=0.02)
        self.assertAlmostEqual(np.linalg.norm(moon) / 3.844e5, 1.0, delta=0.07)
        model = tr.AveragedModel(mu=MU, thrust=3e-4, exhaust=15.7, j2=J2, radius=RADIUS, samples=64, bodies=bodies)
        self.assertIsNotNone(model.bodies)
        x = tr.averaged_state(RADIUS + 30000.0, 0.0, math.radians(10.0), 0.0, 0.0, 1000.0)
        costates = np.array([1.0, 0.0, 0.0, -0.3, -0.3])
        now = tr.averaged_rates(model, x, costates)
        later = tr.averaged_rates(model, x, costates, time=86400.0)
        self.assertGreater(abs(later[3] - now[3]), 1e-14)  # the Moon moved
        target = tr.TransferTarget(a=RADIUS + 35786.0, i=math.radians(5.0))
        setup = tr.TransferSetup(model, x, target, nodes=4)
        t = tr.collocated_transfer(setup, intervals=12, sensitivity=True)
        self.assertTrue(t.converged and t.met)
        self.assertLess(t.sensitivity.residual, 1e-8)


class EclipsesTest(unittest.TestCase):
    def test_the_engine_off_in_the_shadow(self):
        # Spec 0028 revision 24 in Python: the Sun's place without its pull, the light over a revolution, the mass's
        # rate the share in the light, and case 1 with eclipses (the C++ test 61's design at 64 points).
        epoch = lunorbit.Epoch("2026-01-02T00:00:00 TDB")
        place = tr.AveragedBodies(epoch, sun=False, moon=False)
        self.assertEqual((place.sun_gm, place.moon_gm), (0.0, 0.0))
        with self.assertRaises(lunorbit.Error):
            tr.AveragedModel(mu=MU, thrust=1.5e-5, exhaust=14.7, radius=RADIUS, eclipses=True)  # no epoch
        model = tr.AveragedModel(
            mu=MU, thrust=1.5e-5, exhaust=14.7, j2=J2, radius=RADIUS, samples=256, bodies=place, eclipses=True
        )
        self.assertEqual((model.eclipses, model.shadow_width), (True, 1.0))
        x = tr.averaged_state(RADIUS + 500.0, 0.0, math.radians(53.0), math.radians(30.0), 0.0, 150.0)
        costates = np.array([1.0, 0.0, 0.0, 0.0, 0.0])
        profile = tr.thrust_profile(model, x, costates, points=3600)
        light = profile["light"]
        np.testing.assert_array_equal(profile["throttle"], np.ones(3600))
        self.assertLess(float(np.min(light)), 1e-6)
        self.assertGreater(float(np.max(light)), 1.0 - 1e-6)
        shade = 1.0 - float(np.mean(light))  # uniform in time on a circle
        self.assertGreater(shade, 0.3)
        rates = tr.averaged_rates(model, x, costates)
        self.assertAlmostEqual(1.0 + rates[5] * 14.7 / 1.5e-5, shade, delta=2e-3)
        target = tr.TransferTarget(a=RADIUS + 1000.0, i=math.radians(53.5))
        lit = tr.collocated_transfer(tr.TransferSetup(model, x, target, nodes=10), intervals=36)
        dark = tr.collocated_transfer(
            tr.TransferSetup(tr.AveragedModel(mu=MU, thrust=1.5e-5, exhaust=14.7, j2=J2, radius=RADIUS), x, target),
            intervals=36,
        )
        self.assertTrue(lit.converged and lit.met)
        self.assertGreater(lit.duration / dark.duration, 1.3)


class CoastingTest(unittest.TestCase):
    """Spec 0028 revision 9: a thrust fraction per revolution, the coasts at the antinodes (or where the thrust is least
    effective)."""

    def test_the_zone_about_the_sun_s_line(self):
        # Spec 0028 revision 29 in Python: the engine off within an angle of the Sun's line (85), (86): a circle whose plane
        # holds the Sun, the tangential law through the Sun's line twice a revolution: the share off (2 / pi) alpha.
        epoch = lunorbit.Epoch("2026-01-02T00:00:00 TDB")
        place = tr.AveragedBodies(epoch, sun=False, moon=False)
        with self.assertRaises(lunorbit.Error):
            tr.AveragedModel(mu=MU, thrust=1.5e-5, exhaust=14.7, sun_exclusion=math.radians(10.0))  # no epoch
        with self.assertRaises(lunorbit.Error):
            tr.AveragedModel(mu=MU, thrust=1.5e-5, exhaust=14.7, bodies=place, sun_exclusion=math.radians(70.0))
        model = tr.AveragedModel(
            mu=MU, thrust=1.5e-5, exhaust=14.7, samples=1024, bodies=place, sun_exclusion=math.radians(10.0)
        )
        self.assertEqual((model.sun_exclusion, model.exclusion_width), (math.radians(10.0), 1.0))
        sun, _ = tr.low_precision_bodies(epoch)
        s = sun / np.linalg.norm(sun)
        across = np.cross(np.cross(s, [0.0, 0.0, 1.0]), s)
        normal = across / np.linalg.norm(across)  # the plane holds the Sun
        i = math.acos(normal[2])
        node = math.atan2(normal[0], -normal[1])
        x = tr.averaged_state(RADIUS + 500.0, 0.0, i, node, 0.0, 150.0)
        costates = np.array([1.0, 0.0, 0.0, 0.0, 0.0])
        profile = tr.thrust_profile(model, x, costates, points=3600)
        zone = profile["exclusion"]
        self.assertLess(float(np.min(zone)), 1e-6)
        self.assertEqual(float(np.max(zone)), 1.0)
        np.testing.assert_array_equal(profile["light"], np.ones(3600))
        rates = tr.averaged_rates(model, x, costates)
        self.assertAlmostEqual(1.0 + rates[5] * 14.7 / 1.5e-5, 2.0 / math.pi * math.radians(10.0), delta=1e-4)
        # Without the zone: the profile's factor 1 throughout.
        plain = tr.AveragedModel(mu=MU, thrust=1.5e-5, exhaust=14.7, samples=1024, bodies=place)
        np.testing.assert_array_equal(tr.thrust_profile(plain, x, costates, points=360)["exclusion"], np.ones(360))

    def test_model(self):
        m = tr.AveragedModel(mu=MU, thrust=1.5e-5, exhaust=14.7, fraction=0.8)
        self.assertEqual((m.fraction, m.switch_width, m.placement), (0.8, 0.05, "nodes"))
        e = tr.AveragedModel(mu=MU, thrust=1.5e-5, exhaust=14.7, fraction=0.8, placement="effectivity")
        self.assertEqual(e.placement, "effectivity")
        for bad in ({"fraction": 0.0}, {"fraction": 1.2}, {"switch_width": 0.0}, {"placement": "apsides"}):
            with self.assertRaises(lunorbit.Error):
                tr.AveragedModel(mu=MU, thrust=1.5e-5, exhaust=14.7, **bad)

    def test_profile_and_rates(self):
        model = tr.AveragedModel(mu=MU, thrust=1.5e-5, exhaust=14.7, j2=J2, radius=RADIUS, samples=256, fraction=0.8)
        node = 0.5
        x = tr.averaged_state(RADIUS + 500.0, 0.0, math.radians(53.0), node, 0.0, 150.0)
        costates = np.array([1.0, 0.0, 0.0, 0.1 * math.cos(node), 0.1 * math.sin(node)])
        profile = tr.thrust_profile(model, x, costates, points=3600)
        on = profile["throttle"]
        self.assertEqual(on.shape, (3600,))
        self.assertAlmostEqual(float(np.mean(on)), 0.8, delta=1e-6)  # uniform in time on a circle
        # Two arcs centred on the nodes: the thrust on at the nodes (u = 0, 180 deg), off at the antinodes.
        u = np.mod(profile["true_longitude"] - node, 2.0 * math.pi)
        self.assertGreater(on[np.argmin(np.abs(u))], 0.999)
        self.assertLess(on[np.argmin(np.abs(u - math.pi / 2))], 1e-2)
        self.assertEqual(int(np.sum((on[:-1] < 0.5) & (on[1:] >= 0.5)) + (on[-1] < 0.5 <= on[0])), 2)
        self.assertIsNotNone(profile["threshold"])
        # The mass falls at the fraction's share of the flow.
        rates = tr.averaged_rates(model, x, costates)
        self.assertAlmostEqual(rates[5], -0.8 * 1.5e-5 / 14.7, delta=1e-20)
        full = tr.thrust_profile(tr.AveragedModel(mu=MU, thrust=1.5e-5, exhaust=14.7), x, costates, points=36)
        np.testing.assert_array_equal(full["throttle"], np.ones(36))
        self.assertIsNone(full["threshold"])

    def test_coasting_transfer(self):
        # The C++ test 30's figures: 0.5 degrees at 80 %, 275.3967 m/s over 39.473 days.
        setup = case_one(0.5, J2)
        setup.model = tr.AveragedModel(
            mu=MU, thrust=1.5e-5, exhaust=9.80665e-3 * 1500.0, j2=J2, radius=RADIUS, samples=256, fraction=0.8
        )
        t = tr.collocated_transfer(setup, intervals=36)
        self.assertTrue(t.converged and t.met)
        self.assertAlmostEqual(t.delta_v * 1e3, 275.3967, delta=1e-3)
        self.assertAlmostEqual(t.duration / 86400.0, 39.473, delta=1e-3)


class ReplanTest(unittest.TestCase):
    """Spec 0028 revision 10: the least propellant for a given duration (the fraction free), and a target that drifts
    with J2."""

    def model(self, fraction: float = 0.8) -> tr.AveragedModel:
        return tr.AveragedModel(
            mu=MU, thrust=1.5e-5, exhaust=9.80665e-3 * 1500.0, j2=J2, radius=RADIUS, samples=128, fraction=fraction
        )

    def test_j2_rates(self):
        a, i = RADIUS + 1000.0, math.radians(53.1)
        node, perigee = tr.j2_rates(self.model(), a, 0.0, i)
        n = math.sqrt(MU / a**3)
        self.assertAlmostEqual(node, -1.5 * n * J2 * (RADIUS / a) ** 2 * math.cos(i), delta=1e-20)
        self.assertAlmostEqual(perigee, 0.75 * n * J2 * (RADIUS / a) ** 2 * (5 * math.cos(i) ** 2 - 1), delta=1e-20)
        self.assertAlmostEqual(math.degrees(node) * 86400.0, -3.59, delta=0.01)  # about 3.6 deg a day
        target = tr.TransferTarget(a=RADIUS + 1000.0, i=math.radians(53.1), raan=0.5, node_rate=node)
        self.assertEqual(target.node_rate, node)
        self.assertEqual(target.perigee_rate, 0.0)

    def test_a_free_start_node(self):
        """Spec 0028 (56): the start given by its elements, its node free: one solve finds the node the launcher
        should deliver, where the transfer meets the drifting target plane (given where a start at 30 deg arrives)."""
        model = self.model()
        x0 = tr.averaged_state(RADIUS + 500.0, 0.0, math.radians(53.0), math.radians(30.0), 0.0, 150.0)
        node, _ = tr.j2_rates(model, RADIUS + 1000.0, 0.0, math.radians(53.1))
        target = tr.TransferTarget(
            a=RADIUS + 1000.0, i=math.radians(53.1), raan=math.radians(11.5538), node_rate=node
        )
        start = tr.TransferTarget(
            a=RADIUS + 500.0, i=math.radians(53.0), tolerance_a=1e-6, tolerance_e=1e-9, tolerance_i=1e-9
        )
        setup = tr.TransferSetup(model, x0, target, start=start)
        self.assertIsNotNone(setup.start)
        t = tr.collocated_transfer(setup, intervals=36)
        self.assertTrue(t.converged and t.met)
        x = t.states[0]
        self.assertAlmostEqual(math.degrees(math.atan2(x[4], x[3])), 30.0, delta=1e-3)
        fixed = tr.collocated_transfer(tr.TransferSetup(model, x0, target), intervals=36)
        self.assertAlmostEqual(t.duration / fixed.duration, 1.0, delta=1e-6)

    def test_free_and_ranged_elements(self):
        """Spec 0028 (58): a, e and i given, free (None) or within a range; an inclination range that holds the
        start's asks no turn: the raise alone."""
        model = self.model()
        x0 = tr.averaged_state(RADIUS + 500.0, 0.0, math.radians(53.0), math.radians(30.0), 0.0, 150.0)
        ranged = tr.TransferTarget(
            a=RADIUS + 1000.0, i=None, i_min=math.radians(52.9), i_max=math.radians(53.2)
        )
        self.assertEqual((ranged.i, ranged.i_max), (None, math.radians(53.2)))
        self.assertEqual(ranged.constraints, ["a", "tan2_half_i", "f", "g"])
        t = tr.collocated_transfer(tr.TransferSetup(model, x0, ranged), intervals=36)
        alone = tr.collocated_transfer(
            tr.TransferSetup(model, x0, tr.TransferTarget(a=RADIUS + 1000.0, i=math.radians(53.0))), intervals=36
        )
        self.assertTrue(t.converged and t.met)
        self.assertAlmostEqual(t.duration / alone.duration, 1.0, delta=1e-6)
        free = tr.TransferTarget(a=None, i=math.radians(53.0), e=None, aop=math.radians(90.0))
        self.assertEqual(free.constraints, ["tan2_half_i", "perigee"])
        with self.assertRaises(lunorbit.Error):  # a value and a range
            tr.TransferTarget(a=RADIUS + 1000.0, i=0.9, a_min=RADIUS + 900.0)

    def test_least_propellant(self):
        x0 = tr.averaged_state(RADIUS + 500.0, 0.0, math.radians(53.0), math.radians(30.0), 0.0, 150.0)
        target = tr.TransferTarget(a=RADIUS + 1000.0, i=math.radians(53.1))
        fastest = tr.collocated_transfer(tr.TransferSetup(self.model(), x0, target), intervals=36)
        self.assertEqual(fastest.fractions.shape, (0,))
        timed = tr.TransferSetup(
            self.model(1.0), x0, target, duration=1.1 * fastest.duration, fraction="one", fraction_min=0.5
        )
        self.assertEqual((timed.fraction, timed.fraction_max), ("one", 0.95))
        t = tr.collocated_transfer(timed, intervals=36)
        self.assertTrue(t.converged and t.met)
        self.assertAlmostEqual(t.duration, 1.1 * fastest.duration, delta=1e-3)
        self.assertEqual(t.fractions.shape, (1,))
        self.assertAlmostEqual(t.fractions[0], 0.8 / 1.1, delta=0.01)  # the C++ test 32's 0.72717
        self.assertLess(t.propellant, fastest.propellant)
        end = tr.law_end(timed, t.nodes, t.duration, fractions=t.fractions, rtol=1e-11, atol=1e-11)
        self.assertLess(abs(tr.averaged_elements(end)["a"] - tr.averaged_elements(t.end)["a"]), 1e-3)
        flown = tr.fly_transfer(
            j2_model(),
            lunorbit.Epoch("2027-01-01T00:00:00 TDB"),
            tr.coasting_state(j2_model(), lunorbit.Epoch("2027-01-01T00:00:00 TDB"), x0, mu=MU).x,
            timed,
            t.nodes,
            t.duration,
            fractions=t.fractions,
        )
        self.assertAlmostEqual(flown.end_mass, t.end[5], delta=1e-9)
        with self.assertRaises(lunorbit.Error):  # a free fraction needs a given duration
            tr.collocated_transfer(tr.TransferSetup(self.model(1.0), x0, target, fraction="one"), intervals=36)
        with self.assertRaises(lunorbit.Error):
            tr.TransferSetup(self.model(), x0, target, fraction="sometimes")


class NavigationTest(unittest.TestCase):
    """Spec 0028 revision 11, for the navigation analysis: a pointing error, a coast, the states along a law from any
    point of it, and the warm start."""

    def test_pointing_and_coast(self):
        x = tr.averaged_state(RADIUS + 500.0, 0.0, math.radians(53.0), 0.5, 0.0, 150.0)
        tangential = np.array([1.0, 0.0, 0.0, 0.0, 0.0])
        nominal = tr.AveragedModel(mu=MU, thrust=1.5e-5, exhaust=14.7, j2=J2, radius=RADIUS)
        turned = tr.AveragedModel(
            mu=MU, thrust=1.5e-5, exhaust=14.7, j2=J2, radius=RADIUS, pointing=[0.0, 0.0, math.radians(2.0)]
        )
        np.testing.assert_array_equal(turned.pointing, [0.0, 0.0, math.radians(2.0)])
        ratio = tr.averaged_rates(turned, x, tangential)[0] / tr.averaged_rates(nominal, x, tangential)[0]
        self.assertAlmostEqual(ratio, math.cos(math.radians(2.0)), delta=1e-12)
        coast = tr.AveragedModel(mu=MU, thrust=0.0, exhaust=14.7, j2=J2, radius=RADIUS)
        rates = tr.averaged_rates(coast, x, tangential)
        self.assertEqual((rates[0], rates[5]), (0.0, 0.0))

    def test_states_and_warm_start(self):
        setup = case_one(0.5, J2)
        t = tr.collocated_transfer(setup, intervals=36)
        week = 7.0 * 86400.0
        states = tr.law_states(setup, t.nodes, t.duration, [week, t.duration])
        self.assertEqual(states.shape, (2, 6))
        np.testing.assert_allclose(
            states[1], tr.law_end(setup, t.nodes, t.duration), rtol=1e-9, atol=1e-12
        )
        later = tr.TransferSetup(setup.model, states[0], setup.target, nodes=10)
        np.testing.assert_allclose(
            tr.law_states(later, t.nodes, t.duration, [t.duration], start=week)[0],
            states[1],
            rtol=1e-9,
            atol=1e-12,
        )
        warm = tr.collocated_transfer(setup, intervals=36, guess_nodes=t.nodes, guess_duration=t.duration)
        self.assertTrue(warm.converged)
        self.assertLessEqual(warm.iterations, 3)
        self.assertAlmostEqual(warm.duration, t.duration, delta=1e-6 * t.duration)


class SensitivityTest(unittest.TestCase):
    """Spec 0028 revision 12: the warm solve and the optimum's sensitivity (44)."""

    def test_sensitivity_of_the_fastest(self):
        setup = case_one(0.5, J2)
        t = tr.collocated_transfer(setup, intervals=36, optimality=1e-9, sensitivity=True)
        s = t.sensitivity
        self.assertIsNotNone(s)
        self.assertLess(s.residual, 1e-8)
        self.assertEqual((len(s.nodes), s.nodes[0].shape, s.duration.shape), (10, (5, 7), (7,)))
        self.assertEqual((len(s.states), s.states[0].shape, s.fractions.shape), (73, (6, 7), (0, 7)))
        np.testing.assert_array_equal(s.states[0][:, :6], np.eye(6))
        # The fastest without a drifting target: the duration goes as the thrust's inverse to first order, but for
        # J2's turn of the node over the time saved.
        self.assertAlmostEqual(s.duration[6] / t.duration, -1.0, delta=1e-3)
        # The thrust 0.1 % higher, re-solved warm: the duration the sensitivity predicts.
        model = setup.model
        faster = tr.AveragedModel(
            mu=model.mu, thrust=model.thrust * math.exp(1e-4), exhaust=model.exhaust, j2=model.j2, radius=model.radius
        )
        moved = tr.TransferSetup(faster, setup.x0, setup.target, nodes=10)
        again = tr.collocated_transfer(
            moved, intervals=36, optimality=1e-9, guess_nodes=t.nodes, guess_duration=t.duration
        )
        self.assertTrue(again.converged)
        self.assertAlmostEqual(again.duration - t.duration, 1e-4 * s.duration[6], delta=1e-3 * abs(1e-4 * s.duration[6]))
        none = tr.collocated_transfer(setup, intervals=36, guess_nodes=t.nodes, guess_duration=t.duration, warm=False)
        self.assertIsNone(none.sensitivity)
        self.assertAlmostEqual(none.duration, t.duration, delta=1e-6 * t.duration)


class PhasesTest(unittest.TestCase):
    """Spec 0028 revision 13: a transfer of phases (46) to (48), and a missed plane recovered from above (49)."""

    @staticmethod
    def passed_plane(ahead_deg: float) -> tr.TransferSetup:
        """Test 41's: from 680 km to 1000 km and 53.1 degrees at 80 %, the plane drifting with J2 and `ahead_deg`
        ahead of where an in-plane raise arrives."""
        model = tr.AveragedModel(
            mu=MU, thrust=1.5e-5, exhaust=9.80665e-3 * 1500.0, j2=J2, radius=RADIUS, samples=128, fraction=0.8
        )
        x0 = tr.averaged_state(RADIUS + 680.0, 0.0, math.radians(53.0), math.radians(30.0), 0.0, 150.0)
        free = tr.TransferSetup(model, x0, tr.TransferTarget(a=RADIUS + 1000.0, i=math.radians(53.1)), nodes=10)
        t = tr.collocated_transfer(free, intervals=27)
        rate, _ = tr.j2_rates(model, RADIUS + 1000.0, 0.0, math.radians(53.1))
        arrival = tr.averaged_elements(t.end)["raan"] - rate * t.duration
        target = tr.TransferTarget(
            a=RADIUS + 1000.0, i=math.radians(53.1), raan=arrival + math.radians(ahead_deg), node_rate=rate
        )
        return tr.TransferSetup(model, x0, target, nodes=10)

    def test_one_phase_is_the_transfer(self):
        setup = case_one(0.1, J2)
        lone = tr.collocated_transfer(setup, intervals=18)
        phase = tr.PhaseSetup(
            setup.model, nodes=10, intervals=18, guess_nodes=lone.nodes, guess_duration=lone.duration
        )
        t = tr.collocated_phases(tr.PhasedSetup(setup.x0, setup.target, [phase]))
        self.assertTrue(t.converged)
        self.assertEqual((t.stop, t.phases[0].stop), ("converged", "converged"))
        self.assertIn("stop='converged'", repr(t))
        self.assertEqual(len(t.phases), 1)
        self.assertAlmostEqual(t.duration, lone.duration, delta=1e-6 * lone.duration)
        self.assertAlmostEqual(t.phases[0].times[-1], t.duration, delta=1e-6)
        with self.assertRaisesRegex(lunorbit.Error, "phase 0"):
            tr.collocated_phases(tr.PhasedSetup(setup.x0, setup.target, [tr.PhaseSetup(setup.model)]))

    def test_the_overshoot(self):
        setup = self.passed_plane(2.5)
        self.assertAlmostEqual(math.degrees(tr.node_miss(setup)), -2.5, delta=0.05)
        o = tr.overshoot(setup)
        self.assertEqual(o.miss, tr.node_miss(setup))
        self.assertEqual([p.nodes for p in o.setup.phases], [11])
        t = tr.collocated_phases(o.setup)
        self.assertTrue(t.converged and t.met)
        self.assertAlmostEqual(t.duration / 86400.0, 43.19, delta=0.01)  # test 41
        top = max(tr.averaged_elements(x)["a"] for x in t.phases[0].states) - setup.target.a
        self.assertAlmostEqual(top, 114.5, delta=0.5)
        # A week later: a coast at the top, its law none.
        held = tr.overshoot(setup, duration=t.duration + 7 * 86400.0)
        self.assertEqual([p.nodes for p in held.setup.phases], [6, 0, 6])
        h = tr.collocated_phases(held.setup)
        self.assertTrue(h.converged and h.met)
        self.assertEqual(h.phases[1].nodes.shape, (0, 5))
        # The coast's propellant is its mass difference, zero to the defects' tolerance (LUNOPT 0.11.0: 2.8e-14 kg, half
        # a unit in the last place of the mass; 0.8.0's point happened to give it exactly).
        self.assertAlmostEqual(h.phases[1].propellant, 0.0, delta=1e-9)
        self.assertLess(h.propellant, t.propellant - 0.5)
        self.assertAlmostEqual(h.phases[2].times[-1], h.duration, delta=1e-6)
        # A plane not reached is not passed: no overshoot.
        with self.assertRaisesRegex(lunorbit.Error, "no overshoot"):
            tr.overshoot(self.passed_plane(-1.0))


class ReportTest(unittest.TestCase):
    """Spec 0028 revision 14: the SQP's report of its iterations, and the diagnosis (53)."""

    def test_the_report_and_the_diagnosis(self):
        setup = case_one(0.1, J2)
        heard = []
        t = tr.collocated_transfer(setup, intervals=18, progress=heard.append, diagnosis=True)
        self.assertTrue(t.converged)
        self.assertEqual(len(t.history), t.iterations + 1)
        self.assertEqual([it.iteration for it in heard], list(range(t.iterations + 1)))
        last = t.history[-1]
        self.assertEqual((last.alpha, last.objective), (0.0, t.duration))
        # LUNOPT 0.4.0: how the filter took each step ('f' for the objective, 'h' for the violation; the last row none).
        self.assertEqual(last.taken, " ")
        self.assertTrue(all(it.taken in ("f", "h") for it in t.history[:-1]))
        self.assertEqual(last.penalty, 0.0)
        self.assertFalse(any(it.restoration or it.fallback for it in t.history))
        self.assertEqual(t.stop, "converged")
        self.assertLessEqual(last.infeasibility, 1.0)
        self.assertLessEqual(last.stationarity, 1e-6)
        self.assertTrue(str(last).startswith(f"{t.iterations:5}"))
        self.assertIn("infeasible", lunorbit.problem.sqp_heading())
        d = t.diagnosis
        self.assertEqual((d.rank, d.violated, d.dependent), (d.constraints, [], []))
        names = [c.name for c in d.priced]
        self.assertIn("a", names)
        a = d.priced[names.index("a")]
        self.assertAlmostEqual(a.multiplier, 4880.0, delta=50.0)  # seconds a km of the target's a
        self.assertIn("simpson", [f.family for f in d.constraint_families])
        self.assertIn("the highest prices", str(d))
        with self.assertRaises(ZeroDivisionError):  # a callback's error stops the solve and is raised
            tr.collocated_transfer(setup, intervals=18, progress=lambda it: 1 / 0)

    def test_the_time_limit(self):
        # Spec 0028 (81), LUNOPT 0.16.0's max_seconds: the iterations end at the first one begun after the limit, the
        # stop 'time'; from a first guess that does not meet the target, the last point is the answer.
        setup = case_one(0.5)
        t = tr.collocated_transfer(setup, intervals=36, max_seconds=1e-9)
        self.assertEqual(t.stop, "time")
        self.assertFalse(t.converged)
        self.assertFalse(t.met)
        self.assertLessEqual(t.iterations, 1)
        self.assertIn("stop='time'", repr(t))
        # A limit the solve stays within changes nothing.
        free = tr.collocated_transfer(setup, intervals=36)
        held = tr.collocated_transfer(setup, intervals=36, max_seconds=3600.0)
        self.assertEqual((held.stop, held.iterations, held.duration), (free.stop, free.iterations, free.duration))
        for bad in (0.0, -1.0, math.nan):
            with self.assertRaisesRegex(ValueError, "max_seconds: positive"):
                tr.collocated_transfer(setup, intervals=36, max_seconds=bad)
        with self.assertRaisesRegex(ValueError, "max_seconds: positive"):
            tr.collocated_phases(tr.PhasedSetup(setup.x0, setup.target, [tr.PhaseSetup(setup.model)]),
                                   max_seconds=0.0)


class FlightTest(unittest.TestCase):
    def test_coasting_mean_and_state(self):
        model = j2_model()
        t = lunorbit.Epoch("2026-01-02T00:00:00 TDB")
        np.testing.assert_array_equal(tr.equator_axes(model, t), np.eye(3))  # no Earth orientation: ICRF's axes
        mean = gto_to_geo().x0
        start = tr.coasting_state(model, t, mean, mu=MU, true_longitude=3.0)
        self.assertLessEqual(start.iterations, 6)
        self.assertLessEqual(start.residual, 1e-10)
        # At the perigee the osculating a is 84 km above the mean (spec 0028 test 24).
        osculating = lunorbit.orbits.elements(start.x, MU)
        self.assertAlmostEqual(osculating[0] - tr.averaged_elements(mean)["a"], 84.3, delta=0.1)
        back = tr.coasting_mean(model, t, start.x, mu=MU, mass=1000.0)
        self.assertLess(abs(back[0] / mean[0] - 1.0), 1e-10)
        np.testing.assert_allclose(back[1:5], mean[1:5], rtol=0, atol=1e-10)
        self.assertEqual(back[5], 1000.0)
        with self.assertRaisesRegex(lunorbit.Error, "rotation"):
            tr.coasting_mean(model, t, start.x, mu=MU, axes=2.0 * np.eye(3))

    def test_fly_transfer(self):
        # Spec 0028 test 25's GTO to GEO on J2: the flight within 1e-3 of the raise of the design at every revolution;
        # the orbit reached carries the thrust's short-period terms where it stops (43.8 km of a). The mesh of test 23.
        model = j2_model()
        t0 = lunorbit.Epoch("2026-01-02T00:00:00 TDB")
        setup = gto_to_geo()
        t = tr.collocated_transfer(setup, intervals=72)
        self.assertTrue(t.met)
        start = tr.coasting_state(model, t0, setup.x0, mu=MU)
        flight = tr.fly_transfer(model, t0, start.x, setup, t.nodes, t.duration)
        self.assertEqual(flight.means.shape, (len(flight.times), 6))
        self.assertEqual(flight.designed.shape, flight.means.shape)
        self.assertEqual(len(flight.times), 109)
        self.assertTrue(np.all(np.diff(flight.times) > 0.0))
        self.assertLess(flight.times[-1], t.duration)
        np.testing.assert_allclose(flight.means[:, 5], flight.designed[:, 5], rtol=1e-12)
        self.assertAlmostEqual(flight.end_mass, t.end[5], delta=1e-9)
        self.assertLess(abs(tr.averaged_elements(flight.designed_end)["a"] - 42164.137), 1e-3)

        def a(x):
            return x[0] / (1.0 - x[1] ** 2 - x[2] ** 2)

        worst = max(abs(a(m) - a(d)) for m, d in zip(flight.means, flight.designed))
        self.assertLess(worst, 1e-3 * 17768.0)
        reached = tr.coasting_mean(model, flight.end_epoch, flight.end, mu=MU, mass=flight.end_mass)
        self.assertAlmostEqual(a(reached) - a(flight.designed_end), 43.8, delta=0.5)
        self.assertIn("109 revolutions", repr(flight))

    def test_hybrid_transfer(self):
        # Spec 0028 test 48 in Python: 500 to 1000 km, 53 to 53.1 deg at 80 %, the first week flown on point mass and J2;
        # the averaged week corrected until it ends where the flight does.
        model = j2_model()
        t0 = lunorbit.Epoch("2026-01-02T00:00:00 TDB")
        averaged = tr.AveragedModel(
            mu=MU, thrust=1.5e-5, exhaust=9.80665e-3 * 1500.0, j2=J2, radius=RADIUS, samples=128, fraction=0.8
        )
        x0 = tr.averaged_state(RADIUS + 500.0, 0.0, math.radians(53.0), math.radians(30.0), 0.0, 150.0)
        setup = tr.TransferSetup(averaged, x0, tr.TransferTarget(a=RADIUS + 1000.0, i=math.radians(53.1)))
        start = tr.coasting_state(model, t0, x0, mu=MU)
        h = tr.hybrid_transfer(model, t0, start.x, setup, intervals=36)
        self.assertTrue(h.agreed and h.design.converged and h.design.met)
        self.assertLessEqual(h.steps[-1].agreement, 1e-7)
        self.assertEqual(len(h.design.phases), 2)
        self.assertAlmostEqual(h.design.phases[0].duration, 7 * 86400.0, delta=1e-2)
        self.assertEqual(h.flight.end_epoch, t0 + 7 * 86400.0)
        self.assertEqual(len(h.bias), 5)
        np.testing.assert_allclose(h.design.phases[1].states[0][:5], h.flown_end[:5], rtol=1e-7, atol=1e-7)

    def test_hybrid_given_arrival_and_a_cut_flight(self):
        # Spec 0028 test 50 in Python (revision 20, for the operations simulator): the hybrid warm from a law and for a
        # given arrival, the fraction free; the commanded week flown with a pointing error and cut after two days.
        model = j2_model()
        t0 = lunorbit.Epoch("2026-01-02T00:00:00 TDB")
        averaged = tr.AveragedModel(
            mu=MU, thrust=1.5e-5, exhaust=9.80665e-3 * 1500.0, j2=J2, radius=RADIUS, samples=128, fraction=0.8
        )
        x0 = tr.averaged_state(RADIUS + 500.0, 0.0, math.radians(53.0), math.radians(30.0), 0.0, 150.0)
        target = tr.TransferTarget(a=RADIUS + 1000.0, i=math.radians(53.1))
        start = tr.coasting_state(model, t0, x0, mu=MU)
        # The averaged law from x0 (the start's mean) as a previous plan's.
        whole = tr.collocated_transfer(tr.TransferSetup(averaged, x0, target), intervals=36)
        timed = tr.TransferSetup(
            averaged, x0, target, duration=1.1 * whole.duration, fraction="one", fraction_min=0.05, fraction_max=0.95
        )
        h = tr.hybrid_transfer(
            model,
            t0,
            start.x,
            timed,
            intervals=36,
            guess_nodes=whole.nodes,
            guess_duration=whole.duration,
        )
        self.assertTrue(h.agreed and h.design.met)
        self.assertAlmostEqual(h.design.duration, 1.1 * whole.duration, delta=1e-3)
        self.assertLess(h.design.phases[0].fractions[0], 0.8)
        # Revision 21: one fraction for the week and the rest.
        self.assertAlmostEqual(h.design.phases[0].fractions[0], h.design.phases[1].fractions[0], delta=1e-9)
        week = h.design.phases[0]
        pointed = tr.AveragedModel(
            mu=MU,
            thrust=1.5e-5,
            exhaust=9.80665e-3 * 1500.0,
            j2=J2,
            radius=RADIUS,
            samples=128,
            fraction=0.8,
            pointing=[0.0, math.radians(0.5), 0.0],
        )
        flown = [
            tr.fly_transfer(
                model,
                t0,
                start.x,
                tr.TransferSetup(m, x0, target, nodes=3),
                week.nodes,
                week.duration,
                fractions=week.fractions,
                until=2 * 86400.0,
            )
            for m in (averaged, pointed)
        ]
        for f in flown:
            self.assertEqual(f.end_epoch, t0 + 2 * 86400.0)
        # The pointing error moves the flight; the mass is the commanded one's.
        self.assertGreater(np.linalg.norm(np.asarray(flown[0].end) - np.asarray(flown[1].end)), 1e-3)
        self.assertEqual(flown[0].end_mass, flown[1].end_mass)
        with self.assertRaises(lunorbit.Error):
            tr.fly_transfer(
                model, t0, start.x, tr.TransferSetup(averaged, x0, target, nodes=3), week.nodes, week.duration,
                until=8 * 86400.0,
            )

    def test_joint_transfer(self):
        # Spec 0028 test 49 in Python: the same case as one problem, the week in the model's dynamics; option 1 its
        # first guess, which it improves or matches.
        model = j2_model()
        t0 = lunorbit.Epoch("2026-01-02T00:00:00 TDB")
        averaged = tr.AveragedModel(
            mu=MU, thrust=1.5e-5, exhaust=9.80665e-3 * 1500.0, j2=J2, radius=RADIUS, samples=128, fraction=0.8
        )
        x0 = tr.averaged_state(RADIUS + 500.0, 0.0, math.radians(53.0), math.radians(30.0), 0.0, 150.0)
        setup = tr.TransferSetup(averaged, x0, tr.TransferTarget(a=RADIUS + 1000.0, i=math.radians(53.1)))
        start = tr.coasting_state(model, t0, x0, mu=MU)
        j = tr.joint_transfer(model, t0, start.x, setup, intervals=36)
        self.assertTrue(j.converged and j.met)
        self.assertLessEqual(j.duration, j.first.design.duration + 1.0)
        self.assertEqual(j.horizon_nodes.shape, (3, 5))
        self.assertAlmostEqual(j.rest.times[0], 7 * 86400.0, delta=1e-6)
        self.assertAlmostEqual(j.duration, j.rest.times[-1], delta=1e-3)
        self.assertEqual(len(j.history), j.iterations + 1)


if __name__ == "__main__":
    unittest.main()
