# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Python bindings (spec 0007 test 16): descriptions from keywords, files and dictionaries are the same; models
build, propagate and give derivatives as the C++ example does (docs/guide/propagation.md)."""

import json
import math
import os
import pathlib
import tempfile
import unittest

import numpy as np

import lunorbit

SOURCE = pathlib.Path(os.environ["LUNORBIT_SOURCE_DIR"])
KERNEL = os.environ["LUNORBIT_DE432S"]
EARTH_ORBIT = SOURCE / "examples" / "earth_orbit.yaml"
X0 = np.array([6778.137, 0.0, 0.0, 0.0, 4.766, 6.009])


def earth_orbit():
    """The model of examples/earth_orbit.yaml, written in Python."""
    return lunorbit.model.ModelDescription(
        ephemerides=["de432s.bsp"],
        bodies=[
            lunorbit.model.Body(name="Earth", naif_id=399, gm=398600.4415, radius=6378.1363, j2=1.0826359e-3),
            lunorbit.model.Body(name="Moon", naif_id=301, gm=4902.800066),
            lunorbit.model.Body(name="Sun", naif_id=10, gm=132712440041.93938),
        ],
        dynamics=lunorbit.model.Dynamics(
            name="earth_orbit",
            center="Earth",
            span=lunorbit.universe.Span(start=lunorbit.Epoch("2026-01-01T00:00:00 TDB"), end=lunorbit.Epoch("2026-01-02T00:00:00 TDB")),
            forces=[
                lunorbit.universe.PointMass(body="Earth"),
                lunorbit.universe.ZonalJ2(body="Earth"),
                lunorbit.universe.ThirdBody(body="Moon", indirect_oblateness=True),
                lunorbit.universe.ThirdBody(body="Sun", indirect_oblateness=True),
            ],
        ),
    )


class Epochs(unittest.TestCase):
    def test_text_and_arithmetic(self):
        t0 = lunorbit.Epoch("2026-01-01T00:00:00 TDB")
        self.assertEqual(str(t0), "2026-01-01T00:00:00 TDB")
        t1 = t0 + 1.5
        self.assertEqual(str(t1), "2026-01-01T00:00:01.5 TDB")
        self.assertEqual(t1 - t0, 1.5)
        self.assertTrue(t0 < t1)
        self.assertEqual(t0 + 0.0, t0)
        with self.assertRaises(ValueError):
            lunorbit.Epoch("2026-01-01T00:00:00")  # the scale is always written (test_time.py has the rest)


class Descriptions(unittest.TestCase):
    def test_keywords_files_and_dicts_agree(self):
        python = earth_orbit()
        from_file = lunorbit.model.ModelDescription.read(EARTH_ORBIT.read_text(), file="earth_orbit.yaml")
        self.assertEqual(python, from_file)
        self.assertEqual(lunorbit.model.ModelDescription.read(python.write()), python)
        self.assertEqual(lunorbit.model.ModelDescription.from_dict(python.to_dict()), python)
        d = python.to_dict()
        self.assertEqual(d["bodies"][0]["gm"], "398600.4415 km^3/s^2")
        self.assertEqual(d["dynamics"]["forces"][2], {"type": "third_body", "body": "Moon", "indirect_oblateness": True})

    def test_fields_and_lists(self):
        d = earth_orbit()
        self.assertEqual(d.bodies[1].name, "Moon")
        self.assertEqual(d.bodies[1].radius, 0.0)  # default
        d.bodies.append(lunorbit.model.Body(name="Mars", naif_id=4, gm=42828.37))
        self.assertEqual(len(d.bodies), 4)  # the description's own list
        d.bodies[0].gm = 398600.0
        self.assertEqual(d.bodies[0].gm, 398600.0)
        d.parameters = [lunorbit.universe.Parameter(name="moon_scale")]
        self.assertEqual(d.parameters[0].value, 1.0)
        d.dynamics.forces[2] = lunorbit.universe.ThirdBody(body="Moon", scale="moon_scale")
        self.assertEqual(d.dynamics.forces[2].scale, "moon_scale")
        self.assertIn("gm=398600.0", repr(d.bodies[0]))
        with self.assertRaises(TypeError):
            lunorbit.model.Body(nam="Earth")

    def test_errors_name_the_entry(self):
        d = earth_orbit()
        d.dynamics.forces[2] = lunorbit.universe.ThirdBody(body="Mon")
        with self.assertRaises(lunorbit.Error) as e:
            d.build(directory=os.path.dirname(KERNEL))
        self.assertIn("dynamics.forces[2].body: unknown body 'Mon'", str(e.exception))
        with self.assertRaises(lunorbit.Error) as e:
            lunorbit.model.Body.from_dict({"name": "Earth", "naif_id": 399, "gm": 398600.4415})
        self.assertIn("gm: '398600.4415' needs a unit of gravitational parameter", str(e.exception))
        with self.assertRaises(lunorbit.Error) as e:
            lunorbit.model.ModelDescription.read("schema_version: 1\nbodies: []\n", file="x.yaml")
        self.assertIn("x.yaml:1:1: config: missing key 'dynamics'", str(e.exception))

    def test_schema(self):
        schema = json.loads(lunorbit.model.ModelDescription.schema())
        self.assertEqual(schema["title"], "lunorbit model")
        self.assertEqual(schema, json.loads((SOURCE / "schema" / "model.schema.json").read_text()))

    def test_the_documents_methods(self):
        # Spec 0042 section 4.5, part 5: the description's document by the conventions' names (section 2), in the
        # five file functions' place; their options by keyword alone.
        d = earth_orbit()
        text = d.write()
        self.assertEqual(lunorbit.model.ModelDescription.read(text), d)
        with tempfile.TemporaryDirectory() as work:
            path = pathlib.Path(work) / "model.yaml"
            d.save(path)
            self.assertEqual(path.read_text(), text)
            # Its data file is relative to the kernels' directory: built against it, and loaded from a file there.
            built = d.build(directory=os.path.dirname(KERNEL))
            self.assertEqual(built.description, d)
            with self.assertRaisesRegex(lunorbit.Error, "de432s.bsp"):
                d.build(directory=work)  # no kernel there
            beside = pathlib.Path(work) / "beside.yaml"
            absolute = d.copy()
            absolute.ephemerides = [KERNEL]
            absolute.save(beside)
            loaded = lunorbit.model.Model.load(beside)
            self.assertEqual(loaded.description, absolute)
            t0 = lunorbit.Epoch("2026-01-01T00:00:00 TDB")
            np.testing.assert_array_equal(
                lunorbit.model.propagate(loaded, t0, X0, t0 + 3600.0).x,
                lunorbit.model.propagate(built, t0, X0, t0 + 3600.0).x,
            )
        with self.assertRaises(TypeError):
            d.build(os.path.dirname(KERNEL))  # the directory by keyword
        with self.assertRaises(TypeError):
            lunorbit.model.ModelDescription.read(text, "model.yaml")  # the file's name by keyword
        self.assertFalse(hasattr(lunorbit.model.ModelDescription, "load"))  # Model.load reads and builds
        with self.assertRaises(TypeError):
            lunorbit.propagate(built, t0, X0, t0 + 3600.0)  # the package's propagate flies a universe


class Models(unittest.TestCase):
    def setUp(self):
        self.model = earth_orbit().build(directory=os.path.dirname(KERNEL))
        self.t0 = lunorbit.Epoch("2026-01-01T00:00:00 TDB")
        self.t1 = lunorbit.Epoch("2026-01-02T00:00:00 TDB")

    def test_build_and_load(self):
        self.assertEqual(self.model.parameters, [])
        self.assertEqual(str(self.model.span.start), "2026-01-01T00:00:00 TDB")
        loaded = lunorbit.model.Model.load(SOURCE / "src" / "lunorbit-dynamics" / "tests" / "data" / "slice_model.yaml")
        self.assertEqual(loaded.description.dynamics.name, "J2ThirdBody")

    def test_propagate(self):
        # The values the C++ example prints (docs/guide/propagation.md, section 4).
        traj = lunorbit.model.propagate(self.model, self.t0, X0, self.t1)
        np.testing.assert_allclose(traj.x[:3], [-6012.773776, -1599.728645, -2668.965374], atol=1e-6)
        np.testing.assert_allclose(traj.x[3:], [3.489223, -4.444341, -5.196850], atol=1e-6)
        self.assertEqual(traj.end, self.t1)
        np.testing.assert_array_equal(traj.state(self.t1), traj.x)
        self.assertTrue(math.isfinite(traj.state(self.t0 + 3600.0)[0]))
        with self.assertRaises(lunorbit.Error):
            traj.state(self.t1 + 1.0)

    def test_derivatives(self):
        # A parameter that scales the Moon's pull, as in the C++ example (section 7).
        d = earth_orbit()
        d.parameters = [lunorbit.universe.Parameter(name="moon_scale")]
        d.dynamics.forces[2] = lunorbit.universe.ThirdBody(body="Moon", scale="moon_scale", indirect_oblateness=True)
        model = d.build(directory=os.path.dirname(KERNEL))
        arc = lunorbit.model.propagate_derivatives(model, self.t0, X0, self.t1)
        at = arc.at(self.t1)
        np.testing.assert_allclose(at.phi[0], [-136.544, -0.589, -0.649, -1173.508, -75491.999, -95319.025], atol=1e-3)
        np.testing.assert_allclose(at.psi[:3, 0], [-0.046195, 0.074229, 0.055688], atol=1e-6)
        np.testing.assert_array_equal(at.chi, np.zeros(6))
        # Same values as the double propagation, and finite differences of the parameter agree.
        traj = lunorbit.model.propagate(model, self.t0, X0, self.t1)
        np.testing.assert_array_equal(at.x, traj.x)
        # The Moon's pull enters almost linearly: a large step keeps the integration noise small (2.5e-7 at h = 0.1).
        h = 0.1
        plus = lunorbit.model.propagate_derivatives(model, self.t0, X0, self.t1, parameters={"moon_scale": 1 + h}).at(self.t1)
        minus = lunorbit.model.propagate_derivatives(model, self.t0, X0, self.t1, parameters={"moon_scale": 1 - h}).at(self.t1)
        fd = (plus.x - minus.x) / (2 * h)
        self.assertLess(np.abs(fd - at.psi[:, 0]).max() / np.abs(at.psi[:, 0]).max(), 1e-6)
        # Epoch partials.
        with_epoch = lunorbit.model.propagate_derivatives(model, self.t0, X0, self.t1, epoch=True).at(self.t1)
        self.assertGreater(np.abs(with_epoch.chi).max(), 0.0)
        np.testing.assert_array_equal(with_epoch.phi, at.phi)
        with self.assertRaises(lunorbit.Error):
            lunorbit.model.propagate_derivatives(model, self.t0, X0, self.t1, parameters={"nope": 1.0})

    def test_max_step(self):
        """DOP853's largest step (spec 0042 section 4.13 (1)): in the values and with the derivatives alike."""
        free = lunorbit.model.propagate(self.model, self.t0, X0, self.t1)
        held = lunorbit.model.propagate(self.model, self.t0, X0, self.t1, max_step=20.0)
        self.assertGreaterEqual(held.steps, (self.t1 - self.t0) / 20.0)
        self.assertLess(free.steps, held.steps)
        self.assertLess(np.abs(held.x[:3] - free.x[:3]).max(), 1e-7)
        at = lunorbit.model.propagate_derivatives(self.model, self.t0, X0, self.t1, max_step=20.0).at(self.t1)
        np.testing.assert_array_equal(at.x, held.x)

    def test_vectors_as_sequences(self):
        """A list or a tuple is taken where a vector is (spec 0042 section 4.13 (4)), to the same bits."""
        said = lunorbit.model.propagate(self.model, self.t0, np.array(X0), self.t1).x
        for x0 in (list(X0), tuple(float(v) for v in X0)):
            np.testing.assert_array_equal(lunorbit.model.propagate(self.model, self.t0, x0, self.t1).x, said)
        for wrong in (list(X0)[:5], [*list(X0)[:5], "x"], "123456", 7.0, None):
            with self.subTest(x0=wrong), self.assertRaises(TypeError):
                lunorbit.model.propagate(self.model, self.t0, wrong, self.t1)
        burn = lunorbit.od.Manoeuvre(self.t0, delta_v=[0, 1e-5, 0.0], sigma=(1e-6, 1e-6, 1e-6))
        self.assertIsInstance(burn.delta_v, np.ndarray)
        np.testing.assert_array_equal(burn.delta_v, [0.0, 1e-5, 0.0])
        np.testing.assert_array_equal(burn.sigma, [1e-6] * 3)

    def test_stormer_cowell(self):
        # Spec 0013: a fixed step instead of a tolerance, the same orbit as DOP853's to well below a metre.
        dop = lunorbit.model.propagate(self.model, self.t0, X0, self.t1)
        sc = lunorbit.model.propagate(self.model, self.t0, X0, self.t1, method="stormer_cowell", step=60.0)
        self.assertLess(np.abs(sc.x[:3] - dop.x[:3]).max(), 1e-6)
        self.assertLess(sc.evaluations, dop.evaluations / 3)
        self.assertEqual(sc.end, self.t1)
        np.testing.assert_array_equal(sc.state(self.t1), sc.x)
        mid = self.t0 + 3630.0
        self.assertLess(np.abs(sc.state(mid)[:3] - dop.state(mid)[:3]).max(), 1e-6)
        # Derivatives: the values of the plain run, and DOP853's STM and epoch partials. Order 12 needs a step below
        # 58 s on this orbit (spec 0013, "Stability").
        a = lunorbit.model.propagate_derivatives(
            self.model, self.t0, X0, self.t1, epoch=True, method="stormer_cowell", step=30.0, order=12
        ).at(self.t1)
        b = lunorbit.model.propagate_derivatives(self.model, self.t0, X0, self.t1, epoch=True).at(self.t1)
        sc12 = lunorbit.model.propagate(self.model, self.t0, X0, self.t1, method="stormer_cowell", step=30.0, order=12)
        np.testing.assert_array_equal(a.x, sc12.x)
        self.assertLess(np.abs(sc12.x[:3] - dop.x[:3]).max(), 1e-6)
        self.assertLess(np.abs(a.phi - b.phi).max() / np.abs(b.phi).max(), 1e-8)
        self.assertLess(np.abs(a.chi - b.chi).max() / np.abs(b.chi).max(), 1e-8)
        # Settings errors.
        # Without a step, the step rule (spec 0013): J2 and point masses, so h n_p <= 0.055, a divisor of 3600 s.
        ruled = lunorbit.model.propagate(self.model, self.t0, X0, self.t1, method="stormer_cowell")
        self.assertLess(np.abs(ruled.x[:3] - dop.x[:3]).max(), 1e-5)
        self.assertLess(ruled.evaluations, dop.evaluations / 3)
        # Settings errors: an order outside 4 .. 14, an order without a rule, an unknown method, a step for DOP853, and
        # a step beyond the stability limit (order 12 at 60 s on this 400 km orbit).
        for kwargs in (
            {"method": "stormer_cowell", "step": 60.0, "order": 20},
            {"method": "stormer_cowell", "order": 6},
            {"method": "stormer_cowell", "step": 60.0, "order": 12},
            {"method": "rk4"},
            {"step": 60.0},
            {"max_step": 0.0},
            {"max_step": math.nan},
            {"method": "stormer_cowell", "max_step": 60.0},
        ):
            with self.subTest(**kwargs), self.assertRaises(lunorbit.Error):
                lunorbit.model.propagate(self.model, self.t0, X0, self.t1, **kwargs)


class Drag(unittest.TestCase):
    """Spec 0014 test 6: drag and body shapes from Python; c_D as the parameter Cd."""

    def description(self, drag=True):
        tables = os.environ["LUNORBIT_IERS_TABLES_DIR"]
        forces = [lunorbit.universe.PointMass(body="Earth")]
        if drag:
            forces.append(lunorbit.universe.Drag(
                body="Earth", scale="Cd", area=1e-6, mass=100.0, cd=1.0,
                atmosphere=lunorbit.universe.ExponentialAtmosphere(reference_height=400.0, reference_density=3.725e-3,
                                                      scale_height=58.515)))
        return lunorbit.model.ModelDescription(
            bodies=[lunorbit.model.Body(name="Earth", naif_id=399, gm=398600.4415,
                              shape=lunorbit.universe.Shape(equatorial_radius=6378.137, flattening=1 / 298.257223563))],
            parameters=[lunorbit.universe.Parameter(name="Cd", value=2.2)],
            earth_orientation=lunorbit.universe.EarthOrientation(
                precession_nutation=[f"{tables}/tab5.2a.txt", f"{tables}/tab5.2b.txt", f"{tables}/tab5.2d.txt"],
                eop=str(SOURCE / "src" / "lunorbit-dynamics" / "tests" / "data" / "eop_zero_2026.txt")),
            dynamics=lunorbit.model.Dynamics(
                center="Earth",
                span=lunorbit.universe.Span(start=lunorbit.Epoch("2026-01-01T00:00:00 TDB"), end=lunorbit.Epoch("2026-01-02T00:00:00 TDB")),
                forces=forces))

    def test_drag(self):
        d = self.description()
        drag = d.to_dict()["dynamics"]["forces"][1]
        self.assertEqual(drag["type"], "drag")
        self.assertEqual(drag["area"], "1e-06 km^2")
        self.assertEqual(drag["atmosphere"]["type"], "exponential")
        self.assertEqual(lunorbit.model.ModelDescription.from_dict(d.to_dict()), d)
        self.assertEqual(d.dynamics.forces[1].atmosphere.scale_height, 58.515)
        self.assertEqual(d.bodies[0].shape.equatorial_radius, 6378.137)
        model = d.build()
        t0 = lunorbit.Epoch("2026-01-01T00:00:00 TDB")
        t1 = t0 + 6 * 3600.0
        x0 = np.array([6378.137 + 400.0, 0.0, 0.0, 0.0, 4.766, 6.009])
        with_drag = lunorbit.model.propagate(model, t0, x0, t1)
        without = lunorbit.model.propagate(self.description(drag=False).build(), t0, x0, t1)

        def energy(x):
            return 0.5 * x[3:] @ x[3:] - 398600.4415 / np.linalg.norm(x[:3])

        self.assertLess(energy(with_drag.x), energy(without.x))  # drag takes energy away
        arc = lunorbit.model.propagate_derivatives(model, t0, x0, t1).at(t1)
        self.assertEqual(arc.psi.shape, (6, 1))
        # The Cd column against central differences of the end state.
        up = lunorbit.model.propagate_derivatives(model, t0, x0, t1, parameters={"Cd": 2.2 + 1e-3}).at(t1).x
        down = lunorbit.model.propagate_derivatives(model, t0, x0, t1, parameters={"Cd": 2.2 - 1e-3}).at(t1).x
        central = (up - down) / 2e-3
        self.assertLess(np.abs(arc.psi[:, 0] - central).max(), 1e-6 * np.abs(central).max())
        sc = lunorbit.model.propagate(model, t0, x0, t1, method="stormer_cowell")
        self.assertLess(np.abs(sc.x[:3] - with_drag.x[:3]).max(), 1e-5)

    def test_spacecraft(self):
        # Spec 0027: the mass once, in the spacecraft block; the same model as with the mass in the term.
        d = self.description()
        mass = d.dynamics.forces[1].mass
        d.spacecraft = lunorbit.model.Spacecraft(mass=mass)
        d.dynamics.forces[1].mass = 0.0
        self.assertEqual(lunorbit.model.ModelDescription.from_dict(d.to_dict()), d)
        model = d.build()
        self.assertIsNone(model.description.spacecraft)
        self.assertEqual(model.description.dynamics.forces[1].mass, mass)
        t0 = lunorbit.Epoch("2026-01-01T00:00:00 TDB")
        x0 = np.array([6378.137 + 400.0, 0.0, 0.0, 0.0, 4.766, 6.009])
        np.testing.assert_array_equal(
            lunorbit.model.propagate(model, t0, x0, t0 + 3600.0).x,
            lunorbit.model.propagate(self.description().build(), t0, x0, t0 + 3600.0).x,
        )
        d.dynamics.forces[1].mass = mass
        with self.assertRaises(lunorbit.Error) as e:
            d.build()
        self.assertIn("gives a mass beside the spacecraft's", str(e.exception))

    def test_mass_parameter(self):
        # Spec 0026: the drag names a parameter as the spacecraft's mass; at its nominal value nothing changes,
        # and 10 % less mass is 10 % more drag.
        d = self.description()
        d.parameters.append(lunorbit.universe.Parameter(name="mass", value=100.0))
        d.dynamics.forces[1].mass_parameter = "mass"
        self.assertEqual(d.to_dict()["dynamics"]["forces"][1]["mass_parameter"], "mass")
        self.assertEqual(lunorbit.model.ModelDescription.from_dict(d.to_dict()), d)
        model = d.build()
        t0 = lunorbit.Epoch("2026-01-01T00:00:00 TDB")
        t1 = t0 + 6 * 3600.0
        x0 = np.array([6378.137 + 400.0, 0.0, 0.0, 0.0, 4.766, 6.009])
        same = lunorbit.model.propagate(model, t0, x0, t1).x
        np.testing.assert_array_equal(same, lunorbit.model.propagate(self.description().build(), t0, x0, t1).x)
        lighter = lunorbit.model.propagate_derivatives(model, t0, x0, t1, parameters={"mass": 90.0}).at(t1).x
        heavier_cd = lunorbit.model.propagate_derivatives(model, t0, x0, t1, parameters={"Cd": 2.2 / 0.9}).at(t1).x
        self.assertLess(np.abs(lighter - heavier_cd)[:3].max(), 1e-9)


class Nrlmsise00(unittest.TestCase):
    """Spec 0016 test 11: drag in NRLMSISE-00 from Python, with CelesTrak's space weather."""

    def description(self):
        tables = os.environ["LUNORBIT_IERS_TABLES_DIR"]
        return lunorbit.model.ModelDescription(
            bodies=[lunorbit.model.Body(name="Earth", naif_id=399, gm=398600.4415,
                              shape=lunorbit.universe.Shape(equatorial_radius=6378.137, flattening=1 / 298.257223563))],
            parameters=[lunorbit.universe.Parameter(name="Cd", value=2.2)],
            earth_orientation=lunorbit.universe.EarthOrientation(
                precession_nutation=[f"{tables}/tab5.2a.txt", f"{tables}/tab5.2b.txt", f"{tables}/tab5.2d.txt"],
                eop=str(SOURCE / "oracle" / "independent" / "data" / "finals2000A_2026.txt")),
            dynamics=lunorbit.model.Dynamics(
                center="Earth",
                span=lunorbit.universe.Span(start=lunorbit.Epoch("2026-01-18T00:00:00 TDB"), end=lunorbit.Epoch("2026-01-23T00:00:00 TDB")),
                forces=[lunorbit.universe.PointMass(body="Earth"),
                        lunorbit.universe.Drag(body="Earth", scale="Cd", area=1e-6, mass=100.0, cd=1.0,
                                  atmosphere=lunorbit.universe.Nrlmsise00Atmosphere(
                                      space_weather=str(SOURCE / "src" / "lunorbit-dynamics" / "tests" / "data"
                                                        / "sw_2026.csv")))]))

    def test_nrlmsise00(self):
        d = self.description()
        drag = d.to_dict()["dynamics"]["forces"][1]
        self.assertEqual(drag["atmosphere"]["type"], "nrlmsise00")
        self.assertTrue(drag["atmosphere"]["space_weather"].endswith("sw_2026.csv"))
        self.assertEqual(lunorbit.model.ModelDescription.from_dict(d.to_dict()), d)
        model = d.build()
        # During the storm of 2026-01-20, within one 3-hour slot of the inputs.
        t0 = lunorbit.Epoch("2026-01-20T00:02:00 TDB")
        t1 = t0 + 2 * 3600.0
        x0 = np.array([6378.137 + 400.0, 0.0, 0.0, 0.0, 0.3436, 7.6604])
        arc = lunorbit.model.propagate_derivatives(model, t0, x0, t1).at(t1)
        # Central differences with Cd +- 1 % (with +- 1e-3 the integration's noise, 0.1 mm, would dominate).
        up = lunorbit.model.propagate_derivatives(model, t0, x0, t1, parameters={"Cd": 2.2 * 1.01}).at(t1).x
        down = lunorbit.model.propagate_derivatives(model, t0, x0, t1, parameters={"Cd": 2.2 * 0.99}).at(t1).x
        central = (up - down) / 0.044
        self.assertLess(np.abs(arc.psi[:, 0] - central).max(), 1e-4 * np.abs(central).max())
        sc = lunorbit.model.propagate(model, t0, x0, t1, method="stormer_cowell")
        self.assertLess(np.abs(sc.x[:3] - arc.x[:3]).max(), 1e-5)
        late = lunorbit.Epoch("2026-02-20T00:00:00 TDB")
        with self.assertRaises(lunorbit.Error):
            lunorbit.model.propagate(model, t0, x0, late)  # outside the span


class SolidTides(unittest.TestCase):
    """Spec 0016 test 5: the solid Earth tides from Python."""

    def description(self, tides=True):
        tables = os.environ["LUNORBIT_IERS_TABLES_DIR"]
        forces = [lunorbit.universe.PointMass(body="Earth"), lunorbit.universe.ThirdBody(body="Moon"), lunorbit.universe.ThirdBody(body="Sun")]
        if tides:
            forces.append(lunorbit.universe.SolidTides(body="Earth", bodies=["Moon", "Sun"]))
        return lunorbit.model.ModelDescription(
            ephemerides=[KERNEL],
            bodies=[lunorbit.model.Body(name="Earth", naif_id=399, gm=398600.4415, radius=6378.1363),
                    lunorbit.model.Body(name="Moon", naif_id=301, gm=4902.800066),
                    lunorbit.model.Body(name="Sun", naif_id=10, gm=132712440041.93938)],
            earth_orientation=lunorbit.universe.EarthOrientation(
                precession_nutation=[f"{tables}/tab5.2a.txt", f"{tables}/tab5.2b.txt", f"{tables}/tab5.2d.txt"],
                eop=str(SOURCE / "oracle" / "independent" / "data" / "finals2000A_2026.txt")),
            dynamics=lunorbit.model.Dynamics(
                center="Earth",
                span=lunorbit.universe.Span(start=lunorbit.Epoch("2026-01-01T00:00:00 TDB"), end=lunorbit.Epoch("2026-01-03T00:00:00 TDB")),
                forces=forces))

    def test_tides(self):
        d = self.description()
        tides = d.to_dict()["dynamics"]["forces"][3]
        self.assertEqual(tides, {"type": "solid_tides", "body": "Earth", "bodies": ["Moon", "Sun"]})
        self.assertEqual(lunorbit.model.ModelDescription.from_dict(d.to_dict()), d)
        self.assertTrue(d.dynamics.forces[3].frequency_dependence)
        self.assertTrue(d.dynamics.forces[3].pole_tide)
        model = d.build()
        t0 = lunorbit.Epoch("2026-01-01T00:00:00 TDB")
        t1 = t0 + 86400.0
        x0 = np.array([6378.137 + 400.0, 0.0, 0.0, 0.0, 4.766, 6.009])
        with_tides = lunorbit.model.propagate(model, t0, x0, t1)
        without = lunorbit.model.propagate(self.description(tides=False).build(), t0, x0, t1)
        # The tides move a LEO by metres in a day (spec 0016).
        moved = np.linalg.norm(with_tides.x[:3] - without.x[:3]) * 1e3
        self.assertGreater(moved, 1.0)
        self.assertLess(moved, 100.0)
        with self.assertRaises(lunorbit.Error):
            bad = self.description()
            bad.dynamics.forces[3] = lunorbit.universe.SolidTides(body="Earth", bodies=["Mars"])
            bad.build()


class SolarRadiationPressure(unittest.TestCase):
    """Spec 0014 test 14: SRP with the Earth's shadow from Python; c_R as the parameter Cr."""

    def description(self, occulters=("Earth",)):
        return lunorbit.model.ModelDescription(
            ephemerides=[KERNEL],
            bodies=[lunorbit.model.Body(name="Earth", naif_id=399, gm=398600.4415,
                              shape=lunorbit.universe.Shape(equatorial_radius=6378.137, flattening=1 / 298.257223563)),
                    lunorbit.model.Body(name="Sun", naif_id=10, gm=132712440041.93938,
                              shape=lunorbit.universe.Shape(equatorial_radius=695700.0, flattening=0.0))],
            parameters=[lunorbit.universe.Parameter(name="Cr", value=1.3)],
            dynamics=lunorbit.model.Dynamics(
                center="Earth",
                span=lunorbit.universe.Span(start=lunorbit.Epoch("2026-01-01T00:00:00 TDB"), end=lunorbit.Epoch("2026-01-02T00:00:00 TDB")),
                forces=[lunorbit.universe.PointMass(body="Earth"),
                        lunorbit.universe.SolarRadiationPressure(body="Sun", scale="Cr", area=1e-6, mass=100.0, cr=1.0,
                                                    occulters=list(occulters))]))

    def test_srp(self):
        d = self.description()
        srp = d.to_dict()["dynamics"]["forces"][1]
        self.assertEqual(srp["type"], "solar_radiation_pressure")
        self.assertEqual(srp["occulters"], ["Earth"])
        self.assertEqual(lunorbit.model.ModelDescription.from_dict(d.to_dict()), d)
        model = d.build()
        t0 = lunorbit.Epoch("2026-01-01T00:00:00 TDB")
        t1 = t0 + 6 * 3600.0
        x0 = np.array([6378.137 + 400.0, 0.0, 0.0, 0.0, 4.766, 6.009])
        shadow = lunorbit.model.propagate(model, t0, x0, t1)
        sunlit = lunorbit.model.propagate(self.description(occulters=()).build(), t0, x0, t1)
        self.assertGreater(np.linalg.norm(shadow.x[:3] - sunlit.x[:3]), 1e-4)  # the shadow matters
        arc = lunorbit.model.propagate_derivatives(model, t0, x0, t1).at(t1)
        self.assertEqual(arc.psi.shape, (6, 1))
        # The Cr column against central differences of the end state (the shadow's 0.1 mm per day floor and the
        # step of 0.1 limit the agreement, spec 0014).
        up = lunorbit.model.propagate_derivatives(model, t0, x0, t1, parameters={"Cr": 1.3 + 0.1}).at(t1).x
        down = lunorbit.model.propagate_derivatives(model, t0, x0, t1, parameters={"Cr": 1.3 - 0.1}).at(t1).x
        central = (up - down) / 0.2
        self.assertLess(np.abs(arc.psi[:, 0] - central).max(), 1e-3 * np.abs(central).max())
        sc = lunorbit.model.propagate(model, t0, x0, t1, method="stormer_cowell")
        self.assertLess(np.abs(sc.x[:3] - shadow.x[:3]).max(), 1e-5)


class EmpiricalAccelerations(unittest.TestCase):
    """Spec 0014 test 24: empirical accelerations per segment from Python."""

    def description(self):
        return lunorbit.model.ModelDescription(
            bodies=[lunorbit.model.Body(name="Earth", naif_id=399, gm=398600.4415, radius=6378.1363, j2=1.0826359e-3)],
            parameters=[lunorbit.universe.Parameter(name="aT", value=0.0), lunorbit.universe.Parameter(name="aN", value=0.0)],
            dynamics=lunorbit.model.Dynamics(
                center="Earth",
                span=lunorbit.universe.Span(start=lunorbit.Epoch("2026-01-01T00:00:00 TDB"), end=lunorbit.Epoch("2026-01-02T00:00:00 TDB")),
                forces=[lunorbit.universe.PointMass(body="Earth"), lunorbit.universe.ZonalJ2(body="Earth"),
                        lunorbit.universe.Empirical(body="Earth", along_track="aT", cross_track="aN")]))

    def test_segments(self):
        d = self.description()
        empirical = d.to_dict()["dynamics"]["forces"][2]
        self.assertEqual(empirical, {"type": "empirical", "body": "Earth", "along_track": "aT", "cross_track": "aN"})
        self.assertEqual(lunorbit.model.ModelDescription.from_dict(d.to_dict()), d)
        model = d.build()
        t0 = lunorbit.Epoch("2026-01-01T00:00:00 TDB")
        t1 = t0 + 6 * 3600.0
        boundaries = [t0 + 5400.0 * k for k in range(1, 4)]
        x0 = np.array([6378.137 + 400.0, 0.0, 0.0, 0.0, 4.766, 6.009])
        along = [1e-9, 2e-9, -1e-9, 0.5e-9]
        arc = lunorbit.model.propagate_segments(model, t0, x0, t1, boundaries=boundaries, segments={"aT": along},
                                      parameters={"aN": 1e-9})
        self.assertEqual(len(arc.epochs), 5)
        at = arc.at(t1)
        self.assertEqual(at.psi["aT"].shape, (6, 4))
        self.assertEqual(at.psi["aN"].shape, (6, 1))
        np.testing.assert_array_equal(at.chi, np.zeros(6))
        # Before a segment starts, its column is zero.
        np.testing.assert_array_equal(arc.at(boundaries[1]).psi["aT"][:, 2:], np.zeros((6, 2)))
        # The column of segment 1 against central differences (the components enter almost linearly).
        h = 1e-9

        def end(bump):
            values = list(along)
            values[1] += bump
            return lunorbit.model.propagate_segments(model, t0, x0, t1, boundaries=boundaries, segments={"aT": values},
                                           parameters={"aN": 1e-9}).at(t1).x

        central = (end(h) - end(-h)) / (2 * h)
        self.assertLess(np.abs(at.psi["aT"][:, 1] - central).max(), 1e-6 * np.abs(central).max())
        # One segment with equal values: the plain arc's derivatives (spec 0014 test 19).
        plain = lunorbit.model.propagate_derivatives(model, t0, x0, t1, parameters={"aT": 1e-9, "aN": 1e-9}).at(t1)
        one = lunorbit.model.propagate_segments(model, t0, x0, t1, segments={"aT": [1e-9]}, parameters={"aN": 1e-9}).at(t1)
        np.testing.assert_array_equal(one.x, plain.x)
        np.testing.assert_array_equal(one.phi, plain.phi)
        np.testing.assert_array_equal(one.psi["aT"][:, 0], plain.psi[:, 0])
        with_epoch = lunorbit.model.propagate_segments(model, t0, x0, t1, boundaries=boundaries, segments={"aT": along},
                                             epoch=True, method="stormer_cowell").at(t1)
        self.assertGreater(np.abs(with_epoch.chi).max(), 0.0)
        with self.assertRaises(lunorbit.Error):
            lunorbit.model.propagate_segments(model, t0, x0, t1, boundaries=boundaries, segments={"aT": [1e-9]})
        with self.assertRaises(lunorbit.Error):
            lunorbit.model.propagate_segments(model, t0, x0, t1, segments={"aX": [1e-9]})


if __name__ == "__main__":
    unittest.main()
