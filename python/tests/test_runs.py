# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""OD runs from Python (spec 0018 test 10): od.run on the guide's run file, the result document and what is behind
it, the command line and its failures (test 20), the run description's class and round trip, and read_result; the
inputs' checksums against hashlib (an independent SHA-256)."""

import hashlib
import io
import json
import contextlib
import os
import pathlib
import tempfile
import unittest

import numpy as np

import lunorbit
import lunorbit.cli

SOURCE = pathlib.Path(os.environ.get("LUNORBIT_SOURCE_DIR", pathlib.Path(__file__).resolve().parents[2]))
RUN = SOURCE / "examples" / "leo_od.yaml"


class Runs(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.directory = tempfile.mkdtemp()
        cls.result = lunorbit.od.run(RUN, directory=cls.directory)

    def test_document(self):
        d = self.result.document
        self.assertEqual(d["schema_version"], 1)
        self.assertEqual(d["name"], "leo_od")
        self.assertEqual(d["engine_version"], lunorbit.__version__)
        self.assertEqual(d["arc"]["segments"], 8)
        self.assertEqual(d["fixes"]["count"], 1439)
        self.assertEqual(d["estimate"]["columns"][6], "Cd")
        self.assertEqual(len(d["estimate"]["covariance"]), len(d["estimate"]["q"]))
        self.assertIn("prediction", d)
        self.assertEqual(sorted(d["products"]), ["oem", "residuals", "result"])
        self.assertEqual(str(self.result.directory), self.directory)
        for p in d["products"].values():
            self.assertTrue(pathlib.Path(p).exists(), p)
        # The inputs' checksums against an independent SHA-256.
        roles = [i["role"] for i in d["inputs"]]
        self.assertEqual(roles[:2], ["run", "model"])
        self.assertIn("fixes", roles)
        for i in d["inputs"]:
            self.assertEqual(i["sha256"], hashlib.sha256(pathlib.Path(i["path"]).read_bytes()).hexdigest())
        # What is behind the document: the OdResult and the Prediction.
        od = self.result.od
        np.testing.assert_array_equal(od.q, np.array(d["estimate"]["q"]))
        self.assertEqual(od.iterations, d["statistics"]["iterations"])
        p = self.result.prediction
        self.assertEqual(str(p.end), d["prediction"]["to"])
        self.assertEqual(p.columns[-1], "consider:Cd")
        # The document read back, validated.
        again = lunorbit.od.read_result(d["products"]["result"])
        self.assertEqual(again["estimate"]["q"], d["estimate"]["q"])
        self.assertEqual(again["created"], d["created"])

    def test_description(self):
        d = lunorbit.od.RunDescription.load(RUN)
        self.assertEqual(d.name, "leo_od")
        self.assertEqual(d.model, pathlib.Path("leo_empirical.yaml"))
        self.assertEqual(d.fixes.sigma_r, 2e-3)
        self.assertEqual(d.segments.length, 5400.0)
        self.assertEqual(d.estimated[1].name, "aR")
        self.assertTrue(d.estimated[1].per_segment)
        self.assertEqual(d.prediction.consider[0].sigma, 0.3)
        self.assertEqual(d.prediction.consider[0].relative, 0.0)  # spec 0017 revision 2
        self.assertEqual(d.products.oem.originator, "LUNORBIT")
        self.assertIsNone(d.antenna)
        self.assertEqual(lunorbit.od.RunDescription.read(d.write()), d)
        self.assertEqual(lunorbit.od.RunDescription.from_dict(d.to_dict()), d)
        # Built in Python, with the defaults.
        e = lunorbit.od.RunDescription(model="m.yaml",
                                       arc=lunorbit.od.RunArc(start=lunorbit.Epoch("2026-10-01T00:00:00 GPS"),
                                                    end=lunorbit.Epoch("2026-10-02T00:00:00 GPS")),
                                       fixes=lunorbit.od.Fixes(files=["fixes.csv"], sigma_r=1e-3),
                                       settings=lunorbit.od.Settings(integrator=lunorbit.od.StormerCowell(step=30.0)))
        text = e.write()
        self.assertIn("    type: stormer_cowell\n    step: 30 s\n", text)
        self.assertEqual(e.settings.max_iterations, 10)
        with self.assertRaisesRegex(lunorbit.Error, "run.yaml:2"):
            lunorbit.od.RunDescription.read("schema_version: 1\nmdoel: x\n", file="run.yaml")
        with self.assertRaisesRegex(lunorbit.Error, "model"):
            lunorbit.od.run(SOURCE / "examples" / "leo_drag.yaml")

    def test_previous(self):
        """Spec 0018 test 15: a chained pair, the second run with the first's products."""
        d = lunorbit.od.RunDescription.load(RUN)
        d.model = SOURCE / "examples" / "leo_empirical.yaml"
        d.fixes.files = [SOURCE / "examples" / "leo_fixes.csv"]
        d.arc.end = lunorbit.Epoch("2026-01-01T06:00:00 GPS")
        d.estimated = [lunorbit.od.Estimated("Cd")]
        prediction = d.prediction
        prediction.duration = 7200.0
        d.prediction = prediction
        oem = d.products.oem
        oem.start_before_end = 3600.0
        d.products.oem = oem
        first = pathlib.Path(tempfile.mkdtemp())
        d.products.directory = first
        (first / "first.yaml").write_text(d.write())
        a = lunorbit.od.run(first / "first.yaml")
        d.arc = lunorbit.od.RunArc(start=lunorbit.Epoch("2026-01-01T05:00:00 GPS"), end=lunorbit.Epoch("2026-01-01T11:00:00 GPS"))
        d.previous = lunorbit.od.Previous(result=a.document["products"]["result"], covariance=True, parameters=["Cd"])
        second = pathlib.Path(tempfile.mkdtemp())
        d.products.directory = second
        (second / "second.yaml").write_text(d.write())
        self.assertIn("previous:\n  result:", d.write())
        b = lunorbit.od.run(second / "second.yaml")
        p = b.document["previous"]
        self.assertTrue(p["x0"])
        self.assertTrue(p["covariance"])
        self.assertEqual(p["parameters"], ["Cd"])
        self.assertIn("previous_oem", [i["role"] for i in b.document["inputs"]])
        self.assertNotEqual(b.document["estimate"]["x0_initial"], b.document["estimate"]["x0"])
        self.assertEqual(b.document["fixes"]["first"], "2026-01-01T05:00:00 GPS")

    def test_manoeuvre(self):
        """Spec 0019 test 10: a run file with a burn, on fixes generated around the jump."""
        examples = SOURCE / "examples"
        model = lunorbit.model.ModelDescription.read((examples / "leo_empirical.yaml").read_text()).build(directory=examples)
        start = lunorbit.Epoch("2026-01-01T00:00:00 GPS")
        t0, jump, t1 = start.tdb(), (start + 6 * 3600.0).tdb(), (start + 12 * 3600.0).tdb()
        x0 = np.array([6778.137, 0.0, 0.0, 0.0, 4.766, 6.009])
        before = lunorbit.model.propagate(model, t0, x0, jump, rtol=1e-13, atol=1e-13)
        x = before.state(jump).copy()
        r, v = x[:3], x[3:]
        radial, normal = r / np.linalg.norm(r), np.cross(r, v) / np.linalg.norm(np.cross(r, v))
        x[3:] += 2e-5 * np.cross(normal, radial)  # 2 cm/s along-track
        after = lunorbit.model.propagate(model, jump, x, t1, rtol=1e-13, atol=1e-13)
        rng = np.random.default_rng(5)
        epochs, positions = [], []
        for k in range(1439):
            e = start + 30.0 * k
            t = e.tdb()
            state = before.state(t) if not jump < t else after.state(t)
            rotation, _ = lunorbit.model.itrf_to_icrf(model, t)
            epochs.append(e)
            positions.append(rotation.T @ state[:3] + 2e-3 * rng.standard_normal(3))
        directory = pathlib.Path(tempfile.mkdtemp())
        lunorbit.od.FixSet(epochs, np.array(positions), sigma_r=2e-3).save(directory / "fixes.csv")
        d = lunorbit.od.RunDescription.load(RUN)
        d.model = examples / "leo_empirical.yaml"
        d.fixes.files = [directory / "fixes.csv"]
        d.estimated = [lunorbit.od.Estimated("Cd")]
        d.manoeuvres = [lunorbit.od.ManoeuvreDescription(epoch=start + 6 * 3600.0, sigma=lunorbit.od.RtnVelocity(radial=1e-5, along_track=1e-5, cross_track=1e-5))]
        d.products.directory = directory
        oem = d.products.oem
        oem.start_before_end = 8 * 3600.0
        d.products.oem = oem
        (directory / "burn.yaml").write_text(d.write())
        self.assertIn("manoeuvres:\n  - epoch: 2026-01-01T06:00:00 GPS\n", d.write())
        result = lunorbit.od.run(directory / "burn.yaml")
        m = result.document["manoeuvres"][0]
        self.assertTrue(m["estimated"])
        self.assertLess(abs(m["delta_v"][1] - 2e-5), 3.5 * m["sigma"][1])
        self.assertGreater(m["significance"][1], 50.0)
        # 8 segments of 90 minutes: the burn at 6 h takes the place of the boundary there (spec 0019 test 11).
        self.assertEqual(len(result.document["statistics"]["segments"]), 8)
        self.assertEqual(len(result.od.manoeuvres), 1)
        self.assertEqual(len(lunorbit.products.Oem.load(result.document["products"]["oem"]).segments), 2)
        # Spec 0019 test 13: a manoeuvre after the arc's end is planned: applied in the prediction, recorded so,
        # and the ephemeris starts another segment after it.
        d.manoeuvres = [*d.manoeuvres, lunorbit.od.ManoeuvreDescription(epoch=start + 12.5 * 3600.0, along_track=1e-5)]
        (directory / "plan.yaml").write_text(d.write())
        planned = lunorbit.od.run(directory / "plan.yaml")
        records = planned.document["manoeuvres"]
        self.assertEqual([m.get("planned", False) for m in records], [False, True])
        self.assertEqual(records[1]["delta_v"], [0.0, 1e-5, 0.0])
        self.assertFalse(records[1]["estimated"])
        self.assertEqual(planned.document["estimate"]["q"], result.document["estimate"]["q"])
        self.assertEqual(len(lunorbit.products.Oem.load(planned.document["products"]["oem"]).segments), 3)
        self.assertNotIn("mass", records[0])  # no mass change asked for: none recorded
        # Spec 0019 test 18: the burns' mass changes, by the thruster's specific impulse and as reported.
        burn, plan = d.manoeuvres
        burn.specific_impulse = 220.0
        plan.delta_mass = -0.01
        d.manoeuvres = [burn, plan]
        text = d.write()
        self.assertIn("    specific_impulse: 220 s\n", text)
        self.assertIn("    delta_mass: -0.01 kg\n", text)
        (directory / "mass.yaml").write_text(text)
        records = lunorbit.od.run(directory / "mass.yaml").document["manoeuvres"]
        dv = np.linalg.norm(records[0]["delta_v"])
        self.assertAlmostEqual(records[0]["mass"], 100.0 * np.exp(-dv / (9.80665e-3 * 220.0)), places=9)
        self.assertAlmostEqual(records[0]["delta_mass"], records[0]["mass"] - 100.0, places=9)
        self.assertAlmostEqual(records[1]["delta_mass"], -0.01, places=12)
        self.assertAlmostEqual(records[1]["mass"], records[0]["mass"] - 0.01, places=12)
        # Spec 0027 test 9 from Python: a planned finite burn of the spacecraft's thruster (in ICRF, a profile of two
        # levels), its propellant and the mass at the prediction's end in the document.
        md = lunorbit.model.ModelDescription.read((examples / "leo_empirical.yaml").read_text())
        orientation = md.earth_orientation
        orientation.precession_nutation = [examples / p for p in orientation.precession_nutation]
        orientation.eop = examples / orientation.eop
        md.earth_orientation = orientation
        dynamics = md.dynamics
        forces = dynamics.forces
        forces[2].mass = 0.0  # the spacecraft's
        dynamics.forces = forces
        md.dynamics = dynamics
        md.spacecraft = lunorbit.model.Spacecraft(mass=100.0, thrusters=[lunorbit.model.Thruster(name="main", thrust=1e-3, specific_impulse=220.0)])
        (directory / "thruster.yaml").write_text(md.write())
        d.model = directory / "thruster.yaml"
        finite = lunorbit.od.ManoeuvreDescription(
            epoch=start + 12.5 * 3600.0,
            frame="icrf",
            duration=600.0,
            thruster="main",
            thrust=lunorbit.od.ThrustVector(x=1e-3),
            profile=[lunorbit.od.ProfileStep(until=60.0, level=0.5), lunorbit.od.ProfileStep(level=1.0)],
        )
        d.manoeuvres = [d.manoeuvres[0], finite]
        text = d.write()
        self.assertIn("    duration: 600 s\n    thruster: main\n    thrust:\n      x: 0.001 kN\n", text)
        (directory / "finite.yaml").write_text(text)
        document = lunorbit.od.run(directory / "finite.yaml").document
        (record,) = document["burns"]
        self.assertTrue(record["planned"])
        self.assertEqual(record["frame"], "icrf")
        spent = 1e-3 * (30.0 + 540.0) / (9.80665e-3 * 220.0)
        self.assertAlmostEqual(record["mass_before"], document["manoeuvres"][0]["mass"], places=12)
        self.assertAlmostEqual(record["propellant"], spent, places=12)
        self.assertAlmostEqual(document["prediction"]["mass_end"], record["mass_after"], places=12)

    def test_command_line(self):
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = lunorbit.cli.main([str(RUN), "--directory", tempfile.mkdtemp()])
        self.assertEqual(code, 0)
        self.assertIn("leo_od: 3 iterations, 1413 of 1439 fixes used, rms 0.998; Cd 3.469", out.getvalue())
        err = io.StringIO()
        with contextlib.redirect_stderr(err):
            code = lunorbit.cli.main(["/nonexistent/run.yaml"])
        self.assertEqual(code, 2)
        self.assertIn("lunorbit-od:", err.getvalue())

    def run_with(self, change):
        """The guide's run file with its text changed, in a fresh directory; the exit status, the messages on the
        standard error stream and the products' directory."""
        text = RUN.read_text()
        text = text.replace("model: leo_empirical.yaml", f"model: {RUN.parent / 'leo_empirical.yaml'}")
        text = text.replace("    - leo_fixes.csv", f"    - {RUN.parent / 'leo_fixes.csv'}")
        directory = pathlib.Path(tempfile.mkdtemp())
        (directory / "run.yaml").write_text(change(text))
        err = io.StringIO()
        with contextlib.redirect_stderr(err), contextlib.redirect_stdout(io.StringIO()):
            code = lunorbit.cli.main([str(directory / "run.yaml")])
        return code, err.getvalue(), directory / "products"

    def test_failures(self):
        # Spec 0018 test 20: the exit status says where the run stopped, and the error document is left.
        def no_fixes(text):
            return text.replace("start: 2026-01-01T00:00:00 GPS", "start: 2026-01-01T15:00:00 GPS").replace(
                "end: 2026-01-01T12:00:00 GPS", "end: 2026-01-01T18:00:00 GPS")

        code, err, products = self.run_with(no_fixes)
        self.assertEqual(code, 2)
        self.assertIn("fixes: no fixes in the arc", err)
        document = lunorbit.od.read_error(products / "error.json")
        self.assertEqual(document["stage"], "fixes")
        self.assertEqual(document["path"], "fixes")
        self.assertEqual(document["message"], "no fixes in the arc")
        self.assertEqual(document["engine_version"], lunorbit.__version__)
        self.assertEqual(document["name"], "leo_od")
        self.assertEqual(f"lunorbit-od: {document['text']}\n", err)
        self.assertFalse((products / "result.json").exists())
        self.assertEqual(json.loads(lunorbit.od.error_schema())["title"], "lunorbit OD error")

        # Spec 0015 revision 8: a run that does not converge leaves its result, marked.
        code, err, products = self.run_with(lambda text: text + "settings:\n  max_iterations: 1\n")
        self.assertEqual(code, 0)
        self.assertFalse(json.loads((products / "result.json").read_text())["statistics"]["converged"])

        code, err, products = self.run_with(lambda text: text)
        self.assertEqual((code, err), (0, ""))
        self.assertTrue((products / "result.json").exists())
        self.assertFalse((products / "error.json").exists())

        # lunorbit.od.run raises as before and writes no document.
        directory = tempfile.mkdtemp()
        with self.assertRaises(lunorbit.Error):
            lunorbit.od.run("/nonexistent/run.yaml", directory=directory)
        self.assertEqual(os.listdir(directory), [])


if __name__ == "__main__":
    unittest.main()
