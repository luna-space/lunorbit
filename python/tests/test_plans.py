# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Manoeuvre plans from Python (spec 0021 test 10): plan.run on a plan from the guide's OD run, the plan document,
the command line lunorbit-plan and its exit status by stage."""

import contextlib
import io
import os
import pathlib
import tempfile
import unittest

import lunorbit
import lunorbit.plan_cli

SOURCE = pathlib.Path(os.environ.get("LUNORBIT_SOURCE_DIR", pathlib.Path(__file__).resolve().parents[2]))
EXAMPLES = SOURCE / "examples"

PLAN = """schema_version: 1
name: upkeep
model: {model}
start:
  previous: {previous}
  parameters:
    - Cd
window:
  start: 2026-01-01T12:10:00 GPS
  end: 2026-01-01T18:00:00 GPS
strategy: along_track
targets:
  semi_major_axis:
    delta: 50 m
prediction:
  duration: 6 h
  consider:
    - name: Cd
      sigma: 0.3
products:
  directory: plan
  oem:
    file: plan.oem
    object_name: EXAMPLE
    originator: LUNORBIT
"""


class PlanTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.directory = pathlib.Path(tempfile.mkdtemp())
        od = lunorbit.od.run(EXAMPLES / "leo_od.yaml", directory=cls.directory / "od")
        cls.plan_file = cls.directory / "plan.yaml"
        cls.plan_file.write_text(
            PLAN.format(model=EXAMPLES / "leo_empirical.yaml", previous=od.document["products"]["result"])
        )

    def test_run_plan(self):
        d = lunorbit.plan.run(self.plan_file)
        self.assertEqual(len(d["burns"]), 1)
        self.assertGreater(d["burns"][0]["along_track"], 0.0)
        a = d["targets"][0]
        self.assertEqual(a["name"], "a")
        self.assertTrue(a["met"])
        self.assertAlmostEqual(a["wanted"] - a["before"], 0.05, delta=1e-9)
        self.assertGreater(a["sigma_consider"], 0.0)
        again = lunorbit.plan.read_result(self.directory / "plan" / "plan.json")
        self.assertEqual(again["burns"], d["burns"])
        self.assertIn("lunorbit manoeuvre plan", lunorbit.plan.schema())
        self.assertIn("lunorbit manoeuvre plan result", lunorbit.plan.result_schema())

    def test_finite(self):
        """Spec 0027 test 17 from Python: one along-track burn as a finite burn of the spacecraft's thruster."""
        model = (EXAMPLES / "leo_empirical.yaml").read_text()
        model = model.replace("../oracle/", str(SOURCE / "oracle") + "/")
        model = model.replace("      mass: 100 kg\n", "")
        model = model.replace(
            "parameters:\n",
            "spacecraft:\n  mass: 100 kg\n  thrusters:\n    - name: main\n      thrust: 1 N\n"
            "      specific_impulse: 220 s\nparameters:\n",
            1,
        )
        (self.directory / "finite_model.yaml").write_text(model)
        text = self.plan_file.read_text()
        text = text.replace(f"model: {EXAMPLES / 'leo_empirical.yaml'}", f"model: {self.directory / 'finite_model.yaml'}")
        text = text.replace(
            "strategy: along_track\n", "strategy: along_track\noptimise: true\nfinite:\n  thruster: main\n"
        )
        text = text.replace("    delta: 50 m\n", "    delta: 1 km\n").replace("directory: plan\n", "directory: finite\n")
        plan = self.directory / "finite.yaml"
        plan.write_text(text)
        d = lunorbit.plan.run(plan)
        burn = d["burns"][0]
        self.assertGreater(burn["duration"], 30.0)
        self.assertAlmostEqual(burn["propellant"], 1e-3 * burn["duration"] / (9.80665e-3 * 220.0), delta=1e-9)
        self.assertTrue(d["targets"][0]["met"])
        self.assertIn("impulsive", d["optimisation"])

    def test_optimised(self):
        """Spec 0021 test 17 from Python: listed burns of free direction, optimised: the second burn left at nothing."""
        text = self.plan_file.read_text().replace(
            "strategy: along_track\ntargets:\n  semi_major_axis:\n    delta: 50 m\n",
            "strategy: burns\n"
            "burns:\n"
            "  - place: ascending_node\n"
            "  - place: argument_of_latitude\n"
            "    argument_of_latitude: 60 deg\n"
            "optimise: true\n"
            "targets:\n"
            "  inclination:\n"
            "    delta: 1e-5 rad\n"
            "    tolerance: 1e-8 rad\n",
        )
        self.assertIn("optimise: true", text)
        optimised = self.directory / "optimised.yaml"
        optimised.write_text(text)
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = lunorbit.plan_cli.main([str(optimised), "--directory", str(self.directory / "optimised")])
        self.assertEqual(code, 0)
        self.assertIn("optimised by sqp", out.getvalue())
        d = lunorbit.plan.read_result(self.directory / "optimised" / "plan.json")
        o = d["optimisation"]
        self.assertTrue(o["converged"])
        self.assertLess(o["total_delta_v"], 0.85 * o["least_norm"])
        second = d["burns"][1]
        self.assertLess(sum(second.get(k, 0.0) ** 2 for k in ("radial", "along_track", "cross_track")) ** 0.5, 1e-9)

    def test_command_line(self):
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = lunorbit.plan_cli.main([str(self.plan_file), "--directory", tempfile.mkdtemp()])
        self.assertEqual(code, 0)
        self.assertIn("dv_T", out.getvalue())
        bad = self.directory / "bad.yaml"
        bad.write_text(self.plan_file.read_text().replace("strategy: along_track", "strategy: spiral"))
        err = io.StringIO()
        with contextlib.redirect_stderr(err):
            code = lunorbit.plan_cli.main([str(bad), "--directory", str(self.directory / "bad")])
        self.assertEqual(code, 2)
        self.assertIn("spiral", err.getvalue())
        self.assertTrue((self.directory / "bad" / "error.json").exists())
        with self.assertRaises(lunorbit.Error):
            lunorbit.plan.run(bad, directory=self.directory / "bad")


if __name__ == "__main__":
    unittest.main()
