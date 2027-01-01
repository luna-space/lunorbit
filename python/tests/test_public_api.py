# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The public surface (ADR-0036, spec 0042 section 3): every public name has its place in python/public_api.yaml,
and the module built here shows no name the stubs do not have."""

import importlib.util
import os
import pathlib
import types
import unittest


def tool():
    source = os.environ.get("LUNORBIT_SOURCE_DIR")
    if source is None:
        return None
    path = pathlib.Path(source) / "tools" / "api_inventory.py"
    spec = importlib.util.spec_from_file_location("api_inventory", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class PublicApi(unittest.TestCase):
    def setUp(self):
        self.tool = tool()
        if self.tool is None:
            self.skipTest("the source tree is not here (an installed wheel)")

    def test_every_name_has_its_place(self):
        self.assertEqual(self.tool.problems(), [], "python/public_api.yaml is not the surface's: tools/api_inventory.py")

    def test_the_built_module_is_within_the_stubs(self):
        # A build without the transfer design has fewer names than the stubs (the release build's), never others.
        import lunorbit

        surface = self.tool.surface()
        areas = (("lunorbit", lunorbit), ("lunorbit.universe", lunorbit.universe), ("lunorbit.model", lunorbit.model))
        for module, built in areas:
            names = {
                n for n in dir(built) if not n.startswith("_") and not isinstance(getattr(built, n), types.ModuleType)
            }
            self.assertEqual(sorted(names - surface[module]), [], f"{module}: names the stubs do not have")

    def test_the_front(self):
        # Spec 0042 section 4.5, part 5: the package itself shows the names every script uses and no more; the forces
        # are the universe's, and the model is lunorbit.model's (the engine's layer under a universe's dynamics).
        import lunorbit

        front = {
            n for n in dir(lunorbit) if not n.startswith("_") and not isinstance(getattr(lunorbit, n), types.ModuleType)
        }
        self.assertEqual(
            sorted(front),
            sorted(["DAY", "Epoch", "Error", "HOUR", "MINUTE", "Problem", "Trajectory", "Universe", "cuda",
                    "cuda_devices", "propagate", "quantity", "solve"]),
        )
        self.assertIs(lunorbit.Trajectory, lunorbit.trajectory.Trajectory)
        self.assertIs(lunorbit.Universe, lunorbit.universe.Universe)
        self.assertIs(lunorbit.propagate, lunorbit.trajectory.propagate)
        import lunorbit.model  # importable as a module, as lunorbit.universe is
        from lunorbit.model import Model, ModelDescription  # noqa: F401
        from lunorbit.universe import PointMass, Span  # noqa: F401

        self.assertEqual(lunorbit.model.Model.__module__, "lunorbit._lunorbit.model")
        self.assertEqual(lunorbit.universe.PointMass.__module__, "lunorbit._lunorbit.universe")
        for gone in ("ModelDescription", "Model", "build", "read_model", "load_model", "write_model", "model_schema",
                     "PointMass", "Body", "Span", "propagate_derivatives", "mean_elements", "itrf_to_icrf"):
            self.assertFalse(hasattr(lunorbit, gone), gone)

    def test_the_lunar_tools_left_the_wheel(self):
        # ADR-0035, spec 0042 section 4.6: the lunar mission tools left the wheel in 0.84.0; what a tool of that kind
        # is built on stays (the drafts, the scans and the finite burns in lunorbit.problem).
        from lunorbit import problem

        for gone in ("lunar", "capture", "orbit_transfers"):
            self.assertIsNone(importlib.util.find_spec(f"lunorbit.{gone}"), gone)
            self.assertNotIn(f"lunorbit.{gone}", self.tool.inventory())
        for kept in ("ScenarioDraft", "readable", "annotated", "scan", "follow", "finite_burns"):
            self.assertTrue(hasattr(problem, kept), kept)

    def test_the_inventory_reads_its_own_form(self):
        listed = self.tool.inventory()
        self.assertIn("lunorbit", listed)
        self.assertEqual(listed["lunorbit"]["Epoch"], "time")
        self.assertTrue(all(area in self.tool.AREAS for places in listed.values() for area in places.values()))


if __name__ == "__main__":
    unittest.main()
