# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The type stubs (spec 0032 section 8.2, increment 5.2): the generated classes' constructors list their fields with
their types, and the committed stubs (python/lunorbit/_lunorbit/) are the module's (tools/gen_stubs.sh)."""

import filecmp
import os
import pathlib
import subprocess
import sys
import tempfile
import unittest

import lunorbit
from lunorbit.universe import Thruster
from lunorbit.trajectory import TimelineEntry


class Signatures(unittest.TestCase):
    def test_constructors(self):
        text = Thruster.__init__.__doc__.splitlines()[0]
        self.assertTrue(text.startswith("__init__(self, *, name: str = '', thrust: "), text)
        self.assertIn("specific_impulse: ", text)
        arc = TimelineEntry.__init__.__doc__.splitlines()[0]
        self.assertIn("type: str = 'flight'", arc)
        self.assertIn("thruster: str | None = None", arc)
        model = lunorbit.model.ModelDescription.__init__.__doc__.splitlines()[0]
        self.assertIn("bodies: ", model)
        self.assertIn("collections.abc.Sequence[", model)
        # The constructor still takes its fields by keyword, and refuses another.
        self.assertEqual(Thruster(name="hall").name, "hall")
        with self.assertRaisesRegex(TypeError, "unknown field 'nmae'"):
            Thruster(nmae="hall")


class Stubs(unittest.TestCase):
    @unittest.skipUnless(hasattr(lunorbit, "transfer"), "the stubs are the release build's, with the transfer design")
    def test_current(self):
        source = os.environ.get("LUNORBIT_SOURCE_DIR")
        try:
            import nanobind.stubgen  # noqa: F401
        except ImportError:
            source = None
        if source is None:
            self.skipTest("the source tree or nanobind's stubgen is not here (an installed wheel)")
        committed = pathlib.Path(source) / "python" / "lunorbit" / "_lunorbit"
        with tempfile.TemporaryDirectory() as out:
            subprocess.run(
                [sys.executable, "-m", "nanobind.stubgen", "-q", "-m", "lunorbit._lunorbit", "-r", "-P",
                 "--exclude-values", "-O", out],
                check=True,
            )
            made = pathlib.Path(out) / "_lunorbit"
            names = sorted(p.name for p in made.iterdir())
            self.assertEqual(names, sorted(p.name for p in committed.iterdir()))
            for name in names:
                self.assertTrue(
                    filecmp.cmp(made / name, committed / name, shallow=False),
                    f"python/lunorbit/_lunorbit/{name} is not the module's: run tools/gen_stubs.sh",
                )


if __name__ == "__main__":
    unittest.main()
