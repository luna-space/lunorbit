# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The type stubs (spec 0032 section 8.2, increment 5.2): the generated classes' constructors list their fields with
their types, and the committed stubs (python/lunorbit/_lunorbit/) are the module's (tools/gen_stubs.sh)."""

import ast
import filecmp
import inspect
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


def native(thing, seen):
    """The functions of a native module or class, its submodules' and classes' with them."""
    for name in dir(thing):
        value = inspect.getattr_static(thing, name)
        if inspect.ismodule(value) or inspect.isclass(value):
            if getattr(value, "__module__", None) == "builtins" or id(value) in seen:
                continue
            seen.add(id(value))
            yield from native(value, seen)
        elif callable(getattr(thing, name, None)) or isinstance(value, property):
            yield f"{thing.__name__}.{name}", value


class Converters(unittest.TestCase):
    def test_signatures_are_python(self):
        # A C++ type in a signature is one that nanobind does not convert: the call raises a TypeError.
        checked = 0
        for name, function in native(lunorbit._lunorbit, set()):
            documented = [function, getattr(function, "fget", None), getattr(function, "fset", None)]
            text = "\n".join(f.__doc__ or "" for f in documented if f is not None)
            checked += 1
            self.assertNotRegex(text, r"std::|Eigen::|lunorbit::", name)
        self.assertGreater(checked, 500)


class Stubs(unittest.TestCase):
    def test_python(self):
        # A checker or an editor reads them as Python: each parses, in the tree or in an installed wheel.
        source = os.environ.get("LUNORBIT_SOURCE_DIR")
        package = pathlib.Path(source, "python", "lunorbit") if source else pathlib.Path(lunorbit.__file__).parent
        stubs = sorted((package / "_lunorbit").glob("*.pyi"))
        if not stubs:
            self.skipTest("a build's package without the source tree has no stubs")
        for stub in stubs:
            with self.subTest(stub=stub.name):
                ast.parse(stub.read_text(), stub.name)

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
