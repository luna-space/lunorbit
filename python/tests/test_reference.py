# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The reference pages (spec 0032 section 8.3, increment 5.3): docs/reference/ is what tools/gen_reference.py makes
from the module's field tables."""

import importlib.util
import os
import pathlib
import unittest


class Reference(unittest.TestCase):
    def test_current(self):
        source = os.environ.get("LUNORBIT_SOURCE_DIR")
        if source is None:
            self.skipTest("the source tree is not here (an installed wheel)")
        root = pathlib.Path(source)
        spec = importlib.util.spec_from_file_location("gen_reference", root / "tools" / "gen_reference.py")
        gen = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(gen)
        pages = gen.pages()
        directory = root / "docs" / "reference"
        self.assertEqual(sorted(pages), sorted(p.name for p in directory.iterdir()))
        for name, text in pages.items():
            self.assertEqual(
                text, (directory / name).read_text(encoding="utf-8"),
                f"docs/reference/{name} is not the tables': run tools/gen_reference.py",
            )

    def test_every_type_and_field(self):
        source = os.environ.get("LUNORBIT_SOURCE_DIR")
        if source is None:
            self.skipTest("the source tree is not here (an installed wheel)")
        import lunorbit

        directory = pathlib.Path(source) / "docs" / "reference"
        for kind in lunorbit.config.kinds():
            text = (directory / f"{kind}.md").read_text(encoding="utf-8")
            for name, t in lunorbit.config.tables(kind)["types"].items():
                self.assertIn(f"\n## {name}\n", text, (kind, name))
                for f in t["fields"]:
                    self.assertIn(f"| `{f['key']}` |", text, (kind, name, f["key"]))


if __name__ == "__main__":
    unittest.main()
