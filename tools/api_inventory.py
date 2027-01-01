#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The Python interface's inventory (ADR-0036, spec 0042 section 3).

  tools/api_inventory.py            check: every public name of today has a place in python/public_api.yaml, and
                                    every entry there is a public name
  tools/api_inventory.py summary    the names by the area they go to
  tools/api_inventory.py surface    the public names, a module a block (the inventory's form, places left out)

The public surface is read from files, not from a build: the native module's from its type stubs
(python/lunorbit/_lunorbit/*.pyi, which a test holds to the release build, the transfer design included), a Python
module's from its source (`__all__`, or its public classes, functions and capital constants), and the package's own
also what its __init__.py takes from its Python modules by name. A command-line runner (`*cli.py`) has no names of
its own: pyproject.toml lists the commands.
"""

import ast
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
PACKAGE = ROOT / "python" / "lunorbit"
INVENTORY = ROOT / "python" / "public_api.yaml"

# Where a name goes (ADR-0036's table): an area of the package, the package's top, the engine's model outside the
# front (spec 0042 section 4.5, part 5), or out of the public interface. The lunar tools' area (ADR-0035's lunar split)
# went with its 28 names in 0.84.0.
AREAS = ["top", "time", "universe", "orbits", "events", "trajectory", "problem", "plan", "od", "products", "transfer",
         "three_body", "config", "data", "model", "leaves"]

STUBS = {"lunorbit": "__init__.pyi", "lunorbit.model": "model.pyi", "lunorbit.trajectory": "trajectory.pyi",
         "lunorbit.universe": "universe.pyi"}
_STUB_LINE = re.compile(r"(?:class (\w+)|def (\w+)\(|(\w+)\s*[:=])")


def stub_names(path: pathlib.Path) -> set[str]:
    """A stub's top-level names. Read by line: the generator writes a keyword (`from`) as a parameter's name, which
    Python's own parser refuses."""
    names = set()
    for line in path.read_text(encoding="utf-8").splitlines():
        m = _STUB_LINE.match(line)
        if m is None:
            continue
        name = m.group(1) or m.group(2) or m.group(3)
        if not name.startswith("_") and name not in ("from", "import", "lunorbit"):
            names.add(name)
    return names


def source_names(path: pathlib.Path) -> set[str]:
    """A Python module's public names: `__all__` where it has one, else what it defines without an underscore."""
    tree = ast.parse(path.read_text(encoding="utf-8"))
    defined = set()
    for node in tree.body:
        if isinstance(node, ast.Assign):
            targets = [t.id for t in node.targets if isinstance(t, ast.Name)]
            if "__all__" in targets:
                return {ast.literal_eval(e) for e in node.value.elts}
            defined.update(t for t in targets if t.isupper())
        elif isinstance(node, (ast.ClassDef, ast.FunctionDef)):
            defined.add(node.name)
    return {n for n in defined if not n.startswith("_")}


def forwarded_names(path: pathlib.Path) -> set[str]:
    """The names the package's __init__.py takes from its own Python modules (`from .time import DAY`) and from the
    native module's areas (`from ._lunorbit.universe import Universe`): the package's names too."""
    names = set()
    for node in ast.parse(path.read_text(encoding="utf-8")).body:
        if not (isinstance(node, ast.ImportFrom) and node.level == 1 and node.module):
            continue
        if not node.module.startswith("_") or node.module.startswith("_lunorbit."):
            names.update(a.asname or a.name for a in node.names)
    return {n for n in names if not n.startswith("_")}


def surface() -> dict[str, set[str]]:
    """Each public module's public names."""
    out = {module: stub_names(PACKAGE / "_lunorbit" / stub) for module, stub in STUBS.items()}
    out["lunorbit"] |= forwarded_names(PACKAGE / "__init__.py")
    for path in sorted(PACKAGE.glob("*.py")):
        if path.stem.startswith("_") or path.stem.endswith("cli"):
            continue
        out[f"lunorbit.{path.stem}"] = source_names(path)
    for path in sorted(PACKAGE.glob("*/__init__.py")):  # a module that is a folder: lunorbit.data
        if not path.parent.name.startswith("_"):
            out[f"lunorbit.{path.parent.name}"] = source_names(path)
    return out


def inventory(path: pathlib.Path = INVENTORY) -> dict[str, dict[str, str]]:
    """The inventory file: a module a block, `NAME: AREA` a line (YAML's block style, the part of it read here)."""
    out: dict[str, dict[str, str]] = {}
    module = None
    for number, raw in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        line = raw.split("#", 1)[0].rstrip()
        if not line.strip():
            continue
        key, colon, value = line.partition(":")
        if not colon:
            raise ValueError(f"{path.name}:{number}: not `KEY: VALUE`")
        if not line.startswith(" "):
            module = key.strip()
            if value.strip() or module in out:
                raise ValueError(f"{path.name}:{number}: a module's block starts with `MODULE:` alone, once")
            out[module] = {}
        elif module is None or key.strip() in out[module]:
            raise ValueError(f"{path.name}:{number}: a name outside a module's block, or twice in it")
        else:
            out[module][key.strip()] = value.strip()
    return out


def problems() -> list[str]:
    """What keeps the inventory from being the surface's."""
    found = []
    public, listed = surface(), inventory()
    for module in sorted(set(public) | set(listed)):
        names, places = public.get(module, set()), listed.get(module, {})
        for name in sorted(names - set(places)):
            found.append(f"{module}.{name}: a public name with no place in python/public_api.yaml")
        for name in sorted(set(places) - names):
            found.append(f"{module}.{name}: in python/public_api.yaml, and no public name")
        for name, area in sorted(places.items()):
            if area not in AREAS:
                found.append(f"{module}.{name}: `{area}` is no area ({', '.join(AREAS)})")
    return found


def summary() -> str:
    counts = dict.fromkeys(AREAS, 0)
    listed = inventory()
    for places in listed.values():
        for area in places.values():
            counts[area] = counts.get(area, 0) + 1
    lines = [f"{sum(len(p) for p in listed.values())} public names in {len(listed)} modules"]
    lines += [f"  {area:<11}{count:>4}" for area, count in counts.items()]
    return "\n".join(lines)


def main() -> int:
    mode = sys.argv[1] if len(sys.argv) > 1 else "check"
    if mode == "surface":
        for module, names in surface().items():
            print(f"{module}:")
            for name in sorted(names):
                print(f"  {name}:")
        return 0
    found = problems()
    for line in found:
        print(line)
    if mode == "summary" and not found:
        print(summary())
    print(f"interface inventory: {len(found)} issue(s)")
    return 1 if found else 0


if __name__ == "__main__":
    sys.exit(main())
