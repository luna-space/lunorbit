#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Layering and tier checks for #include directives (ADR-0010, ADR-0025).

Rules:
  1. A component may include only its own headers and those of components
     earlier in LAYERS.
  2. Tier-K headers (include/**, outside host/) must not include tier-H
     headers (any .../host/... path).
  3. Tier-K headers may include only allow-listed standard headers.
  4. Nothing in src/ may include GODOT-1 ("godot/...") (ADR-0020).
  5. Only lunorbit-problem and the layers above it include LUNOPT ("lunopt/...") (ADR-0030).
  6. Tier-K headers include none of lunad's host headers (ADR-0031).
Exit code 1 on any violation.
"""
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
LAYERS = ["math", "time-frames", "dynamics", "problem", "estimation", "products", "ground", "gpu", "py", "cli"]
TIER_K_STD = {"array", "span", "cstddef", "cstdint", "type_traits", "concepts", "limits", "utility", "bit",
              "compare", "cmath", "climits", "cfloat"}
# Third-party headers allowed in tier K: Eigen's core module, fixed-size types only (ADR-0015).
TIER_K_THIRD_PARTY = {"Eigen/Core"}
# lunad's headers that are host code (ADR-0031): the rest are tier K.
LUNAD_HOST = {"lunad/dynamic.hpp", "lunad/derivatives.hpp", "lunad/format.hpp", "lunad/lunad.hpp"}
INCLUDE = re.compile(r'^\s*#\s*include\s*([<"])([^>"]+)[>"]', re.M)


def component_of(path: pathlib.Path):
    m = re.match(r"lunorbit-(.+)", path.relative_to(ROOT / "src").parts[0])
    return m.group(1) if m else None


def main() -> int:
    errors = []
    for f in sorted((ROOT / "src").rglob("*")):
        if f.suffix not in {".hpp", ".cpp", ".cu", ".cuh"}:
            continue
        comp = component_of(f)
        rel = f.relative_to(ROOT)
        tier_k = "include" in f.parts and "host" not in f.parts
        level = LAYERS.index(comp) if comp in LAYERS else None
        for kind, inc in INCLUDE.findall(f.read_text()):
            if inc.startswith("godot/"):
                errors.append(f"{rel}: includes GODOT-1 header {inc} (ADR-0020)")
            if inc.startswith("lunopt/") and level is not None and level < LAYERS.index("problem"):
                errors.append(f"{rel}: includes LUNOPT ({inc}) below the problem layer (ADR-0030)")
            m = re.match(r"lunorbit/([^/.]+)/", inc)
            if m and level is not None:
                target = m.group(1).replace("_", "-")
                if target in LAYERS and LAYERS.index(target) > level:
                    errors.append(f"{rel}: includes higher layer '{target}' ({inc}) (ADR-0010)")
            if tier_k and inc in LUNAD_HOST:
                errors.append(f"{rel}: tier-K header includes lunad's host header {inc} (ADR-0031)")
            if tier_k and "/host/" in inc:
                errors.append(f"{rel}: tier-K header includes tier-H header {inc} (ADR-0025)")
            if tier_k and kind == "<" and inc not in TIER_K_STD | TIER_K_THIRD_PARTY:
                errors.append(f"{rel}: tier-K header includes <{inc}>, not on the allow-list (ADR-0025)")
    for e in errors:
        print(e)
    print(f"layering: {'FAILED' if errors else 'ok'} ({len(errors)} issue(s))")
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
