# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""clang-tidy as one make target a translation unit, for the gate's pools (tools/check.sh).

    python3 tools/tidy_pool.py rules MAKEFILE [CHAINS]   # appends a target a unit to check (and TIDY, their names)
    python3 tools/tidy_pool.py finish           # the units' results: the clean ones recorded, the findings printed

The units are the clang preset's compile database's (configured, not built) and the device's host sources from the
CUDA preset's database where that preset is configured. Checked are those whose inputs changed since their last clean
check (tools/tidy_changed.py; LUNORBIT_TIDY_ALL=1: every one), the longest first by their last check's seconds (a unit
never timed first of all), so that the pool's last units are short. Each target runs clang-tidy through
tools/mem_launcher.py and writes build/tidy/<n>.log, <n>.seconds, and <n>.failed where clang-tidy found something. A
clean unit is recorded clean even when another is not. With CHAINS the targets form that many chains, each waiting
for the one before it in its chain (the longest first, dealt round), so that at most CHAINS units take slots of a
pool they share with the presets' compiles (the full gate: make gives its own targets slots before ninja's waiting
compiles, which then started late and ended the builds late).
"""

from __future__ import annotations

import json
import os
import re
import shlex
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import tidy_changed  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "build" / "tidy"
DATABASES = {
    # Tier-K check units cover every public header; plus the components', tests', examples' and bindings' sources.
    "build/clang": lambda f: "/tier_k_check/" in f
    or (("/src/lunorbit-" in f or "/bench/" in f or "/examples/" in f or "/python/src/" in f) and "/_deps/" not in f),
    # Host sources that only the CUDA preset builds (GCC's flags, which clang-tidy accepts). Not the program that
    # GCC alone builds for its std::float128_t, which Clang's front end does not have with libstdc++.
    "build/cuda": lambda f: f.endswith(".cpp") and ("/src/lunorbit-gpu/" in f or "/bench/" in f)
    and "/_deps/" not in f and not f.endswith("/bench/lambert_stress.cpp"),
}


def times(build: str) -> dict[str, float]:
    try:
        return json.loads((ROOT / build / "tidy-times.json").read_text())
    except (OSError, ValueError):
        return {}


def rules(makefile: str, chains: int = 0) -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    for f in OUT.iterdir():
        f.unlink()
    todo = []
    for build, keep in DATABASES.items():
        database = ROOT / build / "compile_commands.json"
        if not database.exists():
            continue
        units = [e["file"] for e in json.loads(database.read_text()) if keep(e["file"])]
        check = units
        if not os.environ.get("LUNORBIT_TIDY_ALL"):
            try:
                cache = json.loads((ROOT / build / tidy_changed.CACHE).read_text())
            except (OSError, ValueError):
                cache = {}
            keys = tidy_changed.keys(ROOT / build, units)
            check = [u for u in units if keys[u] is None or cache.get(u) != keys[u]]
        print(f"{build}: {len(check)} of {len(units)} translation units to check")
        last = times(build)
        todo += [(last.get(u, float("inf")), build, u) for u in check]
    todo.sort(key=lambda t: -t[0])
    manifest, names, text = [], [], []
    launcher = shlex.quote(str(ROOT / "tools" / "mem_launcher.py"))
    for n, (_, build, unit) in enumerate(todo):
        names.append(f"tidy-{n}")
        manifest.append({"build": build, "unit": unit})
        before = f" tidy-{n - chains}" if chains and n >= chains else ""
        text.append(
            f"tidy-{n}:{before}\n\t@/usr/bin/time -f %e -o build/tidy/{n}.seconds {launcher} --key {shlex.quote('tidy:' + unit)}"
            f" clang-tidy-22 -quiet -p {build} {shlex.quote(unit)} >build/tidy/{n}.log 2>&1"
            f" || touch build/tidy/{n}.failed\n"
        )
    (OUT / "units.json").write_text(json.dumps(manifest))
    with open(makefile, "a") as m:
        if names:
            m.write(".PHONY: " + " ".join(names) + "\n")
        m.write("TIDY := " + " ".join(names) + "\n")
        m.write("".join(text))
    return 0


def seconds_of(path: Path) -> float | None:
    """/usr/bin/time's last line: the seconds (a failed command's status line comes before it)."""
    try:
        return float(path.read_text().split()[-1])
    except (OSError, ValueError, IndexError):
        return None


def finish() -> int:
    try:
        manifest = json.loads((OUT / "units.json").read_text())
    except (OSError, ValueError):
        return 0
    clean: dict[str, list[str]] = {}
    found: list[str] = []
    failed = 0
    new_times: dict[str, dict[str, float]] = {}
    for n, m in enumerate(manifest):
        s = seconds_of(OUT / f"{n}.seconds")
        if s is not None:
            new_times.setdefault(m["build"], {})[m["unit"]] = s
        if s is None or (OUT / f"{n}.failed").exists():
            failed += 1
            log = (OUT / f"{n}.log").read_text(errors="replace") if (OUT / f"{n}.log").exists() else "no log"
            lines = [l for l in log.splitlines() if re.search(r"warning:|error:", l)]
            found += lines or [f"{m['unit']}: clang-tidy failed (build/tidy/{n}.log)"]
        else:
            clean.setdefault(m["build"], []).append(m["unit"])
    for build, units in clean.items():
        tidy_changed.main(["--record", str(ROOT / build), *units])
    for build, t in new_times.items():
        merged = times(build) | t
        (ROOT / build / "tidy-times.json").write_text(json.dumps(merged, indent=0, sort_keys=True) + "\n")
    for line in sorted(set(found))[:50]:
        print(line)
    print(f"clang-tidy: {len(manifest) - failed} of {len(manifest)} units clean")
    return 1 if failed else 0


def main(argv: list[str]) -> int:
    if argv[:1] == ["rules"] and len(argv) in (2, 3):
        return rules(argv[1], int(argv[2]) if len(argv) == 3 else 0)
    if argv == ["finish"]:
        return finish()
    print(__doc__, file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
