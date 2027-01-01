# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""clang-tidy's translation units whose inputs changed since their last clean check (the gate).

    python3 tools/tidy_changed.py BUILD_DIR UNIT...            # prints the units to check, one a line
    python3 tools/tidy_changed.py --record BUILD_DIR UNIT...   # after a clean check: remembers them

A unit's key is the SHA-256 of clang-tidy's version, the .clang-tidy file, the unit's compile
command, and the contents of the unit and of every file it includes. The includes come from
`clang-scan-deps-22` over the build directory's compile database (since 2026-12-12, ADR-0033's
gate work: no build is needed before the check; a second or so for every unit), not from a build's
dependency log. A unit whose key is in the cache (BUILD_DIR/tidy-cache.json) was clean with exactly
these inputs and is not checked again; a unit the scan cannot read is always checked.
`LUNORBIT_TIDY_ALL=1 tools/check.sh full` checks every unit.
"""

from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CACHE = "tidy-cache.json"


def make_rules(text: str) -> dict[str, list[str]]:
    """A make-format dependency listing (`target: dep dep \\` lines) as target -> its files."""
    out: dict[str, list[str]] = {}
    for rule in text.replace("\\\n", " ").splitlines():
        target, sep, files = rule.partition(": ")
        if sep:
            out[target.strip()] = files.split()
    return out


def dependencies(build: Path, units: list[str]) -> dict[str, list[str]]:
    """Object (its absolute path) -> the files it is compiled from, for the units given, by clang-scan-deps."""
    database = json.loads((build / "compile_commands.json").read_text())
    wanted = {str(Path(u).resolve()) for u in units}
    entries = [e for e in database if str(Path(e["directory"], e["file"]).resolve()) in wanted]
    if not entries:
        return {}
    with tempfile.TemporaryDirectory(dir=build) as scratch:
        (Path(scratch) / "compile_commands.json").write_text(json.dumps(entries))
        scan = subprocess.run(
            ["clang-scan-deps-22", f"-compilation-database={scratch}/compile_commands.json", "-format=make",
             "-j", str(os.cpu_count() or 4)],
            capture_output=True, text=True, check=False,
        )
    if scan.returncode != 0:
        # Every unit is then checked (its key unknown): said, so that a broken scan is not silently a full run.
        print(f"tidy_changed: clang-scan-deps failed ({scan.returncode}): {scan.stderr.strip()[:500]}", file=sys.stderr)
    text = scan.stdout
    directory = {e.get("output", ""): e["directory"] for e in entries}
    out: dict[str, list[str]] = {}
    for target, files in make_rules(text).items():
        out[str(Path(directory.get(target, build), target).resolve())] = files
    return out


def tidy_version() -> str:
    return subprocess.run(
        ["clang-tidy-22", "--version"], capture_output=True, text=True, check=True
    ).stdout


class Hashes:
    """File contents' SHA-256, each file read once."""

    def __init__(self) -> None:
        self._seen: dict[Path, str] = {}

    def __call__(self, path: Path) -> str:
        if path not in self._seen:
            try:
                self._seen[path] = hashlib.sha256(path.read_bytes()).hexdigest()
            except OSError:
                self._seen[path] = "missing"
        return self._seen[path]


def keys(build: Path, units: list[str]) -> dict[str, str | None]:
    """Each unit's key, None where the scan could not read it."""
    database = json.loads((build / "compile_commands.json").read_text())
    entries = {str(Path(e["directory"], e["file"]).resolve()): e for e in database}
    deps = dependencies(build, units)
    hashes = Hashes()
    common = hashlib.sha256()
    common.update(tidy_version().encode())
    common.update(hashes(ROOT / ".clang-tidy").encode())
    out: dict[str, str | None] = {}
    for unit in units:
        entry = entries.get(str(Path(unit).resolve()))
        output = str(Path(entry["directory"], entry.get("output", "")).resolve()) if entry else ""
        files = deps.get(output) if entry else None
        if entry is None or files is None:
            out[unit] = None
            continue
        key = common.copy()
        command = entry.get("command") or " ".join(entry.get("arguments", []))
        key.update(command.encode())
        for name in sorted(set(files) | {entry["file"]}):
            path = Path(name) if Path(name).is_absolute() else Path(entry["directory"], name)
            key.update(name.encode())
            key.update(hashes(path.resolve()).encode())
        out[unit] = key.hexdigest()
    return out


def main(argv: list[str]) -> int:
    record = argv[:1] == ["--record"]
    args = argv[1:] if record else argv
    if not args:
        print(__doc__, file=sys.stderr)
        return 2
    build, units = Path(args[0]), args[1:]
    cache_path = build / CACHE
    try:
        cache = json.loads(cache_path.read_text())
    except (OSError, ValueError):
        cache = {}
    current = keys(build, units)
    if record:
        for unit, key in current.items():
            if key is not None:
                cache[unit] = key
        cache_path.write_text(json.dumps(cache, indent=1, sort_keys=True) + "\n")
        return 0
    for unit, key in current.items():
        if key is None or cache.get(unit) != key:
            print(unit)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
