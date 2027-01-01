#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Checks that every source file opens with the MPL-2.0 notice (LICENSE; the licence's Exhibit A).

A source file is C++ or CUDA (`//` lines), or CMake, Python, YAML, TOML, shell or a Dockerfile (`#` lines). The notice
is the file's first three lines, after a script's `#!` line or a YAML file's schema line for the editor where it has
one. Not asked of: the copies of lunad's and LUNOPT's releases (third_party/, each file with its own notice), the
type stubs (written by nanobind's stubgen and compared with its output byte for byte), and what never leaves the
private repository (the ESA tools' oracles, the `internal/` folders). The YAML documents carry it too; JSON, CSV and
the reference data cannot or need not, and LICENSE covers them.

    tools/check_notices.py          check (tools/check.sh runs it)
    tools/check_notices.py --fix    write the notice into the files that lack it
"""

import pathlib
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
TEXT = (
    "SPDX-License-Identifier: MPL-2.0",
    "This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was",
    "not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.",
)
SLASH = {".hpp", ".cpp", ".cu", ".cuh", ".h"}
HASH = {".py", ".sh", ".cmake", ".yaml", ".yml", ".toml"}
HASH_NAMES = {"CMakeLists.txt", "Dockerfile"}
#: Not ours to mark (the copies of lunad and LUNOPT, the generated stubs); a folder named `internal` is none of the
#: public tree's.
LEFT_OUT = ("third_party/lunad/", "third_party/lunopt/", "python/lunorbit/_lunorbit/")
#: A first line that stays the first: a script's interpreter, a YAML file's schema for the editor.
FIRST = ("#!", "# yaml-language-server:")


def mark(path: pathlib.PurePosixPath) -> str | None:
    """The comment mark of a source file, None for a file that is no source."""
    if path.suffix in SLASH:
        return "//"
    if path.suffix in HASH or path.name in HASH_NAMES:
        return "#"
    return None


def sources() -> list[tuple[pathlib.Path, str]]:
    """The source files git knows, tracked or not yet, without the ignored ones: each with its comment mark."""
    listed = subprocess.run(
        ["git", "ls-files", "--cached", "--others", "--exclude-standard"],
        cwd=ROOT, capture_output=True, text=True, check=True,
    )
    found = []
    for line in listed.stdout.splitlines():
        path = pathlib.PurePosixPath(line)
        m = mark(path)
        ours = not line.startswith(LEFT_OUT) and "internal" not in path.parts
        if m is not None and ours and (ROOT / line).is_file():
            found.append((ROOT / line, m))
    return found


def place(lines: list[str]) -> int:
    """Where the notice starts: after a first line that stays the first."""
    return 1 if lines and lines[0].startswith(FIRST) else 0


def main() -> int:
    fix = "--fix" in sys.argv[1:]
    missing = []
    for path, m in sources():
        lines = path.read_text(encoding="utf-8").splitlines()
        notice = [f"{m} {text}" for text in TEXT]
        at = place(lines)
        if lines[at : at + len(notice)] == notice:
            continue
        missing.append(path.relative_to(ROOT))
        if fix:
            lines[at:at] = notice
            path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    for path in missing:
        print(f"{path}: {'the notice written' if fix else 'no MPL-2.0 notice at its head'}")
    print(f"notices: {len(sources())} source file(s), {0 if fix else len(missing)} issue(s)")
    return 1 if missing and not fix else 0


if __name__ == "__main__":
    sys.exit(main())
