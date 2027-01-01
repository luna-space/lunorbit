#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Runs python/tests against the installed package, the test files side by side.

    <python> tools/wheel_tests.py [--unit] [--jobs N]

The interpreter that runs this script runs the tests, so the package they import is the one installed in its
environment (tools/build_wheel.sh: the wheel in a fresh venv). Each test file is a process of its own, and each class
of the regression files too, as ctest runs them from a build tree (python/CMakeLists.txt, where the regression files'
list is read from): one after another they take five minutes. `--unit` leaves the regression files out, as every
preset but `release` does. Prints a line per process, the whole output of one that failed, and the number of tests
run; the exit code is 1 where any failed or none ran.
"""

import argparse
import concurrent.futures
import os
import pathlib
import re
import subprocess
import sys
import time

ROOT = pathlib.Path(__file__).absolute().parent.parent
TESTS = ROOT / "python" / "tests"


def regression_files() -> list[str]:
    """The modules python/CMakeLists.txt names as regression tests."""
    text = (ROOT / "python" / "CMakeLists.txt").read_text()
    found = re.search(r"set\(_lunorbit_python_regression([^)]*)\)", text)
    if not found:
        raise SystemExit("python/CMakeLists.txt names no regression files: _lunorbit_python_regression")
    return found.group(1).split()


def entries(unit: bool) -> list[tuple[str, list[str]]]:
    """Each process to run: its name and unittest's selection. The regression files' classes come first, the longest."""
    regression = regression_files()
    first, rest = [], []
    for file in sorted(TESTS.glob("test_*.py")):
        module = file.stem
        if module not in regression:
            rest.append((module, ["-p", file.name]))
            continue
        if unit:
            continue
        classes = re.findall(r"^class ([A-Za-z0-9_]+)\(unittest\.TestCase\):", file.read_text(), re.MULTILINE)
        if not classes:
            first.append((module, ["-p", file.name]))
        for name in classes:
            first.append((f"{module}.{name}", ["-p", file.name, "-k", f"*.{name}.*"]))
    return first + rest


def run(entry: tuple[str, list[str]]) -> tuple[str, int, int, float, str]:
    name, selection = entry
    start = time.monotonic()
    done = subprocess.run(
        [sys.executable, "-m", "unittest", "discover", "-s", str(TESTS), *selection],
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        check=False,
    )
    ran = re.search(r"^Ran (\d+) tests? in", done.stdout, re.MULTILINE)
    return name, done.returncode, int(ran.group(1)) if ran else 0, time.monotonic() - start, done.stdout


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--unit", action="store_true", help="leave the regression files out")
    parser.add_argument("--jobs", type=int, default=min(12, os.cpu_count() or 1), help="processes at once (12)")
    arguments = parser.parse_args()

    start = time.monotonic()
    tests = 0
    failed = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, arguments.jobs)) as pool:
        for name, code, ran, seconds, output in pool.map(run, entries(arguments.unit)):
            tests += ran
            print(f"{seconds:7.1f} s  {name}: {ran} tests{'' if code == 0 else ', FAILED'}", flush=True)
            if code != 0:
                failed.append(name)
                print(output, flush=True)
    kind = "unit tests" if arguments.unit else "tests"
    print(f"{time.monotonic() - start:7.1f} s  in all: {tests} {kind} with Python {sys.version.split()[0]}")
    if failed:
        print(f"failed: {', '.join(failed)}", file=sys.stderr)
        return 1
    if tests == 0:
        print("no test ran", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
