#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""A compiler launcher that keeps the compiles within a memory budget and the cores (ADR-0033; tools/check.sh).

    CMAKE_<LANG>_COMPILER_LAUNCHER="<repo>/tools/mem_launcher.py;ccache"   (CMakePresets.json, the base preset)
    CMAKE_CXX_LINKER_LAUNCHER="<repo>/tools/mem_launcher.py"              (the links)
    tools/mem_launcher.py --key KEY COMMAND...                             (any other command: clang-tidy's units)

Without LUNORBIT_BUILD_MEMORY_GB in the environment the command runs at once and nothing is recorded. With it, the
command waits for its turn and for its expected peak to fit within that budget beside the commands running, shared
by every launcher of the repository's builds (a reservation file a running process in build/.mem/reserved, a ticket
a waiting one in build/.mem/waiting; a dead process's ignored), and with LUNORBIT_BUILD_RUNNING at most that many run at
once (the cores): the jobs given to make or ninja beyond it are a look-ahead, commands waiting here to be chosen.

The expected peak and duration are the command's own last ones (build/.mem/peaks.json and seconds.json, by its key:
the output's path inside its build directory, or --key), else the largest of the same output in another build
directory (the presets compile the same sources; the peak times 1.25), else LUNORBIT_BUILD_MEMORY_DEFAULT_GB (4) and
30 seconds. After a run of over two seconds (not a compiler cache's hit) the peak, the largest resident set of the
command's processes, and its CPU seconds are recorded.

The turn (the roadmap, "The full gate in 20 to 30 minutes"): the waiting commands longest first, so that a build's
last minutes are not one long compile on idle cores. The first starts when it fits; if it does not, its start is
projected (each running command ending at its start plus 1.15 times its expected duration, or soon when it has run
longer), and a command behind it starts only where it fits now and either ends before that start or leaves the
first its memory then (EASY backfilling), so that the long and large ones are not starved by the many small ones,
nor the memory left idle while they wait. With nothing running the first always starts, whatever its size. Ninja
takes no account of durations: it starts its commands by their depth in the build's graph (ninja 1.13.2, checked
2026-12-12), which cmake/LunorbitBuildOrder.cmake uses to give the launcher the heaviest units first.
"""

from __future__ import annotations

import fcntl
import json
import os
import resource
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
STATE = ROOT / "build" / ".mem"
RESERVED = STATE / "reserved"
WAITING = STATE / "waiting"
PEAKS = STATE / "peaks.json"
SECONDS = STATE / "seconds.json"
GB = 1024.0**3


def key_of(argv: list[str]) -> tuple[str, str]:
    """(the build directory's name, the object's path inside it) from a compile command's -o."""
    output = ""
    for a, b in zip(argv, argv[1:]):
        if a == "-o":
            output = b
    cwd = Path.cwd().resolve()
    try:
        build = cwd.relative_to(ROOT / "build").parts[0]
    except (ValueError, IndexError):
        build = str(cwd)
    return build, output


def load(path: Path) -> dict[str, dict[str, float]]:
    try:
        return json.loads(path.read_text())
    except (OSError, ValueError):
        return {}


def expected(build: str, key: str) -> tuple[float, float]:
    """The expected peak [bytes] and CPU seconds (0: unknown) of the command."""
    peaks, seconds = load(PEAKS), load(SECONDS)
    peak = peaks.get(build, {}).get(key)
    if peak is None:
        others = [p[key] for b, p in peaks.items() if b != build and key in p]
        peak = 1.25 * max(others) if others else float(os.environ.get("LUNORBIT_BUILD_MEMORY_DEFAULT_GB", "4")) * GB
    cpu = seconds.get(build, {}).get(key)
    if cpu is None:
        others = [s[key] for b, s in seconds.items() if b != build and key in s]
        cpu = max(others) if others else 0.0
    return peak, cpu


def alive(pid: int) -> bool:
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True
    return True


def live_files(directory: Path, pid_of) -> list[Path]:
    """The directory's files whose process is alive (the dead ones' removed)."""
    out = []
    for r in directory.iterdir():
        try:
            pid = pid_of(r.name)
        except ValueError:
            continue
        if alive(pid):
            out.append(r)
        else:
            r.unlink(missing_ok=True)
    return out


SLACK = 1.15  # a running command's projected end: its start plus SLACK times its expected duration
UNKNOWN_SECONDS = 30.0


def duration(seconds: float) -> float:
    return seconds if seconds > 0.0 else UNKNOWN_SECONDS


def projected_end(peak: float, seconds: float, start: float, now: float) -> float:
    end = start + SLACK * duration(seconds)
    return end if end > now else now + max(2.0, 0.1 * duration(seconds))


def admitted(
    me: str,
    waiting: list[tuple[str, float, float]],
    running: list[tuple[float, float, float]],
    budget: float,
    cap: int | None,
    now: float,
) -> bool:
    """Whether the waiting command `me` starts now (the module's text: the turn).

    waiting: ( ticket, peak, seconds ), the tickets sorting by arrival; running: ( peak, seconds, start )."""
    if cap is not None and len(running) >= cap:
        return False
    order = sorted(waiting, key=lambda w: (-duration(w[2]), w[0]))
    held = sum(r[0] for r in running)
    ends = sorted((projected_end(*r, now), r[0]) for r in running)
    count = len(running)
    head_start = None  # the first waiting command's projected start, once it does not fit now
    spare = 0.0  # the memory left beside it then
    for ticket, peak, seconds in order:
        if cap is not None and count >= cap:
            return False
        fits = held == 0.0 or held + peak <= budget
        finish = now + SLACK * duration(seconds)
        if head_start is None:
            if fits:
                if ticket == me:
                    return True
                held += peak
                count += 1
                ends = sorted(ends + [(finish, peak)])
                continue
            left, head_start = held, now
            for end, p in ends:
                if left + peak <= budget:
                    break
                left -= p
                head_start = end
            spare = budget - left - peak
            if ticket == me:
                return False
            continue
        if fits and (finish <= head_start or peak <= spare):
            if ticket == me:
                return True
            held += peak
            count += 1
            if finish > head_start:
                spare -= peak
        elif ticket == me:
            return False
    return False


def entry(path: Path) -> tuple[float, float, float] | None:
    """( peak, seconds, start ) of a reservation or ticket (start 0 in a ticket)."""
    try:
        data = json.loads(path.read_text() or "null")
    except (OSError, ValueError):
        return None
    if isinstance(data, (int, float)):  # a launcher before 2026-12-12: the peak alone
        return float(data), 0.0, 0.0
    if not isinstance(data, dict):
        return None
    return float(data.get("peak", 0.0)), float(data.get("seconds", 0.0)), float(data.get("start", 0.0))


def reserve(peak: float, seconds: float, budget: float, cap: int | None) -> Path:
    """Waits for this process's turn (the module's text), then holds its reservation."""
    RESERVED.mkdir(parents=True, exist_ok=True)
    WAITING.mkdir(parents=True, exist_ok=True)
    pid = os.getpid()
    mine = RESERVED / str(pid)
    ticket = WAITING / f"{time.monotonic_ns():020d}-{pid}"  # CLOCK_MONOTONIC: one clock for every process
    ticket.write_text(json.dumps({"peak": peak, "seconds": seconds}))
    lock = STATE / "lock"
    delay = 0.05
    try:
        while True:
            with open(lock, "w") as f:
                fcntl.flock(f, fcntl.LOCK_EX)
                waiting = []
                for w in live_files(WAITING, lambda n: int(n.split("-")[1])):
                    e = entry(w)
                    if e is not None:
                        waiting.append((w.name, e[0], e[1]))
                running = [e for e in (entry(r) for r in live_files(RESERVED, int)) if e is not None]
                now = time.monotonic()
                if admitted(ticket.name, waiting, running, budget, cap, now):
                    mine.write_text(json.dumps({"peak": peak, "seconds": seconds, "start": now}))
                    return mine
            time.sleep(delay)
            delay = min(0.5, delay * 1.5)
    finally:
        ticket.unlink(missing_ok=True)


def record(build: str, key: str, peak: float, cpu: float) -> None:
    lock = STATE / "lock"
    with open(lock, "w") as f:
        fcntl.flock(f, fcntl.LOCK_EX)
        for path, value in ((PEAKS, peak), (SECONDS, cpu)):
            data = load(path)
            data.setdefault(build, {})[key] = value
            tmp = path.with_suffix(".tmp")
            tmp.write_text(json.dumps(data, indent=0, sort_keys=True))
            tmp.replace(path)


def main(argv: list[str]) -> int:
    key = None
    if argv[:1] == ["--key"]:
        key, argv = argv[1], argv[2:]
    if not argv:
        print(__doc__, file=sys.stderr)
        return 2
    budget_gb = os.environ.get("LUNORBIT_BUILD_MEMORY_GB")
    if not budget_gb:
        os.execvp(argv[0], argv)
    build, output = key_of(argv)
    if key is not None:
        build, output = "commands", key
    cap = int(os.environ.get("LUNORBIT_BUILD_RUNNING", "0")) or None
    held = reserve(*expected(build, output), float(budget_gb) * GB, cap) if output else None
    try:
        start = time.monotonic()
        status = subprocess.call(argv)
        seconds = time.monotonic() - start
        if output and status == 0 and seconds > 2.0:
            usage = resource.getrusage(resource.RUSAGE_CHILDREN)
            record(build, output, usage.ru_maxrss * 1024.0, usage.ru_utime + usage.ru_stime)
        return status
    finally:
        if held is not None:
            held.unlink(missing_ok=True)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
