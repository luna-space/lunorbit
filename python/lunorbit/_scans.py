# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Scans (spec 0040 section 5; a part of lunorbit.problem, spec 0042 section 4.5): a guess tool called at many values, each point's draft solved, on threads; the answers
as a table, as windows and as files. The launch window is the case it was made for, a guess by the launch's epoch; any
number or epoch a draft depends on is scanned the same way."""

from __future__ import annotations

import concurrent.futures
import csv
import dataclasses
import math
import os
import pathlib
from collections.abc import Callable, Iterable, Mapping, Sequence

from ._drafts import ScenarioDraft
from ._lunorbit import Epoch, Error
from ._lunorbit._problem import Solution, solve
from ._lunorbit.trajectory import EndCondition, Trajectory
from ._lunorbit.universe import Universe

Value = float | Epoch


@dataclasses.dataclass(frozen=True)
class ScanPoint:
    """One value's answer. `status` is "solved"; "refused", where the guess tool says that there is no transfer at this
    value; or "failed", where no solve converged with its constraints met. `reason` is the solver's stop or the
    message. `start` is the neighbour's value the answer was solved from, or None: from its own guess."""

    value: Value
    status: str
    reason: str
    objective: float | None = None  # in its internal unit: km/s for a delta v, kg for a mass
    solution: Solution | None = None
    draft: ScenarioDraft | None = None
    columns: Mapping[str, float] = dataclasses.field(default_factory=dict)
    start: Value | None = None

    @property
    def solved(self) -> bool:
        return self.status == "solved"

    def read(self):
        """The solution as the guess tool's draft reads it (what its `read` returns: the tool's own type)."""
        if not self.solved:
            raise ValueError(f"the point at {self.value} is {self.status}: {self.reason}")
        return self.draft.read(self.solution)


@dataclasses.dataclass(frozen=True)
class ScanWindow:
    """The values between `opens` and `closes` whose objective is within a limit: interpolated linearly between the last
    point inside and the first outside. `opened_by` and `closed_by` say what ends it there: "limit"; "refused" or
    "failed", the next point's status, the end then the last solved point; or "scan", the scan's own end."""

    opens: Value
    closes: Value
    opened_by: str
    closed_by: str
    best: ScanPoint

    @property
    def length(self) -> float:
        """In the values' unit, seconds between epochs."""
        return self.closes - self.opens


@dataclasses.dataclass(frozen=True)
class Scan:
    """The points in the values' order, and whether the objective is to be the greatest (a mass) or the least."""

    points: tuple[ScanPoint, ...]
    maximise: bool = False

    @property
    def solved(self) -> list[ScanPoint]:
        return [p for p in self.points if p.solved]

    def _cost(self, p: ScanPoint) -> float:
        return -p.objective if self.maximise else p.objective

    def best(self) -> ScanPoint:
        """The point of the best objective; a ValueError where none is solved."""
        if not self.solved:
            raise ValueError("the scan has no solved point")
        return min(self.solved, key=self._cost)

    def windows(self, *, within: float | None = None, limit: float | None = None) -> list[ScanWindow]:
        """The intervals whose objective is at most `within` worse than the scan's best, or no worse than `limit`, in
        the objective's internal unit (km/s, kg)."""
        if (within is None) == (limit is None):
            raise ValueError("windows: give one of within and limit")
        if not self.solved:
            return []
        most = self._cost(self.best()) + within if within is not None else (-limit if self.maximise else limit)

        def inside(p: ScanPoint) -> bool:
            return p.solved and self._cost(p) <= most

        def edge(a: ScanPoint, b: ScanPoint | None) -> tuple[Value, str]:
            """Where the limit lies from the point a inside towards b outside, and what ends the window there."""
            if b is None:
                return a.value, "scan"
            if not b.solved:
                return a.value, b.status
            fa, fb = self._cost(a), self._cost(b)
            return a.value + (b.value - a.value) * ((most - fa) / (fb - fa)), "limit"

        out, k, points = [], 0, self.points
        while k < len(points):
            if not inside(points[k]):
                k += 1
                continue
            first = k
            while k + 1 < len(points) and inside(points[k + 1]):
                k += 1
            opens, opened_by = edge(points[first], points[first - 1] if first > 0 else None)
            closes, closed_by = edge(points[k], points[k + 1] if k + 1 < len(points) else None)
            best = min(points[first : k + 1], key=self._cost)
            out.append(ScanWindow(opens, closes, opened_by, closed_by, best))
            k += 1
        return out

    def table(self) -> tuple[list[str], list[list]]:
        """The column names and a row a point: its value, status, objective, the columns asked for, the iterations, the
        neighbour it was solved from and the reason."""
        names = list(dict.fromkeys(n for p in self.points for n in p.columns))
        rows = [
            [p.value, p.status, p.objective, *(p.columns.get(n) for n in names)]
            + [p.solution.iterations if p.solution is not None else None, p.start, p.reason]
            for p in self.points
        ]
        return ["value", "status", "objective", *names, "iterations", "start", "reason"], rows

    def write(self, directory: str | os.PathLike, universe: str | os.PathLike) -> pathlib.Path:
        """`scan.csv`, the table, and a folder a solved point, `point_000` on, with its trajectory at the answer, its
        problem and a scenario that names them and the `universe` file. Returns the table's path."""
        folder = pathlib.Path(directory)
        folder.mkdir(parents=True, exist_ok=True)
        names, rows = self.table()
        for k, p in enumerate(self.points):
            if p.solved:
                answer = dataclasses.replace(p.draft, trajectory_text=p.solution.trajectory.write())
                answer.write(folder / f"point_{k:03d}", universe)
        path = folder / "scan.csv"
        with path.open("w", encoding="utf-8", newline="") as file:
            writer = csv.writer(file, lineterminator="\n")
            writer.writerow(["point", *names])
            for k, row in enumerate(rows):
                writer.writerow([k, *("" if cell is None else cell for cell in row)])
        return path


def _moved(trajectory: Trajectory, universe: Universe, answer: Solution, shift: float = 0.0):
    """A trajectory whose free values are an answer's of the same timeline (those of the same paths, within their
    bounds), its free epochs `shift` [s] later than the answer's: a start beside it."""
    at = {v.path: v for v in answer.variables}
    values = {}
    for v in trajectory.variables(universe):
        if v.path not in at:
            continue
        if v.epoch is not None:
            values[v.path] = at[v.path].epoch + shift
        else:
            low, high = (-math.inf if v.min is None else v.min), (math.inf if v.max is None else v.max)
            values[v.path] = min(max(at[v.path].value, low), high)
    return trajectory.with_values(universe, values)[1]


def _difference(a: Value, b: Value) -> float:
    """a - b [s] between epochs; 0 between numbers, which move no epoch."""
    return a - b if isinstance(a, Epoch) else 0.0


@dataclasses.dataclass
class _Task:
    """What every solve of a scan shares."""

    columns: Mapping[str, str | Callable]
    settings: dict

    def solve(self, value: Value, draft: ScenarioDraft, trajectory=None, start: Value | None = None) -> ScanPoint:
        """A draft solved from its own trajectory, or from another start of the same timeline."""
        trajectory = draft.trajectory if trajectory is None else trajectory
        try:
            solution = solve(draft.universe, trajectory, draft.problem, **self.settings)
        except Error as e:
            return ScanPoint(value, "failed", str(e), draft=draft)
        if not (solution.converged and solution.met):
            return ScanPoint(value, "failed", solution.stop, solution=solution, draft=draft, start=start)
        return ScanPoint(
            value, "solved", solution.stop, solution.objective, solution, draft, self.read(draft, solution), start
        )

    def read(self, draft: ScenarioDraft, solution: Solution) -> dict[str, float]:
        out = {name: None for name in self.columns}
        names = [name for name, c in self.columns.items() if isinstance(c, str)]
        if names:
            lines = {f"c{k}": self.columns[name] for k, name in enumerate(names)}  # a column's name is any text
            values = solution.trajectory.fly(solution.universe, dense=False).value(lines)
            out |= {name: values[f"c{k}"] for k, name in enumerate(names)}
        answer = draft.read(solution) if hasattr(draft, "read") else solution
        return out | {name: c(answer) for name, c in self.columns.items() if not isinstance(c, str)}


def _maximises(draft: ScenarioDraft) -> bool:
    objective = draft.problem.objective
    return objective is not None and objective.line().startswith("maximise")


def _better(a: ScanPoint, b: ScanPoint, maximise: bool, margin: float = 0.0) -> bool:
    """Whether a is a better answer than b, by more than the margin and than a solve's own resolution."""
    if not a.solved or not b.solved:
        return a.solved and not b.solved
    gain = a.objective - b.objective if maximise else b.objective - a.objective
    return gain > max(margin, 1e-9 * max(abs(a.objective), abs(b.objective)))


def scan(
    guess: Callable[[Value], ScenarioDraft | Iterable[ScenarioDraft]],
    values: Iterable[Value],
    *,
    threads: int = 1,
    columns: Mapping[str, str | Callable] | None = None,
    carry: bool = False,
    carry_margin: float = 0.0,
    progress: Callable[[ScanPoint], None] | None = None,
    **settings,
) -> Scan:
    """A guess tool's drafts solved at each of `values`, numbers or epochs in their order (spec 0040 section 5).

    `guess(value)` returns a draft, or several of which the best answer is the point's (both branches of an arrival); a
    ValueError it raises makes the point "refused", with its message. The points are independent, each from its own
    guess, on `threads` at once: the same answers for any number. With `carry` each point is solved again from its
    neighbours' better answers, until none improves: it repairs points that failed, or that ended in a worse optimum
    than the next. Where the objective changes smoothly one neighbour is always a little better: with `carry_margin`, in
    the objective's internal unit (km/s, kg), only an answer better by more than that is carried, and any to a point
    that failed.

    `columns` are figures of each answer by name: a function at a point of the trajectory as a problem's constraint has
    it, "Moon.beta @ llo", or a callable of what the draft's `read` returns (the tool's own type), else of the solution.
    `progress` is called with each point as it ends, on this thread; `settings` are lunorbit.solve's. The drafts of one
    universe (the same object, or copies of it) share what it keeps of its files, so those are read once."""
    values = list(values)
    if any(not b - a > 0.0 for a, b in zip(values, values[1:])):
        raise ValueError("scan: the values are in rising order, each once")
    task = _Task(dict(columns or {}), settings)

    def first(value: Value) -> tuple[ScanPoint, list[ScenarioDraft]]:
        try:
            drafts = guess(value)
        except ValueError as e:
            return ScanPoint(value, "refused", str(e)), []
        except Error as e:
            return ScanPoint(value, "failed", str(e)), []
        drafts = [drafts] if isinstance(drafts, ScenarioDraft) else list(drafts)
        best = None
        for draft in drafts:
            p = task.solve(value, draft)
            if best is None or _better(p, best, _maximises(draft)):
                best = p
        return best or ScanPoint(value, "refused", "the guess gave no draft"), drafts

    with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, threads)) as pool:
        running = {pool.submit(first, v): k for k, v in enumerate(values)}
        points, drafts = [None] * len(values), [None] * len(values)
        try:
            for done in concurrent.futures.as_completed(running):
                k = running[done]
                points[k], drafts[k] = done.result()
                if progress is not None:
                    progress(points[k])
            maximise = next((_maximises(d[0]) for d in drafts if d), False)
            if carry:
                _carry(pool, task, points, drafts, maximise, carry_margin, progress)
        except BaseException:
            pool.shutdown(wait=False, cancel_futures=True)
            raise
    return Scan(tuple(points), maximise)


def _carry(
    pool, task: _Task, points: list[ScanPoint], drafts: list, maximise: bool, margin: float, progress
) -> None:
    """Passes over the points, each solved from its neighbours' answers of the pass before where those are better than
    its own by more than the margin and new to it, until a pass improves none. The passes' answers are the same for any number of threads."""

    def beside(k: int, j: int) -> ScanPoint:
        # The neighbour's answer in this point's own documents: each draft has its own timeline's fixed values.
        here, there = points[k], points[j]
        best = here
        for draft in drafts[k]:
            try:
                start = _moved(draft.trajectory, draft.universe, there.solution, _difference(here.value, there.value))
            except Error:
                continue
            p = task.solve(here.value, draft, start, there.value)
            if _better(p, best, maximise):
                best = p
        return best

    tried = {}  # the neighbour's answer a point was last solved from
    for _ in points:
        asked = {}
        for k in range(len(points)):
            for j in (k - 1, k + 1):
                if not (0 <= j < len(points)) or not drafts[k]:
                    continue
                if not _better(points[j], points[k], maximise, margin):
                    continue
                if tried.get((k, j)) is not points[j]:
                    tried[k, j] = points[j]
                    asked[k, j] = pool.submit(beside, k, j)
        improved = {}
        for (k, _), answer in asked.items():
            p = answer.result()
            if _better(p, improved.get(k, points[k]), maximise):
                improved[k] = p
        for k, p in improved.items():
            points[k] = p
            if progress is not None:
                progress(p)
        if not improved:
            return


def follow(
    solution: Solution,
    path: str,
    step: float,
    *,
    at_most: float | None = None,
    count: int = 100,
    draft: ScenarioDraft | None = None,
    columns: Mapping[str, str | Callable] | None = None,
    progress: Callable[[ScanPoint], None] | None = None,
    **settings,
) -> Scan:
    """The window around one answer: the value at `path` (a control point's epoch, "timeline.launch.epoch", or any
    adjustable value of the trajectory) held at steps of `step` [s, or its internal unit] either side of it, each point
    solved from the one before, until the objective is worse than `at_most` (that point is the last), a solve fails, or
    after `count` steps.

    The answer's own point is in the middle, with its value held there. `draft`, the one the solution came from, lets
    `ScanPoint.read` and the `columns` read the answers as it does."""
    task = _Task(dict(columns or {}), settings)
    if draft is None:
        draft = ScenarioDraft(solution.universe, solution.trajectory.write(), solution.scenario.problem.write())

    def at(value: Value, before: Solution, shift: float) -> ScanPoint:
        """The point at a value from the answer before it."""
        start = before.trajectory.copy()
        _hold(start, path, value)
        free = start.variables(before.universe)
        epochs = {v.path: v.epoch + shift for v in free if v.epoch is not None}
        start = start.with_values(before.universe, epochs)[1]
        return task.solve(value, dataclasses.replace(draft, trajectory_text=start.write()))

    middle = _held(solution.trajectory, path)
    centre = at(middle, solution, 0.0)
    if progress is not None:
        progress(centre)
    maximise = _maximises(draft)
    sides = []
    for sign in (-1.0, 1.0):
        side, before = [], centre
        while before.solved and len(side) < count:
            p = at(before.value + sign * step, before.solution, sign * step if isinstance(middle, Epoch) else 0.0)
            side.append(dataclasses.replace(p, start=before.value))
            if progress is not None:
                progress(side[-1])
            if p.solved and at_most is not None and (p.objective < at_most if maximise else p.objective > at_most):
                break
            before = p
        sides.append(side)
    return Scan((*reversed(sides[0]), centre, *sides[1]), maximise)


def _adjustable(trajectory: Trajectory, path: str) -> list:
    """The objects from the trajectory down to the adjustable value at a path, each with the name that leads on."""
    head, _, rest = path.partition(".")
    name, _, rest = rest.partition(".")
    entry = next((e for e in trajectory.timeline if e.name == name), None)
    if head != "timeline" or entry is None or not rest:
        raise ValueError(f"no value at '{path}': a path as a variable's, timeline.ENTRY.VALUE")
    chain, at = [], entry
    for key in rest.split("."):
        if not hasattr(at, key):
            raise ValueError(f"no value at '{path}': no '{key}' in {type(at).__name__}")
        chain.append((at, key))
        at = getattr(at, key)
    if isinstance(at, EndCondition):
        key = "duration" if at.duration is not None else "epoch"
        chain.append((at, key))
        at = getattr(at, key)
    if not hasattr(at, "free"):
        raise ValueError(f"no value at '{path}': {type(at).__name__} is not an adjustable value")
    return [*chain, (at, "")]


def _held(trajectory: Trajectory, path: str) -> Value:
    return _adjustable(trajectory, path)[-1][0].value


def _hold(trajectory: Trajectory, path: str, value: Value) -> None:
    """The adjustable value at a path given and fixed, in place."""
    *chain, (at, _) = _adjustable(trajectory, path)
    at.value, at.free, at.min, at.max = value, False, None, None
    for parent, key in reversed(chain):
        setattr(parent, key, at)
        at = parent
