# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Drafts of scenarios (spec 0036 section 9.4; a part of lunorbit.problem, spec 0042 section 4.5): what a tool that
generates a first guess returns. A draft is the text of a trajectory and of a problem document, commented and in units to
read, so that a person can review and change the files before the solve, or solve it as it is."""

from __future__ import annotations

import dataclasses
import functools
import json
import os
import pathlib
import re
import textwrap
from collections.abc import Mapping

import numpy as np

from ._lunorbit import quantity
from ._lunorbit._problem import Problem, Solution, solve
from ._lunorbit.trajectory import Trajectory
from ._lunorbit.universe import Universe

# The units a person reads an internal unit's values in, and the decimals a guess keeps in each: the usual one, and the
# one for hours and for metres.
_UNITS = {
    "rad": (("deg", 6),),
    "km/s": (("m/s", 6),),
    "km": (("km", 6), ("m", 3)),
    "s": (("s", 3), ("h", 7)),
    "kg": (("kg", 4),),
}
_QUANTITY = re.compile(r"(?<![\w.+-])(-?\d+(?:\.\d+)?(?:e[+-]?\d+)?) (rad|km/s|km|s|kg)(?=$|[\s,)])")


def _unit(value: float, unit: str) -> tuple[str, int]:
    """The unit to read a value in, and a guess's decimals: hours from two of them up, metres below a kilometre."""
    other = (unit == "s" and abs(value) >= 7200.0) or (unit == "km" and 0.0 < abs(value) < 1.0)
    return _UNITS[unit][1 if other else 0]


def _plain(value: float) -> str:
    """The shortest text that reads back to the value: 0 without a sign, a power of ten where zeros would be counted."""
    if value == 0.0:
        return "0"
    if abs(value) < 1e-3:
        mantissa, _, power = np.format_float_scientific(value, trim="-").partition("e")
        return f"{mantissa}e{int(power)}"
    return np.format_float_positional(value, trim="-")


def _exact(number: str, unit: str) -> str:
    """The value in the unit to read it in, where a text of some digits there reads back to its bits; else as it is."""
    value = float(number)
    symbol, _ = _unit(value, unit)
    near = value / quantity(f"1 {symbol}", unit)
    for digits in range(1, 13):
        text = f"{_plain(float(f'{near:.{digits}g}'))} {symbol}"
        if quantity(text, unit) == value:
            return text
    return f"{number} {unit}"


def _rounded(number: str, unit: str) -> str:
    """A free value as a guess is worth it."""
    value = float(number)
    symbol, decimals = _unit(value, unit)
    return f"{_plain(round(value / quantity(f'1 {symbol}', unit), decimals))} {symbol}"


def _inside(text: str, unit: str, rest: str) -> bool:
    """Whether a value keeps the limits that follow it on its line, " in (MIN, MAX)", either left out."""
    limits = re.match(r" in \(([^,]*),([^)]*)\)", rest)
    if not limits:
        return True
    value = quantity(text, unit)
    low, high = (x.strip() for x in limits.groups())
    return (not low or quantity(low, unit) <= value) and (not high or value <= quantity(high, unit))


def readable(document: str, *, guess: bool = False) -> str:
    """A document of Trajectory.write or write_problem, which write the internal units, in the units a person reads
    (deg, m/s, h), every value to the bit. With `guess` (for a trajectory alone: in a problem every value is asked for)
    the free values are rounded, well inside what a first guess is worth: 1e-6 deg, 1 mm, a millisecond (one that this
    would take beyond a limit of its own stays); what is fixed, the bounds and the scales stay exact."""
    lines = []
    for line in document.splitlines():
        _, colon, value = line.partition(": ")
        if not colon or line.lstrip().startswith("#"):
            lines.append(line)
            continue
        free = guess and (value.startswith("~") or " | " in value or " in (" in value)
        if free:
            value = re.sub(r"(T\d\d:\d\d:\d\d\.\d{3})\d+", r"\1", value, count=1)
            first = _QUANTITY.match(value.removeprefix("~ "))
            if first:
                mark = "~ " if value.startswith("~ ") else ""
                rest = value[len(mark) + first.end() :]
                number = _rounded(first[1], first[2])
                if not _inside(number, first[2], rest):
                    number = _exact(first[1], first[2])
                value = mark + number + _QUANTITY.sub(lambda m: _exact(m[1], m[2]), rest)
        else:
            value = _QUANTITY.sub(lambda m: _exact(m[1], m[2]), value)
        lines.append(line.partition(": ")[0] + ": " + value)
    return "\n".join(lines) + "\n"


def _path_text(path: str) -> str:
    """A path as a document's value: plain, or in quotes where it has what YAML could read as something else."""
    return path if re.fullmatch(r"[\w./][\w./ +-]*\.ya?ml", path) else json.dumps(path, ensure_ascii=False)


def annotated(document: str, notes: Mapping[str, str]) -> str:
    """A trajectory's document with a comment above each entry that `notes` names."""
    for name, note in notes.items():
        text = textwrap.fill(note, 116, initial_indent="  # ", subsequent_indent="  # ")
        document = document.replace(f"\n  - name: {name}\n", f"\n{text}\n  - name: {name}\n", 1)
    return document


@dataclasses.dataclass(frozen=True)
class ScenarioDraft:
    """A trajectory and a problem as document texts, for a `universe` from `Universe.load`."""

    universe: Universe
    trajectory_text: str
    problem_text: str

    @classmethod
    def of(cls, universe: Universe, trajectory: Trajectory, problem: Problem, note: str = "", **figures):
        """A draft of descriptions made in Python: their texts as Trajectory.write and Problem.write have them, every
        value to the bit, under the lines of `note` as a comment. `figures` are a subclass's fields."""
        head = "".join(f"# {line}\n" for line in note.splitlines())
        return cls(
            universe=universe,
            trajectory_text=head + trajectory.write(),
            problem_text=problem.write(),
            **figures,
        )

    @functools.cached_property
    def trajectory(self) -> Trajectory:
        return Trajectory.read(self.trajectory_text, self.universe, file="trajectory.yaml")

    @functools.cached_property
    def problem(self) -> Problem:
        return Problem.read(self.problem_text, self.universe, self.trajectory, file="problem.yaml")

    def with_constraints(self, constraints: Mapping[str, str]):
        """The same draft with constraints added to its problem, each a name and its line as the document has it:
        `{"light": "Moon.beta >= 60 deg @ llo"}`. A name the problem has already is a ValueError; a line that does not
        read is an error where `problem` is first read."""
        head, key, tail = self.problem_text.partition("\nconstraints:\n")
        for name in constraints:
            if re.search(rf"^  {re.escape(name)}:", tail, re.M):
                raise ValueError(f"with_constraints: the problem has a constraint '{name}' already")
        lines = "".join(f"  {name}: {line}\n" for name, line in constraints.items())
        text = head + key + lines + tail if key else head.rstrip("\n") + "\nconstraints:\n" + lines
        return dataclasses.replace(self, problem_text=text)

    def write(self, directory: str | os.PathLike, universe: str | os.PathLike) -> pathlib.Path:
        """`trajectory.yaml`, `problem.yaml` and a `scenario.yaml` that names them and the `universe` file, written into
        `directory` (made where it is not there, its files of those names replaced). Returns the scenario's path, for
        Scenario.load."""
        folder = pathlib.Path(directory)
        folder.mkdir(parents=True, exist_ok=True)
        (folder / "trajectory.yaml").write_text(self.trajectory_text, encoding="utf-8", newline="\n")
        (folder / "problem.yaml").write_text(self.problem_text, encoding="utf-8", newline="\n")
        path = pathlib.Path(os.path.relpath(universe, folder)).as_posix()
        scenario = folder / "scenario.yaml"
        scenario.write_text(
            "# Paths are relative to this file.\n"
            "schema_version: 1\n"
            "kind: scenario\n"
            f"universe: {_path_text(path)}\n"
            "trajectory: trajectory.yaml\n"
            "problem: problem.yaml\n",
            encoding="utf-8",
            newline="\n",
        )
        return scenario

    def gaps(self, **settings) -> list[tuple[float, float]]:
        """The draft flown as it is: each match's gap in position [km] and velocity [km/s], which the solve closes.
        `settings` as `Trajectory.fly`'s (its arcs' ends alone unless `dense=True` is given)."""
        flight = self.trajectory.fly(self.universe, **{"dense": False, **settings})
        return [(float(np.linalg.norm(g.position)), float(np.linalg.norm(g.velocity))) for g in flight.meetings]

    def solve(self, **settings) -> Solution:
        """The draft solved as it is, without its files; `settings` as lunorbit.solve's."""
        return solve(self.universe, self.trajectory, self.problem, **settings)
