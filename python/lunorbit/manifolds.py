# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Invariant manifolds of the three-body problem's periodic orbits (spec 0038), on `lunorbit.three_body`'s orbits.

The trajectories that leave an unstable periodic orbit without a burn (its unstable manifold) or come to it without one
(its stable manifold): `manifold` flies strands of them from places along the orbit, `Manifold.section` gives their
crossings of any surface, and `connections` the free transfers between two orbits in the bodies' plane:

    orbit = three_body.correct(system, three_body.seed(system, "halo", 1, "southern", jacobi=3.1), jacobi=3.1)
    stable = manifolds.manifold(orbit, "stable", strands=100, duration=60.0 * 86400.0)
    perigees = stable.section("Earth.radial_velocity = 0 km/s")
"""

from __future__ import annotations

import dataclasses
import math
import os
import textwrap
from collections.abc import Callable, Mapping, Sequence
from concurrent.futures import ThreadPoolExecutor

import numpy as np

from . import problem as pb
from . import three_body as tb
from ._lunorbit import Error
from ._lunorbit.trajectory import Adjustable, Arc, ArcEvent, Control, EndCondition, Flight, Trajectory
from .problem import ScenarioDraft, readable

__all__ = [
    "Connection",
    "Manifold",
    "Section",
    "Strand",
    "connections",
    "manifold",
    "write_section",
]

_KINDS = ("unstable", "stable")
_N = tb._COMPONENTS
_LEAST = 1.001  # a multiplier nearer 1 grows by less than a thousandth a revolution: the trivial pair's rounding


@dataclasses.dataclass(frozen=True)
class Strand:
    """One trajectory of a manifold (section 3): its place on the orbit (`phase`, in revolutions from the orbit's start)
    and the side or angle it leaves at [rad], the state it starts at beside the orbit [km, km/s, turning axes], the time
    it is flown [s], negative backward (a stable manifold's), where it ended ("duration", or the body whose surface it
    met) and its trajectory, a scenario's document, with the flight."""

    system: tb.System
    phase: float
    angle: float
    state: np.ndarray
    time: float
    end: str
    trajectory: Trajectory
    flight: Flight

    def states(self, count: int = 200) -> tuple[np.ndarray, np.ndarray]:
        """Its path: `count` times from the start [s], evenly spaced, and the states there [km, km/s]."""
        times = np.linspace(0.0, self.time, count)
        return times, self._at(times)

    def _at(self, times: Sequence[float]) -> np.ndarray:
        return _states(self.system, self.trajectory, self.flight, [self.system.epoch + float(t) for t in times])


@dataclasses.dataclass(frozen=True)
class Section:
    """Where a manifold's strands cross a surface (section 4), an array a column: each crossing's strand (its index in
    `Manifold.strands`), `phase` and `angle`, the `time` from the strand's start [s], whether the function rises with
    time, the states [km, km/s] and nondimensional."""

    line: str
    crossing: int
    strand: np.ndarray
    phase: np.ndarray
    angle: np.ndarray
    time: np.ndarray
    rising: np.ndarray
    states: np.ndarray
    states_nd: np.ndarray


@dataclasses.dataclass(frozen=True)
class Manifold:
    """An orbit's unstable or stable manifold, flown (section 3): the orbit, `kind`, the multiplier (the monodromy
    matrix's eigenvalue), how its strands start and end (`manifold`'s arguments; `radii` the surfaces' [km]) and the
    strands, by phase and then by angle."""

    orbit: tb.PeriodicOrbit
    kind: str
    multiplier: float | complex
    displacement: float
    norm: str
    mode: int
    duration: float
    radii: Mapping[str, float]
    strands: list[Strand]

    def section(self, line: str, crossing: int = 1) -> Section:
        """Each strand's `crossing`-th crossing, counted from the orbit, of a function's value:
        "Moon.x(earth_moon) = 0 km", "Earth.radial_velocity = 0 km/s" (any point function); the strands without one left
        out."""
        if crossing < 1:
            raise ValueError("section: crossing counts from 1")
        system = self.orbit.system

        def crossed(k: int):
            s = self.strands[k]
            found = s.flight.crossings({"section": line})
            found = sorted(found, key=lambda c: abs(c.epoch - system.epoch))
            if len(found) < crossing:
                return None
            c = found[crossing - 1]
            state = _states(system, s.trajectory, s.flight, [c.epoch])[0]
            return k, s.phase, s.angle, c.epoch - system.epoch, c.rising, state

        rows = [row for row in _each(crossed, range(len(self.strands))) if row is not None]
        index, phase, angle, time, rising = (np.array([r[j] for r in rows]) for j in range(5))
        states = np.array([r[5] for r in rows]).reshape(len(rows), 6)
        return Section(
            line=line,
            crossing=crossing,
            strand=index.astype(int),
            phase=phase.astype(float),
            angle=angle.astype(float),
            time=time.astype(float),
            rising=rising.astype(bool),
            states=states,
            states_nd=np.array([system.to_nd(x) for x in states]).reshape(len(rows), 6),
        )


def _each(function: Callable, items: Sequence, threads: int = 0) -> list:
    """`function` of every item, in their order, on `threads` (0: the machine's): the engine works without Python's
    lock, and a strand is the same on any of them."""
    count = min(threads or os.cpu_count() or 1, len(items))
    if count <= 1:
        return [function(item) for item in items]
    with ThreadPoolExecutor(count) as pool:
        return list(pool.map(function, items))


def _states(system: tb.System, trajectory: Trajectory, flight: Flight, epochs) -> np.ndarray:
    functions = {n: f"{system.center}.{n}({system.axes})" for n in _N}
    values = flight.value(functions, list(epochs))
    return np.column_stack([values[n] for n in _N])


def _leg(system: tb.System, name: str, state, free: Sequence[str], end: EndCondition, backward: bool):
    """One arc from a control point, flown forward or backward."""
    orbit = tb._cartesian(system, state, free, tb._scales(system))
    start = Control(f"{name}_start", system.epoch, 1000.0, orbit)
    arc = Arc(name, system.dynamics, end)
    timeline = [arc, start] if backward else [start, arc]
    return Trajectory(name=name, spacecraft=system.spacecraft, timeline=timeline)


def _units(system: tb.System) -> np.ndarray:
    return np.array([system.length] * 3 + [system.speed] * 3)


def _partials(system: tb.System, flight: Flight, variables: Sequence[str]) -> list[tuple[np.ndarray, np.ndarray]]:
    """The state at each arc's far end, the first arc flown first, and its partials by the six variables, components in
    the turning axes: both in the turning axes at the end's epoch, nondimensional."""
    columns = [v.path for v in flight.variables]
    columns = [columns.index(v) for v in variables]
    backward = flight.arcs[0].direction == "backward"
    arcs = flight.arcs[::-1] if backward else flight.arcs
    ends = [(a.start, a.start_partials) if backward else (a.end, a.end_partials) for a in arcs]
    turns = system.universe.transform("icrf", system.axes, [end.epoch for end, _ in ends], dynamics=system.dynamics)
    units = _units(system)
    return [
        (turn @ end.x / units, turn @ partials[:6, columns] / units[:, None] * units)
        for (end, partials), turn in zip(ends, turns)
    ]


def _along(orbit: tb.PeriodicOrbit, kind: str, phases: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """The orbit's states at the phases and the transition matrices from its start to them, and to a whole revolution:
    forward for the unstable manifold, backward (the phase's time less a period) for the stable (section 2), all
    nondimensional: one flight with its partials, an arc from each phase to the next."""
    system = orbit.system
    backward = kind == "stable"
    travel = (1.0 - phases) if backward else phases  # revolutions flown from the start
    stops = [t for t in np.unique(travel) if 0.0 < t < 1.0] + [1.0]
    arcs = [
        Arc(f"to{k}", system.dynamics, EndCondition(duration=Adjustable(float((b - a) * orbit.period))))
        for k, (a, b) in enumerate(zip([0.0, *stops], stops))
    ]
    start = Control("start", system.epoch, 1000.0, tb._cartesian(system, orbit.state, _N, tb._scales(system)))
    timeline = [*arcs[::-1], start] if backward else [start, *arcs]
    trajectory = Trajectory(name="along", spacecraft=system.spacecraft, timeline=timeline)
    flight = trajectory.fly(system.universe, rtol=1e-13, atol=1e-13, partials=True, dense=False)
    ends = _partials(system, flight, [f"timeline.start.orbit.{n}" for n in _N])
    places = {0.0: (orbit.state_nd, np.eye(6))} | {float(stop): end for stop, end in zip(stops, ends)}
    found = [places[float(t)] for t in travel]
    return np.array([f[0] for f in found]), np.array([f[1] for f in found]), places[1.0][1]


def _eigenvector(matrix: np.ndarray, kind: str, mode: int) -> tuple[float | complex, np.ndarray]:
    """The multiplier of the orbit's monodromy matrix and its eigenvector at the start (section 2), from the matrix of
    the revolution flown away from the orbit, whose growing directions are the manifold's: `mode` 0 the fastest."""
    values, vectors = np.linalg.eig(matrix)
    growing = [k for k in np.argsort(-np.abs(values)) if abs(values[k]) > _LEAST]
    growing = [k for k in growing if values[k].imag >= 0.0]  # a complex pair is one direction of the spiral
    if mode < 0 or mode >= len(growing):
        sizes = ", ".join(f"{abs(v):.6g}" for v in sorted(values, key=abs, reverse=True))
        which = "no" if not growing else f"{len(growing)}"
        raise ValueError(
            f"manifold: the orbit has {which} {kind} direction{'s' if len(growing) != 1 else ''}, mode {mode} is not "
            f"there (its multipliers' sizes: {sizes})"
        )
    value, vector = values[growing[mode]], vectors[:, growing[mode]]
    sizes = np.abs(vector[:3])
    lead = 0 if sizes[0] > 1e-6 * np.linalg.norm(vector) else int(np.argmax(np.abs(vector)))
    vector = vector * np.conj(vector[lead]) / abs(vector[lead])
    if value.imag == 0.0:
        value, vector = float(value.real), vector.real
    return (value if kind == "unstable" else 1.0 / value), vector


def _seeds(orbit: tb.PeriodicOrbit, kind: str, phases, angles, displacement: float, norm: str, mode: int):
    """(1) to (3): the multiplier and the strands' starts, one for each phase and angle [km, km/s]."""
    system = orbit.system
    phases = np.asarray(phases, dtype=float)
    states, matrices, whole = _along(orbit, kind, phases)
    multiplier, w0 = _eigenvector(whole, kind, mode)
    if angles is None:
        turn = 4 if isinstance(multiplier, complex) else 2
        angles = [2.0 * math.pi * k / turn for k in range(turn)]
    starts = np.empty((len(phases), len(angles), 6))
    for i in range(len(phases)):
        w = matrices[i] @ w0
        for j, angle in enumerate(angles):
            v = np.real(np.exp(1j * angle) * w)
            v = v / np.linalg.norm(v[:3] if norm == "position" else v)
            start = states[i] + displacement / system.length * v
            # The orbit's own C, which the manifold has (section 3): the speed changes by the displacement's square.
            squared = tb.jacobi(start[:3], system.mu) - orbit.jacobi
            if squared > 0.0:
                start[3:] *= math.sqrt(squared) / np.linalg.norm(start[3:])
            if orbit.planar and abs(start[2]) + abs(start[5]) < 1e-15:
                start[[2, 5]] = 0.0  # in the plane still, but for the turning axes' rounding
            starts[i, j] = system.to_km(start)
    return multiplier, np.asarray(angles, dtype=float), starts


def _radii(system: tb.System, given: Mapping[str, float] | None) -> dict[str, float]:
    radii = {b.name: b.radius for b in system.universe.bodies if b.name in (system.primary, system.secondary)}
    for name, value in (given or {}).items():
        if name not in radii:
            raise ValueError(f"manifold: radii: '{name}' is not {system.primary} or {system.secondary}")
        radii[name] = float(value)
    return {name: float(value) for name, value in radii.items() if value is not None}


def _strand(system: tb.System, phase: float, angle: float, state: np.ndarray, time: float, radii: dict[str, float],
            rtol: float, atol: float) -> Strand:
    """(3) flown for `time` [s], or until the first surface it meets. The surfaces come first, the secondary's and then
    the primary's until then: a flight through a body's centre ends there only after very many vanishing steps."""
    backward = time < 0.0

    def fly(end: EndCondition, search: float):
        trajectory = _leg(system, "strand", state, (), end, backward)
        flight = trajectory.fly(system.universe, rtol=rtol, atol=atol, event_search=search)
        arc = flight.arcs[0]
        return abs(arc.end.epoch - arc.start.epoch), trajectory, flight

    met, limit = None, abs(time)
    for name in (system.secondary, system.primary):
        if name in radii:
            surface = ArcEvent.from_line(f"{name}.radius = {radii[name]!r} km")
            try:
                met = (name, *fly(EndCondition(event=surface), limit))
            except Error:
                continue  # not met until then
            limit = met[1]
    if met is not None:
        name, flown, trajectory, flight = met
        return Strand(system, phase, angle, state, math.copysign(flown, time), name, trajectory, flight)
    try:
        _, trajectory, flight = fly(EndCondition(duration=Adjustable(limit)), limit)
    except Error as error:
        if "dynamics.dop853" not in str(error):
            raise
        raise ValueError(
            f"manifold: the strand at phase {phase:.4f} cannot be flown for {limit / 86400.0:.2f} days: it passes "
            f"through a body's centre. Give the bodies a radius in the universe, or `radii`, to end it at the surface"
        ) from error
    return Strand(system, phase, angle, state, time, "duration", trajectory, flight)


def manifold(
    orbit: tb.PeriodicOrbit,
    kind: str,
    *,
    duration: float,
    strands: int = 50,
    phases: Sequence[float] | None = None,
    angles: Sequence[float] | None = None,
    displacement: float = 50.0,
    norm: str = "position",
    mode: int = 0,
    radii: Mapping[str, float] | None = None,
    rtol: float = 1e-12,
    atol: float = 1e-12,
    threads: int = 0,
) -> Manifold:
    """The unstable manifold of a periodic orbit (`kind` "unstable", its strands flown forward) or the stable one
    ("stable", backward), for `duration` [s] or until a body's surface (sections 2 and 3).

    The strands start at `strands` places equally spaced in time along the orbit, or at `phases` (in revolutions from
    the orbit's start, in [0, 1)), each `displacement` [km] beside it: on both sides (`angles` 0 and pi; at the
    orbit's start 0 is the side of greater x), for a complex multiplier at four angles of the spiral's plane. `norm`
    "position" measures the displacement by its position, "state" by the nondimensional six-vector times l*. `mode` 1
    is the second growing direction of an orbit that has two. The bodies' surfaces are the universe's radii, or `radii`
    (a body's name to km). The strands are flown on `threads` (0: the machine's). Raises ValueError where the orbit has
    no such direction."""
    if kind not in _KINDS:
        raise ValueError(f"manifold: kind '{kind}' is not one of {', '.join(_KINDS)}")
    if norm not in ("position", "state"):
        raise ValueError(f"manifold: norm '{norm}' is not one of position, state")
    if not duration > 0.0 or not displacement > 0.0:
        raise ValueError("manifold: duration and displacement are above 0")
    places = np.arange(strands) / strands if phases is None else np.asarray(phases, dtype=float)
    if len(places) == 0 or np.any(places < 0.0) or np.any(places >= 1.0):
        raise ValueError("manifold: at least one phase, each in [0, 1)")
    system = orbit.system
    surfaces = _radii(system, radii)
    multiplier, angles, starts = _seeds(orbit, kind, places, angles, displacement, norm, mode)
    time = float(duration) if kind == "unstable" else -float(duration)

    def flown(place: tuple[int, int]) -> Strand:
        i, j = place
        return _strand(system, float(places[i]), float(angles[j]), starts[i, j], time, surfaces, rtol, atol)

    every = [(i, j) for i in range(len(places)) for j in range(len(angles))]
    return Manifold(
        orbit, kind, multiplier, float(displacement), norm, mode, abs(time), surfaces, _each(flown, every, threads)
    )


def write_section(section: Section, path) -> None:
    """The section as CSV: its surface in a header, then a row a crossing, each value written to read back the same."""
    lines = ["# kind: lunorbit.manifolds section", f"# surface: {section.line}", f"# crossing: {section.crossing}"]
    lines.append("strand,phase,angle_rad,time_s,rising," + ",".join(tb._COLUMNS[:6]) + "," + ",".join(_N))
    for k in range(len(section.strand)):
        values = [section.phase[k], section.angle[k], section.time[k]]
        states = [*section.states[k], *section.states_nd[k]]
        cells = [str(int(section.strand[k])), *(repr(float(v)) for v in values), str(int(section.rising[k]))]
        lines.append(",".join(cells + [repr(float(v)) for v in states]))
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(lines) + "\n")


@dataclasses.dataclass(frozen=True)
class Connection:
    """A free transfer between two orbits (section 5): the strand that leaves the one and the strand that comes to the
    other, each until the surface where they meet, their states there [km, km/s], the time from the one's start to the
    other's [s] and what they miss each other by at the surface [km, km/s]."""

    departure: Strand
    arrival: Strand
    states: tuple[np.ndarray, np.ndarray]
    time: float
    position_gap: float
    velocity_gap: float

    def draft(self, patches: int = 3) -> ScenarioDraft:
        """The connection as one scenario (`lunorbit.problem.ScenarioDraft`): from the first strand's start, its place held and its
        velocity free, over `patches` arcs to the surface and as many on to the second strand's start, its place held
        too, every control point between them free. To review, and to solve: here, or in another model."""
        system = self.departure.system
        scales = tb._scales(system)
        legs = []
        for strand in (self.departure, self.arrival):
            count = patches + (1 if strand is self.departure else 0)
            legs.append((strand.time, strand._at(np.linspace(0.0, strand.time, patches + 1)[:count])))
        (out, first), (back, second) = legs
        states = np.array([*first, *second[::-1]])
        states[:, [2, 5]] = 0.0  # both orbits in the plane: only the turning axes' rounding
        times = [*(out * np.arange(patches + 1) / patches), *(out - back * np.arange(1, patches + 1) / patches)]
        times = [float(round(t)) for t in times]
        timeline = []
        for k, (t, state) in enumerate(zip(times, states)):
            ends = k in (0, len(states) - 1)
            name = "departure" if k == 0 else "arrival" if ends else f"patch{k}"
            free = _N[3:] if ends else _N
            timeline.append(Control(name, system.epoch + t, 1000.0, tb._cartesian(system, state, free, scales)))
            if k + 1 < len(states):
                duration = Adjustable(times[k + 1] - t)
                timeline.append(Arc(f"part{k + 1}", system.dynamics, EndCondition(duration=duration)))
        trajectory = Trajectory(name="connection", spacecraft=system.spacecraft, timeline=timeline)
        problem = pb.Problem(
            name="connection",
            constraints=[],
            matching=pb.Matching(elements="cartesian", position=1e-4, velocity=1e-9),
            solver=pb.Solver(max_iterations=50),
        )
        text = (
            "A free transfer between two periodic orbits by lunorbit.manifolds.connections, to review and to solve: from "
            f"{self.departure.phase:.4f} of a revolution along the first to {self.arrival.phase:.4f} along the second, "
            f"in {self.time / 86400.0:.2f} days. Its ends stay where they are beside the orbits, their velocities "
            "free. `| SCALE` marks a free value."
        )
        note = textwrap.fill(text, 108, initial_indent="# ", subsequent_indent="# ") + "\n"
        return ScenarioDraft(
            universe=system.universe,
            trajectory_text=note + readable(trajectory.write(), guess=True),
            problem_text=readable(problem.write()),
        )


@dataclasses.dataclass(frozen=True)
class _Side:
    """One manifold's crossings in `connections`: how to fly one more of its strands to the surface."""

    manifold: Manifold
    line: str
    crossing: int
    rtol: float
    atol: float

    @property
    def turned(self) -> bool:
        """Whether the sides change places with every revolution: a negative multiplier's."""
        return isinstance(self.manifold.multiplier, float) and self.manifold.multiplier < 0.0

    def starts(self, phases, angle: float) -> np.ndarray:
        m = self.manifold
        wrapped = np.mod(phases, 1.0)
        _, _, starts = _seeds(m.orbit, m.kind, wrapped, [angle], m.displacement, m.norm, m.mode)
        starts = starts[:, 0]
        turned = np.floor(phases).astype(int) % 2 != 0
        if self.turned and turned.any():
            _, _, other = _seeds(m.orbit, m.kind, wrapped, [angle + math.pi], m.displacement, m.norm, m.mode)
            starts[turned] = other[turned, 0]
        return starts

    def strand(self, phase: float, angle: float) -> tuple[Strand, np.ndarray] | None:
        """The strand until the surface and its state there, nondimensional; None where it has no such crossing in the
        manifold's duration, before a body's surface."""
        m = self.manifold
        system = m.orbit.system
        start = self.starts(np.array([phase]), angle)[0]
        time = m.duration if m.kind == "unstable" else -m.duration
        whole = _strand(system, float(phase), angle, start, time, m.radii, self.rtol, self.atol)
        crossed = whole.flight.crossings({"surface": self.line}, tolerance=1e-9)
        if len(crossed) < self.crossing:
            return None
        time = sorted((c.epoch - system.epoch for c in crossed), key=abs)[self.crossing - 1]
        # Flown for that time: counting the crossings a second time, as an event's occurrences, could count another one
        # where a strand only grazes the surface.
        end = EndCondition(duration=Adjustable(abs(time)))
        trajectory = _leg(system, "strand", start, (), end, m.kind == "stable")
        flight = trajectory.fly(system.universe, rtol=self.rtol, atol=self.atol)
        found = Strand(system, float(phase), angle, start, time, "surface", trajectory, flight)
        return found, system.to_nd(found._at([time])[0])

    def rate(self, strand: Strand, state: np.ndarray) -> np.ndarray:
        """The derivative of the strand's state at the surface by its phase, nondimensional: the seed's, by central
        differences, through the flight's partials at its time, then along the flow back onto the surface."""
        system = self.manifold.orbit.system
        h = 1e-5
        before, after = self.starts(np.array([strand.phase - h, strand.phase + h]), strand.angle)
        seed = (system.to_nd(after) - system.to_nd(before)) / (2.0 * h)
        backward = strand.time < 0.0
        end = EndCondition(duration=Adjustable(abs(strand.time)))
        trajectory = _leg(system, "strand", strand.state, _N, end, backward)
        flight = trajectory.fly(system.universe, rtol=self.rtol, atol=self.atol, partials=True, dense=False)
        moved = _partials(system, flight, [tb._start("strand", n) for n in _N])[0][1] @ seed
        flow = tb._flow(system, system.to_km(state)) * system.time / _units(system)
        return moved - flow * moved[0] / flow[0]


@dataclasses.dataclass(frozen=True)
class _Curves:
    """A section's curves between neighbouring strands in the ( y, vy ) plane, an array a column: each piece's side, its
    first strand's phase and the step to the next, the two places and the sign of vx."""

    angle: np.ndarray
    phase: np.ndarray
    step: np.ndarray
    first: np.ndarray
    last: np.ndarray
    way: np.ndarray

    @staticmethod
    def of(section: Section, count: int, turned: bool) -> _Curves:
        """No piece where a neighbour has no such crossing, or where the curve jumps to another one. `turned`: after a
        revolution the curve goes on as the other side's, as it does with a negative multiplier."""
        pieces = []
        sides = {angle: np.flatnonzero(section.angle == angle) for angle in np.unique(section.angle)}
        for angle, i in sides.items():
            j = np.roll(i, -1)
            if turned:
                after = next((s for a, s in sides.items() if abs(abs(a - angle) - math.pi) < 1e-9), i[-1:])
                j[-1] = after[0]  # itself, no piece, where that side was not flown
            step = (section.phase[j] - section.phase[i]) % 1.0
            x, y = section.states_nd[i], section.states_nd[j]
            near = (step > 0.0) & (step < 1.5 / count) & (x[:, 3] * y[:, 3] > 0.0)
            near &= np.linalg.norm(x - y, axis=1) < 0.5
            columns = (section.angle[i], section.phase[i], step, x[:, [1, 4]], y[:, [1, 4]], np.sign(x[:, 3]))
            pieces.append([c[near] for c in columns])
        if not pieces:
            return _Curves(*np.empty((3, 0)), *np.empty((2, 0, 2)), np.empty(0))
        return _Curves(*(np.concatenate(c) for c in zip(*pieces)))

    def meetings(self, other: _Curves) -> list[tuple[int, int, float, float]]:
        """The pieces of the two that intersect with vx of one sign, and where, as shares of each."""
        found = []
        q = other.last - other.first
        for i in range(len(self.phase)):
            p = self.last[i] - self.first[i]
            apart = other.first - self.first[i]
            across = p[0] * q[:, 1] - p[1] * q[:, 0]
            with np.errstate(divide="ignore", invalid="ignore"):
                s = (apart[:, 0] * q[:, 1] - apart[:, 1] * q[:, 0]) / across
                t = (apart[:, 0] * p[1] - apart[:, 1] * p[0]) / across
                meet = (s >= 0.0) & (s <= 1.0) & (t >= 0.0) & (t <= 1.0) & (other.way == self.way[i])
            found.extend((i, int(k), float(s[k]), float(t[k])) for k in np.flatnonzero(meet))
        return found


def connections(
    departure: Manifold,
    arrival: Manifold,
    *,
    x: float | None = None,
    crossing: tuple[int, int] = (1, 1),
    tolerance: float = 1e-8,
    rtol: float = 1e-13,
    atol: float = 1e-13,
) -> list[Connection]:
    """The free transfers from one orbit to another in the bodies' plane (section 5): where the unstable manifold of the
    first and the stable one of the second, of the same Jacobi constant, cross the line at `x` [km, from the barycentre;
    the secondary's by default] in the same state, each at its `crossing`-th crossing. Every one the two manifolds'
    strands show (more strands show more), refined to `tolerance` (nondimensional) and flown again, the shortest
    first."""
    system = departure.orbit.system
    if departure.kind != "unstable" or arrival.kind != "stable":
        raise ValueError("connections: from an unstable manifold to a stable one")
    if not (departure.orbit.planar and arrival.orbit.planar):
        raise ValueError("connections: both orbits in the bodies' plane; between others a transfer costs a burn")
    if abs(departure.orbit.jacobi - arrival.orbit.jacobi) > 1e-9:
        raise ValueError(
            f"connections: the orbits' Jacobi constants differ: {departure.orbit.jacobi!r} and {arrival.orbit.jacobi!r}"
        )
    place = (1.0 - system.mu) * system.length if x is None else float(x)
    ranges = []
    for m in (departure, arrival):
        along = _along(m.orbit, m.kind, np.arange(40) / 40)[0][:, 0] * system.length
        ranges.append((float(along.min()), float(along.max())))
    if any(low <= place <= high for low, high in ranges):
        (a, b), (c, d) = ranges
        raise ValueError(
            f"connections: an orbit itself crosses the line x = {place:.0f} km: give one between the two, whose x go "
            f"from {a:.0f} to {b:.0f} km and from {c:.0f} to {d:.0f} km"
        )
    line = f"{system.center}.x({system.axes}) = {place!r} km"
    sides = [_Side(m, line, k, rtol, atol) for m, k in zip((departure, arrival), crossing)]
    departing, arriving = (
        _Curves.of(s.manifold.section(line, s.crossing), len({q.phase for q in s.manifold.strands}), s.turned)
        for s in sides
    )
    found: list[Connection] = []
    for i, k, share_u, share_s in departing.meetings(arriving):
        phases = [c.phase[n] + share * c.step[n] for c, n, share in ((departing, i, share_u), (arriving, k, share_s))]
        angles = (float(departing.angle[i]), float(arriving.angle[k]))
        c = _refined(sides, angles, np.array(phases), tolerance)
        if c is not None and not any(_same(c, other) for other in found):
            found.append(c)
    return sorted(found, key=lambda c: c.time)


def _same(a: Connection, b: Connection) -> bool:
    pairs = ((a.departure, b.departure), (a.arrival, b.arrival))
    return all(p.angle == q.angle and abs((p.phase - q.phase + 0.5) % 1.0 - 0.5) < 1e-6 for p, q in pairs)


def _refined(sides: Sequence[_Side], angles, phases: np.ndarray, tolerance: float) -> Connection | None:
    """Newton's method on (4) from the polylines' phases, a step halved until both strands have their crossing and the
    gap falls; None where its best still misses by more than `tolerance`. The manifolds' growth enlarges a flight's
    rounding, so near the answer no step may gain any more."""

    def met(at: np.ndarray):
        ends = [side.strand(float(phase), angle) for side, phase, angle in zip(sides, at, angles)]
        if None in ends:
            return None
        gap = ends[0][1] - ends[1][1]
        return float(np.abs(gap[[0, 1, 3, 4]]).max()), gap, [end[0] for end in ends], [end[1] for end in ends]

    best = met(phases)
    for _ in range(30):
        if best is None or best[0] <= 0.01 * tolerance:
            break
        rates = [side.rate(strand, state) for side, strand, state in zip(sides, best[2], best[3])]
        step = np.linalg.solve(np.column_stack([rates[0][[1, 4]], -rates[1][[1, 4]]]), -best[1][[1, 4]])
        step = step * min(1.0, 0.02 / float(np.abs(step).max()))
        for _ in range(10):
            trial = met(phases + step)
            if trial is not None and trial[0] < best[0]:
                break
            step = 0.5 * step
        else:
            break
        phases, best = phases + step, trial
    if best is None or best[0] > tolerance:
        return None
    _, gap, strands, states = best
    system = sides[0].manifold.orbit.system
    strands = [dataclasses.replace(s, phase=s.phase % 1.0) for s in strands]
    return Connection(
        departure=strands[0],
        arrival=strands[1],
        states=(system.to_km(states[0]), system.to_km(states[1])),
        time=strands[0].time - strands[1].time,
        position_gap=float(np.linalg.norm(gap[:3])) * system.length,
        velocity_gap=float(np.linalg.norm(gap[3:])) * system.speed,
    )
