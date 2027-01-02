# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Events along a flight: interval sets, crossings, eclipses and station contacts.

A flight answers for the times a condition holds and for a function's crossings itself:

    import lunorbit as lo

    flight = trajectory.fly( universe )
    sunlit = flight.span - flight.intervals( "Earth.penumbra <= 0 rad" )
    seen = flight.intervals( "kiruna.above_mask >= 0 rad" )
    ( seen & sunlit ).total()                       # seconds in a station's view in full sunlight

`Intervals` is such a set of epochs (`|`, `&`, `-`, `durations`, `total`, `in`), `Crossing` a function's crossing of a
value. The two analyses here give more than intervals, each of a flight alone:

`eclipses`: a body's eclipse is where it covers some of the Sun's disc: from its penumbra's entry (`BODY.penumbra`
falling through zero) to its exit (rising), with the umbra's contacts (`BODY.umbra`) inside where the body covers the
whole disc, or leaves a ring of it (an annular eclipse, the body's disc the smaller). Its depth is 1 - `BODY.light` at
its deepest: the light sampled at 64 places between the contacts, then at 64 about the deepest of them, every
eclipse's samples in one call (to 1/2048 of the eclipse; the light is smooth there). The bodies are the universe's,
with the Sun (NAIF id 10) and a radius each.

`contacts`: a station is in contact while the spacecraft stands at or above its mask (`STATION.above_mask`, or a
lowest elevation given for every station) and no body hides it: the straight line from the station passes outside the
Moon's sphere (`STATION.clearance(Moon)`), and outside any other body asked for. Geometric: no light time, no
refraction. The stations are the universe's, the bodies in the way need a radius (a shape, or a text kernel's
BODYnnn_RADII).

An eclipse or a contact under way where the flight starts or ends is cut there (`cut_start`, `cut_end`); the arcs that
join end to start are one run (`flight.span`), so a trajectory of flights from control points apart gives each
flight's. The flight holds its steps (`dense=True`, the default of `Trajectory.fly` and `propagate`).
"""

from __future__ import annotations

import dataclasses
from collections.abc import Iterable, Sequence

import numpy as np

from ._lunorbit import Epoch
from ._lunorbit.trajectory import Crossing, Flight, Intervals
from ._lunorbit.universe import Station

__all__ = ["MASK", "Contact", "Crossing", "Eclipse", "Intervals", "contacts", "eclipses", "intervals"]

_SAMPLES = 64

#: What begins or ends a contact when it is the station's mask (or the lowest elevation given), not a body.
MASK = "mask"


@dataclasses.dataclass(frozen=True)
class Eclipse:
    """A body's eclipse of the Sun along a flight: its penumbra's entry and exit, its umbra's where it has one, the
    depth 1 - light at its deepest and when, and whether the flight starts or ends inside it."""

    body: str
    entry: Epoch
    exit: Epoch
    umbra_entry: Epoch | None
    umbra_exit: Epoch | None
    depth: float
    deepest: Epoch
    cut_start: bool = False
    cut_end: bool = False

    @property
    def interval(self) -> tuple[Epoch, Epoch]:
        """The penumbra's entry and exit."""
        return self.entry, self.exit

    @property
    def duration(self) -> float:
        """The time from the penumbra's entry to its exit [s]."""
        return self.exit - self.entry

    @property
    def umbra_duration(self) -> float:
        """The time inside the umbra's contacts [s] (0 without them)."""
        if self.umbra_entry is None or self.umbra_exit is None:
            return 0.0
        return self.umbra_exit - self.umbra_entry

    @property
    def total(self) -> bool:
        """Whether the body covers the whole of the Sun's disc at some time."""
        return self.umbra_entry is not None and self.depth >= 1.0

    @property
    def annular(self) -> bool:
        """Whether the body's disc lies inside the Sun's at some time (a ring of the Sun left)."""
        return self.umbra_entry is not None and self.depth < 1.0


@dataclasses.dataclass(frozen=True)
class Contact:
    """A station's contact with the spacecraft: its start and end, what each was at (`mask`, or the name of the body
    that came out of or into the way), the highest elevation [rad] and when, and whether the flight starts or ends
    inside it."""

    station: str
    start: Epoch
    end: Epoch
    starts_at: str
    ends_at: str
    highest: float
    highest_at: Epoch
    cut_start: bool = False
    cut_end: bool = False

    @property
    def interval(self) -> tuple[Epoch, Epoch]:
        """Its start and end."""
        return self.start, self.end

    @property
    def duration(self) -> float:
        """The time from its start to its end [s]."""
        return self.end - self.start


def intervals(records: Iterable[Eclipse | Contact]) -> Intervals:
    """The interval set of eclipses or contacts: the times of any of them, those that overlap or touch joined (several
    stations' contacts: the times some station sees the spacecraft, and `flight.span - intervals( found )` the times
    none does)."""
    return Intervals([r.interval for r in records])


def _within(crossings: Sequence[Crossing], start: Epoch, end: Epoch) -> list[Crossing]:
    """A run's crossings: the runs are apart in time."""
    return [c for c in crossings if c.epoch - start >= 0.0 and end - c.epoch >= 0.0]


def _windows(crossings: Sequence, inside: bool, start: Epoch, end: Epoch) -> list[tuple[Epoch, Epoch, bool, bool]]:
    """The windows where a function is below its value: (entry, exit, cut at the start, cut at the end)."""
    out = []
    entry = start if inside else None
    for c in crossings:
        if not c.rising and entry is None:
            entry = c.epoch
        elif c.rising and entry is not None:
            out.append((entry, c.epoch, entry is start, False))
            entry = None
    if entry is not None:
        out.append((entry, end, entry is start, True))
    return out


def _check_flight(flight) -> None:
    """What is no flight refused, with the way to one."""
    if not isinstance(flight, Flight):
        raise TypeError(
            f"the events are found on a Flight's steps, not on {type(flight).__name__}: fly the orbit from a state of "
            "it (lunorbit.propagate), or ask lunorbit.products.passes, which takes a message and an estimate"
        )


def _names(given: str | Iterable[str]) -> list[str]:
    """Names as a list: one alone is that one, not its letters."""
    return [given] if isinstance(given, str) else list(given)


def _station_names(given, known: dict[str, Station]) -> list[str]:
    """The stations' names: names, or the universe's stations themselves."""
    out = []
    for s in [given] if isinstance(given, (str, Station)) else given:
        if isinstance(s, Station):
            if known.get(s.name) != s:
                raise ValueError(
                    f"the station '{s.name}' is not one of the flight's universe as it is given: add it to the "
                    "universe's stations before the flight"
                )
            s = s.name
        out.append(s)
    return out


def eclipses(flight: Flight, occulters: str | Iterable[str] | None = None, *, step: float = 300.0) -> list[Eclipse]:
    """Each body's eclipses along a flight, in the order of their entries.

    `occulters`: the body whose shadow is looked for, or several (left out: the Earth and the Moon, where the universe
    has them). `step` [s]: the contacts' samples at most this far apart; a graze shorter than it can be missed.
    """
    _check_flight(flight)
    runs = list(flight.span)
    if not runs:
        return []
    origin = runs[0][0]
    found = []
    if occulters is None:
        occulters = [b for b in ("Earth", "Moon") if b in flight.universe.bodies]
    for body in _names(occulters):
        lines = {"penumbra": f"{body}.penumbra = 0 rad", "umbra": f"{body}.umbra = 0 rad"}
        crossings = flight.crossings(lines, step=step)
        heads = {"penumbra": f"{body}.penumbra", "umbra": f"{body}.umbra"}
        first = flight.value(heads, [start for start, _ in runs])
        for r, (start, end) in enumerate(runs):
            mine = _within(crossings, start, end)
            penumbra = _windows([c for c in mine if c.function == "penumbra"], first["penumbra"][r] < 0.0, start,
                                end)
            umbra = _windows([c for c in mine if c.function == "umbra"], first["umbra"][r] < 0.0, start, end)
            for entry, exit_, cut_start, cut_end in penumbra:
                inner = [u for u in umbra if u[0] - entry >= 0.0 and exit_ - u[1] >= 0.0]
                found.append(dict(body=body, entry=entry, exit=exit_, cut_start=cut_start, cut_end=cut_end,
                                  umbra_entry=inner[0][0] if inner else None,
                                  umbra_exit=inner[-1][1] if inner else None))
    _depths(flight, found)
    found.sort(key=lambda e: e["entry"] - origin)
    return [Eclipse(**e) for e in found]


def _depths(flight: Flight, found: list[dict]) -> None:
    """Each eclipse's deepest light: 64 samples between its contacts, then 64 about the deepest; two calls a body."""
    for body in sorted({e["body"] for e in found}):
        mine = [e for e in found if e["body"] == body]
        head = f"{body}.light"
        width = [e["exit"] - e["entry"] for e in mine]
        coarse = [[e["entry"] + w * (k + 0.5) / _SAMPLES for k in range(_SAMPLES)] for e, w in zip(mine, width)]
        light = flight.value(head, [t for ts in coarse for t in ts]).reshape(len(mine), _SAMPLES)
        fine = []
        for e, w, row in zip(mine, width, light):
            k = int(np.argmin(row))
            lo = max(0.0, (k - 0.5) / _SAMPLES * w)
            hi = min(w, (k + 1.5) / _SAMPLES * w)
            # The ends as the contacts' own epochs (an epoch from the entry plus the width can round past the exit).
            offsets = [lo + (hi - lo) * j / (_SAMPLES - 1) for j in range(_SAMPLES)]
            fine.append([e["exit"] if s >= w else e["entry"] if s <= 0.0 else e["entry"] + s for s in offsets])
        again = flight.value(head, [t for ts in fine for t in ts]).reshape(len(mine), _SAMPLES)
        for e, ts, row, before, coarse_row in zip(mine, fine, again, coarse, light):
            j = int(np.argmin(row))
            k = int(np.argmin(coarse_row))
            least, at = (row[j], ts[j]) if row[j] <= coarse_row[k] else (coarse_row[k], before[k])
            e["depth"] = float(1.0 - least)
            e["deepest"] = at


def _bodies(universe, station, hidden_by: Iterable[str]) -> list[str]:
    """The bodies that can hide the spacecraft from the station: those the universe has, but its own."""
    names = {b.name for b in universe.bodies}
    return [b for b in hidden_by if b in names and b != station.body]


def contacts(flight: Flight, stations: str | Station | Iterable[str | Station] | None = None,
             hidden_by: str | Iterable[str] = ("Earth", "Moon"), *,
             elevation: float | None = None, step: float = 300.0) -> list[Contact]:
    """Each station's contacts along a flight, in the order of their starts.

    `stations`: one of the universe's stations or several, by name or themselves, every one by default. `hidden_by`:
    the body, or the bodies, that can stand in the way, of those the universe has (a station's own body is its horizon,
    the mask's). `elevation` [rad]: the lowest for every station in place of their masks. `step` [s]: the crossings'
    samples at most this far apart; a contact or a gap shorter than it can be missed.
    """
    _check_flight(flight)
    universe = flight.universe
    known = {s.name: s for s in universe.stations}
    chosen = list(known) if stations is None else _station_names(stations, known)
    unknown = [name for name in chosen if name not in known]
    if unknown:
        raise ValueError(f"no station {', '.join(unknown)} in the universe: it has {', '.join(known) or 'none'}")
    hidden_by = _names(hidden_by)
    runs = list(flight.span)
    if not runs:
        return []
    origin = runs[0][0]
    found: list[dict] = []
    for name in chosen:
        heads = {MASK: f"{name}.above_mask" if elevation is None else f"{name}.elevation"}
        least = {MASK: f"{0.0 if elevation is None else elevation!r} rad"}
        for body in _bodies(universe, known[name], hidden_by):
            heads[body] = f"{name}.clearance({body})"
            least[body] = "0 km"
        lines = {k: f"{head} = {least[k]}" for k, head in heads.items()}
        crossings = flight.crossings(lines, step=step)
        first = flight.value(heads, [start for start, _ in runs])
        floor = {k: (elevation or 0.0) if k == MASK else 0.0 for k in heads}
        for r, (start, end) in enumerate(runs):
            clear = {k: first[k][r] >= floor[k] for k in heads}
            found += _contacts(name, clear, _within(crossings, start, end), start, end)
    _highest(flight, found)
    found.sort(key=lambda c: c["start"] - origin)
    return [Contact(**c) for c in found]


def _contacts(station: str, clear: dict[str, bool], crossings: Sequence, start: Epoch, end: Epoch) -> list[dict]:
    """The times within a run when every condition holds: each with the condition whose crossing began and ended it
    (the mask's, at a run's ends)."""
    out = []
    opened = (start, MASK, True) if all(clear.values()) else None
    for c in crossings:
        before = all(clear.values())
        clear[c.function] = c.rising
        now = all(clear.values())
        if now and not before:
            opened = (c.epoch, c.function, False)
        elif before and not now and opened is not None:
            out.append(dict(station=station, start=opened[0], end=c.epoch, starts_at=opened[1], ends_at=c.function,
                            cut_start=opened[2], cut_end=False))
            opened = None
    if opened is not None:
        out.append(dict(station=station, start=opened[0], end=end, starts_at=opened[1], ends_at=MASK,
                        cut_start=opened[2], cut_end=True))
    return [c for c in out if c["end"] - c["start"] > 0.0]


def _highest(flight: Flight, found: list[dict]) -> None:
    """Each contact's highest elevation: its ends and 64 samples between them, then 64 about the highest of those;
    two calls a station."""
    for station in dict.fromkeys(c["station"] for c in found):
        mine = [c for c in found if c["station"] == station]
        head = f"{station}.elevation"

        def at(times: list[list[Epoch]], head=head) -> np.ndarray:
            return flight.value(head, [t for ts in times for t in ts]).reshape(len(times), -1)

        def spread(c: dict, lo: float, hi: float) -> list[Epoch]:
            width = c["end"] - c["start"]
            offsets = [lo + (hi - lo) * k / (_SAMPLES + 1) for k in range(_SAMPLES + 2)]
            return [c["end"] if s >= width else c["start"] if s <= 0.0 else c["start"] + s for s in offsets]

        coarse = [spread(c, 0.0, c["end"] - c["start"]) for c in mine]
        fine = []
        for c, row in zip(mine, at(coarse)):
            k, gap = int(np.argmax(row)), (c["end"] - c["start"]) / (_SAMPLES + 1)
            fine.append(spread(c, max(0.0, (k - 1) * gap), min(c["end"] - c["start"], (k + 1) * gap)))
        for c, times, row in zip(mine, fine, at(fine)):
            k = int(np.argmax(row))
            c["highest"], c["highest_at"] = float(row[k]), times[k]
