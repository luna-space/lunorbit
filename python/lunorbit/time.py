# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Time: epochs, their scales, grids (spec 0042 section 4.1).

`Epoch` is an instant held exactly in the scale it was written in (UTC, TAI, TT, TDB, GPS); seconds are floats.
`grid` gives the epochs of a span as an `Epochs`: a start and each epoch's seconds after it, a sequence of `Epoch`
that every function taking many epochs takes.

    import lunorbit as lo

    t0 = lo.Epoch( "2026-03-01T00:00:00 UTC" )
    grid = lo.time.grid( t0, t0 + lo.DAY, step=10 * lo.MINUTE )
    grid.seconds            # 0, 600, ..., 86400
    grid[-1].tdb()          # Epoch('2026-03-02T00:01:09.185... TDB')
"""

from __future__ import annotations

import math
from collections.abc import Iterator, Sequence

import numpy as np

from ._lunorbit import Epoch

__all__ = ["DAY", "HOUR", "MINUTE", "Epoch", "Epochs", "grid"]

MINUTE = 60.0
HOUR = 3600.0
DAY = 86400.0


class Epochs(Sequence):
    """Epochs as a start and the seconds of each after it: epoch k is `start + seconds[k]`, exactly the float's
    value later, with nothing carried from one to the next. A sequence of `Epoch` (len, index, slice, iteration).

    `epochs + s` is the same epochs `s` seconds later, `epochs - t` the seconds of each from the epoch `t`.
    """

    __slots__ = ("_start", "_seconds")

    def __init__(self, start: Epoch | str, seconds) -> None:
        self._start = Epoch(start)
        s = np.array(seconds, dtype=np.float64)
        if s.ndim != 1:
            raise ValueError(f"Epochs: the seconds are one row, not an array of shape {s.shape}")
        if not np.all(np.isfinite(s)):
            raise ValueError("Epochs: the seconds are finite numbers")
        s.setflags(write=False)
        self._seconds = s

    @property
    def start(self) -> Epoch:
        """The epoch the seconds count from."""
        return self._start

    @property
    def seconds(self) -> np.ndarray:
        """Each epoch's seconds after `start` (float64, read-only)."""
        return self._seconds

    @property
    def scale(self) -> str:
        """The epochs' time scale: the start's."""
        return self._start.scale

    def __len__(self) -> int:
        return self._seconds.shape[0]

    def __getitem__(self, key):
        if isinstance(key, (int, np.integer)):
            return self._start + float(self._seconds[key])
        return Epochs(self._start, self._seconds[key])

    def __iter__(self) -> Iterator[Epoch]:
        start = self._start
        return (start + s for s in self._seconds.tolist())

    def __add__(self, seconds: float) -> Epochs:
        if not isinstance(seconds, (int, float, np.integer, np.floating)):
            return NotImplemented
        return Epochs(self._start + float(seconds), self._seconds)

    def __sub__(self, other):
        if isinstance(other, Epoch):
            return (self._start - other) + self._seconds
        if isinstance(other, (int, float, np.integer, np.floating)):
            return Epochs(self._start - float(other), self._seconds)
        return NotImplemented

    def __eq__(self, other) -> bool:
        if not isinstance(other, Epochs):
            return NotImplemented
        return self._start == other._start and np.array_equal(self._seconds, other._seconds)

    __hash__ = None  # type: ignore[assignment]  (an array inside)

    def __repr__(self) -> str:
        n = len(self)
        if n == 0:
            return f"Epochs({self._start!r}, [])"
        return f"Epochs({n} from {self[0]} to {self[n - 1]})"


def grid(
    start: Epoch | str,
    end: Epoch | str,
    *,
    step: float | None = None,
    count: int | None = None,
    last: bool = True,
) -> Epochs:
    """The epochs from `start` to `end`, by a `step` [s] or as a `count` of them.

    With `step`: start, start + step, start + 2 step, ... as far as the end, and the end itself as the last epoch
    where the steps do not land on it (`last=False` leaves it out). The step is positive from an earlier start to a
    later end and negative the other way.
    With `count`: that many epochs evenly from start to end, both among them.

    The epochs are in the start's time scale.
    """
    t0, t1 = Epoch(start), Epoch(end)
    span = t1 - t0
    if (step is None) == (count is None):
        raise ValueError("grid: give `step` or `count`, one of the two")
    if count is not None:
        if count < 2 and not (count == 1 and span == 0.0):
            raise ValueError(f"grid: a count of {count} cannot hold both the start and the end")
        return Epochs(t0, np.linspace(0.0, span, count))
    step = float(step)
    if not math.isfinite(step) or step == 0.0:
        raise ValueError(f"grid: a step of {step} s")
    if span != 0.0 and (span > 0.0) != (step > 0.0):
        raise ValueError(f"grid: a step of {step} s leads away from the end, {span} s after the start")
    # The steps that fit; one that ends within a billionth of a step of the end (or, by rounding, past it) lands on it.
    whole = math.floor(span / step + 1e-9)
    seconds = step * np.arange(whole + 1, dtype=np.float64)
    over = (seconds[-1] - span) * step
    if over > 0.0 or abs(seconds[-1] - span) <= 1e-9 * abs(step):
        seconds[-1] = span
    elif last:
        seconds = np.append(seconds, span)
    return Epochs(t0, seconds)
