"""
lunorbit: flight dynamics. The universe, the trajectory and its flight, problems, orbit determination, products: each in its module (spec 0042).
"""

from collections.abc import Sequence
import datetime
from typing import overload

from lunorbit._lunorbit import (
    _od as _od,
    _orbits as _orbits,
    _plan as _plan,
    _problem as _problem,
    _products as _products,
    _transfer as _transfer,
    model as model,
    trajectory as trajectory,
    universe as universe
)


class Error(RuntimeError):
    pass

class Epoch:
    """
    An instant, held exactly (attoseconds) in the time scale it was written in: UTC, TAI, TT, TDB or GPS.

    From text, a calendar date or days from 2000-01-01T00:00:00 of the scale, then the scale:
    '2026-03-01T12:00:00 UTC', '2026-060T12:00:00 TT', '9556.5 TDB'; '2026-03-01T12:00:00Z' is UTC's too, and a space may stand in the T's place. Seconds are added and subtracted (floats), two epochs subtracted (seconds) and compared; to() gives the instant in another scale. Where a function takes an epoch it takes one of any scale, or its text.
    """

    @overload
    def __init__(self, text: str) -> None: ...

    @overload
    def __init__(self, epoch: Epoch) -> None:
        """The same epoch (so that Epoch( x ) takes an epoch or its text)."""

    @overload
    def __init__(self, value: datetime.datetime) -> None:
        """The instant of a datetime.datetime with a time zone, in UTC."""

    @staticmethod
    def from_seconds(seconds: float, scale: str) -> Epoch:
        """The epoch `seconds` [s] after 2000-01-01T00:00:00 of `scale`."""

    @staticmethod
    def from_mjd(mjd: float, scale: str) -> Epoch:
        """
        The epoch of a modified Julian date in `scale` (a float's resolves about a microsecond; in UTC the day's fraction is of that day's length).
        """

    @staticmethod
    def from_jd(jd: float, scale: str) -> Epoch:
        """
        The epoch of a Julian date in `scale` (a float's resolves about 40 microseconds).
        """

    @staticmethod
    def from_datetime(value: datetime.datetime, scale: str = 'UTC') -> Epoch:
        """
        The epoch of a datetime.datetime: one with a time zone is an instant (UTC's); the fields of one without are read in `scale`.
        """

    @property
    def scale(self) -> str:
        """The time scale's name: 'UTC', 'TAI', 'TT', 'TDB' or 'GPS'."""

    def to(self, scale: str) -> Epoch:
        """
        The same instant in another scale: exact between UTC, TAI, TT and GPS; to TDB by the series the engine uses (about 10 microseconds, spec 0011 (2)) and from TDB by its inverse, so there and back is the same epoch.
        """

    def utc(self) -> Epoch:
        """The instant in UTC."""

    def tai(self) -> Epoch:
        """The instant in TAI."""

    def tt(self) -> Epoch:
        """The instant in TT."""

    def tdb(self) -> Epoch:
        """The instant in TDB."""

    def gps(self) -> Epoch:
        """The instant in GPS time."""

    def __add__(self, seconds: float) -> Epoch:
        """The epoch `seconds` later, in the same scale."""

    def __radd__(self, seconds: float) -> Epoch: ...

    @overload
    def __sub__(self, other: Epoch) -> float:
        """The seconds from `other` to this epoch, in this epoch's scale."""

    @overload
    def __sub__(self, seconds: float) -> Epoch:
        """The epoch `seconds` earlier, in the same scale."""

    def __eq__(self, arg: Epoch, /) -> bool:
        """
        The same instant: of one scale exactly; of two exactly on TAI, or in TDB where one of them is TDB's.
        """

    def __lt__(self, arg: Epoch, /) -> bool: ...

    def __le__(self, arg: Epoch, /) -> bool: ...

    def __gt__(self, arg: Epoch, /) -> bool: ...

    def __ge__(self, arg: Epoch, /) -> bool: ...

    def __hash__(self) -> int: ...

    def __str__(self) -> str: ...

    def __repr__(self) -> str: ...

    def text(self, digits: int = ...) -> str:
        """
        The text with `digits` decimals of a second (0 to 18), rounded, ties to the later; str() is exact.
        """

    @property
    def year(self) -> int:
        """The calendar year."""

    @property
    def month(self) -> int:
        """The month, 1 to 12."""

    @property
    def day(self) -> int:
        """The day of the month."""

    @property
    def day_of_year(self) -> int:
        """The day of the year, from 1."""

    @property
    def hour(self) -> int:
        """The hour, 0 to 23."""

    @property
    def minute(self) -> int:
        """The minute, 0 to 59."""

    @property
    def second(self) -> float:
        """
        The second with its fraction [s]: below 60, below 61 inside a leap second of UTC.
        """

    @property
    def seconds(self) -> float:
        """
        Seconds from 2000-01-01T00:00:00 of the scale [s] (UTC: the seconds that passed since then).
        """

    @property
    def days(self) -> float:
        """
        Days from 2000-01-01T00:00:00 of the scale (UTC: the day's number and the fraction of that day's length).
        """

    @property
    def mjd(self) -> float:
        """The modified Julian date in the scale."""

    @property
    def jd(self) -> float:
        """The Julian date in the scale."""

    def datetime(self) -> datetime.datetime:
        """
        The instant as a datetime.datetime in UTC (with its time zone), rounded to the microsecond; inside a leap second a ValueError.
        """

    def __copy__(self) -> Epoch: ...

    def __deepcopy__(self, memo: object) -> Epoch: ...

    def __getstate__(self) -> tuple[str, int, int]: ...

    def __setstate__(self, arg: tuple[str, int, int], /) -> None: ...

def quantity(text: str, unit: str) -> float:
    """
    The value of 'value unit' text in the unit given, as lunorbit's files read units (spec 0007): quantity('10000 km', 'km') is 10000.0, quantity('0.3 N', 'mN') 300.0, quantity('53 deg', 'rad') 0.925...; symbols m, cm, mm, km, au, s, min, h, d, Hz, kHz, MHz, GHz, kg, g, N, mN, kN, rad, deg, with powers and one '/'. Decimal prefixes apply to the text (a value in its own unit reads exactly). ValueError for a missing unit, another dimension, an unknown symbol or a bad number.
    """

cuda: bool = ...

def cuda_devices() -> list:
    """
    The CUDA devices `device='gpu'` can use: for each its index, name, compute capability, multiprocessors and memory [bytes]. Empty where lunorbit is built without CUDA (lunorbit.cuda False), without a driver or without a device.
    """

def _parse(text: str, file: str = ...) -> object:
    """
    A YAML document as a tree with each node's line and column (lunorbit.config's reader); text that does not parse: ('error', source, component, message).
    """

def _flow_style(text: str, file: str = ...) -> list:
    """The line and column of each flow-style mapping and sequence."""

def _nearest(word: str, candidates: Sequence[str]) -> object:
    """
    The candidate nearest the word, as lunorbit's "did you mean" finds it, or None.
    """

def _unit(unit: str) -> dict:
    """A unit's dimension and the units usually written for it."""

def _quantity(text: str, unit: str) -> float:
    """
    A quantity's text in the unit given; unit '1' a ratio (a number, or a number and '%').
    """

def _tables(kind: str) -> object:
    """
    A document kind's table document (spec 0032 section 8.1): its root type and every type it reaches.
    """

def _kinds() -> list:
    """The document kinds whose tables are published."""
