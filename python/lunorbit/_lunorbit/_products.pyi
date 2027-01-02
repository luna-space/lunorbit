"""The native part of lunorbit.products: see that module."""

from collections.abc import Iterable, Iterator, Sequence
import os
from typing import Annotated, overload

import numpy
import numpy.typing
from numpy.typing import NDArray

import lunorbit._lunorbit
import lunorbit._lunorbit.universe


class OemHeader:
    """The header of an OEM (CCSDS 502.0-B-3, table 5-2)."""

    def __init__(self) -> None: ...

    @property
    def version(self) -> str:
        """'3.0' or '2.0' are written; '1.0' is also read."""

    @version.setter
    def version(self, arg: str, /) -> None: ...

    @property
    def comments(self) -> list[str]: ...

    @comments.setter
    def comments(self, arg: Sequence[str], /) -> None: ...

    @property
    def classification(self) -> str:
        """Version 3.0 only; '': none."""

    @classification.setter
    def classification(self, arg: str, /) -> None: ...

    @property
    def originator(self) -> str: ...

    @originator.setter
    def originator(self, arg: str, /) -> None: ...

    @property
    def message_id(self) -> str:
        """Version 3.0 only; '': none."""

    @message_id.setter
    def message_id(self, arg: str, /) -> None: ...

    @property
    def creation_date(self) -> str:
        """UTC, as text."""

    @creation_date.setter
    def creation_date(self, arg: str, /) -> None: ...

    def __repr__(self) -> str: ...

class OemMetadata:
    """The metadata of an OEM segment (table 5-3)."""

    def __init__(self) -> None: ...

    @property
    def comments(self) -> list[str]: ...

    @comments.setter
    def comments(self, arg: Sequence[str], /) -> None: ...

    @property
    def object_name(self) -> str: ...

    @object_name.setter
    def object_name(self, arg: str, /) -> None: ...

    @property
    def object_id(self) -> str: ...

    @object_id.setter
    def object_id(self, arg: str, /) -> None: ...

    @property
    def center_name(self) -> str: ...

    @center_name.setter
    def center_name(self, arg: str, /) -> None: ...

    @property
    def ref_frame(self) -> str: ...

    @ref_frame.setter
    def ref_frame(self, arg: str, /) -> None: ...

    @property
    def time_system(self) -> str: ...

    @time_system.setter
    def time_system(self, arg: str, /) -> None: ...

    @property
    def interpolation(self) -> str:
        """LAGRANGE, HERMITE, LINEAR, ...; '': none."""

    @interpolation.setter
    def interpolation(self, arg: str, /) -> None: ...

    @property
    def interpolation_degree(self) -> int: ...

    @interpolation_degree.setter
    def interpolation_degree(self, arg: int, /) -> None: ...

    @property
    def start_time(self) -> str:
        """In the time system."""

    @start_time.setter
    def start_time(self, arg: str, /) -> None: ...

    @property
    def stop_time(self) -> str:
        """In the time system."""

    @stop_time.setter
    def stop_time(self, arg: str, /) -> None: ...

    @property
    def ref_frame_epoch(self) -> str | None:
        """Or None."""

    @ref_frame_epoch.setter
    def ref_frame_epoch(self, arg: str | None, /) -> None: ...

    @property
    def useable_start_time(self) -> str | None:
        """Or None."""

    @useable_start_time.setter
    def useable_start_time(self, arg: str | None, /) -> None: ...

    @property
    def useable_stop_time(self) -> str | None:
        """Or None."""

    @useable_stop_time.setter
    def useable_stop_time(self, arg: str | None, /) -> None: ...

    def __repr__(self) -> str: ...

class OemSegment:
    """
    A metadata block, its ephemeris data and its covariance data; states in REF_FRAME.
    """

    def __init__(self) -> None: ...

    @property
    def metadata(self) -> OemMetadata: ...

    @metadata.setter
    def metadata(self, arg: OemMetadata, /) -> None: ...

    @property
    def comments(self) -> list[str]:
        """At the start of the ephemeris data."""

    @comments.setter
    def comments(self, arg: Sequence[str], /) -> None: ...

    @property
    def covariance_comments(self) -> list[str]: ...

    @covariance_comments.setter
    def covariance_comments(self, arg: Sequence[str], /) -> None: ...

    @property
    def epochs(self) -> list[str]:
        """The time tags of the states, as text."""

    @property
    def states(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None, 6), order='C')]:
        """Positions and velocities, one row per state [km, km/s]."""

    def set_states(self, epochs: Sequence[str], states: Annotated[NDArray[numpy.float64], dict(shape=(None, 6), order='C')]) -> None:
        """
        The ephemeris data replaced: a row of `states` [km, km/s] in REF_FRAME at each of the time tags `epochs`, in TIME_SYSTEM and ascending; no accelerations.
        """

    @property
    def accelerations(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None, 3), order='C')] | None:
        """
        Accelerations, one row per state [km/s^2]; None unless every state has one.
        """

    @property
    def covariance_epochs(self) -> list[str]: ...

    @property
    def covariance_frames(self) -> list[str]:
        """COV_REF_FRAME of each matrix (REF_FRAME when not given)."""

    @property
    def covariances(self) -> list[Annotated[NDArray[numpy.float64], dict(shape=(6, 6), order='F')]]:
        """6x6 matrices [km^2, km^2/s, km^2/s^2]."""

    def epoch(self, i: int) -> lunorbit._lunorbit.Epoch:
        """The time tag of state i as an Epoch (TDB)."""

    def interpolate(self, tag: str) -> Annotated[numpy.typing.NDArray[numpy.float64], dict(shape=(6), order='C')]:
        """
        The state at a time tag (text, in the time system) by the segment's Lagrange interpolation.
        """

    def state(self, t: lunorbit._lunorbit.Epoch | str) -> Annotated[numpy.typing.NDArray[numpy.float64], dict(shape=(6), order='C')]:
        """The state at an Epoch (TDB) by the segment's Lagrange interpolation."""

    def __repr__(self) -> str: ...

class OemSegmentList:
    @overload
    def __init__(self) -> None:
        """Default constructor"""

    @overload
    def __init__(self, arg: OemSegmentList, /) -> None:
        """Copy constructor"""

    @overload
    def __init__(self, arg: Iterable[OemSegment], /) -> None:
        """Construct from an iterable object"""

    def __len__(self) -> int: ...

    def __bool__(self) -> bool:
        """Check whether the vector is nonempty"""

    def __repr__(self) -> str: ...

    def __iter__(self) -> Iterator[OemSegment]: ...

    @overload
    def __getitem__(self, arg: int, /) -> OemSegment: ...

    @overload
    def __getitem__(self, arg: slice, /) -> OemSegmentList: ...

    def clear(self) -> None:
        """Remove all items from list."""

    def append(self, arg: OemSegment, /) -> None:
        """Append ``arg`` to the end of the list."""

    def insert(self, arg0: int, arg1: OemSegment, /) -> None:
        """Insert object ``arg1`` before index ``arg0``."""

    def pop(self, index: int = ...) -> OemSegment:
        """Remove and return item at ``index`` (default last)."""

    def extend(self, arg: OemSegmentList, /) -> None:
        """Extend ``self`` by appending elements from ``arg``."""

    @overload
    def __setitem__(self, arg0: int, arg1: OemSegment, /) -> None: ...

    @overload
    def __setitem__(self, arg0: slice, arg1: OemSegmentList, /) -> None: ...

    @overload
    def __delitem__(self, arg: int, /) -> None: ...

    @overload
    def __delitem__(self, arg: slice, /) -> None: ...

class Oem:
    """
    A CCSDS Orbit Ephemeris Message: its header and its segments. `load` and `read` give one from a KVN file or its text, `write` and `save` the text; lunorbit.products.oem makes a flight's, a prediction's `oem` its own.
    """

    def __init__(self) -> None: ...

    @property
    def header(self) -> OemHeader: ...

    @header.setter
    def header(self, arg: OemHeader, /) -> None: ...

    @property
    def segments(self) -> OemSegmentList: ...

    @segments.setter
    def segments(self, arg: OemSegmentList, /) -> None: ...

    @staticmethod
    def load(path: str | os.PathLike) -> Oem:
        """An OEM from a KVN file (versions 1.0, 2.0 and 3.0)."""

    @staticmethod
    def read(text: str) -> Oem:
        """An OEM from KVN text (versions 1.0, 2.0 and 3.0)."""

    def write(self, *, epoch_digits: int = ...) -> str:
        """
        The message as KVN text, the time tags with `epoch_digits` decimals of a second; an error for what the standard forbids.
        """

    def save(self, path: str | os.PathLike, *, epoch_digits: int = ...) -> None:
        """The message written as a KVN file (see write)."""

    def __repr__(self) -> str: ...

    @property
    def start(self) -> lunorbit._lunorbit.Epoch:
        """Its first state's epoch."""

    @property
    def stop(self) -> lunorbit._lunorbit.Epoch:
        """Its last state's epoch."""

    @overload
    def state(self, epoch: lunorbit._lunorbit.Epoch | str) -> Annotated[numpy.typing.NDArray[numpy.float64], dict(shape=(6), order='C')]:
        """
        The state at an epoch by its segment's interpolation (the later segment's where two meet), [x, y, z, vx, vy, vz] in km and km/s about the segment's centre in its frame; a list or a grid of epochs gives a row an epoch.
        """

    @overload
    def state(self, epoch: Sequence[lunorbit._lunorbit.Epoch | str]) -> Annotated[NDArray[numpy.float64], dict(shape=(None, 6), order='C')]: ...

def _oem_epochs(start: lunorbit._lunorbit.Epoch | str, stop: lunorbit._lunorbit.Epoch | str, *, step: float, time_system: str) -> list[lunorbit._lunorbit.Epoch]:
    """
    The epochs of an OEM's time tags: whole multiples of `step` seconds of `time_system` from the first at or after `start` to the last at or before `stop`.
    """

def _states_oem(states: Annotated[NDArray[numpy.float64], dict(shape=(None, 6), order='C')], start: lunorbit._lunorbit.Epoch | str, stop: lunorbit._lunorbit.Epoch | str, *, step: float, time_system: str, center: str, frame: str, itrf_name: str, object_name: str, originator: str, object_id: str, creation_date: str | None, version: str, interpolation_degree: int, comments: Sequence[str], breaks: Sequence[lunorbit._lunorbit.Epoch | str]) -> Oem:
    """
    The message of states at _oem_epochs' time tags, a row each as the message writes them (about `center`, in `frame`); a new segment at the first tag at or after each of `breaks`.
    """

class PassPoint:
    """
    What a station sees of the spacecraft at an instant: the direction in its horizon system, the range and its rate, the light time of the sight asked for.
    """

    @property
    def epoch(self) -> lunorbit._lunorbit.Epoch:
        """The station's epoch."""

    @property
    def azimuth(self) -> float:
        """From north towards east, in [0, 2 pi) [rad]."""

    @property
    def elevation(self) -> float:
        """Above the horizontal plane [rad]."""

    @property
    def range(self) -> float:
        """[km]"""

    @property
    def range_rate(self) -> float:
        """Positive while the spacecraft recedes [km/s]."""

    @property
    def light_time(self) -> float:
        """[s]; 0 for a geometric sight."""

    def __repr__(self) -> str: ...

class Pass:
    """
    A pass of the spacecraft over a station: from where it rises above the station's mask (`aos`) to where it sets below it (`los`), with the highest elevation and the least range between them.
    """

    @property
    def aos(self) -> PassPoint | None:
        """The rise above the mask; None where the orbit starts inside the pass."""

    @property
    def los(self) -> PassPoint | None:
        """The set below the mask; None where the orbit ends inside the pass."""

    @property
    def start(self) -> PassPoint:
        """The first instant in view: the AOS, or the orbit's start."""

    @property
    def end(self) -> PassPoint:
        """The last: the LOS, or the orbit's end."""

    @property
    def highest(self) -> PassPoint:
        """Where the elevation is the highest."""

    @property
    def closest(self) -> PassPoint:
        """Where the range is the least."""

    @property
    def duration(self) -> float:
        """From start to end [s]."""

    @property
    def cut_start(self) -> bool:
        """Whether the orbit starts inside the pass."""

    @property
    def cut_end(self) -> bool:
        """Whether the orbit ends inside the pass."""

    def __repr__(self) -> str: ...

class _OrbitStates:
    """An orbit read at any epoch it covers."""

class _Orbit:
    """An orbit in a universe, as the products read it."""

@overload
def _orbit(oem: Oem, universe: lunorbit._lunorbit.universe.Universe) -> _Orbit:
    """An orbit ephemeris message's, interpolated as it says."""

@overload
def _orbit(states: _OrbitStates, universe: lunorbit._lunorbit.universe.Universe, stretches: Sequence[tuple[lunorbit._lunorbit.Epoch | str, lunorbit._lunorbit.Epoch | str]]) -> _Orbit:
    """
    An orbit's own states, over its stretches between its impulses, in time order.
    """

def _passes(orbit: _Orbit, universe: lunorbit._lunorbit.universe.Universe, station: str, *, start: lunorbit._lunorbit.Epoch | str | None = ..., end: lunorbit._lunorbit.Epoch | str | None = ..., step: float = ..., light_time: str = ...) -> list[Pass]:
    """
    A station's passes over an orbit, in time order: see lunorbit.products.passes.
    """

def _pointing(orbit: _Orbit, universe: lunorbit._lunorbit.universe.Universe, station: str, epochs: Sequence[lunorbit._lunorbit.Epoch | str], *, light_time: str = ...) -> Annotated[NDArray[numpy.float64], dict(shape=(None, 5), order='C')]:
    """
    What a station sees of an orbit at epochs: a row an epoch of azimuth, elevation [rad], range [km], range rate [km/s] and light time [s]; see lunorbit.products.pointing.
    """

def _itrf_states(oem: Oem, universe: lunorbit._lunorbit.universe.Universe, epochs: Sequence[lunorbit._lunorbit.Epoch | str] | None = ...) -> tuple[list[lunorbit._lunorbit.Epoch], Annotated[NDArray[numpy.float64], dict(shape=(None, 6), order='C')]]:
    """
    An orbit ephemeris message's orbit in ITRF, at its own time tags or at `epochs`: the epochs and the states, a row each [km, km/s]; see lunorbit.od.fixes_of.
    """

def passes_schema() -> str:
    """The JSON Schema of passes files."""

def passes_result_schema() -> str:
    """The JSON Schema of passes documents."""

def _run_passes_reporting(path: str | os.PathLike, directory: str | os.PathLike | None = ...) -> object:
    """
    run_passes for the command line: {'document', 'directory'}, or for a failed run {'stage', 'text', 'error_document'} (the error document's path, None if it could not be written).
    """

def run_passes(path: str | os.PathLike, *, directory: str | os.PathLike | None = ...) -> object:
    """
    Runs a passes file: each station's passes over the orbit (an ephemeris, or a run's prediction continued for up to seven days and written as an OEM), with light time if asked, and the pointing table; the passes document as a dictionary. Products go to the file's products directory or `directory`; a failure raises lunorbit.Error and leaves error.json there.
    """

def read_passes_result(path: str | os.PathLike) -> object:
    """A passes document (JSON) as a dictionary, validated."""

class Tle:
    """
    A two-line element set: SGP4's mean elements at an epoch with the object's identifiers, the fields in the units its lines write them in (degrees, revolutions a day, B* in 1/Earth radii). `read` gives one from its lines, `write` the lines; `state` is SGP4's orbit from it.
    """

    def __init__(self) -> None: ...

    @property
    def name(self) -> str:
        """The title line; '': none."""

    @name.setter
    def name(self, arg: str, /) -> None: ...

    @property
    def catalog(self) -> int:
        """The catalogue number, 0 to 339 999 (Alpha-5 above 99 999)."""

    @catalog.setter
    def catalog(self, arg: int, /) -> None: ...

    @property
    def classification(self) -> str:
        """One character: U, C or S."""

    @classification.setter
    def classification(self, arg: str, /) -> None: ...

    @property
    def international_designator(self) -> str:
        """YYNNNPPP as the line has it, up to 8 characters; '': blanks."""

    @international_designator.setter
    def international_designator(self, arg: str, /) -> None: ...

    @property
    def epoch_year(self) -> int:
        """The epoch's year, four digits."""

    @epoch_year.setter
    def epoch_year(self, arg: int, /) -> None: ...

    @property
    def epoch_day(self) -> float:
        """
        The epoch's day of the year and its fraction, 1.0 at 0 h UTC of 1 January.
        """

    @epoch_day.setter
    def epoch_day(self, arg: float, /) -> None: ...

    @property
    def mean_motion_dot(self) -> float:
        """n_dot / 2 [rev/day^2]; SGP4 does not read it."""

    @mean_motion_dot.setter
    def mean_motion_dot(self, arg: float, /) -> None: ...

    @property
    def mean_motion_ddot(self) -> float:
        """n_ddot / 6 [rev/day^3]; SGP4 does not read it."""

    @mean_motion_ddot.setter
    def mean_motion_ddot(self, arg: float, /) -> None: ...

    @property
    def bstar(self) -> float:
        """The drag term B* [1/Earth radii]."""

    @bstar.setter
    def bstar(self, arg: float, /) -> None: ...

    @property
    def ephemeris_type(self) -> int: ...

    @ephemeris_type.setter
    def ephemeris_type(self, arg: int, /) -> None: ...

    @property
    def element_set(self) -> int:
        """The element set's number, 0 to 9999."""

    @element_set.setter
    def element_set(self, arg: int, /) -> None: ...

    @property
    def inclination(self) -> float:
        """[deg]"""

    @inclination.setter
    def inclination(self, arg: float, /) -> None: ...

    @property
    def node(self) -> float:
        """The right ascension of the ascending node [deg]."""

    @node.setter
    def node(self, arg: float, /) -> None: ...

    @property
    def eccentricity(self) -> float: ...

    @eccentricity.setter
    def eccentricity(self, arg: float, /) -> None: ...

    @property
    def argument_of_perigee(self) -> float:
        """[deg]"""

    @argument_of_perigee.setter
    def argument_of_perigee(self, arg: float, /) -> None: ...

    @property
    def mean_anomaly(self) -> float:
        """[deg]"""

    @mean_anomaly.setter
    def mean_anomaly(self, arg: float, /) -> None: ...

    @property
    def mean_motion(self) -> float:
        """Kozai's mean motion [rev/day]."""

    @mean_motion.setter
    def mean_motion(self, arg: float, /) -> None: ...

    @property
    def revolution(self) -> int:
        """The revolution number at the epoch, 0 to 99 999."""

    @revolution.setter
    def revolution(self, arg: int, /) -> None: ...

    @staticmethod
    def read(text: str) -> Tle:
        """
        A TLE from its text: two lines, or a title line (the name) and two; an error names the field at fault.
        """

    def write(self) -> str:
        """
        Its text: the name's line where it has one, then the two lines with their checksums, the fields as the format's columns round them; `Tle.read` reads it back.
        """

    @property
    def lines(self) -> tuple[str, str]:
        """The two lines, without the title."""

    @property
    def epoch(self) -> lunorbit._lunorbit.Epoch:
        """The epoch of the elements, an Epoch in UTC."""

    @overload
    def state(self, epoch: lunorbit._lunorbit.Epoch | str, *, frame: str = ..., universe: lunorbit._lunorbit.universe.Universe | None = ...) -> Annotated[numpy.typing.NDArray[numpy.float64], dict(shape=(6), order='C')]:
        """
        SGP4's state at an epoch, [x, y, z, vx, vy, vz] in km and km/s about the Earth: along TEME, SGP4's own axes, or with `universe` (its Earth orientation) in 'ITRF' (the velocity relative to it) or 'GCRF'. A list or a grid of epochs gives a row an epoch. Near-Earth orbits alone (a period under 225 minutes).
        """

    @overload
    def state(self, epoch: Sequence[lunorbit._lunorbit.Epoch | str], *, frame: str = ..., universe: lunorbit._lunorbit.universe.Universe | None = ...) -> Annotated[NDArray[numpy.float64], dict(shape=(None, 6), order='C')]: ...

    def __eq__(self, other: Tle) -> bool:
        """The same name and the same two lines."""

    def __repr__(self) -> str: ...

class TleFit:
    """
    SGP4's elements fitted to an orbit: the TLE, the span fitted, and the TLE's position errors against the orbit over it.
    """

    @property
    def tle(self) -> Tle:
        """
        The TLE, its elements as fitted; its lines round them to the format's columns.
        """

    @property
    def epoch(self) -> lunorbit._lunorbit.Epoch:
        """The TLE's epoch."""

    @property
    def start(self) -> lunorbit._lunorbit.Epoch:
        """The span's start."""

    @property
    def end(self) -> lunorbit._lunorbit.Epoch:
        """The span's end."""

    @property
    def samples(self) -> int:
        """The orbit's positions fitted."""

    @property
    def cut(self) -> bool:
        """
        Whether the span stops at a break of the orbit's segments (a burn), which SGP4 cannot follow.
        """

    @property
    def converged(self) -> bool: ...

    @property
    def iterations(self) -> int: ...

    @property
    def rms(self) -> float:
        """The RMS of the position errors of the TLE as its lines write it [km]."""

    @property
    def rms_rtn(self) -> Annotated[numpy.typing.NDArray[numpy.float64], dict(shape=(3), order='C')]:
        """
        The same along the orbit's radial, along-track and cross-track directions [km].
        """

    @property
    def largest(self) -> float:
        """The largest position error of the TLE as written [km]."""

    @property
    def at_end(self) -> float:
        """Its position error at the span's end [km]."""

    @property
    def fitted_rms(self) -> float:
        """
        The RMS of the position errors of the elements before the lines round them [km].
        """

    @property
    def fitted_largest(self) -> float:
        """Their largest position error [km]."""

    def __repr__(self) -> str: ...

def _fit_tle(orbit: _Orbit, *, epoch: lunorbit._lunorbit.Epoch | str | None = ..., start: lunorbit._lunorbit.Epoch | str | None = ..., end: lunorbit._lunorbit.Epoch | str | None = ..., step: float = ..., estimate_bstar: bool = ..., bstar: float = ..., max_iterations: int = ..., name: str = ..., catalog: int = ..., classification: str = ..., international_designator: str = ..., element_set: int = ..., revolution: int = ...) -> TleFit:
    """SGP4's elements fitted to an orbit: see lunorbit.products.fit_tle."""

def tle_schema() -> str:
    """The JSON Schema of TLE descriptions."""

def tle_result_schema() -> str:
    """The JSON Schema of TLE documents."""

def _run_tle_reporting(path: str | os.PathLike, directory: str | os.PathLike | None = ...) -> object:
    """
    run_tle for the command line: {'document', 'directory'}, or for a failed run {'stage', 'text', 'error_document'}.
    """

def run_tle(path: str | os.PathLike, *, directory: str | os.PathLike | None = ...) -> object:
    """
    Runs a TLE description: SGP4's elements fitted to the orbit (an ephemeris, or a run's prediction continued, two days when not said), written as a TLE and an OMM; the document (the orbit, the elements, the fit's errors, the TLE's lines) as a dictionary. A failure raises lunorbit.Error and leaves error.json in the products' directory.
    """

def read_tle_result(path: str | os.PathLike) -> object:
    """A TLE document (JSON) as a dictionary, validated."""

def events_schema() -> str:
    """The JSON Schema of events files."""

def events_result_schema() -> str:
    """The JSON Schema of events documents."""

def _run_events_reporting(path: str | os.PathLike, directory: str | os.PathLike | None = ...) -> object:
    """
    run_events for the command line: {'document', 'directory'}, or for a failed run {'stage', 'text', 'error_document'} (the error document's path, None if it could not be written).
    """

def run_events(path: str | os.PathLike, *, directory: str | os.PathLike | None = ...) -> object:
    """
    Runs an events file: the eclipses, the node crossings with the beta angle and the orbits of an orbit (an ephemeris, or a run's prediction continued for up to seven days and written as an OEM), and the ground track's table if asked; the events document as a dictionary. Products go to the file's products directory or `directory`; a failure raises lunorbit.Error and leaves error.json there.
    """

def read_events_result(path: str | os.PathLike) -> object:
    """An events document (JSON) as a dictionary, validated."""

def ephemeris_schema() -> str:
    """The JSON Schema of ephemeris conversion files."""

def ephemeris_result_schema() -> str:
    """The JSON Schema of ephemeris conversion documents."""

def _run_ephemeris_reporting(path: str | os.PathLike, directory: str | os.PathLike | None = ...) -> object:
    """
    run_ephemeris for the command line: {'document', 'directory'}, or for a failed run {'stage', 'text', 'error_document'} (the error document's path, None if it could not be written).
    """

def run_ephemeris(path: str | os.PathLike, *, directory: str | os.PathLike | None = ...) -> object:
    """
    Runs an ephemeris conversion file: an OEM written again in GCRF or the Earth-fixed frame, at another step, inside a window, with or without its covariances, and a state of it at an epoch as a CCSDS OPM with its osculating Keplerian elements; the document as a dictionary. Products go to the file's products directory or `directory`; a failure raises lunorbit.Error and leaves error.json there.
    """

def read_ephemeris_result(path: str | os.PathLike) -> object:
    """An ephemeris conversion document (JSON) as a dictionary, validated."""
