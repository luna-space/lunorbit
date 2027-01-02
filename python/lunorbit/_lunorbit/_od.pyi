"""The native part of lunorbit.od: see that module."""

from collections.abc import Mapping, Sequence
import os
import pathlib
from typing import Annotated, overload

import numpy
import numpy.typing
from numpy.typing import NDArray

import lunorbit._lunorbit
import lunorbit._lunorbit._orbits
import lunorbit._lunorbit._products
import lunorbit._lunorbit.model
import lunorbit._lunorbit.universe


class Prediction:
    """
    The predicted orbit and its covariance: what OdResult.predict gives. It holds the result it continues.
    """

    @property
    def arc_start(self) -> lunorbit._lunorbit.Epoch:
        """The OD arc's start."""

    @property
    def start(self) -> lunorbit._lunorbit.Epoch:
        """Where the prediction starts."""

    @property
    def end(self) -> lunorbit._lunorbit.Epoch:
        """Where it ends."""

    @property
    def columns(self) -> list[str]:
        """The OD's columns of q, then 'consider:<name>' per consider parameter."""

    @property
    def parameters(self) -> dict[str, float]:
        """The prediction's parameter values by name."""

    @overload
    def state(self, epoch: lunorbit._lunorbit.Epoch | str) -> Annotated[numpy.typing.NDArray[numpy.float64], dict(shape=(6), order='C')]:
        """
        The state at an epoch in [arc_start, end], about the dynamics' centre in ICRF [km, km/s]; a list or a grid of epochs gives a row an epoch.
        """

    @overload
    def state(self, epoch: Sequence[lunorbit._lunorbit.Epoch | str]) -> Annotated[NDArray[numpy.float64], dict(shape=(None, 6), order='C')]: ...

    @overload
    def covariance(self, epoch: lunorbit._lunorbit.Epoch | str) -> Annotated[NDArray[numpy.float64], dict(shape=(6, 6), order='C')]:
        """
        The state's 6 x 6 covariance at an epoch (ICRF); a list or a grid of epochs gives n x 6 x 6.
        """

    @overload
    def covariance(self, epoch: Sequence[lunorbit._lunorbit.Epoch | str]) -> Annotated[NDArray[numpy.float64], dict(shape=(None, 6, 6))]: ...

    def oem(self, start: lunorbit._lunorbit.Epoch | str, stop: lunorbit._lunorbit.Epoch | str, *, object_name: str, originator: str, step: float = ..., covariance_every: int = ..., time_system: str = ..., frame: str = ..., itrf_name: str = ..., covariance_frame: str = ..., object_id: str = ..., creation_date: str | None = ..., version: str = ..., interpolation_degree: int = ..., comments: Sequence[str] = ...) -> lunorbit._lunorbit._products.Oem:
        """
        The prediction over [start, stop] as an OEM of one segment: time tags every `step` seconds (a whole number) of `time_system` (UTC, TAI, TT, GPS or TDB), states in GCRF or ITRF (REF_FRAME `itrf_name`), a covariance at every `covariance_every`-th tag in RTN or REF_FRAME, LAGRANGE interpolation of the degree (0: none); creation_date (UTC, text) defaults to now.
        """

    def __repr__(self) -> str: ...

class LaserLight:
    """
    A laser's light and the air it goes into, as the station measures it: what the air's delay of a 'laser_range' is computed from.
    """

    def __init__(self, *, wavelength: float, pressure: float, temperature: float, humidity: float) -> None:
        """
        `wavelength` [um] (0.532 a green laser's), `pressure` [hPa], `temperature` [K] and relative `humidity` [%] at the station.
        """

    @property
    def wavelength(self) -> float:
        """[um]"""

    @wavelength.setter
    def wavelength(self, arg: float, /) -> None: ...

    @property
    def pressure(self) -> float:
        """[hPa]"""

    @pressure.setter
    def pressure(self, arg: float, /) -> None: ...

    @property
    def temperature(self) -> float:
        """[K]"""

    @temperature.setter
    def temperature(self, arg: float, /) -> None: ...

    @property
    def humidity(self) -> float:
        """Relative [%]."""

    @humidity.setter
    def humidity(self, arg: float, /) -> None: ...

    def __repr__(self) -> str: ...

    def __copy__(self) -> LaserLight: ...

    def __deepcopy__(self, memo: object) -> LaserLight: ...

class Tracking:
    """
    Measurements of a spacecraft by ground stations, each at the epoch its signal was received: 'range' (two-way: half the way up and down) and 'range_one_way' (the way down) [km]; 'range_rate', the mean rate of the two-way range over the `count` seconds that end at the epoch, or the instant's with a count of 0 [km/s]; 'azimuth' (from north towards east) and 'elevation' [rad]; 'laser_range', a two-way range by light [km]. The stations are a universe's, by name. `a + b` joins two.
    """

    def __init__(self, epochs: Sequence[lunorbit._lunorbit.Epoch | str], station: str | Sequence[str], kind: str | Sequence[str], values: float | Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')] | Sequence[float], sigma: float | Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')] | Sequence[float], *, count: float | Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')] | Sequence[float] = ..., uplink: str | Sequence[str] | None = ..., light: LaserLight | Sequence[LaserLight | None] | None = ...) -> None:
        """
        One measurement an epoch. `station`, `kind`, `sigma` (the standard deviation, in the value's unit) and `count` are one for all, or one an epoch; `uplink` names the station that sent the signal up where it is not the one that received it; `light` (LaserLight) is the laser ranges' light and weather, which the air's delay needs.
        """

    @staticmethod
    def load(path: str | os.PathLike, *, sigma: Mapping[str, float], two_way: str | None = ..., delays: str | None = ..., turnaround: float | None = ..., stations: Mapping[str, str] = ..., spacecraft: str | None = ..., skip: Sequence[str] = ...) -> Tracking:
        """
        The tracking of a CCSDS Tracking Data Message (KVN, versions 1.0 and 2.0): its ranges, range rates, azimuths and elevations, and range rates from received frequencies with a constant uplink's. `sigma`: the standard deviations by kind, which a message does not have. What the standard leaves to an agreement with the station is asked for where the message needs it: `two_way`, whether two-way ranges and range rates are the 'whole' way's or 'half' of it; `delays`, whether the equipment's delays the message names are still 'included' in the measurements (they are taken off) or 'removed'; `turnaround`, the transponder's ratio. `stations`: the universe's names of the message's stations, {'DSS-25': 'goldstone'}, where they differ; `spacecraft`: the one to take of several; `skip`: keywords of the data to leave out, and DEGRADED for the segments so marked.
        """

    @staticmethod
    def read(text: str, *, sigma: Mapping[str, float], two_way: str | None = ..., delays: str | None = ..., turnaround: float | None = ..., stations: Mapping[str, str] = ..., spacecraft: str | None = ..., skip: Sequence[str] = ...) -> Tracking:
        """As load, from the message's text."""

    def write(self, *, spacecraft: str, originator: str, two_way: str | None = ..., stations: Mapping[str, str] = ..., creation_date: str | None = ..., epoch_digits: int = ...) -> str:
        """
        The tracking as the text of a CCSDS Tracking Data Message (KVN, version 2.0), which `read` takes back: ranges [km], range rates [km/s], azimuths and elevations [deg], tagged in UTC at their reception with `epoch_digits` decimals of a second. `spacecraft` is the participant's name, by custom its international designator. With two-way ranges or range rates, `two_way` says which values the reader is to have, 'whole' (the way up and down) or 'half' of it: the standard leaves it to an agreement. `stations`: the message's names of one's own, {'goldstone': 'DSS-25'}, where they differ; `creation_date` (UTC, text) defaults to now. A message has no standard deviations, and no place for a laser's light: laser ranges are refused.
        """

    def save(self, path: str | os.PathLike, *, spacecraft: str, originator: str, two_way: str | None = ..., stations: Mapping[str, str] = ..., creation_date: str | None = ..., epoch_digits: int = ...) -> None:
        """The message written as a file, which `load` takes back: see write."""

    def __len__(self) -> int: ...

    def __add__(self, arg: Tracking, /) -> Tracking: ...

    @property
    def epochs(self) -> list[lunorbit._lunorbit.Epoch]:
        """The epochs of reception, in UTC."""

    @property
    def stations(self) -> list[str]:
        """The stations' names, each once."""

    @property
    def station(self) -> list[str]:
        """The receiving station of each measurement."""

    @property
    def kind(self) -> list[str]:
        """What each measures."""

    @property
    def values(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')]:
        """[km, km/s or rad]"""

    @property
    def sigma(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')]:
        """The standard deviations, in the values' units."""

    @property
    def count(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')]:
        """The range rates' counts [s]; 0 for the other kinds."""

    @property
    def uplink(self) -> list[str]:
        """
        The station that sent each two-way signal up; the receiving one where no other was named.
        """

    def within(self, start: lunorbit._lunorbit.Epoch | str, end: lunorbit._lunorbit.Epoch | str | float, *, margin: float = ...) -> Tracking:
        """
        The measurements an arc from `start` to `end` (an epoch, or a duration from the start) holds: received by its end, their signal at the spacecraft after its start. `margin` [s] is left for the signal's way from the spacecraft: 2 hold to 600 000 km, and 34 to 10 million km.
        """

    def of(self, *, station: str | None = ..., kind: str | None = ...) -> Tracking:
        """The measurements of a station, of a kind, or of both."""

    def __repr__(self) -> str: ...

    @staticmethod
    def load_crd(path: str | os.PathLike, *, sigma: float, stations: Mapping[str, str] = ..., satellite: str | None = ..., centre_of_mass: float = ...) -> Tracking:
        """
        The laser ranges ('laser_range') of a Consolidated Laser Ranging Data file (CRD, versions 1 and 2), one a normal point, at their reception, with their light and the weather of their pass. `sigma`: their standard deviation [km], the models' share in it. `stations`: the universe's names of the stations taken, by pad number, {'7090': 'yarragadee'}; without it all are, named by their numbers. `satellite`: the one to take of several. `centre_of_mass` [km], added: how far the satellite's centre of mass is beyond what its reflectors answer from. Sessions that their station marks as suspect are left out, one sent again counts once.
        """

    @staticmethod
    def read_crd(text: str, *, sigma: float, stations: Mapping[str, str] = ..., satellite: str | None = ..., centre_of_mass: float = ...) -> Tracking:
        """As load_crd, from the file's text."""

    @property
    def light(self) -> list[LaserLight | None]:
        """The laser ranges' light and weather; None for the other kinds."""

    def __copy__(self) -> Tracking: ...

    def __deepcopy__(self, memo: object) -> Tracking: ...

class Bias:
    """
    A constant offset of a station's measurements of one kind, in the kind's unit: estimated from `value` with the a priori standard deviation `sigma` (0: none), or with estimated=False applied as given.
    """

    def __init__(self, station: str, kind: str, value: float = ..., *, sigma: float = ..., estimated: bool = ...) -> None: ...

    @property
    def station(self) -> str: ...

    @station.setter
    def station(self, arg: str, /) -> None: ...

    @property
    def kind(self) -> str: ...

    @kind.setter
    def kind(self, arg: str, /) -> None: ...

    @property
    def value(self) -> float: ...

    @value.setter
    def value(self, arg: float, /) -> None: ...

    @property
    def sigma(self) -> float: ...

    @sigma.setter
    def sigma(self, arg: float, /) -> None: ...

    @property
    def estimated(self) -> bool: ...

    @estimated.setter
    def estimated(self, arg: bool, /) -> None: ...

    def __repr__(self) -> str: ...

    def __copy__(self) -> Bias: ...

    def __deepcopy__(self, memo: object) -> Bias: ...

class BiasResult:
    """A bias of the tracking, as estimated or as applied."""

    @property
    def value(self) -> float:
        """[km, km/s or rad]"""

    @property
    def sigma(self) -> float:
        """Formal; 0 when applied as given."""

    @property
    def estimated(self) -> bool: ...

    def __repr__(self) -> str: ...

class TrackingStatistics:
    """
    The residuals of a station's measurements of a kind, those edited left out of the mean and the RMS.
    """

    @property
    def measurements(self) -> int: ...

    @property
    def edited(self) -> int: ...

    @property
    def mean(self) -> float:
        """[km, km/s or rad]"""

    @property
    def rms(self) -> float:
        """[km, km/s or rad]"""

    @property
    def normalised(self) -> float:
        """The RMS of the residuals over their sigmas."""

    def __repr__(self) -> str: ...

class TrackingFit:
    """
    What an estimate leaves of its tracking, a row a measurement in the order given.
    """

    @property
    def tracking(self) -> Tracking:
        """The measurements."""

    @property
    def residuals(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')]:
        """Observed minus computed, the biases taken off [km, km/s or rad]."""

    @property
    def elevations(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')]:
        """Where the station saw the estimated orbit [rad]."""

    @property
    def used(self) -> Annotated[NDArray[numpy.bool_], dict(shape=(None,), order='C')]:
        """False when edited."""

    @property
    def statistics(self) -> dict[str, TrackingStatistics]:
        """By station and kind: 'kiruna.range'."""

    @property
    def thresholds(self) -> dict[str, float]:
        """
        By kind, the normalised residual beyond which a measurement is edited; inf without editing.
        """

    def __repr__(self) -> str: ...

@overload
def _orbit_states(orbit: OdResult, universe: lunorbit._lunorbit.universe.Universe, seen: bool = ...) -> lunorbit._lunorbit._products._OrbitStates:
    """
    An estimate's; `seen`: in the coordinates of the Earth's stations, where it is about another body.
    """

@overload
def _orbit_states(orbit: Prediction, universe: lunorbit._lunorbit.universe.Universe, seen: bool = ...) -> lunorbit._lunorbit._products._OrbitStates:
    """A prediction's."""

@overload
def _orbit_states(orbit: lunorbit._lunorbit._products.Oem, universe: lunorbit._lunorbit.universe.Universe) -> lunorbit._lunorbit._products._OrbitStates:
    """An ephemeris message's."""

def _simulate_tracking(orbit: lunorbit._lunorbit._products._OrbitStates, universe: lunorbit._lunorbit.universe.Universe, stations: Sequence[str], epochs: Sequence[lunorbit._lunorbit.Epoch | str], *, sigma: Mapping[str, float], count: float, biases: Sequence[Bias], troposphere: bool, station_tides: bool, light: LaserLight | None, hidden_by: Sequence[str] | None, seed: int) -> Tracking:
    """
    What the stations measure of an orbit: see lunorbit.od.simulate_tracking.
    """

class Sp3Satellite:
    """The records of one satellite of an SP3 file."""

    @property
    def id(self) -> str: ...

    @property
    def epochs(self) -> list[lunorbit._lunorbit.Epoch]:
        """GPS epochs."""

    @property
    def positions(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None, 3), order='C')]:
        """Positions [km], one row per epoch."""

    @property
    def velocities(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None, 3), order='C')] | None:
        """
        Velocities [km/s], one row per epoch; None unless every record has one.
        """

    def fixes(self, sigma_r: float, sigma_v: float = ...) -> FixSet:
        """
        The records as fixes in ITRF (the file's frame taken as ITRF), with standard deviations [km, km/s].
        """

    def __repr__(self) -> str: ...

class Sp3File:
    """An SP3-c or SP3-d file: header fields and satellites."""

    @staticmethod
    def load(path: str | os.PathLike) -> Sp3File:
        """An SP3-c or SP3-d file read (positions, velocities, GPS epochs)."""

    @property
    def version(self) -> str:
        """'c' or 'd'."""

    @property
    def velocities(self) -> bool: ...

    @property
    def time_system(self) -> str:
        """Of the epochs in the file; the epochs here are GPS."""

    @property
    def frame(self) -> str: ...

    @property
    def orbit_type(self) -> str: ...

    @property
    def agency(self) -> str: ...

    @property
    def satellites(self) -> list[Sp3Satellite]: ...

    def satellite(self, id: str) -> Sp3Satellite: ...

    def __repr__(self) -> str: ...

class FixSet:
    """
    The fixes of one receiver: GPS epochs, ITRF positions [km] and optionally velocities [km/s], one row per epoch, with standard deviations per axis.
    """

    def __init__(self, epochs: Sequence[lunorbit._lunorbit.Epoch | str], positions: Annotated[NDArray[numpy.float64], dict(shape=(None, 3), order='C')], velocities: Annotated[NDArray[numpy.float64], dict(shape=(None, 3), order='C')] | None = ..., *, sigma_r: float = ..., sigma_v: float = ...) -> None: ...

    @property
    def epochs(self) -> list[lunorbit._lunorbit.Epoch]: ...

    @property
    def positions(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None, 3), order='C')]: ...

    @property
    def velocities(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None, 3), order='C')] | None: ...

    @property
    def sigma_r(self) -> float:
        """Position standard deviation per axis [km]."""

    @sigma_r.setter
    def sigma_r(self, arg: float, /) -> None: ...

    @property
    def sigma_v(self) -> float:
        """Velocity standard deviation per axis [km/s]."""

    @sigma_v.setter
    def sigma_v(self, arg: float, /) -> None: ...

    def __len__(self) -> int: ...

    def seconds(self, reference: lunorbit._lunorbit.Epoch | str) -> Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')]:
        """The epochs as seconds after a GPS epoch."""

    def within(self, start: lunorbit._lunorbit.Epoch | str, end: lunorbit._lunorbit.Epoch | str) -> FixSet:
        """The fixes whose epochs lie in [start, end]."""

    @staticmethod
    def load(path: str | os.PathLike, *, sigma_r: float = ..., sigma_v: float = ...) -> FixSet:
        """
        Fixes from a fixes file (comments, a header with epoch, x, y, z and optionally vx, vy, vz; epochs in GPS, UTC, TAI or TT; ITRF, km and km/s), with the given sigmas.
        """

    def save(self, path: str | os.PathLike) -> None:
        """The fixes written as a fixes file, which load reads back."""

    def __repr__(self) -> str: ...

@overload
def simulate_fixes(universe: lunorbit._lunorbit.universe.Universe, orbit: lunorbit._lunorbit._orbits.KeplerianOrbit | lunorbit._lunorbit._orbits.CartesianOrbit | lunorbit._lunorbit._orbits.AsymptoteOrbit, epoch: lunorbit._lunorbit.Epoch | str, epochs: Sequence[lunorbit._lunorbit.Epoch | str], *, dynamics: str | None = ..., spacecraft: str | None = ..., mass: float | None = ..., sigma_r: float = ..., sigma_v: float = ..., velocities: bool = ..., outlier_fraction: float = ..., outlier_size: float = ..., antenna: Sequence[float] | Annotated[numpy.typing.NDArray[numpy.float64], dict(shape=(3), order='C')] | None = ..., seed: int = ...) -> FixSet:
    """
    Navigation fixes in ITRF at `epochs` (a list or a grid, not before `epoch`) of an orbit flown from `epoch` in one of the universe's dynamics: `orbit` a Keplerian, Cartesian or asymptote orbit as propagate's; `dynamics` and `spacecraft` the universe's first where none is named; `mass` [kg] at `epoch`, needed where a term of the dynamics has one (drag, radiation pressure). The universe needs earth_orientation. Gaussian noise per axis (sigma_r [km], sigma_v [km/s]; no velocities with velocities=False) and optional outliers: a fraction of the fixes moved by outlier_size [km] in a random direction; `antenna`: the fixes' constant offset [km] in the orbit's RTN axes. Reproducible from the seed.
    """

@overload
def simulate_fixes(model: lunorbit._lunorbit.model.Model, epoch: lunorbit._lunorbit.Epoch | str, x0: Sequence[float] | Annotated[numpy.typing.NDArray[numpy.float64], dict(shape=(6), order='C')], epochs: Sequence[lunorbit._lunorbit.Epoch | str], *, sigma_r: float = ..., sigma_v: float = ..., velocities: bool = ..., outlier_fraction: float = ..., outlier_size: float = ..., antenna: Sequence[float] | Annotated[numpy.typing.NDArray[numpy.float64], dict(shape=(3), order='C')] | None = ..., seed: int = ...) -> FixSet:
    """
    In a built model (lunorbit.model; Universe.model gives a universe's): the fixes of the state x0 (ICRF) at `epoch` propagated on the model, which needs earth_orientation.
    """

@overload
def initial_state(universe: lunorbit._lunorbit.universe.Universe, fixes: FixSet, epoch: lunorbit._lunorbit.Epoch | str, *, dynamics: str | None = ..., spacecraft: str | None = ..., mass: float | None = ..., degree: int = ..., window: float = ..., refine: float = ...) -> Annotated[numpy.typing.NDArray[numpy.float64], dict(shape=(6), order='C')]:
    """
    The state at `epoch` about the dynamics' centre in ICRF [km, km/s] from the fixes: a polynomial of degree at most `degree` fitted to the fixes within `window` seconds of the epoch, then the state alone fitted in the dynamics to the fixes of the `refine` seconds after it (0: the polynomial's state). `dynamics`, `spacecraft` and `mass` as estimate's.
    """

@overload
def initial_state(model: lunorbit._lunorbit.model.Model, fixes: FixSet, epoch: lunorbit._lunorbit.Epoch | str, *, degree: int = ..., window: float = ..., refine: float = ...) -> Annotated[numpy.typing.NDArray[numpy.float64], dict(shape=(6), order='C')]:
    """In a built model (lunorbit.model)."""

def segment_boundaries(start: lunorbit._lunorbit.Epoch | str, end: lunorbit._lunorbit.Epoch | str, length: float) -> list[lunorbit._lunorbit.Epoch]:
    """
    An arc's segment boundaries every `length` seconds from `start`, strictly before `end` (estimate's `boundaries`; a last segment shorter than half the length joins the one before it).
    """

class Estimated:
    """
    A parameter of the dynamics to estimate: one value for the arc or one per segment, from `value` (default: nominal), with an a priori standard deviation `sigma` (0: none). With per_segment and a `step` [s], one value per step of that length from the arc's start, for the segments whose middle the step holds.
    """

    def __init__(self, name: str, *, per_segment: bool = ..., value: float | None = ..., sigma: float = ..., step: float = ...) -> None: ...

    @property
    def name(self) -> str: ...

    @name.setter
    def name(self, arg: str, /) -> None: ...

    @property
    def per_segment(self) -> bool: ...

    @per_segment.setter
    def per_segment(self, arg: bool, /) -> None: ...

    @property
    def value(self) -> float | None: ...

    @value.setter
    def value(self, arg: float | None, /) -> None: ...

    @property
    def sigma(self) -> float: ...

    @sigma.setter
    def sigma(self, arg: float, /) -> None: ...

    @property
    def step(self) -> float: ...

    @step.setter
    def step(self, arg: float, /) -> None: ...

    def __repr__(self) -> str: ...

class Manoeuvre:
    """
    An impulsive manoeuvre at a TDB epoch inside the arc: delta_v in the orbit's RTN axes [km/s], applied as given (estimated=False) or estimated from it as the initial and a priori value, with a priori sigmas (0: none). Its mass change: delta_mass [kg], negative, the propellant spent as reported, or specific_impulse [s], with which the rocket equation gives it from the burn's own delta_v; neither: the mass stays.
    """

    def __init__(self, epoch: lunorbit._lunorbit.Epoch | str, *, delta_v: Sequence[float] | Annotated[numpy.typing.NDArray[numpy.float64], dict(shape=(3), order='C')] | None = ..., sigma: Sequence[float] | Annotated[numpy.typing.NDArray[numpy.float64], dict(shape=(3), order='C')] | None = ..., estimated: bool = ..., delta_mass: float = ..., specific_impulse: float = ...) -> None: ...

    @property
    def epoch(self) -> lunorbit._lunorbit.Epoch: ...

    @property
    def delta_v(self) -> Annotated[numpy.typing.NDArray[numpy.float64], dict(shape=(3), order='C')]: ...

    @property
    def sigma(self) -> Annotated[numpy.typing.NDArray[numpy.float64], dict(shape=(3), order='C')]: ...

    @property
    def estimated(self) -> bool: ...

    @property
    def delta_mass(self) -> float:
        """kg, negative; 0: none."""

    @property
    def specific_impulse(self) -> float:
        """s; 0: none."""

    def __repr__(self) -> str: ...

class ManoeuvreResult:
    """A manoeuvre as estimated or applied."""

    @property
    def epoch(self) -> lunorbit._lunorbit.Epoch: ...

    @property
    def delta_v(self) -> Annotated[numpy.typing.NDArray[numpy.float64], dict(shape=(3), order='C')]:
        """RTN [km/s]."""

    @property
    def sigma(self) -> Annotated[numpy.typing.NDArray[numpy.float64], dict(shape=(3), order='C')]:
        """Formal, per component [km/s]; 0 when applied as given."""

    @property
    def significance(self) -> Annotated[numpy.typing.NDArray[numpy.float64], dict(shape=(3), order='C')]:
        """|delta_v| / sigma per component."""

    @property
    def estimated(self) -> bool: ...

    @property
    def delta_mass(self) -> float:
        """The mass change of the burn [kg]; 0 where the arc models none."""

    @property
    def mass(self) -> float:
        """The mass after the burn [kg]; 0 where the arc models no change."""

    def __repr__(self) -> str: ...

class SegmentStatistics:
    """The position residuals of the fixes used in one segment, in RTN [km]."""

    @property
    def start(self) -> lunorbit._lunorbit.Epoch: ...

    @property
    def end(self) -> lunorbit._lunorbit.Epoch: ...

    @property
    def fixes(self) -> int: ...

    @property
    def residual_rms_rtn(self) -> Annotated[numpy.typing.NDArray[numpy.float64], dict(shape=(3), order='C')]: ...

    @property
    def residual_mean_rtn(self) -> Annotated[numpy.typing.NDArray[numpy.float64], dict(shape=(3), order='C')]: ...

    def __repr__(self) -> str: ...

class Iteration:
    """One Gauss-Newton iteration."""

    @property
    def rms(self) -> float:
        """Weighted RMS of the measurements used at its linearisation point."""

    @property
    def edited(self) -> int:
        """Fixes and tracking measurements edited at its linearisation point."""

    @property
    def step(self) -> float:
        """Its largest step in formal standard deviations."""

    def __repr__(self) -> str: ...

class OdResult:
    """
    The result of estimate(): the estimate, its covariance and residuals, the fitted orbit, and its prediction (predict). It holds the model it was made in.
    """

    @property
    def columns(self) -> list[str]:
        """The names of the columns of q."""

    @property
    def q(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')]: ...

    @property
    def start(self) -> lunorbit._lunorbit.Epoch:
        """The arc's start."""

    @property
    def end(self) -> lunorbit._lunorbit.Epoch:
        """The arc's end."""

    @property
    def x0(self) -> Annotated[numpy.typing.NDArray[numpy.float64], dict(shape=(6), order='C')]:
        """
        The estimated state at the arc's start, about the dynamics' centre in ICRF [km, km/s].
        """

    @property
    def antenna(self) -> Annotated[numpy.typing.NDArray[numpy.float64], dict(shape=(3), order='C')]:
        """
        The fixes' offset in the orbit's RTN axes [km]: estimated, or the known one.
        """

    @property
    def parameters(self) -> dict[str, Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')]]:
        """
        Estimated parameters by name: one value, or one per segment, or one per step of its own.
        """

    @property
    def steps(self) -> dict[str, list[int]]:
        """
        For each parameter with steps of its own: the number of its value in each segment.
        """

    @property
    def covariance(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='F')]:
        """Formal covariance of q."""

    @property
    def sigma(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')]:
        """Formal standard deviations of q."""

    @property
    def correlations(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='F')]: ...

    @property
    def residuals(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None, 6), order='C')]:
        """
        Per fix, observed minus computed in ITRF [km, km/s]; velocities 0 when not fitted.
        """

    @property
    def residuals_rtn(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None, 3), order='C')]:
        """
        The position residuals in radial, along-track and cross-track axes of the estimated orbit [km].
        """

    @property
    def used(self) -> Annotated[NDArray[numpy.bool_], dict(shape=(None,), order='C')]:
        """Per fix: False when edited."""

    @property
    def tracking(self) -> TrackingFit | None:
        """
        What is left of the stations' tracking: its residuals, by measurement and by station and kind; None where the orbit was fitted to fixes alone.
        """

    @property
    def biases(self) -> dict[str, BiasResult]:
        """
        The tracking's biases by station and kind, 'kiruna.range': estimated, or as given.
        """

    @property
    def edited(self) -> int:
        """How many fixes and tracking measurements were edited."""

    @property
    def edit_threshold(self) -> float:
        """Of the normalised residual; inf without editing."""

    @property
    def rms(self) -> float:
        """Weighted RMS of the fitted components (1: as their sigma)."""

    @property
    def variance_factor(self) -> float: ...

    @property
    def measurements(self) -> int: ...

    @property
    def iterations(self) -> int: ...

    @property
    def converged(self) -> bool:
        """Whether the iteration converged; false: the last of max_iterations."""

    @property
    def history(self) -> list[Iteration]: ...

    @property
    def boundaries(self) -> list[lunorbit._lunorbit.Epoch]:
        """
        The segment boundaries as used (TDB), the manoeuvres' epochs merged in.
        """

    @property
    def manoeuvres(self) -> list[ManoeuvreResult]:
        """The manoeuvres."""

    @property
    def segments(self) -> list[SegmentStatistics]:
        """Per segment, the position residuals of the fixes used."""

    @overload
    def state(self, epoch: lunorbit._lunorbit.Epoch | str) -> Annotated[numpy.typing.NDArray[numpy.float64], dict(shape=(6), order='C')]:
        """
        The estimated orbit's state at an epoch of the arc, about the dynamics' centre in ICRF [km, km/s]; a list or a grid of epochs gives a row an epoch.
        """

    @overload
    def state(self, epoch: Sequence[lunorbit._lunorbit.Epoch | str]) -> Annotated[NDArray[numpy.float64], dict(shape=(None, 6), order='C')]: ...

    def predict(self, until: lunorbit._lunorbit.Epoch | str | float, *, start: lunorbit._lunorbit.Epoch | str | None = ..., values: Mapping[str, float] = ..., consider: Mapping[str, float] = ..., consider_relative: Mapping[str, float] = ..., mean_hours: float = ..., covariance_scale: float = ..., method: str = ..., step: float | None = ..., order: int = ..., rtol: float | None = ..., atol: float | None = ..., max_step: float | None = ...) -> Prediction:
        """
        The estimated orbit predicted from `start` (default: the arc's end) to `until`, an epoch or a duration from there (seconds, or a text with its unit: '6 h'), in the dynamics it was estimated in: parameters in `values` as given, the others from the estimate (one per segment: the mean over the segments of the last `mean_hours` before `start`) or nominal; `consider`: standard deviations of consider parameters by name, `consider_relative`: as shares of their predicted values; the estimate's covariance scaled by `covariance_scale` squared. method, step, order, rtol, atol and max_step as estimate's.
        """

    def __repr__(self) -> str: ...

@overload
def _impulse_epochs(orbit: OdResult) -> list[lunorbit._lunorbit.Epoch]:
    """The epochs of the orbit's impulses, in order."""

@overload
def _impulse_epochs(orbit: Prediction) -> list[lunorbit._lunorbit.Epoch]: ...

@overload
def estimate(universe: lunorbit._lunorbit.universe.Universe, start: lunorbit._lunorbit.Epoch | str, end: lunorbit._lunorbit.Epoch | str | float, measurements: FixSet | Tracking | Sequence[FixSet | Tracking], *, dynamics: str | None = ..., spacecraft: str | None = ..., mass: float | None = ..., biases: Sequence[Bias] = ..., troposphere: bool = ..., station_tides: bool = ..., x0: Sequence[float] | Annotated[numpy.typing.NDArray[numpy.float64], dict(shape=(6), order='C')] | None = ..., x0_sigma: Sequence[float] | Annotated[numpy.typing.NDArray[numpy.float64], dict(shape=(6), order='C')] | None = ..., x0_covariance: Annotated[NDArray[numpy.float64], dict(shape=(6, 6), order='F')] | None = ..., estimated: Sequence[Estimated | str] = ..., boundaries: Sequence[lunorbit._lunorbit.Epoch | str] = ..., manoeuvres: Sequence[Manoeuvre] = ..., segment_length: float | None = ..., use_velocities: bool = ..., edit: float = ..., max_iterations: int = ..., epsilon: float = ..., method: str = ..., step: float | None = ..., order: int = ..., rtol: float | None = ..., atol: float | None = ..., max_step: float | None = ..., antenna: Sequence[float] | Annotated[numpy.typing.NDArray[numpy.float64], dict(shape=(3), order='C')] | None = ..., estimate_antenna: str = ..., antenna_sigma: Sequence[float] | Annotated[numpy.typing.NDArray[numpy.float64], dict(shape=(3), order='C')] | None = ..., edit_iterations: int = ..., edit_cap: float = ...) -> OdResult:
    """
    Batch least-squares orbit determination over [start, end] in one of the universe's dynamics, `end` an epoch or a duration from `start` (seconds, or a text with its unit: '12 h'), from `measurements`: a receiver's fixes (FixSet), ground stations' tracking (Tracking), or a list of them. `dynamics` and `spacecraft` the universe's first where none is named, `mass` [kg] at `start`, needed where a term of the dynamics has one (drag, radiation pressure); the model is the one a flight of the universe flies in, and the universe needs earth_orientation. Estimated: x0, the state at `start` about the dynamics' centre in ICRF (default: from the fixes, initial_state; tracking alone needs it given), and the `estimated` parameters of the dynamics (names or Estimated; `mass` where a term has one), in segments split at `boundaries` or every `segment_length` seconds (x0_sigma: diagonal a priori sigmas, or x0_covariance: a full 6x6 a priori covariance); positions only unless use_velocities; fixes edited beyond `edit` times the median-scaled normalised residual (0: no editing), decided in the first `edit_iterations` linearisations after the first and then frozen, at most `edit_cap` of them; a tracking's by kind, decided again at the orbit found, up to three times, each with iterations of its own. From a first state far off tracking corrects the state alone until it is near, and a step that raises the residuals is halved. After max_iterations the last iterate is the result with `converged` false. method ('dop853' or 'stormer_cowell'), step, order, rtol and atol: the integrator. `antenna`: the fixes' offset from the centre of mass in the orbit's RTN axes [km], known; the letters of `estimate_antenna` ("RN": radial and cross-track) estimated from it, with `antenna_sigma` as a priori sigmas (the along-track component is barely observable: known, or with a sigma). `manoeuvres`: impulsive manoeuvres (Manoeuvre) at epochs inside the arc, applied as given or estimated. `biases`: the tracking's (Bias), by station and kind, applied as given or estimated. `troposphere`: the tracking is as the antennas measured it, the air's delay and bending in it, and both are modelled by the climate of each station's place and day; False: they were taken off it. `station_tides`: the stations move with the solid tide the Moon and the Sun raise, up to 0.4 m; the universe needs both and their ephemerides. The tracking is edited by kind, each with its own median.
    """

@overload
def estimate(model: lunorbit._lunorbit.model.Model, start: lunorbit._lunorbit.Epoch | str, end: lunorbit._lunorbit.Epoch | str | float, measurements: FixSet | Tracking | Sequence[FixSet | Tracking], *, x0: Sequence[float] | Annotated[numpy.typing.NDArray[numpy.float64], dict(shape=(6), order='C')] | None = ..., x0_sigma: Sequence[float] | Annotated[numpy.typing.NDArray[numpy.float64], dict(shape=(6), order='C')] | None = ..., x0_covariance: Annotated[NDArray[numpy.float64], dict(shape=(6, 6), order='F')] | None = ..., estimated: Sequence[Estimated | str] = ..., boundaries: Sequence[lunorbit._lunorbit.Epoch | str] = ..., manoeuvres: Sequence[Manoeuvre] = ..., segment_length: float | None = ..., use_velocities: bool = ..., edit: float = ..., max_iterations: int = ..., epsilon: float = ..., method: str = ..., step: float | None = ..., order: int = ..., rtol: float | None = ..., atol: float | None = ..., max_step: float | None = ..., antenna: Sequence[float] | Annotated[numpy.typing.NDArray[numpy.float64], dict(shape=(3), order='C')] | None = ..., estimate_antenna: str = ..., antenna_sigma: Sequence[float] | Annotated[numpy.typing.NDArray[numpy.float64], dict(shape=(3), order='C')] | None = ..., edit_iterations: int = ..., edit_cap: float = ...) -> OdResult:
    """
    In a built model (lunorbit.model): the estimated parameters are the model's.
    """

class State:
    """A state in ICRF: the position and the velocity."""

    def __init__(self, *, x: float | str = 0.0, y: float | str = 0.0, z: float | str = 0.0, vx: float | str = 0.0, vy: float | str = 0.0, vz: float | str = 0.0) -> None: ...

    @property
    def x(self) -> float:
        """Position, x. [km]"""

    @x.setter
    def x(self, arg: float | str, /) -> None: ...

    @property
    def y(self) -> float:
        """Position, y. [km]"""

    @y.setter
    def y(self, arg: float | str, /) -> None: ...

    @property
    def z(self) -> float:
        """Position, z. [km]"""

    @z.setter
    def z(self, arg: float | str, /) -> None: ...

    @property
    def vx(self) -> float:
        """Velocity, x. [km/s]"""

    @vx.setter
    def vx(self, arg: float | str, /) -> None: ...

    @property
    def vy(self) -> float:
        """Velocity, y. [km/s]"""

    @vy.setter
    def vy(self, arg: float | str, /) -> None: ...

    @property
    def vz(self) -> float:
        """Velocity, z. [km/s]"""

    @vz.setter
    def vz(self, arg: float | str, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: State, /) -> bool: ...

    def copy(self) -> State: ...

    def __copy__(self) -> State: ...

    def __deepcopy__(self, memo: object) -> State: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> State:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """The field table as data: this type's and every type it reaches."""

class RunArc:
    """The arc, in GPS time."""

    def __init__(self, *, start: object = ..., end: object = ...) -> None: ...

    @property
    def start(self) -> lunorbit._lunorbit.Epoch:
        """First epoch; t0 is its TDB epoch."""

    @start.setter
    def start(self, arg: lunorbit._lunorbit.Epoch | str, /) -> None: ...

    @property
    def end(self) -> lunorbit._lunorbit.Epoch:
        """Last epoch; t1 is its TDB epoch."""

    @end.setter
    def end(self, arg: lunorbit._lunorbit.Epoch | str, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: RunArc, /) -> bool: ...

    def copy(self) -> RunArc: ...

    def __copy__(self) -> RunArc: ...

    def __deepcopy__(self, memo: object) -> RunArc: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> RunArc:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """The field table as data: this type's and every type it reaches."""

class Segments:
    """
    The arc's segments: by a length from the start (a last segment shorter than half the length joins the one before it), or by boundaries.
    """

    def __init__(self, *, length: float | str = 0.0, boundaries: Sequence[object] = ..., min_fixes: int = 1) -> None: ...

    @property
    def length(self) -> float:
        """Segment length; 0: boundaries. [s]"""

    @length.setter
    def length(self, arg: float | str, /) -> None: ...

    @property
    def boundaries(self) -> list[lunorbit._lunorbit.Epoch]:
        """Interior boundaries, increasing, inside the arc (GPS)."""

    @boundaries.setter
    def boundaries(self, arg: Sequence[lunorbit._lunorbit.Epoch | str], /) -> None: ...

    @property
    def min_fixes(self) -> int:
        """
        Boundaries are removed, each segment merged into the one before it, until every segment has this many fixes.
        """

    @min_fixes.setter
    def min_fixes(self, arg: int, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: Segments, /) -> bool: ...

    def copy(self) -> Segments: ...

    def __copy__(self) -> Segments: ...

    def __deepcopy__(self, memo: object) -> Segments: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> Segments:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """The field table as data: this type's and every type it reaches."""

class Fixes:
    """The navigation fixes: files, sampling and weighting."""

    def __init__(self, *, files: lunorbit._lunorbit.universe.PathList | Sequence[str | os.PathLike] = ..., satellite: str = '', step: float | str = 0.0, sigma_r: float | str = 0.0, sigma_v: float | str = 0.0, use_velocities: bool = False) -> None: ...

    @property
    def files(self) -> lunorbit._lunorbit.universe.PathList:
        """
        SP3 files (with `satellite`) or fixes files, all of one kind, in time order; relative paths resolve against the directory of the run file.
        """

    @files.setter
    def files(self, arg: lunorbit._lunorbit.universe.PathList, /) -> None: ...

    @property
    def satellite(self) -> str:
        """The satellite's ID in the SP3 files, such as L47."""

    @satellite.setter
    def satellite(self, arg: str, /) -> None: ...

    @property
    def step(self) -> float:
        """
        Sampling: a fix is kept when its GPS seconds from 2000-01-01T00:00:00 GPS are a whole multiple of the step, to a millisecond; 0: every fix. [s]
        """

    @step.setter
    def step(self, arg: float | str, /) -> None: ...

    @property
    def sigma_r(self) -> float:
        """Standard deviation of the positions, per axis. [km]"""

    @sigma_r.setter
    def sigma_r(self, arg: float | str, /) -> None: ...

    @property
    def sigma_v(self) -> float:
        """
        Standard deviation of the velocities, per axis; needed with use_velocities. [km/s]
        """

    @sigma_v.setter
    def sigma_v(self, arg: float | str, /) -> None: ...

    @property
    def use_velocities(self) -> bool:
        """Fit the velocities as well as the positions."""

    @use_velocities.setter
    def use_velocities(self, arg: bool, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: Fixes, /) -> bool: ...

    def copy(self) -> Fixes: ...

    def __copy__(self) -> Fixes: ...

    def __deepcopy__(self, memo: object) -> Fixes: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> Fixes:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """The field table as data: this type's and every type it reaches."""

class Rtn:
    """Three lengths in the orbit's radial, along-track and cross-track axes."""

    def __init__(self, *, radial: float | str = 0.0, along_track: float | str = 0.0, cross_track: float | str = 0.0) -> None: ...

    @property
    def radial(self) -> float:
        """Radial. [km]"""

    @radial.setter
    def radial(self, arg: float | str, /) -> None: ...

    @property
    def along_track(self) -> float:
        """Along-track. [km]"""

    @along_track.setter
    def along_track(self, arg: float | str, /) -> None: ...

    @property
    def cross_track(self) -> float:
        """Cross-track. [km]"""

    @cross_track.setter
    def cross_track(self, arg: float | str, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: Rtn, /) -> bool: ...

    def copy(self) -> Rtn: ...

    def __copy__(self) -> Rtn: ...

    def __deepcopy__(self, memo: object) -> Rtn: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> Rtn:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """The field table as data: this type's and every type it reaches."""

class Antenna:
    """
    The fixes' offset from the centre of mass in the orbit's RTN axes: known, or estimated from these values as the initial and a priori values.
    """

    def __init__(self, *, radial: float | str = 0.0, along_track: float | str = 0.0, cross_track: float | str = 0.0, estimated: str = '', sigma: Rtn | dict | None = None) -> None: ...

    @property
    def radial(self) -> float:
        """Radial offset. [km]"""

    @radial.setter
    def radial(self, arg: float | str, /) -> None: ...

    @property
    def along_track(self) -> float:
        """Along-track offset (barely observable: known, or with a sigma). [km]"""

    @along_track.setter
    def along_track(self, arg: float | str, /) -> None: ...

    @property
    def cross_track(self) -> float:
        """Cross-track offset. [km]"""

    @cross_track.setter
    def cross_track(self, arg: float | str, /) -> None: ...

    @property
    def estimated(self) -> str:
        """The components estimated, as letters of RTN, such as RN."""

    @estimated.setter
    def estimated(self, arg: str, /) -> None: ...

    @property
    def sigma(self) -> Rtn | None:
        """A priori standard deviations of the estimated components; 0: none."""

    @sigma.setter
    def sigma(self, arg: Rtn | dict | None, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: Antenna, /) -> bool: ...

    def copy(self) -> Antenna: ...

    def __copy__(self) -> Antenna: ...

    def __deepcopy__(self, memo: object) -> Antenna: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> Antenna:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """The field table as data: this type's and every type it reaches."""

class Dop853:
    """DOP853 with relative and absolute tolerances and a largest step."""

    def __init__(self, *, rtol: float = 1e-12, atol: float = 1e-12, max_step: float | str = 0.0) -> None: ...

    @property
    def rtol(self) -> float:
        """Relative tolerance."""

    @rtol.setter
    def rtol(self, arg: float, /) -> None: ...

    @property
    def atol(self) -> float:
        """Absolute tolerance."""

    @atol.setter
    def atol(self, arg: float, /) -> None: ...

    @property
    def max_step(self) -> float:
        """The largest step; 0: no limit. [s]"""

    @max_step.setter
    def max_step(self, arg: float | str, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: Dop853, /) -> bool: ...

    def copy(self) -> Dop853: ...

    def __copy__(self) -> Dop853: ...

    def __deepcopy__(self, memo: object) -> Dop853: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> Dop853:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """The field table as data: this type's and every type it reaches."""

class StormerCowell:
    """Stormer-Cowell at a fixed step."""

    def __init__(self, *, step: float | str = 0.0, order: int = 10) -> None: ...

    @property
    def step(self) -> float:
        """The step; 0: the step rule. [s]"""

    @step.setter
    def step(self, arg: float | str, /) -> None: ...

    @property
    def order(self) -> int:
        """The order."""

    @order.setter
    def order(self, arg: int, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: StormerCowell, /) -> bool: ...

    def copy(self) -> StormerCowell: ...

    def __copy__(self) -> StormerCowell: ...

    def __deepcopy__(self, memo: object) -> StormerCowell: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> StormerCowell:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """The field table as data: this type's and every type it reaches."""

class Settings:
    """The estimator's settings."""

    def __init__(self, *, integrator: str | Dop853 | StormerCowell | dict = ..., max_iterations: int = 10, epsilon: float = 0.01, edit: float = 4.0, edit_iterations: int = 3, edit_cap: float = 0.1) -> None: ...

    @property
    def integrator(self) -> Dop853 | StormerCowell:
        """The integrator."""

    @integrator.setter
    def integrator(self, arg: Dop853 | StormerCowell | dict, /) -> None: ...

    @property
    def max_iterations(self) -> int:
        """
        Gauss-Newton iterations; beyond them the last is the result, not converged.
        """

    @max_iterations.setter
    def max_iterations(self, arg: int, /) -> None: ...

    @property
    def epsilon(self) -> float:
        """Convergence: the largest step in formal standard deviations."""

    @epsilon.setter
    def epsilon(self, arg: float, /) -> None: ...

    @property
    def edit(self) -> float:
        """Editing threshold k; 0: no editing."""

    @edit.setter
    def edit(self, arg: float, /) -> None: ...

    @property
    def edit_iterations(self) -> int:
        """
        Linearisations after the first that decide the edits; then they are frozen.
        """

    @edit_iterations.setter
    def edit_iterations(self, arg: int, /) -> None: ...

    @property
    def edit_cap(self) -> float:
        """
        The largest share of the fixes edited, those with the largest residuals; 0: no cap.
        """

    @edit_cap.setter
    def edit_cap(self, arg: float, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: Settings, /) -> bool: ...

    def copy(self) -> Settings: ...

    def __copy__(self) -> Settings: ...

    def __deepcopy__(self, memo: object) -> Settings: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> Settings:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """The field table as data: this type's and every type it reaches."""

class NamedValue:
    """A model parameter's value, by name, in the parameter's own unit."""

    def __init__(self, *, name: str = '', value: float = 0.0) -> None: ...

    @property
    def name(self) -> str:
        """The parameter."""

    @name.setter
    def name(self, arg: str, /) -> None: ...

    @property
    def value(self) -> float:
        """Its value."""

    @value.setter
    def value(self, arg: float, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: NamedValue, /) -> bool: ...

    def copy(self) -> NamedValue: ...

    def __copy__(self) -> NamedValue: ...

    def __deepcopy__(self, memo: object) -> NamedValue: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> NamedValue:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """The field table as data: this type's and every type it reaches."""

class NamedSigma:
    """A model parameter's standard deviation, by name, in its own unit."""

    def __init__(self, *, name: str = '', sigma: float = 0.0) -> None: ...

    @property
    def name(self) -> str:
        """The parameter."""

    @name.setter
    def name(self, arg: str, /) -> None: ...

    @property
    def sigma(self) -> float:
        """Its standard deviation."""

    @sigma.setter
    def sigma(self, arg: float, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: NamedSigma, /) -> bool: ...

    def copy(self) -> NamedSigma: ...

    def __copy__(self) -> NamedSigma: ...

    def __deepcopy__(self, memo: object) -> NamedSigma: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> NamedSigma:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """The field table as data: this type's and every type it reaches."""

class Consider:
    """
    A consider parameter of the prediction: its standard deviation in its own unit, or a share of its value in the prediction.
    """

    def __init__(self, *, name: str = '', sigma: float = 0.0, relative: float = 0.0) -> None: ...

    @property
    def name(self) -> str:
        """The parameter."""

    @name.setter
    def name(self, arg: str, /) -> None: ...

    @property
    def sigma(self) -> float:
        """Its standard deviation."""

    @sigma.setter
    def sigma(self, arg: float, /) -> None: ...

    @property
    def relative(self) -> float:
        """
        Its standard deviation as a share of its value in the prediction (0.075: 7.5 %); in place of sigma.
        """

    @relative.setter
    def relative(self, arg: float, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: Consider, /) -> bool: ...

    def copy(self) -> Consider: ...

    def __copy__(self) -> Consider: ...

    def __deepcopy__(self, memo: object) -> Consider: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> Consider:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """The field table as data: this type's and every type it reaches."""

class PredictionDescription:
    """The prediction past the arc and its covariance."""

    def __init__(self, *, duration: float | str = 0.0, from_: object | None = None, values: Sequence[NamedValue] | Sequence[str | dict] = ..., consider: Sequence[Consider] | Sequence[str | dict] = ..., mean_over: float | str = 21600.0, covariance_scale: float = 1.0) -> None: ...

    @property
    def duration(self) -> float:
        """How far past `from` the prediction runs. [s]"""

    @duration.setter
    def duration(self, arg: float | str, /) -> None: ...

    @property
    def from_(self) -> lunorbit._lunorbit.Epoch | None:
        """Where it starts, inside the arc (GPS); none: the arc's end."""

    @from_.setter
    def from_(self, arg: lunorbit._lunorbit.Epoch | str | None, /) -> None: ...

    @property
    def values(self) -> list[NamedValue]:
        """Parameters given for the prediction."""

    @values.setter
    def values(self, arg: Sequence[NamedValue] | Sequence[str | dict], /) -> None: ...

    @property
    def consider(self) -> list[Consider]:
        """Consider parameters: standard deviations, not estimated."""

    @consider.setter
    def consider(self, arg: Sequence[Consider] | Sequence[str | dict], /) -> None: ...

    @property
    def mean_over(self) -> float:
        """
        A parameter estimated per segment: the mean over the segments of this time before `from`. [s]
        """

    @mean_over.setter
    def mean_over(self, arg: float | str, /) -> None: ...

    @property
    def covariance_scale(self) -> float:
        """k: the formal covariance times k squared."""

    @covariance_scale.setter
    def covariance_scale(self, arg: float, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: PredictionDescription, /) -> bool: ...

    def copy(self) -> PredictionDescription: ...

    def __copy__(self) -> PredictionDescription: ...

    def __deepcopy__(self, memo: object) -> PredictionDescription: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> PredictionDescription:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """The field table as data: this type's and every type it reaches."""

class OemProduct:
    """The ephemeris as a CCSDS OEM."""

    def __init__(self, *, file: str | os.PathLike = ..., object_name: str = '', object_id: str = 'UNKNOWN', originator: str = '', time_system: str = 'UTC', step: float | str = 60.0, covariance_every: int = 5, frame: str = 'GCRF', covariance_frame: str = 'RTN', interpolation_degree: int = 8, start: object | None = None, stop: object | None = None, start_before_end: float | str = 0.0, comments: Sequence[str] = ...) -> None: ...

    @property
    def file(self) -> pathlib.Path:
        """The file, in the products' directory."""

    @file.setter
    def file(self, arg: str | os.PathLike, /) -> None: ...

    @property
    def object_name(self) -> str:
        """OBJECT_NAME."""

    @object_name.setter
    def object_name(self, arg: str, /) -> None: ...

    @property
    def object_id(self) -> str:
        """OBJECT_ID, such as the international designator."""

    @object_id.setter
    def object_id(self, arg: str, /) -> None: ...

    @property
    def originator(self) -> str:
        """ORIGINATOR."""

    @originator.setter
    def originator(self, arg: str, /) -> None: ...

    @property
    def time_system(self) -> str:
        """UTC, TAI, TT, GPS or TDB."""

    @time_system.setter
    def time_system(self, arg: str, /) -> None: ...

    @property
    def step(self) -> float:
        """Time tags every step, on whole multiples of it. [s]"""

    @step.setter
    def step(self, arg: float | str, /) -> None: ...

    @property
    def covariance_every(self) -> int:
        """A covariance at every n-th tag; 0: none."""

    @covariance_every.setter
    def covariance_every(self, arg: int, /) -> None: ...

    @property
    def frame(self) -> str:
        """GCRF or ITRF."""

    @frame.setter
    def frame(self, arg: str, /) -> None: ...

    @property
    def covariance_frame(self) -> str:
        """RTN or REF_FRAME."""

    @covariance_frame.setter
    def covariance_frame(self, arg: str, /) -> None: ...

    @property
    def interpolation_degree(self) -> int:
        """LAGRANGE interpolation degree; 0: none."""

    @interpolation_degree.setter
    def interpolation_degree(self, arg: int, /) -> None: ...

    @property
    def start(self) -> lunorbit._lunorbit.Epoch | None:
        """First tag (GPS); none: the prediction's start, or the arc's."""

    @start.setter
    def start(self, arg: lunorbit._lunorbit.Epoch | str | None, /) -> None: ...

    @property
    def stop(self) -> lunorbit._lunorbit.Epoch | None:
        """Last tag (GPS); none: the prediction's end, or the arc's."""

    @stop.setter
    def stop(self, arg: lunorbit._lunorbit.Epoch | str | None, /) -> None: ...

    @property
    def start_before_end(self) -> float:
        """
        The first tag this long before the arc's end, inside the arc, so that a consecutive run finds its t0; not with `start`. [s]
        """

    @start_before_end.setter
    def start_before_end(self, arg: float | str, /) -> None: ...

    @property
    def comments(self) -> list[str]:
        """Comments in the metadata."""

    @comments.setter
    def comments(self, arg: Sequence[str], /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: OemProduct, /) -> bool: ...

    def copy(self) -> OemProduct: ...

    def __copy__(self) -> OemProduct: ...

    def __deepcopy__(self, memo: object) -> OemProduct: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> OemProduct:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """The field table as data: this type's and every type it reaches."""

class Previous:
    """
    The previous run's products as this run's start and a priori: its result document, whose OEM (GCRF, with a covariance) must cover this run's t0.
    """

    def __init__(self, *, result: str | os.PathLike = ..., x0: bool = True, covariance: bool = False, parameters: Sequence[str] = ..., antenna: bool = False) -> None: ...

    @property
    def result(self) -> pathlib.Path:
        """
        The previous result document; relative to the directory of the run file.
        """

    @result.setter
    def result(self, arg: str | os.PathLike, /) -> None: ...

    @property
    def x0(self) -> bool:
        """x0 from the previous OEM at t0."""

    @x0.setter
    def x0(self, arg: bool, /) -> None: ...

    @property
    def covariance(self) -> bool:
        """The a priori covariance of x0 from the OEM's covariance nearest to t0."""

    @covariance.setter
    def covariance(self, arg: bool, /) -> None: ...

    @property
    def parameters(self) -> list[str]:
        """
        Estimated parameters whose initial and a priori value is the previous estimate (the last segment's).
        """

    @parameters.setter
    def parameters(self, arg: Sequence[str], /) -> None: ...

    @property
    def antenna(self) -> bool:
        """The offset's values from the previous estimate."""

    @antenna.setter
    def antenna(self, arg: bool, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: Previous, /) -> bool: ...

    def copy(self) -> Previous: ...

    def __copy__(self) -> Previous: ...

    def __deepcopy__(self, memo: object) -> Previous: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> Previous:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """The field table as data: this type's and every type it reaches."""

class RtnVelocity:
    """
    Three velocities in the orbit's radial, along-track and cross-track axes; for a manoeuvre in ICRF, x, y and z instead.
    """

    def __init__(self, *, radial: float | str = 0.0, along_track: float | str = 0.0, cross_track: float | str = 0.0, x: float | str = 0.0, y: float | str = 0.0, z: float | str = 0.0) -> None: ...

    @property
    def radial(self) -> float:
        """Radial. [km/s]"""

    @radial.setter
    def radial(self, arg: float | str, /) -> None: ...

    @property
    def along_track(self) -> float:
        """Along-track. [km/s]"""

    @along_track.setter
    def along_track(self, arg: float | str, /) -> None: ...

    @property
    def cross_track(self) -> float:
        """Cross-track. [km/s]"""

    @cross_track.setter
    def cross_track(self, arg: float | str, /) -> None: ...

    @property
    def x(self) -> float:
        """ICRF x. [km/s]"""

    @x.setter
    def x(self, arg: float | str, /) -> None: ...

    @property
    def y(self) -> float:
        """ICRF y. [km/s]"""

    @y.setter
    def y(self, arg: float | str, /) -> None: ...

    @property
    def z(self) -> float:
        """ICRF z. [km/s]"""

    @z.setter
    def z(self, arg: float | str, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: RtnVelocity, /) -> bool: ...

    def copy(self) -> RtnVelocity: ...

    def __copy__(self) -> RtnVelocity: ...

    def __deepcopy__(self, memo: object) -> RtnVelocity: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> RtnVelocity:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """The field table as data: this type's and every type it reaches."""

class ThrustVector:
    """
    A finite burn's thrust in the orbit's radial, along-track and cross-track axes, or in ICRF (x, y, z), by the manoeuvre's frame.
    """

    def __init__(self, *, radial: float | str = 0.0, along_track: float | str = 0.0, cross_track: float | str = 0.0, x: float | str = 0.0, y: float | str = 0.0, z: float | str = 0.0) -> None: ...

    @property
    def radial(self) -> float:
        """Radial. [kN]"""

    @radial.setter
    def radial(self, arg: float | str, /) -> None: ...

    @property
    def along_track(self) -> float:
        """Along-track. [kN]"""

    @along_track.setter
    def along_track(self, arg: float | str, /) -> None: ...

    @property
    def cross_track(self) -> float:
        """Cross-track. [kN]"""

    @cross_track.setter
    def cross_track(self, arg: float | str, /) -> None: ...

    @property
    def x(self) -> float:
        """ICRF x. [kN]"""

    @x.setter
    def x(self, arg: float | str, /) -> None: ...

    @property
    def y(self) -> float:
        """ICRF y. [kN]"""

    @y.setter
    def y(self, arg: float | str, /) -> None: ...

    @property
    def z(self) -> float:
        """ICRF z. [kN]"""

    @z.setter
    def z(self, arg: float | str, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: ThrustVector, /) -> bool: ...

    def copy(self) -> ThrustVector: ...

    def __copy__(self) -> ThrustVector: ...

    def __deepcopy__(self, memo: object) -> ThrustVector: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> ThrustVector:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """The field table as data: this type's and every type it reaches."""

class ProfileStep:
    """One level of a finite burn's thrust profile."""

    def __init__(self, *, until: float | str = 0.0, level: float = 1.0) -> None: ...

    @property
    def until(self) -> float:
        """
        Until this time after the burn's start; absent: the burn's end (the last step only). [s]
        """

    @until.setter
    def until(self, arg: float | str, /) -> None: ...

    @property
    def level(self) -> float:
        """The thrust's level, a share of the burn's thrust in [0, 1]."""

    @level.setter
    def level(self, arg: float, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: ProfileStep, /) -> bool: ...

    def copy(self) -> ProfileStep: ...

    def __copy__(self) -> ProfileStep: ...

    def __deepcopy__(self, memo: object) -> ProfileStep: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> ProfileStep:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """The field table as data: this type's and every type it reaches."""

class DeltaVPrior:
    """
    An a priori of the velocity change a finite burn executed: its thrust's magnitude by the rocket equation, the direction as given.
    """

    def __init__(self, *, value: float | str = 0.0, sigma: float | str = 0.0) -> None: ...

    @property
    def value(self) -> float:
        """The velocity change. [km/s]"""

    @value.setter
    def value(self, arg: float | str, /) -> None: ...

    @property
    def sigma(self) -> float:
        """Its standard deviation. [km/s]"""

    @sigma.setter
    def sigma(self, arg: float | str, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: DeltaVPrior, /) -> bool: ...

    def copy(self) -> DeltaVPrior: ...

    def __copy__(self) -> DeltaVPrior: ...

    def __deepcopy__(self, memo: object) -> DeltaVPrior: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> DeltaVPrior:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """The field table as data: this type's and every type it reaches."""

class ManoeuvreDescription:
    """
    A manoeuvre at an epoch inside the arc, estimated from these values as the initial and a priori values, or applied as given; after the arc's end, planned, applied in the prediction. Impulsive: the velocity change in the orbit's RTN axes, or in ICRF (x, y, z) with frame icrf; its mass change is delta_mass or comes from specific_impulse, with neither the mass stays. Finite, with a duration: the thrust of the spacecraft's thruster in the frame over the duration, with an optional profile of levels and an a priori of the velocity change executed; the propellant from the thruster's specific impulse.
    """

    def __init__(self, *, epoch: object = ..., frame: str = 'rtn', radial: float | str = 0.0, along_track: float | str = 0.0, cross_track: float | str = 0.0, x: float | str = 0.0, y: float | str = 0.0, z: float | str = 0.0, sigma: RtnVelocity | dict | None = None, estimated: bool = True, delta_mass: float | str = 0.0, specific_impulse: float | str = 0.0, duration: float | str = 0.0, thruster: str = '', thrust: ThrustVector | dict | None = None, thrust_sigma: ThrustVector | dict | None = None, profile: Sequence[ProfileStep] | Sequence[str | dict] = ..., delta_v: DeltaVPrior | dict | None = None) -> None: ...

    @property
    def epoch(self) -> lunorbit._lunorbit.Epoch:
        """The epoch (GPS); of a finite burn, its start."""

    @epoch.setter
    def epoch(self, arg: lunorbit._lunorbit.Epoch | str, /) -> None: ...

    @property
    def frame(self) -> str:
        """rtn (the default) or icrf (wheel off-loading)."""

    @frame.setter
    def frame(self, arg: str, /) -> None: ...

    @property
    def radial(self) -> float:
        """Radial component. [km/s]"""

    @radial.setter
    def radial(self, arg: float | str, /) -> None: ...

    @property
    def along_track(self) -> float:
        """Along-track component. [km/s]"""

    @along_track.setter
    def along_track(self, arg: float | str, /) -> None: ...

    @property
    def cross_track(self) -> float:
        """Cross-track component. [km/s]"""

    @cross_track.setter
    def cross_track(self, arg: float | str, /) -> None: ...

    @property
    def x(self) -> float:
        """ICRF x component (frame icrf). [km/s]"""

    @x.setter
    def x(self, arg: float | str, /) -> None: ...

    @property
    def y(self) -> float:
        """ICRF y component. [km/s]"""

    @y.setter
    def y(self, arg: float | str, /) -> None: ...

    @property
    def z(self) -> float:
        """ICRF z component. [km/s]"""

    @z.setter
    def z(self, arg: float | str, /) -> None: ...

    @property
    def sigma(self) -> RtnVelocity | None:
        """A priori standard deviations of the components; none: none."""

    @sigma.setter
    def sigma(self, arg: RtnVelocity | dict | None, /) -> None: ...

    @property
    def estimated(self) -> bool:
        """Estimated (true) or applied as given."""

    @estimated.setter
    def estimated(self, arg: bool, /) -> None: ...

    @property
    def delta_mass(self) -> float:
        """
        The mass change of the burn, negative: the propellant spent as reported. [kg]
        """

    @delta_mass.setter
    def delta_mass(self, arg: float | str, /) -> None: ...

    @property
    def specific_impulse(self) -> float:
        """
        The thruster's specific impulse: the mass change by the rocket equation from the burn's own velocity change, the estimated one where it is estimated. [s]
        """

    @specific_impulse.setter
    def specific_impulse(self, arg: float | str, /) -> None: ...

    @property
    def duration(self) -> float:
        """A finite burn's duration; absent: an impulse. [s]"""

    @duration.setter
    def duration(self, arg: float | str, /) -> None: ...

    @property
    def thruster(self) -> str:
        """A finite burn's thruster, one of the model's spacecraft's."""

    @thruster.setter
    def thruster(self, arg: str, /) -> None: ...

    @property
    def thrust(self) -> ThrustVector | None:
        """A finite burn's thrust in the frame, at level 1."""

    @thrust.setter
    def thrust(self, arg: ThrustVector | dict | None, /) -> None: ...

    @property
    def thrust_sigma(self) -> ThrustVector | None:
        """
        A priori standard deviations of the thrust's components; none: from delta_v, or none.
        """

    @thrust_sigma.setter
    def thrust_sigma(self, arg: ThrustVector | dict | None, /) -> None: ...

    @property
    def profile(self) -> list[ProfileStep]:
        """The thrust's levels over the burn; none: level 1 throughout."""

    @profile.setter
    def profile(self, arg: Sequence[ProfileStep] | Sequence[str | dict], /) -> None: ...

    @property
    def delta_v(self) -> DeltaVPrior | None:
        """An a priori of the velocity change executed."""

    @delta_v.setter
    def delta_v(self, arg: DeltaVPrior | dict | None, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: ManoeuvreDescription, /) -> bool: ...

    def copy(self) -> ManoeuvreDescription: ...

    def __copy__(self) -> ManoeuvreDescription: ...

    def __deepcopy__(self, memo: object) -> ManoeuvreDescription: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> ManoeuvreDescription:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """The field table as data: this type's and every type it reaches."""

class Products:
    """The products and where they go."""

    def __init__(self, *, directory: str | os.PathLike = ..., result: str | os.PathLike = ..., residuals: str | os.PathLike = ..., oem: OemProduct | dict | None = None) -> None: ...

    @property
    def directory(self) -> pathlib.Path:
        """Relative to the directory of the run file; created if missing."""

    @directory.setter
    def directory(self, arg: str | os.PathLike, /) -> None: ...

    @property
    def result(self) -> pathlib.Path:
        """The result document (JSON)."""

    @result.setter
    def result(self, arg: str | os.PathLike, /) -> None: ...

    @property
    def residuals(self) -> pathlib.Path:
        """The residuals table; empty: none."""

    @residuals.setter
    def residuals(self, arg: str | os.PathLike, /) -> None: ...

    @property
    def oem(self) -> OemProduct | None:
        """The ephemeris as an OEM."""

    @oem.setter
    def oem(self, arg: OemProduct | dict | None, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: Products, /) -> bool: ...

    def copy(self) -> Products: ...

    def __copy__(self) -> Products: ...

    def __deepcopy__(self, memo: object) -> Products: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> Products:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """The field table as data: this type's and every type it reaches."""

class RunDescription:
    """
    An OD run: the model, the arc, the fixes, what is estimated, the products.
    """

    def __init__(self, *, name: str = '', model: str | os.PathLike = ..., arc: RunArc | dict = ..., segments: Segments | dict | None = None, fixes: Fixes | dict = ..., x0: State | dict | None = None, x0_sigma: State | dict | None = None, estimated: Sequence[Estimated] | Sequence[str | dict] = ..., antenna: Antenna | dict | None = None, manoeuvres: Sequence[ManoeuvreDescription] | Sequence[str | dict] = ..., previous: Previous | dict | None = None, settings: Settings | dict = ..., prediction: PredictionDescription | dict | None = None, products: Products | dict = ...) -> None: ...

    @property
    def name(self) -> str:
        """A name, in the result."""

    @name.setter
    def name(self, arg: str, /) -> None: ...

    @property
    def model(self) -> pathlib.Path:
        """The model file; its relative paths resolve against its directory."""

    @model.setter
    def model(self, arg: str | os.PathLike, /) -> None: ...

    @property
    def arc(self) -> RunArc:
        """The arc."""

    @arc.setter
    def arc(self, arg: RunArc | dict, /) -> None: ...

    @property
    def segments(self) -> Segments | None:
        """Segments; none: one."""

    @segments.setter
    def segments(self, arg: Segments | dict | None, /) -> None: ...

    @property
    def fixes(self) -> Fixes:
        """The fixes."""

    @fixes.setter
    def fixes(self, arg: Fixes | dict, /) -> None: ...

    @property
    def x0(self) -> State | None:
        """The initial state at t0; none: from the fixes."""

    @x0.setter
    def x0(self, arg: State | dict | None, /) -> None: ...

    @property
    def x0_sigma(self) -> State | None:
        """A priori standard deviations of x0; none: no a priori."""

    @x0_sigma.setter
    def x0_sigma(self, arg: State | dict | None, /) -> None: ...

    @property
    def estimated(self) -> list[Estimated]:
        """The model parameters to estimate; the others stay nominal."""

    @estimated.setter
    def estimated(self, arg: Sequence[Estimated] | Sequence[str | dict], /) -> None: ...

    @property
    def antenna(self) -> Antenna | None:
        """The fixes' offset from the centre of mass."""

    @antenna.setter
    def antenna(self, arg: Antenna | dict | None, /) -> None: ...

    @property
    def manoeuvres(self) -> list[ManoeuvreDescription]:
        """Impulsive manoeuvres at epochs inside the arc."""

    @manoeuvres.setter
    def manoeuvres(self, arg: Sequence[ManoeuvreDescription] | Sequence[str | dict], /) -> None: ...

    @property
    def previous(self) -> Previous | None:
        """The previous run's products as the start and a priori."""

    @previous.setter
    def previous(self, arg: Previous | dict | None, /) -> None: ...

    @property
    def settings(self) -> Settings:
        """The estimator's settings."""

    @settings.setter
    def settings(self, arg: Settings | dict, /) -> None: ...

    @property
    def prediction(self) -> PredictionDescription | None:
        """The prediction past the arc."""

    @prediction.setter
    def prediction(self, arg: PredictionDescription | dict | None, /) -> None: ...

    @property
    def products(self) -> Products:
        """The products."""

    @products.setter
    def products(self, arg: Products | dict, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: RunDescription, /) -> bool: ...

    def copy(self) -> RunDescription: ...

    def __copy__(self) -> RunDescription: ...

    def __deepcopy__(self, memo: object) -> RunDescription: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> RunDescription:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """The field table as data: this type's and every type it reaches."""

    @staticmethod
    def load(path: str | os.PathLike) -> RunDescription:
        """
        A run file read; its relative paths stay as written, against the file's directory when it is run. Errors name the field and its line.
        """

    @staticmethod
    def read(text: str, *, file: str = ...) -> RunDescription:
        """A run description from YAML text; `file` names the text in errors."""

    def write(self) -> str:
        """
        Its document: block-style YAML that read reads back to the same description.
        """

    def save(self, path: str | os.PathLike) -> None:
        """Its document written to a file (see write)."""

    @staticmethod
    def schema() -> str:
        """The JSON Schema of run files."""

def result_schema() -> str:
    """The JSON Schema of a run's result documents."""

def read_result(path: str | os.PathLike) -> object:
    """A run's result document (JSON) as a dictionary, validated."""

class RunResult:
    """What run() leaves: the document and what is behind it."""

    @property
    def document(self) -> object:
        """The result document as a dictionary (schema/result.schema.json)."""

    @property
    def directory(self) -> pathlib.Path:
        """The products' directory."""

    @property
    def od(self) -> OdResult:
        """The OdResult of the run."""

    @property
    def prediction(self) -> Prediction | None:
        """The Prediction of the run, or None."""

    def __repr__(self) -> str: ...

def run(path: str | os.PathLike, *, directory: str | os.PathLike | None = ...) -> RunResult:
    """
    Runs a run file: the OD, the prediction and the products, into the file's products directory or `directory`; errors name the field and its line. The run file names a model file, as lunorbit-od reads it.
    """

def _run_reporting(path: str | os.PathLike, directory: str | os.PathLike | None = ...) -> object:
    """
    run for the command line: the RunResult, or for a failed run a dictionary with its stage, the error as text and the error document's path (None if it could not be written).
    """

def error_schema() -> str:
    """The JSON Schema of a failed run's error documents."""

def read_error(path: str | os.PathLike) -> object:
    """A failed run's error document (JSON) as a dictionary, validated."""
