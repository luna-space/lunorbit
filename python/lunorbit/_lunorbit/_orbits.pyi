"""The native part of lunorbit.orbits: see that module."""

from collections.abc import Sequence
from typing import Annotated, overload

import numpy
import numpy.typing
from numpy.typing import NDArray

import lunorbit._lunorbit
import lunorbit._lunorbit.trajectory
import lunorbit._lunorbit.universe


def _forms() -> dict:
    """Each form's six columns, by its name."""

def _elements(states: Annotated[NDArray[numpy.float64], dict(shape=(None, 6), order='C')], mu: float, form: str) -> Annotated[NDArray[numpy.float64], dict(shape=(None, 6), order='C')]:
    """Each row's elements in the form (dynamics::form_elements)."""

def _state(elements: Annotated[NDArray[numpy.float64], dict(shape=(None, 6), order='C')], mu: float, form: str) -> Annotated[NDArray[numpy.float64], dict(shape=(None, 6), order='C')]:
    """Each row's state (dynamics::form_state)."""

def _anomaly(values: Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')], e: Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')], of: str, to: str) -> Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')]:
    """Each anomaly as another (dynamics::anomaly)."""

def _mean_elements(states: Annotated[NDArray[numpy.float64], dict(shape=(None, 6), order='C')], mu: float, j2: float, radius: float) -> Annotated[NDArray[numpy.float64], dict(shape=(None, 6), order='C')]:
    """Each row's Eckstein-Ustinov mean elements."""

def _osculating_state(mean: Annotated[NDArray[numpy.float64], dict(shape=(None, 6), order='C')], mu: float, j2: float, radius: float) -> Annotated[NDArray[numpy.float64], dict(shape=(None, 6), order='C')]:
    """Each row of mean elements as its state: _mean_elements' inverse."""

def _mean_argument_of_latitude(circular: Annotated[NDArray[numpy.float64], dict(shape=(None, 6), order='C')]) -> Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')]:
    """aop + M of each row of circular elements."""

class LambertSolution:
    """
    One solution of Lambert's problem: the velocities at r1 and r2 [km/s], its full revolutions, and which of a revolution count's pair it is.
    """

    @property
    def v1(self) -> Annotated[numpy.typing.NDArray[numpy.float64], dict(shape=(3), order='C')]:
        """The velocity at r1 [km/s]."""

    @property
    def v2(self) -> Annotated[numpy.typing.NDArray[numpy.float64], dict(shape=(3), order='C')]:
        """The velocity at r2 [km/s]."""

    @property
    def revolutions(self) -> int:
        """The full revolutions."""

    @property
    def low_path(self) -> bool:
        """The low path of its revolutions' pair (the direct solution: True)."""

    @property
    def iterations(self) -> int:
        """Householder's iterations it took."""

    def __repr__(self) -> str: ...

def _lambert_solutions(r1: Sequence[float] | Annotated[numpy.typing.NDArray[numpy.float64], dict(shape=(3), order='C')], r2: Sequence[float] | Annotated[numpy.typing.NDArray[numpy.float64], dict(shape=(3), order='C')], tof: float, mu: float, revolutions: int, prograde: bool) -> list[LambertSolution]:
    """
    Every solution of one problem with up to that many revolutions (dynamics::lambert).
    """

def _lambert_one(r1: Sequence[float] | Annotated[numpy.typing.NDArray[numpy.float64], dict(shape=(3), order='C')], r2: Sequence[float] | Annotated[numpy.typing.NDArray[numpy.float64], dict(shape=(3), order='C')], tof: float, mu: float, revolutions: int, low_path: bool, prograde: bool) -> tuple[Annotated[numpy.typing.NDArray[numpy.float64], dict(shape=(3), order='C')], Annotated[numpy.typing.NDArray[numpy.float64], dict(shape=(3), order='C')]]:
    """
    One problem's solution with those revolutions on that path: ( v1, v2 ), an error where there is none.
    """

def _lambert_rows(r1: Annotated[NDArray[numpy.float64], dict(shape=(None, 3), order='C')], r2: Annotated[NDArray[numpy.float64], dict(shape=(None, 3), order='C')], tof: Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')], mu: float, revolutions: int, low_path: bool, prograde: bool, threads: int) -> tuple[Annotated[NDArray[numpy.float64], dict(shape=(None, 3), order='C')], Annotated[NDArray[numpy.float64], dict(shape=(None, 3), order='C')]]:
    """
    A row a problem (dynamics::lambert_rows): ( v1, v2 ), NaN in the rows without a solution.
    """

class KeplerianOrbit:
    """An orbit by its Keplerian elements about a body."""

    def __init__(self, *, center: str = ..., frame: str = ..., semi_major_axis: lunorbit._lunorbit.trajectory.Adjustable | str | dict | None = None, periapsis_radius: lunorbit._lunorbit.trajectory.Adjustable | str | dict | None = None, eccentricity: lunorbit._lunorbit.trajectory.Adjustable | str | dict = ..., inclination: lunorbit._lunorbit.trajectory.Adjustable | str | dict = ..., node: lunorbit._lunorbit.trajectory.Adjustable | str | dict = ..., argument_of_perigee: lunorbit._lunorbit.trajectory.Adjustable | str | dict = ..., true_anomaly: lunorbit._lunorbit.trajectory.Adjustable | str | dict = ...) -> None: ...

    @property
    def center(self) -> str:
        """The central body, one of the universe's: the arc's dynamics' centre."""

    @center.setter
    def center(self, arg: str, /) -> None: ...

    @property
    def frame(self) -> str:
        """The elements' axes: icrf, or the universe's named axes."""

    @frame.setter
    def frame(self, arg: str, /) -> None: ...

    @property
    def semi_major_axis(self) -> lunorbit._lunorbit.trajectory.Adjustable | None:
        """Semi-major axis, negative beyond e = 1; or 'periapsis_radius'. [km]"""

    @semi_major_axis.setter
    def semi_major_axis(self, arg: lunorbit._lunorbit.trajectory.Adjustable | str | dict | None, /) -> None: ...

    @property
    def periapsis_radius(self) -> lunorbit._lunorbit.trajectory.Adjustable | None:
        """
        Periapsis radius, for any eccentricity (the parabola too); or 'semi_major_axis'. [km]
        """

    @periapsis_radius.setter
    def periapsis_radius(self, arg: lunorbit._lunorbit.trajectory.Adjustable | str | dict | None, /) -> None: ...

    @property
    def eccentricity(self) -> lunorbit._lunorbit.trajectory.Adjustable:
        """Eccentricity, 0 or more (not 1 with a semi-major axis). [1]"""

    @eccentricity.setter
    def eccentricity(self, arg: lunorbit._lunorbit.trajectory.Adjustable | str | dict, /) -> None: ...

    @property
    def inclination(self) -> lunorbit._lunorbit.trajectory.Adjustable:
        """Inclination, 0 to 180 deg. [rad]"""

    @inclination.setter
    def inclination(self, arg: lunorbit._lunorbit.trajectory.Adjustable | str | dict, /) -> None: ...

    @property
    def node(self) -> lunorbit._lunorbit.trajectory.Adjustable:
        """Right ascension of the ascending node. [rad]"""

    @node.setter
    def node(self, arg: lunorbit._lunorbit.trajectory.Adjustable | str | dict, /) -> None: ...

    @property
    def argument_of_perigee(self) -> lunorbit._lunorbit.trajectory.Adjustable:
        """Argument of perigee. [rad]"""

    @argument_of_perigee.setter
    def argument_of_perigee(self, arg: lunorbit._lunorbit.trajectory.Adjustable | str | dict, /) -> None: ...

    @property
    def true_anomaly(self) -> lunorbit._lunorbit.trajectory.Adjustable:
        """True anomaly, inside the asymptotes beyond e = 1. [rad]"""

    @true_anomaly.setter
    def true_anomaly(self, arg: lunorbit._lunorbit.trajectory.Adjustable | str | dict, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: KeplerianOrbit, /) -> bool: ...

    def copy(self) -> KeplerianOrbit: ...

    def __copy__(self) -> KeplerianOrbit: ...

    def __deepcopy__(self, memo: object) -> KeplerianOrbit: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> KeplerianOrbit:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """The field table as data: this type's and every type it reaches."""

    @overload
    def state(self, universe: lunorbit._lunorbit.universe.Universe, epoch: lunorbit._lunorbit.Epoch | str, *, center: str | None = ..., axes: str = ..., dynamics: str | None = ...) -> Annotated[numpy.typing.NDArray[numpy.float64], dict(shape=(6), order='C')]:
        """
        The state the orbit is at an epoch, [x, y, z, vx, vy, vz] in km and km/s about `center` (the orbit's own by default) along `axes` (icrf by default, or one of the universe's; in axes that turn, the velocity relative to them): what a flight from a control point of this orbit starts at, to the bit where its dynamics are about the orbit's centre. Keplerian elements and an asymptote take their frame as fixed at the epoch; a Cartesian orbit's velocity is relative to its frame. A list or a grid of epochs gives a row an epoch. Named axes are read through `dynamics` (the universe's first by default). The universe resolved (load, resolved); the values as written, free or fixed.
        """

    @overload
    def state(self, universe: lunorbit._lunorbit.universe.Universe, epoch: Sequence[lunorbit._lunorbit.Epoch | str], *, center: str | None = ..., axes: str = ..., dynamics: str | None = ...) -> Annotated[NDArray[numpy.float64], dict(shape=(None, 6), order='C')]: ...

    @staticmethod
    def of(elements: Sequence[float], *, center: str, frame: str) -> KeplerianOrbit:
        """
        The orbit of a row of lunorbit.orbits' `keplerian` form (a [km], e, i, raan, aop, ta [rad]) about the body `center` in the axes `frame` (icrf or one of the universe's), every value fixed.
        """

class CartesianOrbit:
    """
    A Cartesian state about a body: the position in its axes and the velocity relative to them (the transport term where the axes turn; axes fixed at an epoch, and ICRF's, give inertial components).
    """

    def __init__(self, *, center: str = ..., frame: str = ..., x: lunorbit._lunorbit.trajectory.Adjustable | str | dict = ..., y: lunorbit._lunorbit.trajectory.Adjustable | str | dict = ..., z: lunorbit._lunorbit.trajectory.Adjustable | str | dict = ..., vx: lunorbit._lunorbit.trajectory.Adjustable | str | dict = ..., vy: lunorbit._lunorbit.trajectory.Adjustable | str | dict = ..., vz: lunorbit._lunorbit.trajectory.Adjustable | str | dict = ...) -> None: ...

    @property
    def center(self) -> str:
        """The central body, one of the universe's."""

    @center.setter
    def center(self, arg: str, /) -> None: ...

    @property
    def frame(self) -> str:
        """The components' axes: icrf, or the universe's named axes."""

    @frame.setter
    def frame(self, arg: str, /) -> None: ...

    @property
    def x(self) -> lunorbit._lunorbit.trajectory.Adjustable:
        """The position's x. [km]"""

    @x.setter
    def x(self, arg: lunorbit._lunorbit.trajectory.Adjustable | str | dict, /) -> None: ...

    @property
    def y(self) -> lunorbit._lunorbit.trajectory.Adjustable:
        """The position's y. [km]"""

    @y.setter
    def y(self, arg: lunorbit._lunorbit.trajectory.Adjustable | str | dict, /) -> None: ...

    @property
    def z(self) -> lunorbit._lunorbit.trajectory.Adjustable:
        """The position's z. [km]"""

    @z.setter
    def z(self, arg: lunorbit._lunorbit.trajectory.Adjustable | str | dict, /) -> None: ...

    @property
    def vx(self) -> lunorbit._lunorbit.trajectory.Adjustable:
        """The velocity's x, relative to the axes. [km/s]"""

    @vx.setter
    def vx(self, arg: lunorbit._lunorbit.trajectory.Adjustable | str | dict, /) -> None: ...

    @property
    def vy(self) -> lunorbit._lunorbit.trajectory.Adjustable:
        """The velocity's y, relative to the axes. [km/s]"""

    @vy.setter
    def vy(self, arg: lunorbit._lunorbit.trajectory.Adjustable | str | dict, /) -> None: ...

    @property
    def vz(self) -> lunorbit._lunorbit.trajectory.Adjustable:
        """The velocity's z, relative to the axes. [km/s]"""

    @vz.setter
    def vz(self, arg: lunorbit._lunorbit.trajectory.Adjustable | str | dict, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: CartesianOrbit, /) -> bool: ...

    def copy(self) -> CartesianOrbit: ...

    def __copy__(self) -> CartesianOrbit: ...

    def __deepcopy__(self, memo: object) -> CartesianOrbit: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> CartesianOrbit:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """The field table as data: this type's and every type it reaches."""

    @overload
    def state(self, universe: lunorbit._lunorbit.universe.Universe, epoch: lunorbit._lunorbit.Epoch | str, *, center: str | None = ..., axes: str = ..., dynamics: str | None = ...) -> Annotated[numpy.typing.NDArray[numpy.float64], dict(shape=(6), order='C')]:
        """
        The state the orbit is at an epoch, [x, y, z, vx, vy, vz] in km and km/s about `center` (the orbit's own by default) along `axes` (icrf by default, or one of the universe's; in axes that turn, the velocity relative to them): what a flight from a control point of this orbit starts at, to the bit where its dynamics are about the orbit's centre. Keplerian elements and an asymptote take their frame as fixed at the epoch; a Cartesian orbit's velocity is relative to its frame. A list or a grid of epochs gives a row an epoch. Named axes are read through `dynamics` (the universe's first by default). The universe resolved (load, resolved); the values as written, free or fixed.
        """

    @overload
    def state(self, universe: lunorbit._lunorbit.universe.Universe, epoch: Sequence[lunorbit._lunorbit.Epoch | str], *, center: str | None = ..., axes: str = ..., dynamics: str | None = ...) -> Annotated[NDArray[numpy.float64], dict(shape=(None, 6), order='C')]: ...

    @staticmethod
    def of(state: Sequence[float], *, center: str, frame: str = ...) -> CartesianOrbit:
        """
        The orbit of a state [x, y, z, vx, vy, vz] in km and km/s about the body `center` along the axes `frame` (icrf by default; in axes that turn, the velocity relative to them), every value fixed.
        """

class AsymptoteOrbit:
    """
    A hyperbola about a body by its asymptote: the periapsis radius, the speed at infinity, the asymptote's direction in the frame's axes, the angle of B in the B-plane from T (along S x z) towards R, and the true anomaly.
    """

    def __init__(self, *, center: str = ..., frame: str = ..., direction: str = 'incoming', periapsis_radius: lunorbit._lunorbit.trajectory.Adjustable | str | dict = ..., v_infinity: lunorbit._lunorbit.trajectory.Adjustable | str | dict = ..., right_ascension: lunorbit._lunorbit.trajectory.Adjustable | str | dict = ..., declination: lunorbit._lunorbit.trajectory.Adjustable | str | dict = ..., b_plane_angle: lunorbit._lunorbit.trajectory.Adjustable | str | dict = ..., true_anomaly: lunorbit._lunorbit.trajectory.Adjustable | str | dict = ...) -> None: ...

    @property
    def center(self) -> str:
        """The central body, one of the universe's."""

    @center.setter
    def center(self, arg: str, /) -> None: ...

    @property
    def frame(self) -> str:
        """
        The asymptote's axes, their z the B-plane's pole: icrf, or the universe's.
        """

    @frame.setter
    def frame(self, arg: str, /) -> None: ...

    @property
    def direction(self) -> str:
        """incoming (before the periapsis) or outgoing (after it)."""

    @direction.setter
    def direction(self, arg: str, /) -> None: ...

    @property
    def periapsis_radius(self) -> lunorbit._lunorbit.trajectory.Adjustable:
        """Periapsis radius. [km]"""

    @periapsis_radius.setter
    def periapsis_radius(self, arg: lunorbit._lunorbit.trajectory.Adjustable | str | dict, /) -> None: ...

    @property
    def v_infinity(self) -> lunorbit._lunorbit.trajectory.Adjustable:
        """Speed at infinity. [km/s]"""

    @v_infinity.setter
    def v_infinity(self, arg: lunorbit._lunorbit.trajectory.Adjustable | str | dict, /) -> None: ...

    @property
    def right_ascension(self) -> lunorbit._lunorbit.trajectory.Adjustable:
        """The asymptote's right ascension. [rad]"""

    @right_ascension.setter
    def right_ascension(self, arg: lunorbit._lunorbit.trajectory.Adjustable | str | dict, /) -> None: ...

    @property
    def declination(self) -> lunorbit._lunorbit.trajectory.Adjustable:
        """The asymptote's declination, -90 to 90 deg. [rad]"""

    @declination.setter
    def declination(self, arg: lunorbit._lunorbit.trajectory.Adjustable | str | dict, /) -> None: ...

    @property
    def b_plane_angle(self) -> lunorbit._lunorbit.trajectory.Adjustable:
        """The angle of B from T towards R. [rad]"""

    @b_plane_angle.setter
    def b_plane_angle(self, arg: lunorbit._lunorbit.trajectory.Adjustable | str | dict, /) -> None: ...

    @property
    def true_anomaly(self) -> lunorbit._lunorbit.trajectory.Adjustable:
        """True anomaly, 0 at the periapsis. [rad]"""

    @true_anomaly.setter
    def true_anomaly(self, arg: lunorbit._lunorbit.trajectory.Adjustable | str | dict, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: AsymptoteOrbit, /) -> bool: ...

    def copy(self) -> AsymptoteOrbit: ...

    def __copy__(self) -> AsymptoteOrbit: ...

    def __deepcopy__(self, memo: object) -> AsymptoteOrbit: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> AsymptoteOrbit:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """The field table as data: this type's and every type it reaches."""

    @overload
    def state(self, universe: lunorbit._lunorbit.universe.Universe, epoch: lunorbit._lunorbit.Epoch | str, *, center: str | None = ..., axes: str = ..., dynamics: str | None = ...) -> Annotated[numpy.typing.NDArray[numpy.float64], dict(shape=(6), order='C')]:
        """
        The state the orbit is at an epoch, [x, y, z, vx, vy, vz] in km and km/s about `center` (the orbit's own by default) along `axes` (icrf by default, or one of the universe's; in axes that turn, the velocity relative to them): what a flight from a control point of this orbit starts at, to the bit where its dynamics are about the orbit's centre. Keplerian elements and an asymptote take their frame as fixed at the epoch; a Cartesian orbit's velocity is relative to its frame. A list or a grid of epochs gives a row an epoch. Named axes are read through `dynamics` (the universe's first by default). The universe resolved (load, resolved); the values as written, free or fixed.
        """

    @overload
    def state(self, universe: lunorbit._lunorbit.universe.Universe, epoch: Sequence[lunorbit._lunorbit.Epoch | str], *, center: str | None = ..., axes: str = ..., dynamics: str | None = ...) -> Annotated[NDArray[numpy.float64], dict(shape=(None, 6), order='C')]: ...

def _earth_rotation(universe: lunorbit._lunorbit.universe.Universe, epochs: Sequence[lunorbit._lunorbit.Epoch | str], dynamics: str | None = ...) -> tuple[Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')], Annotated[NDArray[numpy.float64], dict(shape=(None, 3, 3))]]:
    """
    At each epoch the UT1 time of day [s] and the 3 x 3 rotation from ICRF into ITRF, by the universe's earth_orientation through `dynamics` (the first by default).
    """
