"""
The engine's model (spec 0042 section 4.5, part 5): what a universe's dynamics builds (Universe.model). Its description and file (the model files the run and plan files name), the built Model, and the propagations of a model: with dense output, with partials to the start, the parameters and the epoch, and in segments. A script flies a universe (lunorbit.propagate, lunorbit.trajectory); this is the layer under it, for the model files, the transfer design's flights and the engine's own checks.
"""

from collections.abc import Iterable, Iterator, Mapping, Sequence
import os
from typing import Annotated, overload

import numpy
from numpy.typing import NDArray

import lunorbit._lunorbit
import lunorbit._lunorbit.universe


class Body:
    """A body: its NAIF ID, gravitational parameter, gravity field and shape."""

    def __init__(self, *, name: str = '', naif_id: int = 0, gm: float | str = 0.0, radius: float | str = 0.0, j2: float = 0.0, shape: lunorbit._lunorbit.universe.Shape | dict | None = None) -> None: ...

    @property
    def name(self) -> str:
        """Unique name; forces and the centre refer to the body by it."""

    @name.setter
    def name(self, arg: str, /) -> None: ...

    @property
    def naif_id(self) -> int:
        """NAIF ID of the body in the ephemeris files."""

    @naif_id.setter
    def naif_id(self, arg: int, /) -> None: ...

    @property
    def gm(self) -> float:
        """Gravitational parameter. [km^3/s^2]"""

    @gm.setter
    def gm(self, arg: float | str, /) -> None: ...

    @property
    def radius(self) -> float:
        """
        Reference radius of the gravity field (zonal_j2, indirect_oblateness). [km]
        """

    @radius.setter
    def radius(self, arg: float | str, /) -> None: ...

    @property
    def j2(self) -> float:
        """Unnormalised J2 of the gravity field."""

    @j2.setter
    def j2(self, arg: float, /) -> None: ...

    @property
    def shape(self) -> lunorbit._lunorbit.universe.Shape | None:
        """Shape, for altitudes (drag) and shadows."""

    @shape.setter
    def shape(self, arg: lunorbit._lunorbit.universe.Shape | dict | None, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: Body, /) -> bool: ...

    def copy(self) -> Body: ...

    def __copy__(self) -> Body: ...

    def __deepcopy__(self, memo: object) -> Body: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> Body:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """
        The field table as data (spec 0032 section 8.1): this type's and every type it reaches.
        """

class Thruster:
    """A thruster of the spacecraft (spec 0027)."""

    def __init__(self, *, name: str = '', thrust: float | str = 0.0, specific_impulse: float | str = 0.0) -> None: ...

    @property
    def name(self) -> str:
        """Its name, which a thrust term names."""

    @name.setter
    def name(self, arg: str, /) -> None: ...

    @property
    def thrust(self) -> float:
        """Nominal thrust at the full setting. [kN]"""

    @thrust.setter
    def thrust(self, arg: float | str, /) -> None: ...

    @property
    def specific_impulse(self) -> float:
        """Specific impulse. [s]"""

    @specific_impulse.setter
    def specific_impulse(self, arg: float | str, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: Thruster, /) -> bool: ...

    def copy(self) -> Thruster: ...

    def __copy__(self) -> Thruster: ...

    def __deepcopy__(self, memo: object) -> Thruster: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> Thruster:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """
        The field table as data (spec 0032 section 8.1): this type's and every type it reaches.
        """

class Spacecraft:
    """
    What belongs to the spacecraft, once for every term (spec 0027): with it, no drag or radiation pressure term gives a mass or a mass_parameter of its own.
    """

    def __init__(self, *, mass: float | str = 0.0, mass_parameter: str = '', thrusters: Sequence[Thruster] | Sequence[str | dict] = ...) -> None: ...

    @property
    def mass(self) -> float:
        """The mass of every term with a mass. [kg]"""

    @mass.setter
    def mass(self, arg: float | str, /) -> None: ...

    @property
    def mass_parameter(self) -> str:
        """
        Parameter that is the spacecraft's mass [kg] (spec 0026): every term with a mass acts on mass / its value.
        """

    @mass_parameter.setter
    def mass_parameter(self, arg: str, /) -> None: ...

    @property
    def thrusters(self) -> list[Thruster]:
        """Its thrusters, by unique name (spec 0027)."""

    @thrusters.setter
    def thrusters(self, arg: Sequence[Thruster] | Sequence[str | dict], /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: Spacecraft, /) -> bool: ...

    def copy(self) -> Spacecraft: ...

    def __copy__(self) -> Spacecraft: ...

    def __deepcopy__(self, memo: object) -> Spacecraft: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> Spacecraft:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """
        The field table as data (spec 0032 section 8.1): this type's and every type it reaches.
        """

class BodyList:
    @overload
    def __init__(self) -> None:
        """Default constructor"""

    @overload
    def __init__(self, arg: BodyList, /) -> None:
        """Copy constructor"""

    @overload
    def __init__(self, arg: Iterable[Body], /) -> None:
        """Construct from an iterable object"""

    def __len__(self) -> int: ...

    def __bool__(self) -> bool:
        """Check whether the vector is nonempty"""

    def __repr__(self) -> str: ...

    def __iter__(self) -> Iterator[Body]: ...

    @overload
    def __getitem__(self, arg: int, /) -> Body: ...

    @overload
    def __getitem__(self, arg: slice, /) -> BodyList: ...

    def clear(self) -> None:
        """Remove all items from list."""

    def append(self, arg: Body, /) -> None:
        """Append ``arg`` to the end of the list."""

    def insert(self, arg0: int, arg1: Body, /) -> None:
        """Insert object ``arg1`` before index ``arg0``."""

    def pop(self, index: int = ...) -> Body:
        """Remove and return item at ``index`` (default last)."""

    def extend(self, arg: BodyList, /) -> None:
        """Extend ``self`` by appending elements from ``arg``."""

    @overload
    def __setitem__(self, arg0: int, arg1: Body, /) -> None: ...

    @overload
    def __setitem__(self, arg0: slice, arg1: BodyList, /) -> None: ...

    @overload
    def __delitem__(self, arg: int, /) -> None: ...

    @overload
    def __delitem__(self, arg: slice, /) -> None: ...

class Dynamics:
    """The dynamics of one object about a fixed centre."""

    def __init__(self, *, name: str = '', center: str = '', span: lunorbit._lunorbit.universe.Span | dict | None = None, forces: lunorbit._lunorbit.universe.ForceList | Sequence[lunorbit._lunorbit.universe.PointMass | lunorbit._lunorbit.universe.ZonalJ2 | lunorbit._lunorbit.universe.ThirdBody | lunorbit._lunorbit.universe.SphericalHarmonics | lunorbit._lunorbit.universe.Drag | lunorbit._lunorbit.universe.SolarRadiationPressure | lunorbit._lunorbit.universe.Empirical | lunorbit._lunorbit.universe.SolidTides | lunorbit._lunorbit.universe.Thrust | lunorbit._lunorbit.universe.CircularThreeBody | lunorbit._lunorbit.universe.Bicircular] | Sequence[str | dict] = ...) -> None: ...

    @property
    def name(self) -> str:
        """Name, for messages."""

    @name.setter
    def name(self, arg: str, /) -> None: ...

    @property
    def center(self) -> str:
        """The central body."""

    @center.setter
    def center(self, arg: str, /) -> None: ...

    @property
    def span(self) -> lunorbit._lunorbit.universe.Span | None:
        """
        Time interval the model covers. Without it, the common coverage of the ephemerides for the third bodies.
        """

    @span.setter
    def span(self, arg: lunorbit._lunorbit.universe.Span | dict | None, /) -> None: ...

    @property
    def forces(self) -> lunorbit._lunorbit.universe.ForceList:
        """Force terms, summed in this order."""

    @forces.setter
    def forces(self, arg: lunorbit._lunorbit.universe.ForceList | Sequence[str | dict], /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: Dynamics, /) -> bool: ...

    def copy(self) -> Dynamics: ...

    def __copy__(self) -> Dynamics: ...

    def __deepcopy__(self, memo: object) -> Dynamics: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> Dynamics:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """
        The field table as data (spec 0032 section 8.1): this type's and every type it reaches.
        """

class ModelDescription:
    """A lunorbit model: ephemerides, bodies, parameters and dynamics."""

    def __init__(self, *, ephemerides: lunorbit._lunorbit.universe.PathList | Sequence[str | os.PathLike] = ..., bodies: BodyList | Sequence[Body] | Sequence[str | dict] = ..., parameters: lunorbit._lunorbit.universe.ParameterList | Sequence[lunorbit._lunorbit.universe.Parameter] | Sequence[str | dict] = ..., earth_orientation: lunorbit._lunorbit.universe.EarthOrientation | dict | None = None, orientations: lunorbit._lunorbit.universe.PathList | Sequence[str | os.PathLike] = ..., constants: lunorbit._lunorbit.universe.PathList | Sequence[str | os.PathLike] = ..., spacecraft: Spacecraft | dict | None = None, dynamics: Dynamics | dict = ...) -> None: ...

    @property
    def ephemerides(self) -> lunorbit._lunorbit.universe.PathList:
        """
        SPK files; relative paths resolve against the directory of this file. Later files take precedence.
        """

    @ephemerides.setter
    def ephemerides(self, arg: lunorbit._lunorbit.universe.PathList, /) -> None: ...

    @property
    def bodies(self) -> BodyList:
        """Bodies, by unique name."""

    @bodies.setter
    def bodies(self, arg: BodyList | Sequence[str | dict], /) -> None: ...

    @property
    def parameters(self) -> lunorbit._lunorbit.universe.ParameterList:
        """Parameters, by unique name."""

    @parameters.setter
    def parameters(self, arg: lunorbit._lunorbit.universe.ParameterList | Sequence[str | dict], /) -> None: ...

    @property
    def earth_orientation(self) -> lunorbit._lunorbit.universe.EarthOrientation | None:
        """
        The Earth's orientation, needed by spherical_harmonics and drag; relative paths as for the ephemerides.
        """

    @earth_orientation.setter
    def earth_orientation(self, arg: lunorbit._lunorbit.universe.EarthOrientation | dict | None, /) -> None: ...

    @property
    def orientations(self) -> lunorbit._lunorbit.universe.PathList:
        """
        Binary PCK files of a field's axes about another body (pa, me; spec 0035); relative paths as for the ephemerides.
        """

    @orientations.setter
    def orientations(self, arg: lunorbit._lunorbit.universe.PathList, /) -> None: ...

    @property
    def constants(self) -> lunorbit._lunorbit.universe.PathList:
        """
        Text kernels of a field's axes about another body: the frame kernel of pa and me, the IAU constants of iau; relative paths as for the ephemerides.
        """

    @constants.setter
    def constants(self, arg: lunorbit._lunorbit.universe.PathList, /) -> None: ...

    @property
    def spacecraft(self) -> Spacecraft | None:
        """The spacecraft: its mass, once for every term (spec 0027)."""

    @spacecraft.setter
    def spacecraft(self, arg: Spacecraft | dict | None, /) -> None: ...

    @property
    def dynamics(self) -> Dynamics:
        """The dynamics."""

    @dynamics.setter
    def dynamics(self, arg: Dynamics | dict, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: ModelDescription, /) -> bool: ...

    def copy(self) -> ModelDescription: ...

    def __copy__(self) -> ModelDescription: ...

    def __deepcopy__(self, memo: object) -> ModelDescription: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> ModelDescription:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """
        The field table as data (spec 0032 section 8.1): this type's and every type it reaches.
        """

    @staticmethod
    def read(text: str, *, file: str = ...) -> ModelDescription:
        """A model description from YAML text; `file` names the text in an error."""

    def write(self) -> str:
        """Its document: YAML text that read reads back to the same description."""

    def save(self, path: str | os.PathLike) -> None:
        """Its document written to a file (see write)."""

    @staticmethod
    def schema() -> str:
        """The JSON Schema of model files."""

    def build(self, *, directory: str | os.PathLike | None = ...) -> Model:
        """
        The description checked and its model built; relative data files' paths are taken against `directory` (the working directory where none is given).
        """

class Model:
    """A built model: immutable, shareable between threads."""

    @staticmethod
    def load(path: str | os.PathLike) -> Model:
        """
        A model file read and built; its data files' paths relative to the file.
        """

    @property
    def parameters(self) -> list[float]:
        """Nominal parameter values, in index order."""

    @property
    def parameter_names(self) -> list[str]: ...

    def parameter_index(self, name: str) -> int | None: ...

    @property
    def span(self) -> lunorbit._lunorbit.universe.Span | None:
        """The span the model covers; None: no limit."""

    @property
    def description(self) -> ModelDescription: ...

    def __repr__(self) -> str: ...

class Trajectory:
    """A propagated arc with dense output (spec 0003's stored trajectory)."""

    @property
    def start(self) -> lunorbit._lunorbit.Epoch: ...

    @property
    def end(self) -> lunorbit._lunorbit.Epoch: ...

    @property
    def x(self) -> Annotated[NDArray[numpy.float64], dict(shape=(6), order='C')]:
        """The final state."""

    @property
    def steps(self) -> int:
        """
        Accepted steps (Stormer-Cowell: its steps and the DOP853 steps of its start and end piece).
        """

    @property
    def evaluations(self) -> int:
        """Evaluations of the dynamics."""

    def state(self, epoch: lunorbit._lunorbit.Epoch | str) -> Annotated[NDArray[numpy.float64], dict(shape=(6), order='C')]:
        """The state at an epoch of the arc (dense output)."""

    def __repr__(self) -> str: ...

def propagate(model: Model, t0: lunorbit._lunorbit.Epoch | str, x0: Annotated[NDArray[numpy.float64], dict(shape=(6), order='C')], t1: lunorbit._lunorbit.Epoch | str, *, method: str = ..., step: float | None = ..., order: int = ..., rtol: float | None = ..., atol: float | None = ...) -> Trajectory:
    """
    Propagates x0 = (r [km], v [km/s]) from t0 to t1 with the nominal parameters. method='dop853' (default: rtol = atol = 1e-12) or 'stormer_cowell' (spec 0013: a fixed step in seconds, by default from the step rule for orders 8, 10 and 12; the order 4 to 14; rtol and atol of its DOP853 start and end piece, default 1e-13).
    """

class Derivatives:
    """The state and its derivatives at an epoch of an arc."""

    @property
    def x(self) -> Annotated[NDArray[numpy.float64], dict(shape=(6), order='C')]: ...

    @property
    def phi(self) -> Annotated[NDArray[numpy.float64], dict(shape=(6, 6), order='F')]:
        """d x / d x0 (the state transition matrix)"""

    @property
    def psi(self) -> Annotated[NDArray[numpy.float64], dict(shape=(6, None), order='F')]:
        """d x / d p, one column per model parameter"""

    @property
    def chi(self) -> Annotated[NDArray[numpy.float64], dict(shape=(6), order='C')]:
        """d x / d t0 (zero without epoch partials)"""

    def __repr__(self) -> str: ...

class Arc:
    """
    A propagated arc with derivatives with respect to x0, the parameters and t0.
    """

    def at(self, epoch: lunorbit._lunorbit.Epoch | str) -> Derivatives:
        """
        The state, the STM and the parameter (and epoch) derivatives at an epoch of the arc.
        """

    def __repr__(self) -> str: ...

def propagate_derivatives(model: Model, t0: lunorbit._lunorbit.Epoch | str, x0: Annotated[NDArray[numpy.float64], dict(shape=(6), order='C')], t1: lunorbit._lunorbit.Epoch | str, *, parameters: Mapping[str, float] = ..., epoch: bool = ..., method: str = ..., step: float | None = ..., order: int = ..., rtol: float | None = ..., atol: float | None = ...) -> Arc:
    """
    Propagates with derivatives with respect to x0, every model parameter (values from `parameters`, nominal otherwise) and, with epoch=True, the initial epoch. method, step, order, rtol and atol as for propagate.
    """

class SegmentDerivatives:
    """The state of a segmented arc and its derivatives at an epoch."""

    @property
    def x(self) -> Annotated[NDArray[numpy.float64], dict(shape=(6), order='C')]: ...

    @property
    def phi(self) -> Annotated[NDArray[numpy.float64], dict(shape=(6, 6), order='F')]:
        """d x / d x0 (the state transition matrix)"""

    @property
    def chi(self) -> Annotated[NDArray[numpy.float64], dict(shape=(6), order='C')]:
        """d x / d t0 (zero without epoch partials)"""

    @property
    def psi(self) -> dict[str, Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='F')]]:
        """
        d x / d p by parameter name: one column, or one per segment for a parameter in `segments`
        """

    def __repr__(self) -> str: ...

class SegmentedArc:
    """
    An arc in segments, with parameter values per segment (spec 0014, "Segments").
    """

    @property
    def epochs(self) -> list[lunorbit._lunorbit.Epoch]:
        """t0, the boundaries and t1."""

    @property
    def steps(self) -> int:
        """Accepted steps of all segments."""

    @property
    def evaluations(self) -> int:
        """Evaluations of the dynamics."""

    def at(self, epoch: lunorbit._lunorbit.Epoch | str) -> SegmentDerivatives:
        """The state and its derivatives at an epoch of the arc."""

    def __repr__(self) -> str: ...

def propagate_segments(model: Model, t0: lunorbit._lunorbit.Epoch | str, x0: Annotated[NDArray[numpy.float64], dict(shape=(6), order='C')], t1: lunorbit._lunorbit.Epoch | str, *, boundaries: Sequence[lunorbit._lunorbit.Epoch | str] = ..., segments: Mapping[str, Sequence[float]] = ..., parameters: Mapping[str, float] = ..., epoch: bool = ..., method: str = ..., step: float | None = ..., order: int = ..., rtol: float | None = ..., atol: float | None = ...) -> SegmentedArc:
    """
    Propagates in segments split at `boundaries` (epochs strictly between t0 and t1), with derivatives with respect to x0, every model parameter and, with epoch=True, the initial epoch (spec 0014). A parameter in `segments` takes one value per segment (len(boundaries) + 1 values); the others one value, from `parameters` or nominal. method, step, order, rtol and atol as for propagate.
    """

class MeanElements:
    """Elements averaged over a nodal period (spec 0021 (3), (4))."""

    @property
    def elements(self) -> Annotated[NDArray[numpy.float64], dict(shape=(6), order='C')]:
        """
        The averages as a row of lunorbit.orbits' `circular` form: a, ex, ey, i, raan, u; raan and u belong to `epoch`.
        """

    @property
    def epoch(self) -> lunorbit._lunorbit.Epoch:
        """The middle of the period."""

    @property
    def start(self) -> lunorbit._lunorbit.Epoch:
        """The ascending node the period starts at."""

    @property
    def end(self) -> lunorbit._lunorbit.Epoch:
        """The next ascending node."""

    @property
    def period(self) -> float:
        """The nodal period [s]."""

    def __repr__(self) -> str: ...

def mean_elements(model: Model, t0: lunorbit._lunorbit.Epoch | str, x0: Annotated[NDArray[numpy.float64], dict(shape=(6), order='C')], mu: float, *, panels: int = ...) -> MeanElements:
    """
    The mean elements of the model's orbit from x0 at t0 (ICRF): the osculating elements averaged over the first nodal period after t0, from one ascending node to the next (spec 0021 (3), (4)); `panels` of eight Gauss-Legendre nodes.
    """

def itrf_to_icrf(model: Model, t: lunorbit._lunorbit.Epoch | str) -> tuple[Annotated[NDArray[numpy.float64], dict(shape=(3, 3), order='F')], Annotated[NDArray[numpy.float64], dict(shape=(3, 3), order='F')]]:
    """
    R and dR/dt [1/s] of the IERS 2010 rotation from ITRF to ICRF at t (the model's earth_orientation, spec 0011): r_icrf = R r_itrf, v_icrf = R v_itrf + dR/dt r_itrf.
    """
