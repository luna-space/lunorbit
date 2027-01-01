"""
The universe (spec 0042 section 4.2): its bodies, axes, stations, spacecraft and dynamics with their forces, read from and written to its document, and evaluated: a point's state about another along named axes, the rotation and the transform between two axes; the stations' geometry.
"""

from collections.abc import Iterable, Iterator, Sequence
import os
import pathlib
from typing import Annotated, overload

import numpy
from numpy.typing import NDArray

import lunorbit._lunorbit
import lunorbit._lunorbit.model
import lunorbit._lunorbit.trajectory


class Shape:
    """A body's shape: an oblate spheroid about the z-axis of its axes."""

    def __init__(self, *, equatorial_radius: float | str = 0.0, flattening: float = 0.0) -> None: ...

    @property
    def equatorial_radius(self) -> float:
        """Equatorial radius. [km]"""

    @equatorial_radius.setter
    def equatorial_radius(self, arg: float | str, /) -> None: ...

    @property
    def flattening(self) -> float:
        """Flattening (a - b) / a (default 0: a sphere)."""

    @flattening.setter
    def flattening(self, arg: float, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: Shape, /) -> bool: ...

    def copy(self) -> Shape: ...

    def __copy__(self) -> Shape: ...

    def __deepcopy__(self, memo: object) -> Shape: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> Shape:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """
        The field table as data (spec 0032 section 8.1): this type's and every type it reaches.
        """

class Parameter:
    """
    A model parameter: forces refer to it by name; its value can be changed, or differentiated, per run.
    """

    def __init__(self, *, name: str = '', value: float = 1.0) -> None: ...

    @property
    def name(self) -> str:
        """Unique name."""

    @name.setter
    def name(self, arg: str, /) -> None: ...

    @property
    def value(self) -> float:
        """Nominal value (default 1)."""

    @value.setter
    def value(self, arg: float, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: Parameter, /) -> bool: ...

    def copy(self) -> Parameter: ...

    def __copy__(self) -> Parameter: ...

    def __deepcopy__(self, memo: object) -> Parameter: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> Parameter:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """
        The field table as data (spec 0032 section 8.1): this type's and every type it reaches.
        """

class PointMass:
    """Point-mass gravity of the centre."""

    def __init__(self, *, body: str = '', scale: str = '') -> None: ...

    @property
    def body(self) -> str:
        """The centre."""

    @body.setter
    def body(self, arg: str, /) -> None: ...

    @property
    def scale(self) -> str:
        """Parameter that multiplies the acceleration."""

    @scale.setter
    def scale(self, arg: str, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: PointMass, /) -> bool: ...

    def copy(self) -> PointMass: ...

    def __copy__(self) -> PointMass: ...

    def __deepcopy__(self, memo: object) -> PointMass: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> PointMass:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """
        The field table as data (spec 0032 section 8.1): this type's and every type it reaches.
        """

class ZonalJ2:
    """J2 gravity of the centre; the centre needs a radius."""

    def __init__(self, *, body: str = '', scale: str = '') -> None: ...

    @property
    def body(self) -> str:
        """The centre."""

    @body.setter
    def body(self, arg: str, /) -> None: ...

    @property
    def scale(self) -> str:
        """Parameter that multiplies the acceleration."""

    @scale.setter
    def scale(self, arg: str, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: ZonalJ2, /) -> bool: ...

    def copy(self) -> ZonalJ2: ...

    def __copy__(self) -> ZonalJ2: ...

    def __deepcopy__(self, memo: object) -> ZonalJ2: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> ZonalJ2:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """
        The field table as data (spec 0032 section 8.1): this type's and every type it reaches.
        """

class ThirdBody:
    """Point-mass perturbation of a third body, from the ephemerides."""

    def __init__(self, *, body: str = '', scale: str = '', indirect_oblateness: bool = False) -> None: ...

    @property
    def body(self) -> str:
        """The third body; not the centre."""

    @body.setter
    def body(self, arg: str, /) -> None: ...

    @property
    def scale(self) -> str:
        """Parameter that multiplies the acceleration."""

    @scale.setter
    def scale(self, arg: str, /) -> None: ...

    @property
    def indirect_oblateness(self) -> bool:
        """
        Add the acceleration of the centre by the body through the centre's J2.
        """

    @indirect_oblateness.setter
    def indirect_oblateness(self, arg: bool, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: ThirdBody, /) -> bool: ...

    def copy(self) -> ThirdBody: ...

    def __copy__(self) -> ThirdBody: ...

    def __deepcopy__(self, memo: object) -> ThirdBody: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> ThirdBody:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """
        The field table as data (spec 0032 section 8.1): this type's and every type it reaches.
        """

class SphericalHarmonics:
    """
    Spherical-harmonic gravity of the centre in its body-fixed axes, degrees 2 to `degree` (spec 0012): the Earth's in ITRF, another body's in the axes of its `model` (spec 0035).
    """

    def __init__(self, *, body: str = '', scale: str = '', field: str | os.PathLike = ..., degree: int = 0, order: int = 0, epoch: object | None = None, model: str | None = None) -> None: ...

    @property
    def body(self) -> str:
        """The centre."""

    @body.setter
    def body(self, arg: str, /) -> None: ...

    @property
    def scale(self) -> str:
        """Parameter that multiplies the acceleration."""

    @scale.setter
    def scale(self, arg: str, /) -> None: ...

    @property
    def field(self) -> pathlib.Path:
        """
        ICGEM .gfc file or PDS SHADR table, fully normalised; relative paths resolve against the directory of this file.
        """

    @field.setter
    def field(self, arg: str | os.PathLike, /) -> None: ...

    @property
    def degree(self) -> int:
        """Highest degree (2 to 200)."""

    @degree.setter
    def degree(self, arg: int, /) -> None: ...

    @property
    def order(self) -> int:
        """Highest order (at most the degree)."""

    @order.setter
    def order(self, arg: int, /) -> None: ...

    @property
    def epoch(self) -> lunorbit._lunorbit.Epoch | None:
        """
        Epoch of the time-variable coefficients (gfct with drifts). Without it, the start of the span.
        """

    @epoch.setter
    def epoch(self, arg: lunorbit._lunorbit.Epoch | str | None, /) -> None: ...

    @property
    def model(self) -> str | None:
        """
        The field's axes: the Earth's ITRF without it (from earth_orientation); another body's pa, me or iau, from the orientations and constants (the field's file states its frame: GL1800F's is pa).
        """

    @model.setter
    def model(self, arg: str | None, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: SphericalHarmonics, /) -> bool: ...

    def copy(self) -> SphericalHarmonics: ...

    def __copy__(self) -> SphericalHarmonics: ...

    def __deepcopy__(self, memo: object) -> SphericalHarmonics: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> SphericalHarmonics:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """
        The field table as data (spec 0032 section 8.1): this type's and every type it reaches.
        """

class ExponentialAtmosphere:
    """
    Density reference_density exp( -( h - reference_height ) / scale_height ) on the geodetic height h.
    """

    def __init__(self, *, reference_height: float | str = 0.0, reference_density: float | str = 0.0, scale_height: float | str = 0.0) -> None: ...

    @property
    def reference_height(self) -> float:
        """Height of the reference density. [km]"""

    @reference_height.setter
    def reference_height(self, arg: float | str, /) -> None: ...

    @property
    def reference_density(self) -> float:
        """Density at the reference height. [kg/km^3]"""

    @reference_density.setter
    def reference_density(self, arg: float | str, /) -> None: ...

    @property
    def scale_height(self) -> float:
        """Scale height. [km]"""

    @scale_height.setter
    def scale_height(self, arg: float | str, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: ExponentialAtmosphere, /) -> bool: ...

    def copy(self) -> ExponentialAtmosphere: ...

    def __copy__(self) -> ExponentialAtmosphere: ...

    def __deepcopy__(self, memo: object) -> ExponentialAtmosphere: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> ExponentialAtmosphere:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """
        The field table as data (spec 0032 section 8.1): this type's and every type it reaches.
        """

class Nrlmsise00Atmosphere:
    """
    NRLMSISE-00's effective mass density for drag (spec 0016), with every switch on and the Ap array (or the daily Ap).
    """

    def __init__(self, *, space_weather: str | os.PathLike = ..., daily_ap: bool = False) -> None: ...

    @property
    def space_weather(self) -> pathlib.Path:
        """
        CelesTrak's SW-All.csv; its daily rows must cover the span from four days before its start to a day after its end. Relative paths resolve against the directory of this file.
        """

    @space_weather.setter
    def space_weather(self, arg: str | os.PathLike, /) -> None: ...

    @property
    def daily_ap(self) -> bool:
        """
        The magnetic activity from the day's Ap alone (NRL's SW(9) = 1) in place of the 3-hour Ap array (the default, false).
        """

    @daily_ap.setter
    def daily_ap(self, arg: bool, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: Nrlmsise00Atmosphere, /) -> bool: ...

    def copy(self) -> Nrlmsise00Atmosphere: ...

    def __copy__(self) -> Nrlmsise00Atmosphere: ...

    def __deepcopy__(self, memo: object) -> Nrlmsise00Atmosphere: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> Nrlmsise00Atmosphere:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """
        The field table as data (spec 0032 section 8.1): this type's and every type it reaches.
        """

class Drag:
    """
    Cannonball drag in the centre's atmosphere, co-rotating with ITRF (spec 0014); the centre (the Earth) needs a shape, and the model earth_orientation.
    """

    def __init__(self, *, body: str = '', scale: str = '', area: float | str = 0.0, mass: float | str = 0.0, cd: float = 0.0, atmosphere: ExponentialAtmosphere | Nrlmsise00Atmosphere | dict = ..., mass_parameter: str = '') -> None: ...

    @property
    def body(self) -> str:
        """The centre; the Earth."""

    @body.setter
    def body(self, arg: str, /) -> None: ...

    @property
    def scale(self) -> str:
        """
        Parameter that multiplies the acceleration (cd: 1 and scale: Cd estimate cd).
        """

    @scale.setter
    def scale(self, arg: str, /) -> None: ...

    @property
    def area(self) -> float:
        """Cross-section area. [km^2]"""

    @area.setter
    def area(self, arg: float | str, /) -> None: ...

    @property
    def mass(self) -> float:
        """Mass; none where the model has a spacecraft (spec 0027). [kg]"""

    @mass.setter
    def mass(self, arg: float | str, /) -> None: ...

    @property
    def cd(self) -> float:
        """Drag coefficient."""

    @cd.setter
    def cd(self, arg: float, /) -> None: ...

    @property
    def atmosphere(self) -> ExponentialAtmosphere | Nrlmsise00Atmosphere:
        """Density model."""

    @atmosphere.setter
    def atmosphere(self, arg: ExponentialAtmosphere | Nrlmsise00Atmosphere | dict, /) -> None: ...

    @property
    def mass_parameter(self) -> str:
        """
        Parameter that is the spacecraft's mass [kg] (spec 0026): the term acts on mass / its value; on every drag and radiation pressure term or on none.
        """

    @mass_parameter.setter
    def mass_parameter(self, arg: str, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: Drag, /) -> bool: ...

    def copy(self) -> Drag: ...

    def __copy__(self) -> Drag: ...

    def __deepcopy__(self, memo: object) -> Drag: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> Drag:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """
        The field table as data (spec 0032 section 8.1): this type's and every type it reaches.
        """

class SolarRadiationPressure:
    """
    Cannonball solar radiation pressure with a conical shadow (spec 0014); occulters and the Sun need a shape (their radii).
    """

    def __init__(self, *, body: str = '', scale: str = '', area: float | str = 0.0, mass: float | str = 0.0, cr: float = 0.0, occulters: Sequence[str] = ..., mass_parameter: str = '') -> None: ...

    @property
    def body(self) -> str:
        """The source; the Sun."""

    @body.setter
    def body(self, arg: str, /) -> None: ...

    @property
    def scale(self) -> str:
        """
        Parameter that multiplies the acceleration (cr: 1 and scale: Cr estimate cr).
        """

    @scale.setter
    def scale(self, arg: str, /) -> None: ...

    @property
    def area(self) -> float:
        """Cross-section area. [km^2]"""

    @area.setter
    def area(self, arg: float | str, /) -> None: ...

    @property
    def mass(self) -> float:
        """Mass; none where the model has a spacecraft (spec 0027). [kg]"""

    @mass.setter
    def mass(self, arg: float | str, /) -> None: ...

    @property
    def cr(self) -> float:
        """Reflectivity coefficient."""

    @cr.setter
    def cr(self, arg: float, /) -> None: ...

    @property
    def occulters(self) -> list[str]:
        """Bodies that cast shadows (at most four); the centre may be one."""

    @occulters.setter
    def occulters(self, arg: Sequence[str], /) -> None: ...

    @property
    def mass_parameter(self) -> str:
        """
        Parameter that is the spacecraft's mass [kg] (spec 0026): the term acts on mass / its value; on every drag and radiation pressure term or on none.
        """

    @mass_parameter.setter
    def mass_parameter(self, arg: str, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: SolarRadiationPressure, /) -> bool: ...

    def copy(self) -> SolarRadiationPressure: ...

    def __copy__(self) -> SolarRadiationPressure: ...

    def __deepcopy__(self, memo: object) -> SolarRadiationPressure: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> SolarRadiationPressure:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """
        The field table as data (spec 0032 section 8.1): this type's and every type it reaches.
        """

class Empirical:
    """
    Accelerations in the radial, along-track and cross-track directions about the centre (spec 0014): constant, and once per revolution (a cosine and a sine of the argument of latitude from the ascending node on ICRF's equator); each component is a parameter whose value is the acceleration in km/s^2.
    """

    def __init__(self, *, body: str = '', radial: str = '', along_track: str = '', cross_track: str = '', radial_cos: str = '', radial_sin: str = '', along_track_cos: str = '', along_track_sin: str = '', cross_track_cos: str = '', cross_track_sin: str = '') -> None: ...

    @property
    def body(self) -> str:
        """The centre."""

    @body.setter
    def body(self, arg: str, /) -> None: ...

    @property
    def radial(self) -> str:
        """Parameter of the radial component (km/s^2)."""

    @radial.setter
    def radial(self, arg: str, /) -> None: ...

    @property
    def along_track(self) -> str:
        """Parameter of the along-track component (km/s^2)."""

    @along_track.setter
    def along_track(self, arg: str, /) -> None: ...

    @property
    def cross_track(self) -> str:
        """Parameter of the cross-track component (km/s^2)."""

    @cross_track.setter
    def cross_track(self, arg: str, /) -> None: ...

    @property
    def radial_cos(self) -> str:
        """Parameter of the radial component's cosine amplitude (km/s^2)."""

    @radial_cos.setter
    def radial_cos(self, arg: str, /) -> None: ...

    @property
    def radial_sin(self) -> str:
        """Parameter of the radial component's sine amplitude (km/s^2)."""

    @radial_sin.setter
    def radial_sin(self, arg: str, /) -> None: ...

    @property
    def along_track_cos(self) -> str:
        """Parameter of the along-track component's cosine amplitude (km/s^2)."""

    @along_track_cos.setter
    def along_track_cos(self, arg: str, /) -> None: ...

    @property
    def along_track_sin(self) -> str:
        """Parameter of the along-track component's sine amplitude (km/s^2)."""

    @along_track_sin.setter
    def along_track_sin(self, arg: str, /) -> None: ...

    @property
    def cross_track_cos(self) -> str:
        """Parameter of the cross-track component's cosine amplitude (km/s^2)."""

    @cross_track_cos.setter
    def cross_track_cos(self, arg: str, /) -> None: ...

    @property
    def cross_track_sin(self) -> str:
        """Parameter of the cross-track component's sine amplitude (km/s^2)."""

    @cross_track_sin.setter
    def cross_track_sin(self, arg: str, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: Empirical, /) -> bool: ...

    def copy(self) -> Empirical: ...

    def __copy__(self) -> Empirical: ...

    def __deepcopy__(self, memo: object) -> Empirical: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> Empirical:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """
        The field table as data (spec 0032 section 8.1): this type's and every type it reaches.
        """

class Thrust:
    """
    A thruster's thrust over the spacecraft's mass, with its mass flow (spec 0027): three components that are parameters whose values are the thrust in kN, held in the orbital frame (radial, along_track, cross_track: RTN about the centre) or fixed in ICRF (x, y, z); not both. With a spacecraft, the term names its thruster and gives no mass; without one, it gives its specific_impulse and mass.
    """

    def __init__(self, *, body: str = '', radial: str = '', along_track: str = '', cross_track: str = '', x: str = '', y: str = '', z: str = '', thruster: str = '', specific_impulse: float | str = 0.0, mass: float | str = 0.0, mass_parameter: str = '') -> None: ...

    @property
    def body(self) -> str:
        """The centre (the RTN axes are about it)."""

    @body.setter
    def body(self, arg: str, /) -> None: ...

    @property
    def radial(self) -> str:
        """Parameter of the radial component (kN)."""

    @radial.setter
    def radial(self, arg: str, /) -> None: ...

    @property
    def along_track(self) -> str:
        """Parameter of the along-track component (kN)."""

    @along_track.setter
    def along_track(self, arg: str, /) -> None: ...

    @property
    def cross_track(self) -> str:
        """Parameter of the cross-track component (kN)."""

    @cross_track.setter
    def cross_track(self, arg: str, /) -> None: ...

    @property
    def x(self) -> str:
        """Parameter of the ICRF x component (kN)."""

    @x.setter
    def x(self, arg: str, /) -> None: ...

    @property
    def y(self) -> str:
        """Parameter of the ICRF y component (kN)."""

    @y.setter
    def y(self, arg: str, /) -> None: ...

    @property
    def z(self) -> str:
        """Parameter of the ICRF z component (kN)."""

    @z.setter
    def z(self, arg: str, /) -> None: ...

    @property
    def thruster(self) -> str:
        """The spacecraft's thruster: its specific impulse."""

    @thruster.setter
    def thruster(self, arg: str, /) -> None: ...

    @property
    def specific_impulse(self) -> float:
        """Specific impulse; none with a spacecraft. [s]"""

    @specific_impulse.setter
    def specific_impulse(self, arg: float | str, /) -> None: ...

    @property
    def mass(self) -> float:
        """Mass; none where the model has a spacecraft. [kg]"""

    @mass.setter
    def mass(self, arg: float | str, /) -> None: ...

    @property
    def mass_parameter(self) -> str:
        """
        Parameter that is the spacecraft's mass [kg] (spec 0026); none where the model has a spacecraft.
        """

    @mass_parameter.setter
    def mass_parameter(self, arg: str, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: Thrust, /) -> bool: ...

    def copy(self) -> Thrust: ...

    def __copy__(self) -> Thrust: ...

    def __deepcopy__(self, memo: object) -> Thrust: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> Thrust:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """
        The field table as data (spec 0032 section 8.1): this type's and every type it reaches.
        """

class SolidTides:
    """
    The solid Earth tides of the IERS Conventions 2010 (spec 0016): the changes of the centre's geopotential coefficients of degree 2 to 4 raised by the tide-raising bodies; the centre (the Earth) needs the model's earth_orientation.
    """

    def __init__(self, *, body: str = '', scale: str = '', bodies: Sequence[str] = ..., frequency_dependence: bool = True, pole_tide: bool = True) -> None: ...

    @property
    def body(self) -> str:
        """The centre; the Earth."""

    @body.setter
    def body(self, arg: str, /) -> None: ...

    @property
    def scale(self) -> str:
        """Parameter that multiplies the acceleration."""

    @scale.setter
    def scale(self, arg: str, /) -> None: ...

    @property
    def bodies(self) -> list[str]:
        """The tide-raising bodies (the Moon and the Sun), each a body with a gm."""

    @bodies.setter
    def bodies(self, arg: Sequence[str], /) -> None: ...

    @property
    def frequency_dependence(self) -> bool:
        """
        Step 2: the frequency dependence of the Love numbers k2m (IERS Tables 6.5a-c).
        """

    @frequency_dependence.setter
    def frequency_dependence(self, arg: bool, /) -> None: ...

    @property
    def pole_tide(self) -> bool:
        """The solid Earth pole tide (IERS section 6.4)."""

    @pole_tide.setter
    def pole_tide(self, arg: bool, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: SolidTides, /) -> bool: ...

    def copy(self) -> SolidTides: ...

    def __copy__(self) -> SolidTides: ...

    def __deepcopy__(self, memo: object) -> SolidTides: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> SolidTides:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """
        The field table as data (spec 0032 section 8.1): this type's and every type it reaches.
        """

class CircularThreeBody:
    """
    The circular restricted three-body problem (spec 0032 section 11): the primary and the secondary on circles about their barycentre, the dynamics' centre, in the plane of ICRF's x and y, the secondary on +x at the epoch; the dynamics' whole gravity, with thrust alone beside it.
    """

    def __init__(self, *, body: str = '', secondary: str = '', distance: float | str = 0.0, epoch: object = ...) -> None: ...

    @property
    def body(self) -> str:
        """The primary."""

    @body.setter
    def body(self, arg: str, /) -> None: ...

    @property
    def secondary(self) -> str:
        """The secondary."""

    @secondary.setter
    def secondary(self, arg: str, /) -> None: ...

    @property
    def distance(self) -> float:
        """The two bodies' distance. [km]"""

    @distance.setter
    def distance(self, arg: float | str, /) -> None: ...

    @property
    def epoch(self) -> lunorbit._lunorbit.Epoch:
        """Where the secondary is on ICRF's +x."""

    @epoch.setter
    def epoch(self, arg: lunorbit._lunorbit.Epoch | str, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: CircularThreeBody, /) -> bool: ...

    def copy(self) -> CircularThreeBody: ...

    def __copy__(self) -> CircularThreeBody: ...

    def __deepcopy__(self, memo: object) -> CircularThreeBody: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> CircularThreeBody:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """
        The field table as data (spec 0032 section 8.1): this type's and every type it reaches.
        """

class Bicircular:
    """
    The bicircular model (spec 0032 section 11): the circular restricted three-body problem's two bodies and the Sun on a circle about their barycentre in their plane, at the Keplerian rate of the three gm; the dynamics' whole gravity, with thrust alone beside it.
    """

    def __init__(self, *, body: str = '', secondary: str = '', distance: float | str = 0.0, epoch: object = ..., sun: str = '', sun_distance: float | str = 0.0, sun_angle: float | str = 0.0) -> None: ...

    @property
    def body(self) -> str:
        """The primary."""

    @body.setter
    def body(self, arg: str, /) -> None: ...

    @property
    def secondary(self) -> str:
        """The secondary."""

    @secondary.setter
    def secondary(self, arg: str, /) -> None: ...

    @property
    def distance(self) -> float:
        """The two bodies' distance. [km]"""

    @distance.setter
    def distance(self, arg: float | str, /) -> None: ...

    @property
    def epoch(self) -> lunorbit._lunorbit.Epoch:
        """Where the secondary is on ICRF's +x."""

    @epoch.setter
    def epoch(self, arg: lunorbit._lunorbit.Epoch | str, /) -> None: ...

    @property
    def sun(self) -> str:
        """The Sun."""

    @sun.setter
    def sun(self, arg: str, /) -> None: ...

    @property
    def sun_distance(self) -> float:
        """The Sun's distance from the barycentre. [km]"""

    @sun_distance.setter
    def sun_distance(self, arg: float | str, /) -> None: ...

    @property
    def sun_angle(self) -> float:
        """The Sun's angle from the secondary's direction at the epoch. [rad]"""

    @sun_angle.setter
    def sun_angle(self, arg: float | str, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: Bicircular, /) -> bool: ...

    def copy(self) -> Bicircular: ...

    def __copy__(self) -> Bicircular: ...

    def __deepcopy__(self, memo: object) -> Bicircular: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> Bicircular:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """
        The field table as data (spec 0032 section 8.1): this type's and every type it reaches.
        """

class EarthOrientation:
    """
    The Earth's orientation, ITRF to ICRF (IERS Conventions 2010, spec 0011).
    """

    def __init__(self, *, precession_nutation: PathList | Sequence[str | os.PathLike] = ..., eop: str | os.PathLike = ...) -> None: ...

    @property
    def precession_nutation(self) -> PathList:
        """
        The IERS tables 5.2a, 5.2b and 5.2d (X, Y and s + XY/2 of IAU 2006/2000A), in this order.
        """

    @precession_nutation.setter
    def precession_nutation(self, arg: PathList, /) -> None: ...

    @property
    def eop(self) -> pathlib.Path:
        """IERS finals2000A file (UT1 - UTC, pole coordinates, dX, dY)."""

    @eop.setter
    def eop(self, arg: str | os.PathLike, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: EarthOrientation, /) -> bool: ...

    def copy(self) -> EarthOrientation: ...

    def __copy__(self) -> EarthOrientation: ...

    def __deepcopy__(self, memo: object) -> EarthOrientation: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> EarthOrientation:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """
        The field table as data (spec 0032 section 8.1): this type's and every type it reaches.
        """

class Span:
    """Time interval the model covers."""

    def __init__(self, *, start: object = ..., end: object = ...) -> None: ...

    @property
    def start(self) -> lunorbit._lunorbit.Epoch:
        """First epoch."""

    @start.setter
    def start(self, arg: lunorbit._lunorbit.Epoch | str, /) -> None: ...

    @property
    def end(self) -> lunorbit._lunorbit.Epoch:
        """Last epoch."""

    @end.setter
    def end(self, arg: lunorbit._lunorbit.Epoch | str, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: Span, /) -> bool: ...

    def copy(self) -> Span: ...

    def __copy__(self) -> Span: ...

    def __deepcopy__(self, memo: object) -> Span: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> Span:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """
        The field table as data (spec 0032 section 8.1): this type's and every type it reaches.
        """

class ParameterList:
    @overload
    def __init__(self) -> None:
        """Default constructor"""

    @overload
    def __init__(self, arg: ParameterList, /) -> None:
        """Copy constructor"""

    @overload
    def __init__(self, arg: Iterable[Parameter], /) -> None:
        """Construct from an iterable object"""

    def __len__(self) -> int: ...

    def __bool__(self) -> bool:
        """Check whether the vector is nonempty"""

    def __repr__(self) -> str: ...

    def __iter__(self) -> Iterator[Parameter]: ...

    @overload
    def __getitem__(self, arg: int, /) -> Parameter: ...

    @overload
    def __getitem__(self, arg: slice, /) -> ParameterList: ...

    def clear(self) -> None:
        """Remove all items from list."""

    def append(self, arg: Parameter, /) -> None:
        """Append ``arg`` to the end of the list."""

    def insert(self, arg0: int, arg1: Parameter, /) -> None:
        """Insert object ``arg1`` before index ``arg0``."""

    def pop(self, index: int = ...) -> Parameter:
        """Remove and return item at ``index`` (default last)."""

    def extend(self, arg: ParameterList, /) -> None:
        """Extend ``self`` by appending elements from ``arg``."""

    @overload
    def __setitem__(self, arg0: int, arg1: Parameter, /) -> None: ...

    @overload
    def __setitem__(self, arg0: slice, arg1: ParameterList, /) -> None: ...

    @overload
    def __delitem__(self, arg: int, /) -> None: ...

    @overload
    def __delitem__(self, arg: slice, /) -> None: ...

class ForceList:
    @overload
    def __init__(self) -> None:
        """Default constructor"""

    @overload
    def __init__(self, arg: ForceList, /) -> None:
        """Copy constructor"""

    @overload
    def __init__(self, arg: Iterable[PointMass | ZonalJ2 | ThirdBody | SphericalHarmonics | Drag | SolarRadiationPressure | Empirical | SolidTides | Thrust | CircularThreeBody | Bicircular], /) -> None:
        """Construct from an iterable object"""

    def __len__(self) -> int: ...

    def __bool__(self) -> bool:
        """Check whether the vector is nonempty"""

    def __repr__(self) -> str: ...

    def __iter__(self) -> Iterator[PointMass | ZonalJ2 | ThirdBody | SphericalHarmonics | Drag | SolarRadiationPressure | Empirical | SolidTides | Thrust | CircularThreeBody | Bicircular]: ...

    @overload
    def __getitem__(self, arg: int, /) -> PointMass | ZonalJ2 | ThirdBody | SphericalHarmonics | Drag | SolarRadiationPressure | Empirical | SolidTides | Thrust | CircularThreeBody | Bicircular: ...

    @overload
    def __getitem__(self, arg: slice, /) -> ForceList: ...

    def clear(self) -> None:
        """Remove all items from list."""

    def append(self, arg: PointMass | ZonalJ2 | ThirdBody | SphericalHarmonics | Drag | SolarRadiationPressure | Empirical | SolidTides | Thrust | CircularThreeBody | Bicircular, /) -> None:
        """Append ``arg`` to the end of the list."""

    def insert(self, arg0: int, arg1: PointMass | ZonalJ2 | ThirdBody | SphericalHarmonics | Drag | SolarRadiationPressure | Empirical | SolidTides | Thrust | CircularThreeBody | Bicircular, /) -> None:
        """Insert object ``arg1`` before index ``arg0``."""

    def pop(self, index: int = ...) -> PointMass | ZonalJ2 | ThirdBody | SphericalHarmonics | Drag | SolarRadiationPressure | Empirical | SolidTides | Thrust | CircularThreeBody | Bicircular:
        """Remove and return item at ``index`` (default last)."""

    def extend(self, arg: ForceList, /) -> None:
        """Extend ``self`` by appending elements from ``arg``."""

    @overload
    def __setitem__(self, arg0: int, arg1: PointMass | ZonalJ2 | ThirdBody | SphericalHarmonics | Drag | SolarRadiationPressure | Empirical | SolidTides | Thrust | CircularThreeBody | Bicircular, /) -> None: ...

    @overload
    def __setitem__(self, arg0: slice, arg1: ForceList, /) -> None: ...

    @overload
    def __delitem__(self, arg: int, /) -> None: ...

    @overload
    def __delitem__(self, arg: slice, /) -> None: ...

class PathList:
    @overload
    def __init__(self) -> None:
        """Default constructor"""

    @overload
    def __init__(self, arg: PathList, /) -> None:
        """Copy constructor"""

    @overload
    def __init__(self, arg: Iterable[str | os.PathLike], /) -> None:
        """Construct from an iterable object"""

    def __len__(self) -> int: ...

    def __bool__(self) -> bool:
        """Check whether the vector is nonempty"""

    def __repr__(self) -> str: ...

    def __iter__(self) -> Iterator[pathlib.Path]: ...

    @overload
    def __getitem__(self, arg: int, /) -> pathlib.Path: ...

    @overload
    def __getitem__(self, arg: slice, /) -> PathList: ...

    def clear(self) -> None:
        """Remove all items from list."""

    def append(self, arg: str | os.PathLike, /) -> None:
        """Append ``arg`` to the end of the list."""

    def insert(self, arg0: int, arg1: str | os.PathLike, /) -> None:
        """Insert object ``arg1`` before index ``arg0``."""

    def pop(self, index: int = ...) -> pathlib.Path:
        """Remove and return item at ``index`` (default last)."""

    def extend(self, arg: PathList, /) -> None:
        """Extend ``self`` by appending elements from ``arg``."""

    @overload
    def __setitem__(self, arg0: int, arg1: str | os.PathLike, /) -> None: ...

    @overload
    def __setitem__(self, arg0: slice, arg1: PathList, /) -> None: ...

    @overload
    def __delitem__(self, arg: int, /) -> None: ...

    @overload
    def __delitem__(self, arg: slice, /) -> None: ...

    def __eq__(self, arg: object, /) -> bool: ...

    def __ne__(self, arg: object, /) -> bool: ...

    @overload
    def __contains__(self, arg: str | os.PathLike, /) -> bool: ...

    @overload
    def __contains__(self, arg: object, /) -> bool: ...

    def count(self, arg: str | os.PathLike, /) -> int:
        """Return number of occurrences of ``arg``."""

    def remove(self, arg: str | os.PathLike, /) -> None:
        """Remove first occurrence of ``arg``."""

speed_of_light: float = ...

wgs84_equatorial_radius: float = ...

wgs84_flattening: float = ...

class LookAngles:
    """What a station sees of a satellite (spec 0022 (4))."""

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
        """[km/s], positive while the satellite recedes."""

    def __repr__(self) -> str: ...

def station_position(latitude: float, longitude: float, height: float, *, equatorial_radius: float = ..., flattening: float = ...) -> Annotated[NDArray[numpy.float64], dict(shape=(3), order='C')]:
    """
    The station's position in ITRF [km] from its geodetic latitude, longitude [rad] and height [km] on the ellipsoid (default WGS84; spec 0022 (1)).
    """

def topocentric_axes(latitude: float, longitude: float) -> Annotated[NDArray[numpy.float64], dict(shape=(3, 3), order='F')]:
    """
    The station's east, north and up unit vectors in ITRF components, as the rows of a matrix: it takes an ITRF vector to east, north, up (spec 0022 (3)).
    """

def look_angles(r: Annotated[NDArray[numpy.float64], dict(shape=(3), order='C')], v: Annotated[NDArray[numpy.float64], dict(shape=(3), order='C')], latitude: float, longitude: float, height: float, *, equatorial_radius: float = ..., flattening: float = ...) -> LookAngles:
    """
    The satellite at r [km] with velocity v [km/s] (ITRF, v in the rotating axes) seen from the station: azimuth, elevation, range and range rate (spec 0022 (2), (4)). Geometric and instantaneous: no light time, no refraction.
    """

def doppler_shift(range_rate: float, frequency: float) -> float:
    """
    The one-way Doppler shift [Hz] of a downlink at `frequency` [Hz] for a range rate [km/s], to first order in v / c (spec 0022 (5)).
    """

def mask_elevation(azimuth: float, constant: float = ..., horizon: Sequence[tuple[float, float]] = ...) -> float:
    """
    The station's mask at `azimuth` [rad, in [0, 2 pi)]: `constant` without a horizon, else straight lines between the horizon's (azimuth, elevation) points [rad], round through north (spec 0022 (6)).
    """

class ConstantSources:
    """The kernels that gave a body's constants, as resolution writes them."""

    def __init__(self, *, gm: str | os.PathLike | None = None, radius: str | os.PathLike | None = None, shape: str | os.PathLike | None = None) -> None: ...

    @property
    def gm(self) -> pathlib.Path | None:
        """The kernel of its gm."""

    @gm.setter
    def gm(self, arg: str | os.PathLike | None, /) -> None: ...

    @property
    def radius(self) -> pathlib.Path | None:
        """The kernel of its radius."""

    @radius.setter
    def radius(self, arg: str | os.PathLike | None, /) -> None: ...

    @property
    def shape(self) -> pathlib.Path | None:
        """The kernel of its shape."""

    @shape.setter
    def shape(self, arg: str | os.PathLike | None, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: ConstantSources, /) -> bool: ...

    def copy(self) -> ConstantSources: ...

    def __copy__(self) -> ConstantSources: ...

    def __deepcopy__(self, memo: object) -> ConstantSources: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> ConstantSources:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """
        The field table as data (spec 0032 section 8.1): this type's and every type it reaches.
        """

class Body:
    """
    A body, by its name alone or with the constants that replace the kernels': its NAIF ID, gravitational parameter, gravity field and shape.
    """

    def __init__(self, *, name: str = '', naif_id: int | None = None, gm: float | str | None = None, radius: float | str | None = None, j2: float | None = None, shape: Shape | dict | None = None, sources: ConstantSources | dict | None = None) -> None: ...

    @property
    def name(self) -> str:
        """
        Its name, unique among the bodies; forces and centres refer to the body by it.
        """

    @name.setter
    def name(self, arg: str, /) -> None: ...

    @property
    def naif_id(self) -> int | None:
        """
        NAIF ID in the ephemerides and the kernels; none: NAIF's id of the name.
        """

    @naif_id.setter
    def naif_id(self, arg: int | None, /) -> None: ...

    @property
    def gm(self) -> float | None:
        """Gravitational parameter; none: BODYnnn_GM of the kernels. [km^3/s^2]"""

    @gm.setter
    def gm(self, arg: float | str | None, /) -> None: ...

    @property
    def radius(self) -> float | None:
        """
        Reference radius of the gravity field; none: the first of BODYnnn_RADII of the kernels. [km]
        """

    @radius.setter
    def radius(self, arg: float | str | None, /) -> None: ...

    @property
    def j2(self) -> float | None:
        """Unnormalised J2 of the gravity field."""

    @j2.setter
    def j2(self, arg: float | None, /) -> None: ...

    @property
    def shape(self) -> Shape | None:
        """
        Shape, for heights, stations, drag and shadows; none: the spheroid of BODYnnn_RADII of the kernels, where its first two radii are equal.
        """

    @shape.setter
    def shape(self, arg: Shape | dict | None, /) -> None: ...

    @property
    def sources(self) -> ConstantSources | None:
        """
        The kernels that gave its constants: written by resolution, read and ignored (resolution writes them anew).
        """

    @sources.setter
    def sources(self, arg: ConstantSources | dict | None, /) -> None: ...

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
    """A thruster: its thrust at the full setting and its specific impulse."""

    def __init__(self, *, name: str = '', thrust: lunorbit._lunorbit.trajectory.Adjustable | str | dict = ..., specific_impulse: lunorbit._lunorbit.trajectory.Adjustable | str | dict = ...) -> None: ...

    @property
    def name(self) -> str:
        """
        Its name, unique among the spacecraft's thrusters; a thrust term names it.
        """

    @name.setter
    def name(self, arg: str, /) -> None: ...

    @property
    def thrust(self) -> lunorbit._lunorbit.trajectory.Adjustable:
        """Thrust at the full setting. [kN]"""

    @thrust.setter
    def thrust(self, arg: lunorbit._lunorbit.trajectory.Adjustable | str | dict, /) -> None: ...

    @property
    def specific_impulse(self) -> lunorbit._lunorbit.trajectory.Adjustable:
        """Specific impulse. [s]"""

    @specific_impulse.setter
    def specific_impulse(self, arg: lunorbit._lunorbit.trajectory.Adjustable | str | dict, /) -> None: ...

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

class ThrusterList:
    @overload
    def __init__(self) -> None:
        """Default constructor"""

    @overload
    def __init__(self, arg: ThrusterList, /) -> None:
        """Copy constructor"""

    @overload
    def __init__(self, arg: Iterable[Thruster], /) -> None:
        """Construct from an iterable object"""

    def __len__(self) -> int: ...

    def __bool__(self) -> bool:
        """Check whether the vector is nonempty"""

    def __repr__(self) -> str: ...

    def __iter__(self) -> Iterator[Thruster]: ...

    @overload
    def __getitem__(self, arg: int, /) -> Thruster: ...

    @overload
    def __getitem__(self, arg: slice, /) -> ThrusterList: ...

    @overload
    def __getitem__(self, name: str) -> Thruster:
        """The entry of that name."""

    def clear(self) -> None:
        """Remove all items from list."""

    def append(self, arg: Thruster, /) -> None:
        """Append ``arg`` to the end of the list."""

    def insert(self, arg0: int, arg1: Thruster, /) -> None:
        """Insert object ``arg1`` before index ``arg0``."""

    def pop(self, index: int = ...) -> Thruster:
        """Remove and return item at ``index`` (default last)."""

    def extend(self, arg: ThrusterList, /) -> None:
        """Extend ``self`` by appending elements from ``arg``."""

    @overload
    def __setitem__(self, arg0: int, arg1: Thruster, /) -> None: ...

    @overload
    def __setitem__(self, arg0: slice, arg1: ThrusterList, /) -> None: ...

    @overload
    def __delitem__(self, arg: int, /) -> None: ...

    @overload
    def __delitem__(self, arg: slice, /) -> None: ...

    @overload
    def __contains__(self, name: str) -> bool: ...

    @overload
    def __contains__(self, other: object) -> bool: ...

    def names(self) -> list[str]:
        """The entries' names, in their order."""

class Spacecraft:
    """
    A spacecraft: what does not change along a trajectory. Its mass is a state's (ADR-0032 decision 5).
    """

    def __init__(self, *, name: str = '', thrusters: ThrusterList | Sequence[Thruster] | Sequence[str | dict] = ...) -> None: ...

    @property
    def name(self) -> str:
        """Its name, unique among the spacecraft; a trajectory names it."""

    @name.setter
    def name(self, arg: str, /) -> None: ...

    @property
    def thrusters(self) -> ThrusterList:
        """Its thrusters."""

    @thrusters.setter
    def thrusters(self, arg: ThrusterList | Sequence[str | dict], /) -> None: ...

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

class Dynamics:
    """
    A dynamics: force terms about a central body, with the parameters they name; an arc names it.
    """

    def __init__(self, *, name: str = '', center: str = ..., span: Span | dict | None = None, parameters: ParameterList | Sequence[Parameter] | Sequence[str | dict] = ..., forces: ForceList | Sequence[PointMass | ZonalJ2 | ThirdBody | SphericalHarmonics | Drag | SolarRadiationPressure | Empirical | SolidTides | Thrust | CircularThreeBody | Bicircular] | Sequence[str | dict] = ...) -> None: ...

    @property
    def name(self) -> str:
        """Its name, unique among the dynamics; an arc names it."""

    @name.setter
    def name(self, arg: str, /) -> None: ...

    @property
    def center(self) -> str:
        """The central body, one of the bodies."""

    @center.setter
    def center(self, arg: str, /) -> None: ...

    @property
    def span(self) -> Span | None:
        """
        Time interval the dynamics covers. Without it, the common coverage of the ephemerides for the third bodies.
        """

    @span.setter
    def span(self, arg: Span | dict | None, /) -> None: ...

    @property
    def parameters(self) -> ParameterList:
        """Parameters, by unique name, that the forces name."""

    @parameters.setter
    def parameters(self, arg: ParameterList | Sequence[str | dict], /) -> None: ...

    @property
    def forces(self) -> ForceList:
        """Force terms, summed in this order."""

    @forces.setter
    def forces(self, arg: ForceList | Sequence[str | dict], /) -> None: ...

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

    @overload
    def __getitem__(self, name: str) -> Body:
        """The entry of that name."""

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

    @overload
    def __contains__(self, name: str) -> bool: ...

    @overload
    def __contains__(self, other: object) -> bool: ...

    def names(self) -> list[str]:
        """The entries' names, in their order."""

class SpacecraftList:
    @overload
    def __init__(self) -> None:
        """Default constructor"""

    @overload
    def __init__(self, arg: SpacecraftList, /) -> None:
        """Copy constructor"""

    @overload
    def __init__(self, arg: Iterable[Spacecraft], /) -> None:
        """Construct from an iterable object"""

    def __len__(self) -> int: ...

    def __bool__(self) -> bool:
        """Check whether the vector is nonempty"""

    def __repr__(self) -> str: ...

    def __iter__(self) -> Iterator[Spacecraft]: ...

    @overload
    def __getitem__(self, arg: int, /) -> Spacecraft: ...

    @overload
    def __getitem__(self, arg: slice, /) -> SpacecraftList: ...

    @overload
    def __getitem__(self, name: str) -> Spacecraft:
        """The entry of that name."""

    def clear(self) -> None:
        """Remove all items from list."""

    def append(self, arg: Spacecraft, /) -> None:
        """Append ``arg`` to the end of the list."""

    def insert(self, arg0: int, arg1: Spacecraft, /) -> None:
        """Insert object ``arg1`` before index ``arg0``."""

    def pop(self, index: int = ...) -> Spacecraft:
        """Remove and return item at ``index`` (default last)."""

    def extend(self, arg: SpacecraftList, /) -> None:
        """Extend ``self`` by appending elements from ``arg``."""

    @overload
    def __setitem__(self, arg0: int, arg1: Spacecraft, /) -> None: ...

    @overload
    def __setitem__(self, arg0: slice, arg1: SpacecraftList, /) -> None: ...

    @overload
    def __delitem__(self, arg: int, /) -> None: ...

    @overload
    def __delitem__(self, arg: slice, /) -> None: ...

    @overload
    def __contains__(self, name: str) -> bool: ...

    @overload
    def __contains__(self, other: object) -> bool: ...

    def names(self) -> list[str]:
        """The entries' names, in their order."""

class DynamicsList:
    @overload
    def __init__(self) -> None:
        """Default constructor"""

    @overload
    def __init__(self, arg: DynamicsList, /) -> None:
        """Copy constructor"""

    @overload
    def __init__(self, arg: Iterable[Dynamics], /) -> None:
        """Construct from an iterable object"""

    def __len__(self) -> int: ...

    def __bool__(self) -> bool:
        """Check whether the vector is nonempty"""

    def __repr__(self) -> str: ...

    def __iter__(self) -> Iterator[Dynamics]: ...

    @overload
    def __getitem__(self, arg: int, /) -> Dynamics: ...

    @overload
    def __getitem__(self, arg: slice, /) -> DynamicsList: ...

    @overload
    def __getitem__(self, name: str) -> Dynamics:
        """The entry of that name."""

    def clear(self) -> None:
        """Remove all items from list."""

    def append(self, arg: Dynamics, /) -> None:
        """Append ``arg`` to the end of the list."""

    def insert(self, arg0: int, arg1: Dynamics, /) -> None:
        """Insert object ``arg1`` before index ``arg0``."""

    def pop(self, index: int = ...) -> Dynamics:
        """Remove and return item at ``index`` (default last)."""

    def extend(self, arg: DynamicsList, /) -> None:
        """Extend ``self`` by appending elements from ``arg``."""

    @overload
    def __setitem__(self, arg0: int, arg1: Dynamics, /) -> None: ...

    @overload
    def __setitem__(self, arg0: slice, arg1: DynamicsList, /) -> None: ...

    @overload
    def __delitem__(self, arg: int, /) -> None: ...

    @overload
    def __delitem__(self, arg: slice, /) -> None: ...

    @overload
    def __contains__(self, name: str) -> bool: ...

    @overload
    def __contains__(self, other: object) -> bool: ...

    def names(self) -> list[str]:
        """The entries' names, in their order."""

class Axes:
    """
    Named axes of orbital elements, Cartesian states, a fraction's arcs and node events (spec 0032 sections 7.1, 9.1 and 10.3); 'icrf' needs no entry.
    """

    def __init__(self, *, name: str = '', type: str = 'equator', body: str = ..., model: str | None = None, secondary: str | None = None, epoch: object | None = None) -> None: ...

    @property
    def name(self) -> str:
        """
        Its name, unique among the axes, not 'icrf'; elements, fractions and events name it.
        """

    @name.setter
    def name(self, arg: str, /) -> None: ...

    @property
    def type(self) -> str:
        """The axes' type."""

    @type.setter
    def type(self, arg: str, /) -> None: ...

    @property
    def body(self) -> str:
        """
        The body whose equator or rotating axes they are, or the first of two bodies'.
        """

    @body.setter
    def body(self, arg: str, /) -> None: ...

    @property
    def model(self) -> str | None:
        """
        Where a body's equator or body-fixed axes come from; required but for the Earth's (ITRF, its equator the CIP's); none for two bodies' axes.
        """

    @model.setter
    def model(self, arg: str | None, /) -> None: ...

    @property
    def secondary(self) -> str | None:
        """The second of two bodies' axes (type rotating); none for the others."""

    @secondary.setter
    def secondary(self, arg: str | None, /) -> None: ...

    @property
    def epoch(self) -> lunorbit._lunorbit.Epoch | None:
        """
        The axes fixed at this epoch; none: at the epoch of each use (of date).
        """

    @epoch.setter
    def epoch(self, arg: lunorbit._lunorbit.Epoch | str | None, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: Axes, /) -> bool: ...

    def copy(self) -> Axes: ...

    def __copy__(self) -> Axes: ...

    def __deepcopy__(self, memo: object) -> Axes: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> Axes:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """
        The field table as data (spec 0032 section 8.1): this type's and every type it reaches.
        """

class AxesList:
    @overload
    def __init__(self) -> None:
        """Default constructor"""

    @overload
    def __init__(self, arg: AxesList, /) -> None:
        """Copy constructor"""

    @overload
    def __init__(self, arg: Iterable[Axes], /) -> None:
        """Construct from an iterable object"""

    def __len__(self) -> int: ...

    def __bool__(self) -> bool:
        """Check whether the vector is nonempty"""

    def __repr__(self) -> str: ...

    def __iter__(self) -> Iterator[Axes]: ...

    @overload
    def __getitem__(self, arg: int, /) -> Axes: ...

    @overload
    def __getitem__(self, arg: slice, /) -> AxesList: ...

    @overload
    def __getitem__(self, name: str) -> Axes:
        """The entry of that name."""

    def clear(self) -> None:
        """Remove all items from list."""

    def append(self, arg: Axes, /) -> None:
        """Append ``arg`` to the end of the list."""

    def insert(self, arg0: int, arg1: Axes, /) -> None:
        """Insert object ``arg1`` before index ``arg0``."""

    def pop(self, index: int = ...) -> Axes:
        """Remove and return item at ``index`` (default last)."""

    def extend(self, arg: AxesList, /) -> None:
        """Extend ``self`` by appending elements from ``arg``."""

    @overload
    def __setitem__(self, arg0: int, arg1: Axes, /) -> None: ...

    @overload
    def __setitem__(self, arg0: slice, arg1: AxesList, /) -> None: ...

    @overload
    def __delitem__(self, arg: int, /) -> None: ...

    @overload
    def __delitem__(self, arg: slice, /) -> None: ...

    @overload
    def __contains__(self, name: str) -> bool: ...

    @overload
    def __contains__(self, other: object) -> bool: ...

    def names(self) -> list[str]:
        """The entries' names, in their order."""

class HorizonPoint:
    """
    A point of a station's horizon (spec 0022 (6)): the lowest elevation it tracks at towards an azimuth.
    """

    def __init__(self, *, azimuth: float | str = 0.0, elevation: float | str = 0.0) -> None: ...

    @property
    def azimuth(self) -> float:
        """From north towards east, 0 to 360 deg. [rad]"""

    @azimuth.setter
    def azimuth(self, arg: float | str, /) -> None: ...

    @property
    def elevation(self) -> float:
        """The lowest elevation tracked there. [rad]"""

    @elevation.setter
    def elevation(self, arg: float | str, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: HorizonPoint, /) -> bool: ...

    def copy(self) -> HorizonPoint: ...

    def __copy__(self) -> HorizonPoint: ...

    def __deepcopy__(self, memo: object) -> HorizonPoint: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> HorizonPoint:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """
        The field table as data (spec 0032 section 8.1): this type's and every type it reaches.
        """

class Station:
    """
    A ground station (spec 0032 section 9.3, spec 0022): geodetic on its body's ellipsoid, turning with the body's body-fixed axes.
    """

    def __init__(self, *, name: str = '', body: str = ..., axes: str = ..., latitude: float | str = 0.0, longitude: float | str = 0.0, height: float | str = 0.0, mask: float | str = 0.0, horizon: Sequence[HorizonPoint] | Sequence[str | dict] = ...) -> None: ...

    @property
    def name(self) -> str:
        """
        Its name, unique among the stations; its functions name it, as STATION.FUNCTION.
        """

    @name.setter
    def name(self, arg: str, /) -> None: ...

    @property
    def body(self) -> str:
        """
        The body it stands on, one of the universe's; the body's shape is its ellipsoid.
        """

    @body.setter
    def body(self, arg: str, /) -> None: ...

    @property
    def axes(self) -> str:
        """
        The body's body-fixed axes it turns with: the universe's, of type body_fixed.
        """

    @axes.setter
    def axes(self, arg: str, /) -> None: ...

    @property
    def latitude(self) -> float:
        """Geodetic latitude. [rad]"""

    @latitude.setter
    def latitude(self, arg: float | str, /) -> None: ...

    @property
    def longitude(self) -> float:
        """Longitude, east. [rad]"""

    @longitude.setter
    def longitude(self, arg: float | str, /) -> None: ...

    @property
    def height(self) -> float:
        """Above the body's ellipsoid. [km]"""

    @height.setter
    def height(self, arg: float | str, /) -> None: ...

    @property
    def mask(self) -> float:
        """The lowest elevation it tracks at; none: 0 deg. [rad]"""

    @mask.setter
    def mask(self, arg: float | str, /) -> None: ...

    @property
    def horizon(self) -> list[HorizonPoint]:
        """
        The mask by azimuth: points sorted by azimuth, joined by straight lines round through north (spec 0022 (6)); none: the constant mask.
        """

    @horizon.setter
    def horizon(self, arg: Sequence[HorizonPoint] | Sequence[str | dict], /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: Station, /) -> bool: ...

    def copy(self) -> Station: ...

    def __copy__(self) -> Station: ...

    def __deepcopy__(self, memo: object) -> Station: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> Station:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """
        The field table as data (spec 0032 section 8.1): this type's and every type it reaches.
        """

class StationList:
    @overload
    def __init__(self) -> None:
        """Default constructor"""

    @overload
    def __init__(self, arg: StationList, /) -> None:
        """Copy constructor"""

    @overload
    def __init__(self, arg: Iterable[Station], /) -> None:
        """Construct from an iterable object"""

    def __len__(self) -> int: ...

    def __bool__(self) -> bool:
        """Check whether the vector is nonempty"""

    def __repr__(self) -> str: ...

    def __iter__(self) -> Iterator[Station]: ...

    @overload
    def __getitem__(self, arg: int, /) -> Station: ...

    @overload
    def __getitem__(self, arg: slice, /) -> StationList: ...

    @overload
    def __getitem__(self, name: str) -> Station:
        """The entry of that name."""

    def clear(self) -> None:
        """Remove all items from list."""

    def append(self, arg: Station, /) -> None:
        """Append ``arg`` to the end of the list."""

    def insert(self, arg0: int, arg1: Station, /) -> None:
        """Insert object ``arg1`` before index ``arg0``."""

    def pop(self, index: int = ...) -> Station:
        """Remove and return item at ``index`` (default last)."""

    def extend(self, arg: StationList, /) -> None:
        """Extend ``self`` by appending elements from ``arg``."""

    @overload
    def __setitem__(self, arg0: int, arg1: Station, /) -> None: ...

    @overload
    def __setitem__(self, arg0: slice, arg1: StationList, /) -> None: ...

    @overload
    def __delitem__(self, arg: int, /) -> None: ...

    @overload
    def __delitem__(self, arg: slice, /) -> None: ...

    @overload
    def __contains__(self, name: str) -> bool: ...

    @overload
    def __contains__(self, other: object) -> bool: ...

    def names(self) -> list[str]:
        """The entries' names, in their order."""

class _Kept:
    """
    What a universe's files are read into and the models built from them, kept by the universe's object between calls (spec 0042 section 4.2) and shared with the universes made from it. Threads may share it.
    """

class Universe:
    """
    A lunorbit universe: the bodies, the spacecraft and the dynamics a scenario's trajectories fly in.
    """

    def __init__(self, *, name: str = '', constants: PathList | Sequence[str | os.PathLike] = ..., ephemerides: PathList | Sequence[str | os.PathLike] = ..., orientations: PathList | Sequence[str | os.PathLike] = ..., earth_orientation: EarthOrientation | dict | None = None, bodies: BodyList | Sequence[Body] | Sequence[str | dict] = ..., spacecraft: SpacecraftList | Sequence[Spacecraft] | Sequence[str | dict] = ..., dynamics: DynamicsList | Sequence[Dynamics] | Sequence[str | dict] = ..., axes: AxesList | Sequence[Axes] | Sequence[str | dict] = ..., stations: StationList | Sequence[Station] | Sequence[str | dict] = ...) -> None: ...

    @property
    def name(self) -> str:
        """Its name, for messages and results."""

    @name.setter
    def name(self, arg: str, /) -> None: ...

    @property
    def constants(self) -> PathList:
        """
        NAIF text kernels of the bodies' constants (BODYnnn_GM, BODYnnn_RADII); relative paths resolve against the directory of this file.
        """

    @constants.setter
    def constants(self, arg: PathList, /) -> None: ...

    @property
    def ephemerides(self) -> PathList:
        """
        SPK files; relative paths resolve against the directory of this file. Later files take precedence.
        """

    @ephemerides.setter
    def ephemerides(self, arg: PathList, /) -> None: ...

    @property
    def orientations(self) -> PathList:
        """
        Binary PCK files of bodies' orientation (spec 0034: the Moon's principal axes, moon_pa_de440_200625.bpc); relative paths as for the ephemerides. Later files take precedence.
        """

    @orientations.setter
    def orientations(self, arg: PathList, /) -> None: ...

    @property
    def earth_orientation(self) -> EarthOrientation | None:
        """
        The Earth's orientation, needed by spherical_harmonics and drag; relative paths as for the ephemerides.
        """

    @earth_orientation.setter
    def earth_orientation(self, arg: EarthOrientation | dict | None, /) -> None: ...

    @property
    def bodies(self) -> BodyList:
        """The bodies."""

    @bodies.setter
    def bodies(self, arg: BodyList | Sequence[str | dict], /) -> None: ...

    @property
    def spacecraft(self) -> SpacecraftList:
        """The spacecraft."""

    @spacecraft.setter
    def spacecraft(self, arg: SpacecraftList | Sequence[str | dict], /) -> None: ...

    @property
    def dynamics(self) -> DynamicsList:
        """The dynamics."""

    @dynamics.setter
    def dynamics(self, arg: DynamicsList | Sequence[str | dict], /) -> None: ...

    @property
    def axes(self) -> AxesList:
        """Named axes (a body's equator or its rotating axes), beside 'icrf'."""

    @axes.setter
    def axes(self, arg: AxesList | Sequence[str | dict], /) -> None: ...

    @property
    def stations(self) -> StationList:
        """Ground stations, whose look the problem's functions take."""

    @stations.setter
    def stations(self, arg: StationList | Sequence[str | dict], /) -> None: ...

    def __eq__(self, arg: Universe, /) -> bool: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> Universe:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """
        The field table as data (spec 0032 section 8.1): this type's and every type it reaches.
        """

    def __repr__(self) -> str: ...

    def copy(self) -> Universe:
        """
        A copy, which shares what this one keeps of its files and models (told apart by what they are built from).
        """

    def __copy__(self) -> Universe: ...

    def __deepcopy__(self, memo: object) -> Universe: ...

    def __setattr__(self, name: object, value: object | None) -> None: ...

    @staticmethod
    def load(path: str | os.PathLike) -> Universe:
        """
        A universe file read and resolved (see resolved), its relative paths taken against its directory and made absolute there, so that it serves from anywhere. Every error collected (lunorbit.Error, one a line).
        """

    @staticmethod
    def read(text: str, *, file: str = ...) -> Universe:
        """
        A universe from YAML text, as written: not resolved (see resolved). Every error collected (lunorbit.Error, one a line); `file` names the text in them.
        """

    def resolved(self, directory: str | os.PathLike | None = ...) -> Universe:
        """
        A copy with every body's NAIF id, and gm and radius from the NAIF text kernels where the body gives none; every dynamics' bodies and every named axes checked. With `directory`, relative paths are taken against it and made absolute there, as load does with the file's; without, they stay as written. A universe built or changed by hand is resolved before it is evaluated or flown.
        """

    def write(self) -> str:
        """
        Its document: block-style YAML that read reads back to the same universe.
        """

    def save(self, path: str | os.PathLike) -> None:
        """Its document written to a file (see write)."""

    @staticmethod
    def schema() -> str:
        """The JSON Schema of universe documents."""

    @overload
    def state(self, point: str, epoch: lunorbit._lunorbit.Epoch | str, *, center: str, axes: str = ..., dynamics: str | None = ...) -> Annotated[NDArray[numpy.float64], dict(shape=(6), order='C')]:
        """
        The state of `point` about `center` at an epoch, [x, y, z, vx, vy, vz] in km and km/s along `axes`: each of the two a body or a station of the universe by its name, the axes icrf (the default) or one of the universe's. In axes that turn, the velocity is the one relative to them. Geometric: no light time. A list or a grid of epochs gives a row an epoch, the files read once. Named axes are read through `dynamics` (the universe's first by default; spec 0042 section 4.2). The universe resolved (load, resolved).
        """

    @overload
    def state(self, point: str, epoch: Sequence[lunorbit._lunorbit.Epoch | str], *, center: str, axes: str = ..., dynamics: str | None = ...) -> Annotated[NDArray[numpy.float64], dict(shape=(None, 6), order='C')]: ...

    @overload
    def rotation(self, source: str, target: str, epoch: lunorbit._lunorbit.Epoch | str, *, dynamics: str | None = ...) -> Annotated[NDArray[numpy.float64], dict(shape=(3, 3), order='C')]:
        """
        The 3 x 3 matrix R that takes a vector's components along the axes `source` into the axes `target` at an epoch, v_target = R v_source; a list or a grid of epochs gives n x 3 x 3. Each icrf or one of the universe's axes, read through `dynamics` (the universe's first by default).
        """

    @overload
    def rotation(self, source: str, target: str, epoch: Sequence[lunorbit._lunorbit.Epoch | str], *, dynamics: str | None = ...) -> Annotated[NDArray[numpy.float64], dict(shape=(None, 3, 3))]: ...

    @overload
    def transform(self, source: str, target: str, epoch: lunorbit._lunorbit.Epoch | str, *, dynamics: str | None = ...) -> Annotated[NDArray[numpy.float64], dict(shape=(6, 6), order='C')]:
        """
        The 6 x 6 matrix [[R, 0], [R_dot, R]] that takes a state [km, km/s] along the axes `source` into the axes `target` at an epoch, the velocity relative to each (SPICE's sxform), R as rotation's; a list or a grid of epochs gives n x 6 x 6.
        """

    @overload
    def transform(self, source: str, target: str, epoch: Sequence[lunorbit._lunorbit.Epoch | str], *, dynamics: str | None = ...) -> Annotated[NDArray[numpy.float64], dict(shape=(None, 6, 6))]: ...

    def model_description(self, dynamics: str, *, spacecraft: str | None = ..., mass: float = ...) -> lunorbit._lunorbit.model.ModelDescription:
        """
        Spec 0032 section 5.3: the model description (lunorbit.model.ModelDescription) of one of the resolved universe's dynamics, to change before it is built: its bodies, span, parameters and forces, the universe's ephemerides and Earth orientation; with a spacecraft of the universe, its thrusters and `mass` [kg] as the model's spacecraft. Its data files' paths are the universe's (Universe.load's are absolute). `model` gives the model itself.
        """

    def model(self, dynamics: str | None = ..., *, spacecraft: str | None = ..., mass: float | None = ...) -> lunorbit._lunorbit.model.Model:
        """
        The model of one of the resolved universe's dynamics, built (spec 0042 section 4.5, part 5): the one a flight of `spacecraft` flies in from `mass` [kg], kept by the universe, so that a second call gives the same model. `dynamics` and `spacecraft` are the universe's first where none is named; `mass` is needed where it acts (a dynamics with drag or radiation pressure). A universe without a spacecraft gives the dynamics' model alone, where no term has a mass. For what takes a built model: the transfer design's flights (lunorbit.transfer), lunorbit.model's propagations.
        """
