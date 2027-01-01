"""
The trajectory (spec 0042 section 4.3): a spacecraft's timeline of control points, arcs, impulses and matches, read from and written to its document, and flown; propagate, the flight of one orbit from a state; the flight, which answers for the spacecraft's state, its mass and any function's value at epochs, for the crossings and for the times a condition holds, as interval sets.
"""

from collections.abc import Iterable, Iterator, Sequence
import os
from typing import Annotated, overload

import numpy
from numpy.typing import NDArray

import lunorbit._lunorbit
import lunorbit._lunorbit._orbits
import lunorbit._lunorbit.universe


class Intervals:
    """
    A set of epochs as intervals in time order, none touching another, each longer than nothing (spec 0042 section 4.3): when a flight is in sunlight, in a station's view, within a range. An interval is a (start, end) pair of Epochs, both in the set; `a | b`, `a & b` and `a - b` are the epochs in either, in both, and in `a` and not in `b` (a single epoch left over is no interval). The ends are the epochs given, compared as Epochs are.
    """

    def __init__(self, pairs: Iterable[tuple[lunorbit._lunorbit.Epoch | str, lunorbit._lunorbit.Epoch | str]] = ()) -> None:
        """
        From (start, end) pairs of epochs or their texts, the pairs in any order: those that overlap or touch are joined, one that ends where it starts is left out, one that ends before it starts is an error.
        """

    def __len__(self) -> int: ...

    def __getitem__(self, index: int) -> tuple[lunorbit._lunorbit.Epoch, lunorbit._lunorbit.Epoch]:
        """Interval `index` in time order: its (start, end)."""

    def __iter__(self) -> Iterator[tuple[lunorbit._lunorbit.Epoch, lunorbit._lunorbit.Epoch]]: ...

    def __or__(self, other: Intervals) -> Intervals:
        """The epochs in either."""

    def __and__(self, other: Intervals) -> Intervals:
        """The epochs in both."""

    def __sub__(self, other: Intervals) -> Intervals:
        """The epochs in this set and not in the other."""

    def __eq__(self, other: Intervals) -> bool:
        """The same intervals: each end the same instant."""

    def __contains__(self, epoch: lunorbit._lunorbit.Epoch | str) -> bool:
        """Whether an epoch is in the set (an interval's ends are)."""

    def contains(self, epochs: Sequence[lunorbit._lunorbit.Epoch | str]) -> Annotated[NDArray[numpy.bool_], dict(shape=(None,), order='C')]:
        """
        Whether each of many epochs (a list, or a grid) is in the set: an array of booleans.
        """

    def durations(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')]:
        """Each interval's length [s], an array."""

    def total(self) -> float:
        """The intervals' lengths together [s]."""

    def lasting(self, seconds: float) -> Intervals:
        """Those of its intervals at least `seconds` long."""

    def __repr__(self) -> str: ...

class Adjustable:
    """
    A value an optimisation may change (spec 0032 section 1.2), in the field's internal unit (km, s, kg, rad, kN): its value, whether it is free, its bounds (None: unbounded) and its scale (None: the field's). A number where an Adjustable is expected is a fixed value.
    """

    @overload
    def __init__(self, value: float, free: bool = ..., min: float | None = ..., max: float | None = ..., scale: float | None = ...) -> None: ...

    @overload
    def __init__(self, arg: float, /) -> None: ...

    @property
    def value(self) -> float: ...

    @value.setter
    def value(self, arg: float, /) -> None: ...

    @property
    def free(self) -> bool: ...

    @free.setter
    def free(self, arg: bool, /) -> None: ...

    @property
    def min(self) -> float | None: ...

    @min.setter
    def min(self, arg: float | None, /) -> None: ...

    @property
    def max(self) -> float | None: ...

    @max.setter
    def max(self, arg: float | None, /) -> None: ...

    @property
    def scale(self) -> float | None: ...

    @scale.setter
    def scale(self, arg: float | None, /) -> None: ...

    def __float__(self) -> float: ...

    def __eq__(self, arg: Adjustable, /) -> bool: ...

    def __repr__(self) -> str: ...

    def copy(self) -> Adjustable: ...

    def __copy__(self) -> Adjustable: ...

    def __deepcopy__(self, memo: object) -> Adjustable: ...

    def __getstate__(self) -> tuple[float, bool, float | None, float | None, float | None]: ...

    def __setstate__(self, arg: tuple[float, bool, float | None, float | None, float | None], /) -> None: ...

class AdjustableEpoch:
    """
    An epoch an optimisation may change: its value, whether it is free, its bounds (epochs; None: unbounded) and its scale [s]. An Epoch where an AdjustableEpoch is expected is a fixed one.
    """

    @overload
    def __init__(self, value: lunorbit._lunorbit.Epoch | str, free: bool = ..., min: lunorbit._lunorbit.Epoch | str | None = ..., max: lunorbit._lunorbit.Epoch | str | None = ..., scale: float | None = ...) -> None: ...

    @overload
    def __init__(self, arg: lunorbit._lunorbit.Epoch | str, /) -> None: ...

    @property
    def value(self) -> lunorbit._lunorbit.Epoch: ...

    @value.setter
    def value(self, arg: lunorbit._lunorbit.Epoch | str, /) -> None: ...

    @property
    def free(self) -> bool: ...

    @free.setter
    def free(self, arg: bool, /) -> None: ...

    @property
    def min(self) -> lunorbit._lunorbit.Epoch | None: ...

    @min.setter
    def min(self, arg: lunorbit._lunorbit.Epoch | str | None, /) -> None: ...

    @property
    def max(self) -> lunorbit._lunorbit.Epoch | None: ...

    @max.setter
    def max(self, arg: lunorbit._lunorbit.Epoch | str | None, /) -> None: ...

    @property
    def scale(self) -> float | None: ...

    @scale.setter
    def scale(self, arg: float | None, /) -> None: ...

    def __eq__(self, arg: AdjustableEpoch, /) -> bool: ...

    def __repr__(self) -> str: ...

    def copy(self) -> AdjustableEpoch: ...

    def __copy__(self) -> AdjustableEpoch: ...

    def __deepcopy__(self, memo: object) -> AdjustableEpoch: ...

    def __getstate__(self) -> tuple[lunorbit._lunorbit.Epoch, bool, lunorbit._lunorbit.Epoch | None, lunorbit._lunorbit.Epoch | None, float | None]: ...

    def __setstate__(self, arg: tuple[lunorbit._lunorbit.Epoch | str, bool, lunorbit._lunorbit.Epoch | str | None, lunorbit._lunorbit.Epoch | str | None, float | None], /) -> None: ...

def fixed(value: float) -> Adjustable:
    """A fixed value."""

def free(value: float, min: float | None = ..., max: float | None = ..., scale: float | None = ...) -> Adjustable:
    """A free value (its first guess), with its bounds and scale where given."""

class AlongTrackLaw:
    """
    Along the RTN axes' T: in the orbit's plane, perpendicular to the radius, with the motion. No parameters.
    """

    def __init__(self, *) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: AlongTrackLaw, /) -> bool: ...

    def copy(self) -> AlongTrackLaw: ...

    def __copy__(self) -> AlongTrackLaw: ...

    def __deepcopy__(self, memo: object) -> AlongTrackLaw: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> AlongTrackLaw:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """
        The field table as data (spec 0032 section 8.1): this type's and every type it reaches.
        """

class SphericalLaw:
    """
    A direction by two angles in a frame: along it at zero, turned in the orbit's plane towards the outward axis, then out of the plane towards the orbital momentum.
    """

    def __init__(self, *, frame: str = 'rtn', in_plane: Adjustable | str | dict = ..., out_of_plane: Adjustable | str | dict = ...) -> None: ...

    @property
    def frame(self) -> str:
        """The axes: rtn or tnw of the state, or icrf, fixed in space."""

    @frame.setter
    def frame(self, arg: str, /) -> None: ...

    @property
    def in_plane(self) -> Adjustable:
        """
        The angle in the orbit's plane, towards the outward axis; in icrf the right ascension. [rad]
        """

    @in_plane.setter
    def in_plane(self, arg: Adjustable | str | dict, /) -> None: ...

    @property
    def out_of_plane(self) -> Adjustable:
        """
        The angle out of the orbit's plane, towards the orbital momentum; in icrf the declination. [rad]
        """

    @out_of_plane.setter
    def out_of_plane(self, arg: Adjustable | str | dict, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: SphericalLaw, /) -> bool: ...

    def copy(self) -> SphericalLaw: ...

    def __copy__(self) -> SphericalLaw: ...

    def __deepcopy__(self, memo: object) -> SphericalLaw: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> SphericalLaw:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """
        The field table as data (spec 0032 section 8.1): this type's and every type it reaches.
        """

class StereographicLaw:
    """
    A direction by the stereographic projection about a frame's along axis: smooth for every ( u, w ), along the axis at zero, its opposite only at infinity.
    """

    def __init__(self, *, frame: str = 'rtn', u: Adjustable | str | dict = ..., w: Adjustable | str | dict = ...) -> None: ...

    @property
    def frame(self) -> str:
        """The axes: rtn or tnw of the state, or icrf, fixed in space."""

    @frame.setter
    def frame(self, arg: str, /) -> None: ...

    @property
    def u(self) -> Adjustable:
        """Towards the outward axis (about half the in-plane angle near zero)."""

    @u.setter
    def u(self, arg: Adjustable | str | dict, /) -> None: ...

    @property
    def w(self) -> Adjustable:
        """
        Towards the orbital momentum (about half the out-of-plane angle near zero).
        """

    @w.setter
    def w(self, arg: Adjustable | str | dict, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: StereographicLaw, /) -> bool: ...

    def copy(self) -> StereographicLaw: ...

    def __copy__(self) -> StereographicLaw: ...

    def __deepcopy__(self, memo: object) -> StereographicLaw: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> StereographicLaw:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """
        The field table as data (spec 0032 section 8.1): this type's and every type it reaches.
        """

class CostateNode:
    """
    A node of a costates law (spec 0032 section 7.9): the five costates of ( ln p, f, g, h, k ), whether it is free (it moves on its sphere: four unknowns about its direction) and their scale (None: 1). A string where a CostateNode is expected is read as its line, '[~|=] l_lnp l_f l_g l_h l_k [| SCALE]'.
    """

    def __init__(self, value: object, free: bool = ..., scale: float | None = ...) -> None: ...

    @property
    def value(self) -> Annotated[NDArray[numpy.float64], dict(shape=(5), order='C')]: ...

    @value.setter
    def value(self, arg: Annotated[NDArray[numpy.float64], dict(shape=(5), order='C')], /) -> None: ...

    @property
    def free(self) -> bool: ...

    @free.setter
    def free(self, arg: bool, /) -> None: ...

    @property
    def scale(self) -> float | None: ...

    @scale.setter
    def scale(self, arg: float | None, /) -> None: ...

    def line(self) -> str | None:
        """Its line."""

    def __eq__(self, arg: CostateNode, /) -> bool: ...

    def __repr__(self) -> str: ...

class CostatesLaw:
    """
    The averaged design's law (spec 0032 section 7.9): the thrust along the primer of the osculating equinoctial elements ( p, f, g, h, k ) in fixed axes, the costates at nodes equally spaced over the arc's duration, linear between them.
    """

    def __init__(self, *, axes: str = ..., nodes: Sequence[CostateNode] | Sequence[str | dict] = ...) -> None: ...

    @property
    def axes(self) -> str:
        """The elements' axes: icrf, or the universe's axes fixed at an epoch."""

    @axes.setter
    def axes(self, arg: str, /) -> None: ...

    @property
    def nodes(self) -> list[CostateNode]:
        """
        Two nodes or more, the first at the arc's start and the last at its end: each the costates of ( ln p, f, g, h, k ), '~' or a scale freeing it on its sphere.
        """

    @nodes.setter
    def nodes(self, arg: Sequence[CostateNode] | Sequence[str | dict], /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: CostatesLaw, /) -> bool: ...

    def copy(self) -> CostatesLaw: ...

    def __copy__(self) -> CostatesLaw: ...

    def __deepcopy__(self, memo: object) -> CostatesLaw: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> CostatesLaw:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """
        The field table as data (spec 0032 section 8.1): this type's and every type it reaches.
        """

class ArcThrust:
    """
    An arc's thrust: a thruster, its law, its share of each revolution and what it does in the shadow.
    """

    def __init__(self, *, thruster: str = ..., law: str | AlongTrackLaw | SphericalLaw | StereographicLaw | CostatesLaw | dict = ..., fraction: Adjustable | str | dict | None = None, axes: str | None = None, eclipses: str | None = None, light_threshold: float | str | None = None) -> None: ...

    @property
    def thruster(self) -> str:
        """A thruster of the trajectory's spacecraft."""

    @thruster.setter
    def thruster(self, arg: str, /) -> None: ...

    @property
    def law(self) -> AlongTrackLaw | SphericalLaw | StereographicLaw | CostatesLaw:
        """The thrust's direction."""

    @law.setter
    def law(self, arg: AlongTrackLaw | SphericalLaw | StereographicLaw | CostatesLaw | dict, /) -> None: ...

    @property
    def fraction(self) -> Adjustable | None:
        """
        The share of each revolution with the engine on, the arcs centred on the nodes; none: 100 %. [1]
        """

    @fraction.setter
    def fraction(self, arg: Adjustable | str | dict | None, /) -> None: ...

    @property
    def axes(self) -> str | None:
        """
        With a fraction: the axes on whose equator's nodes its arcs are centred, icrf or the universe's.
        """

    @axes.setter
    def axes(self, arg: str | None, /) -> None: ...

    @property
    def eclipses(self) -> str | None:
        """
        In the shadow: thrust, or coast (the dynamics need the body's shadow: a radiation pressure term with occulters); none: thrust.
        """

    @eclipses.setter
    def eclipses(self, arg: str | None, /) -> None: ...

    @property
    def light_threshold(self) -> float | None:
        """
        With 'eclipses: coast': the shadow factor below which the engine is off, within ( 0, 1 ); none: 1/2. [1]
        """

    @light_threshold.setter
    def light_threshold(self, arg: float | str | None, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: ArcThrust, /) -> bool: ...

    def copy(self) -> ArcThrust: ...

    def __copy__(self) -> ArcThrust: ...

    def __deepcopy__(self, memo: object) -> ArcThrust: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> ArcThrust:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """
        The field table as data (spec 0032 section 8.1): this type's and every type it reaches.
        """

class ArcEvent:
    """
    The event that ends an arc ('apogee', 'perigee', 'ascending_node', 'descending_node', 'function') and which of its occurrences (1: the first after the arc's origin). A node is of the named axes' equator ('icrf' or the universe's axes), required for a node and refused for the others. A function's event (spec 0032 section 10.6): the function reaching `value` (in its internal unit) about `body`, in `axes` where it has them, 'rising', 'falling' or 'either'; or its line, ArcEvent('Moon.radial_velocity = 0 km/s rising'). A string where an ArcEvent is expected is read as an event's name or its line.
    """

    def __init__(self, event: str, axes: str | None = ..., occurrence: int = ..., function: str | None = ..., body: str | None = ..., station: str | None = ..., value: float | None = ..., direction: str | None = ...) -> None: ...

    @staticmethod
    def from_line(text: str) -> ArcEvent:
        """
        The event from its line: its name, a node's with its axes (ascending_node(icrf)), or a function's, [BODY.]FUNCTION[(AXES)] = VALUE [rising | falling | either] (spec 0032 section 10.6).
        """

    def line(self) -> str | None:
        """
        Its line in the internal units; None where only the long form says it (an occurrence after the first).
        """

    @property
    def event(self) -> str: ...

    @event.setter
    def event(self, arg: str, /) -> None: ...

    @property
    def axes(self) -> str | None: ...

    @axes.setter
    def axes(self, arg: str | None, /) -> None: ...

    @property
    def occurrence(self) -> int: ...

    @occurrence.setter
    def occurrence(self, arg: int, /) -> None: ...

    @property
    def function(self) -> str: ...

    @function.setter
    def function(self, arg: str, /) -> None: ...

    @property
    def body(self) -> str | None: ...

    @body.setter
    def body(self, arg: str | None, /) -> None: ...

    @property
    def station(self) -> str | None: ...

    @station.setter
    def station(self, arg: str | None, /) -> None: ...

    @property
    def value(self) -> float: ...

    @value.setter
    def value(self, arg: float, /) -> None: ...

    @property
    def direction(self) -> str: ...

    @direction.setter
    def direction(self, arg: str, /) -> None: ...

    def __eq__(self, arg: ArcEvent, /) -> bool: ...

    def __repr__(self) -> str: ...

class EndCondition:
    """
    Where an arc's propagation stops, flown forward or backward (spec 0032 section 12.1): one of a duration (an Adjustable in seconds, 0 or more), an epoch (an AdjustableEpoch) and an event (an ArcEvent). EndCondition('60 d'), EndCondition('2030-01-01T00:00:00 TDB') and EndCondition('apogee') read its line; a string where an EndCondition is expected is read as its line.
    """

    def __init__(self, line: str | None = ..., *, duration: Adjustable | None = ..., epoch: AdjustableEpoch | None = ..., event: ArcEvent | None = ...) -> None: ...

    @staticmethod
    def from_line(text: str) -> EndCondition:
        """An end from its line."""

    def line(self) -> str | None:
        """
        Its line (None where only its long form says it: an event's other occurrence).
        """

    @property
    def duration(self) -> Adjustable | None: ...

    @duration.setter
    def duration(self, arg: Adjustable | None, /) -> None: ...

    @property
    def epoch(self) -> AdjustableEpoch | None: ...

    @epoch.setter
    def epoch(self, arg: AdjustableEpoch | None, /) -> None: ...

    @property
    def event(self) -> ArcEvent | None: ...

    @event.setter
    def event(self, arg: ArcEvent | None, /) -> None: ...

    def __eq__(self, arg: EndCondition, /) -> bool: ...

    def __repr__(self) -> str: ...

class TimelineEntry:
    """
    A timeline's entry in time order (spec 0032 section 12.1): a control point (a state), an arc in flight until its end, an impulse (section 7.3) or a match.
    """

    def __init__(self, *, name: str = '', type: str = 'flight', epoch: AdjustableEpoch | str | dict | None = None, mass: Adjustable | str | dict | None = None, orbit: lunorbit._lunorbit._orbits.KeplerianOrbit | lunorbit._lunorbit._orbits.CartesianOrbit | lunorbit._lunorbit._orbits.AsymptoteOrbit | dict | None = None, dynamics: str = ..., thrust: ArcThrust | dict | None = None, end: EndCondition | str | dict | None = None, delta_v: Adjustable | str | dict | None = None, law: str | AlongTrackLaw | SphericalLaw | StereographicLaw | CostatesLaw | dict | None = None, thruster: str | None = None, mass_drop: Adjustable | str | dict | None = None) -> None: ...

    @property
    def name(self) -> str:
        """Its name, unique in the timeline; addresses and constraints name it."""

    @name.setter
    def name(self, arg: str, /) -> None: ...

    @property
    def type(self) -> str:
        """control, flight, impulse or match; left out: flight."""

    @type.setter
    def type(self, arg: str, /) -> None: ...

    @property
    def epoch(self) -> AdjustableEpoch | None:
        """A control point's epoch, in TDB."""

    @epoch.setter
    def epoch(self, arg: AdjustableEpoch | str | dict | None, /) -> None: ...

    @property
    def mass(self) -> Adjustable | None:
        """A control point's mass. [kg]"""

    @mass.setter
    def mass(self, arg: Adjustable | str | dict | None, /) -> None: ...

    @property
    def orbit(self) -> lunorbit._lunorbit._orbits.KeplerianOrbit | lunorbit._lunorbit._orbits.CartesianOrbit | lunorbit._lunorbit._orbits.AsymptoteOrbit | None:
        """A control point's orbit, by its type."""

    @orbit.setter
    def orbit(self, arg: lunorbit._lunorbit._orbits.KeplerianOrbit | lunorbit._lunorbit._orbits.CartesianOrbit | lunorbit._lunorbit._orbits.AsymptoteOrbit | dict | None, /) -> None: ...

    @property
    def dynamics(self) -> str:
        """An arc in flight's dynamics, one of the universe's."""

    @dynamics.setter
    def dynamics(self, arg: str, /) -> None: ...

    @property
    def thrust(self) -> ArcThrust | None:
        """An arc in flight's thrust; none: a coast."""

    @thrust.setter
    def thrust(self, arg: ArcThrust | dict | None, /) -> None: ...

    @property
    def end(self) -> EndCondition | None:
        """
        Where an arc in flight's propagation stops, flown forward or backward: a duration, an epoch or an event. [s]
        """

    @end.setter
    def end(self, arg: EndCondition | str | dict | None, /) -> None: ...

    @property
    def delta_v(self) -> Adjustable | None:
        """An impulse's speed change, 0 or more, along its law. [km/s]"""

    @delta_v.setter
    def delta_v(self, arg: Adjustable | str | dict | None, /) -> None: ...

    @property
    def law(self) -> AlongTrackLaw | SphericalLaw | StereographicLaw | CostatesLaw | None:
        """
        An impulse's direction: in the axes of the state before it (rtn or tnw), or in icrf.
        """

    @law.setter
    def law(self, arg: AlongTrackLaw | SphericalLaw | StereographicLaw | CostatesLaw | dict | None, /) -> None: ...

    @property
    def thruster(self) -> str | None:
        """
        An impulse's thruster: the mass after it by the rocket equation with its specific impulse.
        """

    @thruster.setter
    def thruster(self, arg: str | None, /) -> None: ...

    @property
    def mass_drop(self) -> Adjustable | None:
        """
        An impulse's mass dropped (a separation), 0 or more; not with a thruster. [kg]
        """

    @mass_drop.setter
    def mass_drop(self, arg: Adjustable | str | dict | None, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: TimelineEntry, /) -> bool: ...

    def copy(self) -> TimelineEntry: ...

    def __copy__(self) -> TimelineEntry: ...

    def __deepcopy__(self, memo: object) -> TimelineEntry: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> TimelineEntry:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """
        The field table as data (spec 0032 section 8.1): this type's and every type it reaches.
        """

class TimelineList:
    @overload
    def __init__(self) -> None:
        """Default constructor"""

    @overload
    def __init__(self, arg: TimelineList, /) -> None:
        """Copy constructor"""

    @overload
    def __init__(self, arg: Iterable[TimelineEntry], /) -> None:
        """Construct from an iterable object"""

    def __len__(self) -> int: ...

    def __bool__(self) -> bool:
        """Check whether the vector is nonempty"""

    def __repr__(self) -> str: ...

    def __iter__(self) -> Iterator[TimelineEntry]: ...

    @overload
    def __getitem__(self, arg: int, /) -> TimelineEntry: ...

    @overload
    def __getitem__(self, arg: slice, /) -> TimelineList: ...

    @overload
    def __getitem__(self, name: str) -> TimelineEntry:
        """The entry of that name."""

    def clear(self) -> None:
        """Remove all items from list."""

    def append(self, arg: TimelineEntry, /) -> None:
        """Append ``arg`` to the end of the list."""

    def insert(self, arg0: int, arg1: TimelineEntry, /) -> None:
        """Insert object ``arg1`` before index ``arg0``."""

    def pop(self, index: int = ...) -> TimelineEntry:
        """Remove and return item at ``index`` (default last)."""

    def extend(self, arg: TimelineList, /) -> None:
        """Extend ``self`` by appending elements from ``arg``."""

    @overload
    def __setitem__(self, arg0: int, arg1: TimelineEntry, /) -> None: ...

    @overload
    def __setitem__(self, arg0: slice, arg1: TimelineList, /) -> None: ...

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

def Control(name: str, epoch: AdjustableEpoch | str | dict, mass: Adjustable | str | dict, orbit: lunorbit._lunorbit._orbits.KeplerianOrbit | lunorbit._lunorbit._orbits.CartesianOrbit | lunorbit._lunorbit._orbits.AsymptoteOrbit | dict) -> TimelineEntry:
    """
    A control point (spec 0032 section 12.1): a state where propagations start, its epoch, mass [kg] and orbit.
    """

def Arc(name: str, dynamics: str, end: EndCondition, thrust: ArcThrust | None = ...) -> TimelineEntry:
    """
    An arc in flight (spec 0032 section 12.1): its dynamics, until its end (a duration, an epoch or an event, flown forward or backward), its thrust (None: a coast).
    """

def Impulse(name: str, delta_v: Adjustable | str | dict | None = ..., law: AlongTrackLaw | SphericalLaw | StereographicLaw | CostatesLaw | dict | None = ..., thruster: str | None = ..., mass_drop: Adjustable | str | dict | None = ...) -> TimelineEntry:
    """
    An impulse (spec 0032 section 7.3): delta_v [km/s] along its law, the mass by its thruster's rocket equation or less its drop [kg].
    """

def Match(name: str) -> TimelineEntry:
    """
    A match (spec 0032 section 12.1): where a forward and a backward propagation meet.
    """

class Trajectory:
    """
    A lunorbit trajectory: a spacecraft's timeline of control points, arcs and matches in time order, in a universe's dynamics (spec 0032 sections 6 and 12).
    """

    def __init__(self, *, name: str = '', spacecraft: str = ..., timeline: TimelineList | Sequence[TimelineEntry] | Sequence[str | dict] = ...) -> None: ...

    @property
    def name(self) -> str:
        """Its name, for messages and results."""

    @name.setter
    def name(self, arg: str, /) -> None: ...

    @property
    def spacecraft(self) -> str:
        """
        A spacecraft of the universe; none: a flight that needs no thruster, in dynamics where the mass does not act.
        """

    @spacecraft.setter
    def spacecraft(self, arg: str, /) -> None: ...

    @property
    def timeline(self) -> TimelineList:
        """The entries, in time order."""

    @timeline.setter
    def timeline(self, arg: TimelineList | Sequence[str | dict], /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: Trajectory, /) -> bool: ...

    def copy(self) -> Trajectory: ...

    def __copy__(self) -> Trajectory: ...

    def __deepcopy__(self, memo: object) -> Trajectory: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> Trajectory:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """
        The field table as data (spec 0032 section 8.1): this type's and every type it reaches.
        """

    @staticmethod
    def load(path: str | os.PathLike, universe: lunorbit._lunorbit.universe.Universe) -> Trajectory:
        """
        The trajectory of a file, read with its universe (its names), every error collected (lunorbit.Error, one a line).
        """

    @staticmethod
    def read(text: str, universe: lunorbit._lunorbit.universe.Universe, *, file: str = ...) -> Trajectory:
        """
        A trajectory from YAML text, read with its universe (its names), every error collected; `file` names it in the errors.
        """

    def write(self) -> str:
        """
        Its document: block-style YAML that read reads back to the same trajectory.
        """

    def save(self, path: str | os.PathLike) -> None:
        """Its document written to a file (see write)."""

    @staticmethod
    def schema() -> str:
        """The JSON Schema of trajectory documents."""

    def check(self, universe: lunorbit._lunorbit.universe.Universe) -> list[str]:
        """
        Every rule and reference broken in that universe (spec 0032 section 2.2), one message each; empty: it can be flown.
        """

    def plan(self) -> ArcPlan:
        """
        Each arc's direction and origin, the chains flown from each state, the meetings (spec 0032 section 6.2).
        """

    def variables(self, universe: lunorbit._lunorbit.universe.Universe) -> list[Variable]:
        """
        Its free values in the document's order, then the thrusters' an arc uses: the partials' columns.
        """

    def with_values(self, universe: lunorbit._lunorbit.universe.Universe, values: dict) -> tuple[lunorbit._lunorbit.universe.Universe, Trajectory]:
        """
        The universe and the trajectory with free values set by their paths (variables), a number in its internal unit or an Epoch; the others keep theirs. The universe shares what the given one keeps.
        """

    def fly(self, universe: lunorbit._lunorbit.universe.Universe, *, rtol: float = ..., atol: float = ..., event_tolerance: float = ..., event_search: float = ..., threads: int = ..., partials: bool = ..., nodes: int = ..., device: str = ..., dense: bool = ...) -> Flight:
        """
        The trajectory flown in a universe: its Flight. Each arc is flown in its direction in its dynamics, with its law's thrust over the mass, for its duration or until its event (spec 0032 section 6.4); the chains on `threads` threads (0: the hardware's), the same bits for any number. `dense` (the default): the flight holds its steps and answers at any epoch within it (state, mass, value, crossings); without, its arcs' ends alone, three evaluations a step fewer. With `partials`, each end's and each meeting's partials by the variables (section 6.5): `device` 'cpu' each arc's nodes on its thread, 'cpu-batch' each dynamics' nodes in one batch on the host's threads, 'gpu' on the device (a build with CUDA, lunorbit.cuda). What the universe's files are read into is kept by the universe for the next call (spec 0042 section 4.2).
        """

class PlannedArc:
    """An arc's direction and its origin (the boundary it is flown from)."""

    @property
    def direction(self) -> str: ...

    @property
    def origin(self) -> int: ...

    @property
    def from_state(self) -> bool: ...

    def __repr__(self) -> str: ...

class ArcChain:
    """Arcs flown one after another from one state, in the order flown."""

    @property
    def direction(self) -> str: ...

    @property
    def state(self) -> int: ...

    @property
    def arcs(self) -> list[int]: ...

    def __repr__(self) -> str: ...

class Meeting:
    """
    Where two propagations meet: the boundary, the forward side's arc, and the backward side's (None: the state at the boundary).
    """

    @property
    def boundary(self) -> int: ...

    @property
    def forward_arc(self) -> int: ...

    @property
    def backward_arc(self) -> int | None: ...

    def __repr__(self) -> str: ...

class ArcPlan:
    """The arcs' directions, the chains flown from each state, the meetings."""

    @property
    def arcs(self) -> list[PlannedArc]: ...

    @property
    def states(self) -> list[int]: ...

    @property
    def chains(self) -> list[ArcChain]: ...

    @property
    def meetings(self) -> list[Meeting]: ...

    def __repr__(self) -> str: ...

class Variable:
    """
    A free value, a column of the partials: its path (the key's address), value, bounds and scale in the internal units (an epoch's as seconds from its value).
    """

    @property
    def path(self) -> str: ...

    @property
    def value(self) -> float: ...

    @property
    def min(self) -> float | None: ...

    @property
    def max(self) -> float | None: ...

    @property
    def scale(self) -> float | None: ...

    @property
    def epoch(self) -> lunorbit._lunorbit.Epoch | None:
        """An epoch's value; None: not an epoch."""

    def __repr__(self) -> str: ...

class FlightEnd:
    """
    An arc's end: its epoch, its state [km, km/s] about its dynamics' centre, its mass [kg].
    """

    @property
    def epoch(self) -> lunorbit._lunorbit.Epoch: ...

    @property
    def x(self) -> Annotated[NDArray[numpy.float64], dict(shape=(6), order='C')]: ...

    @property
    def mass(self) -> float: ...

    def __repr__(self) -> str: ...

class FlownArc:
    """
    An arc flown: its name, its direction ('forward' or 'backward'), its two ends (start the earlier), the engine's time on [s] and its switches, `engine` the engine's state at the arc's origin and at each switch ( epoch, on ) in the order flown (empty where it does not switch); with partials, each end's rows ( x, mass, epoch [s] ) by the variables (8 x n).
    """

    @property
    def name(self) -> str: ...

    @property
    def direction(self) -> str: ...

    @property
    def start(self) -> FlightEnd: ...

    @property
    def end(self) -> FlightEnd: ...

    @property
    def on_time(self) -> float: ...

    @property
    def switches(self) -> int: ...

    @property
    def engine(self) -> list[tuple[lunorbit._lunorbit.Epoch, bool]]: ...

    @property
    def start_partials(self) -> Annotated[NDArray[numpy.float64], dict(shape=(8, None), order='F')] | None: ...

    @property
    def end_partials(self) -> Annotated[NDArray[numpy.float64], dict(shape=(8, None), order='F')] | None: ...

    def __repr__(self) -> str: ...

class FlownArcs:
    """
    A flight's arcs in the timeline's order: by number, or by an arc's name (arcs['raise']).
    """

    def __len__(self) -> int: ...

    @overload
    def __getitem__(self, index: int) -> FlownArc: ...

    @overload
    def __getitem__(self, name: str) -> FlownArc:
        """The arc of that name."""

    @overload
    def __getitem__(self, slice: slice) -> list[FlownArc]: ...

    def __iter__(self) -> Iterator[FlownArc]: ...

    @overload
    def __contains__(self, name: str) -> bool: ...

    @overload
    def __contains__(self, other: object) -> bool: ...

    def names(self) -> list[str]:
        """The arcs' names, in their order."""

    def __repr__(self) -> str: ...

class MeetingGap:
    """
    A meeting's gaps, the backward side's less the forward side's: epoch [s], position [km], velocity [km/s], mass [kg]; with partials, their rows ( position, velocity, mass, epoch ) by the variables (8 x n).
    """

    @property
    def boundary(self) -> int: ...

    @property
    def epoch(self) -> float: ...

    @property
    def position(self) -> Annotated[NDArray[numpy.float64], dict(shape=(3), order='C')]: ...

    @property
    def velocity(self) -> Annotated[NDArray[numpy.float64], dict(shape=(3), order='C')]: ...

    @property
    def mass(self) -> float: ...

    @property
    def partials(self) -> Annotated[NDArray[numpy.float64], dict(shape=(8, None), order='F')] | None: ...

    def __repr__(self) -> str: ...

class Crossing:
    """
    A function's crossing of its value along a flight: the function as it was asked (its name, or its line), the flown arc's index, the epoch, rising or falling.
    """

    @property
    def function(self) -> str: ...

    @property
    def arc(self) -> int: ...

    @property
    def epoch(self) -> lunorbit._lunorbit.Epoch: ...

    @property
    def rising(self) -> bool: ...

    @property
    def direction(self) -> str: ...

    def __repr__(self) -> str: ...

class Flight:
    """
    A trajectory flown (spec 0042 section 4.3): its arcs, the meetings, the variables, what it was flown from; flown dense, the spacecraft's state, its mass and any function's value at epochs, and the crossings; its partials by name.
    """

    @property
    def universe(self) -> object:
        """The universe it was flown in, as it was then (a copy)."""

    @property
    def trajectory(self) -> Trajectory:
        """The trajectory it is the flight of, as it was then (a copy)."""

    @property
    def arcs(self) -> FlownArcs:
        """The arcs, by number or by name."""

    @property
    def meetings(self) -> list[MeetingGap]: ...

    @property
    def variables(self) -> list[Variable]: ...

    @property
    def start(self) -> FlightEnd:
        """The earliest of its arcs' ends."""

    @property
    def end(self) -> FlightEnd:
        """The latest of its arcs' ends."""

    @property
    def dense(self) -> bool:
        """Whether it holds its steps: its answers at epochs and its crossings."""

    def __getstate__(self) -> object: ...

    @overload
    def state(self, epoch: lunorbit._lunorbit.Epoch | str, *, center: str | None = ..., axes: str = ...) -> Annotated[NDArray[numpy.float64], dict(shape=(6), order='C')]:
        """
        The spacecraft's state at an epoch, [x, y, z, vx, vy, vz] in km and km/s, about the body `center` (the centre of the flight's dynamics where it is left out; needed where its arcs are about several) along `axes` (icrf, the default, or one of the universe's): the stored steps' state, about another centre through the universe's ephemerides; in axes that turn, the velocity relative to them (spec 0042 (4)). A list or a grid of epochs gives a row an epoch.
        """

    @overload
    def state(self, epoch: Sequence[lunorbit._lunorbit.Epoch | str], *, center: str | None = ..., axes: str = ...) -> Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='C')]: ...

    @overload
    def mass(self, epoch: lunorbit._lunorbit.Epoch | str) -> float:
        """
        The spacecraft's mass [kg] at an epoch; a list or a grid of epochs gives an array.
        """

    @overload
    def mass(self, epoch: Sequence[lunorbit._lunorbit.Epoch | str]) -> Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')]: ...

    @overload
    def value(self, function: str, epoch: lunorbit._lunorbit.Epoch | str) -> float:
        """
        A function's value (spec 0042 section 4.3): one of the engine's point functions by its head, as a problem's constraint names it ('Earth.height', 'Earth.inclination(icrf)', 'kiruna.elevation', 'Moon.light'), in its internal unit (an angle's in ( -pi, pi ]). With `epoch`, at that epoch on the flight (a number) or at each of many (n numbers); a list of heads gives a column each (k numbers, or n x k), a dictionary of names to heads a dictionary of the names to those. An epoch at two arcs' boundary is the later arc's, one between two arcs that meet to within 0.1 s the nearer's end. Without `epoch`, each function at the point of the trajectory its line names: 'Moon.beta @ llo', 'epoch @ llo since tli.end' (an epoch's seconds from 2000-01-01T00:00:00 TDB; spec 0040 section 5), which a flight without its steps answers too.
        """

    @overload
    def value(self, function: str, epoch: Sequence[lunorbit._lunorbit.Epoch | str]) -> Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')]: ...

    @overload
    def value(self, function: Sequence[str], epoch: lunorbit._lunorbit.Epoch | str) -> Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')]: ...

    @overload
    def value(self, function: Sequence[str], epoch: Sequence[lunorbit._lunorbit.Epoch | str]) -> Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='C')]: ...

    @overload
    def value(self, function: dict, epoch: lunorbit._lunorbit.Epoch | str) -> dict: ...

    @overload
    def value(self, function: dict, epoch: Sequence[lunorbit._lunorbit.Epoch | str]) -> dict: ...

    @overload
    def value(self, function: str) -> float: ...

    @overload
    def value(self, function: Sequence[str]) -> Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')]: ...

    @overload
    def value(self, function: dict) -> dict: ...

    @overload
    def crossings(self, line: str, *, step: float = ..., tolerance: float = ...) -> list[Crossing]:
        """
        Where a function crosses a value along the flight, in time order (spec 0037 section 3): a line, 'Moon.penumbra = 0 rad', a list of lines, or a dictionary of names to lines (each Crossing's `function` the name, else the line). A line that ends with 'rising' or 'falling' ('Earth.radial_velocity = 0 km/s rising', the perigees) has the crossings that way alone. The function is sampled at the stored steps and at most `step` [s] apart, each sign change refined by Brent's method to `tolerance` [s]; a crossing and its way back within one sample's interval are not seen.
        """

    @overload
    def crossings(self, line: Sequence[str], *, step: float = ..., tolerance: float = ...) -> list[Crossing]: ...

    @overload
    def crossings(self, line: dict, *, step: float = ..., tolerance: float = ...) -> list[Crossing]: ...

    def intervals(self, condition: str, *, step: float = ..., tolerance: float = ...) -> Intervals:
        """
        The times within the flight when a condition holds, an interval set (spec 0042 (5), (6)): a function within a range, written as a constraint's line without its place, 'Earth.light >= 0.5', 'kiruna.elevation >= 10 deg', 'Earth.height in (300 km, 400 km)'. The function is sampled at the stored steps and at most `step` [s] apart, each change refined to `tolerance` [s]: a condition that holds, or fails, for less than a sample's interval can be missed. An angle with one bound holds within half a turn of it ('Earth.true_anomaly >= 0 deg': from the perigee to the apogee). Arcs that join end to start are one run: an interval goes on across their boundary.
        """

    @overload
    def partials(self, of: str, to: str | Sequence[str]) -> Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='C')]:
        """
        The partials of what the flight holds against what it was flown from, each by name (spec 0042 section 4.3): an array with a row each of `of` and a column each of `to`, in the order asked and the internal units. `of`: a point of the trajectory (a control point's name, 'ARC.start', 'ARC.end', or 'start' and 'end', the flight's own ends where no control point has the name), six rows, the position and the velocity there about the arc's centre along ICRF [km, km/s]; a function at a point as `value` takes one ('Earth.semi_major_axis @ raise.end', 'mass @ kick.end'), a row; a list of those, or a dictionary of names to them, their rows one after another; an epoch, the state's six rows at that epoch held (a flight with its steps); many epochs, n x 6 x columns. `to`, a name or a list: a control point's name, six columns, its state as a whole (the position and the velocity it starts the flight with); 'POINT.epoch' [s] and 'POINT.mass' [kg]; a value of the trajectory by its path as `variables` writes one ('timeline.raise.end', 'spacecraft.sat.thrusters.hall.thrust'), free or fixed in the document; a parameter of the dynamics ('Cd', or 'DYNAMICS.Cd' where two dynamics have one of the name). The flight flies its trajectory again with partials for the columns asked, with the options it was flown with, and keeps that flight for the next call with the same names: `flight.partials( 'end', to='start' )` is the state transition matrix of a flight of propagate.
        """

    @overload
    def partials(self, of: Sequence[str], to: str | Sequence[str]) -> Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='C')]: ...

    @overload
    def partials(self, of: dict, to: str | Sequence[str]) -> Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='C')]: ...

    @overload
    def partials(self, of: lunorbit._lunorbit.Epoch | str, to: str | Sequence[str]) -> Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='C')]: ...

    @overload
    def partials(self, of: Sequence[lunorbit._lunorbit.Epoch | str], to: str | Sequence[str]) -> Annotated[NDArray[numpy.float64], dict(shape=(None, 6, None))]: ...

    @property
    def _partials_flights(self) -> int:
        """How many flights with partials `partials` has flown (the tests')."""

    @property
    def span(self) -> Intervals:
        """
        The times the flight covers, an interval set: an interval for each run of arcs that join end to start (two arcs that meet to within 0.1 s join). `flight.span - flight.intervals( ... )` is when a condition does not hold.
        """

    def __repr__(self) -> str: ...

def propagate(universe: lunorbit._lunorbit.universe.Universe, orbit: lunorbit._lunorbit._orbits.KeplerianOrbit | lunorbit._lunorbit._orbits.CartesianOrbit | lunorbit._lunorbit._orbits.AsymptoteOrbit | Sequence[float], epoch: lunorbit._lunorbit.Epoch | str, until: float | str | lunorbit._lunorbit.Epoch | str | EndCondition, *, mass: float | None = ..., dynamics: str | None = ..., spacecraft: str | None = ..., thrust: ArcThrust | None = ..., backward: bool = ..., name: str = ..., rtol: float = ..., atol: float = ..., event_tolerance: float = ..., event_search: float = ..., threads: int = ..., partials: bool = ..., nodes: int = ..., device: str = ..., dense: bool = ...) -> Flight:
    """
    An orbit flown from a state (spec 0042 section 4.3): `orbit` (a Keplerian, Cartesian or asymptote orbit with its centre and axes, or six numbers, the position [km] and the velocity [km/s] about the dynamics' centre along ICRF's axes) at `epoch`, until an epoch, for a length (seconds, or a text with its unit, '3 d': to `epoch + seconds`, counted in the epoch's own scale), or to an arc's end by its line ('apogee', 'Moon.radial_velocity = 0 km/s rising') or as an EndCondition (its duration is the dynamics', TDB). `mass` [kg] is needed where it acts (a thrust, a dynamics with drag or radiation pressure); left out elsewhere, 1 kg is flown. `dynamics` and `spacecraft` are the universe's, its first of each by default (a universe needs a spacecraft only where a thruster or a mass acts); `thrust` an ArcThrust. `backward` flies back from the state, as an epoch before the start's or a negative number of seconds does without it. The flight is that of the trajectory it writes, a control point 'start' and the arc `name`, or flown backward the arc and the control point 'end' (flight.trajectory), with fly's options.
    """
