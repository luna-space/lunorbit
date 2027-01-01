"""
The native part of lunorbit.transfer (spec 0042 section 4.5): see that module.
"""

from collections.abc import Callable, Sequence
from typing import Annotated

import numpy
from numpy.typing import NDArray

import lunorbit._lunorbit
import lunorbit._lunorbit._problem
import lunorbit._lunorbit.model
import lunorbit._lunorbit.trajectory


class AveragedBodies:
    """
    The Sun and the Moon in the averaged dynamics (spec 0028 (70) to (72)), by the low-precision series: the rates' time origin (an epoch, TDB), whether each pulls (their mu of DE432s, or another; neither: the epoch and the frame alone, the Sun's place for a model's eclipses, (74)), and the frame: the rotation from EME2000 to the transfer's (None: the identity, ICRF's axes). center='moon' (spec 0041 (5), (6)): the dynamics about the Moon, the Sun and the Earth pulling (moon=True refused about the Moon, earth=True about the Earth); `moon` and `earth` None: each pulls where it can.
    """

    def __init__(self, epoch: lunorbit._lunorbit.Epoch | str, *, sun: bool = ..., moon: bool | None = ..., frame: Annotated[NDArray[numpy.float64], dict(shape=(3, 3), order='F')] | None = ..., sun_gm: float = ..., moon_gm: float = ..., center: str = ..., earth: bool | None = ..., earth_gm: float = ...) -> None: ...

    @property
    def epoch(self) -> lunorbit._lunorbit.Epoch: ...

    @property
    def sun_gm(self) -> float: ...

    @property
    def moon_gm(self) -> float: ...

    @property
    def frame(self) -> Annotated[NDArray[numpy.float64], dict(shape=(3, 3), order='F')]: ...

    @property
    def center(self) -> str: ...

    @property
    def earth_gm(self) -> float: ...

    def __eq__(self, arg: AveragedBodies, /) -> bool: ...

    def copy(self) -> AveragedBodies: ...

    def __copy__(self) -> AveragedBodies: ...

    def __deepcopy__(self, memo: object) -> AveragedBodies: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> AveragedBodies:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """
        The field table as data (spec 0032 section 8.1): this type's and every type it reaches.
        """

    def __repr__(self) -> str: ...

def low_precision_bodies(epoch: lunorbit._lunorbit.Epoch | str) -> tuple[Annotated[NDArray[numpy.float64], dict(shape=(3), order='C')], Annotated[NDArray[numpy.float64], dict(shape=(3), order='C')]]:
    """
    The Sun's and the Moon's geocentric positions [km] in EME2000 at the epoch by the averaged dynamics' low-precision series (spec 0028 (70)): ( sun, moon ).
    """

class AveragedDrag:
    """
    Drag in the averaged dynamics (spec 0028 (69)): c_D A [km^2], an exponential atmosphere's density [kg/km^3] at its reference height [km] and its scale height [km], the atmosphere's rotation about the frame's z [rad/s] and the body's flattening (the height above its ellipsoid to first order).
    """

    def __init__(self, cd_area: float, reference_height: float, reference_density: float, scale_height: float, rotation: float = ..., flattening: float = ...) -> None: ...

    @property
    def cd_area(self) -> float: ...

    @property
    def reference_height(self) -> float: ...

    @property
    def reference_density(self) -> float: ...

    @property
    def scale_height(self) -> float: ...

    @property
    def rotation(self) -> float: ...

    @property
    def flattening(self) -> float: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: AveragedDrag, /) -> bool: ...

    def copy(self) -> AveragedDrag: ...

    def __copy__(self) -> AveragedDrag: ...

    def __deepcopy__(self, memo: object) -> AveragedDrag: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> AveragedDrag:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """
        The field table as data (spec 0032 section 8.1): this type's and every type it reaches.
        """

class AveragedModel:
    """
    The averaged dynamics' constants (spec 0028 increment 1): the central body's gravitational parameter mu [km^3/s^2], J2 (unnormalised, 0: none) and its reference radius [km], the engine's thrust [kN] and exhaust velocity g0 Isp [km/s], the number of points over a revolution; the thrust's fraction of each revolution's time (1: on throughout; below one coasts, spec 0028 (30) to (34)), the switch's width over its score's spread, and where the coasts go: 'nodes' (thrust arcs centred on the nodes, the coasts at the antinodes) or 'effectivity' (where the thrust is least effective); J3 (unnormalised, the same radius; 0: none) and drag (an AveragedDrag; None: none), averaged numerically (spec 0028 (67) to (69)); the Sun and the Moon (an AveragedBodies; None: none), the rates then in time (spec 0028 (70) to (72)); eclipses: the engine off in the body's shadow, its edge smoothed over shadow_width points (the bodies' epoch needed for the Sun's place, spec 0028 (74), (75)); sun_exclusion: the engine off within that angle [rad] of the Sun's line, towards the Sun or away from it, its edge smoothed over exclusion_width points of a tangential law's fastest turn (0: none; the bodies' epoch needed; spec 0028 (85), (86)).
    """

    def __init__(self, mu: float, thrust: float, exhaust: float, j2: float = ..., radius: float = ..., samples: int = ..., fraction: float = ..., switch_width: float = ..., placement: str = ..., pointing: Sequence[float] = ..., j3: float = ..., drag: AveragedDrag | None = ..., bodies: AveragedBodies | None = ..., eclipses: bool = ..., shadow_width: float = ..., sun_exclusion: float = ..., exclusion_width: float = ...) -> None: ...

    @property
    def pointing(self) -> Annotated[NDArray[numpy.float64], dict(shape=(3), order='C')]: ...

    @property
    def mu(self) -> float: ...

    @mu.setter
    def mu(self, arg: float, /) -> None: ...

    @property
    def j2(self) -> float: ...

    @j2.setter
    def j2(self, arg: float, /) -> None: ...

    @property
    def radius(self) -> float: ...

    @radius.setter
    def radius(self, arg: float, /) -> None: ...

    @property
    def thrust(self) -> float: ...

    @thrust.setter
    def thrust(self, arg: float, /) -> None: ...

    @property
    def exhaust(self) -> float: ...

    @exhaust.setter
    def exhaust(self, arg: float, /) -> None: ...

    @property
    def samples(self) -> int: ...

    @samples.setter
    def samples(self, arg: int, /) -> None: ...

    @property
    def fraction(self) -> float: ...

    @property
    def switch_width(self) -> float: ...

    @property
    def placement(self) -> str: ...

    @property
    def j3(self) -> float: ...

    @property
    def eclipses(self) -> bool: ...

    @property
    def shadow_width(self) -> float: ...

    @property
    def sun_exclusion(self) -> float: ...

    @property
    def exclusion_width(self) -> float: ...

    @property
    def drag(self) -> AveragedDrag | None: ...

    @property
    def bodies(self) -> AveragedBodies | None: ...

    def __eq__(self, arg: AveragedModel, /) -> bool: ...

    def copy(self) -> AveragedModel: ...

    def __copy__(self) -> AveragedModel: ...

    def __deepcopy__(self, memo: object) -> AveragedModel: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> AveragedModel:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """
        The field table as data (spec 0032 section 8.1): this type's and every type it reaches.
        """

    def __repr__(self) -> str: ...

class TransferTarget:
    """
    The target's mean elements (spec 0028 (14), (25)): the semi-major axis a [km], the eccentricity e and the inclination i [rad], each with its tolerance; the argument of perigee aop and the node raan [rad] where given, else None (free). An equatorial target (i = 0) has no node: its aop is the longitude of perigee. The node and the argument of perigee are the target's at the start, drifting at node_rate and perigee_rate [rad/s] (spec 0028 (39), (40): j2_rates gives the target's own; 0: a fixed plane). Spec 0028 (58): a, e and i may each be None (free) or given by a range in place of a value (a_min and a_max, e_min and e_max, i_min and i_max, either end open where None: the collocation's only); the same type is a start's (TransferSetup's start).
    """

    def __init__(self, a: float | None, i: float | None, e: float | None = ..., aop: float | None = ..., raan: float | None = ..., tolerance_a: float = ..., tolerance_e: float = ..., tolerance_i: float = ..., node_rate: float = ..., perigee_rate: float = ..., a_min: float | None = ..., a_max: float | None = ..., e_min: float | None = ..., e_max: float | None = ..., i_min: float | None = ..., i_max: float | None = ...) -> None: ...

    @property
    def node_rate(self) -> float: ...

    @property
    def perigee_rate(self) -> float: ...

    @property
    def a(self) -> float | None: ...

    @property
    def e(self) -> float | None: ...

    @property
    def i(self) -> float | None: ...

    @property
    def a_min(self) -> float | None: ...

    @property
    def a_max(self) -> float | None: ...

    @property
    def e_min(self) -> float | None: ...

    @property
    def e_max(self) -> float | None: ...

    @property
    def i_min(self) -> float | None: ...

    @property
    def i_max(self) -> float | None: ...

    @property
    def aop(self) -> float | None: ...

    @property
    def raan(self) -> float | None: ...

    @property
    def tolerance_a(self) -> float: ...

    @property
    def tolerance_e(self) -> float: ...

    @property
    def tolerance_i(self) -> float: ...

    @property
    def constraints(self) -> list[str]:
        """
        The names of the target's constraints, in their order (spec 0028 (25)).
        """

    def __eq__(self, arg: TransferTarget, /) -> bool: ...

    def copy(self) -> TransferTarget: ...

    def __copy__(self) -> TransferTarget: ...

    def __deepcopy__(self, memo: object) -> TransferTarget: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> TransferTarget:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """
        The field table as data (spec 0032 section 8.1): this type's and every type it reaches.
        """

    def __repr__(self) -> str: ...

class PathConstraint:
    """
    A path constraint (spec 0028 (82)): a function of the averaged state held within [ min, max ] at every point of the collocation's mesh (None: that side open): 'perigee_radius', 'apogee_radius', 'semi_major_axis' [km], 'eccentricity', 'inclination' [rad]. The radii use the eccentricity smoothed at the circle (within 1e-6 of it). Mean elements, as the averaged state's: the osculating perigee dips below by the short-period terms. 'sun_angle' (spec 0028 (88) to (90)): the thrust's line at least `min` [rad] off the Sun's line over each point's whole revolution, wherever the engine thrusts (a smooth maximum over the average's samples, sharp to `margin` [rad], 2 deg by default); the model needs the Sun's place (AveragedBodies' epoch). `places` (spec 0028 (91)): shares of the transfer's time in [ 0, 1 ] at which it holds instead (on the transcription's interpolants between the points; None: every point, and for 'sun_angle' six places inside each interval as well); collocated_transfer's place_rounds adds places where it is left between them (spec 0028 (92)).
    """

    def __init__(self, function: str, min: float | None = ..., max: float | None = ..., margin: float | None = ..., places: Sequence[float] | None = ...) -> None: ...

    @property
    def margin(self) -> float: ...

    @property
    def places(self) -> list[float]: ...

    @property
    def function(self) -> str: ...

    @property
    def min(self) -> float | None: ...

    @property
    def max(self) -> float | None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: PathConstraint, /) -> bool: ...

    def copy(self) -> PathConstraint: ...

    def __copy__(self) -> PathConstraint: ...

    def __deepcopy__(self, memo: object) -> PathConstraint: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> PathConstraint:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """
        The field table as data (spec 0032 section 8.1): this type's and every type it reaches.
        """

class AttitudeLimits:
    """
    Spec 0029 (5): the body's rate [rad/s] and acceleration [rad/s^2] on each body axis.
    """

    def __init__(self, rate: float = ..., acceleration: float = ...) -> None: ...

    @property
    def rate(self) -> float: ...

    @rate.setter
    def rate(self, arg: float, /) -> None: ...

    @property
    def acceleration(self) -> float: ...

    @acceleration.setter
    def acceleration(self, arg: float, /) -> None: ...

    def __repr__(self) -> str: ...

class AttitudeRevolution:
    """
    Spec 0029 (10): a design point's revolution in attitude at its 2 M points: the eccentric longitudes F and the times from F = 0 [s], the true longitudes [rad], the quaternions (2M x 4, scalar first, the body's axes into the transfer's frame), the body rates [rad/s] and accelerations [rad/s^2] (2M x 3), the thrust's weights, the mean orbit's positions [km], the law's direction, the body's Y and Z (2M x 3, unit), the yaw about the law's direction flown and yaw steering's [rad, continuous], the power collected at each point, the Sun's direction; the mean power (1: always on the Sun), the first guess's, what yaw steering asks (rate, acceleration), +Z's largest angle from the law [rad], and the solve's verdict. Revision 6: the solve's record, its evaluations, its last stationarity (relative), the answer's infeasibility (its largest violation over its tolerance: 1 or less is met; the last iteration reported need not be the answer), its wall-clock seconds (the problem's set-up included) and its iterations (history, SqpIteration as collocated_transfer's progress hears them); an AttitudeTransfer's points, solved together, carry the joint solve's verdict, counts and infeasibility (converged, met, stop, iterations, evaluations, stationarity) but no history, and seconds 0 (the joint solve's iterations are the AttitudeTransfer's).
    """

    @property
    def converged(self) -> bool: ...

    @property
    def met(self) -> bool: ...

    @property
    def stop(self) -> str: ...

    @property
    def iterations(self) -> int: ...

    @property
    def evaluations(self) -> int: ...

    @property
    def stationarity(self) -> float: ...

    @property
    def infeasibility(self) -> float: ...

    @property
    def seconds(self) -> float: ...

    @property
    def history(self) -> list[lunorbit._lunorbit._problem.SqpIteration]: ...

    @property
    def power(self) -> float: ...

    @property
    def first_power(self) -> float: ...

    @property
    def ideal_rate(self) -> float: ...

    @property
    def ideal_acceleration(self) -> float: ...

    @property
    def pointing(self) -> float: ...

    @property
    def coast_pointing(self) -> float: ...

    @property
    def mesh_pointing(self) -> float: ...

    @property
    def demand_rate(self) -> float: ...

    @property
    def demand_available(self) -> float: ...

    @property
    def demand_time(self) -> float: ...

    @property
    def demand_duration(self) -> float: ...

    @property
    def demand_coast(self) -> bool: ...

    @property
    def refused(self) -> bool: ...

    @property
    def longitudes(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')]: ...

    @property
    def times(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')]: ...

    @property
    def true_longitudes(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')]: ...

    @property
    def q(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='F')]: ...

    @property
    def rates(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='F')]: ...

    @property
    def accelerations(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='F')]: ...

    @property
    def weights(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')]: ...

    @property
    def positions(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='F')]: ...

    @property
    def thrust(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='F')]: ...

    @property
    def body_y(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='F')]: ...

    @property
    def body_z(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='F')]: ...

    @property
    def yaw(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')]: ...

    @property
    def ideal_yaw(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')]: ...

    @property
    def node_power(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')]: ...

    @property
    def sun(self) -> Annotated[NDArray[numpy.float64], dict(shape=(3), order='C')]: ...

    def __repr__(self) -> str: ...

class AttitudeTransfer:
    """
    Spec 0029 increment 3: the transfer and each design point's attitude together: the joint solve's verdict, the transfer's part (a CollocatedTransfer), the transfer alone's duration [s], each point's attitude, the mean power over the points, +Z's largest angle from the law [rad], the largest rate [rad/s] and acceleration [rad/s^2] flown, and the SQP's iterations.
    """

    @property
    def converged(self) -> bool: ...

    @property
    def met(self) -> bool: ...

    @property
    def stop(self) -> str: ...

    @property
    def iterations(self) -> int: ...

    @property
    def evaluations(self) -> int: ...

    @property
    def stationarity(self) -> float: ...

    @property
    def transfer(self) -> CollocatedTransfer: ...

    @property
    def alone_duration(self) -> float: ...

    @property
    def attitudes(self) -> list[AttitudeRevolution]: ...

    @property
    def power(self) -> float: ...

    @property
    def pointing(self) -> float: ...

    @property
    def coast_pointing(self) -> float: ...

    @property
    def mesh_pointing(self) -> float: ...

    @property
    def rate(self) -> float: ...

    @property
    def acceleration(self) -> float: ...

    @property
    def history(self) -> list[lunorbit._lunorbit._problem.SqpIteration]: ...

    @property
    def shares(self) -> list[float]: ...

    def __repr__(self) -> str: ...

def mesh_cone(intervals: int) -> float:
    """
    Spec 0029 (30): +Z's cone at the midpoints [rad, an axis] of a revolution in `intervals` where none is given: 2 ( 2 pi / intervals )^4 within [ 1e-3, 0.2 ].
    """

def attitude_over_revolution(model: AveragedModel, state: Annotated[NDArray[numpy.float64], dict(shape=(6), order='C')], costates: Annotated[NDArray[numpy.float64], dict(shape=(5), order='C')], *, time: float = ..., sun: Annotated[NDArray[numpy.float64], dict(shape=(3), order='C')] | None = ..., intervals: int = ..., limits: AttitudeLimits = ..., slewing: float = ..., fraction: float | None = ..., max_iterations: int = ..., max_seconds: float | None = ..., sun_at_epoch: bool = ..., margin: float = ..., jerk: float = ..., cone: float | None = ..., smoothing: float = ..., refusal: float = ...) -> AttitudeRevolution:
    """
    Spec 0029 increment 1: a design point's revolution in attitude (its averaged state p [km], f, g, h, k, m [kg], its five costates, its time [s since the model's bodies' epoch]), the thrust along the body's +Z on the law, the solar array about Y turned for the most power within the limits (AttitudeLimits); the Sun's direction given, or the model's at the time (its Sun's pull or eclipses; `sun_at_epoch`: by the low-precision series at its bodies' epoch and frame even without them); M intervals in the eccentric longitude. Revision 7, with coasts (a fraction below one, the model's or `fraction`; eclipses): +Z is free on them and on the law wherever the engine is on, the thrust's weight one half or more (revision 15; 1e-3 before), released over `margin` of the switch's widths into each coast (spec 0029 (19), (28), (37)); `pointing` is +Z's largest angle from the law where the thrust's weight (`weights`) is one half or more, `coast_pointing` where it is less. Revision 10: the accelerations are linear between the mesh points (the even points; a midpoint's is its neighbours' mean), +Z is on the law at the mesh points and within `cone` [rad, an axis; none: the mesh's, 1e-3 from 43 intervals on and wider below] of it at the midpoints, and `jerk` weighs the accelerations' variation from mesh point to mesh point beside `slewing` (spec 0029 (29) to (31)); `mesh_pointing` is `pointing` at the mesh points alone. Revision 14: the slewing's and the jerk's accelerations are measured against the lesser of the body's limit and `smoothing` times the revolution's mean motion squared (spec 0029 (36); inf: the limit alone, as before). Revision 15, (38): `demand_rate` is the most the pointing asks of the body, the law's turn between two mesh points with the engine on or the slew across a coast (`demand_coast`), from `demand_time` over `demand_duration`, and `demand_available` what the body reaches across +Z; beyond `refusal` times that the revolution is answered at once, unsolved: stop 'infeasible', `refused`, the attitude the first guess's (inf: every revolution solved). Not converged is not an error: check converged, met and stop.
    """

def attitudes_along(setup: TransferSetup, transfer: CollocatedTransfer, *, intervals: int = ..., limits: AttitudeLimits = ..., slewing: float = ..., suns: Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='F')] | None = ..., points: Sequence[int] | None = ..., threads: int = ..., sun_at_epoch: bool = ..., progress: Callable | None = ..., max_iterations: int = ..., max_seconds: float | None = ..., margin: float = ..., jerk: float = ..., cone: float | None = ..., times: Sequence[float] | None = ..., smoothing: float = ..., refusal: float = ...) -> list[AttitudeRevolution]:
    """
    Spec 0029 increment 1 at the points of a collocated transfer (`points`, by index; all by default), over threads: each point's revolution in attitude at its state, its costates (linear between the law's nodes) and its time; suns (one a chosen point, by rows) or the setup's model's Sun. Revision 6: `progress`, a callable, hears each point as its solve ends, progress(k, revolution) with k its place in `points` (in the order the solves end, on the calling thread); an exception it raises stops the points not yet begun and is raised once those under way have ended. The answers are the same for any threads and with or without it. Revision 7: max_iterations and max_seconds bound each point's solve (a point cut short answers with the best point it met that meets its constraints, its stop 'time' or 'iterations'); with coasts (the model's fraction below one, the transfer's free fractions, eclipses) +Z is free on them, as attitude_over_revolution's (`margin`). Revision 13: `times` [s from the transfer's start] in place of `points`, revolutions at epochs of their own: each state the law flown from the transfer's point at or before it (law_states), the costates and the fraction linear between the nodes; suns then one a time. Revision 14: `smoothing`, as attitude_over_revolution's (spec 0029 (36)). Revision 15: `refusal`, as attitude_over_revolution's: a point whose law the body cannot follow is answered at once, `refused`, with what it asks (spec 0029 (38)).
    """

def attitude_transfer(setup: TransferSetup, intervals: int, *, revolution: int = ..., limits: AttitudeLimits = ..., slewing: float = ..., weight: float = ..., sun: Annotated[NDArray[numpy.float64], dict(shape=(3), order='C')] | None = ..., threads: int = ..., device: str = ..., max_iterations: int = ..., max_seconds: float | None = ..., progress: Callable | None = ..., sun_at_epoch: bool = ..., margin: float = ..., jerk: float = ..., cone: float | None = ..., first_progress: Callable | None = ..., places: Sequence[float] | None = ..., smoothing: float = ...) -> AttitudeTransfer:
    """
    Spec 0029 increment 3, option 2: the transfer (collocated on `intervals`) and each design point's revolution in attitude (`revolution` intervals) together, the costates the law's controls and +Z held on their law, the limits changing the law where the body cannot follow it; the transfer-average power lost weighted against the transfer's objective (`weight`); the Sun fixed (given, or each point's in the transfer alone). Revision 7, with coasts (the model's fraction below one, a free fraction, eclipses): +Z free on them and on the law wherever the engine is on (`margin`, as attitude_over_revolution's), the costates still deciding where the engine coasts. `device`: 'cpu', or 'gpu' (a CUDA build) for the blocks' partials with continuous thrust (the attitude's blocks on the device take no coasts yet). Revision 12: `first_progress`, a callable, hears each point's attitude solved alone (the joint solve's first guess) as its solve ends, first_progress(k, revolution), k the point's index among the transfer's 2 intervals + 1 points and revolution an AttitudeRevolution of that solve (its record, figures and seconds), on the calling thread in the order they end; an exception it raises stops the points not yet begun and is raised once those under way have ended. The answer is the same with or without it. Revision 13: `places`, shares of the transfer's time (0 to 1), the revolutions there in place of the points, their inputs lifted (unknowns of their own held to the transcription's interpolants by rows; spec 0029 (35)), each one's time its share of the transfer alone's duration; `shares` in the result says where each revolution is (a point's k / ( 2 intervals )). Revision 14: `smoothing`, as attitude_over_revolution's, each point's mean motion the transfer alone's (spec 0029 (36)).
    """

class TransferSetup:
    """
    A transfer (spec 0028 (12) to (14), (19) to (21), (36) to (38)): the averaged model, the start's averaged state x0 = ( p [km], f, g, h, k, mass [kg] ), the target, the number of costate nodes, and the integration's tolerances (the first guess's propagation). The fastest: duration 0 (free) and fraction 'given' (the model's). The least propellant for a given duration [s]: the fraction free, 'one' for the transfer or 'nodes' (one per costate node), between fraction_min and fraction_max (below one). start (spec 0028 (56)): the start given by its elements as a TransferTarget is (any of them free; its drift ignored), the mass x0's: the collocation's start is then unknowns constrained by them, x0 its first guess (turned onto the target's plane where the start's node is free: the target's must be given). None: x0 itself, fixed. path (spec 0028 (82)): PathConstraints held at every point of the collocation's mesh (the collocation's only). gauge: the costate of ln p of the first guess (and of the shooting's law), +1 raises the orbit, -1 lowers it (spec 0028 (13); a spiral down needs -1).
    """

    def __init__(self, model: AveragedModel, x0: Annotated[NDArray[numpy.float64], dict(shape=(6), order='C')], target: TransferTarget, nodes: int = ..., rtol: float = ..., atol: float = ..., duration: float = ..., fraction: str = ..., fraction_min: float = ..., fraction_max: float = ..., start: TransferTarget | None = ..., path: Sequence[PathConstraint] = ..., gauge: float = ...) -> None: ...

    @property
    def path(self) -> list[PathConstraint]: ...

    @path.setter
    def path(self, arg: Sequence[PathConstraint], /) -> None: ...

    @property
    def duration(self) -> float: ...

    @duration.setter
    def duration(self, arg: float, /) -> None: ...

    @property
    def fraction(self) -> str: ...

    @fraction.setter
    def fraction(self, arg: str, /) -> None: ...

    @property
    def fraction_min(self) -> float: ...

    @fraction_min.setter
    def fraction_min(self, arg: float, /) -> None: ...

    @property
    def fraction_max(self) -> float: ...

    @fraction_max.setter
    def fraction_max(self, arg: float, /) -> None: ...

    @property
    def model(self) -> AveragedModel: ...

    @model.setter
    def model(self, arg: AveragedModel, /) -> None: ...

    @property
    def x0(self) -> Annotated[NDArray[numpy.float64], dict(shape=(6), order='C')]: ...

    @x0.setter
    def x0(self, arg: Annotated[NDArray[numpy.float64], dict(shape=(6), order='C')], /) -> None: ...

    @property
    def target(self) -> TransferTarget: ...

    @target.setter
    def target(self, arg: TransferTarget, /) -> None: ...

    @property
    def start(self) -> TransferTarget | None: ...

    @start.setter
    def start(self, arg: TransferTarget | None, /) -> None: ...

    @property
    def nodes(self) -> int: ...

    @nodes.setter
    def nodes(self, arg: int, /) -> None: ...

    @property
    def gauge(self) -> float: ...

    @gauge.setter
    def gauge(self, arg: float, /) -> None: ...

    def __eq__(self, arg: TransferSetup, /) -> bool: ...

    def copy(self) -> TransferSetup: ...

    def __copy__(self) -> TransferSetup: ...

    def __deepcopy__(self, memo: object) -> TransferSetup: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> TransferSetup:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """
        The field table as data (spec 0032 section 8.1): this type's and every type it reaches.
        """

    def __repr__(self) -> str: ...

def averaged_state(a: float, e: float, i: float, raan: float, aop: float, mass: float) -> Annotated[NDArray[numpy.float64], dict(shape=(6), order='C')]:
    """
    The averaged state ( p, f, g, h, k, mass ) of mean elements: a [km], e, i, raan and the argument of perigee [rad], the mass [kg] (spec 0028 (5)).
    """

def averaged_elements(state: Annotated[NDArray[numpy.float64], dict(shape=(6), order='C')]) -> dict:
    """
    The mean elements of an averaged state ( p, f, g, h, k, mass ): a dict of a [km], e, i, raan, aop [rad] and mass [kg] (aop undefined where e = 0, raan where i = 0).
    """

def averaged_rates(model: AveragedModel, state: Annotated[NDArray[numpy.float64], dict(shape=(6), order='C')], costates: Annotated[NDArray[numpy.float64], dict(shape=(5), order='C')], *, fraction: float | None = ..., time: float = ...) -> Annotated[NDArray[numpy.float64], dict(shape=(6), order='C')]:
    """
    The rates of the averaged state ( p, f, g, h, k, mass ) under the costates of ( ln p, f, g, h, k ) (spec 0028 (9), with a fraction below one (33)): per second. `fraction` in place of the model's (37); `time` [s since the model's bodies' epoch] where it has the Sun or the Moon (72).
    """

def j2_rates(model: AveragedModel, a: float, e: float, i: float) -> tuple[float, float]:
    """
    The secular rates [rad/s] of the node and of the argument of perigee of the mean orbit a [km], e, i [rad] under the model's J2 (spec 0028 (11), (39)): a target's drift.
    """

def thrust_profile(model: AveragedModel, state: Annotated[NDArray[numpy.float64], dict(shape=(6), order='C')], costates: Annotated[NDArray[numpy.float64], dict(shape=(5), order='C')], *, points: int = ..., time: float = ...) -> dict:
    """
    The thrust over the revolution of the averaged state x under the costates (spec 0028 (8), (30)): at `points` true longitudes uniform over [0, 2 pi), the switch's value (1 throughout where the fraction is one), the light (spec 0028 (74): 0 in the body's shadow, 1 throughout without eclipses; at `time` [s since the bodies' epoch]), the zone's factor (spec 0028 (85): 0 near the Sun's line, 1 throughout without the zone), the effectivity and the direction in RTN; the threshold and the radius of the switch (None without one). The thrust flown is the switch's value times the light times the zone's factor.
    """

def averaged_start(state: Annotated[NDArray[numpy.float64], dict(shape=(6), order='C')], mass: float, model: AveragedModel) -> Annotated[NDArray[numpy.float64], dict(shape=(6), order='C')]:
    """
    The averaged state of an osculating state ( r [km], v [km/s] ) in the transfer's frame, by the analytical mean elements of J2's first-order theory (spec 0028 (17)).
    """

def edelbaum(mu: float, a0: float, a1: float, di: float) -> tuple[float, float]:
    """
    Edelbaum's transfer between circular orbits of radii a0 and a1 [km] with a plane change di [rad]: ( the Δv [km/s], his first yaw [rad] ). A bound: the optimal law is cheaper (spec 0028 (15)).
    """

class TransferSensitivity:
    """
    The optimum's partials (spec 0028 (44)) to q = ( p [km], f, g, h, k, m [kg] of the start, the thrust's logarithm ): nodes (K arrays 5 x 7: the unit costates'), duration (7) [s], fractions (F x 7: the free fractions'), states (2 N + 1 arrays 6 x 7: the points', the first the start's), residual (the KKT system's, relative).
    """

    @property
    def nodes(self) -> list[Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='F')]]: ...

    @property
    def duration(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')]: ...

    @property
    def fractions(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='F')]: ...

    @property
    def states(self) -> list[Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='F')]]: ...

    @property
    def residual(self) -> float: ...

    def __repr__(self) -> str: ...

class CollocatedTransfer:
    """
    What the collocation found (spec 0028 increment 4): the solver's converged, met, stop (why it stopped, spec 0028 (81): 'converged', 'iterations', 'stalled', 'infeasible', 'feasible' (not converged, at the best point met that meets the constraints), 'time' (max_seconds)), iterations, evaluations and stationarity; the duration [s], the Δv [km/s] and the propellant [kg]; the end state; the law's nodes (K x 5 unit costates of ( ln p, f, g, h, k ) at s_j = j / ( K - 1 ) of the duration); the times [s] and the states ( p [km], f, g, h, k, mass [kg] ) at the 2 N + 1 points of the mesh; the sensitivity where asked for.
    """

    @property
    def converged(self) -> bool: ...

    @property
    def met(self) -> bool: ...

    @property
    def stop(self) -> str: ...

    @property
    def iterations(self) -> int: ...

    @property
    def evaluations(self) -> int: ...

    @property
    def stationarity(self) -> float: ...

    @property
    def duration(self) -> float: ...

    @property
    def delta_v(self) -> float: ...

    @property
    def propellant(self) -> float: ...

    @property
    def end(self) -> Annotated[NDArray[numpy.float64], dict(shape=(6), order='C')]: ...

    @property
    def nodes(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='F')]: ...

    @property
    def fractions(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')]: ...

    @property
    def times(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')]: ...

    @property
    def states(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='F')]: ...

    @property
    def path_excursions(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')]:
        """
        Spec 0028 (83): each path constraint's worst excursion beyond its range between the mesh's points (on the intervals' cubic Hermite interpolants), in its units (km; e; rad); 0 where none.
        """

    @property
    def places(self) -> list[list[float]]:
        """
        Spec 0028 (91), (92): each path constraint's places as solved, shares of the transfer's time (its own, sorted, with those place_rounds added; empty: every point).
        """

    @property
    def place_rounds(self) -> int:
        """Spec 0028 (92): the rounds that added places."""

    @property
    def sensitivity(self) -> TransferSensitivity | None: ...

    @property
    def history(self) -> list[lunorbit._lunorbit._problem.SqpIteration]: ...

    @property
    def diagnosis(self) -> lunorbit._lunorbit._problem.SqpDiagnosis | None: ...

    def __repr__(self) -> str: ...

def collocated_transfer(setup: TransferSetup, intervals: int, *, threads: int = ..., max_iterations: int = ..., optimality: float = ..., guess_nodes: Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='F')] | None = ..., guess_duration: float = ..., guess_fractions: Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')] | None = ..., warm: bool | None = ..., sensitivity: bool = ..., progress: Callable | None = ..., diagnosis: bool = ..., max_seconds: float | None = ..., device: str = ..., place_rounds: int = ...) -> CollocatedTransfer:
    """
    The transfer by Hermite-Simpson collocation on the sparse SQP (spec 0028 increment 4): the fastest, or the least propellant for the setup's duration; intervals is the mesh (a multiple of nodes - 1), threads 0 as many as the hardware has. A warm start (spec 0028 (42)): guess_nodes (K x 5), guess_duration [s] (where the duration is free) and guess_fractions (where they are free) of a solution before; `warm` (by default where guess_nodes are given) starts the trust region open and keeps the start's Hessian while the steps are full (spec 0028 revision 12). `sensitivity`: the optimum's partials to the start and the thrust (spec 0028 (44)) where it converged. `progress`: called with each SqpIteration as it ends (spec 0028 revision 14; the result's history keeps them all); `diagnosis`: what holds the optimisation back at its last point (spec 0028 (53)); `max_seconds`: the solve's time limit (spec 0028 (81), LUNOPT's: the iterations end at the first one begun after it, the answer the best point met that meets the constraints where the last does not or is worse; the stop 'time'). `device`: where the points' partials and curvature are evaluated, 'cpu' (the threads) or 'gpu' (a CUDA build; spec 0029 increments 2 and 5: continuous thrust and coasts, the model's fraction or a free one, eclipses, the zone about the Sun). `place_rounds` (spec 0028 (92)): rounds of places added where the path constraints with places of their own are left between them, each solved again from the answer before (the time limit spans them; the result's places and place_rounds). Not converged is not an error: check converged, met and stop.
    """

class PhaseSetup:
    """
    One phase of a transfer of phases (spec 0028 (46)): its averaged model (its thrust, fraction and pointing), its law's nodes K (0: a coast, no thrust and no law), its mesh (a multiple of K - 1), its fraction's form ('given': the model's; 'one' or 'nodes' free between fraction_min and fraction_max, where the total is given; fraction_joined: the same as the phase before's, or per node continuous with it, spec 0028 revision 21), its duration's bounds [s], and its first guess: guess_nodes (K x 5 costates), guess_duration [s] and guess_fractions.
    """

    def __init__(self, model: AveragedModel, nodes: int = ..., intervals: int = ..., fraction: str = ..., fraction_min: float = ..., fraction_max: float = ..., duration_min: float = ..., duration_max: float = ..., guess_nodes: Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='F')] | None = ..., guess_duration: float = ..., guess_fractions: Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')] | None = ..., fraction_joined: bool = ...) -> None: ...

    @property
    def model(self) -> AveragedModel: ...

    @model.setter
    def model(self, arg: AveragedModel, /) -> None: ...

    @property
    def nodes(self) -> int: ...

    @nodes.setter
    def nodes(self, arg: int, /) -> None: ...

    @property
    def intervals(self) -> int: ...

    @intervals.setter
    def intervals(self, arg: int, /) -> None: ...

    @property
    def fraction(self) -> str: ...

    @fraction.setter
    def fraction(self, arg: str, /) -> None: ...

    @property
    def fraction_min(self) -> float: ...

    @fraction_min.setter
    def fraction_min(self, arg: float, /) -> None: ...

    @property
    def fraction_max(self) -> float: ...

    @fraction_max.setter
    def fraction_max(self, arg: float, /) -> None: ...

    @property
    def fraction_joined(self) -> bool: ...

    @fraction_joined.setter
    def fraction_joined(self, arg: bool, /) -> None: ...

    @property
    def duration_min(self) -> float: ...

    @duration_min.setter
    def duration_min(self, arg: float, /) -> None: ...

    @property
    def duration_max(self) -> float: ...

    @duration_max.setter
    def duration_max(self, arg: float, /) -> None: ...

    @property
    def guess_nodes(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='F')]: ...

    @guess_nodes.setter
    def guess_nodes(self, arg: Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='F')], /) -> None: ...

    @property
    def guess_duration(self) -> float: ...

    @guess_duration.setter
    def guess_duration(self, arg: float, /) -> None: ...

    @property
    def guess_fractions(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')]: ...

    @guess_fractions.setter
    def guess_fractions(self, arg: Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')], /) -> None: ...

    def __eq__(self, arg: PhaseSetup, /) -> bool: ...

    def copy(self) -> PhaseSetup: ...

    def __copy__(self) -> PhaseSetup: ...

    def __deepcopy__(self, memo: object) -> PhaseSetup: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> PhaseSetup:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """
        The field table as data (spec 0032 section 8.1): this type's and every type it reaches.
        """

    def __repr__(self) -> str: ...

class PhasedSetup:
    """
    A transfer of phases (spec 0028 (46) to (48)): the start's averaged state x0 = ( p [km], f, g, h, k, mass [kg] ), the target (after the total duration where it drifts), the phases in order (each starts where the one before ends), and the total duration: 0 for the least total time (every fraction the model's), given [s] for the most final mass; the integration's tolerances (the first guess's propagation).
    """

    def __init__(self, x0: Annotated[NDArray[numpy.float64], dict(shape=(6), order='C')], target: TransferTarget, phases: Sequence[PhaseSetup], duration: float = ..., rtol: float = ..., atol: float = ...) -> None: ...

    @property
    def x0(self) -> Annotated[NDArray[numpy.float64], dict(shape=(6), order='C')]: ...

    @x0.setter
    def x0(self, arg: Annotated[NDArray[numpy.float64], dict(shape=(6), order='C')], /) -> None: ...

    @property
    def target(self) -> TransferTarget: ...

    @target.setter
    def target(self, arg: TransferTarget, /) -> None: ...

    @property
    def phases(self) -> list[PhaseSetup]: ...

    @phases.setter
    def phases(self, arg: Sequence[PhaseSetup], /) -> None: ...

    @property
    def duration(self) -> float: ...

    @duration.setter
    def duration(self, arg: float, /) -> None: ...

    def __eq__(self, arg: PhasedSetup, /) -> bool: ...

    def copy(self) -> PhasedSetup: ...

    def __copy__(self) -> PhasedSetup: ...

    def __deepcopy__(self, memo: object) -> PhasedSetup: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> PhasedSetup:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """
        The field table as data (spec 0032 section 8.1): this type's and every type it reaches.
        """

    def __repr__(self) -> str: ...

class PhasedTransfer:
    """
    What a transfer of phases found (spec 0028 (46) to (48)): the solver's converged, met, stop (why it stopped, as CollocatedTransfer's), iterations, evaluations and stationarity; the total duration [s], the Δv [km/s] and the propellant [kg]; the end state; each phase as a CollocatedTransfer (its law's nodes, none for a coast; its times from the transfer's start).
    """

    @property
    def converged(self) -> bool: ...

    @property
    def met(self) -> bool: ...

    @property
    def stop(self) -> str: ...

    @property
    def iterations(self) -> int: ...

    @property
    def evaluations(self) -> int: ...

    @property
    def stationarity(self) -> float: ...

    @property
    def duration(self) -> float: ...

    @property
    def delta_v(self) -> float: ...

    @property
    def propellant(self) -> float: ...

    @property
    def end(self) -> Annotated[NDArray[numpy.float64], dict(shape=(6), order='C')]: ...

    @property
    def phases(self) -> list[CollocatedTransfer]: ...

    @property
    def history(self) -> list[lunorbit._lunorbit._problem.SqpIteration]: ...

    @property
    def diagnosis(self) -> lunorbit._lunorbit._problem.SqpDiagnosis | None: ...

    def __repr__(self) -> str: ...

def collocated_phases(setup: PhasedSetup, *, threads: int = ..., max_iterations: int = ..., optimality: float = ..., warm: bool = ..., progress: Callable | None = ..., diagnosis: bool = ..., max_seconds: float | None = ...) -> PhasedTransfer:
    """
    A transfer of phases by collocation on the sparse SQP (spec 0028 (46) to (48)) from each phase's first guess: the least total time, or the most final mass for the given total. `warm`: the first guess is a neighbouring solution (spec 0028 (45)). `progress`, `diagnosis` and `max_seconds` as collocated_transfer's. Not converged is not an error: check converged and met.
    """

class Overshoot:
    """
    An overshoot to a drifting plane (spec 0028 (49)): setup (the PhasedSetup with its first guess), top (the arithmetic's semi-major axis at the top [km]), hold (its coast there [s]; 0 at the least time) and miss (the node the direct transfer would arrive at, less the target's [rad], by the same arithmetic).
    """

    @property
    def setup(self) -> PhasedSetup: ...

    @property
    def top(self) -> float: ...

    @property
    def hold(self) -> float: ...

    @property
    def miss(self) -> float: ...

    def __repr__(self) -> str: ...

def node_miss(setup: TransferSetup) -> float:
    """
    The node at which setup's direct transfer arrives, less its target's there [rad, within ( -pi, pi ]], by the arithmetic of the node's drift along Edelbaum's leg (spec 0028 (49)): negative for a prograde orbit that passes the plane (its node regresses past the target's). The target's node must be given.
    """

def overshoot(setup: TransferSetup, *, nodes: int = ..., interval: float = ..., duration: float = ...) -> Overshoot:
    """
    A missed plane recovered from above (spec 0028 (49)): from setup's start under its model to its target's drifting plane (its node given, node_rate not zero), up to a circle above the target where the node drifts back against the target's, then down onto it. duration 0: the least time, one law up and down; given [s]: the least propellant within it, a coast at the top. The top from the node's drift along Edelbaum's legs; each leg's law of `nodes` nodes, the meshes at about `interval` [s] an interval. Raises where the direct transfer does not pass the plane or the total is too short. Solve its setup with collocated_phases.
    """

def law_states(setup: TransferSetup, nodes: Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='F')], duration: float, times: Sequence[float], *, start: float = ..., fractions: Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')] | None = ..., rtol: float = ..., atol: float = ...) -> Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='F')]:
    """
    The averaged states at `times` [s from the law's start, increasing, within [ start, duration ]] of the law of `nodes` (K x 5) and its fractions over the duration [s], propagated from setup.x0 at the law's time `start` under setup.model (spec 0028 (43)): a stretch of a law flown from any state, under any model (a thrust scaled, a pointing error, 0 for a coast).
    """

def law_end(setup: TransferSetup, nodes: Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='F')], duration: float, *, rtol: float = ..., atol: float = ..., fractions: Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')] | None = ...) -> Annotated[NDArray[numpy.float64], dict(shape=(6), order='C')]:
    """
    The averaged state at the end of the law of `nodes` (K x 5, linear between s_j = j / ( K - 1 )) over the duration [s], with the free fractions (one, or one per node; None: the model's), propagated from the setup's start by increment 1's integrator: the collocation's accuracy.
    """

class DesignLaw:
    """
    Spec 0032 section 7.9: an averaged design's law for a trajectory's arc, from design_law: the `costates` law, the design's duration [s], its thrust fraction (1: on throughout) and whether the engine is off in the shadow (the arc's `eclipses: coast`, spec 0041 2.6).
    """

    @property
    def law(self) -> lunorbit._lunorbit.trajectory.CostatesLaw:
        """
        The law (lunorbit.trajectory.CostatesLaw): the design's nodes in the axes named, each free or fixed.
        """

    @property
    def duration(self) -> float:
        """The design's duration [s]."""

    @property
    def fraction(self) -> float:
        """The thrust fraction: the model's, or the design's one free fraction."""

    @property
    def eclipses(self) -> bool:
        """
        Whether the design's engine is off in the shadow: the arc's thrust takes `eclipses='coast'` (spec 0041 2.6; the threshold 1/2, the design's).
        """

    def __repr__(self) -> str: ...

def design_law(setup: TransferSetup, transfer: CollocatedTransfer, axes: str, *, free: bool = ...) -> DesignLaw:
    """
    Spec 0032 section 7.9: the `costates` law of a collocated transfer (its nodes in `axes`, the universe's axes the design's elements are in: 'icrf', or axes fixed at an epoch), every node free or every one fixed, with its duration and fraction, for a trajectory's arc; the caller composes the arc (its start coasting_state of the design's, its duration and fraction these, `eclipses='coast'` where the design has eclipses). A design the flight cannot fly as designed is refused: a fraction per node, arcs placed by effectivity, a Sun zone, a pointing error, the hybrid's biases.
    """

def equator_axes(model: lunorbit._lunorbit.model.Model, t0: lunorbit._lunorbit.Epoch | str) -> Annotated[NDArray[numpy.float64], dict(shape=(3, 3), order='F')]:
    """
    The transfer's frame at t0 (spec 0028 (18)), its axes as rows in ICRF: z the Earth's celestial intermediate pole (the CIP: precession and nutation, without the polar motion), x ICRF's x projected onto the equator. A model without Earth orientation (J2 about ICRF's z) gives the identity. A state x in ICRF is axes @ x in the frame (position and velocity alike).
    """

def coasting_mean(model: lunorbit._lunorbit.model.Model, t: lunorbit._lunorbit.Epoch | str, x: Annotated[NDArray[numpy.float64], dict(shape=(6), order='C')], *, mu: float, mass: float = ..., axes: Annotated[NDArray[numpy.float64], dict(shape=(3, 3), order='F')] | None = ..., rtol: float = ..., atol: float = ...) -> Annotated[NDArray[numpy.float64], dict(shape=(6), order='C')]:
    """
    The mean elements of the osculating state x = ( r [km], v [km/s] ) at t, in the transfer's frame `axes` (rows in ICRF; None: equator_axes( model, t )), by numerical averaging (spec 0028 (27)): the osculating ( p, f, g, h, k ) averaged in time with a triangular weight over the revolution before t and the revolution after it, the model's dynamics alone from x (no thrust). The averaged state ( p [km], f, g, h, k, mass [kg] ), the mass as given; averaged_elements() gives a, e, i, raan, aop. Any eccentricity below one, any prograde inclination.
    """

class CoastingState:
    """
    The osculating state of mean elements (spec 0028 (28)), and how it was found.
    """

    @property
    def x(self) -> Annotated[NDArray[numpy.float64], dict(shape=(6), order='C')]:
        """The state ( r [km], v [km/s] ) in the transfer's frame."""

    @property
    def iterations(self) -> int: ...

    @property
    def residual(self) -> float:
        """
        The last mean's difference from the given: p's relative, f, g, h, k's absolute.
        """

    def __repr__(self) -> str: ...

def coasting_state(model: lunorbit._lunorbit.model.Model, t: lunorbit._lunorbit.Epoch | str, mean: Annotated[NDArray[numpy.float64], dict(shape=(6), order='C')], *, mu: float, true_longitude: float = ..., axes: Annotated[NDArray[numpy.float64], dict(shape=(3, 3), order='F')] | None = ..., rtol: float = ..., atol: float = ..., tolerance: float = ..., max_iterations: int = ...) -> CoastingState:
    """
    The osculating state at t whose coasting mean (coasting_mean) is the averaged state `mean` ( p, f, g, h, k, mass; the mass unused), at the osculating true longitude [rad] (Omega + omega + nu, in the frame): spec 0028 (28), by the fixed point on the osculating elements (about three digits an iteration). In the transfer's frame `axes` (None: equator_axes( model, t )).
    """

class FlownTransfer:
    """
    The law flown in a model's dynamics (spec 0028 (29)): the end's epoch, osculating state (in the transfer's frame) and mass; at each revolution of the flight, its epoch (seconds from the start), the flight's mean elements and mass (n x 6, as an averaged state) and the averaged arc of the same law there (n x 6); the averaged arc's end; the integrator's steps and evaluations.
    """

    @property
    def end_epoch(self) -> lunorbit._lunorbit.Epoch: ...

    @property
    def end(self) -> Annotated[NDArray[numpy.float64], dict(shape=(6), order='C')]: ...

    @property
    def end_mass(self) -> float: ...

    @property
    def times(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')]: ...

    @property
    def means(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='F')]: ...

    @property
    def designed(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='F')]: ...

    @property
    def designed_end(self) -> Annotated[NDArray[numpy.float64], dict(shape=(6), order='C')]: ...

    @property
    def steps(self) -> int: ...

    @property
    def evaluations(self) -> int: ...

    @property
    def on_time(self) -> float: ...

    @property
    def switches(self) -> int: ...

    def __repr__(self) -> str: ...

def fly_transfer(model: lunorbit._lunorbit.model.Model, t0: lunorbit._lunorbit.Epoch | str, x0: Annotated[NDArray[numpy.float64], dict(shape=(6), order='C')], setup: TransferSetup, nodes: Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='F')], duration: float, *, axes: Annotated[NDArray[numpy.float64], dict(shape=(3, 3), order='F')] | None = ..., rtol: float = ..., atol: float = ..., fractions: Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')] | None = ..., until: float | None = ..., switch: str = ..., light_threshold: float = ...) -> FlownTransfer:
    """
    The law of `nodes` (K x 5, as collocated_transfer gives them) over the duration [s] flown in the model's dynamics from the osculating state x0 at t0 (spec 0028 (29)), in the transfer's frame `axes` (None: equator_axes( model, t0 )): the setup's thrust, exhaust velocity and starting mass, the thrust on throughout or switched by the design's switch (35) under the model's fraction or the free `fractions` (36), the direction from the osculating state (16), turned by the setup model's pointing error (41). The flight's mean elements at each revolution (27) against the averaged arc of the same law from setup.x0. `until` [s from t0]: the flight stopped there, inside the law (None: at its end). The model must cover the flight. `switch` (spec 0041 2.3): 'design', the design's switch and with eclipses the thrust times the model's shadow factor, the mass the design's; 'engine', the engine on where the fraction's arcs about the nodes (spec 0030 (4)) and, with eclipses, the light at `light_threshold` or more allow it, exactly (the flight in pieces between the switches), its mass its own, `on_time` and `switches` its own (one fraction, no pointing error).
    """

class FlownSamples:
    """
    A law flown by many samples (fly_samples): each one's end state (N x 6, the transfer's frame), the design's mass there, the integrator's steps, why it failed (empty: it flew; its row NaN).
    """

    @property
    def ends(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='F')]: ...

    @property
    def masses(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')]: ...

    @property
    def steps(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')]: ...

    @property
    def failures(self) -> list[str]: ...

    def __repr__(self) -> str: ...

def fly_samples(model: lunorbit._lunorbit.model.Model, t0: lunorbit._lunorbit.Epoch | str, starts: Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='F')], masses: Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')], setup: TransferSetup, nodes: Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='F')], duration: float, *, spacecraft: Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='F')], until: Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')] | None = ..., axes: Annotated[NDArray[numpy.float64], dict(shape=(3, 3), order='F')] | None = ..., rtol: float = ..., atol: float = ..., fractions: Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')] | None = ..., threads: int = ..., device: str = ...) -> FlownSamples:
    """
    Spec 0031: the law of `nodes` over `duration` flown by many samples, each as fly_transfer flies it (the same bits): its osculating start (starts, N x 6, the transfer's frame) at t0, its mass (masses), its true spacecraft (spacecraft, N x 5: the thrust's and the exhaust velocity's scales on the setup model's, the pointing error R, T, N [rad] in place of the model's), its design's switch built from them from setup.x0's mean, cut at its `until` [s from t0; 0 or None: the law's end]. A sample a task over `threads` (0: the hardware's). `device`: 'cpu', each sample fly_transfer's flight; 'cpu-batch', the samples as one batch on the host's threads (the same bits); 'gpu', the batch on the CUDA device, a thread a sample (the host's to the rounding of the device's elementary functions; a build with CUDA, lunorbit.cuda). A sample that fails has its row NaN and its failure's text.
    """

class HybridStep:
    """
    One solve of the hybrid transfer (spec 0028 (61)): the transfer's duration [s] and propellant [kg]; the flight's mean at the horizon's end less the averaged horizon's end (p [km], f, g, h, k, mass [kg]); its agreement (| dp | / p, | df | to | dk |, the largest); the SQP's iterations, converged and met.
    """

    @property
    def solve(self) -> int: ...

    @property
    def duration(self) -> float: ...

    @property
    def propellant(self) -> float: ...

    @property
    def mismatch(self) -> Annotated[NDArray[numpy.float64], dict(shape=(6), order='C')]: ...

    @property
    def agreement(self) -> float: ...

    @property
    def iterations(self) -> int: ...

    @property
    def converged(self) -> bool: ...

    @property
    def met(self) -> bool: ...

    def __repr__(self) -> str: ...

class HybridTransfer:
    """
    The hybrid transfer (spec 0028 (60), (61)): design, the last solve's two phases (the horizon, then the rest, a PhasedTransfer); the start's mean (an averaged state); flight, the horizon's law flown in the model's dynamics (a FlownTransfer: its end the commanded horizon's osculating end); flown_end, that end's mean; bias, the horizon's averaged rate correction (p [km/s], f, g, h, k [1/s]); steps, each solve's; agreed, whether the averaged horizon ends where the flight does, to the tolerance.
    """

    @property
    def design(self) -> PhasedTransfer: ...

    @property
    def start(self) -> Annotated[NDArray[numpy.float64], dict(shape=(6), order='C')]: ...

    @property
    def flight(self) -> FlownTransfer: ...

    @property
    def flown_end(self) -> Annotated[NDArray[numpy.float64], dict(shape=(6), order='C')]: ...

    @property
    def bias(self) -> list[float]: ...

    @property
    def steps(self) -> list[HybridStep]: ...

    @property
    def agreed(self) -> bool: ...

    def __repr__(self) -> str: ...

def hybrid_transfer(model: lunorbit._lunorbit.model.Model, t0: lunorbit._lunorbit.Epoch | str, x0: Annotated[NDArray[numpy.float64], dict(shape=(6), order='C')], setup: TransferSetup, *, horizon: float = ..., horizon_nodes: int = ..., horizon_intervals: int = ..., intervals: int = ..., threads: int = ..., corrections: int = ..., tolerance: float = ..., axes: Annotated[NDArray[numpy.float64], dict(shape=(3, 3), order='F')] | None = ..., rtol: float = ..., atol: float = ..., guess_nodes: Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='F')] | None = ..., guess_duration: float = ..., guess_fractions: Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')] | None = ...) -> HybridTransfer:
    """
    The hybrid transfer by iteration (spec 0028 (60), (61), option 1): from the osculating state x0 at t0 (in the transfer's frame `axes`, None: equator_axes( model, t0 )), the averaged setup's transfer (its x0's mass the start's, its elements replaced by x0's mean) solved in two phases, the horizon [s] (its own nodes and mesh) then the rest (the setup's nodes, `intervals`); the horizon's law flown in the model's dynamics, its end's mean against the averaged horizon's end, the difference over the horizon added to the horizon's averaged rates, solved again until they agree (the largest of | dp | / p, | df | to | dk | within `tolerance`) or after `corrections` more solves. The fastest transfer, or the most final mass for the setup's given duration (its fraction form and bounds in each phase; spec 0028 revision 20). `guess_nodes` (the setup's K x 5) over `guess_duration` [s] with `guess_fractions`: the whole transfer's first guess (a previous plan's law, as collocated_transfer's warm start); None: Edelbaum's.
    """

class JointTransfer:
    """
    The joint hybrid transfer (spec 0028 (62)): its SQP's converged, met, iterations and history; the duration [s] (the horizon's and the rest's) and the propellant [kg]; the horizon's law (K_H x 5 unit costates in time over the horizon) and its flight's osculating end, that end's mean (the rest's start); the rest (a CollocatedTransfer, its times from the horizon's end); first, option 1's result (its first guess).
    """

    @property
    def converged(self) -> bool: ...

    @property
    def met(self) -> bool: ...

    @property
    def iterations(self) -> int: ...

    @property
    def duration(self) -> float: ...

    @property
    def propellant(self) -> float: ...

    @property
    def horizon_nodes(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='F')]: ...

    @property
    def horizon_end(self) -> Annotated[NDArray[numpy.float64], dict(shape=(6), order='C')]: ...

    @property
    def flown_end(self) -> Annotated[NDArray[numpy.float64], dict(shape=(6), order='C')]: ...

    @property
    def rest(self) -> CollocatedTransfer: ...

    @property
    def first(self) -> HybridTransfer: ...

    @property
    def history(self) -> list[lunorbit._lunorbit._problem.SqpIteration]: ...

    def __repr__(self) -> str: ...

def joint_transfer(model: lunorbit._lunorbit.model.Model, t0: lunorbit._lunorbit.Epoch | str, x0: Annotated[NDArray[numpy.float64], dict(shape=(6), order='C')], setup: TransferSetup, *, horizon: float = ..., horizon_nodes: int = ..., horizon_intervals: int = ..., intervals: int = ..., threads: int = ..., corrections: int = ..., tolerance: float = ..., fixed_step: float = ..., axes: Annotated[NDArray[numpy.float64], dict(shape=(3, 3), order='F')] | None = ..., rtol: float = ..., atol: float = ...) -> JointTransfer:
    """
    The joint hybrid transfer (spec 0028 (62), option 2): hybrid_transfer's result (option 1) as the first guess of one problem whose horizon is the model's dynamics itself (the horizon's law flown from x0 on a fixed step, `fixed_step` [s], 0: 1/256 of the start's period), joined to the averaged rest by the mean elements (p, f, g, h, k and the mass; never the anomaly) within `tolerance`; the join's partials by duals and differences, the horizon's curvature by a damped BFGS block, the rest's exact.
    """

class FullShootingTransfer:
    """
    A transfer solved again in the full dynamics (spec 0030): the SQP's converged, met, stop, iterations and history; the duration [s] and the propellant [kg]; node, the angle the start's node moved by [rad] where it was free (states[0] is the start so turned); nodes, the law (K x 5 unit costates at s_j = j / ( K - 1 ) of the duration); times [s from the start], states (osculating, in the transfer's frame, km and km/s) and masses [kg] at the N + 1 segment ends; arrival, the last state's mean ( p [km], f, g, h, k ) and the mass; on_time [s] and switches, the engine's; rows and violations, each row's name and its violation over its tolerance at the answer (1 or less: met; the last stage's targets); values and derivatives, the evaluations of the rows (pass 1 alone) and of their partials (both passes), with their seconds.
    """

    @property
    def converged(self) -> bool: ...

    @property
    def met(self) -> bool: ...

    @property
    def stop(self) -> str: ...

    @property
    def iterations(self) -> int: ...

    @property
    def duration(self) -> float: ...

    @property
    def propellant(self) -> float: ...

    @property
    def node(self) -> float: ...

    @property
    def stages(self) -> int: ...

    @property
    def stage_iterations(self) -> list[int]: ...

    @property
    def rows(self) -> list[str]: ...

    @property
    def violations(self) -> list[float]: ...

    @property
    def diagnosis(self) -> lunorbit._lunorbit._problem.SqpDiagnosis | None: ...

    @property
    def nodes(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='F')]: ...

    @property
    def times(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')]: ...

    @property
    def states(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='F')]: ...

    @property
    def masses(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None,), order='C')]: ...

    @property
    def arrival(self) -> Annotated[NDArray[numpy.float64], dict(shape=(6), order='C')]: ...

    @property
    def on_time(self) -> float: ...

    @property
    def switches(self) -> int: ...

    @property
    def values(self) -> int: ...

    @property
    def derivatives(self) -> int: ...

    @property
    def values_seconds(self) -> float: ...

    @property
    def derivatives_seconds(self) -> float: ...

    @property
    def pass1_seconds(self) -> float:
        """
        With a batch (device 'cpu-batch' or 'gpu'): the partials' pass 1 of every segment [s]
        """

    @property
    def jacobian_seconds(self) -> float:
        """With a batch: the model's node Jacobians in the batch [s]"""

    @property
    def pass2_seconds(self) -> float:
        """
        With a batch: the segments' pass 2 from them (the thrust's columns, the steps' solves, the pieces chained) [s]
        """

    @property
    def nodes_evaluated(self) -> int:
        """With a batch: the node Jacobians the batch evaluated"""

    @property
    def kept_flights(self) -> int:
        """
        The partials calls that took the values call's flights at their point (pass 1 not flown again)
        """

    @property
    def history(self) -> list[lunorbit._lunorbit._problem.SqpIteration]: ...

    def __repr__(self) -> str: ...

def full_shooting(model: lunorbit._lunorbit.model.Model, t0: lunorbit._lunorbit.Epoch | str, x0: Annotated[NDArray[numpy.float64], dict(shape=(6), order='C')], setup: TransferSetup, nodes: Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='F')], duration: float, *, segments: int = ..., segment: float = ..., free_node: bool = ..., stages: int = ..., stage_optimality: float = ..., diagnosis: bool = ..., tolerance: float = ..., threads: int = ..., axes: Annotated[NDArray[numpy.float64], dict(shape=(3, 3), order='F')] | None = ..., rtol: float = ..., atol: float = ..., update: str = ..., memory: int = ..., max_iterations: int = ..., optimality: float = ..., progress: Callable | None = ..., max_seconds: float | None = ..., sliding_boundaries: bool = ..., feasible_stages: bool = ..., arrival_margin: float = ..., device: str = ..., keep_flights: bool = ..., light_threshold: float = ...) -> FullShootingTransfer:
    """
    A transfer solved again in the model's full dynamics by multiple shooting (spec 0030): from the osculating state x0 at t0 (in the transfer's frame `axes`, None: equator_axes( model, t0 )) to the averaged setup's target at the coasting mean of the last state, the fastest; the setup's engine, fraction (the arcs at the nodes, exact: the engine on where the argument of latitude is within the fraction's half-width of a node), eclipses (spec 0041: the engine off where the model's shadow factor is below `light_threshold`, exact; the model must have the body's shadow, a radiation pressure term with occulters) and x0's mass; `nodes` (K x 5) over `duration` [s], the first guess's law (collocated_transfer's), flown from x0 for the first guess's states. `segments` (0: of `segment` seconds each at the first guess's duration), their inner boundaries epochs fixed at the first guess's and the last the transfer's end (`sliding_boundaries`: each at its share of the duration, the form before 0.49.0, for comparison); the unknowns the law's nodes, the duration and each segment end's equinoctial elements and mass; the defects within `tolerance` (p and the mass in the start's). `free_node`: the start's node free (the whole transfer turned about the pole by an unknown angle, x0 with it; the target's node must be given). `stages`: the target approached in that many steps from where the first guess arrives, each solved from the one before (a first guess far from the target in the model's dynamics: a real gravity field's eccentricity and node against an averaged J2's); the result's stages are those solved, stage_iterations each one's and then the optimisation's: every stage is solved for its target alone, without the objective, and the fastest transfer is sought from the last one's answer, so that the result meets the target whether that converges or not (`feasible_stages` False: each stage the fastest transfer to its target, the stages before the last to `stage_optimality`); between the stages and before the first the arrival is kept inside a thrust arc, `arrival_margin` of an arc from its edges (0: left where it is), and out of the shadow with eclipses, since in a coast the duration moves nothing. `diagnosis`: what holds the last stage back at its answer (an SqpDiagnosis, as collocated_transfer's). The flights at `rtol`, `atol`, the segments over `threads` (0: the hardware's). `update`: the quasi-Newton update of the Hessian, 'rank_one' (each function's own), 'limited_bfgs' (`memory` pairs) or 'damped_bfgs' (dense, to 1000 unknowns). `progress`, `max_seconds`: as collocated_transfer's. The model's own mass (its drag's and radiation pressure's) stays its parameter's. `device`: where the partials' pass 2 takes the model's node Jacobians: 'cpu' (each segment's two passes on a thread), 'gpu' (a CUDA build: every segment's pass 1 on the threads, the model's Jacobians at all their nodes on the device in one call, each segment's pass 2 from them on the threads; the same partials to the rounding), 'cpu-batch' (that form with the host's threads in the device's place, the same bits as 'cpu', for comparison); the parts' times in the result. `keep_flights`: the values call's flights kept for the partials at the same point, where the solver asks for them (pass 1 once a point, the same partials; a long raise some 125 MB), kept_flights in the result. Not converged is not an error: check converged, met and stop.
    """
