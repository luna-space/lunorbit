"""
The native part of lunorbit.problem (spec 0042 section 4.5): see that module.
"""

from collections.abc import Callable, Iterable, Iterator, Sequence
import os
from typing import Annotated, overload

import numpy
from numpy.typing import NDArray

import lunorbit._lunorbit.trajectory
import lunorbit._lunorbit.universe


class SqpIteration:
    """
    One iteration of the sparse SQP (spec 0028 revision 14): the point's objective, infeasibility (the largest constraint's violation over its tolerance: 1 or less is met) and stationarity (19); the step from it: its length, alpha (the share the line search took; 0: the last row), taken (how LUNOPT 0.4.0's filter took the step: 'f' for the objective, 'h' for the violation, ' ' none), the regularisation; hessian (evaluated anew after the step); the evaluations so far and the seconds since the start; restoration (an iteration of LUNOPT 0.3.0's feasibility restoration, ADR-0030), fallback (an iteration of LUNOPT 0.12.0's feasibility fallback). penalty is 0: the l1 merit's penalty until LUNOPT 0.4.0, kept for the readers of older wheels. str() is its line of the log (sqp_heading()).
    """

    @property
    def iteration(self) -> int: ...

    @property
    def objective(self) -> float: ...

    @property
    def infeasibility(self) -> float: ...

    @property
    def stationarity(self) -> float: ...

    @property
    def step(self) -> float: ...

    @property
    def alpha(self) -> float: ...

    @property
    def regularisation(self) -> float: ...

    @property
    def taken(self) -> str: ...

    @property
    def penalty(self) -> float: ...

    @property
    def hessian(self) -> bool: ...

    @property
    def evaluations(self) -> int: ...

    @property
    def seconds(self) -> float: ...

    @property
    def restoration(self) -> bool: ...

    @property
    def fallback(self) -> bool: ...

    def __str__(self) -> str: ...

    def __repr__(self) -> str: ...

def sqp_heading() -> str:
    """The heading of the SQP's log, above str( SqpIteration )'s lines."""

class SqpConstraintReport:
    """
    A constraint in the diagnosis: name, violation (( g - target ) / tolerance), multiplier (d f / d target), price (| lambda | tolerance).
    """

    @property
    def name(self) -> str: ...

    @property
    def violation(self) -> float: ...

    @property
    def multiplier(self) -> float: ...

    @property
    def price(self) -> float: ...

    def __repr__(self) -> str: ...

class SqpUnknownReport:
    """
    An unknown in the diagnosis: name, value, residual (its stationarity residual, relative; at a bound the bound's multiplier), bound ('lower', 'upper' or '').
    """

    @property
    def name(self) -> str: ...

    @property
    def value(self) -> float: ...

    @property
    def residual(self) -> float: ...

    @property
    def bound(self) -> str: ...

    def __repr__(self) -> str: ...

class SqpConstraintFamily:
    """
    A family of constraints (their names without indices): count, the worst violation and the highest price, and which.
    """

    @property
    def family(self) -> str: ...

    @property
    def count(self) -> int: ...

    @property
    def violation(self) -> float: ...

    @property
    def worst(self) -> str: ...

    @property
    def price(self) -> float: ...

    @property
    def priciest(self) -> str: ...

    def __repr__(self) -> str: ...

class SqpUnknownFamily:
    """
    A family of unknowns: count, at_bounds, the largest stationarity residual (relative) and which.
    """

    @property
    def family(self) -> str: ...

    @property
    def count(self) -> int: ...

    @property
    def at_bounds(self) -> int: ...

    @property
    def residual(self) -> float: ...

    @property
    def unsettled(self) -> str: ...

    def __repr__(self) -> str: ...

class SqpDiagnosis:
    """
    What holds an optimisation back at its last point (spec 0028 (53)): the families of constraints and unknowns; the constraints violated (the worst first) and priced (the highest first: the prohibitive ones); the unknowns at a bound and unsettled; the constraints' Jacobian's rank, the constraints it finds dependent, the unknowns nothing depends on; least_squares where the multipliers are the least-squares ones. str() is the text.
    """

    @property
    def constraint_families(self) -> list[SqpConstraintFamily]: ...

    @property
    def unknown_families(self) -> list[SqpUnknownFamily]: ...

    @property
    def least_squares(self) -> bool: ...

    @property
    def violated(self) -> list[SqpConstraintReport]: ...

    @property
    def priced(self) -> list[SqpConstraintReport]: ...

    @property
    def at_bounds(self) -> list[SqpUnknownReport]: ...

    @property
    def unsettled(self) -> list[SqpUnknownReport]: ...

    @property
    def constraints(self) -> int: ...

    @property
    def rank(self) -> int: ...

    @property
    def dependent(self) -> list[str]: ...

    @property
    def unused(self) -> list[str]: ...

    def __str__(self) -> str: ...

    def __repr__(self) -> str: ...

class ArcPoint:
    """
    A point of the trajectory: an arc's start or end, ArcPoint('raise', 'end') or its line ArcPoint('raise.end'); or a control point, by its name, ArcPoint('slot') (spec 0032 section 12.6). A string where an ArcPoint is expected is read as its line.
    """

    def __init__(self, arc: str, end: str | None = ...) -> None: ...

    @property
    def arc(self) -> str: ...

    @arc.setter
    def arc(self, arg: str, /) -> None: ...

    @property
    def end(self) -> str: ...

    @end.setter
    def end(self, arg: str, /) -> None: ...

    def __eq__(self, arg: ArcPoint, /) -> bool: ...

    def __copy__(self) -> ArcPoint: ...

    def __deepcopy__(self, memo: object) -> ArcPoint: ...

    def __getstate__(self) -> str: ...

    def __setstate__(self, arg: str, /) -> None: ...

    def __repr__(self) -> str: ...

class Objective:
    """
    The objective: a function at a point, minimised or maximised (spec 0032 section 7.5), or delta_v without a point, the sum over the impulses (spec 0036 section 4); its scale in the function's internal unit (None: the solver's objective_scale).
    """

    def __init__(self, goal: str, function: str, at: ArcPoint | None = ..., body: str | None = ..., axes: str | None = ..., mean: bool = ..., scale: float | None = ..., station: str | None = ...) -> None: ...

    def __copy__(self) -> Objective: ...

    def __deepcopy__(self, memo: object) -> Objective: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    @staticmethod
    def from_line(text: str) -> Objective:
        """
        The objective from its line, GOAL FUNCTION @ ARC.start|end or @ CONTROL (spec 0032 section 7.5), or 'minimise delta_v'.
        """

    def line(self) -> str | None:
        """Its line in the internal units; None where only the long form says it."""

    @property
    def goal(self) -> str: ...

    @goal.setter
    def goal(self, arg: str, /) -> None: ...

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
    def axes(self) -> str | None: ...

    @axes.setter
    def axes(self, arg: str | None, /) -> None: ...

    @property
    def mean(self) -> bool: ...

    @mean.setter
    def mean(self, arg: bool, /) -> None: ...

    @property
    def at(self) -> ArcPoint | None: ...

    @at.setter
    def at(self, arg: ArcPoint | None, /) -> None: ...

    @property
    def scale(self) -> float | None: ...

    @scale.setter
    def scale(self, arg: float | None, /) -> None: ...

    def __eq__(self, arg: Objective, /) -> bool: ...

    def copy(self) -> Objective: ...

    def __repr__(self) -> str: ...

class Constraint:
    """
    A constraint: a function at a point or over an arc within its relation, its values in the function's unit (spec 0032 sections 1.3, 7.4, 7.5).
    """

    def __init__(self, *, name: str = '', function: str = 'semi_major_axis', body: str | None = None, station: str | None = None, axes: str | None = None, mean: bool = False, equal: float | None = None, min: float | None = None, max: float | None = None, at: ArcPoint | str | dict | None = None, since: ArcPoint | str | dict | None = None, over: str | None = None, tolerance: float | None = None, places: float | None = None) -> None: ...

    @property
    def name(self) -> str:
        """Its name, its key in the problem's constraints."""

    @name.setter
    def name(self, arg: str, /) -> None: ...

    @property
    def function(self) -> str:
        """The function."""

    @function.setter
    def function(self, arg: str, /) -> None: ...

    @property
    def body(self) -> str | None:
        """The orbit's body."""

    @body.setter
    def body(self, arg: str | None, /) -> None: ...

    @property
    def station(self) -> str | None:
        """The station whose look it is."""

    @station.setter
    def station(self, arg: str | None, /) -> None: ...

    @property
    def axes(self) -> str | None:
        """The axes of a function that needs them."""

    @axes.setter
    def axes(self, arg: str | None, /) -> None: ...

    @property
    def mean(self) -> bool:
        """The elements' mean in place of the osculating ones."""

    @mean.setter
    def mean(self, arg: bool, /) -> None: ...

    @property
    def equal(self) -> float | None:
        """
        The value it equals (an epoch's seconds from 2000-01-01T00:00:00 TDB; with 'since' a duration's).
        """

    @equal.setter
    def equal(self, arg: float | None, /) -> None: ...

    @property
    def min(self) -> float | None:
        """Its lower bound."""

    @min.setter
    def min(self, arg: float | None, /) -> None: ...

    @property
    def max(self) -> float | None:
        """Its upper bound."""

    @max.setter
    def max(self, arg: float | None, /) -> None: ...

    @property
    def at(self) -> ArcPoint | None:
        """The point at which it holds."""

    @at.setter
    def at(self, arg: ArcPoint | str | dict | None, /) -> None: ...

    @property
    def since(self) -> ArcPoint | None:
        """
        The point from which the function's change to 'at' is held; none: its value.
        """

    @since.setter
    def since(self, arg: ArcPoint | str | dict | None, /) -> None: ...

    @property
    def over(self) -> str | None:
        """The arc over which it holds."""

    @over.setter
    def over(self, arg: str | None, /) -> None: ...

    @property
    def tolerance(self) -> float | None:
        """Its tolerance; none: the function's default."""

    @tolerance.setter
    def tolerance(self, arg: float | None, /) -> None: ...

    @property
    def places(self) -> float | None:
        """Over an arc: its places per revolution; none: 8."""

    @places.setter
    def places(self, arg: float | None, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: Constraint, /) -> bool: ...

    def copy(self) -> Constraint: ...

    def __copy__(self) -> Constraint: ...

    def __deepcopy__(self, memo: object) -> Constraint: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> Constraint:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """
        The field table as data (spec 0032 section 8.1): this type's and every type it reaches.
        """

    @staticmethod
    def from_line(name: str, text: str) -> Constraint:
        """
        A constraint from its line, FUNCTION RELATION PLACE [| TOLERANCE] (spec 0032 section 1.3), its values read in the units written.
        """

    def line(self) -> str | None:
        """Its line in the internal units; None where only the long form says it."""

class ConstraintList:
    @overload
    def __init__(self) -> None:
        """Default constructor"""

    @overload
    def __init__(self, arg: ConstraintList, /) -> None:
        """Copy constructor"""

    @overload
    def __init__(self, arg: Iterable[Constraint], /) -> None:
        """Construct from an iterable object"""

    def __len__(self) -> int: ...

    def __bool__(self) -> bool:
        """Check whether the vector is nonempty"""

    def __repr__(self) -> str: ...

    def __iter__(self) -> Iterator[Constraint]: ...

    @overload
    def __getitem__(self, arg: int, /) -> Constraint: ...

    @overload
    def __getitem__(self, arg: slice, /) -> ConstraintList: ...

    @overload
    def __getitem__(self, name: str) -> Constraint:
        """The entry of that name."""

    def clear(self) -> None:
        """Remove all items from list."""

    def append(self, arg: Constraint, /) -> None:
        """Append ``arg`` to the end of the list."""

    def insert(self, arg0: int, arg1: Constraint, /) -> None:
        """Insert object ``arg1`` before index ``arg0``."""

    def pop(self, index: int = ...) -> Constraint:
        """Remove and return item at ``index`` (default last)."""

    def extend(self, arg: ConstraintList, /) -> None:
        """Extend ``self`` by appending elements from ``arg``."""

    @overload
    def __setitem__(self, arg0: int, arg1: Constraint, /) -> None: ...

    @overload
    def __setitem__(self, arg0: slice, arg1: ConstraintList, /) -> None: ...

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

class Matching:
    """
    The tolerances of the rows that hold a meeting's two sides together (spec 0032 section 7.2).
    """

    def __init__(self, *, at: str | None = None, elements: str = 'cartesian', position: float | str | None = None, velocity: float | str | None = None, tolerance: float | str | None = None, mass: float | str = 0.001, epoch: float | str = 0.001) -> None: ...

    @property
    def at(self) -> str | None:
        """
        In 'matches' only: the meeting, its match or control point (spec 0032 section 12.2).
        """

    @at.setter
    def at(self, arg: str | None, /) -> None: ...

    @property
    def elements(self) -> str:
        """The elements matched: cartesian or equinoctial."""

    @elements.setter
    def elements(self, arg: str, /) -> None: ...

    @property
    def position(self) -> float | None:
        """Cartesian: the position's tolerance. [km]"""

    @position.setter
    def position(self, arg: float | str | None, /) -> None: ...

    @property
    def velocity(self) -> float | None:
        """Cartesian: the velocity's tolerance. [km/s]"""

    @velocity.setter
    def velocity(self, arg: float | str | None, /) -> None: ...

    @property
    def tolerance(self) -> float | None:
        """
        Equinoctial: the elements' tolerance (p relative to the larger, f, g, h, k, L in rad). [1]
        """

    @tolerance.setter
    def tolerance(self, arg: float | str | None, /) -> None: ...

    @property
    def mass(self) -> float:
        """The mass's tolerance; none: 1 g. [kg]"""

    @mass.setter
    def mass(self, arg: float | str, /) -> None: ...

    @property
    def epoch(self) -> float:
        """The epoch's tolerance; none: 1 ms. [s]"""

    @epoch.setter
    def epoch(self, arg: float | str, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: Matching, /) -> bool: ...

    def copy(self) -> Matching: ...

    def __copy__(self) -> Matching: ...

    def __deepcopy__(self, memo: object) -> Matching: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> Matching:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """
        The field table as data (spec 0032 section 8.1): this type's and every type it reaches.
        """

class MatchingList:
    @overload
    def __init__(self) -> None:
        """Default constructor"""

    @overload
    def __init__(self, arg: MatchingList, /) -> None:
        """Copy constructor"""

    @overload
    def __init__(self, arg: Iterable[Matching], /) -> None:
        """Construct from an iterable object"""

    def __len__(self) -> int: ...

    def __bool__(self) -> bool:
        """Check whether the vector is nonempty"""

    def __repr__(self) -> str: ...

    def __iter__(self) -> Iterator[Matching]: ...

    @overload
    def __getitem__(self, arg: int, /) -> Matching: ...

    @overload
    def __getitem__(self, arg: slice, /) -> MatchingList: ...

    def clear(self) -> None:
        """Remove all items from list."""

    def append(self, arg: Matching, /) -> None:
        """Append ``arg`` to the end of the list."""

    def insert(self, arg0: int, arg1: Matching, /) -> None:
        """Insert object ``arg1`` before index ``arg0``."""

    def pop(self, index: int = ...) -> Matching:
        """Remove and return item at ``index`` (default last)."""

    def extend(self, arg: MatchingList, /) -> None:
        """Extend ``self`` by appending elements from ``arg``."""

    @overload
    def __setitem__(self, arg0: int, arg1: Matching, /) -> None: ...

    @overload
    def __setitem__(self, arg0: slice, arg1: MatchingList, /) -> None: ...

    @overload
    def __delitem__(self, arg: int, /) -> None: ...

    @overload
    def __delitem__(self, arg: slice, /) -> None: ...

class Solver:
    """LUNOPT's settings (spec 0032 section 7.5)."""

    def __init__(self, *, max_iterations: int = 200, max_seconds: float | str | None = None, optimality: float = 1e-06, step_tolerance: float = 1e-09, objective_scale: float = 0.0, fallback: bool = True, update: str = 'limited_bfgs', memory: int = 6, threads: int = 0, place_rounds: int = 2, feasible_first: bool = False, arrival_margin: float | str = 0.0) -> None: ...

    @property
    def max_iterations(self) -> int:
        """The iterations' limit; none: 200."""

    @max_iterations.setter
    def max_iterations(self, arg: int, /) -> None: ...

    @property
    def max_seconds(self) -> float | None:
        """The time limit; none: no limit. [s]"""

    @max_seconds.setter
    def max_seconds(self, arg: float | str | None, /) -> None: ...

    @property
    def optimality(self) -> float:
        """The optimality's tolerance; none: 1e-6."""

    @optimality.setter
    def optimality(self, arg: float, /) -> None: ...

    @property
    def step_tolerance(self) -> float:
        """The smallest step; none: 1e-9."""

    @step_tolerance.setter
    def step_tolerance(self, arg: float, /) -> None: ...

    @property
    def objective_scale(self) -> float:
        """The objective's scale; none, or 0: the objective at the start."""

    @objective_scale.setter
    def objective_scale(self, arg: float, /) -> None: ...

    @property
    def fallback(self) -> bool:
        """
        An unconverged solve whose answer meets the constraints ends feasible; none: true.
        """

    @fallback.setter
    def fallback(self, arg: bool, /) -> None: ...

    @property
    def update(self) -> str:
        """The quasi-Newton update; none: limited_bfgs."""

    @update.setter
    def update(self, arg: str, /) -> None: ...

    @property
    def memory(self) -> int:
        """The limited-memory BFGS's pairs; none: 6."""

    @memory.setter
    def memory(self, arg: int, /) -> None: ...

    @property
    def threads(self) -> int:
        """The threads; none, or 0: the machine's."""

    @threads.setter
    def threads(self, arg: int, /) -> None: ...

    @property
    def place_rounds(self) -> int:
        """
        The rounds of places added where a constraint over an arc leaves its range between them (spec 0032 section 7.6); none: 2.
        """

    @place_rounds.setter
    def place_rounds(self, arg: int, /) -> None: ...

    @property
    def feasible_first(self) -> bool:
        """
        The constraints met first without the objective, on limited_bfgs, then the objective from there with these settings; none: false.
        """

    @feasible_first.setter
    def feasible_first(self, arg: bool, /) -> None: ...

    @property
    def arrival_margin(self) -> float:
        """
        Where a thrust arc's free end has its engine off at the start, the end moved on into the next stretch with the engine on, this share of the stretch past its start (a target of elements does not move with an end in a coast); none: 0, the start as written. [1]
        """

    @arrival_margin.setter
    def arrival_margin(self, arg: float | str, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: Solver, /) -> bool: ...

    def copy(self) -> Solver: ...

    def __copy__(self) -> Solver: ...

    def __deepcopy__(self, memo: object) -> Solver: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> Solver:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """
        The field table as data (spec 0032 section 8.1): this type's and every type it reaches.
        """

class Problem:
    """
    A lunorbit problem: the objective, the constraints at a trajectory's points and over its arcs, the matching of its meetings and the solver's settings (spec 0032 section 7.5). Its unknowns are the trajectory's free values.
    """

    def __init__(self, *, name: str = '', objective: Objective | str | dict | None = None, constraints: ConstraintList | Sequence[Constraint] | dict[str, str | dict] = ..., matching: Matching | dict | None = None, matches: MatchingList | Sequence[Matching] | Sequence[str | dict] = ..., solver: Solver | dict = ...) -> None: ...

    @property
    def name(self) -> str:
        """Its name, for messages and results."""

    @name.setter
    def name(self, arg: str, /) -> None: ...

    @property
    def objective(self) -> Objective | None:
        """
        minimise or maximise a function at a point; none: a feasible trajectory.
        """

    @objective.setter
    def objective(self, arg: Objective | str | dict | None, /) -> None: ...

    @property
    def constraints(self) -> ConstraintList:
        """
        The constraints by name, each its line (FUNCTION RELATION PLACE [| TOLERANCE]) or its long form.
        """

    @constraints.setter
    def constraints(self, arg: ConstraintList | dict[str, str | dict], /) -> None: ...

    @property
    def matching(self) -> Matching | None:
        """The matching of the trajectory's meetings; required where it has one."""

    @matching.setter
    def matching(self, arg: Matching | dict | None, /) -> None: ...

    @property
    def matches(self) -> MatchingList:
        """The matching at one meeting each, in place of 'matching' there."""

    @matches.setter
    def matches(self, arg: MatchingList | Sequence[str | dict], /) -> None: ...

    @property
    def solver(self) -> Solver:
        """LUNOPT's settings; none: its defaults."""

    @solver.setter
    def solver(self, arg: Solver | dict, /) -> None: ...

    def __repr__(self) -> str: ...

    def __eq__(self, arg: Problem, /) -> bool: ...

    def copy(self) -> Problem: ...

    def __copy__(self) -> Problem: ...

    def __deepcopy__(self, memo: object) -> Problem: ...

    def __getstate__(self) -> object: ...

    def __setstate__(self, arg: object, /) -> None: ...

    def to_dict(self) -> object:
        """
        The fields as a dictionary, as in a file (values with units as text; defaults left out).
        """

    @staticmethod
    def from_dict(d: object) -> Problem:
        """
        From a dictionary with the fields of a file (values with units as text).
        """

    @staticmethod
    def table() -> object:
        """
        The field table as data (spec 0032 section 8.1): this type's and every type it reaches.
        """

    @staticmethod
    def load(path: str | os.PathLike, universe: lunorbit._lunorbit.universe.Universe, trajectory: lunorbit._lunorbit.trajectory.Trajectory) -> Problem:
        """
        The problem of a file, read with its universe and its trajectory (their names), every error collected (lunorbit.Error, one a line).
        """

    @staticmethod
    def read(text: str, universe: lunorbit._lunorbit.universe.Universe, trajectory: lunorbit._lunorbit.trajectory.Trajectory, *, file: str = ...) -> Problem:
        """
        A problem from YAML text, read with its universe and its trajectory (their names), every error collected; `file` names it in the errors.
        """

    def write(self) -> str:
        """
        Its document: block-style YAML that read reads back to the same problem.
        """

    def save(self, path: str | os.PathLike) -> None:
        """Its document written to a file (see write)."""

    @staticmethod
    def schema() -> str:
        """The JSON Schema of problem documents."""

    def check(self, universe: lunorbit._lunorbit.universe.Universe, trajectory: lunorbit._lunorbit.trajectory.Trajectory) -> list[str]:
        """
        Every rule and reference broken against that universe and trajectory (spec 0032 section 7.5), one message each; empty: it can be solved.
        """

class LinearTerm:
    """
    A term of a linear row: an unknown by its path (Solution.variables, Scenario.variables), its coefficient and its reference value, the value in the unknown's internal unit.
    """

    def __init__(self, path: str, coefficient: float, reference: float = ...) -> None: ...

    @property
    def path(self) -> str: ...

    @path.setter
    def path(self, arg: str, /) -> None: ...

    @property
    def coefficient(self) -> float: ...

    @coefficient.setter
    def coefficient(self, arg: float, /) -> None: ...

    @property
    def reference(self) -> float: ...

    @reference.setter
    def reference(self, arg: float, /) -> None: ...

    def __repr__(self) -> str: ...

class LinearRow:
    """
    A linear row on the unknowns (spec 0032 section 11.5): sum_k c_k ( u_k - u0_k ) = value within its tolerance, held beside the problem's rows by solve( ..., linear= ) and last in the solution's rows and Jacobian. A driver's row, not a mission's: pseudo-arclength continuation's step along a family's tangent.
    """

    def __init__(self, name: str, terms: Sequence[LinearTerm], value: float = ..., tolerance: float = ...) -> None: ...

    @property
    def name(self) -> str: ...

    @name.setter
    def name(self, arg: str, /) -> None: ...

    @property
    def terms(self) -> list[LinearTerm]: ...

    @terms.setter
    def terms(self, arg: Sequence[LinearTerm], /) -> None: ...

    @property
    def value(self) -> float: ...

    @value.setter
    def value(self, arg: float, /) -> None: ...

    @property
    def tolerance(self) -> float: ...

    @tolerance.setter
    def tolerance(self, arg: float, /) -> None: ...

    def __repr__(self) -> str: ...

class SolvedRow:
    """
    A row at the answer: its name (constraints.NAME, NAME[k] at a place, a meeting's), its value and bounds in the function's internal unit, its tolerance, and its violation in tolerances (0 within its bounds).
    """

    @property
    def name(self) -> str: ...

    @property
    def value(self) -> float: ...

    @property
    def lower(self) -> float: ...

    @property
    def upper(self) -> float: ...

    @property
    def tolerance(self) -> float: ...

    @property
    def violation(self) -> float: ...

    def __repr__(self) -> str: ...

class PlaceExcursion:
    """
    The largest excursion sampled between a constraint's places over an arc: the constraint (constraints.NAME), its share of the arc's time, the function's value there and its excess in tolerances.
    """

    @property
    def name(self) -> str: ...

    @property
    def share(self) -> float: ...

    @property
    def value(self) -> float: ...

    @property
    def excess(self) -> float: ...

    def __repr__(self) -> str: ...

class Solution:
    """
    A solved scenario: the descriptions at the answer, its variables there, why the solver stopped, the iterations and the history over the rounds, the objective's function at its point, each row by name (the linear rows last), the rows' Jacobian by the variables there (`jacobian`, a row each of `rows`, a column each of `variables`, internal units), the rounds that added places and the largest excursion left between the places; `scenario` the answer with the solved scenario's problem and texts, to write. The answer's universe shares what the solved one keeps of its files, so a flight of the answer reads none again.
    """

    def fly(self, *, rtol: float = ..., atol: float = ..., event_tolerance: float = ..., event_search: float = ..., threads: int = ..., partials: bool = ..., nodes: int = ..., device: str = ..., dense: bool = ...) -> lunorbit._lunorbit.trajectory.Flight:
        """
        The answer's trajectory flown in its universe: its Flight. Each arc is flown in its direction in its dynamics, with its law's thrust over the mass, for its duration or until its event (spec 0032 section 6.4); the chains on `threads` threads (0: the hardware's), the same bits for any number. `dense` (the default): the flight holds its steps and answers at any epoch within it (state, mass, value, crossings); without, its arcs' ends alone, three evaluations a step fewer. With `partials`, each end's and each meeting's partials by the variables (section 6.5): `device` 'cpu' each arc's nodes on its thread, 'cpu-batch' each dynamics' nodes in one batch on the host's threads, 'gpu' on the device (a build with CUDA, lunorbit.cuda). What the universe's files are read into is kept by the universe for the next call (spec 0042 section 4.2).
        """

    @property
    def universe(self, /) -> lunorbit._lunorbit.universe.Universe: ...

    @property
    def trajectory(self) -> lunorbit._lunorbit.trajectory.Trajectory: ...

    @property
    def scenario(self) -> Scenario: ...

    @property
    def variables(self) -> list[lunorbit._lunorbit.trajectory.Variable]: ...

    @property
    def stop(self) -> str: ...

    @property
    def converged(self) -> bool: ...

    @property
    def met(self) -> bool: ...

    @property
    def iterations(self) -> int: ...

    @property
    def evaluations(self) -> int: ...

    @property
    def history(self) -> list[SqpIteration]: ...

    @property
    def objective(self) -> float | None: ...

    @property
    def rows(self) -> list[SolvedRow]: ...

    @property
    def jacobian(self) -> Annotated[NDArray[numpy.float64], dict(shape=(None, None), order='F')]:
        """
        The rows' partials by the variables at the answer (spec 0032 section 11.5): a row each of `rows`, a column each of `variables`, in their internal units.
        """

    @property
    def place_rounds(self) -> int: ...

    @property
    def excursion(self) -> PlaceExcursion | None: ...

    def row(self, name: str) -> SolvedRow:
        """The row of that name."""

    def variable(self, path: str) -> lunorbit._lunorbit.trajectory.Variable:
        """The variable at that path."""

    def __repr__(self) -> str: ...

class Scenario:
    """
    A scenario: a universe, a trajectory and an optional problem (spec 0032 section 7.7). The universe and the trajectory are members (a change through them changes the scenario); the problem is a copy, assigned back to change it. A scenario read keeps the texts it was read from, so that write writes a value unchanged as read and a changed one in its units as read.
    """

    def __init__(self, universe: lunorbit._lunorbit.universe.Universe, trajectory: lunorbit._lunorbit.trajectory.Trajectory, problem: Problem | None = ...) -> None: ...

    @staticmethod
    def load(path: str | os.PathLike) -> Scenario:
        """
        The scenario of a file, its parts' paths relative to its directory, every error collected and each located in its own file (lunorbit.Error, one a line).
        """

    @staticmethod
    def read(text: str, *, file: str = ...) -> Scenario:
        """
        A scenario from YAML text, its parts read in order, every error collected; `file` names the scenario, and its directory is where the parts' paths start.
        """

    def write(self) -> str:
        """
        Its document with the three parts in place, which read reads back to the same descriptions.
        """

    def save(self, path: str | os.PathLike) -> None:
        """Its document written to a file (see write)."""

    @staticmethod
    def schema() -> str:
        """The JSON Schema of scenario documents."""

    @property
    def universe(self, /) -> lunorbit._lunorbit.universe.Universe: ...

    @universe.setter
    def universe(self, arg: lunorbit._lunorbit.universe.Universe, /) -> None: ...

    @property
    def trajectory(self) -> lunorbit._lunorbit.trajectory.Trajectory: ...

    @trajectory.setter
    def trajectory(self, arg: lunorbit._lunorbit.trajectory.Trajectory, /) -> None: ...

    @property
    def problem(self) -> Problem | None: ...

    @problem.setter
    def problem(self, arg: Problem | None, /) -> None: ...

    def variables(self) -> list[lunorbit._lunorbit.trajectory.Variable]:
        """
        Its free values in the document's order: path, value, bounds and scale, before anything runs.
        """

    def solve(self, *, rtol: float = ..., atol: float = ..., event_tolerance: float = ..., event_search: float = ..., threads: int = ..., nodes: int = ..., device: str = ..., progress: Callable | None = ..., linear: Sequence[LinearRow] = ...) -> Solution:
        """
        The scenario solved, as lunorbit.solve solves its three parts; the answer's scenario keeps the texts this one was read from. The problem solved (spec 0032 section 7.7): the trajectory's free values the unknowns, the rows and the objective from flights with their partials, LUNOPT's sparse SQP on quasi-Newton updates, rounds of places where a constraint over an arc leaves its range. The flights as a trajectory's fly (`rtol`, `atol`, `event_tolerance`, `event_search`, `threads`, `nodes`, `device`); `progress`, where given, is called with each SqpIteration as it ends; `linear`, LinearRows on the unknowns held beside the problem's rows (section 11.5: a driver's, such as pseudo-arclength continuation's step). What the universe's files are read into is the universe's to keep, and the answer's universe shares it. Without the GIL.
        """

    def copy(self) -> Scenario: ...

    def __copy__(self) -> Scenario: ...

    def __deepcopy__(self, memo: object) -> Scenario: ...

    def __getstate__(self) -> tuple: ...

    def __setstate__(self, arg: tuple, /) -> None: ...

    def __repr__(self) -> str: ...

    def fly(self, *, rtol: float = ..., atol: float = ..., event_tolerance: float = ..., event_search: float = ..., threads: int = ..., partials: bool = ..., nodes: int = ..., device: str = ..., dense: bool = ...) -> lunorbit._lunorbit.trajectory.Flight:
        """
        Its trajectory flown in its universe, its problem left aside: its Flight. Each arc is flown in its direction in its dynamics, with its law's thrust over the mass, for its duration or until its event (spec 0032 section 6.4); the chains on `threads` threads (0: the hardware's), the same bits for any number. `dense` (the default): the flight holds its steps and answers at any epoch within it (state, mass, value, crossings); without, its arcs' ends alone, three evaluations a step fewer. With `partials`, each end's and each meeting's partials by the variables (section 6.5): `device` 'cpu' each arc's nodes on its thread, 'cpu-batch' each dynamics' nodes in one batch on the host's threads, 'gpu' on the device (a build with CUDA, lunorbit.cuda). What the universe's files are read into is kept by the universe for the next call (spec 0042 section 4.2).
        """

def solve(universe: lunorbit._lunorbit.universe.Universe, trajectory: lunorbit._lunorbit.trajectory.Trajectory, problem: Problem | None = ..., *, rtol: float = ..., atol: float = ..., event_tolerance: float = ..., event_search: float = ..., threads: int = ..., nodes: int = ..., device: str = ..., progress: Callable | None = ..., linear: Sequence[LinearRow] = ...) -> Solution:
    """
    The problem solved (spec 0032 section 7.7): the trajectory's free values the unknowns, the rows and the objective from flights with their partials, LUNOPT's sparse SQP on quasi-Newton updates, rounds of places where a constraint over an arc leaves its range. The flights as a trajectory's fly (`rtol`, `atol`, `event_tolerance`, `event_search`, `threads`, `nodes`, `device`); `progress`, where given, is called with each SqpIteration as it ends; `linear`, LinearRows on the unknowns held beside the problem's rows (section 11.5: a driver's, such as pseudo-arclength continuation's step). What the universe's files are read into is the universe's to keep, and the answer's universe shares it. Without the GIL. Without a problem, the trajectory's meetings alone.
    """
