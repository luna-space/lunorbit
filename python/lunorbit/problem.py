# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Problems: what a trajectory is to reach, its solve, and the tools on a solve (spec 0042 section 4.5).

A problem is the third document, beside a universe and a trajectory: constraints at the trajectory's points, an
objective, how the arcs meet where they are flown from both sides, the solver's settings. The solve finds the
trajectory's free values (those written with a `~`, with bounds or with a scale):

    import lunorbit as lo
    from lunorbit import problem

    universe = lo.Universe.load( "universe.yaml" )
    trajectory = lo.Trajectory.load( "trajectory.yaml", universe )
    target = lo.Problem(
        name="raise",
        constraints=[ problem.Constraint.from_line( "apogee", "Earth.apogee_radius = 42164 km @ coast.end" ) ],
    )
    solution = lo.solve( universe, trajectory, target )
    solution.met, solution.row( "constraints.apogee" ).value
    flight = solution.trajectory.fly( solution.universe )

`Problem.load( path, universe, trajectory )` reads one from its file, `problem.write()` and `.save( path )` write it,
`problem.check( universe, trajectory )` says what is wrong with it against them. A `Scenario` binds the three in one
document: `Scenario.load( "scenario.yaml" ).solve()`.

A universe's object keeps what its files are read into, and the universes made from it share that (its copies, the
answer's): many solves and flights in one universe read its files once.

The tools on a solve: `ScenarioDraft` (a first guess as two commented documents, to review or to solve; `readable`,
`annotated`), `scan` and `follow` (a guess solved at many values, the window around an answer), `finite_burns` (a
trajectory's impulses made arcs of their thrusters). The solver's report is here too (`SqpIteration`, `sqp_heading`,
`SqpDiagnosis`).
"""

from __future__ import annotations

from ._burns import Burn, FiniteBurnDraft, finite_burns
from ._drafts import ScenarioDraft, annotated, readable
from ._lunorbit._problem import (
    ArcPoint,
    Constraint,
    ConstraintList,
    LinearRow,
    LinearTerm,
    Matching,
    MatchingList,
    Objective,
    PlaceExcursion,
    Problem,
    Scenario,
    Solution,
    SolvedRow,
    Solver,
    SqpConstraintFamily,
    SqpConstraintReport,
    SqpDiagnosis,
    SqpIteration,
    SqpUnknownFamily,
    SqpUnknownReport,
    solve,
    sqp_heading,
)
from ._scans import Scan, ScanPoint, ScanWindow, follow, scan

__all__ = [
    "ArcPoint",
    "Burn",
    "Constraint",
    "ConstraintList",
    "FiniteBurnDraft",
    "LinearRow",
    "LinearTerm",
    "Matching",
    "MatchingList",
    "Objective",
    "PlaceExcursion",
    "Problem",
    "Scan",
    "ScanPoint",
    "ScanWindow",
    "Scenario",
    "ScenarioDraft",
    "Solution",
    "SolvedRow",
    "Solver",
    "SqpConstraintFamily",
    "SqpConstraintReport",
    "SqpDiagnosis",
    "SqpIteration",
    "SqpUnknownFamily",
    "SqpUnknownReport",
    "annotated",
    "finite_burns",
    "follow",
    "readable",
    "scan",
    "solve",
    "sqp_heading",
]
