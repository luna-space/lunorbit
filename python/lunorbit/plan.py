# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The manoeuvre planner: burns against targets on an orbit, run from a plan file (spec 0042 section 4.5, part 3).

A plan file (spec 0021) names an orbit (a state, or a run's result), targets (the mean semi-major axis, the
eccentricity vector, the inclination, the node, a phase, a ground track) and a strategy that places the burns; the
run solves the burns, impulsive or finite, optionally for the least delta v, and writes the plan document with their
uncertainty and the orbit with them as an OEM:

    from lunorbit import plan

    document = plan.run( "plan.yaml", directory="out" )     # what lunorbit-plan does; a dictionary
    for burn in document[ "burns" ]:
        burn[ "epoch" ], burn[ "radial" ], burn[ "along_track" ], burn[ "cross_track" ]
    document[ "total_delta_v" ]

    plan.read_result( "out/plan.json" )                     # a plan document read back, validated
    plan.schema(), plan.result_schema()                     # the JSON Schemas of the file and of the document

A failed run raises `lunorbit.Error` and leaves `error.json` in the products' directory. A plan file names a model
file, as the command line reads it.
"""

from ._lunorbit._plan import read_result, result_schema, run, schema

__all__ = ["read_result", "result_schema", "run", "schema"]
