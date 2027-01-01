# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The program behind docs/guide/planning.md: impulsive burns planned from a file, so that an orbit's mean elements
reach their targets. A low orbit raised by two burns half a revolution apart, what the plan says of them, and the same
orbit's plane turned by one burn and by two, the second pair optimised. Run by ctest when the Python bindings are built:

    PYTHONPATH=build/gate/python python examples/planning.py examples/leo_plan.yaml            # writes into ./plan_out
    PYTHONPATH=build/gate/python python examples/planning.py examples/leo_plan.yaml --out DIR
"""

import argparse
import math
import pathlib

arguments = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
arguments.add_argument("file", type=pathlib.Path, help="the plan's file, examples/leo_plan.yaml")
arguments.add_argument("--out", type=pathlib.Path, default=pathlib.Path("plan_out"), help="where the plans go")
options = arguments.parse_args()
file, out = options.file, options.out

# [run]
# The plan of the file, its products in a directory of our own; what it gives is the plan document, as written to
# plan.json there.
from lunorbit import plan

raised = plan.run(file, directory=out / "raise")
for burn in raised["burns"]:
    print(burn["epoch"][:19], f"{1e3 * burn['along_track']:.3f} m/s along the track")
for target in raised["targets"]:
    print(f"{target['name']}: {target['before']:.3f} -> {target['after']:.3f} km, wanted {target['wanted']:.3f},")
    print(f"  known to {1e3 * target['sigma']:.1f} m (1 sigma)")
# [run]

assert len(raised["burns"]) == 2 and all(t["met"] for t in raised["targets"])
# A raise by 2 km at a mean motion n costs n da / 2, in two equal halves within the drag and J2.
a = raised["targets"][0]["before"]
n = math.sqrt(398600.4415 / a**3)
assert abs(raised["total_delta_v"] - n * 2.0 / 2) < 1e-5
assert abs(raised["burns"][0]["along_track"] - raised["burns"][1]["along_track"]) < 1e-5

# [turn]
# The same start, another strategy and another target: the plane turned by 0.01 deg by a burn across the track at the
# node. Then the burns listed, their directions free and their sum as small as it can be.
text = file.read_text().replace("model: leo_drag.yaml", f"model: {(file.parent / 'leo_drag.yaml').resolve()}")
pair, height = "strategy: along_track_pair", "  semi_major_axis:\n    delta: 2 km"
turn = "  inclination:\n    delta: 0.01 deg"
both = "strategy: burns\nburns:\n  - place: ascending_node\n  - place: half_revolution_later\noptimise: true"

(out / "turn.yaml").write_text(text.replace(pair, "strategy: cross_track").replace(height, turn))
turned = plan.run(out / "turn.yaml", directory=out / "turn")
print(f"the plane alone: {1e3 * turned['total_delta_v']:.3f} m/s")

(out / "both.yaml").write_text(text.replace(pair, both).replace(height, f"{height}\n{turn}"))
best = plan.run(out / "both.yaml", directory=out / "both")
print(f"the plane and the height: {1e3 * best['total_delta_v']:.3f} m/s in {len(best['burns'])} burns")
# [turn]

speed = n * a
assert all(t["met"] for t in turned["targets"] + best["targets"])
assert abs(turned["total_delta_v"] - speed * math.radians(0.01)) < 1e-5
assert best["total_delta_v"] < turned["total_delta_v"] + raised["total_delta_v"]
