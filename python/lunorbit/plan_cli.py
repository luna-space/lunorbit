# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The command line of the wheel for manoeuvre plans (spec 0021): one plan from its file.

    lunorbit-plan PLAN.yaml [--directory DIR]

Runs the plan description, writes its products (the plan document and, if asked, the OEM of the orbit with the burns)
into the products' directory (the plan file's `products.directory`, or DIR), prints one line and exits 0. A failed
plan prints its error, leaves the error document `error.json` in the products' directory and exits with a status that
says where it stopped: 2 at the description, the model or the start (an input), 3 at the plan or the prediction, 4 at
the products. Status 1 is an error outside a plan.
"""

import argparse
import sys

from . import Error, __version__
from ._lunorbit._plan import _run_reporting

EXIT_STATUS = {
    "description": 2,
    "model": 2,
    "start": 2,
    "plan": 3,
    "prediction": 3,
    "products": 4,
}


def main(argv=None):
    parser = argparse.ArgumentParser(prog="lunorbit-plan", description=__doc__.split("\n\n")[1])
    parser.add_argument("plan", help="the plan file (YAML, schema/plan.schema.json)")
    parser.add_argument("--directory", help="the products' directory, instead of the plan file's")
    parser.add_argument("--version", action="version", version=f"lunorbit {__version__}")
    args = parser.parse_args(argv)
    try:
        result = _run_reporting(args.plan, args.directory)
    except Error as e:
        print(f"lunorbit-plan: {e}", file=sys.stderr)
        return 1
    if "stage" in result:
        print(f"lunorbit-plan: {result['text']}", file=sys.stderr)
        return EXIT_STATUS.get(result["stage"], 1)
    d = result["document"]
    burns = ", ".join(_burn_text(b) for b in d["burns"])
    targets = ", ".join(
        f"{t['name']} {'met' if t['met'] else 'NOT met'} (sigma {t['sigma']:.3g})" for t in d["targets"]
    )
    name = d.get("name") or args.plan
    optimised = ""
    if "optimisation" in d:
        o = d["optimisation"]
        optimised = (
            f"; sum |dv| {o['total_delta_v'] * 1e5:.3f} cm/s optimised by {o['solver']} "
            f"(least norm {o['least_norm'] * 1e5:.3f} cm/s)"
        )
    print(f"{name}: {burns}{optimised}; {targets}; products in {result['directory']}")
    return 0


def _burn_text(b):
    """A burn in the summary line: dv_T where it is along-track only, its three RTN components otherwise."""
    if b.get("radial", 0.0) == 0.0 and b.get("cross_track", 0.0) == 0.0:
        return f"{b['epoch'][:19]} dv_T {b.get('along_track', 0.0) * 1e5:.3f} cm/s"
    components = " ".join(f"{b.get(k, 0.0) * 1e5:+.3f}" for k in ("radial", "along_track", "cross_track"))
    return f"{b['epoch'][:19]} dv RTN {components} cm/s"


if __name__ == "__main__":
    sys.exit(main())
