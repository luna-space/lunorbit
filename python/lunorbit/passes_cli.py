# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The command line of the wheel for ground station passes (spec 0022): one passes file.

    lunorbit-passes PASSES.yaml [--directory DIR]

Runs the passes description, writes its products (the passes document, the pointing table if asked, and for an orbit
predicted from a run its OEM) into the products' directory (the file's `products.directory`, or DIR), prints one line
and exits 0. A failed run prints its error, leaves the error document `error.json` in the products' directory and exits
with a status that says where it stopped: 2 at the description, the model or the orbit (an input), 3 at the prediction
or the passes, 4 at the products. Status 1 is an error outside a run.
"""

import argparse
import sys

from . import Error, __version__
from ._lunorbit._products import _run_passes_reporting

EXIT_STATUS = {
    "description": 2,
    "model": 2,
    "orbit": 2,
    "prediction": 3,
    "passes": 3,
    "products": 4,
}


def main(argv=None):
    parser = argparse.ArgumentParser(prog="lunorbit-passes", description=__doc__.split("\n\n")[1])
    parser.add_argument("passes", help="the passes file (YAML, schema/passes.schema.json)")
    parser.add_argument("--directory", help="the products' directory, instead of the passes file's")
    parser.add_argument("--version", action="version", version=f"lunorbit {__version__}")
    args = parser.parse_args(argv)
    try:
        result = _run_passes_reporting(args.passes, args.directory)
    except Error as e:
        print(f"lunorbit-passes: {e}", file=sys.stderr)
        return 1
    if "stage" in result:
        print(f"lunorbit-passes: {result['text']}", file=sys.stderr)
        return EXIT_STATUS.get(result["stage"], 1)
    d = result["document"]
    stations = ", ".join(f"{s['name']} {len(s['passes'])}" for s in d["stations"])
    name = d.get("name") or args.passes
    orbit = d["orbit"]
    print(
        f"{name}: passes {stations}; orbit {orbit['start'][:16]} to {orbit['end'][:16]} ({orbit['source']}); "
        f"products in {result['directory']}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
