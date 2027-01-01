# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The command line of the wheel (spec 0018): one OD run from its file.

    lunorbit-od RUN.yaml [--directory DIR]

Runs the description, writes its products (the result document, the residuals table, the OEM) into the products'
directory (the run file's `products.directory`, or DIR), prints one line and exits 0. A failed run prints its error,
leaves the error document `error.json` in the products' directory and exits with a status that says where it stopped
(spec 0018, "Failures"): 2 at the description, the model, the fixes or the previous run (an input), 3 at the estimation
or the prediction, 4 at the products. Status 1 is an error outside a run.
"""

import argparse
import sys

from . import Error, __version__
from ._lunorbit._od import _run_reporting

EXIT_STATUS = {
    "description": 2,
    "model": 2,
    "fixes": 2,
    "previous": 2,
    "estimation": 3,
    "prediction": 3,
    "products": 4,
}


def main(argv=None):
    parser = argparse.ArgumentParser(prog="lunorbit-od", description=__doc__.split("\n\n")[1])
    parser.add_argument("run", help="the run file (YAML, schema/run.schema.json)")
    parser.add_argument("--directory", help="the products' directory, instead of the run file's")
    parser.add_argument("--version", action="version", version=f"lunorbit {__version__}")
    args = parser.parse_args(argv)
    try:
        result = _run_reporting(args.run, args.directory)
    except Error as e:
        print(f"lunorbit-od: {e}", file=sys.stderr)
        return 1
    if isinstance(result, dict):
        print(f"lunorbit-od: {result['text']}", file=sys.stderr)
        return EXIT_STATUS.get(result["stage"], 1)
    d = result.document
    parameters = ", ".join(f"{p['name']} {p['values'][0]:.4g}" + (f" .. {p['values'][-1]:.4g}" if len(p["values"]) > 1 else "")
                           for p in d["estimate"].get("parameters", []))
    name = d.get("name") or args.run
    print(f"{name}: {d['statistics']['iterations']} iterations, {d['fixes']['used']} of {d['fixes']['count']} fixes used, "
          f"rms {d['statistics']['rms']:.3f}; {parameters}; products in {result.directory}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
