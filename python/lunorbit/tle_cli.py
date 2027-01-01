# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The command line of the wheel for TLEs and OMMs (spec 0023): SGP4's elements fitted to an ephemeris.

    lunorbit-tle TLE.yaml [--directory DIR]

Runs the description, writes its products (the TLE, the OMM and the document with the fit's errors) into the
products' directory (the file's `products.directory`, or DIR), prints the TLE and one line, and exits 0. A failed run
prints its error, leaves the error document `error.json` in the products' directory and exits with a status that says
where it stopped: 2 at the description or the orbit (an input), 3 at the fit, 4 at the products. Status 1 is an error
outside a run.
"""

import argparse
import sys

from . import Error, __version__
from ._lunorbit._products import _run_tle_reporting

EXIT_STATUS = {
    "description": 2,
    "orbit": 2,
    "fit": 3,
    "products": 4,
}


def main(argv=None):
    parser = argparse.ArgumentParser(prog="lunorbit-tle", description=__doc__.split("\n\n")[1])
    parser.add_argument("description", help="the TLE description (YAML, schema/tle.schema.json)")
    parser.add_argument("--directory", help="the products' directory, instead of the description's")
    parser.add_argument("--version", action="version", version=f"lunorbit {__version__}")
    args = parser.parse_args(argv)
    try:
        result = _run_tle_reporting(args.description, args.directory)
    except Error as e:
        print(f"lunorbit-tle: {e}", file=sys.stderr)
        return 1
    if "stage" in result:
        print(f"lunorbit-tle: {result['text']}", file=sys.stderr)
        return EXIT_STATUS.get(result["stage"], 1)
    d = result["document"]
    print("\n".join(d["tle"]))
    fit = d["fit"]
    print(
        f"fitted over {fit['start'][:16]} to {fit['end'][:16]}: RMS {fit['rounded']['rms'] * 1e3:.1f} m, largest "
        f"{fit['rounded']['largest'] * 1e3:.1f} m (as the TLE rounds the elements); products in {result['directory']}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
