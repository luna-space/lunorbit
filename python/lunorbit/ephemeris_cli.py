# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The command line of the wheel for an ephemeris converted and a state as an OPM (spec 0025): one file.

    lunorbit-ephemeris EPHEMERIS.yaml [--directory DIR]

Runs the description, writes its products (the document, the ephemeris written again if asked: another frame, step or
window, with or without its covariances; a state at an epoch as a CCSDS OPM if asked) into the products' directory
(the file's `products.directory`, or DIR), prints one line and exits 0. A failed run prints its error, leaves the
error document `error.json` in the products' directory and exits with a status that says where it stopped: 2 at the
description or the orbit (an input), 3 at the conversion, 4 at the products. Status 1 is an error outside a run.
"""

import argparse
import sys

from . import Error, __version__
from ._lunorbit._products import _run_ephemeris_reporting

EXIT_STATUS = {
    "description": 2,
    "orbit": 2,
    "conversion": 3,
    "products": 4,
}


def main(argv=None):
    parser = argparse.ArgumentParser(prog="lunorbit-ephemeris", description=__doc__.split("\n\n")[1])
    parser.add_argument("ephemeris", help="the description (YAML, schema/ephemeris.schema.json)")
    parser.add_argument("--directory", help="the products' directory, instead of the description's")
    parser.add_argument("--version", action="version", version=f"lunorbit {__version__}")
    args = parser.parse_args(argv)
    try:
        result = _run_ephemeris_reporting(args.ephemeris, args.directory)
    except Error as e:
        print(f"lunorbit-ephemeris: {e}", file=sys.stderr)
        return 1
    if "stage" in result:
        print(f"lunorbit-ephemeris: {result['text']}", file=sys.stderr)
        return EXIT_STATUS.get(result["stage"], 1)
    d = result["document"]
    parts = []
    if d.get("oem"):
        oem = d["oem"]
        parts.append(
            f"an ephemeris in {oem['frame']} of {oem['states']} states and {oem['covariances']} covariances, "
            f"{oem['start'][:16]} to {oem['end'][:16]}"
        )
    if d.get("opm"):
        opm = d["opm"]
        extras = [name for name in ("elements", "covariance") if opm[name]]
        with_extras = f" with {' and '.join(extras)}" if extras else ""
        parts.append(f"an OPM at {opm['epoch'][:19]} in {opm['frame']}{with_extras}")
    print(f"{d.get('name') or args.ephemeris}: {'; '.join(parts)}; products in {result['directory']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
