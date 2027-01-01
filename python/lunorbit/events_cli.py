# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The command line of the wheel for orbit events (spec 0024): one events file.

    lunorbit-events EVENTS.yaml [--directory DIR]

Runs the events description, writes its products (the events document, the ground track's table if asked, and for an
orbit predicted from a run its OEM) into the products' directory (the file's `products.directory`, or DIR), prints one
line and exits 0. A failed run prints its error, leaves the error document `error.json` in the products' directory and
exits with a status that says where it stopped: 2 at the description, the model or the orbit (an input), 3 at the
prediction or the events, 4 at the products. Status 1 is an error outside a run.
"""

import argparse
import sys

from . import Error, __version__
from ._lunorbit._products import _run_events_reporting

EXIT_STATUS = {
    "description": 2,
    "model": 2,
    "orbit": 2,
    "prediction": 3,
    "events": 3,
    "products": 4,
}


def main(argv=None):
    parser = argparse.ArgumentParser(prog="lunorbit-events", description=__doc__.split("\n\n")[1])
    parser.add_argument("events", help="the events file (YAML, schema/events.schema.json)")
    parser.add_argument("--directory", help="the products' directory, instead of the events file's")
    parser.add_argument("--version", action="version", version=f"lunorbit {__version__}")
    args = parser.parse_args(argv)
    try:
        result = _run_events_reporting(args.events, args.directory)
    except Error as e:
        print(f"lunorbit-events: {e}", file=sys.stderr)
        return 1
    if "stage" in result:
        print(f"lunorbit-events: {result['text']}", file=sys.stderr)
        return EXIT_STATUS.get(result["stage"], 1)
    d = result["document"]
    name = d.get("name") or args.events
    orbit = d["orbit"]
    print(
        f"{name}: {len(d['eclipses'])} eclipses, {len(d['nodes'])} node crossings, {len(d['orbits'])} orbits, "
        f"{d['ground_points']} ground points; orbit {orbit['start'][:16]} to {orbit['end'][:16]} "
        f"({orbit['source']}); products in {result['directory']}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
