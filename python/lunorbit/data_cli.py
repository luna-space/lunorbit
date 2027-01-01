# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The command line of the wheel for the public data files (spec 0042 section 4.7).

    lunorbit-data list
    lunorbit-data fetch DIRECTORY [--set NAME]... [--file NAME]...

`list` prints the catalogue: each file's name, its sets, what it is and whose. `fetch` puts the files of the sets and
the named files into DIRECTORY, from their publishers (the set `earth` where neither a set nor a file is named); a
file already there with its checksum is left. Exits 0, or 1 with the error where a file could not be fetched or a name
is not the catalogue's.
"""

import argparse
import sys

from . import Error, __version__, data


def main(argv=None):
    parser = argparse.ArgumentParser(prog="lunorbit-data", description=__doc__.split("\n\n")[2])
    parser.add_argument("--version", action="version", version=f"lunorbit {__version__}")
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("list", help="the catalogue")
    fetch = commands.add_parser("fetch", help="the files put into a directory")
    fetch.add_argument("directory", help="where the files go (made if it is not there)")
    fetch.add_argument("--set", dest="sets", action="append", metavar="NAME", help=f"one of {', '.join(data.SETS)}")
    fetch.add_argument("--file", dest="names", action="append", metavar="NAME", help="a file of the catalogue")
    args = parser.parse_args(argv)
    if args.command == "list":
        for file in data.FILES:
            print(f"{file.name}  [{', '.join(file.sets)}]  {file.about}")
        return 0
    sets = args.sets if args.sets is not None else ([] if args.names else ["earth"])

    def say(file, state):
        if state != "fetching":
            print(f"{file.name}: {state}", flush=True)

    try:
        paths = data.fetch(args.directory, sets, names=args.names or (), progress=say)
    except (Error, ValueError) as e:
        print(f"lunorbit-data: {e}", file=sys.stderr)
        return 1
    print(f"{len(paths)} files in {args.directory}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
