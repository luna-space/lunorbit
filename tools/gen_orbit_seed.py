#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The seed of JPL's Earth-Moon periodic orbits (spec 0033 increment 33.6): a few members of each family, chosen to
span it, written as package data for `lunorbit.three_body.catalogue` and `seed`.

JPL's Three-Body Periodic Orbits API (https://ssd-api.jpl.nasa.gov/doc/periodic_orbits.html) gives each family of the
Earth-Moon CR3BP as nondimensional states on the x-z plane (most families) with C, the period and the stability index,
sorted by C. 42 families hold 272 000 members (59 MB of JSON); the seed keeps `MEMBERS` of each, chosen by
farthest-point sampling in the family's (C, T, x, z) scaled to their ranges, so that a fold in C (the L2 halos' at
the NRHOs) has members on both of its sides; the first and the last in C are always kept. The values are the API's
text, unchanged.

The responses are kept in the directory given (a directory of its own; a response already there is not fetched
again), the seed written to python/lunorbit/data/jpl_earth_moon.csv. The API asks an automated client to say who
it is: the requests carry this tool's name and the contact given, an address at which JPL reaches whoever runs it.
One request at a time, a second apart.

    mkdir -p ~/jpl-orbits && python3 -I tools/gen_orbit_seed.py ~/jpl-orbits python/lunorbit/data/jpl_earth_moon.csv \
        CONTACT

The data is credited as JPL's Solar System Dynamics group asks (THIRD_PARTY_NOTICES.md; the seed's first line).
"""

import datetime
import json
import os
import sys
import time
import urllib.request

import numpy as np

API = "https://ssd-api.jpl.nasa.gov/periodic_orbits.api"
AGENT = "lunorbit-gen-orbit-seed/1"
MEMBERS = 64
SYSTEM_KEYS = ("mass_ratio", "lunit", "tunit", "radius_secondary")
# (family, libration point, branch): the API's names.
FAMILIES = (
    [("lyapunov", p, "") for p in (1, 2, 3)]
    + [("halo", p, b) for p in (1, 2, 3) for b in ("N", "S")]
    + [("vertical", p, "") for p in (1, 2, 3, 4, 5)]
    + [("axial", p, "") for p in (1, 2, 3, 4, 5)]
    + [("longp", p, "") for p in (4, 5)]
    + [("short", p, "") for p in (4, 5)]
    + [("butterfly", 0, b) for b in ("N", "S")]
    + [("dragonfly", 0, b) for b in ("N", "S")]
    + [("dro", 0, ""), ("dpo", 0, "")]
    + [("lpo", 0, b) for b in ("E", "W")]
    + [("resonant", 0, b) for b in ("11", "12", "13", "14", "21", "23", "31", "32", "34", "41", "43")]
)
FIELDS = ["x", "y", "z", "vx", "vy", "vz", "jacobi", "period", "stability"]


def response(directory, family, point, branch, contact):
    name = family + (f"_L{point}" if point else "") + (f"_{branch}" if branch else "") + ".json"
    path = os.path.join(directory, name)
    if not os.path.exists(path):
        query = f"sys=earth-moon&family={family}" + (f"&libr={point}" if point else "") + (
            f"&branch={branch}" if branch else "")
        request = urllib.request.Request(f"{API}?{query}", headers={"User-Agent": f"{AGENT} ({contact})"})
        with urllib.request.urlopen(request, timeout=120) as r:
            data = r.read()
        with open(path, "wb") as f:
            f.write(data)
        time.sleep(1.0)
    with open(path) as f:
        return json.load(f)


def spread(values, count):
    """Farthest-point sampling: `count` rows of `values` (scaled to [0, 1] per column), the first and the last
    included, each next one the farthest from those taken; their indices in order."""
    n = len(values)
    if n <= count:
        return list(range(n))
    span = values.max(axis=0) - values.min(axis=0)
    span[span == 0.0] = 1.0
    v = (values - values.min(axis=0)) / span
    taken = [0, n - 1]
    distance = np.minimum(np.linalg.norm(v - v[0], axis=1), np.linalg.norm(v - v[-1], axis=1))
    while len(taken) < count:
        k = int(np.argmax(distance))
        taken.append(k)
        distance = np.minimum(distance, np.linalg.norm(v - v[k], axis=1))
    return sorted(taken)


def main():
    if len(sys.argv) != 4 or not sys.argv[3].strip():
        sys.exit(__doc__)
    directory, out, contact = sys.argv[1], sys.argv[2], sys.argv[3].strip()
    system = None
    rows, counts = [], []
    for family, point, branch in FAMILIES:
        d = response(directory, family, point, branch, contact)
        if d.get("fields") != FIELDS:
            raise SystemExit(f"{family} {point} {branch}: fields {d.get('fields')}")
        s = {k: str(d["system"][k]) for k in SYSTEM_KEYS}
        if system is None:
            system = s
        elif s != system:
            raise SystemExit(f"{family} {point} {branch}: the system differs: {s} against {system}")
        data = d["data"]
        a = np.array([[float(v) for v in r] for r in data])
        if np.any(np.diff(a[:, 6]) < 0.0):
            raise SystemExit(f"{family} {point} {branch}: not sorted by C")
        keep = spread(a[:, [6, 7, 0, 2]], MEMBERS)
        counts.append((family, point, branch, len(data), len(keep)))
        for k in keep:
            rows.append([family, str(point), branch, str(k)] + [str(v).strip() for v in data[k]])
    version = d["signature"]["version"]
    lines = [
        f"# JPL's Three-Body Periodic Orbits, Earth-Moon: a seed of each family ({API}, version {version}, "
        f"retrieved {datetime.date.today().isoformat()}; NASA/JPL Solar System Dynamics).\n",
        "# Nondimensional: lengths in lunit, times in tunit, the CR3BP's turning axes with the barycentre at the origin;\n",
        f"# at most {MEMBERS} members a family, spread over its C, period, x and z; `index` is the member's place in the "
        "family's\n",
        "# full list sorted by C; the values are the API's text. Written by tools/gen_orbit_seed.py (spec 0033).\n",
    ]
    lines += [f"# {k}: {system[k]}\n" for k in SYSTEM_KEYS]
    lines += [f"# family: {f} {p} {b or '-'} {n} {m}\n" for f, p, b, n, m in counts]
    lines.append(",".join(["family", "point", "branch", "index"] + FIELDS) + "\n")
    lines += [",".join(r) + "\n" for r in rows]
    with open(out, "w") as f:
        f.writelines(lines)
    print(f"wrote {out}: {len(rows)} members of {len(counts)} families "
          f"({sum(c[3] for c in counts)} in the catalogue)", file=sys.stderr)


if __name__ == "__main__":
    main()
