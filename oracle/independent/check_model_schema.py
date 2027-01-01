#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Validates model files against schema/model.schema.json with an independent validator (spec 0007 test 11).

Python jsonschema (draft 2020-12) and ruamel.yaml (YAML 1.2), not lunorbit's reader: the example files must be
valid, and documents with the errors of spec 0007 test 10 that a schema can express must be rejected.
Run by tools/check.sh:

    .venv-oracle/bin/python oracle/independent/check_model_schema.py [more model files that must be valid]
"""

import io
import json
import pathlib
import sys

import jsonschema
from ruamel.yaml import YAML

ROOT = pathlib.Path(__file__).resolve().parents[2]
EXAMPLES = ("earth_orbit.yaml", "leo_drag.yaml", "leo_srp.yaml", "leo_empirical.yaml")
VALID = [ROOT / "examples" / name for name in EXAMPLES]
VALID += [ROOT / "src" / "lunorbit-dynamics" / "tests" / "data" / "slice_model.yaml"]

BASE = """schema_version: 1
ephemerides:
  - de432s.bsp
bodies:
  - name: Earth
    naif_id: 399
    gm: 398600.4415 km^3/s^2
    radius: 6378.1363 km
    j2: 1.0826359e-3
  - name: Moon
    naif_id: 301
    gm: 4902.800066 km^3/s^2
dynamics:
  center: Earth
  span:
    start: 2026-01-01T00:00:00 TDB
    end: 2026-01-02T00:00:00 TDB
  forces:
    - type: point_mass
      body: Earth
    - type: third_body
      body: Moon
"""

# (what, replace this, with this): each must make the document invalid.
INVALID = [
    ("unknown key", "    j2: 1.0826359e-3\n", "    j2: 1.0826359e-3\n    mass: 1 kg\n"),
    ("duplicate key", "    naif_id: 301\n", "    naif_id: 301\n    naif_id: 302\n"),
    ("missing required key", "    gm: 4902.800066 km^3/s^2\n", ""),
    ("wrong node kind", "    - type: point_mass\n      body: Earth\n    - type: third_body\n      body: Moon\n",
     "    type: point_mass\n"),
    ("bad integer", "naif_id: 301", "naif_id: 3x01"),
    ("missing unit", "gm: 4902.800066 km^3/s^2", "gm: 4902.800066"),
    ("epoch in another scale", "start: 2026-01-01T00:00:00 TDB", "start: 2026-01-01T00:00:00 UTC"),
    ("unknown force type", "type: third_body", "type: thirdbody"),
    ("field of another force type", "      body: Earth\n", "      body: Earth\n      indirect_oblateness: true\n"),
    ("schema version", "schema_version: 1", "schema_version: 2"),
    ("no schema version", "schema_version: 1\n", ""),
    ("text that reads as a number", "name: Moon", "name: 12"),
]


def load(text: str):
    return YAML(typ="safe", pure=True).load(io.StringIO(text))


def main() -> int:
    schema = json.loads((ROOT / "schema" / "model.schema.json").read_text())
    jsonschema.Draft202012Validator.check_schema(schema)
    validator = jsonschema.Draft202012Validator(schema)
    failures = 0
    valid = VALID + [pathlib.Path(name).absolute() for name in sys.argv[1:]]
    for path in valid:
        errors = list(validator.iter_errors(load(path.read_text())))
        for e in errors:
            print(f"{path}: {e.message} at {list(e.absolute_path)}")
        failures += len(errors)
    if list(validator.iter_errors(load(BASE))):
        print("the base document is invalid")
        failures += 1
    for what, old, new in INVALID:
        assert BASE.count(old) == 1, what
        try:
            rejected = bool(list(validator.iter_errors(load(BASE.replace(old, new)))))
        except Exception:  # noqa: BLE001 - the YAML reader rejects it (duplicate key)
            rejected = True
        if not rejected:
            print(f"not rejected: {what}")
            failures += 1
    print(f"schema: {len(valid)} files valid, {len(INVALID)} invalid documents checked, {failures} failure(s)")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
