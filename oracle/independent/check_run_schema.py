#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Validates run files against schema/run.schema.json with an independent validator (spec 0018 test 5).

Python jsonschema (draft 2020-12) and ruamel.yaml (YAML 1.2), not lunorbit's reader: the example run file must be valid,
and documents with errors that a schema can express must be rejected. Run by tools/check.sh:

    .venv-oracle/bin/python oracle/independent/check_run_schema.py [more run files that must be valid]
"""

import io
import json
import pathlib
import sys

import jsonschema
from ruamel.yaml import YAML

ROOT = pathlib.Path(__file__).resolve().parents[2]
SCHEMA = ROOT / "schema" / "run.schema.json"
VALID = [ROOT / "examples" / "leo_od.yaml"]

BASE = """schema_version: 1
model: model.yaml
arc:
  start: 2026-10-01T00:00:00 GPS
  end: 2026-10-02T00:00:00 GPS
fixes:
  files:
    - fixes.csv
  sigma_r: 1 m
"""

# Each: a description of the error, and the text (the base with a change).
INVALID = [
    ("a wrong version", BASE.replace("schema_version: 1", "schema_version: 2")),
    ("an unknown key", BASE + "mdoel: x\n"),
    ("a missing model", BASE.replace("model: model.yaml\n", "")),
    ("a value without its unit", BASE.replace("sigma_r: 1 m", "sigma_r: 1")),
    ("an unknown integrator", BASE + "settings:\n  integrator:\n    type: rk4\n"),
    ("an epoch in another scale", BASE.replace("2026-10-01T00:00:00 GPS", "2026-10-01T00:00:00 UTC")),
    ("a flow mapping where a sequence is expected", BASE.replace("  files:\n    - fixes.csv\n", "  files: fixes.csv\n")),
    ("a prediction without its duration", BASE + "prediction:\n  covariance_scale: 4\n"),
]


def load(text):
    return YAML(typ="safe").load(io.StringIO(text))


def main():
    schema = json.loads(SCHEMA.read_text())
    validator = jsonschema.Draft202012Validator(schema)
    failures = 0
    valid = 0
    for path in VALID + [pathlib.Path(name).absolute() for name in sys.argv[1:]]:
        if not path.exists():
            print(f"missing: {path}")
            failures += 1
            continue
        errors = list(validator.iter_errors(load(path.read_text())))
        if errors:
            failures += 1
            print(f"{path}: {errors[0].message}")
        else:
            valid += 1
    for what, text in INVALID:
        if not list(validator.iter_errors(load(text))):
            failures += 1
            print(f"not rejected: {what}")
    print(f"run schema: {valid} files valid, {len(INVALID)} invalid documents checked, {failures} failure(s)")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
