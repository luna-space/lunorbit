# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Reads the OEM written by gen_oem_sample.py with the `oem` package (B. Sease, MIT), an independent reader (spec 0017
test 4, ADR-0021), and writes what it read into oracle/independent/data/oem_reference.json: the header, the metadata,
the epochs (ISO text to the microsecond, as the package keeps them), the states and the covariances. The Python test
python/tests/test_products.py compares lunorbit's own reading of the file with it. Run in the oracle venv:

    .venv-oracle/bin/python -I oracle/independent/check_oem.py
"""

import json
import pathlib

from oem import OrbitEphemerisMessage

HERE = pathlib.Path(__file__).resolve().parent
SAMPLE = HERE / "data" / "oem_sample.oem"
OUT = HERE / "data" / "oem_reference.json"

METADATA_KEYS = ("OBJECT_NAME", "OBJECT_ID", "CENTER_NAME", "REF_FRAME", "TIME_SYSTEM", "START_TIME", "STOP_TIME",
                 "INTERPOLATION", "INTERPOLATION_DEGREE")


def text(epoch):
    """An astropy Time as ISO text with microseconds (the package parses the tags to the microsecond)."""
    return epoch.isot


def main():
    message = OrbitEphemerisMessage.open(SAMPLE)
    out = {"package": "oem", "version": message.version,
           "header": {"CREATION_DATE": text(message.header["CREATION_DATE"]),
                      "ORIGINATOR": message.header["ORIGINATOR"]},
           "segments": []}
    for segment in message.segments:
        metadata = {key: (text(segment.metadata[key]) if key.endswith("_TIME") else segment.metadata[key])
                    for key in METADATA_KEYS if key in segment.metadata}
        states = [{"epoch": text(s.epoch), "x": [*s.position.tolist(), *s.velocity.tolist()]} for s in segment.states]
        covariances = [{"epoch": text(c.epoch), "frame": c.frame, "matrix": c.matrix.tolist()}
                       for c in segment.covariances]
        out["segments"].append({"metadata": metadata, "states": states, "covariances": covariances})
    OUT.write_text(json.dumps(out, indent=1) + "\n")
    n = sum(len(s["states"]) for s in out["segments"])
    m = sum(len(s["covariances"]) for s in out["segments"])
    print(f"{OUT}: version {message.version}, {len(out['segments'])} segment(s), {n} states, {m} covariances")


if __name__ == "__main__":
    main()
