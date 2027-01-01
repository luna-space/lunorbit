# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Writes the OEM that spec 0017 test 4 checks with an independent reader: an OEM 2.0 product of lunorbit (the guide's
drag model, three hours of simulated fixes, Cd estimated, the prediction four hours on), into
oracle/independent/data/oem_sample.oem. check_oem.py then reads it with the `oem` package. Run with the lunorbit Python
bindings of a release build:

    PYTHONPATH=build/release/python .venv-python/bin/python oracle/independent/gen_oem_sample.py
"""

import pathlib

import numpy as np

import lunorbit

HERE = pathlib.Path(__file__).resolve().parent
EXAMPLES = HERE.parents[1] / "examples"
OUT = HERE / "data" / "oem_sample.oem"


def main():
    drag = EXAMPLES / "leo_drag.yaml"
    model = lunorbit.model.ModelDescription.read(drag.read_text(), file=str(drag)).build(directory=EXAMPLES)
    t0 = lunorbit.Epoch("2026-01-01T00:00:00 TDB")
    t1 = t0 + 3 * 3600.0
    x0 = np.array([6778.137, 0.0, 0.0, 0.0, 4.766, 6.009])
    start = lunorbit.Epoch("2026-01-01T00:00:00 GPS")
    epochs = [start + 30.0 * k for k in range(358)]
    fixes = lunorbit.od.simulate_fixes(model, t0, x0, epochs, sigma_r=1e-3, velocities=False, seed=3)
    od = lunorbit.od.estimate(model, t0, t1, fixes, x0=x0, estimated=["Cd"])
    prediction = od.predict(t1 + 4 * 3600.0, consider={"Cd": 0.3})
    # Every 5 minutes from an hour before the arc's end, with accelerations left out (the OEM has none), a covariance
    # at every second tag; version 2.0 for the `oem` package, which reads 1.0 and 2.0.
    oem = prediction.oem(t1 + -3600.0, prediction.end, object_name="LUNORBIT SAMPLE",
                         object_id="UNKNOWN", originator="LUNORBIT", creation_date="2026-11-13T12:00:00",
                         version="2.0", step=300, covariance_every=2,
                         comments=["spec 0017 test 4: read by an independent reader"])
    oem.header.comments = ["lunorbit oracle/independent/gen_oem_sample.py"]
    oem.save(OUT)
    segment = oem.segments[0]
    print(f"{OUT}: {len(segment.epochs)} states, {len(segment.covariances)} covariances")


if __name__ == "__main__":
    main()
