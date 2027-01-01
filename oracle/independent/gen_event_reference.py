#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""SciPy piecewise reference for spec 0003, acceptance test 9 (internal events).

Synthetic switched dynamics: two-body (spec 0001 eq. (2)) plus a constant
acceleration a_c while z > 0. The reference integrates each smooth piece
separately with SciPy's DOP853 and a terminal event z = 0 in the direction
that leaves the piece, then restarts in the other mode from the event state.
The switching epochs are thus located by SciPy (brentq on its dense output),
independently of lunorbit. Does not import GODOT-1 (ADR-0020).

Each piece is re-integrated from its start exactly to the located event epoch,
and the next piece starts from that step result, not from SciPy's y_events
(the dense output). Restarting from y_events adds a tolerance-level error at
every event: with a zero kick and 29 restarts the final position moves by
1.4e-6 km at tol 1e-12, against 2.6e-9 km with re-integration (the reason for
the re-taken last step of spec 0003, "Events").

    cd oracle/independent && ../../.venv-oracle/bin/python gen_event_reference.py

Output: data/event_reference.json (floats written with repr(), so they read
back bitwise): constants, x0, t_end, and per tolerance the switching epochs
[s from t0] and the final state.
"""

import json
import os
import sys

import numpy as np
import scipy
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))
SLICE = os.path.join(HERE, "data", "propagation_slice.json")
OUT = os.path.join(HERE, "data", "event_reference.json")

ACCEL = [2.0e-6, -1.0e-6, 1.5e-6]  # km/s^2, applied while z > 0
T_END = 86400.0                    # about 15 LEO orbits, 30 switches


def rhs(_t, x, mu, north):
    r = x[:3]
    r2 = r @ r
    a = -mu * r / (r2 * np.sqrt(r2))
    if north:
        a = a + np.array(ACCEL)
    return np.concatenate([x[3:], a])


def piecewise(mu, x0, tol):
    t, x = 0.0, np.array(x0)
    north = x[2] > 0.0
    switches, steps = [], 0
    while True:
        def z(_t, y, *_args):
            return y[2]
        z.terminal = True
        z.direction = -1.0 if north else 1.0
        sol = solve_ivp(rhs, (t, T_END), x, method="DOP853", rtol=tol, atol=tol, events=z, args=(mu, north))
        assert sol.success, sol.message
        steps += len(sol.t) - 1
        if sol.status == 1:  # event: re-integrate the piece to the event epoch
            t_event = float(sol.t_events[0][0])
            piece = solve_ivp(rhs, (t, t_event), x, method="DOP853", rtol=tol, atol=tol, args=(mu, north))
            assert piece.success, piece.message
            steps += len(piece.t) - 1 - (len(sol.t) - 1)
            t, x = t_event, piece.y[:, -1]
            switches.append(t)
            north = not north
        else:
            return switches, sol.y[:, -1], steps


def main():
    prop = json.load(open(SLICE))
    mu = prop["meta"]["constants"]["earth_gravity_field"]["gm_km3_s2"]
    x0 = next(sc["x0_km_kms"] for sc in prop["scenarios"] if sc["name"] == "leo")
    runs = []
    for tol in (1e-12, 1e-13):
        switches, x_end, steps = piecewise(mu, x0, tol)
        runs.append({"tolerance": tol, "steps": steps, "switch_epochs_s": switches,
                     "x_end_km_kms": [float(v) for v in x_end]})
        print(f"tol {tol:.0e}: {len(switches)} switches, {steps} steps", file=sys.stderr)
    d = np.array(runs[0]["x_end_km_kms"]) - np.array(runs[1]["x_end_km_kms"])
    out = {
        "meta": {
            "generator": "oracle/independent/gen_event_reference.py",
            "scipy_version": scipy.__version__,
            "description": "two-body + constant acceleration while z > 0, piecewise SciPy DOP853 (spec 0003 test 9)",
            "units": "km, s, km/s",
            "reference_epoch": "2026-01-01T00:00:00 TDB (t = 0)",
        },
        "mu_km3_s2": mu,
        "accel_km_s2": ACCEL,
        "x0_km_kms": x0,
        "t_end_s": T_END,
        "runs": runs,
        "reference_error_estimate": {
            "position_km": float(np.linalg.norm(d[:3])),
            "switch_epoch_s": float(max(abs(a - b) for a, b in zip(runs[0]["switch_epochs_s"], runs[1]["switch_epochs_s"]))),
        },
    }
    with open(OUT, "w") as f:
        json.dump(out, f, indent=1)
    print(f"reference error estimate: {out['reference_error_estimate']}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
