#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""SciPy reference for the propagated slice (spec 0001; spec 0004 tests 2 to 4 and 12; spec 0005).

The four scenarios of the prototype slice (a LEO, a GTO, a GEO and a high orbit out to 300 000 km), each flown in
two dynamics: the Earth's point mass with J2 ("TwoBodyJ2"), and the same with the Moon and the Sun as third bodies,
their pull on the Earth's J2 included ("J2ThirdBody"; spec 0001 (1) to (4)). At every output epoch the file has the
state, the state transition matrix and the partial of the state to the initial epoch (spec 0004 (8): the initial
state held at the moved epoch, the forces at absolute epochs).

Nothing of lunorbit is used: the equations are written out below, the bodies come from DE432 (de432s.bsp) through
CSPICE, and SciPy's DOP853 integrates the state together with the variational equations

    Phi' = A( t ) Phi,  Phi( t0 ) = I        chi' = A( t ) chi,  chi( t0 ) = -f( t0, x0 )

with A = df/dx derived by hand (and checked here against central differences). chi is integrated as a vector of its
own: formed as -Phi f( t0, x0 ) it would lose digits by cancellation on the high orbit. Each output interval is
integrated to its end, so no value comes from the dense output, whose error the tolerance does not control.

Each run is made at two tolerances; the difference is the estimate of the looser run's error, written as the
reference's own (so an overestimate). The checks at the end of each run (the energy and h_z without third bodies,
the matrix's symplecticity, chi = -f where the dynamics have no time in them) are written beside it.

    python -I gen_slice_reference.py        (in this folder, with the oracle environment's Python: ../README.md)

Output: data/propagation_slice.json. Floats are written with repr(), so they read back bitwise; no date is written,
so a second run gives the same file.
"""

import hashlib
import json
import math
import os
import sys

import numpy as np
import scipy
import spiceypy as sp
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))
SPK = os.path.join(HERE, "..", "cache", "de432s.bsp")
OUT = os.path.join(HERE, "data", "propagation_slice.json")

T0 = "2026-01-01T00:00:00 TDB"
# T0 in TDB seconds past J2000 (2000-01-01T12:00:00 TDB): 9496.5 days. TDB is a uniform scale here.
ET0 = 9496.5 * 86400.0
TOLERANCES = (1e-12, 1e-13)  # the first estimates the error, the second is the reference

# The slice's constants (spec 0001, "Constants for the prototype"): DE432's masses of the Earth, the Moon and the
# Sun [km^3/s^2], and the reference radius [km] and the normalised C20 of the gravity field EIGEN-05C.
GM_EARTH = 398600.43541979324
GM_MOON = 4902.8000824665905
GM_SUN = 132712440041.93938
R_REF_KM = 6378.1363
C20_NORM = -0.4841652705220000e-03
J2 = -C20_NORM * math.sqrt(5.0)

BODIES = (("Moon", 301, GM_MOON), ("Sun", 10, GM_SUN))
EARTH = 399


def kepler_to_cartesian(mu, a, e, i, raan, argp, nu):
    """Classical elements (km, rad) to a Cartesian state (km, km/s)."""
    p = a * (1.0 - e * e)
    r = p / (1.0 + e * math.cos(nu))
    r_pf = np.array([r * math.cos(nu), r * math.sin(nu), 0.0])
    v_pf = math.sqrt(mu / p) * np.array([-math.sin(nu), e + math.cos(nu), 0.0])
    cO, sO = math.cos(raan), math.sin(raan)
    ci, si = math.cos(i), math.sin(i)
    cw, sw = math.cos(argp), math.sin(argp)
    rot = np.array([
        [cO * cw - sO * sw * ci, -cO * sw - sO * cw * ci, sO * si],
        [sO * cw + cO * sw * ci, -sO * sw + cO * cw * ci, -cO * si],
        [sw * si, cw * si, ci],
    ])
    return np.concatenate([rot @ r_pf, rot @ v_pf])


def scenarios():
    deg = math.radians
    mu = GM_EARTH
    return [
        {
            "name": "leo",
            "description": "Near-circular LEO, 7000 km, i = 51.6 deg",
            "x0": kepler_to_cartesian(mu, 7000.0, 0.001, deg(51.6), deg(30.0), deg(40.0), deg(0.0)),
            "duration_s": 86400,
            "output_step_s": 1800,
        },
        {
            "name": "gto",
            "description": "GTO-like, perigee radius 6678 km, apogee radius 42164 km, i = 7 deg",
            "x0": kepler_to_cartesian(mu, (6678.0 + 42164.0) / 2, (42164.0 - 6678.0) / (42164.0 + 6678.0),
                                      deg(7.0), deg(10.0), deg(178.0), deg(0.0)),
            "duration_s": 3 * 86400,
            "output_step_s": 3600,
        },
        {
            "name": "geo",
            "description": "Near-GEO, 42164 km, i = 0.05 deg",
            "x0": kepler_to_cartesian(mu, 42164.0, 0.0002, deg(0.05), deg(75.0), deg(20.0), deg(0.0)),
            "duration_s": 7 * 86400,
            "output_step_s": 6 * 3600,
        },
        {
            "name": "heo_lunar",
            "description": "High orbit to 300000 km apogee, strong lunar and solar perturbation",
            "x0": kepler_to_cartesian(mu, (7000.0 + 300000.0) / 2, (300000.0 - 7000.0) / (300000.0 + 7000.0),
                                      deg(28.5), deg(0.0), deg(0.0), deg(0.0)),
            "duration_s": 10 * 86400,
            "output_step_s": 12 * 3600,
        },
    ]


# --------------------------------------------------------------------------
# the dynamics (spec 0001) and their Jacobian

def body_position(naif_id, t):
    """A body from the Earth's centre in ICRF [km], t seconds after T0."""
    position, _ = sp.spkgps(naif_id, ET0 + t, "J2000", EARTH)
    return np.asarray(position)


def accel_j2(r):
    """J2's part of the Earth's field at r (spec 0001 (3); the field's axis is ICRF's z)."""
    rn = np.linalg.norm(r)
    z2 = (r[2] / rn) ** 2
    k = -1.5 * J2 * GM_EARTH * R_REF_KM**2 / rn**5
    return k * np.array([r[0] * (1.0 - 5.0 * z2), r[1] * (1.0 - 5.0 * z2), r[2] * (3.0 - 5.0 * z2)])


def gradient_point_mass(mu, d):
    """d/dd of mu d / |d|^3 with the sign of an attraction towards d = 0: -mu ( I / |d|^3 - 3 d d^T / |d|^5 )."""
    dn = np.linalg.norm(d)
    return mu * (3.0 * np.outer(d, d) / dn**5 - np.eye(3) / dn**3)


def gradient_j2(r):
    """d accel_j2 / dr: the Hessian of R = k ( 1 / |r|^3 - 3 z^2 / |r|^5 ), k = mu J2 R_ref^2 / 2."""
    k = 0.5 * GM_EARTH * J2 * R_REF_KM**2
    rn = np.linalg.norm(r)
    z = r[2]
    ez = np.array([0.0, 0.0, 1.0])
    rr = np.outer(r, r)
    return k * ((15.0 * z * z / rn**7 - 3.0 / rn**5) * np.eye(3)
                + (15.0 / rn**7 - 105.0 * z * z / rn**9) * rr
                + 30.0 * z / rn**7 * (np.outer(r, ez) + np.outer(ez, r))
                - 6.0 / rn**5 * np.outer(ez, ez))


def acceleration(t, r, third_bodies):
    """Spec 0001 (1): the spacecraft's acceleration about the Earth's centre."""
    a = -GM_EARTH * r / np.linalg.norm(r) ** 3 + accel_j2(r)
    if third_bodies:
        for _, naif_id, mu_b in BODIES:
            s = body_position(naif_id, t)
            d = s - r
            # The body's pull on the spacecraft less the Earth's own acceleration, which includes the body's pull
            # on the Earth's J2 (spec 0001 (4)).
            a = a + mu_b * (d / np.linalg.norm(d) ** 3 - s / np.linalg.norm(s) ** 3)
            a = a + (mu_b / GM_EARTH) * accel_j2(s)
    return a


def gravity_gradient(t, r, third_bodies):
    """d acceleration / dr. The Earth's own acceleration does not depend on the spacecraft."""
    g = gradient_point_mass(GM_EARTH, r) + gradient_j2(r)
    if third_bodies:
        for _, naif_id, mu_b in BODIES:
            g = g + gradient_point_mass(mu_b, body_position(naif_id, t) - r)
    return g


def rhs(t, y, third_bodies):
    """The state (6), the transition matrix by rows (36) and the initial epoch's partial (6)."""
    r = y[:3]
    g = gravity_gradient(t, r, third_bodies)
    phi = y[6:42].reshape(6, 6)
    chi = y[42:48]
    out = np.empty(48)
    out[:3] = y[3:6]
    out[3:6] = acceleration(t, r, third_bodies)
    dphi = np.empty((6, 6))
    dphi[:3] = phi[3:]
    dphi[3:] = g @ phi[:3]
    out[6:42] = dphi.reshape(36)
    out[42:45] = chi[3:]
    out[45:48] = g @ chi[:3]
    return out


def state_rate(t, x, third_bodies):
    return np.concatenate([x[3:], acceleration(t, x[:3], third_bodies)])


# --------------------------------------------------------------------------
# the runs

def scales(x0):
    """A magnitude for each of the 48 components, from the start's radius, speed and their ratio."""
    r0 = np.linalg.norm(x0[:3])
    v0 = np.linalg.norm(x0[3:])
    s = np.array([r0, r0, r0, v0, v0, v0])
    return np.concatenate([s, np.outer(s, 1.0 / s).reshape(36), s * (v0 / r0)])


def fly(x0, offsets, third_bodies, rtol):
    """The 48 components at every offset, each output interval integrated to its end."""
    y = np.concatenate([x0, np.eye(6).reshape(36), -state_rate(0.0, x0, third_bodies)])
    atol = 1e-2 * rtol * scales(x0)
    out = [y]
    h = None
    for t_a, t_b in zip(offsets[:-1], offsets[1:]):
        sol = solve_ivp(rhs, (float(t_a), float(t_b)), y, method="DOP853", rtol=rtol, atol=atol, first_step=h,
                        args=(third_bodies,))
        assert sol.success, sol.message
        y = sol.y[:, -1]
        steps = np.diff(sol.t)
        # The interval's last step is cut to end at the output epoch: the next one starts from the step before it.
        h = min(float(steps[-2] if len(steps) > 1 else steps[-1]), float(t_b - t_a))
        out.append(y)
    return np.array(out)


def relative_rows(a, b):
    """The largest over the rows of max | a - b | / max | b | (the tests' measure of two vectors)."""
    return float(np.max(np.max(np.abs(a - b), axis=1) / np.max(np.abs(b), axis=1)))


def energy(x):
    r = x[:3]
    rn = np.linalg.norm(r)
    k = 0.5 * GM_EARTH * J2 * R_REF_KM**2
    return 0.5 * x[3:] @ x[3:] - GM_EARTH / rn - k * (1.0 / rn**3 - 3.0 * r[2] ** 2 / rn**5)


def checks(y, offsets, third_bodies):
    """What the run itself can say of its accuracy."""
    out = {}
    j = np.block([[np.zeros((3, 3)), np.eye(3)], [-np.eye(3), np.zeros((3, 3))]])
    phis = y[:, 6:42].reshape(-1, 6, 6)
    # Spec 0004 test 4's measure: max | Phi^T J Phi - J | / max( 1, max | Phi |^2 ).
    out["symplecticity_max"] = float(max(np.max(np.abs(p.T @ j @ p - j)) / max(1.0, np.max(np.abs(p)) ** 2)
                                         for p in phis))
    if not third_bodies:
        e = np.array([energy(x) for x in y[:, :6]])
        hz = y[:, 0] * y[:, 4] - y[:, 1] * y[:, 3]
        out["energy_rel_max"] = float(np.max(np.abs((e - e[0]) / e[0])))
        out["hz_rel_max"] = float(np.max(np.abs((hz - hz[0]) / hz[0])))
        # No time in the dynamics: moving the start moves the whole orbit in time, chi = -f( x( t ) ).
        rates = np.array([state_rate(t, row[:6], False) for t, row in zip(offsets, y)])
        out["dt0_shift_rel_max"] = relative_rows(y[:, 42:48], -rates)
    return out


def check_jacobian():
    """The hand-derived gradient against central differences of the acceleration, on each scenario's start."""
    worst = 0.0
    for sc in scenarios():
        r = sc["x0"][:3]
        for third_bodies in (False, True):
            g = gravity_gradient(1234.5, r, third_bodies)
            fd = np.empty((3, 3))
            for k in range(3):
                h = 1e-4 * np.linalg.norm(r) * np.eye(3)[k]
                fd[:, k] = (acceleration(1234.5, r + h, third_bodies)
                            - acceleration(1234.5, r - h, third_bodies)) / (2.0 * np.linalg.norm(h))
            worst = max(worst, float(np.max(np.abs(g - fd)) / np.max(np.abs(g))))
            assert abs(np.trace(g)) <= 1e-12 * np.max(np.abs(g)), "the gradient of a potential is traceless"
            assert np.max(np.abs(g - g.T)) <= 1e-15 * np.max(np.abs(g)), "and symmetric"
    assert worst <= 1e-6, worst
    return worst



def sha256(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def main():
    sp.furnsh(SPK)
    print(f"gradient against central differences: {check_jacobian():.1e}", file=sys.stderr)
    result = []
    for sc in scenarios():
        offsets = list(range(0, sc["duration_s"] + 1, sc["output_step_s"]))
        entry = {k: sc[k] for k in ("name", "description", "duration_s", "output_step_s")}
        entry["x0_km_kms"] = sc["x0"].tolist()
        entry["offsets_s"] = offsets
        entry["runs"] = []
        for name, third_bodies in (("TwoBodyJ2", False), ("J2ThirdBody", True)):
            lo = fly(sc["x0"], offsets, third_bodies, TOLERANCES[0])
            hi = fly(sc["x0"], offsets, third_bodies, TOLERANCES[1])
            p_lo, p_hi = lo[:, 6:42], hi[:, 6:42]
            estimate = {
                "position_km_max": float(np.max(np.linalg.norm(hi[:, :3] - lo[:, :3], axis=1))),
                "velocity_kms_max": float(np.max(np.linalg.norm(hi[:, 3:6] - lo[:, 3:6], axis=1))),
                "stm_rel_max": float(np.max(np.abs(p_hi - p_lo)) / np.max(np.abs(p_hi))),
                "dt0_rel_max": relative_rows(lo[1:, 42:48], hi[1:, 42:48]),
            }
            entry["runs"].append({
                "dynamics": name,
                "tolerance": TOLERANCES[1],
                "states_km_kms": hi[:, :6].tolist(),
                "stm": hi[:, 6:42].reshape(-1, 6, 6).tolist(),
                # None at the start, where the partial is -f( t0, x0 ) by definition and nothing is propagated.
                "dt0_partials": [None] + hi[1:, 42:48].tolist(),
                "oracle_error_estimate": estimate,
                "checks": checks(hi, offsets, third_bodies),
            })
            run = entry["runs"][-1]
            print(f"  {sc['name']:10s} {name:12s} estimate {estimate['position_km_max']:.1e} km, "
                  f"stm {estimate['stm_rel_max']:.1e}, dt0 {estimate['dt0_rel_max']:.1e}; "
                  + ", ".join(f"{k} {v:.1e}" for k, v in run["checks"].items()), file=sys.stderr)
        result.append(entry)

    meta = {
        "generator": "oracle/independent/gen_slice_reference.py",
        "versions": {"numpy": np.__version__, "scipy": scipy.__version__, "spiceypy": sp.__version__,
                     "cspice": sp.tkvrsn("TOOLKIT")},
        "ephemeris": "DE432 (de432s.bsp) read by CSPICE",
        "ephemeris_sha256": sha256(SPK),
        "reference_epoch": T0,
        "time_scale": "TDB",
        "units": "km, s, km/s",
        "frame": "Earth-centred ICRF",
        "integrator": "SciPy DOP853 with the variational equations, each output interval integrated to its end",
        "tolerances": list(TOLERANCES),
        "constants": {
            "gm_km3_s2": {"Earth": GM_EARTH, "Moon": GM_MOON, "Sun": GM_SUN},
            "earth_gravity_field": {
                "reference_radius_km": R_REF_KM,
                "gm_km3_s2": GM_EARTH,
                "c20_normalised": C20_NORM,
                "j2": J2,
                "axes": "ICRF (field Z axis = ICRF Z)",
            },
        },
    }
    with open(OUT, "w") as f:
        json.dump({"meta": meta, "scenarios": result}, f, indent=1)
        f.write("\n")
    print(f"wrote {OUT}", file=sys.stderr)


if __name__ == "__main__":
    main()
