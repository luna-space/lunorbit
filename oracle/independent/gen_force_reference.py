#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""ERFA, CSPICE and mpmath reference for the drag and the radiation pressure of a model (spec 0014, tests 3 and 11).

The two accelerations at states about the Earth, at epochs over a week, as a model must give them. The terms
themselves are the ones gen_drag_reference.py and gen_srp_reference.py evaluate (spec 0014 (2) to (10), in mpmath,
independent of lunorbit's formulation); what a model adds to them is found here by other libraries:

- the Earth's rotation by ERFA (IAU 2006/2000A, CIO based; no Earth orientation parameters: UT1 = UTC, no pole
  offsets; TDB - TT by eraDtdb), and the atmosphere's velocity from the rate of ERFA's matrix by central
  differences of the eighth order over steps of ten minutes;
- the Sun and the Moon from DE432 (de432s.bsp) through CSPICE, geometric.

The drag's states are LEO states from 250 to 800 km (random directions, nearly circular speeds) with the
exponential atmosphere and the spacecraft of spec 0014 test 8. The radiation pressure's lie across the Earth's
penumbra, in its umbra, in sunlight and behind the Moon, with the spacecraft of test 16.

    python -I gen_force_reference.py        (in this folder, with the oracle environment's Python: ../README.md)

Output: data/force_reference.json with `cases` (epoch, x_km_kms, drag_km_s2) and `srp_cases` (epoch, x_km_kms,
srp_km_s2). Floats are written with repr(), so they read back bitwise.
"""

import json
import math
import os
import sys

import erfa
import mpmath as mp
import numpy as np
import spiceypy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)  # the two generators beside this one: -I leaves the folder out of the path

import gen_drag_reference as drag_terms  # noqa: E402
import gen_srp_reference as srp_terms  # noqa: E402

SPK = os.path.join(HERE, "..", "cache", "de432s.bsp")
OUT = os.path.join(HERE, "data", "force_reference.json")
mp.mp.dps = 60

# The epochs are whole seconds after 2026-01-01T00:00:00 TDB: day 9497 from 2000-01-01, 9496.5 days past J2000.
DAY0 = 9497
ET0 = 9496.5 * 86400.0
WEEK = 7 * 86400
TT_MINUS_TAI = 32.184
GM_EARTH = 398600.4415  # for the states' speeds alone


# --------------------------------------------------------------------------
# the Earth's rotation

def to_inertial(seconds):
    """ERFA's ITRS to GCRS matrix `seconds` after the first epoch, the Earth orientation parameters zero."""
    whole = math.floor(seconds)
    day, second = divmod(DAY0 * 86400 + whole - 43200, 86400)  # from J2000 noon
    year, month, date, _ = erfa.jd2cal(2451545.0, day + second / 86400.0)
    leap = float(erfa.dat(year, month, date, 0.0))
    assert leap == 37.0, leap
    in_day = second + (seconds - whole)
    tdb = in_day / 86400.0
    dtdb = float(erfa.dtdb(2451545.0 + day, tdb, 0.0, 0.0, 0.0, 0.0))
    tt = (in_day - dtdb) / 86400.0
    ut1 = (in_day - dtdb - TT_MINUS_TAI - leap) / 86400.0  # UT1 = UTC
    return np.asarray(erfa.c2t06a(2451545.0 + day, tt, 2451545.0 + day, ut1, 0.0, 0.0)).T


def rotation_and_rate(seconds):
    """R (body-fixed to inertial) and W = R' R^T [1/s], the atmosphere's angular velocity as a matrix.

    ERFA's rotation angle is rounded at about 2e-14 rad (its sum carries the whole turns since J2000), which a
    difference over seconds turns into 1e-10 of the rate. Over steps of ten minutes the rounding is 5e-13 of the
    rate, and the eighth order's truncation, ( omega h )^8 / 630, is 2e-14 of it.
    """
    r = to_inertial(seconds)
    h = 600.0
    rate = sum(c * (to_inertial(seconds + k * h) - to_inertial(seconds - k * h))
               for k, c in ((1, 4.0 / 5.0), (2, -1.0 / 5.0), (3, 4.0 / 105.0), (4, -1.0 / 280.0))) / h
    return r, rate @ r.T


def body_position(naif_id, seconds):
    position, _ = sp.spkgps(naif_id, ET0 + seconds, "J2000", 399)
    return np.asarray(position)


# --------------------------------------------------------------------------
# the terms (spec 0014), in mpmath

def drag(seconds, x):
    """Spec 0014 (2) to (6) with the constants of gen_drag_reference.py (test 8's)."""
    rot, w = rotation_and_rate(seconds)
    r = mp.matrix(x[:3].tolist())
    v = mp.matrix(x[3:].tolist())
    rb = mp.matrix(rot.tolist()).T * r
    h, _ = drag_terms.geodetic(rb[0], rb[1], rb[2])
    rho = mp.mpf(drag_terms.RHO0) * mp.exp(-(h - mp.mpf(drag_terms.H0)) / mp.mpf(drag_terms.SCALE_HEIGHT))
    vr = v - mp.matrix(w.tolist()) * r
    a = -mp.mpf(1) / 2 * mp.mpf(drag_terms.BALLISTIC) * rho * mp.norm(vr) * vr
    return [float(a[i]) for i in range(3)]


def radiation_pressure(seconds, x):
    """Spec 0014 (7) to (10) with the constants of gen_srp_reference.py (test 16's), the overlap by integration."""
    a = srp_terms.srp(srp_terms.vec(x[:3]), srp_terms.vec(body_position(10, seconds)),
                      srp_terms.vec(body_position(301, seconds)))
    return [float(v) for v in a]


# --------------------------------------------------------------------------
# the states

def unit(x):
    return x / math.sqrt(x @ x)


def rotate(axis, x, angle):
    """x rotated about the unit axis by angle (Rodrigues)."""
    return x * math.cos(angle) + np.cross(axis, x) * math.sin(angle) + axis * (axis @ x) * (1 - math.cos(angle))


def leo_states(rng, n):
    """LEO states from 250 to 800 km: random directions, nearly circular speeds, small radial velocities."""
    out = []
    for _ in range(n):
        u = unit(rng.normal(size=3))
        r = u * (drag_terms.A_E + rng.uniform(250.0, 800.0))
        t = unit(np.cross(u, rng.normal(size=3)))
        v = t * math.sqrt(GM_EARTH / math.sqrt(r @ r)) + u * rng.normal() * 0.02
        out.append(np.concatenate([r, v]))
    return out


def shadow_states(rng):
    """States across the Earth's penumbra: the apparent separation c of the Sun and the Earth at b + a tau (tau in
    (-1, 1): penumbra; below: umbra; above: sunlight)."""
    out = []
    for tau in (-0.999, -0.7, -0.3, 0.0, 0.4, 0.8, 0.999, -2.0, 3.0, 300.0):
        for _ in range(2):
            seconds = float(rng.integers(0, WEEK))
            s = body_position(10, seconds)
            radius = srp_terms.R_EARTH + rng.uniform(250.0, 800.0)
            b = math.asin(srp_terms.R_EARTH / radius)
            axis = unit(np.cross(s, rng.normal(size=3)))
            psi = b + math.asin(srp_terms.R_SUN / math.sqrt(s @ s)) * tau
            for _ in range(8):  # the angle from the anti-Sun axis differs from c by the parallax
                r = rotate(axis, -unit(s), psi) * radius
                u, w = s - r, -r
                a = math.asin(srp_terms.R_SUN / math.sqrt(u @ u))
                c = math.atan2(math.sqrt(np.cross(u, w) @ np.cross(u, w)), u @ w)
                psi += b + a * tau - c
            r = rotate(axis, -unit(s), psi) * radius
            v = unit(np.cross(axis, r)) * math.sqrt(GM_EARTH / radius)
            out.append((seconds, np.concatenate([r, v])))
    return out


def moon_states(rng):
    """States 380000 km behind the Moon on the line from the Sun, offset sideways so that the apparent separation
    is a fraction of a + b: centred (annular), partial, and clear."""
    out = []
    for frac in (0.0, 0.3, 0.7, 1.4):
        seconds = float(rng.integers(0, WEEK))
        s, m = body_position(10, seconds), body_position(301, seconds)
        d = unit(m - s)
        a = math.asin(srp_terms.R_SUN / (math.sqrt((m - s) @ (m - s)) + 380000.0))
        b = math.asin(srp_terms.R_MOON / 380000.0)
        side = unit(np.cross(d, rng.normal(size=3)))
        r = m + d * 380000.0 + side * 380000.0 * math.tan(frac * (a + b))
        out.append((seconds, np.concatenate([r, np.zeros(3)])))
    return out


def epoch_text(seconds):
    whole = int(seconds)
    assert whole == seconds and 0 <= whole < WEEK
    day, rest = divmod(whole, 86400)
    return f"2026-01-{1 + day:02d}T{rest // 3600:02d}:{rest % 3600 // 60:02d}:{rest % 60:02d} TDB"


def main():
    sp.furnsh(SPK)
    rng = np.random.default_rng(14)
    cases = []
    for x in leo_states(rng, 40):
        seconds = float(rng.integers(0, WEEK))
        cases.append({"epoch": epoch_text(seconds), "x_km_kms": x.tolist(), "drag_km_s2": drag(seconds, x)})
    rng = np.random.default_rng(1416)
    srp_cases = []
    for seconds, x in shadow_states(rng) + moon_states(rng):
        srp_cases.append({"epoch": epoch_text(seconds), "x_km_kms": x.tolist(),
                          "srp_km_s2": radiation_pressure(seconds, x)})
    out = {
        "meta": {
            "generator": "oracle/independent/gen_force_reference.py",
            "versions": {"erfa": erfa.version.erfa_version, "pyerfa": erfa.__version__, "mpmath": mp.__version__,
                         "numpy": np.__version__, "spiceypy": sp.__version__, "cspice": sp.tkvrsn("TOOLKIT")},
            "spec": "0014 tests 3 and 11",
            "frames": "ICRF about the Earth; ITRS by IAU 2006/2000A with UT1 = UTC and no pole offsets",
            "ephemeris": "DE432 (de432s.bsp) read by CSPICE",
            "wgs84": {"radius_km": drag_terms.A_E, "flattening": drag_terms.F},
            "drag": {"cd_area_over_mass_km2_kg": drag_terms.BALLISTIC, "reference_height_km": drag_terms.H0,
                     "reference_density_kg_km3": drag_terms.RHO0, "scale_height_km": drag_terms.SCALE_HEIGHT},
            "srp": {"cr_area_over_mass_km2_kg": srp_terms.BALLISTIC, "sun_radius_km": srp_terms.R_SUN,
                    "earth_radius_km": srp_terms.R_EARTH, "moon_radius_km": srp_terms.R_MOON,
                    "pressure_at_1_au_kg_km_s2": float(srp_terms.P_SUN), "au_km": float(srp_terms.AU),
                    "occulters": ["Earth", "Moon"]},
        },
        "cases": cases,
        "srp_cases": srp_cases,
    }
    with open(OUT, "w") as f:
        json.dump(out, f, indent=1)
        f.write("\n")
    print(f"wrote {OUT}: {len(cases)} drag cases, {len(srp_cases)} radiation pressure cases", file=sys.stderr)


if __name__ == "__main__":
    main()
