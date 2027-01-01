# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The Moon's field (spec 0035): GL1800F's first degrees in the Moon's principal axes from Python's descriptions, the
field's axes a choice of the term (35.2)."""

import os
import pathlib
import unittest

import numpy as np

import lunorbit

SOURCE = pathlib.Path(os.environ.get("LUNORBIT_SOURCE_DIR", pathlib.Path(__file__).resolve().parents[2]))
CACHE = SOURCE / "oracle" / "cache"
FIELD = CACHE / "gl1800f_200_sha.tab"  # GL1800F to degree 200, beside EIGEN-5C
# A polar orbit 100 km above the Moon.
X0 = np.array([1838.0, 0.0, 0.0, 0.0, 0.3, 1.6055])


def lunar(model="pa", degree=8):
    """The Moon's point mass and GL1800F to `degree` in the axes of `model`."""
    field = [] if model is None else [
        lunorbit.universe.SphericalHarmonics(body="Moon", field=FIELD, degree=degree, order=degree, model=model)]
    return lunorbit.model.ModelDescription(
        bodies=[lunorbit.model.Body(name="Moon", naif_id=301, gm=4902.800118, radius=1737.4)],
        orientations=[CACHE / "moon_pa_de440_200625.bpc"],
        constants=[CACHE / "moon_de440_250416.tf", CACHE / "pck00011.tpc"],
        dynamics=lunorbit.model.Dynamics(name="lunar", center="Moon", forces=[lunorbit.universe.PointMass(body="Moon"), *field]),
    )


class MoonField(unittest.TestCase):
    def test_axes(self):
        d = lunar()
        self.assertEqual(d.dynamics.forces[1].model, "pa")
        t0 = lunorbit.Epoch("2026-01-05T00:00:00 TDB")
        t1 = t0 + 7200.0
        ends = {m: lunorbit.model.propagate(lunar(m).build(), t0, X0, t1).x for m in ("pa", "me", "iau", None)}
        # Over two hours the field moves the orbit by kilometres; turned by ME's 0.03 deg from PA, or by the IAU
        # model's, by metres.
        field = np.linalg.norm(ends["pa"][:3] - ends[None][:3])
        me = np.linalg.norm(ends["me"][:3] - ends["pa"][:3])
        iau = np.linalg.norm(ends["iau"][:3] - ends["pa"][:3])
        print(f"\n  two hours at 100 km in GL1800F 8 x 8: the field {field:.3f} km; ME against PA {me * 1e3:.3f} m, "
              f"IAU against PA {iau * 1e3:.3f} m")
        self.assertGreater(field, 1.0)
        self.assertTrue(0.001 < me < 0.02)
        self.assertTrue(0.001 < iau < 0.02)

    def test_errors(self):
        with self.assertRaises(TypeError) as e:
            lunorbit.universe.SphericalHarmonics(body="Moon", field=FIELD, degree=8, order=8, model="principal")
        self.assertIn("pa", str(e.exception))
        d = lunar()
        d.dynamics.forces[1].model = None
        with self.assertRaises(lunorbit.Error) as e:
            d.build()
        self.assertIn("spherical_harmonics about 'Moon' needs the field's axes, model pa, me or iau", str(e.exception))


if __name__ == "__main__":
    unittest.main()
