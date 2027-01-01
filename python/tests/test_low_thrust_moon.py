# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Low thrust about the Moon (spec 0041 section 3, tests 9 and 10): a spiral down from a 5 000 km polar circle to a
100 km one at 0.3 mm/s^2, designed in the averaged dynamics about the Moon (J2 and J3 from GL1800F, the Sun and the
Earth by the low-precision series, in the Moon's equator), its law flown in the design's own forces (GL1800F's zonals
to J3, DE440's Earth and Sun) and in GL1800F 50 x 50, and solved again there by multiple shooting. From 15 000 km the
engine's switch-on leaves an eccentricity of 2 F / (m g) = 0.028 that the Earth's pull grows to 0.15 on the way down
(spec 0041 section 3.4): the average holds below about 2e-3 of it. Regression tests: minutes."""

import math
import os
import pathlib
import time
import unittest

import lunorbit
from lunorbit import transfer as tr
from lunorbit.universe import Universe

SOURCE = pathlib.Path(os.environ.get("LUNORBIT_SOURCE_DIR", pathlib.Path(__file__).resolve().parents[2]))
CACHE = SOURCE / "oracle" / "cache"
DE440S = os.environ.get("LUNORBIT_DE440S", str(CACHE / "de440s.bsp"))
FIELD = CACHE / "gl1800f_200_sha.tab"
T0 = lunorbit.Epoch("2027-01-15T00:00:00 TDB")
THRUST = 3.0e-4  # kN: 0.3 mm/s^2 at 1000 kg
EXHAUST = 9.80665e-3 * 1500.0  # km/s
MASS = 1000.0


def universe(degree, order=None):
    """The Moon's point mass and GL1800F to `degree` and `order` (the degree's by default) in its principal axes,
    DE440's Earth and Sun."""
    order = degree if order is None else order
    return Universe.read(f"""
schema_version: 1
kind: universe
name: moon
constants:
  - {CACHE / "gm_de440.tpc"}
  - {CACHE / "pck00011.tpc"}
  - {CACHE / "moon_de440_250416.tf"}
ephemerides:
  - {DE440S}
orientations:
  - {CACHE / "moon_pa_de440_200625.bpc"}
bodies:
  - Earth
  - Moon
  - Sun
dynamics:
  - name: field
    center: Moon
    forces:
      - type: point_mass
        body: Moon
      - type: spherical_harmonics
        body: Moon
        field: {FIELD}
        degree: {degree}
        order: {order}
        model: pa
      - type: third_body
        body: Earth
      - type: third_body
        body: Sun
""")


def zonals():
    """GL1800F's reference radius [km] and its unnormalised J2 and J3, from the table's header and records."""
    with open(FIELD) as f:
        radius = float(f.readline().split(",")[0])
        c = {}
        for line in f:
            n, m, value = (x.strip() for x in line.split(",")[:3])
            if m == "0" and n in ("2", "3"):
                c[int(n)] = float(value)
            if len(c) == 2:
                break
    return radius, -math.sqrt(5.0) * c[2], -math.sqrt(7.0) * c[3]


class SpiralDown(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.universe = universe(50).resolved()
        cls.gm = next(b.gm for b in cls.universe.bodies if b.name == "Moon")
        cls.model = cls.universe.model("field")
        cls.zonal = universe(3, 0).resolved().model("field")
        cls.axes = tr.moon_equator_axes(cls.universe, T0)
        radius, j2, j3 = zonals()
        bodies = tr.AveragedBodies(T0, center="moon", frame=cls.axes)
        averaged = tr.AveragedModel(
            mu=cls.gm, thrust=THRUST, exhaust=EXHAUST, j2=j2, j3=j3, radius=radius, bodies=bodies
        )
        x0 = tr.averaged_state(5000.0, 0.0, math.radians(90.0), 0.0, 0.0, MASS)
        cls.target = tr.TransferTarget(a=1838.0, e=0.0, i=math.radians(90.0))
        cls.setup = tr.TransferSetup(averaged, x0, cls.target, nodes=8, gauge=-1.0)  # down
        began = time.perf_counter()
        cls.design = tr.collocated_transfer(cls.setup, intervals=56)
        cls.design_seconds = time.perf_counter() - began
        cls.start = tr.coasting_state(cls.model, T0, x0, mu=cls.gm, axes=cls.axes)

    def flown(self, model):
        """The design's law flown in `model` from the osculating start: the arrival's mean a [km], e and i [deg]."""
        d = self.design
        began = time.perf_counter()
        start = tr.coasting_state(model, T0, self.setup.x0, mu=self.gm, axes=self.axes)
        flown = tr.fly_transfer(model, T0, start.x, self.setup, d.nodes, d.duration, axes=self.axes)
        mean = tr.coasting_mean(model, flown.end_epoch, flown.end, mu=self.gm, mass=flown.end_mass, axes=self.axes)
        el = tr.averaged_elements(mean)
        return el["a"], el["e"], math.degrees(el["i"]), time.perf_counter() - began, flown.steps

    def test_9_the_law_flown(self):
        # Test 9: the design converges; its law flown in the design's own forces arrives where the design does but for
        # the switch-on's eccentricity, 2 F / (m g) = 0.0031 at 5 000 km, grown by the Earth's pull to 0.0066; in
        # GL1800F 50 x 50 the field beyond J3 turns the plane by about half a degree (0.52 measured).
        d = self.design
        print(f"\n  9: designed in {self.design_seconds:.1f} s: {d.duration / 86400.0:.3f} days, "
              f"{d.propellant:.3f} kg, converged {d.converged}, {d.iterations} iterations")
        self.assertTrue(d.converged and d.met)
        for label, model, bound_i in (("zonals to J3", self.zonal, 0.01), ("50 x 50", self.model, 1.0)):
            a, e, i, seconds, steps = self.flown(model)
            print(f"  9: flown in {label} in {seconds:.1f} s ({steps} steps): the arrival's mean a {a - 1838.0:+.3f} km "
                  f"off, e {e:.5f}, i {i - 90.0:+.4f} deg off")
            self.assertLess(abs(a - 1838.0), 10.0)
            self.assertLess(e, 0.01)
            self.assertLess(abs(i - 90.0), bound_i)

    def test_10_solved_again(self):
        # Test 10: the design solved again by multiple shooting in GL1800F 50 x 50 with the Earth and the Sun: the
        # target met at its tolerances, the duration within a tenth of a day of the design's.
        d = self.design
        began = time.perf_counter()
        r = tr.full_shooting(
            self.model, T0, self.start.x, self.setup, d.nodes, d.duration, segments=12, stages=6, axes=self.axes,
            max_iterations=300,
        )  # fmt: skip
        seconds = time.perf_counter() - began
        p, f, g, h, k = r.arrival[:5]
        a, e, i = p / (1.0 - f * f - g * g), math.hypot(f, g), math.degrees(2.0 * math.atan(math.hypot(h, k)))
        print(f"\n  10: solved again in {seconds:.1f} s, {r.iterations} iterations, {r.stages} stages, stop {r.stop}: "
              f"{r.duration / 86400.0:.3f} days against the design's {d.duration / 86400.0:.3f}; a {a - 1838.0:+.4f} "
              f"km off, e {e:.2e}, i {i - 90.0:+.5f} deg off")
        self.assertTrue(r.met)
        self.assertLess(abs(a - 1838.0), 1e-3)
        self.assertLess(e, 1e-6)
        self.assertLess(abs(i - 90.0), 1e-4)
        self.assertLess(abs(r.duration - d.duration), 8640.0)


if __name__ == "__main__":
    unittest.main()
