# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Orbit determination from Python (spec 0015, increment 2): SP3-c files, fix sets, the simulator, the initial state
and estimate() against the C++ results' properties."""

import math
import os
import pathlib
import tempfile
import unittest

import numpy as np

import lunorbit

SOURCE = pathlib.Path(os.environ.get("LUNORBIT_SOURCE_DIR", pathlib.Path(__file__).resolve().parents[2]))
EXAMPLES = SOURCE / "examples"
LEO_DRAG = EXAMPLES / "leo_drag.yaml"


def record(kind, sat, x):
    return f"{kind}{sat:3}{x[0]:14.6f}{x[1]:14.6f}{x[2]:14.6f}{999999.999999:14.6f}\n"


def sp3_text():
    """Two epochs of L47 with positions and velocities (dm/s), epochs in UTC."""
    s = ("#cV2026  1  2  0  0  0.00000000       2 ORBIT IGS14 FIT  ESA \n"
         "## 2400 432000.00000000     1.00000000 61042 0.0000000000000\n"
         "+    1   L47\n"
         "++         0\n"
         "%c L  cc UTC ccc cccc cccc cccc cccc ccccc ccccc ccccc ccccc\n"
         "%c cc cc ccc ccc cccc cccc cccc cccc ccccc ccccc ccccc ccccc\n"
         "%f  0.0000000  0.000000000  0.00000000000  0.000000000000000\n"
         "%i    0    0    0    0      0      0      0      0         0\n")
    s += "*  2026  1  2  0  0  0.00000000\n"
    s += record("P", "L47", (6778.123456, -12.5, 0.000001))
    s += record("V", "L47", (-1234.567891, 47661.234567, 60090.000001))
    s += "*  2026  1  2  0  0 10.00000000\n"
    s += record("P", "L47", (6777.987654, 35.2, 60.1))
    s += record("V", "L47", (-1234.0, 47661.0, 60090.0))
    s += "EOF\n"
    return s


class Sp3(unittest.TestCase):
    def test_read(self):
        with tempfile.TemporaryDirectory() as d:
            path = pathlib.Path(d) / "orbit.sp3"
            path.write_text(sp3_text())
            f = lunorbit.od.Sp3File.load(path)
        self.assertTrue(f.velocities)
        self.assertEqual(f.version, "c")
        self.assertEqual(f.time_system, "UTC")
        self.assertEqual(f.frame, "IGS14")
        self.assertEqual([s.id for s in f.satellites], ["L47"])
        sat = f.satellite("L47")
        # UTC 2026-01-02 is GPS + 18 s.
        self.assertEqual(str(sat.epochs[0]), "2026-01-02T00:00:18 GPS")
        self.assertEqual(sat.epochs[1] - sat.epochs[0], 10.0)
        np.testing.assert_array_equal(sat.positions[1], [6777.987654, 35.2, 60.1])
        np.testing.assert_allclose(sat.velocities[0], [-0.1234567891, 4.7661234567, 6.0090000001], rtol=1e-15)
        fixes = sat.fixes(sigma_r=1e-3, sigma_v=1e-6)
        self.assertEqual(len(fixes), 2)
        self.assertEqual(fixes.sigma_r, 1e-3)
        np.testing.assert_array_equal(fixes.seconds(sat.epochs[0]), [0.0, 10.0])
        with self.assertRaises(lunorbit.Error):
            f.satellite("L48")
        with self.assertRaises(lunorbit.Error):
            lunorbit.od.Sp3File.load(pathlib.Path("no/such/file.sp3"))


class OrbitDetermination(unittest.TestCase):
    """A closed loop: the drag model of the guide with empirical accelerations; the truth with Cd 2.6."""

    @classmethod
    def setUpClass(cls):
        d = lunorbit.model.ModelDescription.read(LEO_DRAG.read_text(), file=str(LEO_DRAG))
        d.parameters.append(lunorbit.universe.Parameter(name="aT", value=0.0))
        d.dynamics.forces.append(lunorbit.universe.Empirical(body="Earth", along_track="aT"))
        cls.model = d.build(directory=EXAMPLES)
        d.parameters[0].value = 2.6  # Cd
        cls.truth = d.build(directory=EXAMPLES)
        cls.t0 = lunorbit.Epoch("2026-01-01T00:00:00 TDB")
        cls.t1 = cls.t0 + 3 * 3600.0
        cls.x0 = np.array([6778.137, 0.0, 0.0, 0.0, 4.766, 6.009])
        start = lunorbit.Epoch("2026-01-01T00:00:00 GPS")
        cls.epochs = [start + 30.0 * k for k in range(358)]  # TDB t0 + 51.2 s to t0 + 10761.2 s
        cls.exact = lunorbit.od.simulate_fixes(cls.truth, cls.t0, cls.x0, cls.epochs, velocities=False)
        cls.fixes = lunorbit.od.simulate_fixes(cls.truth, cls.t0, cls.x0, cls.epochs, sigma_r=2e-3, velocities=False,
                                               outlier_fraction=0.03, outlier_size=0.05, seed=7)

    def test_simulate_and_initial_state(self):
        self.assertEqual(len(self.fixes), len(self.epochs))
        self.assertIsNone(self.fixes.velocities)
        self.assertEqual(self.fixes.positions.shape, (len(self.epochs), 3))
        again = lunorbit.od.simulate_fixes(self.truth, self.t0, self.x0, self.epochs, sigma_r=2e-3, velocities=False,
                                           outlier_fraction=0.03, outlier_size=0.05, seed=7)
        np.testing.assert_array_equal(again.positions, self.fixes.positions)
        x = lunorbit.od.initial_state(self.model, self.exact, self.t0, refine=0.0)  # the polynomial alone
        self.assertLess(np.abs(x[:3] - self.x0[:3]).max(), 1e-3)
        self.assertLess(np.abs(x[3:] - self.x0[3:]).max(), 1e-5)
        refined = lunorbit.od.initial_state(self.model, self.fixes, self.t0)  # outliers, and Cd 2.2 against 2.6
        self.assertLess(np.linalg.norm(refined[:3] - self.x0[:3]), 5e-3)
        self.assertLess(np.linalg.norm(refined[3:] - self.x0[3:]), 1e-5)
        part = self.fixes.within(self.t0, self.t0 + 600.0)
        self.assertEqual(len(part), 19)  # TDB 51.2 s to 591.2 s

    def test_itrf_to_icrf(self):
        # The rotation against the simulator's noise-free fix (spec 0015 (2)) and the Earth's rotation rate.
        t = self.epochs[100].tdb()
        rotation, rate = lunorbit.model.itrf_to_icrf(self.truth, t)
        np.testing.assert_allclose(rotation @ rotation.T, np.eye(3), atol=1e-15)
        self.assertAlmostEqual((rotation.T @ rate)[1, 0], 7.292115e-5, delta=1e-10)
        x = lunorbit.model.propagate(self.truth, self.t0, self.x0, t, rtol=1e-13, atol=1e-13).x
        np.testing.assert_allclose(rotation.T @ x[:3], self.exact.positions[100], rtol=0.0, atol=1e-9)
        with self.assertRaises(lunorbit.Error):
            lunorbit.model.itrf_to_icrf(lunorbit.model.ModelDescription(
                bodies=[lunorbit.model.Body(name="Earth", naif_id=399, gm=398600.4415)],
                dynamics=lunorbit.model.Dynamics(center="Earth", forces=[lunorbit.universe.PointMass(body="Earth")])).build(), t)

    def test_estimate(self):
        outlier = np.linalg.norm(self.fixes.positions - self.exact.positions, axis=1) > 0.03
        od = lunorbit.od.estimate(self.model, self.t0, self.t1, self.fixes, estimated=["Cd"])
        self.assertEqual(od.columns, [f"x0[{i}]" for i in range(6)] + ["Cd"])
        np.testing.assert_array_equal(od.used, ~outlier)
        self.assertEqual(od.edited, int(outlier.sum()))
        self.assertTrue(4.0 <= od.edit_threshold < 4.5)
        self.assertLess(abs(od.parameters["Cd"][0] - 2.6), 4 * od.sigma[6])
        self.assertLess(np.abs((od.x0 - self.x0) / od.sigma[:6]).max(), 4.0)
        self.assertEqual(od.residuals.shape, (len(self.epochs), 6))
        self.assertEqual(od.residuals_rtn.shape, (len(self.epochs), 3))
        np.testing.assert_array_equal(od.residuals[:, 3:], 0.0)
        self.assertLess(abs(od.rms - 1.0), 0.15)
        self.assertEqual(od.measurements, 3 * (len(self.epochs) - od.edited))
        self.assertEqual(len(od.history), od.iterations)
        np.testing.assert_allclose(np.diag(od.correlations), 1.0)
        np.testing.assert_array_equal(od.state(self.t0), od.x0)
        # Without editing, the outliers stay in.
        raw = lunorbit.od.estimate(self.model, self.t0, self.t1, self.fixes, x0=od.x0, estimated=["Cd"], edit=0.0)
        self.assertEqual(raw.edited, 0)
        self.assertTrue(math.isinf(raw.edit_threshold))
        self.assertGreater(raw.rms, 2.0)

    def test_segments_and_a_priori(self):
        od = lunorbit.od.estimate(self.model, self.t0, self.t1, self.fixes,
                                  estimated=["Cd", lunorbit.od.Estimated("aT", per_segment=True, sigma=1e-8)],
                                  segment_length=5400.0, method="stormer_cowell")
        self.assertEqual(od.columns[6:], ["Cd", "aT[0]", "aT[1]"])
        self.assertEqual(od.parameters["aT"].shape, (2,))
        self.assertLess(np.abs(od.parameters["aT"]).max(), 4 * 1e-8)
        x0_sigma = np.array([1.0, 1.0, 1.0, 1e-3, 1e-3, 1e-3])
        tight = lunorbit.od.estimate(self.model, self.t0, self.t1, self.fixes, x0=self.x0, x0_sigma=x0_sigma)
        self.assertEqual(tight.columns, [f"x0[{i}]" for i in range(6)])

    def test_a_parameters_own_steps(self):
        # Spec 0015 (4a): Cd in steps of an hour and a half over half-hour segments.
        cd = lunorbit.od.Estimated("Cd", per_segment=True, step=5400.0)
        self.assertEqual(cd.step, 5400.0)
        od = lunorbit.od.estimate(self.model, self.t0, self.t1, self.fixes, estimated=[cd],
                                  segment_length=1800.0, method="stormer_cowell")
        self.assertEqual(list(od.steps["Cd"]), [0, 0, 0, 1, 1, 1])
        self.assertEqual(od.columns[6:], ["Cd[0]", "Cd[1]"])
        self.assertEqual(od.parameters["Cd"].shape, (2,))
        with self.assertRaisesRegex(Exception, "needs per_segment"):
            lunorbit.od.estimate(self.model, self.t0, self.t1, self.fixes,
                                 estimated=[lunorbit.od.Estimated("Cd", step=5400.0)])

    def test_antenna(self):
        """Spec 0015 test 14: fixes with an antenna offset in RTN; radial and cross-track estimated, along-track known."""
        o = np.array([0.15e-3, 0.30e-3, -0.10e-3])
        fixes = lunorbit.od.simulate_fixes(self.truth, self.t0, self.x0, self.epochs, velocities=False, antenna=o)
        fixes = lunorbit.od.FixSet(fixes.epochs, fixes.positions, sigma_r=1e-3)
        od = lunorbit.od.estimate(self.truth, self.t0, self.t1, fixes, x0=self.x0, estimated=["Cd"],
                                  antenna=np.array([0.0, o[1], 0.0]), estimate_antenna="RN", rtol=1e-13, atol=1e-13)
        self.assertEqual(od.columns[-2:], ["antenna[R]", "antenna[N]"])
        np.testing.assert_allclose(od.antenna, o, atol=1e-9)
        np.testing.assert_allclose(od.parameters["antenna"], o, atol=1e-9)
        known = lunorbit.od.estimate(self.truth, self.t0, self.t1, fixes, x0=self.x0, estimated=["Cd"], antenna=o)
        np.testing.assert_array_equal(known.antenna, o)
        self.assertNotIn("antenna", known.parameters)
        with self.assertRaises(lunorbit.Error):
            lunorbit.od.estimate(self.truth, self.t0, self.t1, fixes, x0=self.x0, estimate_antenna="RX")

    def test_manoeuvre(self):
        """Spec 0019 test 7: a manoeuvre estimated where there is none, and one applied as given."""
        jump = self.t0 + 5400.0
        od = lunorbit.od.estimate(self.model, self.t0, self.t1, self.fixes, x0=self.x0, estimated=["Cd"],
                                  manoeuvres=[lunorbit.od.Manoeuvre(jump)])
        self.assertEqual(od.columns[-3:], ["dv[0][R]", "dv[0][T]", "dv[0][N]"])
        self.assertEqual(od.boundaries, [jump])
        self.assertEqual(len(od.segments), 2)
        self.assertEqual(od.segments[0].end, jump)
        m = od.manoeuvres[0]
        self.assertTrue(m.estimated)
        self.assertLess(np.abs(m.delta_v / m.sigma).max(), 4.0)
        np.testing.assert_array_equal(m.significance, np.abs(m.delta_v) / m.sigma)
        known = lunorbit.od.estimate(self.model, self.t0, self.t1, self.fixes, x0=self.x0, estimated=["Cd"], edit=0.0,
                                     manoeuvres=[lunorbit.od.Manoeuvre(jump, delta_v=np.array([0.0, 1e-5, 0.0]), estimated=False)])
        self.assertFalse(known.manoeuvres[0].estimated)
        self.assertEqual(len(known.columns), 7)
        self.assertGreater(known.rms, 3.0 * od.rms)  # a 1 cm/s jump that did not happen, no editing
        with self.assertRaisesRegex(lunorbit.Error, "inside the arc"):
            lunorbit.od.estimate(self.model, self.t0, self.t1, self.fixes, x0=self.x0, manoeuvres=[lunorbit.od.Manoeuvre(self.t1)])
        # Spec 0019 revision 4: the burn's mass change, as reported or from the specific impulse.
        self.assertEqual((m.mass, m.delta_mass), (0.0, 0.0))  # none modelled
        reported = lunorbit.od.Manoeuvre(jump, delta_v=np.array([0.0, 1e-5, 0.0]), estimated=False, delta_mass=-2.5)
        self.assertEqual((reported.delta_mass, reported.specific_impulse), (-2.5, 0.0))
        lighter = lunorbit.od.estimate(self.model, self.t0, self.t1, self.fixes, x0=self.x0, estimated=["Cd"], edit=0.0,
                                       manoeuvres=[reported]).manoeuvres[0]
        self.assertAlmostEqual(lighter.delta_mass, -2.5, places=12)
        self.assertGreater(lighter.mass, 0.0)
        rocket = lunorbit.od.estimate(self.model, self.t0, self.t1, self.fixes, x0=self.x0, estimated=["Cd"], edit=0.0,
                                      manoeuvres=[lunorbit.od.Manoeuvre(jump, delta_v=np.array([0.0, 1e-5, 0.0]), estimated=False,
                                                                 specific_impulse=220.0)]).manoeuvres[0]
        before = lighter.mass + 2.5
        self.assertAlmostEqual(rocket.mass, before * np.exp(-1e-5 / (9.80665e-3 * 220.0)), places=9)
        with self.assertRaisesRegex(lunorbit.Error, "not both"):
            lunorbit.od.estimate(self.model, self.t0, self.t1, self.fixes, x0=self.x0,
                                 manoeuvres=[lunorbit.od.Manoeuvre(jump, delta_mass=-1.0, specific_impulse=220.0)])

    def test_x0_covariance(self):
        """Spec 0018 test 15: a full a priori covariance of x0 (a diagonal one equals x0_sigma)."""
        sigma = np.array([0.5, 0.5, 0.5, 5e-4, 5e-4, 5e-4])
        a = lunorbit.od.estimate(self.model, self.t0, self.t1, self.fixes, x0=self.x0, x0_sigma=sigma, estimated=["Cd"])
        b = lunorbit.od.estimate(self.model, self.t0, self.t1, self.fixes, x0=self.x0, x0_covariance=np.diag(sigma ** 2),
                                 estimated=["Cd"])
        np.testing.assert_allclose(b.q, a.q, rtol=1e-10, atol=1e-12)
        np.testing.assert_allclose(b.covariance, a.covariance, rtol=1e-9)
        with self.assertRaisesRegex(lunorbit.Error, "one or the other"):
            lunorbit.od.estimate(self.model, self.t0, self.t1, self.fixes, x0=self.x0, x0_sigma=sigma,
                                 x0_covariance=np.diag(sigma ** 2))

    def test_fixes_file(self):
        """Spec 0018 test 4: the fixes written and read back give the result of the FixSet itself."""
        exact = lunorbit.od.FixSet(self.exact.epochs, self.exact.positions, sigma_r=2e-3)
        with tempfile.TemporaryDirectory() as d:
            path = pathlib.Path(d) / "fixes.csv"
            exact.save(path)
            text = path.read_text()
            self.assertTrue(text.startswith("# fixes\n# frame: ITRF\n"))
            self.assertIn("epoch,x,y,z\n2026-01-01T00:00:00 GPS,", text)
            back = lunorbit.od.FixSet.load(path, sigma_r=2e-3)
        self.assertEqual(len(back), len(exact))
        self.assertEqual(back.epochs[-1], exact.epochs[-1])
        np.testing.assert_allclose(back.positions, exact.positions, rtol=0, atol=1e-9)
        a = lunorbit.od.estimate(self.truth, self.t0, self.t1, exact, x0=self.x0, estimated=["Cd"])
        b = lunorbit.od.estimate(self.truth, self.t0, self.t1, back, x0=self.x0, estimated=["Cd"])
        self.assertLess(np.abs(a.q - b.q).max(), 1e-7)
        with self.assertRaisesRegex(lunorbit.Error, "cannot open"):
            lunorbit.od.FixSet.load("/nonexistent/fixes.csv", sigma_r=1e-3)

    def test_errors(self):
        with self.assertRaises(lunorbit.Error) as e:
            lunorbit.od.estimate(self.model, self.t0, self.t1, self.fixes, estimated=["Cx"])
        self.assertIn("'Cx' is not a parameter of the model", str(e.exception))
        with self.assertRaises(lunorbit.Error) as e:
            lunorbit.od.estimate(self.model, self.t0, self.t1, self.fixes, boundaries=[self.t0 + 3600.0],
                                 segment_length=5400.0)
        self.assertIn("give boundaries or segment_length, not both", str(e.exception))
        with self.assertRaises(lunorbit.Error) as e:
            lunorbit.od.estimate(self.model, self.t0, self.t0 + 3600.0, self.fixes)
        self.assertIn("is outside the arc", str(e.exception))
        with self.assertRaises(lunorbit.Error):
            lunorbit.od.FixSet(self.epochs[:2], np.zeros((3, 3)), sigma_r=1e-3)


if __name__ == "__main__":
    unittest.main()
