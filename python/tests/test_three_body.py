# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""lunorbit.three_body (spec 0033 increments 33.1 to 33.7): the system of a three-body dynamics, the libration points, the
linear modes, the Lyapunov and halo guesses; the correction in half a revolution and in a whole one, the monodromy
matrix and the stability; continuation, families and drafts as files; against JPL's Three-Body Periodic Orbits
catalogue and the 9:2 NRHO's data sheet (spec 0033 section 5, tests 1 to 13). The transition to the ephemeris model
(spec 0034 increments 34.4 and 34.5): the bodies' states against SPICE's, the 9:2 NRHO in the ephemerides against Lee's
15-year NRHO over its first year (spec 0034 tests 5 to 7)."""

import math
import os
import pathlib
import re
import tempfile
import unittest

import numpy as np

import lunorbit
from lunorbit import Epoch
from lunorbit import problem as pb
from lunorbit import three_body as tb
from lunorbit.universe import Axes, Universe

SOURCE = pathlib.Path(os.environ.get("LUNORBIT_SOURCE_DIR", pathlib.Path(__file__).resolve().parents[2]))
# The lunar work's ephemerides, DE440, and GL1800F to degree 200 beside EIGEN-5C (spec 0035).
DE440S = pathlib.Path(os.environ.get("LUNORBIT_DE440S", SOURCE / "oracle" / "cache" / "de440s.bsp"))
GM_DE440 = SOURCE / "oracle" / "cache" / "gm_de440.tpc"
BODY_STATES = SOURCE / "oracle" / "independent" / "data" / "body_state_reference.txt"
LEE_NRHO = SOURCE / "oracle" / "independent" / "data" / "lee_nrho_reference.txt"
GL1800F = SOURCE / "oracle" / "cache" / "gl1800f_200_sha.tab"
J2000 = Epoch("2000-01-01T12:00:00 TDB")

# The Earth and the Moon in JPL's catalogue's units (examples/scenario/cr3bp/universe.yaml): l* 389 703.264829278 km,
# t* 382 981.289129055 s, mu 1.215058560962404e-02.
UNIVERSE = """schema_version: 1
kind: universe
name: earth-moon-cr3bp
bodies:
  - name: Earth
    gm: 398600.4328969395 km^3/s^2
  - name: Moon
    gm: 4902.800582147767 km^3/s^2
  - name: EMB
    naif_id: 3
spacecraft:
  - name: probe
axes:
  - name: earth_moon
    type: rotating
    body: Earth
    secondary: Moon
dynamics:
  - name: lunar
    center: EMB
    forces:
      - type: cr3bp
        body: Earth
        secondary: Moon
        distance: 389703.264829278 km
        epoch: 2026-01-01T00:00:00 TDB
"""
MU = 1.215058560962404e-02
LENGTH = 389703.264829278
TIME = 382981.289129055


def system() -> tb.System:
    return tb.System.of(Universe.read(UNIVERSE).resolved())


class System(unittest.TestCase):
    def test_units(self):
        # (1): JPL's units from the bodies' gm and their distance.
        s = system()
        self.assertEqual((s.dynamics, s.center, s.axes, s.primary, s.secondary, s.spacecraft),
                         ("lunar", "EMB", "earth_moon", "Earth", "Moon", "probe"))
        self.assertAlmostEqual(s.mu, MU, delta=1e-16)
        self.assertEqual(s.length, LENGTH)
        self.assertLess(abs(s.time / TIME - 1.0), 1e-14)
        state = np.array([LENGTH, -LENGTH / 2.0, 0.25 * LENGTH, 0.1, 0.2, -0.3])
        np.testing.assert_allclose(s.to_km(s.to_nd(state)), state, rtol=1e-15)
        self.assertAlmostEqual(s.to_nd(state)[3], 0.1 * TIME / LENGTH, delta=1e-15)

    def test_without_a_spacecraft(self):
        # A universe without one: the system has none, and flies the same.
        alone = tb.System.of(Universe.read(UNIVERSE.replace("spacecraft:\n  - name: probe\n", "")).resolved())
        self.assertEqual(alone.spacecraft, "")
        state = np.array([0.8 * LENGTH, 0.0, 0.0, 0.0, 0.2, 0.0])
        np.testing.assert_array_equal(tb.fly(alone, state, 86400.0), tb.fly(system(), state, 86400.0))
        with self.assertRaisesRegex(ValueError, "spacecraft 'probe': not in the universe"):
            tb.System.of(alone.universe, spacecraft="probe")

    def test_libration_points(self):
        # Test 1: the points' C in JPL's units; each at rest in the engine's CR3BP for a day.
        s = system()
        points = tb.libration_points(s.mu)
        for c, expected in zip([tb.jacobi(p, s.mu) for p in points], [3.18834, 3.17216, 3.01215, 2.98800, 2.98800]):
            self.assertAlmostEqual(c, expected, delta=1e-5)
        for i, p in enumerate(s.libration_points()):
            with self.subTest(point=f"L{i + 1}"):
                end = tb.fly(s, np.concatenate([p, np.zeros(3)]), 86400.0)
                self.assertLess(np.linalg.norm(end[:3] - p), 1e-6)
                self.assertLess(np.linalg.norm(end[3:]), 1e-12)

    def test_linear_modes(self):
        # Test 2: the L1 multiplier, the smallest JPL L1 Lyapunov orbit's 2675.42; (3)'s roots satisfy the
        # characteristic equation lambda^4 + (2 - c2) lambda^2 + (1 + 2 c2)(1 - c2) = 0 at lambda and i omega_p.
        m = tb.linear_modes(MU, 1)
        self.assertAlmostEqual(m.multiplier, 2675.42, delta=0.01)
        for root in (m.exponent, 1j * m.in_plane):
            residual = root**4 + (2.0 - m.c2) * root**2 + (1.0 + 2.0 * m.c2) * (1.0 - m.c2)
            self.assertLess(abs(residual), 1e-12 * m.c2**2)
        self.assertAlmostEqual(m.vertical, math.sqrt(m.c2), delta=1e-15)
        with self.assertRaisesRegex(ValueError, "L4: a collinear point is L1, L2 or L3"):
            tb.linear_modes(MU, 4)

    def test_errors(self):
        two_body = UNIVERSE[: UNIVERSE.index("dynamics:")] + (
            "dynamics:\n  - name: lunar\n    center: Earth\n    forces:\n"
            "      - type: point_mass\n        body: Earth\n")
        u = Universe.read(two_body)
        with self.assertRaisesRegex(ValueError, "dynamics 'lunar': no cr3bp or bicircular force"):
            tb.System.of(u)
        u = Universe.read(UNIVERSE.replace(
            "axes:\n  - name: earth_moon\n    type: rotating\n    body: Earth\n    secondary: Moon\n", ""))
        with self.assertRaisesRegex(ValueError, "no axes turn with Earth and Moon: add axes of type rotating"):
            tb.System.of(u)
        with self.assertRaisesRegex(ValueError, "dynamics 'cr3bp': not in the universe \\(lunar\\)"):
            tb.System.of(Universe.read(UNIVERSE), dynamics="cr3bp")


class Orbits(unittest.TestCase):
    def test_smallest_lyapunov(self):
        # Test 3: JPL's smallest L1 Lyapunov orbit (2.43 km from L1) from (4) at its x, corrected with x held.
        s = system()
        x, vy, period, c = 0.8369088873430947, 5.2232242080210143e-5, 2.691579556792, 3.188341115461
        guess = tb.lyapunov_guess(s, 1, (tb.linear_modes(s.mu, 1).x - x) * LENGTH)
        self.assertLess(abs(guess.period / s.time - period), 1e-8)
        orbit = tb.correct(s, guess, fix="x")
        nd = orbit.state_nd
        self.assertTrue(orbit.planar)
        self.assertEqual(nd[0], s.to_nd(guess.state)[0])
        self.assertLess(abs(nd[4] / vy - 1.0), 1e-6)
        self.assertLess(abs(orbit.period_nd - period), 1e-9)
        self.assertLess(abs(orbit.jacobi - c), 1e-9)
        stability = tb.stability(orbit)
        self.assertLess(abs(stability.index / 1337.710335 - 1.0), 1e-6)
        self.assertFalse(stability.stable)

    def test_lyapunov_at_jacobi(self):
        # Test 4: JPL's L1 Lyapunov orbit at C 3.15001683280912 (spec 0032 increment 6.15's), from 0.1 % off.
        s = system()
        x, vy, period, c = 0.81596252146384562, 0.20722124749217649, 2.8447547942812985, 3.15001683280912
        orbit = tb.correct(s, s.to_km([x * 1.001, 0.0, 0.0, 0.0, vy * 0.999, 0.0]), jacobi=c)
        nd = orbit.state_nd
        self.assertLess(abs(nd[0] - x), 1e-9)
        self.assertLess(abs(nd[4] - vy), 1e-9)
        self.assertLess(abs(orbit.period_nd - period), 1e-9)
        self.assertLess(abs(orbit.jacobi - c), 1e-12)
        m = tb.monodromy(orbit)
        self.assertLess(abs(np.linalg.det(m) - 1.0), 1e-6)
        stability = tb.stability(m)
        self.assertLess(abs(stability.index / 939.039374736312 - 1.0), 1e-8)
        # Past the halo bifurcation the out-of-plane pair is real (spec 0032 increment 6.17).
        self.assertIsInstance(stability.indices[1], float)
        self.assertGreater(stability.indices[1], 1.0)
        np.testing.assert_allclose(stability.trivial, [1.0, 1.0], atol=1e-4)

    def test_nrho(self):
        # Test 5: the 9:2 NRHO, corrected at its period from JPL's nearest member: the data sheet's state, radii,
        # multipliers, index and Broucke's (alpha, beta).
        s = system()
        seed = s.to_km([1.0196625817475922, 0.0, -0.18041918731575562, 0.0, -0.09805982467069076, 0.0])
        period = 1.480456943704473
        orbit = tb.correct(s, seed, period=period * s.time)
        nd = orbit.state_nd
        np.testing.assert_allclose(nd[[0, 2, 4]], [1.019698684041988, -0.180445679421909, -0.098140236669680],
                                   atol=1e-9, rtol=0)
        self.assertLess(abs(orbit.period_nd - period), 1e-9)
        self.assertLess(abs(orbit.jacobi - 3.048870759443), 1e-9)
        self.assertAlmostEqual(orbit.nearest, 2936.1, delta=0.1)
        self.assertAlmostEqual(orbit.farthest, 71407.2, delta=0.1)
        self.assertEqual(orbit.distances[0], orbit.farthest)  # from the apolune
        self.assertEqual(orbit.branch, "southern")
        self.assertAlmostEqual(orbit.crossing[0] / LENGTH, 0.98744, delta=1e-5)  # the perilune, over the north
        self.assertGreater(orbit.crossing[2], 0.0)
        stability = tb.stability(orbit)
        self.assertAlmostEqual(stability.index, 1.2564, delta=1e-4)
        self.assertAlmostEqual(stability.indices[0], -1.2564, delta=1e-4)
        self.assertAlmostEqual(stability.indices[1], 0.7056, delta=1e-4)
        real = sorted(w.real for w in stability.multipliers if abs(w.imag) < 1e-9)
        self.assertAlmostEqual(real[0], -2.0171, delta=1e-4)
        self.assertAlmostEqual(real[1], -0.4958, delta=1e-4)
        np.testing.assert_allclose(stability.broucke, [1.1017, -1.5460], atol=1e-4)

    def test_correct_errors(self):
        s = system()
        guess = s.to_km([0.816, 0.0, 0.0, 0.0, 0.207, 0.0])
        with self.assertRaisesRegex(ValueError, "one of fix, jacobi, period or linear"):
            tb.correct(s, guess)
        with self.assertRaisesRegex(ValueError, "one of fix, jacobi, period or linear"):
            tb.correct(s, guess, fix="x", jacobi=3.15)
        with self.assertRaisesRegex(ValueError, "fix 'z' is not one of x, vy"):
            tb.correct(s, guess, fix="z")
        with self.assertRaisesRegex(ValueError, "the closed revolution needs the guess's period"):
            tb.correct(s, guess, jacobi=3.15, form="closed")
        with self.assertRaisesRegex(ValueError, "form 'whole' is not one of half, closed"):
            tb.correct(s, guess, jacobi=3.15, form="whole")
        lyapunov = tb.seed(s, "lyapunov", 1, jacobi=3.15)
        # No orbit of the family has C 3.9 (above L1's 3.188): stopped with the worst row, or another orbit found.
        with self.assertRaisesRegex(tb.NotConverged, "correct: stopped \\(.*\\) after [0-9]+ iterations, the worst row "
                                    "constraints.jacobi at"):
            tb.correct(s, lyapunov, jacobi=3.9, max_iterations=1)
        with self.assertRaisesRegex(tb.NotConverged, "the solve went to another orbit, of period .* the guess's 2.8"):
            tb.correct(s, lyapunov, jacobi=3.9)

    def test_vertical_orbit_errors(self):
        # Test 10: what the correction refuses for an orbit that is not perpendicular to the x-z plane at its start.
        s = system()
        state, period, c = s.to_km(VERTICAL[0]), VERTICAL[1] * s.time, VERTICAL[2]
        with self.assertRaisesRegex(ValueError, "not perpendicular to the x-z plane .* and has no period"):
            tb.correct(s, state, jacobi=c)
        with self.assertRaisesRegex(ValueError, "the half revolution starts perpendicular"):
            tb.correct(s, tb.Guess(state, period), jacobi=c, form="half")
        with self.assertRaisesRegex(ValueError, "fix 'z' is not one of x, y, vx, vy, vz: the closed form holds z"):
            tb.correct(s, tb.Guess(state, period), fix="z")
        # Half the period: the orbit is back on the axis there, its vz turned round.
        with self.assertRaisesRegex(tb.NotConverged, "no closed orbit from this guess: the revolution starts at vz "):
            tb.correct(s, tb.Guess(state, period / 2.0), jacobi=c)


# JPL's L1 vertical orbit, the seed file's member 32: its state at the Earth-Moon axis, period, C and stability index.
VERTICAL = ([0.8809134889605299, 0.0, 0.0, 0.0, -0.14219836137301695, -0.8346289429992804], 6.030710530185258,
            2.49870252654756, 194.171251771278)


class Halo(unittest.TestCase):
    def test_richardson(self):
        # (8), (9): the linear part is (3)'s; at A_z = 0 the in-plane amplitude is the bifurcation's (11).
        for point in (1, 2):
            r = tb.richardson(MU, point)
            m = tb.linear_modes(MU, point)
            self.assertLess(abs(r.c2 / m.c2 - 1.0), 1e-14)
            self.assertLess(abs(r.lam / m.in_plane - 1.0), 1e-14)
            self.assertLess(abs(r.k / m.kappa - 1.0), 1e-14)
            self.assertAlmostEqual(r.amplitude_x(0.0) ** 2, -r.delta / r.l1, delta=1e-15)
        with self.assertRaisesRegex(ValueError, "L3: Richardson's halo is about L1 or L2"):
            tb.richardson(MU, 3)

    def test_halo_guesses(self):
        # Test 6: the guesses about L1 and L2 corrected with z held; the branches (the sign of the crossing farther from
        # the plane) mirror each other; near A_z = 0 the orbits' C are the notes' bifurcations' (3.1743 and 3.1521).
        s = system()
        for point, az, iterations, dx, dvy in ((1, 10000.0, 4, 220.0, 1.0), (1, 30000.0, 4, 920.0, 5.5),
                                                (2, 10000.0, 5, 540.0, 3.0), (2, 30000.0, 8, 3030.0, 12.0)):
            with self.subTest(point=point, az=az):
                guess = tb.halo_guess(s, point, az)
                south = tb.correct(s, guess, fix="z")
                self.assertLessEqual(south.iterations, iterations)
                self.assertLess(abs(south.state[0] - guess.state[0]), dx)
                self.assertLess(abs(south.state[4] - guess.state[4]), dvy * 1e-3)
                self.assertEqual(south.branch, "southern")
                # About L1 the start is the crossing farther from the plane, about L2 the other one.
                self.assertEqual(south.state[2] < 0.0, point == 1)
                north = tb.correct(s, tb.halo_guess(s, point, az, "northern"), fix="z")
                self.assertEqual(north.branch, "northern")
                np.testing.assert_allclose(north.state * [1, 1, -1, 1, 1, -1], south.state, rtol=0, atol=1e-6)
                self.assertLess(abs(north.period / south.period - 1.0), 1e-12)
        for point, c in ((1, 3.1743), (2, 3.1521)):
            orbit = tb.correct(s, tb.halo_guess(s, point, 1000.0), fix="z")
            self.assertAlmostEqual(orbit.jacobi, c, delta=1e-4)
        with self.assertRaisesRegex(ValueError, "branch 'east' is 'southern' or 'northern'"):
            tb.halo_guess(s, 1, 1000.0, "east")


T_92 = 1.480456943704473  # the 9:2 NRHO's period in JPL's units


class Families(unittest.TestCase):
    def test_l1_lyapunov_family(self):
        # Test 7: the L1 Lyapunov family from the smallest JPL member to C 3.15 meets the member of test 4; its halo
        # bifurcation at the notes' C 3.1743.
        s = system()
        x = 0.8369088873430947
        start = tb.correct(s, tb.lyapunov_guess(s, 1, (tb.linear_modes(s.mu, 1).x - x) * LENGTH), fix="x")
        family = tb.continue_family(start, 40, bounds={"jacobi": (3.15, None)}, stability=True)
        self.assertEqual(family.stop.split(" ")[0], "jacobi")
        c = family.values("jacobi")
        self.assertTrue(np.all(np.diff(c) < 0.0))
        self.assertLess(c[-1], 3.15)
        jpl = tb.correct(s, family.members[-2], jacobi=3.15001683280912)
        self.assertLess(abs(jpl.state_nd[0] - 0.81596252146384562), 1e-12)
        self.assertLess(abs(jpl.state_nd[4] - 0.20722124749217649), 1e-12)
        self.assertEqual([e.kind for e in family.events], ["bifurcation"])
        event = family.events[0]
        self.assertAlmostEqual(event.orbit.jacobi, 3.1743, delta=1e-4)
        self.assertLess(abs(tb.stability(event.orbit).indices[event.index] - 1.0), 1e-4)

    def test_l2_southern_halo_to_the_nrho(self):
        # Test 7: the L2 Lyapunov family's halo bifurcation at C 3.1521; the southern halo family from it, through its
        # fold at C 3.0152 (where an index passes 1 and, a step on, -1), to the 9:2 NRHO of test 5.
        s = system()
        lyapunov = tb.continue_family(tb.correct(s, tb.lyapunov_guess(s, 2, 1000.0), fix="x"), 40,
                                      bounds={"jacobi": (3.14, None)}, stability=True)
        bifurcation = [e for e in lyapunov.events if e.kind == "bifurcation"]
        self.assertEqual(len(bifurcation), 1)
        self.assertAlmostEqual(bifurcation[0].orbit.jacobi, 3.1521, delta=1e-4)
        halo = tb.out_of_plane(bifurcation[0].orbit, 1000.0, "southern")
        self.assertEqual(halo.branch, "southern")
        family = tb.continue_family(halo, 200, bounds={"period": (T_92 * s.time, None)}, stability=True)
        self.assertEqual(family.stop.split(" ")[0], "period")
        self.assertTrue(all(m.branch == "southern" for m in family.members))
        kinds = [e.kind for e in family.events]
        self.assertEqual(kinds, ["bifurcation", "fold", "period doubling"])
        fold = family.events[1].orbit
        self.assertAlmostEqual(fold.jacobi, 3.0152, delta=1e-4)
        self.assertLess(fold.jacobi, family.values("jacobi").min())
        nrho = tb.correct(s, family.members[-1], period=T_92 * s.time)
        apolune = s.to_nd(nrho.crossing)
        np.testing.assert_allclose(apolune[[0, 2, 4]], [1.019698684041988, -0.180445679421909, -0.098140236669680],
                                   atol=1e-9, rtol=0)
        self.assertAlmostEqual(nrho.nearest, 2936.1, delta=0.1)

    def test_natural_parameter(self):
        # The natural parameter C stepped by -0.005 (held there by max_step) from test 4's orbit: every member at its C.
        s = system()
        start = tb.correct(s, s.to_km([0.81596252146384562, 0.0, 0.0, 0.0, 0.20722124749217649, 0.0]),
                           jacobi=3.15001683280912)
        family = tb.continue_family(start, 4, step=-0.005, parameter="jacobi", max_step=0.005)
        self.assertEqual(family.stop, "4 members")
        np.testing.assert_allclose(np.diff(family.values("jacobi")), -0.005, atol=1e-12)
        with self.assertRaisesRegex(ValueError, "'energy' is not one of x, y, z, vx, vy, vz, jacobi, period"):
            tb.continue_family(start, 4, parameter="energy")
        with self.assertRaisesRegex(ValueError, "branch 'up' is 'southern' or 'northern'"):
            tb.out_of_plane(start, 1000.0, "up")

    def test_files(self):
        # Test 8: a family written and read back to the same values.
        s = system()
        start = tb.correct(s, tb.halo_guess(s, 1, 10000.0), fix="z")
        family = tb.continue_family(start, 3, stability=True)
        with tempfile.TemporaryDirectory() as directory:
            path = pathlib.Path(directory) / "halo.csv"
            tb.write_family(family, path)
            table = tb.read_family(path)
        self.assertEqual(table.header["secondary"], "Moon")
        self.assertEqual(float(table.header["mu"]), s.mu)
        self.assertEqual(float(table.header["length_km"]), s.length)
        np.testing.assert_array_equal(table.columns["jacobi"], family.values("jacobi"))
        np.testing.assert_array_equal(table.columns["z_km"], family.values("z"))
        np.testing.assert_array_equal(table.columns["period"], family.values("period") / s.time)
        np.testing.assert_array_equal(table.columns["nu1"], [st.indices[0] for st in family.stabilities])


class Closed(unittest.TestCase):
    """The closed revolution (4.1, increment 33.7)."""

    def test_every_family(self):
        # Test 10: the first, the last and a middle member of each of JPL's 42 families, corrected at their C: JPL's
        # orbit again, in the form that suits it.
        s = system()
        forms = {}
        for f in tb.catalogue().families:
            for k in (0, len(f.index) // 2, len(f.index) - 1):
                with self.subTest(family=f.name, member=int(f.index[k])):
                    guess = tb.Guess(s.to_km(f.states[k]), float(f.period[k]) * s.time)
                    orbit = tb.correct(s, guess, jacobi=float(f.jacobi[k]))
                    self.assertLess(abs(orbit.period_nd / f.period[k] - 1.0), 1e-8)
                    np.testing.assert_allclose(orbit.state_nd, f.states[k], rtol=0, atol=1e-7)
                    self.assertLess(abs(orbit.jacobi - f.jacobi[k]), 1e-9)
                    self.assertLess(orbit.residual, 1e-9)
                    if f.family in ("halo", "butterfly", "dragonfly"):
                        self.assertEqual(orbit.branch, {"N": "northern", "S": "southern"}[f.branch])
                    forms.setdefault(f.family, set()).add(orbit.form)
        for family in ("vertical", "axial", "short", "longp"):
            self.assertEqual(forms[family], {"closed"}, family)
        for family in ("lyapunov", "halo", "dro"):
            self.assertEqual(forms[family], {"half"}, family)

    def test_from_a_poor_guess(self):
        # Test 10: 0.1 % off in every component and the period.
        s = system()
        off = np.array([1.0, -1.0, 1.0, 1.0, -1.0, 1.0]) * 1e-3
        guess = tb.Guess(s.to_km(np.array(VERTICAL[0]) * (1.0 + off)), VERTICAL[1] * 1.001 * s.time)
        orbit = tb.correct(s, guess, jacobi=VERTICAL[2])
        self.assertEqual((orbit.form, orbit.section, orbit.branch), ("closed", "z", None))
        np.testing.assert_allclose(orbit.state_nd, VERTICAL[0], rtol=0, atol=1e-11)
        self.assertLess(abs(orbit.period_nd - VERTICAL[1]), 1e-11)
        self.assertLess(abs(tb.stability(orbit).index / VERTICAL[3] - 1.0), 1e-8)
        # As far above the Moon's plane as below, and back at the start's distance from the Moon half a period later.
        self.assertAlmostEqual(orbit.distances[0], orbit.distances[1], delta=1e-5)

    def test_against_the_half(self):
        # Test 11: the 9:2 NRHO and the L1 Lyapunov orbit at C 3.15 in both forms: the same orbit, the same tangent.
        s = system()
        nrho = {"period": T_92 * s.time}
        lyapunov = {"jacobi": 3.15001683280912}
        for guess, held in ((tb.seed(s, "halo", 2, "southern", **nrho), nrho),
                            (tb.seed(s, "lyapunov", 1, **lyapunov), lyapunov)):
            with self.subTest(held=held):
                half = tb.correct(s, guess, **held)
                closed = tb.correct(s, half, form="closed", **held)
                self.assertEqual((half.form, closed.form, closed.section), ("half", "closed", "y"))
                np.testing.assert_allclose(closed.state_nd, half.state_nd, rtol=0, atol=1e-11)
                self.assertLess(abs(closed.period / half.period - 1.0), 1e-11)
                self.assertLess(abs(tb.stability(closed).index / tb.stability(half).index - 1.0), 1e-7)
                self.assertAlmostEqual(closed.nearest, half.nearest, delta=1e-5)
                self.assertAlmostEqual(closed.farthest, half.farthest, delta=1e-5)
                a = tb.continue_family(half, 1, step=0.5).members[1]
                b = tb.correct(s, tb.continue_family(closed, 1, step=0.5).members[1], jacobi=a.jacobi)
                np.testing.assert_allclose(b.state_nd, a.state_nd, rtol=0, atol=1e-10)

    def test_vertical_family(self):
        # Test 12: the L1 vertical family followed from a JPL member, its C falling: JPL's members on the way at their
        # C, the period doubling the family passes located; the family as a file.
        s = system()
        f = tb.catalogue().family("vertical", 1)
        start = tb.correct(s, tb.Guess(s.to_km(f.states[62]), float(f.period[62]) * s.time),
                           jacobi=float(f.jacobi[62]))
        family = tb.continue_family(start, 25, stability=True)
        self.assertTrue(all(m.form == "closed" and m.section == start.section for m in family.members))
        c = family.values("jacobi")
        self.assertTrue(np.all(np.diff(c) < 0.0))
        passed = [k for k in range(len(f.index)) if c[-1] < f.jacobi[k] < c[0]]
        self.assertGreater(len(passed), 3)
        for k in passed:
            near = family.members[int(np.argmin(np.abs(c - f.jacobi[k])))]
            orbit = tb.correct(s, near, jacobi=float(f.jacobi[k]))
            self.assertLess(abs(orbit.period_nd / f.period[k] - 1.0), 1e-9)
        for event in family.events:
            level = {"bifurcation": 1.0, "period doubling": -1.0}[event.kind]
            self.assertLess(abs(tb.stability(event.orbit).indices[event.index] - level), 1e-3)
        with tempfile.TemporaryDirectory() as directory:
            path = pathlib.Path(directory) / "vertical.csv"
            tb.write_family(family, path)
            table = tb.read_family(path)
        np.testing.assert_array_equal(table.columns["vz_km_s"], family.values("vz"))

    def test_triangular_family(self):
        # Test 12: the L4 short-period family by the natural parameter, the period.
        s = system()
        f = tb.catalogue().family("short", 4)
        k = len(f.index) // 2
        start = tb.correct(s, tb.Guess(s.to_km(f.states[k]), float(f.period[k]) * s.time), jacobi=float(f.jacobi[k]))
        step = 1e-3 * s.time * (1.0 if f.period[k + 1] > f.period[k] else -1.0)
        family = tb.continue_family(start, 3, step=step, parameter="period", max_step=abs(step))
        self.assertEqual(family.stop, "3 members")
        np.testing.assert_allclose(np.diff(family.values("period")), step, rtol=1e-9)

    def test_drafts(self):
        # Test 13: a draft written, read back and solved to correct's orbit, in both forms; the files are commented and
        # need no rounding by hand.
        s = system()
        vertical = (tb.Guess(s.to_km(VERTICAL[0]), VERTICAL[1] * s.time), {"jacobi": VERTICAL[2]}, "closed")
        halo = (tb.halo_guess(s, 2, 15000.0), {"fix": "z"}, "half")
        for guess, held, form in (vertical, halo):
            with self.subTest(form=form), tempfile.TemporaryDirectory() as directory:
                universe = pathlib.Path(directory) / "universe.yaml"
                universe.write_text(UNIVERSE)
                draft = tb.orbit_draft(s, guess, **held)
                self.assertEqual(draft.form, form)
                scenario = draft.write(pathlib.Path(directory) / form, universe)
                text = (scenario.parent / "trajectory.yaml").read_text()
                self.assertTrue(text.startswith("# A periodic orbit of the circular three-body problem"), text[:80])
                solution = pb.Scenario.load(scenario).solve(rtol=1e-13, atol=1e-13)
                orbit = tb.periodic_orbit(s, solution)
                expected = tb.correct(s, guess, **held)
                np.testing.assert_allclose(orbit.state_nd, expected.state_nd, rtol=0, atol=1e-9)
                self.assertLess(abs(orbit.period / expected.period - 1.0), 1e-9)
                self.assertEqual((orbit.form, orbit.section), (expected.form, expected.section))
                self.assertLess(abs(draft.orbit().period / expected.period - 1.0), 1e-9)


    def test_example_files(self):
        # The guide's section 8 shows a draft as it is written: examples/scenario/vertical/ holds the same documents, its
        # numbers to the last digits that a flight's rounding on another machine moves.
        s = tb.System.of(Universe.load(SOURCE / "examples" / "scenario" / "cr3bp" / "universe.yaml"))
        period = 22.0 * 86400.0
        draft = tb.orbit_draft(s, tb.seed(s, "vertical", 1, period=period), period=period)
        number = re.compile(r"(?<![\w.])-?\d+(?:\.\d+)?(?:e-?\d+)?")
        folder = SOURCE / "examples" / "scenario" / "vertical"
        for name, text in (("trajectory", draft.trajectory_text), ("problem", draft.problem_text)):
            schema, _, kept = (folder / f"{name}.yaml").read_text().partition("\n")
            self.assertTrue(schema.startswith("# yaml-language-server: "), schema)  # for an editor
            kept = kept[kept.index(f"# [{name}]\n"):]  # the file's licence notice stands before the document
            text = f"# [{name}]\n{text}# [{name}]\n"
            self.assertEqual(number.sub("N", kept), number.sub("N", text))
            for a, b in zip(number.findall(kept), number.findall(text)):
                self.assertAlmostEqual(float(a), float(b), delta=0.01)
        solution = pb.Scenario.load(folder / "scenario.yaml").solve(rtol=1e-13, atol=1e-13)
        self.assertLess(abs(tb.periodic_orbit(s, solution).period - period), 1e-6)


class CatalogueSeed(unittest.TestCase):
    def test_seed_file(self):
        # Test 9 (spec 0033 section 3.5): the seed of JPL's 42 Earth-Moon families, at most 64 members each spread over
        # the family, the first and the last in C among them; the catalogue's units.
        c = tb.catalogue()
        self.assertIs(tb.catalogue(), c)
        self.assertEqual((c.mu, c.length, c.time, c.radius_secondary),
                         (1.215058560962404e-02, 389703.264829278, 382981.289129055, 1737.1))
        self.assertTrue(c.source.startswith("JPL's Three-Body Periodic Orbits"), c.source)
        self.assertEqual(len(c.families), 42)
        self.assertEqual(sum(len(f.index) for f in c.families), 2688)
        self.assertEqual(sum(f.count for f in c.families), 272008)
        for f in c.families:
            self.assertEqual(len(f.index), min(64, f.count), f.name)
            self.assertEqual((f.index[0], f.index[-1]), (0, f.count - 1), f.name)
            self.assertTrue(np.all(np.diff(f.index) > 0) and np.all(np.diff(f.jacobi) >= 0.0), f.name)
            self.assertEqual(f.states.shape, (len(f.index), 6))
        halo = c.family("halo", 2, "southern")
        self.assertEqual((halo.name, halo.count), ("halo L2 S", 1535))
        # Both sides of the fold at C 3.0152: members on the halo side and on the NRHOs' at the same C.
        near = halo.states[np.abs(halo.jacobi - 3.05) < 0.005]
        self.assertTrue(near[:, 0].min() < 1.02 and near[:, 0].max() > 1.13, near[:, 0])

    def test_seeds_corrected(self):
        s = system()
        # The 9:2 NRHO from the L2 southern halos' member nearest its period, corrected at the period: test 5's orbit.
        period = 1.480456943704473
        guess = tb.seed(s, "halo", 2, "southern", period=period * s.time)
        self.assertLess(abs(guess.period / s.time - period), 0.03)
        orbit = tb.correct(s, guess, period=period * s.time)
        np.testing.assert_allclose(orbit.state_nd[[0, 2, 4]], [1.019698684041988, -0.180445679421909,
                                                               -0.098140236669680], atol=1e-9, rtol=0)
        # JPL's L1 Lyapunov orbit at C 3.15001683280912 (test 4) from the member nearest that C.
        c = 3.15001683280912
        orbit = tb.correct(s, tb.seed(s, "lyapunov", 1, jacobi=c), jacobi=c)
        self.assertLess(abs(orbit.state_nd[0] - 0.81596252146384562), 1e-9)
        self.assertLess(abs(orbit.state_nd[4] - 0.20722124749217649), 1e-9)
        # A distant retrograde orbit at a member's C: the member's own state again.
        dro = tb.catalogue().family("dro")
        k = len(dro.index) // 2
        orbit = tb.correct(s, tb.seed(s, "dro", jacobi=dro.jacobi[k]), jacobi=dro.jacobi[k])
        np.testing.assert_allclose(orbit.state_nd[[0, 4]], dro.states[k, [0, 4]], atol=1e-6, rtol=0)
        self.assertLess(abs(orbit.period_nd / dro.period[k] - 1.0), 1e-6)

    def test_seed_errors(self):
        s = system()
        with self.assertRaisesRegex(ValueError, "one of jacobi or period"):
            tb.seed(s, "dro")
        with self.assertRaisesRegex(ValueError, "one of jacobi or period"):
            tb.seed(s, "dro", jacobi=3.0, period=1.0)
        with self.assertRaisesRegex(ValueError, "'halo 2' fits several families of: halo L1 N, halo L1 S, "):
            tb.seed(s, "halo", 2, jacobi=3.1)
        with self.assertRaisesRegex(ValueError, "'nrho' fits no family of: axial, butterfly, dpo, dragonfly, dro, "):
            tb.seed(s, "nrho", jacobi=3.05)


def ephemerides(field: int = 0) -> Universe:
    """The Earth, the Moon and the Sun as point masses from DE440s with DE440's gm, about the Moon; with
    `field`, GL1800F to that degree and order in the Moon's principal axes (spec 0035)."""
    moon_field = f"""      - type: spherical_harmonics
        body: Moon
        field: {GL1800F}
        degree: {field}
        order: {field}
        model: pa
""" if field else ""
    return Universe.read(f"""schema_version: 1
kind: universe
name: earth-moon-ephemerides
constants:
  - {GM_DE440}
  - {SOURCE / "oracle" / "cache" / "moon_de440_250416.tf"}
ephemerides:
  - {DE440S}
orientations:
  - {SOURCE / "oracle" / "cache" / "moon_pa_de440_200625.bpc"}
bodies:
  - name: Earth
  - name: Moon
  - name: Sun
  - name: EMB
    naif_id: 3
spacecraft:
  - name: probe
axes:
  - name: earth_moon
    type: rotating
    body: Earth
    secondary: Moon
dynamics:
  - name: ephemeris
    center: Moon
    forces:
      - type: point_mass
        body: Moon
{moon_field}      - type: third_body
        body: Earth
      - type: third_body
        body: Sun
""").resolved()


def lee_nrho() -> tuple[np.ndarray, np.ndarray]:
    """Lee's 15-year 9:2 NRHO (NAIF's receding_horiz_3189_1burnApo_DiffCorr_15yr.bsp, object -60000) in its first year
    by SpiceyPy (oracle/independent/gen_lee_nrho_reference.py): the perilunes (ET [s], the distance from the Moon [km],
    the Moon-centred state in J2000 [km, km/s]) and the apolunes (ET, distance)."""
    rows = [line.split() for line in LEE_NRHO.read_text().splitlines() if not line.startswith("#")]
    perilunes = np.array([[float(v) for v in r[1:]] for r in rows if r[0] == "perilune"])
    apolunes = np.array([[float(v) for v in r[1:]] for r in rows if r[0] == "apolune"])
    return perilunes, apolunes


@unittest.skipUnless(DE440S.exists() and GM_DE440.exists(), "oracle/cache has no de440s.bsp or gm_de440.tpc")
class Ephemerides(unittest.TestCase):
    def test_a_body_about_another(self):
        # Test 5: the Moon about the Earth and the Sun about the Earth-Moon barycentre against SPICE's spkezr, one epoch
        # and a list (the same bits).
        u = ephemerides()
        rows = [line.split() for line in BODY_STATES.read_text().splitlines() if not line.startswith("#")]
        self.assertEqual(len(rows), 36)
        for pair in (("Moon", "Earth"), ("Sun", "EMB")):
            with self.subTest(pair=pair):
                mine = [r for r in rows if (r[0], r[1]) == pair]
                epochs = [J2000 + float(r[2]) for r in mine]
                reference = np.array([[float(v) for v in r[3:]] for r in mine])
                states = u.state(pair[0], epochs, center=pair[1])
                self.assertEqual(states.shape, (18, 6))
                for k, e in enumerate(epochs):
                    np.testing.assert_array_equal(u.state(pair[0], e, center=pair[1]), states[k])
                scale = np.linalg.norm(reference[:, :3], axis=1).max()
                np.testing.assert_allclose(states[:, :3], reference[:, :3], rtol=0, atol=4e-16 * scale)
                np.testing.assert_allclose(states[:, 3:], reference[:, 3:], rtol=0, atol=1e-15 * scale / 86400.0)
        with self.assertRaisesRegex(lunorbit.Error, "point: no body or station named 'Mars' \\(bodies: Earth, Moon, Sun, EMB;"):
            u.state("Mars", J2000, center="Earth")
        # Beyond DE440s's span (1849 to 2150).
        with self.assertRaisesRegex(lunorbit.Error, "ephemerides"):
            u.state("Moon", J2000 + 200 * 365.25 * 86400.0, center="Earth")

    def test_transition(self):
        # Test 6: the 9:2 southern NRHO in the Earth, the Moon and the Sun from the crossing half a revolution before
        # Lee's first perilune, ten revolutions of four patches each with their epochs free: the arcs meet, every
        # revolution's perilune is within Lee's 3 196 to 3 557 km (3 212 to 3 441 measured), their spacing about the
        # CR3BP's period, the first four within two hours of Lee's (1.5 to 1.9 h measured: Lee's model has the Moon's
        # field, spec 0034 open question 2).
        s = system()
        orbit = tb.correct(s, s.to_km([1.0196625817475922, 0.0, -0.18041918731575562, 0.0, -0.09805982467069076, 0.0]),
                           period=1.480456943704473 * s.time)
        u = ephemerides()
        lee, _ = lee_nrho()
        first = J2000 + lee[0, 0]
        crossing = first + (-0.5 * orbit.period)
        eo = tb.to_ephemeris(orbit, u, "ephemeris", crossing, 10, free_epochs=True)
        self.assertEqual((len(eo.epochs), eo.states.shape, eo.gaps.shape), (40, (40, 6), (39, 2)))
        self.assertEqual(eo.epochs[0] - crossing, orbit.period / 8.0)
        self.assertLess(eo.gaps[:, 0].max(), 1e-6)
        self.assertLess(eo.gaps[:, 1].max(), 1e-9)
        self.assertEqual((len(eo.perilunes), len(eo.apolunes)), (10, 10))
        radii = [a.radius for a in eo.perilunes]
        self.assertTrue(3196.0 < min(radii) and max(radii) < 3557.0, radii)
        self.assertTrue(all(70000.0 < a.radius < 72000.0 for a in eo.apolunes))
        spacing = np.diff([a.epoch - J2000 for a in eo.perilunes]) / 86400.0
        self.assertTrue(np.all(np.abs(spacing - orbit.period / 86400.0) < 0.25), spacing)
        self.assertLess(abs(spacing.mean() - orbit.period / 86400.0), 0.01)
        for a, et in zip(eo.perilunes[:4], lee[:4, 0]):
            self.assertLess(abs(a.epoch - J2000 - et), 2.0 * 3600.0)
        # The guess as a draft (spec 0036 section 9.4): the documents alone, and what to_ephemeris solves. The patches
        # miss each other before the solve.
        draft = tb.ephemeris_draft(orbit, u, "ephemeris", crossing, 10, free_epochs=True)
        np.testing.assert_array_equal(draft.guess, eo.guess)
        np.testing.assert_array_equal([[getattr(c.orbit, n).value for n in ("x", "y", "z", "vx", "vy", "vz")]
                                       for c in draft.trajectory.timeline if c.type == "control"], eo.guess)
        self.assertEqual(len(draft.gaps()), 39)
        self.assertGreater(max(p for p, _ in draft.gaps()), 100.0)
        # Fixed epochs: the patches stay at their CR3BP epochs, two revolutions.
        fixed = tb.to_ephemeris(orbit, u, "ephemeris", crossing, 2)
        np.testing.assert_allclose([e - crossing for e in fixed.epochs], [(k + 0.5) * orbit.period / 4.0
                                                                               for k in range(8)], rtol=0, atol=1e-6)
        self.assertLess(fixed.gaps.max(axis=0)[0], 1e-6)
        self.assertLess(abs(fixed.perilunes[0].epoch - first), 0.25 * 3600.0)

    def test_first_year(self):
        # Test 7: the 9:2 southern NRHO in the Earth, the Moon and the Sun from the crossing half a revolution before
        # Lee's first perilune, 56 revolutions of four patches with their epochs free, against Lee's 56 perilunes and
        # apolunes (oracle/independent/gen_lee_nrho_reference.py). Measured (2026-12-13): 5 iterations; the perilunes
        # 1.3 to 3.3 h after Lee's, their radii within 77 km (41 km RMS), their places within 78 km and 0.43 deg as seen
        # from the Moon, their speeds within 20 m/s; the apolunes 1.5 to 3.3 h after Lee's, their radii within 88 km
        # (32 km RMS). Lee's model has the Moon's field to 8 x 8 and Jupiter's barycentre (spec 0034 open question 2);
        # spec 0035 test 6 below adds the field.
        perilunes, apolunes = lee_nrho()
        self.assertEqual((len(perilunes), len(apolunes)), (56, 56))
        s = system()
        orbit = tb.correct(s, s.to_km([1.0196625817475922, 0.0, -0.18041918731575562, 0.0, -0.09805982467069076, 0.0]),
                           period=1.480456943704473 * s.time)
        crossing = J2000 + perilunes[0, 0] + (-0.5 * orbit.period)
        eo = tb.to_ephemeris(orbit, ephemerides(), "ephemeris", crossing, 56, free_epochs=True)
        self.assertLess(eo.gaps[:, 0].max(), 1e-6)
        self.assertLess(eo.gaps[:, 1].max(), 1e-9)
        self.assertEqual((len(eo.perilunes), len(eo.apolunes)), (56, 56))

        late = np.array([a.epoch - J2000 for a in eo.perilunes]) - perilunes[:, 0]
        self.assertTrue(np.all((0.0 < late) & (late < 3.5 * 3600.0)), late / 3600.0)
        radius = np.array([a.radius for a in eo.perilunes]) - perilunes[:, 1]
        self.assertLess(np.abs(radius).max(), 80.0)
        self.assertLess(np.sqrt(np.mean(radius**2)), 45.0)
        place = np.array([a.state[:3] for a in eo.perilunes])
        self.assertLess(np.linalg.norm(place - perilunes[:, 2:5], axis=1).max(), 80.0)
        cosine = np.sum(place * perilunes[:, 2:5], axis=1) / (
            np.linalg.norm(place, axis=1) * np.linalg.norm(perilunes[:, 2:5], axis=1))
        self.assertLess(np.degrees(np.arccos(np.minimum(cosine, 1.0))).max(), 0.5)
        speed = np.array([np.linalg.norm(a.state[3:]) for a in eo.perilunes])
        self.assertLess(np.abs(speed - np.linalg.norm(perilunes[:, 5:8], axis=1)).max(), 0.025)

        late = np.array([a.epoch - J2000 for a in eo.apolunes]) - apolunes[:, 0]
        self.assertTrue(np.all((0.0 < late) & (late < 3.5 * 3600.0)), late / 3600.0)
        radius = np.array([a.radius for a in eo.apolunes]) - apolunes[:, 1]
        self.assertLess(np.abs(radius).max(), 90.0)
        self.assertLess(np.sqrt(np.mean(radius**2)), 35.0)

        # Spec 0035 test 6: the same year in GL1800F 8 x 8 (Lee's degree) in the Moon's principal axes. Measured
        # (2026-12-13): the field moves the perilunes by up to 2.1 km and 13 s (20 x 20 by 6 m more); against Lee's
        # they stay as without it (radii within 79 km, places 79 km, speeds 21 m/s, the apolunes' radii 86 km), and so
        # with Jupiter's barycentre: his orbit is corrected by a burn at every apolune, which sets the differences.
        field = tb.to_ephemeris(orbit, ephemerides(8), "ephemeris", crossing, 56, free_epochs=True)
        self.assertEqual((len(field.perilunes), len(field.apolunes)), (56, 56))
        moved = np.array([np.linalg.norm(a.state[:3] - b.state[:3]) for a, b in zip(field.perilunes, eo.perilunes)])
        shift = np.array([a.epoch - b.epoch for a, b in zip(field.perilunes, eo.perilunes)])
        self.assertTrue(1.0 < moved.max() < 3.0, moved.max())
        self.assertLess(np.abs(shift).max(), 20.0)
        radius = np.array([a.radius for a in field.perilunes]) - perilunes[:, 1]
        self.assertLess(np.abs(radius).max(), 80.0)
        self.assertLess(np.sqrt(np.mean(radius**2)), 45.0)
        radius = np.array([a.radius for a in field.apolunes]) - apolunes[:, 1]
        self.assertLess(np.abs(radius).max(), 90.0)

    def test_transition_errors(self):
        s = system()
        orbit = tb.correct(s, s.to_km([0.81596252146384562, 0.0, 0.0, 0.0, 0.20722124749217649, 0.0]),
                           jacobi=3.15001683280912)
        u = ephemerides()
        with self.assertRaisesRegex(ValueError, "at least one revolution and one patch"):
            tb.to_ephemeris(orbit, u, "ephemeris", J2000, 0)
        bare = Universe.read(f"""schema_version: 1
kind: universe
name: bare
constants:
  - {GM_DE440}
ephemerides:
  - {DE440S}
bodies:
  - name: Earth
  - name: Moon
spacecraft:
  - name: probe
dynamics:
  - name: ephemeris
    center: Moon
    forces:
      - type: point_mass
        body: Moon
      - type: third_body
        body: Earth
""")
        with self.assertRaisesRegex(ValueError, "no axes turning with Earth and Moon of date"):
            tb.to_ephemeris(orbit, bare, "ephemeris", J2000, 1)
        bare.axes = [Axes(name="earth_moon", type="rotating", body="Earth", secondary="Moon")]
        with self.assertRaisesRegex(ValueError, "no body of NAIF id 3, the barycentre of Earth and Moon"):
            tb.to_ephemeris(orbit, bare, "ephemeris", J2000, 1)


# de Almeida Jr, Johnston, Leake and Mortari (2021): the planar CR3BP of their constants, R 384 405 km and the rate
# 2.66186135e-6 rad/s with the mass ratio 0.0121506683 (the gm's sum R^3 n^2), the Earth's radius 6378 km and the Moon's
# 1738 km (spec 0036 test 7).
ALMEIDA_DISTANCE = 384405.0
ALMEIDA_SUM = 2.66186135e-6**2 * ALMEIDA_DISTANCE**3
ALMEIDA_RATIO = 0.0121506683
ALMEIDA = f"""schema_version: 1
kind: universe
name: de-almeida
bodies:
  - name: Earth
    gm: {(1.0 - ALMEIDA_RATIO) * ALMEIDA_SUM!r} km^3/s^2
  - name: Moon
    gm: {ALMEIDA_RATIO * ALMEIDA_SUM!r} km^3/s^2
  - name: EMB
    naif_id: 3
spacecraft:
  - name: probe
axes:
  - name: earth_moon
    type: rotating
    body: Earth
    secondary: Moon
dynamics:
  - name: cr3bp
    center: EMB
    forces:
      - type: cr3bp
        body: Earth
        secondary: Moon
        distance: {ALMEIDA_DISTANCE!r} km
        epoch: 2026-01-01T00:00:00 TDB
"""


class Transfers(unittest.TestCase):
    """Spec 0036 test 7: the two-impulse transfer from 167 km above the Earth to 100 km above the Moon."""

    def tangential(self, system, transfer):
        """The burns' angles from the tangents about their bodies [rad]: the departure's from the circle's, the
        insertion's from the motion about the Moon."""
        theta = transfer.departure_place
        along = np.array([-math.sin(theta), math.cos(theta), 0.0])
        flight = transfer.trajectory.fly(system.universe.resolved(), dense=False)
        before = np.asarray(flight.arcs[0].start.x)
        departure = tb._tnw_angle(before[:3], before[3:], along) - transfer.departure_angle
        insertion = flight.arcs[2]
        before, after = np.asarray(insertion.start.x), np.asarray(insertion.end.x)
        _, v = tb._circle_state(system, system.secondary, insertion.end.epoch - system.epoch)
        dv, relative = after[3:] - before[3:], before[3:] - v
        cos = -float(dv @ relative) / (np.linalg.norm(dv) * np.linalg.norm(relative))
        return abs(departure), math.acos(min(1.0, cos))

    def test_counter_clockwise(self):
        system = tb.System.of(Universe.read(ALMEIDA))
        transfer = tb.two_impulse_transfer(system, 6378.0 + 167.0, 1738.0 + 100.0)
        print(
            f"\n  counter-clockwise: {transfer.delta_v * 1e3:.4f} m/s = {transfer.departure_delta_v * 1e3:.4f} + "
            f"{transfer.arrival_delta_v * 1e3:.4f} in {transfer.time_of_flight / 86400.0:.4f} d, "
            f"{transfer.solution.iterations} iterations; off the tangents {self.tangential(system, transfer)} rad"
        )
        self.assertTrue(transfer.solution.converged)
        self.assertTrue(transfer.prograde)
        # Both burns tangential at the optimum, though nothing imposes it (as the paper found).
        self.assertLess(max(self.tangential(system, transfer)), 1e-6)
        self.assertAlmostEqual(transfer.delta_v, transfer.departure_delta_v + transfer.arrival_delta_v, delta=1e-12)
        # The published 3 946.93 m/s (3 134.60 + 812.33) in 4.554 days.
        self.assertAlmostEqual(transfer.delta_v * 1e3, 3946.93, delta=0.02)
        self.assertAlmostEqual(transfer.departure_delta_v * 1e3, 3134.60, delta=0.02)
        self.assertAlmostEqual(transfer.arrival_delta_v * 1e3, 812.33, delta=0.02)
        self.assertAlmostEqual(transfer.time_of_flight / 86400.0, 4.554, delta=0.03)
        # The draft solved from its written files is the same transfer, to the bit.
        draft = tb.transfer_draft(system, 6378.0 + 167.0, 1738.0 + 100.0)
        with tempfile.TemporaryDirectory() as folder:
            universe = pathlib.Path(folder) / "universe.yaml"
            universe.write_text(ALMEIDA)
            path = draft.write(pathlib.Path(folder) / "transfer", universe)
            solution = pb.Scenario.load(path).solve(rtol=1e-13, atol=1e-13)
        self.assertEqual(solution.objective, transfer.delta_v)

    def test_clockwise(self):
        system = tb.System.of(Universe.read(ALMEIDA))
        transfer = tb.two_impulse_transfer(system, 6378.0 + 167.0, 1738.0 + 100.0, prograde=False)
        print(
            f"\n  clockwise: {transfer.delta_v * 1e3:.4f} m/s = {transfer.departure_delta_v * 1e3:.4f} + "
            f"{transfer.arrival_delta_v * 1e3:.4f} in {transfer.time_of_flight / 86400.0:.4f} d, "
            f"{transfer.solution.iterations} iterations; off the tangents {self.tangential(system, transfer)} rad"
        )
        self.assertTrue(transfer.solution.converged)
        self.assertFalse(transfer.prograde)
        self.assertLess(max(self.tangential(system, transfer)), 1e-6)
        # The published 3 952.01 m/s in 4.80 days.
        self.assertAlmostEqual(transfer.delta_v * 1e3, 3952.01, delta=0.02)
        self.assertAlmostEqual(transfer.time_of_flight / 86400.0, 4.80, delta=0.05)


if __name__ == "__main__":
    unittest.main()
