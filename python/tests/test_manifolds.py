# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""lunorbit.manifolds (spec 0038): the directions an orbit's monodromy matrix gives, its strands flown forward and backward,
their ends on a body's surface, their sections, and the free connections of two Lyapunov orbits against the published
ones of Tagliaferri, Blazquez, Acciarini and Izzo (2024), arXiv 2405.18916, Table 2 (section 6, tests 1 to 7)."""

import math
import pathlib
import tempfile
import unittest

import numpy as np

from lunorbit import manifolds as mf
from lunorbit import problem as pb
from lunorbit import three_body as tb
from lunorbit.universe import Universe
from lunorbit.trajectory import Trajectory

DAY = 86400.0
# The published connections' system: mu, l* [km], t* [s]; the strands' starts 1e-6 of the six-vector beside the orbits.
MU, LENGTH, TIME = 0.012150585, 384400.0, 375699.79375
GM = LENGTH**3 / TIME**2
UNIVERSE = f"""schema_version: 1
kind: universe
name: earth-moon-cr3bp
bodies:
  - name: Earth
    gm: {(1.0 - MU) * GM!r} km^3/s^2
  - name: Moon
    gm: {MU * GM!r} km^3/s^2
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
        distance: {LENGTH!r} km
        epoch: 2026-01-01T00:00:00 TDB
"""
RADII = {"Earth": 6378.137, "Moon": 1737.4}


def system() -> tb.System:
    return tb.System.of(Universe.read(UNIVERSE))


def orbit(s: tb.System, *which, **held) -> tb.PeriodicOrbit:
    return tb.correct(s, tb.seed(s, *which, **held), **held)


def mirrored(x: np.ndarray) -> np.ndarray:
    """The image in the x-z plane with time reversed: a trajectory's image is one."""
    return x * np.array([1.0, -1.0, 1.0, -1.0, 1.0, -1.0])


def jacobi_gradient(x: np.ndarray) -> np.ndarray:
    """The Jacobi constant's gradient by the nondimensional state, written out."""
    r1, r2 = x[:3] + [MU, 0.0, 0.0], x[:3] - [1.0 - MU, 0.0, 0.0]
    force = (1.0 - MU) * r1 / np.linalg.norm(r1) ** 3 + MU * r2 / np.linalg.norm(r2) ** 3
    return np.concatenate([2.0 * np.array([x[0], x[1], 0.0]) - 2.0 * force, -2.0 * x[3:]])


class Directions(unittest.TestCase):
    """Section 2, tests 1 to 4."""

    @classmethod
    def setUpClass(cls):
        cls.system = system()

    def offsets(self, o, m: mf.Manifold) -> list[np.ndarray]:
        """Each strand's start less the orbit at its phase, nondimensional."""
        states, _, _ = mf._along(o, m.kind, np.array([s.phase for s in m.strands]))
        return [self.system.to_nd(s.state) - x for s, x in zip(m.strands, states)]

    def test_a_revolution_stretches_the_offset_by_the_multiplier(self):
        for point in (1, 2):
            o = orbit(self.system, "lyapunov", point, jacobi=3.130459)
            for kind in ("unstable", "stable"):
                m = mf.manifold(o, kind, duration=o.period, phases=[0.0, 0.3, 0.8], displacement=1e-3)
                growth = abs(m.multiplier) if kind == "unstable" else 1.0 / abs(m.multiplier)
                self.assertGreater(growth, 900.0)
                for strand, offset in zip(m.strands, self.offsets(o, m)):
                    end = self.system.to_nd(strand.states(2)[1][-1])
                    start = self.system.to_nd(strand.state) - offset
                    # 1 m grown to 1 km and more: the second order is below a thousandth of it, the rounding too.
                    grown = growth * offset
                    self.assertLess(np.linalg.norm(end - start - grown), 1e-3 * np.linalg.norm(grown))
                    self.assertAlmostEqual(np.linalg.norm(offset[:3]) * LENGTH, 1e-3, delta=1e-9)

    def test_the_jacobi_constant_is_the_orbits(self):
        o = orbit(self.system, "lyapunov", 1, jacobi=3.130459)
        for displacement, norm in ((50.0, "position"), (0.3844, "state")):
            m = mf.manifold(o, "stable", duration=DAY, strands=10, displacement=displacement, norm=norm)
            for s in m.strands:
                self.assertAlmostEqual(self.system.jacobi(s.state), o.jacobi, delta=2e-14)
        # The direction alone already keeps it, to the displacement's square: the speed is hardly touched.
        m = mf.manifold(o, "unstable", duration=DAY, phases=[0.0, 0.15, 0.4, 0.7], displacement=1e-2)
        for s, offset in zip(m.strands, self.offsets(o, m)):
            gradient = jacobi_gradient(self.system.to_nd(s.state) - offset)
            self.assertLess(abs(gradient @ offset), 1e-6 * np.linalg.norm(gradient) * np.linalg.norm(offset))

    def test_the_stable_side_is_the_unstable_one_mirrored(self):
        o = orbit(self.system, "lyapunov", 1, jacobi=3.130459)
        phases = np.array([0.0, 0.15, 0.4, 0.7])
        unstable = mf.manifold(o, "unstable", duration=DAY, phases=phases)
        stable = mf.manifold(o, "stable", duration=DAY, phases=(1.0 - phases) % 1.0)
        self.assertAlmostEqual(unstable.multiplier * stable.multiplier, 1.0, delta=1e-9)
        for a, b in zip(unstable.strands, stable.strands):
            self.assertLess(np.abs(self.system.to_nd(b.state) - mirrored(self.system.to_nd(a.state))).max(), 1e-11)
            self.assertEqual((a.angle, a.time, b.time), (b.angle, DAY, -DAY))
        # Angle 0 is the side of greater x at the orbit's start.
        self.assertEqual([s.angle for s in unstable.strands[:2]], [0.0, math.pi])
        self.assertGreater(unstable.strands[0].state[0], o.state[0])
        self.assertLess(unstable.strands[1].state[0], o.state[0])

    def test_a_negative_multiplier_turns_the_side_over(self):
        period = 29.530589 / 4.5 * DAY / 382981.289129055 * TIME  # the 9:2 NRHO (spec 0033 test 5), its units' these
        o = orbit(self.system, "halo", 2, "southern", period=period)
        m = mf.manifold(o, "unstable", duration=o.period, phases=[0.1], displacement=0.1)
        self.assertAlmostEqual(m.multiplier, -2.0171, delta=1e-4)
        for strand, offset in zip(m.strands, self.offsets(o, m)):
            change = self.system.to_nd(strand.states(2)[1][-1]) - self.system.to_nd(strand.state) + offset
            self.assertLess(np.linalg.norm(change - m.multiplier * offset), 1e-4 * np.linalg.norm(offset))

    def test_a_complex_multiplier_is_a_spiral(self):
        o = orbit(self.system, "halo", 1, "southern", jacobi=2.9145)
        m = mf.manifold(o, "unstable", duration=o.period, phases=[0.0], displacement=0.1)
        self.assertIsInstance(m.multiplier, complex)
        self.assertGreater(m.multiplier.imag, 0.0)
        self.assertEqual([s.angle for s in m.strands], [0.0, 0.5 * math.pi, math.pi, 1.5 * math.pi])
        _, w = mf._eigenvector(mf._along(o, "unstable", np.array([0.0]))[2], "unstable", 0)
        for strand, offset in zip(m.strands, self.offsets(o, m)):
            change = self.system.to_nd(strand.states(2)[1][-1]) - self.system.to_nd(strand.state) + offset
            expected = np.real(np.exp(1j * strand.angle) * m.multiplier * w)
            expected *= np.linalg.norm(offset) / np.linalg.norm(np.real(np.exp(1j * strand.angle) * w))
            self.assertLess(np.linalg.norm(change - expected), 1e-4 * np.linalg.norm(expected))

    def test_a_small_orbit_has_the_linear_saddle(self):
        family = tb.catalogue().family("lyapunov", 1)
        k = int(np.argmax(family.jacobi))
        guess = tb.Guess(self.system.to_km(family.states[k]), float(family.period[k]) * self.system.time)
        o = tb.correct(self.system, guess, fix="x")
        modes = tb.linear_modes(MU, 1)
        m = mf.manifold(o, "unstable", duration=DAY, phases=[0.0])
        rate = math.log(m.multiplier) / (o.period / self.system.time)
        size = abs(o.state_nd[0] - modes.x)
        self.assertLess(size, 1e-5)
        self.assertLess(abs(rate / modes.exponent - 1.0), 1e-7)
        # The saddle's eigenvector of x'' - 2 y' = ( 1 + 2 c2 ) x, y'' + 2 x' = ( 1 - c2 ) y, where the orbit crosses.
        s, c2 = modes.exponent, modes.c2
        y = (s * s - 1.0 - 2.0 * c2) / (2.0 * s)
        saddle = np.array([1.0, y, 0.0, s, s * y, 0.0]) / math.hypot(1.0, y)
        offset = self.offsets(o, m)[0]
        self.assertLess(np.abs(offset / np.linalg.norm(offset[:3]) - saddle).max(), 1e-3)

    def test_the_second_direction_and_an_orbit_without_one(self):
        o = orbit(self.system, "halo", 1, "southern", jacobi=2.99)
        sizes = [abs(mf.manifold(o, "unstable", duration=DAY, strands=1, mode=k).multiplier) for k in (0, 1)]
        self.assertGreater(sizes[0], sizes[1])
        self.assertGreater(sizes[1], 1.5)
        with self.assertRaisesRegex(ValueError, r"2 unstable directions, mode 2 is not there \(its multipliers' sizes"):
            mf.manifold(o, "unstable", duration=DAY, mode=2)
        with self.assertRaisesRegex(ValueError, "no stable directions, mode 0 is not there"):
            mf.manifold(orbit(self.system, "dro", jacobi=2.95), "stable", duration=DAY)


class Strands(unittest.TestCase):
    """Sections 3 and 4, test 6."""

    @classmethod
    def setUpClass(cls):
        cls.system = system()
        cls.orbit = orbit(cls.system, "lyapunov", 1, jacobi=3.130459)
        cls.manifold = mf.manifold(cls.orbit, "unstable", duration=30.0 * DAY, strands=40, radii=RADII)

    def test_the_ends(self):
        self.assertEqual(len(self.manifold.strands), 80)
        moon = np.array([(1.0 - MU) * LENGTH, 0.0, 0.0])
        ends = {s.end for s in self.manifold.strands}
        self.assertEqual(ends, {"duration", "Moon"})
        for s in self.manifold.strands:
            times, states = s.states(400)
            distance = np.linalg.norm(states[:, :3] - moon, axis=1)
            self.assertLess(abs(self.system.jacobi(states[-1]) - self.system.jacobi(s.state)), 1e-10)
            if s.end == "Moon":
                self.assertAlmostEqual(distance[-1], 1737.4, delta=1e-3)
                self.assertLess(s.time, 30.0 * DAY)
            else:
                self.assertEqual((s.time, times[-1]), (30.0 * DAY, 30.0 * DAY))
            self.assertGreater(distance[:-1].min(), 1737.4)

    def test_through_a_body(self):
        # At rest 20 000 km from the Moon but for the axes' turning: it falls nearly through the centre.
        start = np.array([(1.0 - MU) * LENGTH - 20000.0, 0.0, 0.0, 0.0, 20000.0 / TIME, 0.0])
        with self.assertRaisesRegex(ValueError, "cannot be flown for 3.00 days.*or `radii`, to end it at the surface"):
            mf._strand(self.system, 0.0, 0.0, start, 3.0 * DAY, {}, 1e-12, 1e-12)
        flown = mf._strand(self.system, 0.0, 0.0, start, 3.0 * DAY, RADII, 1e-12, 1e-12)
        self.assertEqual(flown.end, "Moon")
        self.assertLess(flown.time, 3.0 * DAY)

    def test_a_strand_is_a_document(self):
        s = next(s for s in self.manifold.strands if s.end == "duration")
        read = Trajectory.read(s.trajectory.write(), self.system.universe)
        flight = read.fly(self.system.universe, rtol=1e-12, atol=1e-12, dense=False)
        self.assertEqual(flight.arcs[0].end.x.tolist(), s.flight.arcs[0].end.x.tolist())

    def test_any_number_of_threads(self):
        one = mf.manifold(self.orbit, "unstable", duration=30.0 * DAY, strands=40, radii=RADII, threads=1)
        self.assertEqual(
            [(s.phase, s.angle, s.time, s.end, s.state.tolist()) for s in one.strands],
            [(s.phase, s.angle, s.time, s.end, s.state.tolist()) for s in self.manifold.strands],
        )

    def test_the_norm(self):
        m = mf.manifold(self.orbit, "stable", duration=DAY, phases=[0.2], displacement=0.3844, norm="state")
        at, _, _ = mf._along(self.orbit, "stable", np.array([0.2]))
        for s in m.strands:
            self.assertAlmostEqual(np.linalg.norm(self.system.to_nd(s.state) - at[0]), 1e-6, delta=1e-12)

    def test_a_section(self):
        line = f"EMB.x(earth_moon) = {(1.0 - MU) * LENGTH!r} km"
        first, second = self.manifold.section(line), self.manifold.section(line, crossing=2)
        self.assertGreater(len(first.strand), 10)
        self.assertLess(len(second.strand), len(first.strand))
        self.assertLess(np.abs(first.states[:, 0] - (1.0 - MU) * LENGTH).max(), 0.01)
        self.assertTrue(np.all(first.rising))  # from L1 towards the far side
        self.assertFalse(np.any(second.rising))
        for k, time in zip(second.strand, second.time):
            self.assertGreater(time, first.time[list(first.strand).index(k)])
        self.assertTrue(np.all(first.phase == [self.manifold.strands[k].phase for k in first.strand]))
        self.assertTrue(np.array_equal(first.states_nd, [self.system.to_nd(x) for x in first.states]))
        with self.assertRaisesRegex(ValueError, "crossing counts from 1"):
            self.manifold.section(line, crossing=0)
        none = self.manifold.section("EMB.x(earth_moon) = 9e6 km")
        self.assertEqual((len(none.strand), none.states.shape), (0, (0, 6)))

    def test_perilunes_and_the_file(self):
        perilunes = self.manifold.section("Moon.radial_velocity = 0 km/s")
        r = perilunes.states[:, :3] - [(1.0 - MU) * LENGTH, 0.0, 0.0]
        radial = np.abs(np.sum(r * perilunes.states[:, 3:], axis=1) / np.linalg.norm(r, axis=1))
        self.assertLess(radial.max(), 1e-5)
        with tempfile.TemporaryDirectory() as folder:
            path = pathlib.Path(folder) / "perilunes.csv"
            mf.write_section(perilunes, path)
            text = path.read_text(encoding="utf-8").splitlines()
        self.assertEqual(text[:3], ["# kind: lunorbit.manifolds section", "# surface: Moon.radial_velocity = 0 km/s",
                                    "# crossing: 1"])  # fmt: skip
        names = text[3].split(",")
        rows = np.array([[float(v) for v in line.split(",")] for line in text[4:]])
        self.assertEqual(names[:8], ["strand", "phase", "angle_rad", "time_s", "rising", "x_km", "y_km", "z_km"])
        self.assertTrue(np.array_equal(rows[:, 5:], np.hstack([perilunes.states, perilunes.states_nd])))
        self.assertTrue(np.array_equal(rows[:, 3], perilunes.time))

    def test_arguments(self):
        for words, message in (
            ({"kind": "neutral"}, "kind 'neutral' is not one of unstable, stable"),
            ({"norm": "speed"}, "norm 'speed' is not one of position, state"),
            ({"duration": 0.0}, "above 0"),
            ({"phases": [1.0]}, r"each in \[0, 1\)"),
            ({"radii": {"Mars": 3390.0}}, "'Mars' is not Earth or Moon"),
        ):
            with self.assertRaisesRegex(ValueError, message):
                mf.manifold(self.orbit, **({"kind": "unstable", "duration": DAY} | words))


class Connections(unittest.TestCase):
    """Section 5, tests 5 and 7: from L1's Lyapunov orbit to L2's without a burn."""

    @classmethod
    def setUpClass(cls):
        cls.system = system()

    def between(self, jacobi: float, strands: int = 60) -> list[mf.Connection]:
        sides = []
        for point, kind in ((1, "unstable"), (2, "stable")):
            o = orbit(self.system, "lyapunov", point, jacobi=jacobi)
            sides.append(
                mf.manifold(
                    o, kind, duration=45.0 * DAY, strands=strands, displacement=1e-6 * LENGTH, norm="state", radii=RADII
                )
            )
        return mf.connections(*sides)

    def test_the_published_ones(self):
        for jacobi, days in ((3.130459, 48.075), (3.097474, 52.787)):
            found = self.between(jacobi)
            self.assertAlmostEqual(found[0].time / DAY, days, delta=1e-3)
            for c in found:
                self.assertLess(c.position_gap, 1e-4)  # [km], the paper's 4e-5 m/s and tens of metres
                self.assertLess(c.velocity_gap, 1e-8)
                self.assertAlmostEqual(self.system.jacobi(c.states[0]), jacobi, delta=1e-9)
                self.assertAlmostEqual(c.states[0][0], (1.0 - MU) * LENGTH, delta=1e-6)

    def test_at_any_displacement(self):
        # The strands have the orbits' C, so their halves meet whatever the displacement; nearer takes longer.
        ends = [orbit(self.system, "lyapunov", p, jacobi=3.13) for p in (1, 2)]
        times = []
        for displacement in (50.0, 1.0):
            sides = [
                mf.manifold(o, kind, duration=40.0 * DAY, strands=100, displacement=displacement, radii=RADII)
                for o, kind in zip(ends, ("unstable", "stable"))
            ]
            found = mf.connections(*sides)
            self.assertEqual(len(found), 2)
            self.assertLess(max(c.velocity_gap for c in found), 1e-8)
            times.append(found[0].time / DAY)
        self.assertGreater(times[1] - times[0], 10.0)

    def test_as_files(self):
        c = self.between(3.130459)[0]
        draft = c.draft()
        with tempfile.TemporaryDirectory() as folder:
            universe = pathlib.Path(folder) / "universe.yaml"
            universe.write_text(UNIVERSE, encoding="utf-8")
            path = draft.write(pathlib.Path(folder) / "connection", universe)
            solution = pb.Scenario.load(path).solve(rtol=1e-13, atol=1e-13)
        self.assertTrue(solution.met)
        self.assertLess(solution.iterations, 15)
        orbits = {entry.name: entry.orbit for entry in solution.trajectory.timeline if entry.orbit}
        for name, strand in (("departure", c.departure), ("arrival", c.arrival)):
            end = orbits[name]
            self.assertLess(np.abs([end.vx.value, end.vy.value] - strand.state[3:5]).max(), 1e-6)

    def test_refusals(self):
        one, two = (orbit(self.system, "lyapunov", p, jacobi=3.130459) for p in (1, 2))
        near = orbit(self.system, "lyapunov", 2, jacobi=3.12)
        halo = orbit(self.system, "halo", 1, "southern", jacobi=3.1)

        def of(o, kind):
            return mf.manifold(o, kind, duration=DAY, strands=2)

        for departure, arrival, words, message in (
            (of(one, "stable"), of(two, "stable"), {}, "from an unstable manifold to a stable one"),
            (of(halo, "unstable"), of(two, "stable"), {}, "both orbits in the bodies' plane"),
            (of(one, "unstable"), of(near, "stable"), {}, "Jacobi constants differ"),
            (of(one, "unstable"), of(two, "stable"), {"x": 0.83 * LENGTH}, "an orbit itself crosses the line"),
        ):
            with self.assertRaisesRegex(ValueError, message):
                mf.connections(departure, arrival, **words)


if __name__ == "__main__":
    unittest.main()
