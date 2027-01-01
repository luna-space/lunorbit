# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""A flight's partials by name (spec 0042 section 4.3, part 3, test 16): each form of `of` and of `to` against central
differences of flights, a fixed value's column the free one's, the same answers on 1 and 4 threads, the flight with
partials kept between calls, the names of a flight of `propagate` flown backward, what is refused. On the guide's
documents (examples/scenario, examples/scenario/orbit)."""

import math
import os
import pathlib
import unittest

import numpy as np

import lunorbit as lo
from lunorbit.orbits import CartesianOrbit, KeplerianOrbit
from lunorbit.trajectory import EndCondition, Trajectory

SOURCE = pathlib.Path(os.environ.get("LUNORBIT_SOURCE_DIR", pathlib.Path(__file__).resolve().parents[2]))
SCENARIO = SOURCE / "examples" / "scenario"
START = lo.Epoch("2026-01-02T00:00:00 TDB")
G0 = 9.80665e-3  # km/s^2
COMPONENTS = ("x", "y", "z", "vx", "vy", "vz")


def kick():
    """The guide's universe (the Earth with J2) and its trajectory: a coast, a kick, a drift."""
    u = lo.Universe.load(SCENARIO / "universe.yaml")
    return u, Trajectory.load(SCENARIO / "trajectory.yaml", u)


def cartesian(x):
    return CartesianOrbit(center="Earth", frame="icrf", **dict(zip(COMPONENTS, (float(v) for v in x), strict=True)))


def differences(flown, steps):
    """Central differences of `flown( delta )`, an array, by each of its arguments: the last axis the arguments."""
    columns = []
    for j, h in enumerate(steps):
        delta = np.zeros(len(steps))
        delta[j] = h
        columns.append((flown(delta) - flown(-delta)) / (2.0 * h))
    return np.stack(columns, axis=-1)


def close(test, got, expected, rtol=2e-6):
    """Each column within rtol of the column's size, positions in km and velocities times 1000 s."""
    test.assertEqual(got.shape, expected.shape)
    weights = np.ones(got.shape[-2])
    if got.shape[-2] == 6:
        weights[3:] = 1e3
    scaled = (got - expected) * weights[:, None]
    size = np.abs(expected * weights[:, None]).max(axis=-2, keepdims=True)
    np.testing.assert_array_less(np.abs(scaled), np.broadcast_to(rtol * size + 1e-7, scaled.shape))


class Names(unittest.TestCase):
    """The forms of `of` and of `to` on the guide's coast, kick and drift."""

    @classmethod
    def setUpClass(cls):
        cls.u, cls.t = kick()
        cls.flight = cls.t.fly(cls.u)
        cls.x0 = cls.flight.arcs["coast"].start.x

    def moved(self, **changed):
        """The trajectory flown with values of its documents moved: the injection's state, epoch or mass, an end."""
        t = self.t.copy()
        if "state" in changed:
            t.timeline["injection"].orbit = cartesian(self.x0 + changed["state"])
        if "epoch" in changed:
            t.timeline["injection"].epoch = START + changed["epoch"]
        if "mass" in changed:
            t.timeline["injection"].mass = 500.0 + changed["mass"]
        if "delta_v" in changed:
            t.timeline["kick"].delta_v = 0.01 + changed["delta_v"]
        if "drift" in changed:
            t.timeline["drift"].end = EndCondition(duration=3600.0 + changed["drift"])
        return t.fly(self.u, rtol=1e-13, atol=1e-13)

    def test_a_point_against_a_control_point(self):
        phi = self.flight.partials("drift.end", to="injection")
        self.assertEqual(phi.shape, (6, 6))
        steps = (1e-2, 1e-2, 1e-2, 1e-5, 1e-5, 1e-5)
        close(self, phi, differences(lambda d: self.moved(state=d).end.x, steps))
        # The flight's own ends where no control point is named so; the control point's own state.
        np.testing.assert_array_equal(self.flight.partials("end", to="injection"), phi)
        np.testing.assert_array_equal(self.flight.partials("injection", to="injection"), np.eye(6))
        np.testing.assert_array_equal(self.flight.partials("start", to="injection"), np.eye(6))
        np.testing.assert_array_equal(self.flight.partials("coast.start", to="injection"), np.eye(6))
        # Across the kick: the drift's start is the coast's end with the velocity changed along the track.
        before = self.flight.partials("coast.end", to="injection")
        after = self.flight.partials("drift.start", to="injection")
        np.testing.assert_array_equal(before[:3], after[:3])
        self.assertGreater(np.abs(after[3:] - before[3:]).max(), 1e-8)
        np.testing.assert_array_equal(self.flight.partials("kick.end", to="injection"), after)

    def test_values_by_their_paths(self):
        # A free value, a fixed one, the control point's epoch and mass, each a column in the order asked.
        to = ["timeline.kick.delta_v", "timeline.drift.end", "injection.epoch", "injection.mass", "timeline.coast.end"]
        got = self.flight.partials("end", to=to)
        self.assertEqual(got.shape, (6, 5))
        close(self, got[:, [0]], differences(lambda d: self.moved(delta_v=d[0]).end.x, (1e-5,)))
        close(self, got[:, [1]], differences(lambda d: self.moved(drift=d[0]).end.x, (0.5,)))
        close(self, got[:, [2]], differences(lambda d: self.moved(epoch=d[0]).end.x, (0.25,)))
        # The J2 dynamics has no term with a mass, and the kick is a velocity's: the mass moves no state.
        np.testing.assert_array_equal(got[:, 3], np.zeros(6))
        # The drift's end is its start an hour on: its duration's column is the state's rate there.
        rate = self.flight.state(self.flight.end.epoch, center="Earth")[3:]
        np.testing.assert_allclose(got[:3, 1], rate, rtol=1e-9)
        # A free value's column is the flight's with partials, to the bit; the long form of a control point's value.
        free = self.t.fly(self.u, partials=True)
        paths = [v.path for v in free.variables]
        end = free.arcs["drift"].end_partials
        np.testing.assert_array_equal(got[:, 0], end[:6, paths.index("timeline.kick.delta_v")])
        np.testing.assert_array_equal(got[:, 4], end[:6, paths.index("timeline.coast.end")])
        np.testing.assert_array_equal(self.flight.partials("end", to="timeline.injection.epoch")[:, 0], got[:, 2])

    def test_a_fixed_value_as_a_free_one(self):
        # The document with the drift's end free: its column there is the fixed one's here.
        freed = self.t.copy()
        freed.timeline["drift"].end = "1 h in (1 min, 3 h)"
        free = freed.fly(self.u, partials=True)
        column = [v.path for v in free.variables].index("timeline.drift.end")
        got = self.flight.partials("end", to="timeline.drift.end")
        np.testing.assert_array_equal(got[:, 0], free.arcs["drift"].end_partials[:6, column])
        np.testing.assert_array_equal(free.end.x, self.flight.end.x)

    def test_functions_at_points(self):
        lines = ["mass @ drift.end", "Earth.semi_major_axis @ drift.end", "epoch @ drift.end"]
        to = ["injection.mass", "timeline.kick.delta_v", "timeline.coast.end"]
        got = self.flight.partials(lines, to=to)
        self.assertEqual(got.shape, (3, 3))
        # The rocket equation: m = m0 exp( -dv / ( g0 Isp ) ), the hall thruster's 1500 s.
        ratio = math.exp(-0.01 / (G0 * 1500.0))
        np.testing.assert_allclose(got[0], [ratio, -500.0 * ratio / (G0 * 1500.0), 0.0], rtol=1e-12, atol=1e-15)
        # The end's epoch moves with the coast's duration alone.
        np.testing.assert_array_equal(got[2], [0.0, 0.0, 1.0])

        def axis(d):
            return np.array([self.moved(delta_v=d[0]).value("Earth.semi_major_axis @ drift.end")])

        close(self, got[[1], 1:2], differences(axis, (1e-5,)).reshape(1, 1), rtol=1e-5)
        # One line, a dictionary: the same rows.
        np.testing.assert_array_equal(self.flight.partials(lines[1], to=to), got[[1]])
        named = self.flight.partials({"m": lines[0], "a": lines[1], "t": lines[2]}, to=to)
        np.testing.assert_array_equal(named, got)
        # A point's six rows are its components' about the arc's centre along ICRF, a list's rows one after another.
        heads = [f"Earth.{c}(icrf) @ drift.end" for c in COMPONENTS]
        both = self.flight.partials(["drift.end", lines[0]], to=to)
        self.assertEqual(both.shape, (7, 3))
        np.testing.assert_array_equal(both[:6], self.flight.partials(heads, to=to))
        np.testing.assert_array_equal(both[6], got[0])

    def test_epochs(self):
        to = ["injection", "timeline.kick.delta_v", "timeline.coast.end"]
        epochs = [START + 1800.0, START + 2.5 * lo.HOUR, START]
        got = self.flight.partials(epochs, to=to)
        self.assertEqual(got.shape, (3, 6, 8))
        steps = (1e-2, 1e-2, 1e-2, 1e-5, 1e-5, 1e-5)

        def states(d):
            return self.moved(state=d).state(epochs, center="Earth")

        close(self, got[:, :, :6], differences(states, steps))
        # Before the kick neither it nor the coast's duration moves the state; after it both do: at an epoch held, the
        # coast's duration moves the kick's place.
        np.testing.assert_array_equal(got[0, :, 6:], np.zeros((6, 2)))
        np.testing.assert_array_equal(got[2], np.hstack([np.eye(6), np.zeros((6, 2))]))
        self.assertGreater(np.abs(got[1, :, 6]).max(), 1e-3)
        self.assertGreater(np.abs(got[1, :, 7]).max(), 1e-9)
        # One epoch is its row of many; its text; a grid its epochs.
        one = self.flight.partials(epochs[1], to=to)
        self.assertEqual(one.shape, (6, 8))
        np.testing.assert_array_equal(one, got[1])
        np.testing.assert_array_equal(self.flight.partials(str(epochs[1]), to=to), one)
        np.testing.assert_array_equal(self.flight.partials([str(e) for e in epochs], to=to), got)
        grid = lo.time.grid(START, START + 3 * lo.HOUR, count=7)
        np.testing.assert_array_equal(self.flight.partials(grid, to=to), self.flight.partials(list(grid), to=to))
        # At the flight's end the epoch's state is the end's with the end's epoch held: the coast's duration moves the
        # end's epoch, so the two differ by the state's rate there.
        last = self.flight.partials(self.flight.end.epoch, to=to)
        end = self.flight.partials("end", to=to)
        np.testing.assert_allclose(last[:, :7], end[:, :7], rtol=1e-9, atol=1e-9)
        rate = self.flight.state(self.flight.end.epoch, center="Earth")[3:]
        np.testing.assert_allclose(end[:3, 7] - last[:3, 7], rate, rtol=1e-8)

    def test_threads_and_the_flight_kept(self):
        to = ["injection", "timeline.kick.delta_v"]
        one = self.t.fly(self.u, threads=1)
        four = self.t.fly(self.u, threads=4)
        self.assertEqual(one._partials_flights, 0)
        first = one.partials("end", to=to)
        np.testing.assert_array_equal(first, four.partials("end", to=to))
        # The same names: the flight with partials is kept, also for another point and for epochs after it.
        one.partials("drift.start", to=to)
        one.partials(["mass @ drift.end"], to=to)
        self.assertEqual(one._partials_flights, 1)
        one.partials(START + 600.0, to=to)
        self.assertEqual(one._partials_flights, 2)
        one.partials("end", to=to)
        one.partials(START + 600.0, to=to)
        self.assertEqual(one._partials_flights, 2)
        # Other names: another flight.
        np.testing.assert_array_equal(one.partials("end", to="injection"), first[:, :6])
        self.assertEqual(one._partials_flights, 3)
        # A flight without its steps answers at points, not at epochs.
        bare = self.t.fly(self.u, dense=False)
        np.testing.assert_array_equal(bare.partials("end", to=to), first)
        with self.assertRaisesRegex(ValueError, "dense=True"):
            bare.partials(START + 600.0, to=to)

    def test_what_is_refused(self):
        f = self.flight
        with self.assertRaisesRegex(lo.Error, "'injektion': no control point.*did you mean 'injection'"):
            f.partials("end", to="injektion")
        with self.assertRaisesRegex(lo.Error, "'timeline.kick.delta': .*did you mean 'timeline.kick.delta_v'"):
            f.partials("end", to=["injection", "timeline.kick.delta"])
        with self.assertRaisesRegex(lo.Error, "'injection': asked twice"):
            f.partials("end", to=["injection", "injection.mass", "injection"])
        with self.assertRaisesRegex(lo.Error, "'drift.ende': no point of the trajectory.*did you mean 'drift.end'"):
            f.partials("drift.ende", to="injection")
        with self.assertRaisesRegex(lo.Error, "'Earth.heigth @ drift.end'"):
            f.partials(["end", "Earth.heigth @ drift.end"], to="injection")
        with self.assertRaisesRegex(lo.Error, "outside the flight"):
            f.partials(START + 4 * lo.HOUR, to="injection")


class Propagated(unittest.TestCase):
    """A flight of propagate: the state transition matrix, a dynamics' parameter, the names flown backward."""

    @classmethod
    def setUpClass(cls):
        cls.u = lo.Universe.load(SCENARIO / "orbit" / "universe.yaml")
        cls.orbit = KeplerianOrbit(center="Earth", frame="equator", semi_major_axis=6878.0, eccentricity=0.001,
                                      inclination=math.radians(97.4), node=math.radians(30.0), argument_of_perigee=0.0,
                                      true_anomaly=0.0)
        cls.t0 = lo.Epoch("2026-03-01T00:00:00 TDB")
        cls.flight = lo.propagate(cls.u, cls.orbit, cls.t0, 3 * lo.HOUR, mass=150.0)

    def test_the_state_transition_matrix(self):
        phi = self.flight.partials("end", to="start")
        self.assertEqual(phi.shape, (6, 6))
        x0 = self.flight.start.x

        def end(d):
            return lo.propagate(self.u, cartesian(x0 + d), self.t0, 3 * lo.HOUR, mass=150.0, rtol=1e-13,
                                atol=1e-13).end.x

        close(self, phi, differences(end, (1e-2, 1e-2, 1e-2, 1e-5, 1e-5, 1e-5)))
        # Liouville: a drag this small leaves the determinant at one.
        self.assertAlmostEqual(np.linalg.det(phi), 1.0, places=4)

    def test_a_parameter_of_the_dynamics(self):
        got = self.flight.partials("end", to="Cd")
        self.assertEqual(got.shape, (6, 1))

        def end(d):
            u = self.u.copy()
            u.dynamics["leo"].parameters[0].value = 2.2 + d[0]
            return lo.propagate(u, self.orbit, self.t0, 3 * lo.HOUR, mass=150.0, rtol=1e-13, atol=1e-13).end.x

        close(self, got, differences(end, (0.2,)), rtol=1e-5)
        self.assertGreater(np.abs(got[:3]).max(), 1e-3)
        np.testing.assert_array_equal(self.flight.partials("end", to="leo.Cd"), got)
        # Beside the state and the mass, in the order asked; at epochs.
        mixed = self.flight.partials("end", to=["Cd", "start", "start.mass"])
        self.assertEqual(mixed.shape, (6, 8))
        np.testing.assert_allclose(mixed[:, 0], got[:, 0], rtol=1e-12, atol=1e-15)
        np.testing.assert_allclose(mixed[:, 1:7], self.flight.partials("end", to="start"), rtol=1e-12, atol=1e-15)
        # The drag is over the mass: a heavier spacecraft is moved less, d x / d m = -( Cd / m ) d x / d Cd.
        np.testing.assert_allclose(mixed[:, 7], -2.2 / 150.0 * got[:, 0], rtol=1e-6, atol=1e-12)
        at = self.flight.partials([self.t0 + lo.HOUR, self.flight.end.epoch], to="Cd")
        self.assertEqual(at.shape, (2, 6, 1))
        np.testing.assert_allclose(at[1], got, rtol=0, atol=1e-9)
        with self.assertRaisesRegex(lo.Error, "'leo.cd': no control point.*did you mean 'leo.Cd'"):
            self.flight.partials("end", to="leo.cd")

    def test_flown_backward(self):
        end = self.flight.end
        back = lo.propagate(self.u, cartesian(end.x), end.epoch, self.t0, mass=end.mass)
        self.assertEqual([e.name for e in back.trajectory.timeline], ["orbit", "end"])
        np.testing.assert_allclose(back.start.x, self.flight.start.x, rtol=0, atol=1e-6)
        # The control point is the flight's end: the names mean the same forward and backward.
        np.testing.assert_array_equal(back.partials("end", to="end"), np.eye(6))
        inverse = back.partials("start", to="end")
        phi = self.flight.partials("end", to="start")
        # In km and km/s times 1000 s, so that the product's blocks are of one size.
        scale = np.diag([1.0, 1.0, 1.0, 1e3, 1e3, 1e3])
        np.testing.assert_allclose(scale @ inverse @ phi @ np.linalg.inv(scale), np.eye(6), rtol=0, atol=5e-6)
        with self.assertRaisesRegex(lo.Error, "'start': no control point"):
            back.partials("end", to="start")


if __name__ == "__main__":
    unittest.main()
