# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""`lunorbit.orbits` (spec 0042 section 4.4, tests 1 to 9): a state's elements by form and back and the anomalies
against CSPICE and mpmath (the reference file of oracle/independent/gen_elements_reference.py), the closed forms on
flights, the Eckstein-Ustinov mean elements, a document's orbit as the state it is at an epoch (the start of a flight
from it, to the bit), Lambert's problem (published cases, every solution flown to its end, rows on threads) and the
porkchop. The patched conic: test_patched_conic.py."""

import math
import os
import pathlib
import unittest

import numpy as np

import lunorbit as lo
from lunorbit import orbits
from lunorbit.orbits import AsymptoteOrbit, CartesianOrbit, KeplerianOrbit

SOURCE = pathlib.Path(os.environ.get("LUNORBIT_SOURCE_DIR", pathlib.Path(__file__).resolve().parents[2]))
REFERENCE = SOURCE / "oracle" / "independent" / "data" / "elements_reference.txt"
CACHE = SOURCE / "oracle" / "cache"
MU = 398600.4415
J2 = 1.0826359e-3
RADIUS = 6378.1363
T0 = lo.Epoch("2026-01-02T00:00:00 TDB")

TWO_BODY = f"""schema_version: 1
kind: universe
name: two-body
bodies:
  - name: Earth
    gm: {MU} km^3/s^2
spacecraft:
  - name: sat
dynamics:
  - name: kepler
    center: Earth
    forces:
      - type: point_mass
        body: Earth
"""

PLANETS = f"""schema_version: 1
kind: universe
name: planets
constants:
  - {CACHE / "gm_de440.tpc"}
ephemerides:
  - {CACHE / "de440s.bsp"}
bodies:
  - Sun
  - Earth
  - name: Mars
    naif_id: 4
dynamics:
  - name: heliocentric
    center: Sun
    forces:
      - type: point_mass
        body: Sun
"""


def bits(*numbers: str) -> np.ndarray:
    """Doubles from their hexadecimal text: another version's numbers, to the bit."""
    return np.array([float.fromhex(v) for v in numbers])


# 0.77.0's numbers (the engine's functions are the same; the names moved): the state of the `circular` row
# [6878 km, 0.0004, 0.0009, 97.4 deg, 0.6, 0.3] about MU by `elements_state`, its row again by `elements`, its mean
# elements by `analytical_mean_elements` with J2 and RADIUS, and their state by `analytical_mean_state`.
STATE_0_77 = bits("0x1.5bf5275829ce8p+12", "0x1.b47a6a8d611bdp+11", "0x1.f7967dbc0a847p+10", "-0x1.555314744e5a0p+0",
                  "-0x1.061636d5e2624p+1", "0x1.cdc49bf742082p+2")
CIRCULAR_0_77 = bits("0x1.addfffffffff9p+12", "0x1.a36e2eb1c2318p-12", "0x1.d7dbf487fc741p-11", "0x1.b32ff7f08edadp+0",
                     "0x1.3333333333334p-1", "0x1.3333333333334p-2")
MEAN_0_77 = bits("0x1.ad633b48b6a46p+12", "0x1.b22a0c3d8a6b2p-13", "0x1.2a00458747548p-11", "0x1.b334d0601a109p+0",
                 "0x1.3339ec3abf9c6p-1", "0x1.34202f79d337fp-2")
OSCULATING_0_77 = bits("0x1.5bf5275829ce5p+12", "0x1.b47a6a8d611bbp+11", "0x1.f7967dbc0a845p+10",
                       "-0x1.555314744e5a0p+0", "-0x1.061636d5e2626p+1", "0x1.cdc49bf742083p+2")
MEAN_LATITUDE_0_77 = float.fromhex("0x1.34b7d1fe53ef5p-2")


def reference() -> dict[str, np.ndarray]:
    """The oracle's rows by kind (gen_elements_reference.py has the columns)."""
    rows: dict[str, list[list[float]]] = {"elements": [], "oscelt": [], "anomaly": []}
    for line in REFERENCE.read_text(encoding="utf-8").splitlines():
        if line and not line.startswith("#"):
            kind, *numbers = line.split()
            rows[kind].append([float(v) for v in numbers])
    return {kind: np.array(values) for kind, values in rows.items()}


def relative(got: np.ndarray, expected: np.ndarray) -> float:
    """The largest difference of states, the position and the velocity each in its own size."""
    d = np.atleast_2d(got - expected)
    e = np.atleast_2d(expected)
    return float(max((np.linalg.norm(d[:, :3], axis=1) / np.linalg.norm(e[:, :3], axis=1)).max(),
                     (np.linalg.norm(d[:, 3:], axis=1) / np.linalg.norm(e[:, 3:], axis=1)).max()))


def turns(angle):
    return np.remainder(np.asarray(angle) + math.pi, 2.0 * math.pi) - math.pi


def flown(universe, state, duration: float) -> np.ndarray:
    """The state [km, km/s] about the Earth in ICRF flown `duration` seconds in the universe's first dynamics."""
    start = CartesianOrbit.of(state, center="Earth")
    return np.asarray(lo.propagate(universe, start, T0, duration, rtol=1e-13, atol=1e-13).end.x)


class Forms(unittest.TestCase):
    """Test 1: the elements of a state in each form and back."""

    @classmethod
    def setUpClass(cls):
        cls.rows = reference()["elements"]

    def by_gm(self):
        for mu in np.unique(self.rows[:, 0]):
            yield float(mu), self.rows[self.rows[:, 0] == mu]

    def test_forms(self):
        self.assertEqual(orbits.FORMS, {"keplerian": ("a", "e", "i", "raan", "aop", "ta"),
                                        "equinoctial": ("p", "f", "g", "h", "k", "L"),
                                        "circular": ("a", "ex", "ey", "i", "raan", "u")})

    def test_states_of_elements_against_conics(self):
        count = 0
        for mu, rows in self.by_gm():
            x = rows[:, 1:7]
            given = {"keplerian": rows[:, 7:13], "equinoctial": rows[:, 14:20],
                     "circular": np.column_stack([rows[:, 7], rows[:, 20], rows[:, 21], rows[:, 9], rows[:, 10],
                                                  rows[:, 22]])}
            for form, el in given.items():
                got = orbits.state(el, mu, form)
                self.assertEqual(got.shape, x.shape)
                self.assertLess(relative(got, x), 1e-13, form)
                # Many rows are each row's, to the bit; the round trip gives the state again.
                np.testing.assert_array_equal(orbits.state(el[3], mu, form), got[3])
                back = orbits.elements(got, mu, form)
                np.testing.assert_array_equal(orbits.elements(got[3], mu, form), back[3])
                self.assertLess(relative(orbits.state(back, mu, form), got), 1e-13, form)
            count += len(rows)
        self.assertGreaterEqual(count, 60)

    def test_elements_of_states(self):
        for mu, rows in self.by_gm():
            x = rows[:, 1:7]
            a, e, i, node, omega, nu = rows[:, 7:13].T
            k = orbits.elements(x, mu)
            # Each element where it is well conditioned: the node by sin i, the perigee by e sin i.
            self.assertLess(np.abs(k[:, 0] / a - 1.0).max(), 1e-12)
            self.assertLess(np.abs(k[:, 1] - e).max(), 1e-12)
            self.assertLess(np.abs(k[:, 2] - i).max(), 1e-12)
            self.assertLess((np.abs(turns(k[:, 3] - node)) * np.sin(i)).max(), 1e-12)
            self.assertLess((np.abs(turns(k[:, 4] - omega)) * e * np.sin(i)).max(), 1e-12)
            self.assertLess((np.abs(turns(k[:, 3:].sum(axis=1) - node - omega - nu)) * np.sin(i)).max(), 1e-12)
            # The angles within (-pi, pi], the inclination within [0, pi].
            self.assertTrue(np.all((k[:, 3:] > -math.pi) & (k[:, 3:] <= math.pi)))
            self.assertTrue(np.all((k[:, 2] >= 0.0) & (k[:, 2] <= math.pi)))
            q = orbits.elements(x, mu, "equinoctial")
            self.assertLess(np.abs(q[:, 0] / rows[:, 14] - 1.0).max(), 1e-12)
            self.assertLess(np.abs(q[:, 1:3] - rows[:, 15:17]).max(), 1e-12)
            self.assertLess((np.abs(q[:, 3:5] - rows[:, 17:19]) / (1.0 + np.abs(rows[:, 17:19]))).max(), 1e-12)
            self.assertLess(np.abs(turns(q[:, 5] - rows[:, 19])).max(), 1e-12)
            c = orbits.elements(x, mu, "circular")
            np.testing.assert_array_equal(c[:, 0], k[:, 0])
            self.assertLess(np.abs(c[:, 1:3] - rows[:, 20:22]).max(), 1e-12)
            self.assertLess((np.abs(turns(c[:, 5] - rows[:, 22])) * np.sin(i)).max(), 1e-12)

    def test_circular_is_the_elements_of_0_77(self):
        row = [6878.0, 0.0004, 0.0009, math.radians(97.4), 0.6, 0.3]
        np.testing.assert_array_equal(orbits.state(row, MU, "circular"), STATE_0_77)
        np.testing.assert_array_equal(orbits.elements(STATE_0_77, MU, "circular"), CIRCULAR_0_77)

    def test_a_list_and_an_array(self):
        x = [7000.0, 0.0, 0.0, 0.0, 7.6, 1.0]
        el = orbits.elements(x, MU)
        self.assertEqual(el.shape, (6,))
        np.testing.assert_array_equal(orbits.elements(np.array(x), MU), el)
        np.testing.assert_array_equal(orbits.elements([x, x], MU), np.array([el, el]))
        np.testing.assert_allclose(orbits.state(el, MU), x, rtol=1e-14, atol=1e-11)
        # A turn more in an angle is the same state.
        more = el + np.array([0.0, 0.0, 0.0, 2.0 * math.pi, -2.0 * math.pi, 4.0 * math.pi])
        np.testing.assert_allclose(orbits.state(more, MU), x, rtol=1e-12, atol=1e-9)

    def test_refusals(self):
        x = np.array([7000.0, 0.0, 0.0, 0.0, 7.6, 1.0])
        with self.assertRaisesRegex(lo.Error, "'keplarian' is no form of elements: .* did you mean 'keplerian'"):
            orbits.elements(x, MU, "keplarian")
        with self.assertRaisesRegex(ValueError, r"a state is 6 numbers, or n x 6: got an array of shape \(3,\)"):
            orbits.elements(x[:3], MU)
        with self.assertRaisesRegex(ValueError, r"a row of elements is 6 numbers, or n x 6"):
            orbits.state(np.zeros((2, 5)), MU)
        with self.assertRaisesRegex(lo.Error, "mu 0 km\\^3/s\\^2 must be positive"):
            orbits.elements(x, 0.0)
        # A parabola to the bit (r = 2, v = 1 about a gm of 1): no semi-major axis, and its p in the equinoctial form.
        parabola = np.array([2.0, 0.0, 0.0, 0.0, 1.0, 0.0])
        with self.assertRaisesRegex(lo.Error, "parabola"):
            orbits.elements(parabola, 1.0)
        self.assertEqual(orbits.elements(parabola, 1.0, "equinoctial")[0], 4.0)
        # Among many, the row is named.
        with self.assertRaisesRegex(lo.Error, r"\[1\].*parabola"):
            orbits.elements([[1.0, 0.0, 0.0, 0.0, 1.0, 0.0], parabola], 1.0)
        with self.assertRaisesRegex(lo.Error, "neither an ellipse"):
            orbits.state([7000.0, 1.2, 0.1, 0.2, 0.3, 0.4], MU)
        with self.assertRaisesRegex(lo.Error, "beyond the asymptote"):
            orbits.state([-7000.0, 1.2, 0.1, 0.2, 0.3, 3.0], MU)


class Anomalies(unittest.TestCase):
    """Test 2: an anomaly as another, against mpmath's."""

    def test_against_the_reference(self):
        e, mean, eccentric, true = reference()["anomaly"].T
        self.assertGreaterEqual(len(e), 100)
        hard = np.sqrt(np.abs(1.0 - e))  # Kepler's equation loses digits as e nears 1
        size = 1.0 + np.abs(eccentric)
        self.assertLess((np.abs(orbits.anomaly(mean, e, "mean", "eccentric") - eccentric) / size * hard).max(), 1e-12)
        self.assertLess((np.abs(orbits.anomaly(mean, e) - true) * hard).max(), 1e-12)
        self.assertLess((np.abs(orbits.anomaly(true, e, "true", "mean") - mean) / (1.0 + np.abs(mean))).max(), 1e-12)
        self.assertLess(np.abs(orbits.anomaly(eccentric, e, "eccentric", "true") - true).max(), 1e-12)
        self.assertLess((np.abs(orbits.anomaly(true, e, "true", "eccentric") - eccentric) / size * hard).max(), 1e-12)
        self.assertLess(
            (np.abs(orbits.anomaly(eccentric, e, "eccentric", "mean") - mean) / (1.0 + np.abs(mean))).max(), 1e-12)

    def test_numbers_and_arrays(self):
        one = orbits.anomaly(1.0, 0.3)
        self.assertIsInstance(one, float)
        many = orbits.anomaly([1.0, 1.0 + 6.0 * math.pi, -1.0], 0.3)
        np.testing.assert_allclose(many, [one, one, -one], rtol=0, atol=1e-13)
        grid = orbits.anomaly(np.full((2, 3), 1.0), np.array([0.0, 0.3, 2.0]))
        self.assertEqual(grid.shape, (2, 3))
        self.assertEqual(grid[0, 0], 1.0)  # a circle's anomalies are one
        self.assertEqual(grid[1, 1], one)
        self.assertEqual(orbits.anomaly(math.pi, 0.3), math.pi)
        with self.assertRaisesRegex(lo.Error, "'meen' is no anomaly: true, eccentric, mean.*did you mean 'mean'"):
            orbits.anomaly(1.0, 0.3, of="meen")
        with self.assertRaisesRegex(lo.Error, "parabola"):
            orbits.anomaly(1.0, 1.0)
        with self.assertRaisesRegex(lo.Error, r"\[1\].*beyond the asymptote"):
            orbits.anomaly([0.1, 3.0], 1.5, of="true", to="mean")


class ClosedForms(unittest.TestCase):
    """Tests 3 and 4: the period, the mean motion, the apsides and J2's secular rates, on flights."""

    def test_period_and_apsides_on_a_flight(self):
        universe = lo.Universe.read(TWO_BODY).resolved()
        el = np.array([9000.0, 0.2, 1.0, 0.5, 2.0, 0.7])
        period = orbits.period(el[0], MU)
        self.assertAlmostEqual(orbits.mean_motion(el[0], MU) * period, 2.0 * math.pi, delta=1e-14)
        start = orbits.state(el, MU)
        # After a period a two-body flight is back at its start; after half of one from the periapsis, at the apoapsis.
        self.assertLess(relative(flown(universe, start, period), start), 1e-10)
        periapsis, apoapsis = orbits.apsides(el[0], el[1])
        at_periapsis = orbits.state([*el[:5], 0.0], MU)
        self.assertAlmostEqual(np.linalg.norm(at_periapsis[:3]), periapsis, delta=1e-9)
        half = flown(universe, at_periapsis, 0.5 * period)
        self.assertAlmostEqual(np.linalg.norm(half[:3]), apoapsis, delta=1e-6)
        # Arrays, a hyperbola, and what is refused.
        np.testing.assert_allclose(orbits.period([7000.0, 42164.0], MU), [5828.5, 86163.6], rtol=0, atol=0.1)
        rp, ra = orbits.apsides([8000.0, -8000.0], [0.1, 1.5])
        np.testing.assert_allclose(rp, [7200.0, 4000.0], rtol=1e-15)
        self.assertEqual(ra[0], 8800.0)
        self.assertEqual(ra[1], math.inf)
        self.assertAlmostEqual(orbits.mean_motion(-8000.0, MU), math.sqrt(MU / 8000.0**3), delta=1e-18)
        with self.assertRaisesRegex(ValueError, "a hyperbola has no period"):
            orbits.period(-8000.0, MU)
        with self.assertRaisesRegex(ValueError, "an ellipse .* or a hyperbola"):
            orbits.apsides(8000.0, 1.5)

    def test_secular_rates_on_a_flight_in_j2(self):
        # The guide's universe: the Earth with J2 about ICRF's z; a day's flight, the mean elements at its ends.
        universe = lo.Universe.load(SOURCE / "examples" / "scenario" / "universe.yaml")
        earth = universe.bodies["Earth"]
        orbit = KeplerianOrbit.of([7200.0, 0.02, math.radians(30.0), 1.0, 2.0, 0.3], center="Earth", frame="icrf")
        day = 86400.0
        flight = lo.propagate(universe, orbit, T0, day, rtol=1e-12, atol=1e-12)
        ends = flight.state([T0, T0 + day], center="Earth")
        mean = orbits.mean_elements(ends, earth.gm, j2=earth.j2, radius=earth.radius)
        a, e, i = mean[0, 0], math.hypot(mean[0, 1], mean[0, 2]), mean[0, 3]
        node, perigee, anomaly = orbits.secular_rates(a, e, i, mu=earth.gm, j2=earth.j2, radius=earth.radius)
        # First-order rates: what is left is J2 squared of the mean motion (the bound twenty times that: 2e-3 rad in
        # the day's 89 rad; the node moves by -0.099 rad, the perigee by +0.157, and they are off by 2e-4 to 8e-4).
        bound = 20.0 * earth.j2**2 * orbits.mean_motion(a, earth.gm) * day
        self.assertLess(bound, 2.2e-3)
        drift = turns(mean[1, 4] - mean[0, 4])
        self.assertLess(drift, -0.09)
        self.assertAlmostEqual(drift, node * day, delta=bound)
        turned = turns(math.atan2(mean[1, 2], mean[1, 1]) - math.atan2(mean[0, 2], mean[0, 1]))
        self.assertGreater(turned, 0.15)
        self.assertAlmostEqual(turned, perigee * day, delta=bound)
        self.assertAlmostEqual(turns(mean[1, 5] - mean[0, 5] - (perigee + anomaly) * day), 0.0, delta=bound)
        # A sun-synchronous orbit's node keeps up with the Sun: 360 degrees a year.
        sso, _, _ = orbits.secular_rates(7078.0, 0.001, math.radians(98.19), mu=MU, j2=J2, radius=RADIUS)
        self.assertAlmostEqual(math.degrees(sso) * 86400.0, 0.9856, delta=2e-3)
        # The averaged design's `j2_rates`, where the build has the design: the same numbers.
        if hasattr(lo, "transfer"):
            model = lo.transfer.AveragedModel(mu=MU, thrust=1e-4, exhaust=15.0, j2=J2, radius=RADIUS)
            theirs = lo.transfer.j2_rates(model, 24000.0, 0.7, 0.5)
            ours = orbits.secular_rates(24000.0, 0.7, 0.5, mu=MU, j2=J2, radius=RADIUS)
            np.testing.assert_allclose(ours[:2], theirs, rtol=1e-14, atol=0)
        rates = orbits.secular_rates([7000.0, 8000.0], 0.01, 1.0, mu=MU, j2=J2, radius=RADIUS)
        self.assertEqual([r.shape for r in rates], [(2,), (2,), (2,)])
        with self.assertRaisesRegex(ValueError, "an ellipse"):
            orbits.secular_rates(-7000.0, 1.5, 1.0, mu=MU, j2=J2, radius=RADIUS)


class MeanElements(unittest.TestCase):
    """Test 5: the Eckstein-Ustinov mean elements and back."""

    def setUp(self):
        self.circular = np.array([6878.0, 0.0004, 0.0009, math.radians(97.4), 0.6, 0.3])
        self.x = orbits.state(self.circular, MU, "circular")

    def test_mean_elements_and_back(self):
        mean = orbits.mean_elements(self.x, MU, j2=J2, radius=RADIUS)
        self.assertEqual(mean.shape, (6,))
        # The osculating a is off the mean by the short-period term, kilometres at most (spec 0021 (6)).
        self.assertLess(abs(self.circular[0] - mean[0]), 10.0)
        self.assertGreater(abs(self.circular[0] - mean[0]), 0.1)
        np.testing.assert_allclose(orbits.osculating_state(mean, MU, j2=J2, radius=RADIUS), self.x, rtol=0, atol=1e-9)
        # 0.77.0's `analytical_mean_elements` and `analytical_mean_state`, to the bit.
        np.testing.assert_array_equal(self.x, STATE_0_77)
        np.testing.assert_array_equal(mean, MEAN_0_77)
        np.testing.assert_array_equal(orbits.osculating_state(mean, MU, j2=J2, radius=RADIUS), OSCULATING_0_77)
        self.assertEqual(orbits.mean_argument_of_latitude(CIRCULAR_0_77), MEAN_LATITUDE_0_77)
        # Rows are each row's.
        both = orbits.mean_elements([self.x, self.x], MU, j2=J2, radius=RADIUS)
        np.testing.assert_array_equal(both, np.array([mean, mean]))
        np.testing.assert_array_equal(orbits.osculating_state(both, MU, j2=J2, radius=RADIUS)[1],
                                      orbits.osculating_state(mean, MU, j2=J2, radius=RADIUS))
        lam = orbits.mean_argument_of_latitude(self.circular)
        self.assertIsInstance(lam, float)
        self.assertLess(abs(math.remainder(lam - 0.3, 2.0 * math.pi)), 0.01)  # e ~ 0.001: within 2e of u
        self.assertEqual(orbits.mean_argument_of_latitude([self.circular, self.circular]).shape, (2,))
        with self.assertRaisesRegex(lo.Error, "J2 unnormalised"):
            orbits.mean_elements(self.x, MU, j2=-1.0, radius=RADIUS)
        with self.assertRaisesRegex(lo.Error, "bound orbit"):
            orbits.osculating_state([-7000.0, 0.0, 0.0, 1.0, 0.0, 0.0], MU, j2=J2, radius=RADIUS)

    def test_numerical_mean_elements_of_a_model(self):
        description = lo.model.ModelDescription(
            bodies=[lo.model.Body(name="Earth", naif_id=399, gm=MU, radius=RADIUS, j2=J2)],
            dynamics=lo.model.Dynamics(center="Earth", forces=[lo.universe.PointMass(body="Earth"), lo.universe.ZonalJ2(body="Earth")]),
        )
        mean = lo.model.mean_elements(description.build(), lo.Epoch("2026-10-01T00:00:00 TDB"), self.x, MU)
        self.assertGreater(mean.period, 5600.0)
        self.assertLess(mean.period, 5700.0)
        self.assertLess(mean.start, mean.epoch)
        self.assertLess(mean.epoch, mean.end)
        # Its elements are a `circular` row; on J2 alone the two definitions agree to centimetres in a (spec 0021
        # test 4).
        self.assertEqual(np.asarray(mean.elements).shape, (6,))
        analytical = orbits.mean_elements(self.x, MU, j2=J2, radius=RADIUS)
        self.assertLess(abs(mean.elements[0] - analytical[0]), 1e-3)
        self.assertAlmostEqual(mean.elements[3], analytical[3], delta=1e-5)


class DocumentOrbits(unittest.TestCase):
    """Test 6: a document's orbit as the state it is at an epoch."""

    @classmethod
    def setUpClass(cls):
        cls.universe = lo.Universe.load(SOURCE / "examples" / "scenario" / "orbit" / "universe.yaml")
        cls.t0 = lo.Epoch("2026-03-01T00:00:00 UTC")
        cls.keplerian = KeplerianOrbit(
            center="Earth", frame="equator", semi_major_axis=6878.0, eccentricity=0.001,
            inclination=math.radians(97.4), node=math.radians(30.0), argument_of_perigee=0.0, true_anomaly=0.0)

    def start_of_a_flight(self, orbit):
        return np.asarray(lo.propagate(self.universe, orbit, self.t0, 60.0, mass=150.0).start.x)

    def test_the_start_of_a_flight_to_the_bit(self):
        u, t0 = self.universe, self.t0
        x = self.keplerian.state(u, t0)
        self.assertEqual(x.shape, (6,))
        np.testing.assert_array_equal(x, self.start_of_a_flight(self.keplerian))
        # A Cartesian orbit in the Earth-fixed axes: the velocity relative to them.
        fixed = CartesianOrbit.of([4000.0, 5000.0, 2500.0, -1.0, 2.0, 6.5], center="Earth", frame="itrf")
        np.testing.assert_array_equal(fixed.state(u, t0), self.start_of_a_flight(fixed))
        np.testing.assert_allclose(fixed.state(u, t0, axes="itrf"), [4000.0, 5000.0, 2500.0, -1.0, 2.0, 6.5],
                                   rtol=1e-13, atol=1e-12)
        self.assertGreater(abs(np.linalg.norm(fixed.state(u, t0)[3:]) - math.sqrt(1.0 + 4.0 + 6.5**2)), 0.05)
        asymptote = AsymptoteOrbit(
            center="Earth", frame="icrf", direction="outgoing", periapsis_radius=6600.0, v_infinity=3.0,
            right_ascension=1.0, declination=0.2, b_plane_angle=0.5, true_anomaly=0.3)
        np.testing.assert_array_equal(asymptote.state(u, t0), self.start_of_a_flight(asymptote))

    def test_another_centre_and_other_axes(self):
        u, t0 = self.universe, self.t0
        x = self.keplerian.state(u, t0)
        np.testing.assert_array_equal(self.keplerian.state(u, t0, center="Earth"), x)
        # (9): the centre's state about the body asked is added, then the whole is taken into the axes.
        np.testing.assert_array_equal(self.keplerian.state(u, t0, center="Moon"),
                                      x + u.state("Earth", t0, center="Moon"))
        np.testing.assert_allclose(self.keplerian.state(u, t0, axes="itrf"), u.transform("icrf", "itrf", t0) @ x,
                                   rtol=1e-13, atol=1e-12)
        moon_fixed = self.keplerian.state(u, t0, center="Moon", axes="itrf")
        np.testing.assert_allclose(
            moon_fixed, u.transform("icrf", "itrf", t0) @ (x + u.state("Earth", t0, center="Moon")), rtol=1e-13,
            atol=1e-9)

    def test_epochs(self):
        u, t0 = self.universe, self.t0
        epochs = [t0, t0 + lo.HOUR, t0 + lo.DAY]
        rows = self.keplerian.state(u, epochs)
        self.assertEqual(rows.shape, (3, 6))
        for k, t in enumerate(epochs):
            np.testing.assert_array_equal(rows[k], self.keplerian.state(u, t))
        # Elements in the equator of date: the state in ICRF moves with the equator, by precession alone in a day.
        self.assertGreater(np.abs(rows[2] - rows[0]).max(), 0.0)
        self.assertLess(np.linalg.norm(rows[2, :3] - rows[0, :3]), 1e-2)
        grid = lo.time.grid(t0, t0 + lo.DAY, step=6 * lo.HOUR)
        np.testing.assert_array_equal(self.keplerian.state(u, grid)[4], rows[2])
        # An epoch's text is an epoch.
        np.testing.assert_array_equal(self.keplerian.state(u, "2026-03-01T00:00:00 UTC"), rows[0])

    def test_of_reads_back(self):
        u, t0 = self.universe, self.t0
        gm = u.bodies["Earth"].gm
        el = np.array([24000.0, 0.7, 0.5, 1.0, 2.0, 2.5])
        orbit = KeplerianOrbit.of(el, center="Earth", frame="icrf")
        self.assertEqual(orbit.semi_major_axis.value, 24000.0)
        self.assertFalse(orbit.true_anomaly.free)
        np.testing.assert_array_equal(orbit.state(u, t0), orbits.state(el, gm))
        again = CartesianOrbit.of(orbit.state(u, t0), center="Earth")
        self.assertEqual(again.frame, "icrf")
        np.testing.assert_array_equal(again.state(u, t0), orbit.state(u, t0))
        np.testing.assert_allclose(orbits.elements(again.state(u, t0), gm), el, rtol=1e-12)
        with self.assertRaises(TypeError):
            KeplerianOrbit.of(el, center="Earth")  # elements name their axes
        with self.assertRaisesRegex(ValueError, "a state is 6 numbers: got 3"):
            CartesianOrbit.of([1.0, 2.0, 3.0], center="Earth")

    def test_refusals(self):
        u, t0 = self.universe, self.t0
        with self.assertRaisesRegex(lo.Error, "orbit.center: no body named 'Erth'.*did you mean 'Earth'"):
            CartesianOrbit.of(np.ones(6), center="Erth").state(u, t0)
        with self.assertRaisesRegex(lo.Error, "orbit.frame: no axes named 'itfr'.*did you mean 'itrf'"):
            CartesianOrbit.of(np.ones(6), center="Earth", frame="itfr").state(u, t0)
        with self.assertRaisesRegex(lo.Error, "center.*'Mars'"):
            self.keplerian.state(u, t0, center="Mars")
        with self.assertRaisesRegex(lo.Error, "no axes named 'date'"):
            self.keplerian.state(u, t0, axes="date")
        with self.assertRaisesRegex(lo.Error, "orbit.semi_major_axis: a hyperbola's semi_major_axis is negative"):
            KeplerianOrbit.of([7000.0, 1.5, 0.0, 0.0, 0.0, 0.0], center="Earth", frame="icrf").state(u, t0)


class Lambert(unittest.TestCase):
    """Tests 7 and 8: Lambert's problem, one and many."""

    def test_published_cases(self):
        # Curtis (2014), Example 5.2: v1 and v2 to the book's digits.
        s = orbits.lambert_solutions([5000.0, 10000.0, 2100.0], [-14600.0, 2500.0, 7000.0], 3600.0, 398600.0)
        self.assertEqual(len(s), 1)
        np.testing.assert_allclose(s[0].v1, [-5.9925, 1.9254, 3.2456], rtol=0, atol=5e-5)
        np.testing.assert_allclose(s[0].v2, [-3.3125, -4.1966, -0.38529], rtol=0, atol=5e-5)
        self.assertEqual((s[0].revolutions, s[0].low_path), (0, True))
        self.assertIn("LambertSolution(v1=[-5.99", repr(s[0]))
        # Vallado (2013), Example 7-5: the book's universal-variable figures, good to about 1e-5.
        v1, v2 = orbits.lambert([15945.34, 0.0, 0.0], [12214.83399, 10249.46731, 0.0], 76.0 * 60.0, 398600.4418)
        np.testing.assert_allclose(v1, [2.058925, 2.915956, 0.0], rtol=0, atol=2e-5)
        np.testing.assert_allclose(v2, [-3.451569, 0.910301, 0.0], rtol=0, atol=2e-5)

    def test_every_solution_reaches_its_end(self):
        universe = lo.Universe.read(TWO_BODY).resolved()
        r1 = np.array([7000.0, 0.0, 0.0])
        cases = [
            (np.array([-6000.0, 5000.0, 1500.0]), 2400.0),  # a hyperbola
            (np.array([-6000.0, 5000.0, 1500.0]), 4000.0),
            (np.array([3000.0, -8000.0, -2000.0]), 7000.0),  # beyond half a revolution
            (np.array([-2000.0, 8500.0, 500.0]), 24000.0),  # long enough for two revolutions
        ]
        counts = []
        for r2, tof in cases:
            for prograde in (True, False):
                solutions = orbits.lambert_solutions(r1, r2, tof, MU, revolutions=2, prograde=prograde)
                counts.append(len(solutions))
                for s in solutions:
                    end = flown(universe, np.concatenate([r1, s.v1]), tof)
                    self.assertLess(np.linalg.norm(end[:3] - r2), 1e-8 * np.linalg.norm(r2), (s.revolutions, prograde))
                    np.testing.assert_allclose(end[3:], s.v2, rtol=0, atol=1e-10 * np.linalg.norm(s.v2) + 1e-11)
                    self.assertEqual(np.cross(r1, s.v1)[2] > 0.0, prograde)
                    # `lambert` gives each by its revolutions and its path.
                    v1, v2 = orbits.lambert(r1, r2, tof, MU, revolutions=s.revolutions,
                                            path="low" if s.low_path else "high", prograde=prograde)
                    np.testing.assert_array_equal(v1, s.v1)
                    np.testing.assert_array_equal(v2, s.v2)
        # The direct solution always; a low and a high path for each revolution that the time allows: the third case's
        # retrograde transfer (the shorter way round) has time for one, the last case for two either way.
        self.assertEqual(counts, [1, 1, 1, 1, 1, 3, 5, 5])

    def test_rows(self):
        rng = np.random.default_rng(7)
        n = 1500
        r1 = rng.normal(size=(n, 3)) * 8000.0
        r2 = rng.normal(size=(n, 3)) * 12000.0
        tof = rng.uniform(2000.0, 40000.0, size=n)
        v1, v2 = orbits.lambert(r1, r2, tof, MU)
        self.assertEqual((v1.shape, v2.shape), ((n, 3), (n, 3)))
        self.assertFalse(np.isnan(v1).any())
        for k in (0, 700, n - 1):
            one = orbits.lambert(r1[k], r2[k], tof[k], MU)
            np.testing.assert_array_equal(v1[k], one[0])
            np.testing.assert_array_equal(v2[k], one[1])
        # The same bits on four threads; with a revolution, NaN where the time is too short for one.
        for revolutions, path in ((0, "low"), (1, "low"), (1, "high")):
            single = orbits.lambert(r1, r2, tof, MU, revolutions=revolutions, path=path)
            four = orbits.lambert(r1, r2, tof, MU, revolutions=revolutions, path=path, threads=4)
            np.testing.assert_array_equal(single[0], four[0])
            np.testing.assert_array_equal(single[1], four[1])
            missing = np.isnan(single[0]).any(axis=1)
            self.assertEqual(missing.any(), revolutions > 0)
            self.assertLess(missing.sum(), n)
            np.testing.assert_array_equal(missing, np.isnan(single[1]).any(axis=1))
        # One position or one time is every row's.
        v1, v2 = orbits.lambert(r1[0], r2[:4], tof[0], MU)
        self.assertEqual(v1.shape, (4, 3))
        np.testing.assert_array_equal(v1[2], orbits.lambert(r1[0], r2[2], tof[0], MU)[0])

    def test_refusals(self):
        r1, r2 = [7000.0, 0.0, 0.0], [0.0, 9000.0, 0.0]
        with self.assertRaisesRegex(lo.Error, "along one line"):
            orbits.lambert(r1, [9000.0, 0.0, 0.0], 3000.0, MU)
        with self.assertRaisesRegex(lo.Error, "must be positive"):
            orbits.lambert_solutions(r1, r2, -1.0, MU)
        with self.assertRaisesRegex(lo.Error, "no transfer of 3 full revolutions in 3000.* s: the time is too short"):
            orbits.lambert(r1, r2, 3000.0, MU, revolutions=3)
        with self.assertRaisesRegex(ValueError, "the path is 'low' or 'high', not 'short'"):
            orbits.lambert(r1, r2, 3000.0, MU, path="short")
        with self.assertRaisesRegex(ValueError, r"r1 is 3 numbers, or n x 3: got an array of shape \(2,\)"):
            orbits.lambert(r1[:2], r2, 3000.0, MU)
        with self.assertRaisesRegex(ValueError, "as many rows of r1 as of r2"):
            orbits.lambert(np.ones((2, 3)), np.ones((3, 3)), 3000.0, MU)
        # Among many, a problem that is refused is a row of NaN.
        v1, _ = orbits.lambert([r1, r1], [[9000.0, 0.0, 0.0], r2], 3000.0, MU)
        self.assertTrue(np.isnan(v1[0]).all())
        self.assertFalse(np.isnan(v1[1]).any())


@unittest.skipUnless((CACHE / "de440s.bsp").exists(), "needs oracle/cache/de440s.bsp")
class Porkchop(unittest.TestCase):
    """Test 9: the transfers between two bodies over departures and arrivals."""

    def test_earth_to_mars_in_2026(self):
        universe = lo.Universe.read(PLANETS).resolved()
        departures = lo.time.grid(lo.Epoch("2026-08-01T00:00:00 TDB"), lo.Epoch("2027-02-01T00:00:00 TDB"),
                                  step=4 * lo.DAY)
        arrivals = lo.time.grid(lo.Epoch("2026-12-01T00:00:00 TDB"), lo.Epoch("2027-12-01T00:00:00 TDB"),
                                step=5 * lo.DAY)
        p = orbits.porkchop(universe, "Earth", "Mars", departures, arrivals)
        n, m = len(departures), len(arrivals)
        self.assertEqual((p.time_of_flight.shape, p.v_departure.shape, p.v_arrival.shape, p.c3.shape),
                         ((n, m), (n, m, 3), (n, m, 3), (n, m)))
        self.assertEqual((p.departure, p.arrival, p.center), ("Earth", "Mars", "Sun"))
        # An arrival that is not after its departure: NaN.
        early = p.time_of_flight != p.time_of_flight
        self.assertTrue(early.any())
        self.assertTrue(np.isnan(p.c3[early]).all())
        self.assertFalse(np.isnan(p.c3[~early]).any())
        # Each cell is the single problem's.
        gm = universe.bodies["Sun"].gm
        for i, j in ((0, m - 1), (20, 40), p.best()):
            leaving = universe.state("Earth", departures[i], center="Sun")
            arriving = universe.state("Mars", arrivals[j], center="Sun")
            tof = arrivals[j].tdb() - departures[i].tdb()
            self.assertAlmostEqual(p.time_of_flight[i, j], tof, delta=1e-6)
            v1, v2 = orbits.lambert(leaving[:3], arriving[:3], p.time_of_flight[i, j], gm)
            np.testing.assert_array_equal(p.v_departure[i, j], v1 - leaving[3:])
            np.testing.assert_array_equal(p.v_arrival[i, j], v2 - arriving[3:])
        # The opportunity of 2026: the least C3 in the autumn, about 9 to 11 km^2/s^2, arriving the summer after.
        i, j = p.best()
        self.assertTrue(lo.Epoch("2026-10-01T00:00:00 TDB") < departures[i] < lo.Epoch("2026-12-15T00:00:00 TDB"))
        self.assertTrue(lo.Epoch("2027-06-01T00:00:00 TDB") < arrivals[j] < lo.Epoch("2027-11-01T00:00:00 TDB"))
        self.assertGreater(p.c3[i, j], 8.0)
        self.assertLess(p.c3[i, j], 12.0)
        self.assertEqual(p.c3[i, j], np.nanmin(p.c3))
        k, l = p.best("v_infinity")
        self.assertEqual(p.v_infinity[k, l], np.nanmin(p.v_infinity))
        with self.assertRaisesRegex(ValueError, "by 'c3' or 'v_infinity'"):
            p.best("delta_v")
        # On four threads the same bits; a centre without a gm says so.
        again = orbits.porkchop(universe, "Earth", "Mars", departures, arrivals, threads=4)
        np.testing.assert_array_equal(again.v_departure, p.v_departure)
        with self.assertRaisesRegex(ValueError, "resolve the universe"):
            orbits.porkchop(lo.Universe.read(PLANETS), "Earth", "Mars", departures, arrivals)


if __name__ == "__main__":
    unittest.main()
