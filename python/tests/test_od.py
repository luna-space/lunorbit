# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Orbit determination in a universe's dynamics and the two modules (spec 0042 section 4.5, part 3, tests 2, 3 and
5): fixes simulated in a universe and fitted in it, the fit against a flight of its state, what a result holds, the
prediction and its OEM as methods, one epoch or many, the products made of them, a field named as a keyword, the
modules' surface. On the flights' universe (examples/scenario/orbit); the run file is the guide's
(examples/leo_od.yaml)."""

import gc
import json
import math
import os
import pathlib
import tempfile
import unittest

import numpy as np

import lunorbit as lo
from lunorbit import events, od, plan, products
from lunorbit.orbits import CartesianOrbit, KeplerianOrbit

SOURCE = pathlib.Path(os.environ.get("LUNORBIT_SOURCE_DIR", pathlib.Path(__file__).resolve().parents[2]))
EXAMPLES = SOURCE / "examples"
UNIVERSE = EXAMPLES / "scenario" / "orbit" / "universe.yaml"
RUN = EXAMPLES / "leo_od.yaml"
START = lo.Epoch("2026-03-01T00:00:00 TDB")
END = START + 3 * lo.HOUR
MASS = 150.0
ORBIT = KeplerianOrbit(
    center="Earth", frame="equator", semi_major_axis=6778.0, eccentricity=0.001, inclination=math.radians(51.6),
    node=math.radians(30.0), argument_of_perigee=0.0, true_anomaly=0.0,
)  # fmt: skip


def denser(universe, cd):
    """A copy with another drag coefficient."""
    u = universe.copy()
    u.dynamics["leo"].parameters[0].value = cd
    return u


class UniverseFit(unittest.TestCase):
    """Test 2: fixes simulated in a universe with Cd 2.6 and fitted in the universe as its file has it (2.2)."""

    @classmethod
    def setUpClass(cls):
        cls.uni = lo.Universe.load(UNIVERSE)
        cls.truth = denser(cls.uni, 2.6)
        cls.epochs = lo.time.grid(START, END, step=30.0)
        cls.exact = od.simulate_fixes(cls.truth, ORBIT, START, cls.epochs, mass=MASS, velocities=False)
        cls.exact.sigma_r = 1e-3  # no noise: the weight alone
        cls.fixes = od.simulate_fixes(cls.truth, ORBIT, START, cls.epochs, mass=MASS, sigma_r=2e-3, velocities=False,
                                      outlier_fraction=0.01, outlier_size=0.1, seed=42)
        cls.x_true = ORBIT.state(cls.truth, START)
        cls.fit = od.estimate(cls.uni, START, END, cls.exact, mass=MASS, estimated=["Cd"])

    def test_simulated(self):
        """The fixes are the flight's states along the Earth-fixed axes, a row an epoch; the same from the seed."""
        self.assertEqual(len(self.exact), len(self.epochs))
        self.assertIsNone(self.exact.velocities)
        flight = lo.trajectory.propagate(self.truth, ORBIT, START, END, mass=MASS, rtol=1e-13, atol=1e-13)
        fixed = flight.state(self.epochs, center="Earth", axes="itrf")
        np.testing.assert_allclose(self.exact.positions, fixed[:, :3], rtol=0, atol=1e-6)
        again = od.simulate_fixes(self.truth, ORBIT, START, self.epochs, mass=MASS, sigma_r=2e-3, velocities=False,
                                  outlier_fraction=0.01, outlier_size=0.1, seed=42)
        np.testing.assert_array_equal(again.positions, self.fixes.positions)
        # The universe's first dynamics and spacecraft where none is named.
        named = od.simulate_fixes(self.truth, ORBIT, START, self.epochs, dynamics="leo", spacecraft="sat", mass=MASS,
                                  velocities=False)
        np.testing.assert_array_equal(named.positions, self.exact.positions)

    def test_recovered(self):
        """The orbit and the drag coefficient come back from exact fixes."""
        fit = self.fit
        self.assertTrue(fit.converged)
        self.assertEqual(fit.columns[-1], "Cd")
        np.testing.assert_allclose(fit.x0[:3], self.x_true[:3], rtol=0, atol=1e-6)
        np.testing.assert_allclose(fit.x0[3:], self.x_true[3:], rtol=0, atol=1e-9)
        self.assertAlmostEqual(fit.parameters["Cd"][0], 2.6, delta=1e-4)
        self.assertLess(np.abs(fit.residuals_rtn).max(), 1e-6)
        # The initial state from the fixes alone, in the universe's dynamics (Cd 2.2 against 2.6).
        guess = od.initial_state(self.uni, self.fixes, START, mass=MASS)
        self.assertLess(np.linalg.norm(guess[:3] - self.x_true[:3]), 0.05)
        # With noise and outliers: edited, and the state within its formal sigmas' reach.
        noisy = od.estimate(self.uni, START, END, self.fixes, mass=MASS, estimated=["Cd"])
        self.assertTrue(noisy.converged)
        self.assertGreater(noisy.edited, 0)
        self.assertLess(np.linalg.norm(noisy.x0[:3] - self.x_true[:3]), 5e-3)

    def test_flown(self):
        """The estimate's state flown by propagate in the same dynamics from the same mass is the estimate's orbit."""
        fitted = denser(self.uni, float(self.fit.parameters["Cd"][0]))
        start = CartesianOrbit.of(self.fit.x0, center="Earth", frame="icrf")
        flight = lo.trajectory.propagate(fitted, start, START, END, mass=MASS)
        grid = lo.time.grid(START, END, step=300.0)
        apart = self.fit.state(grid) - flight.state(grid, center="Earth")
        self.assertLess(np.abs(apart[:, :3]).max(), 1e-6)
        self.assertLess(np.abs(apart[:, 3:]).max(), 1e-9)

    def test_again(self):
        """A second fit, and one in a copy of the universe, give the same bits (the universe's kept model)."""
        again = od.estimate(self.uni, START, END, self.exact, mass=MASS, estimated=["Cd"])
        np.testing.assert_array_equal(again.q, self.fit.q)
        copied = od.estimate(self.uni.copy(), START, END, self.exact, dynamics="leo", mass=MASS, estimated=["Cd"])
        np.testing.assert_array_equal(copied.q, self.fit.q)
        np.testing.assert_array_equal(copied.covariance, self.fit.covariance)

    def test_without_a_spacecraft(self):
        """Part 5: a universe without a spacecraft is taken where no term of the dynamics has a mass."""
        calm = self.uni.copy()
        calm.dynamics["leo"].forces = [f for f in calm.dynamics["leo"].forces if not isinstance(f, lo.universe.Drag)]
        bare = calm.copy()
        bare.spacecraft = []
        epochs = lo.time.grid(START, START + 10 * lo.MINUTE, step=60.0)
        with_one = od.simulate_fixes(calm, ORBIT, START, epochs, velocities=False)
        without = od.simulate_fixes(bare, ORBIT, START, epochs, velocities=False)
        np.testing.assert_array_equal(without.positions, with_one.positions)
        heavy = self.uni.copy()
        heavy.spacecraft = []
        with self.assertRaisesRegex(lo.Error, "simulate_fixes: the mass acts in the dynamics 'leo'.*no spacecraft"):
            od.simulate_fixes(heavy, ORBIT, START, epochs, mass=MASS)

    def test_refused(self):
        with self.assertRaisesRegex(lo.Error, "the mass acts in the dynamics 'leo'.*give mass="):
            od.estimate(self.uni, START, END, self.exact, estimated=["Cd"])
        with self.assertRaisesRegex(lo.Error, "give mass="):
            od.simulate_fixes(self.uni, ORBIT, START, self.epochs)
        with self.assertRaisesRegex(lo.Error, "give mass="):
            od.initial_state(self.uni, self.exact, START)
        with self.assertRaisesRegex(lo.Error, "no dynamics named 'loe'.*did you mean 'leo'"):
            od.estimate(self.uni, START, END, self.exact, dynamics="loe", mass=MASS)
        with self.assertRaisesRegex(lo.Error, "no spacecraft named 'sta'.*did you mean 'sat'"):
            od.estimate(self.uni, START, END, self.exact, spacecraft="sta", mass=MASS)
        with self.assertRaises(lo.Error):
            od.estimate(self.uni, START, END, self.exact, mass=MASS, estimated=["Cx"])
        # Every option by keyword alone.
        with self.assertRaises(TypeError):
            od.estimate(self.uni, START, END, self.exact, "leo")
        with self.assertRaises(TypeError):
            od.simulate_fixes(self.uni, ORBIT, START, self.epochs, "leo")
        with self.assertRaises(TypeError):
            od.initial_state(self.uni, self.exact, START, "leo")
        with self.assertRaises(TypeError):
            self.fit.predict(END + lo.HOUR, END)

    def test_epochs(self):
        """One epoch gives a row, a list or a grid a row an epoch (convention 2)."""
        grid = lo.time.grid(START, END, step=1800.0)
        rows = self.fit.state(grid)
        self.assertEqual(rows.shape, (len(grid), 6))
        for k, t in enumerate(grid):
            np.testing.assert_array_equal(rows[k], self.fit.state(t))
        np.testing.assert_array_equal(self.fit.state(START), self.fit.x0)
        np.testing.assert_array_equal(self.fit.state(list(grid)), rows)
        np.testing.assert_array_equal(self.fit.state(str(START)), self.fit.x0)
        p = self.fit.predict(END + lo.HOUR, consider={"Cd": 0.3})
        self.assertEqual((p.arc_start, p.start, p.end), (START, END, END + lo.HOUR))
        later = lo.time.grid(END, END + lo.HOUR, step=600.0)
        states, covariances = p.state(later), p.covariance(later)
        self.assertEqual((states.shape, covariances.shape), ((7, 6), (7, 6, 6)))
        for k, t in enumerate(later):
            np.testing.assert_array_equal(states[k], p.state(t))
            np.testing.assert_array_equal(covariances[k], p.covariance(t))
        # Inside the arc the prediction is the estimate's orbit; the consider sigma widens the covariance.
        np.testing.assert_array_equal(p.state(START + 600.0), self.fit.state(START + 600.0))
        formal = self.fit.predict(END + lo.HOUR)
        self.assertGreater(p.covariance(p.end)[1, 1], formal.covariance(p.end)[1, 1])
        self.assertEqual(p.columns[-1], "consider:Cd")
        with self.assertRaises(lo.Error):
            p.state(END + 2 * lo.HOUR)


class ProductsOfAnEstimate(unittest.TestCase):
    """Spec 0042 section 4.12, part 4: a station's passes, its pointing and a TLE of an estimate and of its prediction,
    against those of the flight that the fixes come from."""

    @classmethod
    def setUpClass(cls):
        cls.uni = lo.Universe.load(UNIVERSE)
        cls.fixes = od.simulate_fixes(cls.uni, ORBIT, START, lo.time.grid(START, END, step=60.0), mass=MASS,
                                      velocities=False)
        cls.fixes.sigma_r = 1e-3
        cls.fit = od.estimate(cls.uni, START, END, cls.fixes, mass=MASS)
        cls.prediction = cls.fit.predict(21 * lo.HOUR)
        cls.flight = lo.propagate(cls.uni, ORBIT, START, lo.DAY, mass=MASS)

    def test_the_arc(self):
        self.assertEqual((self.fit.start, self.fit.end), (START, END))

    def test_passes_and_pointing(self):
        flown = products.passes(self.flight, "perth")
        self.assertGreaterEqual(len(flown), 4)
        ours = products.passes(self.prediction, "perth", universe=self.uni)
        self.assertEqual(len(ours), len(flown))
        for a, b in zip(ours, flown):
            self.assertLess(abs(a.start.epoch - b.start.epoch), 3e-3)
            self.assertLess(abs(a.end.epoch - b.end.epoch), 3e-3)
            self.assertAlmostEqual(a.highest.elevation, b.highest.elevation, delta=1e-7)
        # The estimate itself covers its arc alone.
        inside = [p for p in flown if p.start.epoch < END]
        self.assertEqual(len(products.passes(self.fit, "perth", universe=self.uni)), len(inside))
        # The station itself in its name's place.
        station = self.uni.stations["perth"]
        epochs = lo.time.grid(flown[0].start.epoch, flown[0].end.epoch, count=5)
        rows = products.pointing(self.prediction, station, epochs, universe=self.uni)
        np.testing.assert_array_equal(rows, products.pointing(self.prediction, "perth", epochs, universe=self.uni))
        np.testing.assert_allclose(rows, products.pointing(self.flight, station, epochs), rtol=0, atol=1e-4)
        self.assertEqual(len(events.contacts(self.flight, station, hidden_by=[])), len(flown))

    def test_a_tle(self):
        ours = products.fit_tle(self.prediction, universe=self.uni, name="SAT")
        flown = products.fit_tle(self.flight, name="SAT")
        self.assertEqual(ours.samples, flown.samples)
        self.assertAlmostEqual(ours.rms, flown.rms, delta=1e-4)
        self.assertAlmostEqual(ours.tle.mean_motion, flown.tle.mean_motion, delta=1e-7)

    def test_through_a_manoeuvre(self):
        """A burn inside a pass: the pass runs through it, each side of it the estimate's own (spec 0042 4.14)."""
        burn = START + 1.5 * lo.HOUR
        under = self.flight.value(["Earth.longitude(itrf)", "Earth.latitude(itrf)"], [burn - 60.0])[0]
        below = self.uni.stations["perth"].copy()
        below.name, below.longitude, below.latitude = "below", float(under[0]), float(under[1])
        uni = self.uni.copy()
        uni.stations.append(below)
        given = od.Manoeuvre(burn, delta_v=np.array([0.0, 1e-2, 0.0]), estimated=False)
        fit = od.estimate(self.uni, START, END, self.fixes, mass=MASS, manoeuvres=[given], edit=0.0)
        for orbit in (fit, fit.predict(lo.HOUR)):
            seen = products.passes(orbit, "below", universe=uni)
            (through,) = [p for p in seen if p.start.epoch < burn < p.end.epoch]
            self.assertFalse(through.cut_start or through.cut_end)
            rows = products.pointing(orbit, "below", [burn - 1e-3, burn, burn + 1e-3], universe=uni)
            self.assertLess(np.ptp(rows[:, 1]), 1e-4)
            self.assertGreater(abs(rows[1, 3] - rows[0, 3]), 1e-3)
            self.assertLess(abs(rows[2, 3] - rows[1, 3]), 1e-4)

    def test_what_is_refused(self):
        with self.assertRaisesRegex(TypeError, "given as OdResult needs `universe`"):
            products.passes(self.fit, "perth")
        with self.assertRaisesRegex(TypeError, "a Flight, an Oem, an OdResult or a Prediction, not ndarray"):
            products.passes(self.fit.x0, "perth", universe=self.uni)
        moved = self.uni.stations["perth"].copy()
        moved.height = 1.0
        for orbit, universe in ((self.fit, self.uni), (self.flight, None)):
            with self.assertRaisesRegex(ValueError, "'perth' is not one of the universe's as it is given"):
                products.passes(orbit, moved, universe=universe)
        with self.assertRaisesRegex(ValueError, "'perth' is not one of the flight's universe"):
            events.contacts(self.flight, moved)
        # The events are a flight's.
        for find in (events.contacts, events.eclipses):
            with self.assertRaisesRegex(TypeError, "not on OdResult: fly the orbit .* lunorbit.products.passes"):
                find(self.fit)


class Held(unittest.TestCase):
    """Test 3: a result outlives what made it."""

    def oem_of(self, prediction):
        oem = prediction.oem(prediction.start, prediction.end, object_name="TEST", originator="LUNORBIT",
                             creation_date="2026-03-01T12:00:00")
        self.assertEqual(len(oem.segments), 1)
        return oem

    def test_universe(self):
        uni = lo.Universe.load(UNIVERSE)
        epochs = lo.time.grid(START, START + lo.HOUR, step=60.0)
        fixes = od.simulate_fixes(uni, ORBIT, START, epochs, mass=MASS, sigma_r=1e-3, velocities=False, seed=1)
        fit = od.estimate(uni, START, START + lo.HOUR, fixes, mass=MASS)
        del uni, fixes
        gc.collect()
        prediction = fit.predict(START + 2 * lo.HOUR)
        expected = fit.state(START + 1800.0)
        del fit
        gc.collect()
        np.testing.assert_array_equal(prediction.state(START + 1800.0), expected)
        self.assertEqual(prediction.covariance(prediction.end).shape, (6, 6))
        self.oem_of(prediction)

    def test_model(self):
        """In a built model (until part 4): the result keeps the model's object."""
        path = EXAMPLES / "leo_drag.yaml"
        model = lo.model.ModelDescription.read(path.read_text(), file=str(path)).build(directory=EXAMPLES)
        t0 = lo.Epoch("2026-01-01T00:00:00 TDB")
        x0 = np.array([6778.137, 0.0, 0.0, 0.0, 4.766, 6.009])
        epochs = lo.time.grid(t0, t0 + lo.HOUR, step=60.0)
        fixes = od.simulate_fixes(model, t0, x0, epochs, sigma_r=1e-3, velocities=False, seed=1)
        fit = od.estimate(model, t0, t0 + lo.HOUR, fixes, x0=x0)
        np.testing.assert_allclose(od.initial_state(model, fixes, t0, refine=0.0)[:3], x0[:3], rtol=0, atol=5e-3)
        del model
        gc.collect()
        prediction = fit.predict(t0 + 2 * lo.HOUR)
        del fit
        gc.collect()
        self.assertEqual(prediction.state(t0 + 5400.0).shape, (6,))
        self.oem_of(prediction)
        with self.assertRaises(TypeError):  # a model has no dynamics to name
            od.estimate(lo.model.ModelDescription.read(path.read_text(), file=str(path)).build(directory=EXAMPLES), t0,
                        t0 + lo.HOUR, fixes, dynamics="leo")

    def test_run(self):
        with tempfile.TemporaryDirectory() as directory:
            run = od.run(RUN, directory=directory)
            document = run.document
            fit, prediction = run.od, run.prediction
            del run
            gc.collect()
            np.testing.assert_array_equal(fit.q, np.array(document["estimate"]["q"]))
            self.assertEqual(str(prediction.end), document["prediction"]["to"])
            state = prediction.state(prediction.end)
            del fit
            gc.collect()
            np.testing.assert_array_equal(prediction.state(prediction.end), state)
            self.oem_of(prediction)
            # The run's estimate predicted again, by hand: the run's own prediction.
            again = od.run(RUN, directory=directory).od.predict(
                prediction.end, values={"aR": 0.0, "aT": 0.0, "aN": 0.0}, consider={"Cd": 0.3})
            np.testing.assert_allclose(again.state(prediction.end), state, rtol=0, atol=1e-9)


class Documents(unittest.TestCase):
    """The run description's methods, and a field named as a keyword of Python."""

    def test_methods(self):
        d = od.RunDescription.load(RUN)
        self.assertEqual(d, od.RunDescription.read(RUN.read_text(), file=str(RUN)))
        self.assertEqual(od.RunDescription.read(d.write()), d)
        with tempfile.TemporaryDirectory() as directory:
            path = pathlib.Path(directory) / "run.yaml"
            d.save(path)
            self.assertEqual(path.read_text(), d.write())
            self.assertEqual(od.RunDescription.load(path), d)
        self.assertEqual(json.loads(od.RunDescription.schema())["title"], "lunorbit OD run")
        with self.assertRaises(TypeError):
            od.RunDescription.read(RUN.read_text(), str(RUN))
        with self.assertRaisesRegex(lo.Error, "run.yaml"):
            od.RunDescription.read("schema_version: 1\nmdoel: x\n", file="run.yaml")
        with self.assertRaises(lo.Error):
            od.RunDescription.load(pathlib.Path("no/such/run.yaml"))

    def test_keyword(self):
        """`from` is a keyword of Python: the field is `from_` there, `from` in the document."""
        start = lo.Epoch("2026-01-01T06:00:00 GPS")
        p = od.PredictionDescription(duration=3600.0, from_=start)
        self.assertEqual(p.from_, start)
        self.assertIn("from_=", repr(p))
        self.assertEqual(p.to_dict()["from"], "2026-01-01T06:00:00 GPS")
        self.assertEqual(od.PredictionDescription.from_dict(p.to_dict()), p)
        p.from_ = None
        self.assertIsNone(p.from_)
        self.assertNotIn("from", p.to_dict())
        with self.assertRaisesRegex(TypeError, "unknown field 'from'"):
            od.PredictionDescription(**{"from": start})
        d = od.RunDescription.load(RUN)
        d.prediction.from_ = start
        self.assertIn("  from: 2026-01-01T06:00:00 GPS\n", d.write())


class Surface(unittest.TestCase):
    """Test 5: the two modules' names, none of them at the top level."""

    def test_modules(self):
        self.assertEqual(len(od.__all__), 50)
        self.assertEqual(plan.__all__, ["read_result", "result_schema", "run", "schema"])
        for name in od.__all__:
            self.assertTrue(hasattr(od, name), name)
            self.assertFalse(hasattr(lo, name), name)
        for name in ("run_od", "run_plan", "read_sp3", "read_fixes_csv", "write_fixes_csv", "read_run", "write_run",
                     "run_schema", "predict", "oem_product", "read_plan_result", "plan_schema", "plan_result_schema"):
            self.assertFalse(hasattr(lo, name), name)
        self.assertIs(lo.od, od)
        self.assertIs(lo.plan, plan)
        self.assertEqual(json.loads(plan.schema())["title"], "lunorbit manoeuvre plan")
        self.assertIn("burns", json.loads(plan.result_schema())["properties"])
        self.assertIn("estimate", json.loads(od.result_schema())["properties"])
        self.assertIn("stage", json.loads(od.error_schema())["properties"])

    def test_fixes(self):
        """A fix set's file, and its part between two epochs."""
        epochs = lo.time.grid(lo.Epoch("2026-03-01T00:00:00 GPS"), lo.Epoch("2026-03-01T00:10:00 GPS"), step=60.0)
        positions = np.array([[7000.0 + k, 10.0 * k, -5.0 * k] for k in range(len(epochs))])
        fixes = od.FixSet(list(epochs), positions, sigma_r=1e-3)
        with tempfile.TemporaryDirectory() as directory:
            path = pathlib.Path(directory) / "fixes.csv"
            fixes.save(path)
            back = od.FixSet.load(path, sigma_r=1e-3)
        np.testing.assert_allclose(back.positions, positions, rtol=0, atol=1e-9)
        self.assertEqual(back.epochs, fixes.epochs)
        part = fixes.within(epochs[2], epochs[5])
        self.assertEqual(len(part), 4)
        self.assertEqual(part.epochs[0], epochs[2])
        boundaries = od.segment_boundaries(START, START + 6 * lo.HOUR, 5400.0)
        self.assertEqual([b - START for b in boundaries], [5400.0, 10800.0, 16200.0])


if __name__ == "__main__":
    unittest.main()
