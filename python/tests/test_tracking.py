# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Ground stations' tracking in Python (spec 0043): the measurements as columns, the simulator against the products'
pointing and on a flight's own steps (a burn, an impulse, its ends), an orbit from tracking alone, a station's bias,
tracking beside fixes, through the air, a CCSDS message read, what is refused. The measurements themselves against
independent references are the engine's tests (test_tracking.cpp). On the flights' universe (examples/scenario/orbit).
"""

import copy
import math
import os
import pathlib
import tempfile
import unittest

import numpy as np

import lunorbit as lo
from lunorbit import od, products
from lunorbit.orbits import KeplerianOrbit

SOURCE = pathlib.Path(os.environ.get("LUNORBIT_SOURCE_DIR", pathlib.Path(__file__).resolve().parents[2]))
UNIVERSE = SOURCE / "examples" / "scenario" / "orbit" / "universe.yaml"
START = lo.Epoch("2026-03-01T00:00:00 UTC")
END = START + 6 * lo.HOUR
MASS = 150.0
ORBIT = KeplerianOrbit(
    center="Earth", frame="equator", semi_major_axis=6878.0, eccentricity=0.001, inclination=math.radians(97.4),
    node=math.radians(310.0), argument_of_perigee=0.0, true_anomaly=0.0,
)  # fmt: skip
STATIONS = ["kiruna", "perth"]
SIGMA = {"range": 5e-3, "range_rate": 1e-6}


class Columns(unittest.TestCase):
    """The measurements as a table."""

    def setUp(self):
        self.epochs = lo.time.grid(START, START + 90.0, step=30.0)
        self.ranges = od.Tracking(self.epochs, "kiruna", "range", [900.0, 800.0, 750.0, 800.0], 5e-3)

    def test_read_back(self):
        """What was given comes back: one station and kind for all, or one an epoch."""
        t = self.ranges
        self.assertEqual(len(t), 4)
        self.assertEqual(t.stations, ["kiruna"])
        self.assertEqual(t.station, ["kiruna"] * 4)
        self.assertEqual(t.kind, ["range"] * 4)
        np.testing.assert_array_equal(t.values, [900.0, 800.0, 750.0, 800.0])
        np.testing.assert_array_equal(t.sigma, [5e-3] * 4)
        self.assertEqual(t.epochs, list(self.epochs))
        mixed = od.Tracking(self.epochs, ["kiruna", "perth"] * 2, ["range", "range_rate"] * 2,
                            [900.0, 1.0, 800.0, 2.0], [5e-3, 1e-6] * 2, count=10.0)
        self.assertEqual(mixed.stations, STATIONS)
        self.assertEqual(mixed.uplink, mixed.station)
        three_way = od.Tracking(self.epochs, "kiruna", "range", 900.0, 5e-3, uplink="perth")
        self.assertEqual((three_way.station, three_way.uplink), (["kiruna"] * 4, ["perth"] * 4))
        np.testing.assert_array_equal(mixed.count, [0.0, 10.0, 0.0, 10.0])
        self.assertIn("4 measurements from kiruna, perth", repr(mixed))

    def test_joined_and_chosen(self):
        other = od.Tracking(self.epochs, "perth", "elevation", 0.2, 1e-4)
        both = self.ranges + other
        self.assertEqual((len(both), both.stations), (8, STATIONS))
        self.assertEqual(both.of(station="perth").kind, ["elevation"] * 4)
        self.assertEqual(both.of(kind="range").stations, ["kiruna"])
        self.assertEqual(len(both.of(station="perth", kind="range")), 0)
        # An arc holds what its orbit answers for: two seconds after its start at the earliest.
        self.assertEqual(len(both.within(START, 60.0)), 4)
        self.assertEqual(both.within(START, "60 s").epochs, both.within(START, START + 60.0).epochs)
        self.assertEqual([len(both.within(START, 60.0, margin=m)) for m in (0.0, 29.0, 31.0)], [6, 4, 2])
        with self.assertRaisesRegex(lo.Error, "margin -1"):
            both.within(START, 60.0, margin=-1.0)
        self.assertEqual(len(copy.deepcopy(both)), 8)

    def test_refused(self):
        with self.assertRaisesRegex(lo.Error, "4 epochs and 2 of `values`"):
            od.Tracking(self.epochs, "kiruna", "range", [1.0, 2.0], 5e-3)
        with self.assertRaisesRegex(lo.Error, "did you mean 'range_rate'"):
            od.Tracking(self.epochs, "kiruna", "range_rte", 1.0, 5e-3)
        with self.assertRaisesRegex(lo.Error, "sigma"):
            od.Tracking(self.epochs, "kiruna", "range", 1.0, 0.0)
        with self.assertRaisesRegex(lo.Error, "did you mean 'kiruna'"):
            self.ranges.of(station="kirunna")


class Tracked(unittest.TestCase):
    """A flight tracked by two stations, and the orbit found from it."""

    @classmethod
    def setUpClass(cls):
        cls.uni = lo.Universe.load(UNIVERSE)
        cls.truth = cls.uni.copy()
        cls.truth.dynamics["leo"].parameters[0].value = 2.6
        cls.flight = lo.propagate(cls.truth, ORBIT, START, END, mass=MASS)
        cls.epochs = lo.time.grid(START, END, step=10.0)
        cls.tracking = od.simulate_tracking(cls.flight, STATIONS, cls.epochs, sigma=SIGMA, seed=3)
        cls.x_true = ORBIT.state(cls.truth, START)
        cls.guess = cls.x_true + np.array([1.0, -2.0, 1.5, 1e-3, 1e-3, -1e-3])
        cls.fit = od.estimate(cls.uni, START, END, cls.tracking, x0=cls.guess, mass=MASS, estimated=["Cd"])

    def sigmas(self, fit):
        """The state's errors over their formal sigmas."""
        return np.abs(fit.x0 - self.x_true) / fit.sigma[:6]

    def test_simulated(self):
        """The simulator's ranges and angles are the products' pointing within the noise, above the masks alone."""
        t = od.simulate_tracking(self.flight, "kiruna", self.epochs, seed=1,
                                 sigma={"range_one_way": 1e-7, "elevation": 1e-9, "azimuth": 1e-9})
        for kind, column, limit in (("azimuth", 0, 1e-8), ("elevation", 1, 1e-8), ("range_one_way", 2, 1e-5)):
            one = t.of(kind=kind)
            self.assertGreater(len(one), 50)
            seen = products.pointing(self.flight, "kiruna", one.epochs, light_time="receive")
            np.testing.assert_allclose(one.values, seen[:, column], rtol=0, atol=limit, err_msg=kind)
        self.assertGreater(t.of(kind="elevation").values.min(), math.radians(5.0) - 1e-6)
        again = od.simulate_tracking(self.flight, STATIONS, self.epochs, sigma=SIGMA, seed=3)
        np.testing.assert_array_equal(again.values, self.tracking.values)
        # An estimate and a message are orbits as the flight is, with their universe; a station is itself or its name.
        kiruna = self.uni.stations["kiruna"]
        message = products.oem(self.flight, center="Earth", object_name="SAT", originator="ME")
        first = od.simulate_tracking(self.flight, "kiruna", self.epochs, sigma=SIGMA, seed=3)
        same = od.simulate_tracking(message, kiruna, self.epochs, sigma=SIGMA, seed=3, universe=self.truth)
        np.testing.assert_allclose(same.values, first.values, rtol=0, atol=1e-6)

    def test_recovered(self):
        """The orbit and the drag within their formal sigmas' reach, from two kilometres off."""
        fit = self.fit
        self.assertTrue(fit.converged)
        self.assertLess(self.sigmas(fit).max(), 4.5)
        self.assertLess(np.linalg.norm(fit.x0[:3] - self.x_true[:3]), 0.02)
        self.assertLess(abs(fit.parameters["Cd"][0] - 2.6) / fit.sigma[6], 4.5)
        self.assertAlmostEqual(fit.rms, 1.0, delta=0.1)
        self.assertEqual(len(fit.residuals), 0)

    def test_residuals(self):
        """By measurement in the order given, and by station and kind."""
        left = self.fit.tracking
        n = len(self.tracking)
        self.assertEqual((left.residuals.shape, left.elevations.shape, left.used.shape), ((n,), (n,), (n,)))
        self.assertEqual(len(left.tracking), n)
        self.assertEqual(sorted(left.statistics), sorted(f"{s}.{k}" for s in STATIONS for k in SIGMA))
        ranges = left.statistics["perth.range"]
        picked = np.array([s == "perth" and k == "range" for s, k in zip(left.tracking.station, left.tracking.kind)])
        self.assertEqual(ranges.measurements, picked.sum())
        kept = left.residuals[picked & left.used]
        self.assertAlmostEqual(ranges.rms, math.sqrt((kept**2).mean()), delta=1e-12)
        self.assertAlmostEqual(ranges.mean, kept.mean(), delta=1e-12)
        self.assertEqual(sum(s.edited for s in left.statistics.values()), self.fit.edited)
        self.assertEqual(sorted(left.thresholds), sorted(SIGMA))
        self.assertIn("perth.range", repr(left))

    def test_bias(self):
        """A station's bias of 50 m: found where it is estimated, seen in the residuals where it is not."""
        biased = od.simulate_tracking(self.flight, STATIONS, self.epochs, sigma=SIGMA, seed=3,
                                      biases=[od.Bias("perth", "range", 0.05)])
        shift = biased.of(station="perth", kind="range").values - self.tracking.of(station="perth", kind="range").values
        np.testing.assert_allclose(shift, 0.05, rtol=0, atol=1e-9)
        fit = od.estimate(self.uni, START, END, biased, x0=self.guess, mass=MASS, estimated=["Cd"],
                          biases=[od.Bias("perth", "range", sigma=0.1)])
        bias = fit.biases["perth.range"]
        self.assertTrue(bias.estimated)
        self.assertLess(abs(bias.value - 0.05) / bias.sigma, 4.5)
        self.assertEqual(fit.columns[-1], "bias[perth.range]")
        self.assertLess(self.sigmas(fit).max(), 4.5)
        # Given as known: the estimate without a bias, to the last bits of the values' sum.
        known = od.estimate(self.uni, START, END, biased, x0=self.guess, mass=MASS, estimated=["Cd"],
                            biases=[od.Bias("perth", "range", 0.05, estimated=False)])
        np.testing.assert_allclose(known.x0, self.fit.x0, rtol=0, atol=1e-7)
        self.assertEqual((known.biases["perth.range"].value, known.biases["perth.range"].estimated), (0.05, False))
        ignored = od.estimate(self.uni, START, END, biased, x0=self.guess, mass=MASS, estimated=["Cd"])
        self.assertGreater(ignored.rms, 1.5 * fit.rms)

    def test_with_fixes(self):
        """Beside a receiver's fixes: no first state to give, and a better one than either gives alone."""
        fixes = od.simulate_fixes(self.truth, ORBIT, START, lo.time.grid(START, END, step=60.0), mass=MASS,
                                  sigma_r=5e-3, velocities=False, seed=8)
        alone = od.estimate(self.uni, START, END, fixes, mass=MASS, estimated=["Cd"])
        self.assertIsNone(alone.tracking)
        self.assertEqual(alone.biases, {})
        both = od.estimate(self.uni, START, END, [fixes, self.tracking], mass=MASS, estimated=["Cd"])
        self.assertTrue(both.converged)
        self.assertLess(self.sigmas(both).max(), 4.5)
        self.assertTrue(np.all(both.sigma <= np.minimum(alone.sigma, self.fit.sigma) * (1 + 1e-9)))
        self.assertEqual((len(both.residuals), len(both.tracking.residuals)), (len(fixes), len(self.tracking)))
        # A list of tracking is their sum.
        apart = [self.tracking.of(station=s) for s in STATIONS]
        joined = od.estimate(self.uni, START, END, apart, x0=self.guess, mass=MASS, estimated=["Cd"])
        np.testing.assert_allclose(joined.x0, self.fit.x0, rtol=0, atol=1e-7)

    def test_predicted(self):
        """The estimate predicts as one from fixes does, its bias no part of the orbit."""
        fit = od.estimate(self.uni, START, END, self.tracking, x0=self.guess, mass=MASS, estimated=["Cd"],
                          biases=[od.Bias("kiruna", "range", sigma=0.1)])
        prediction = fit.predict("3 h")
        later = lo.propagate(self.truth, ORBIT, START, END + 3 * lo.HOUR, mass=MASS)
        miss = prediction.state(END + 3 * lo.HOUR)[:3] - later.state(END + 3 * lo.HOUR, center="Earth")[:3]
        sigma = math.sqrt(np.trace(prediction.covariance(END + 3 * lo.HOUR)[:3, :3]))
        self.assertLess(np.linalg.norm(miss), 4.5 * sigma)

    def test_air(self):
        """Measured through the air: metres at the mask, the orbit's errors where it is left out of the model."""
        through = od.simulate_tracking(self.flight, STATIONS, self.epochs, sigma=SIGMA, seed=3, troposphere=True)
        fit = od.estimate(self.uni, START, END, through, x0=self.guess, mass=MASS, estimated=["Cd"], troposphere=True)
        self.assertTrue(fit.converged)
        self.assertLess(self.sigmas(fit).max(), 4.5)
        ranges = through.of(kind="range")
        delay = ranges.values - self.tracking.of(kind="range").values
        elevations = np.array([e for e, k in zip(fit.tracking.elevations, through.kind) if k == "range"])
        mapped = delay * np.sin(elevations)
        self.assertGreater(mapped.min(), 1.9e-3)  # 2.3 m at the zenith, less than the cosecant's lower down
        self.assertLess(mapped.max(), 2.7e-3)
        vacuum = od.estimate(self.uni, START, END, through, x0=self.guess, mass=MASS, estimated=["Cd"])
        self.assertGreater(vacuum.rms, 1.2 * fit.rms)

    def test_refused(self):
        """Each error says what to do."""
        def fit(measurements, universe=self.uni, **given):
            return od.estimate(universe, START, END, measurements, **{"mass": MASS, "x0": self.guess, **given})

        with self.assertRaisesRegex(lo.Error, "needs `x0`"):
            fit(self.tracking, x0=None)
        with self.assertRaisesRegex(lo.Error, "tracking.within"):
            od.estimate(self.uni, START, START + lo.HOUR, self.tracking, x0=self.guess, mass=MASS)
        with self.assertRaisesRegex(lo.Error, "did you mean 'perth'"):
            fit(self.tracking, biases=[od.Bias("pert", "range")])
        stranger = od.Tracking([START + 60.0], "kirunna", "range", 1000.0, 5e-3)
        with self.assertRaisesRegex(lo.Error, "kirunna"):
            fit(stranger)
        model = self.uni.model("leo", spacecraft="sat", mass=MASS)
        with self.assertRaisesRegex(lo.Error, "universe"):
            od.estimate(model, START, END, self.tracking, x0=self.guess)
        fixes = od.simulate_fixes(self.truth, ORBIT, START, [START], mass=MASS, sigma_r=5e-3)
        with self.assertRaisesRegex(lo.Error, "one FixSet"):
            fit([fixes, fixes])
        with self.assertRaisesRegex(lo.Error, "names no kind"):
            od.simulate_tracking(self.flight, STATIONS, self.epochs, sigma={})
        with self.assertRaisesRegex(lo.Error, "above zero"):
            od.simulate_tracking(self.flight, STATIONS, self.epochs, sigma={"range": 0.0})


class Steps(unittest.TestCase):
    """The simulator reads a flight where it is asked, not between the minutes of a message: across a burn's ends and an
    impulse, and to the flight's own start and end."""

    @classmethod
    def setUpClass(cls):
        cls.universe = lo.Universe.load(UNIVERSE)
        for station in cls.universe.stations:
            station.mask = -math.pi / 2  # seen through the Earth: every epoch measured
        text = (SOURCE / "examples" / "scenario" / "orbit" / "burns.yaml").read_text(encoding="utf-8")
        text = text.replace("end: 2 h", "end: 10 min").replace("thruster: hall", "thruster: chemical")
        cls.flight = lo.Trajectory.read(text, cls.universe).fly(cls.universe)

    def one_way(self, epoch):
        """The way down from the flight's states alone: where the signal left, from where the station is at the end, and
        what the Earth's field adds to it."""
        station = self.universe.stations["kiruna"]
        place = lo.universe.station_position(station.latitude, station.longitude, station.height)
        turned = self.universe.rotation("itrf", "icrf", epoch) @ place
        light = 0.0
        for _ in range(8):
            sent = self.flight.state(epoch - light, center="Earth")[:3]
            light = np.linalg.norm(sent - turned) / 299792.458
        way, both = light * 299792.458, np.linalg.norm(sent) + np.linalg.norm(turned)
        return way + 2 * 398600.4415 / 299792.458**2 * math.log((both + way) / (both - way))

    def test_where_the_orbit_changes(self):
        arcs = self.flight.arcs
        events = [arc.start.epoch for arc in arcs[1:]]
        self.assertGreater(len(events), 2)
        for event in events:
            epochs = [event + s for s in (-61.0, -7.0, -1.0, 0.5, 3.0, 31.0, 59.0)]
            measured = od.simulate_tracking(self.flight, "kiruna", epochs, sigma={"range_one_way": 1e-12})
            self.assertEqual(len(measured), len(epochs))
            for epoch, value in zip(epochs, measured.values):
                self.assertLess(abs(value - self.one_way(epoch)), 1e-7)  # km

    def test_to_its_ends(self):
        """A flight from and to no whole minute is measured from its start, but for the signal's way, to its end."""
        start, end = self.flight.start.epoch, self.flight.end.epoch
        epochs = [start + 1.0, start + 20.0, end - 20.0, end]
        measured = od.simulate_tracking(self.flight, "kiruna", epochs, sigma={"range": 1e-3})
        self.assertEqual(len(measured), 4)
        with self.assertRaisesRegex(lo.Error, "outside the flight"):
            od.simulate_tracking(self.flight, "kiruna", [end + 1.0], sigma={"range": 1e-3})

    def test_refused(self):
        epochs = [self.flight.start.epoch + 100.0]
        with self.assertRaisesRegex(lo.Error, "a count of -1 s"):
            od.simulate_tracking(self.flight, "kiruna", epochs, sigma={"range_rate": 1e-6}, count=-1.0)
        with self.assertRaisesRegex(lo.Error, "'kiruna' given twice"):
            od.simulate_tracking(self.flight, ["kiruna", "kiruna"], epochs, sigma={"range": 1e-3})
        with self.assertRaisesRegex(lo.Error, "is no number"):
            od.simulate_tracking(self.flight, "kiruna", epochs, sigma={"range": 1e-3},
                                 biases=[od.Bias("kiruna", "range", math.nan)])


class Message(unittest.TestCase):
    """A pass written as a CCSDS Tracking Data Message and read (spec 0043 test 13)."""

    HEADER = """CCSDS_TDM_VERS = 2.0
CREATION_DATE = 2026-03-01T12:00:00
ORIGINATOR = TEST
META_START
TIME_SYSTEM = UTC
PARTICIPANT_1 = KIR-1
PARTICIPANT_2 = 2026-001A
MODE = SEQUENTIAL
PATH = 1,2,1
INTEGRATION_INTERVAL = 1.0
INTEGRATION_REF = END
RANGE_UNITS = km
ANGLE_TYPE = AZEL
META_STOP
DATA_START
"""
    KEYS = {"range": ("RANGE", 2.0), "range_rate": ("DOPPLER_INTEGRATED", 2.0),
            "azimuth": ("ANGLE_1", 180.0 / math.pi), "elevation": ("ANGLE_2", 180.0 / math.pi)}  # fmt: skip
    SIGMA = {**SIGMA, "azimuth": 1e-4, "elevation": 1e-4}

    @classmethod
    def setUpClass(cls):
        uni = lo.Universe.load(UNIVERSE)
        flight = lo.propagate(uni, ORBIT, START, END, mass=MASS)
        cls.sent = od.simulate_tracking(flight, "kiruna", lo.time.grid(START, END, step=60.0), sigma=cls.SIGMA,
                                        count=1.0, seed=5)
        lines = []
        for epoch, kind, value in zip(cls.sent.epochs, cls.sent.kind, cls.sent.values):
            key, factor = cls.KEYS[kind]
            lines.append(f"{key} = {str(epoch).removesuffix(' UTC')} {value * factor:.15g}\n")
        cls.text = cls.HEADER + "".join(lines) + "DATA_STOP\n"

    def read(self, text=None, **given):
        return od.Tracking.read(text or self.text, **{"sigma": self.SIGMA, "two_way": "whole", **given})

    def test_read(self):
        t = self.read(stations={"KIR-1": "kiruna"})
        self.assertGreater(len(t), 60)
        self.assertEqual((t.stations, t.kind), (["kiruna"], self.sent.kind))
        np.testing.assert_allclose(t.values, self.sent.values, rtol=1e-14, atol=1e-14)
        np.testing.assert_array_equal(t.sigma, self.sent.sigma)
        np.testing.assert_array_equal(t.count, self.sent.count)
        self.assertLess(max(abs(a - b) for a, b in zip(t.epochs, self.sent.epochs)), 1e-6)
        self.assertEqual(self.read().stations, ["KIR-1"])
        fewer = self.read(skip=["ANGLE_1", "ANGLE_2"], sigma=SIGMA)
        self.assertEqual(set(fewer.kind), {"range", "range_rate"})

    def test_load(self):
        with tempfile.TemporaryDirectory() as directory:
            path = pathlib.Path(directory) / "pass.tdm"
            path.write_text(self.text)
            t = od.Tracking.load(path, sigma=self.SIGMA, two_way="whole")
            np.testing.assert_array_equal(t.values, self.read().values)
            path.write_text(self.text.replace("PATH = 1,2,1", "PATH = 1,2,1,2"))
            with self.assertRaisesRegex(lo.Error, r"pass\.tdm.*PATH"):
                od.Tracking.load(path, sigma=self.SIGMA, two_way="whole")

    def test_written(self):
        """Tracking written as a message and read back: the same measurements, tagged to a nanosecond."""
        sent = {"spacecraft": "2026-001A", "originator": "TEST"}
        for way in ("whole", "half"):
            text = self.sent.write(**sent, two_way=way, stations={"kiruna": "KIR-1"})
            self.assertRegex(text, r"PARTICIPANT_1 += KIR-1\n")
            t = self.read(text, two_way=way, stations={"KIR-1": "kiruna"})
            self.assertEqual((t.stations, len(t)), (["kiruna"], len(self.sent)))
            for kind in self.SIGMA:
                ours, back = self.sent.of(kind=kind), t.of(kind=kind)
                np.testing.assert_allclose(back.values, ours.values, rtol=1e-14, atol=1e-14)
                np.testing.assert_array_equal(back.count, ours.count)
                self.assertLess(max(abs(a - b) for a, b in zip(back.epochs, ours.epochs)), 1e-9)
        # Through a file, its date given; angles and one-way ranges alone leave nothing to agree on.
        with tempfile.TemporaryDirectory() as directory:
            path = pathlib.Path(directory) / "pass.tdm"
            self.sent.save(path, **sent, two_way="whole", creation_date="2026-03-02T00:00:00")
            self.assertRegex(path.read_text(), "CREATION_DATE += 2026-03-02T00:00:00")
            self.assertEqual(len(od.Tracking.load(path, sigma=self.SIGMA, two_way="whole")), len(self.sent))
        angles = self.sent.of(kind="azimuth") + self.sent.of(kind="elevation")
        self.assertEqual(len(self.read(angles.write(**sent), two_way=None)), len(angles))

    def test_not_written(self):
        sent = {"spacecraft": "2026-001A", "originator": "TEST", "two_way": "whole"}
        with self.assertRaisesRegex(lo.Error, "say two_way 'whole'"):
            self.sent.write(**{**sent, "two_way": None})
        with self.assertRaisesRegex(lo.Error, r"stations\['perth'\]: no station of the tracking"):
            self.sent.write(**sent, stations={"perth": "PER-1"})
        other = od.Tracking(self.sent.epochs[:2], "perth", "elevation", 0.2, 1e-4)
        with self.assertRaisesRegex(lo.Error, "two stations named 'perth' in the message"):
            (self.sent + other).write(**sent, stations={"kiruna": "perth"})
        light = od.Tracking(self.sent.epochs[:1], "kiruna", "laser_range", 900.0, 1e-5,
                            light=od.LaserLight(wavelength=0.532, pressure=1000.0, temperature=280.0, humidity=50.0))
        with self.assertRaisesRegex(lo.Error, "laser_range"):
            light.write(**sent)
        with self.assertRaises(TypeError):
            self.sent.write("2026-001A", "TEST")

    def test_asked_for(self):
        """What the message leaves open is asked for, never guessed."""
        with self.assertRaisesRegex(lo.Error, "two_way"):
            self.read(two_way=None)
        with self.assertRaisesRegex(lo.Error, "'whole'"):
            self.read(two_way="double")
        with self.assertRaisesRegex(lo.Error, "'included'"):
            self.read(delays="some")
        with self.assertRaisesRegex(lo.Error, "turnaround = -1"):
            self.read(turnaround=-1.0)
        with self.assertRaisesRegex(lo.Error, "azimuth"):
            self.read(sigma=SIGMA)
        with self.assertRaisesRegex(lo.Error, "did you mean 'range'"):
            self.read(sigma={"rang": 1.0})


class Ends(unittest.TestCase):
    """A prediction's length is counted in the scale the arc's end was given in."""

    def test_predicted_length(self):
        uni = lo.Universe.load(UNIVERSE)
        fixes = od.simulate_fixes(uni, ORBIT, START, lo.time.grid(START, START + lo.HOUR, step=60.0), mass=MASS,
                                  sigma_r=5e-3, velocities=False, seed=2)
        fit = od.estimate(uni, START, START + lo.HOUR, fixes, mass=MASS)
        self.assertEqual(fit.predict("1 h").end, START + 2 * lo.HOUR)


if __name__ == "__main__":
    unittest.main()
