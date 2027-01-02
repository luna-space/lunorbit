# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Tracking of an orbit about the Moon from the Earth's stations (spec 0043, "About another body"): what is hidden
against the contacts, an orbit found from its tracking, the geocentric place against the plain difference, what is
refused. The measurements themselves against an independent reference are the engine's tests (test_geocentric.cpp). On
the universe of the guide's section (examples/scenario/lunar_tracking).
"""

import math
import os
import pathlib
import unittest

import numpy as np

import lunorbit as lo
from lunorbit import events, od, products
from lunorbit.orbits import KeplerianOrbit

SOURCE = pathlib.Path(os.environ.get("LUNORBIT_SOURCE_DIR", pathlib.Path(__file__).resolve().parents[2]))
UNIVERSE = SOURCE / "examples" / "scenario" / "lunar_tracking" / "universe.yaml"
START = lo.Epoch("2026-03-01T00:00:00 UTC")
END = START + 6 * lo.HOUR
ORBIT = KeplerianOrbit(
    center="Moon", frame="icrf", semi_major_axis=1837.4, eccentricity=0.001, inclination=math.radians(85.0),
    node=math.radians(40.0), argument_of_perigee=0.0, true_anomaly=0.0,
)  # fmt: skip
STATIONS = ["canberra", "goldstone", "madrid"]
C = 299792.458


class AboutTheMoon(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.uni = lo.Universe.load(UNIVERSE)
        cls.flight = lo.propagate(cls.uni, ORBIT, START, END)
        cls.epochs = lo.time.grid(START, END, step=60.0)
        cls.tracking = od.simulate_tracking(cls.flight, STATIONS, cls.epochs, count=60.0, seed=2,
                                            sigma={"range": 2e-3, "range_rate": 1e-7})
        cls.x_true = ORBIT.state(cls.uni, START)
        cls.fit = od.estimate(cls.uni, START, END, cls.tracking, x0=cls.x_true + [1.0, -0.5, 0.7, 5e-4, -3e-4, 2e-4])

    def test_hidden(self):
        """A station measures where it has contact: above its mask and not through the Moon."""
        open_sky = od.simulate_tracking(self.flight, STATIONS, self.epochs, sigma={"range": 2e-3}, hidden_by=())
        seen = self.tracking.of(kind="range")
        self.assertLess(len(seen), 0.85 * len(open_sky))
        named = od.simulate_tracking(self.flight, STATIONS, self.epochs, sigma={"range": 2e-3}, hidden_by="Moon")
        self.assertEqual(named.epochs, seen.epochs)
        for station in STATIONS:
            held = events.contacts(self.flight, station)
            # The light's way apart, 1.3 s: no epoch near a contact's ends, nor the flight's start.
            edges = [START] + [e for c in held for e in (c.start, c.end)]
            clear = [t for t in self.epochs if all(abs(t - e) > 2.0 for e in edges)]
            self.assertEqual([t for t, by in zip(seen.epochs, seen.station) if by == station and t in clear],
                             [t for t in clear if any(c.start <= t <= c.end for c in held)])
            self.assertGreater(len(clear), 350)

    def test_hidden_as_the_signal_left(self):
        """The Moon hides the spacecraft where the two were as the signal left: 1.3 s after the contact's own end."""
        open_ends = [c.end for c in events.contacts(self.flight, "goldstone", hidden_by=[])]
        end = next(c.end for c in events.contacts(self.flight, "goldstone")
                   if c.end < END and all(abs(c.end - other) > 1.0 for other in open_ends))
        epochs = [end + 0.1 * k for k in range(-20, 41)]
        last = od.simulate_tracking(self.flight, "goldstone", epochs, sigma={"range_one_way": 1e-6})
        self.assertLess(abs(last.epochs[-1] - (end + last.values[-1] / C)), 0.15)

    def test_found(self):
        """The orbit from its tracking, from a start a kilometre off: within its covariance."""
        self.assertTrue(self.fit.converged)
        self.assertEqual(self.fit.edited, 0)
        self.assertLess(abs(self.fit.rms - 1.0), 0.1)
        self.assertLess(np.max(np.abs(self.fit.x0 - self.x_true) / self.fit.sigma), 4.0)
        times = lo.time.grid(START, END, step=300.0)
        apart = np.linalg.norm(self.fit.state(times)[:, :3] - self.flight.state(times)[:, :3], axis=1)
        self.assertLess(apart.max(), 0.02)  # km

    def test_same_from_an_estimate(self):
        """An estimate's states and a prediction's are seen as a flight's are."""
        sigma = {"range": 1e-9}
        exact = od.estimate(self.uni, START, END, od.simulate_tracking(
            self.flight, STATIONS, self.epochs, sigma={"range": 1e-7}), x0=self.x_true)
        a = od.simulate_tracking(self.flight, STATIONS, self.epochs, sigma=sigma)
        b = od.simulate_tracking(exact, STATIONS, self.epochs, sigma=sigma, universe=self.uni)
        self.assertEqual(a.epochs, b.epochs)
        self.assertLess(np.max(np.abs(a.values - b.values)), 1e-6)  # km
        later = exact.predict(END + lo.HOUR)
        after = od.simulate_tracking(later, STATIONS, lo.time.grid(END + 60.0, END + lo.HOUR, step=60.0),
                                     sigma=sigma, universe=self.uni)
        self.assertGreater(len(after), 20)

    def test_geocentric(self):
        """The range is the geocentric one: ten metres from the plain difference of the ephemerides, as the scales of
        the two frames have it."""
        exact = od.simulate_tracking(self.flight, "goldstone", self.epochs, sigma={"range_one_way": 1e-10})
        plain = products.pointing(self.flight, "goldstone", exact.epochs, light_time="receive")[:, 2]
        longer = exact.values - plain
        self.assertTrue(np.all((longer > 5e-3) & (longer < 15e-3)), (longer.min(), longer.max()))
        u = self.uni
        t = exact.epochs[0]
        sun = np.linalg.norm(u.state("Sun", t, center="Earth")[:3])
        scale = 1.550519768e-8 - 6.969290134e-10 + u.bodies["Sun"].gm / sun / C**2
        # The scale's share; what is left is the Earth's motion, a quarter of it at most.
        self.assertLess(abs(longer[0] - scale * plain[0]), 3e-3)

    def test_products(self):
        """Passes and pointing of an estimate about the Moon are the flight's, from the Earth."""
        a = products.pointing(self.flight, "madrid", self.epochs)
        b = products.pointing(self.fit, "madrid", self.epochs, universe=self.uni)
        self.assertLess(np.max(np.abs(a[:, 2] - b[:, 2])), 0.02)
        self.assertEqual(len(products.passes(self.flight, "madrid")),
                         len(products.passes(self.fit, "madrid", universe=self.uni)))

    def test_refused(self):
        fixes = od.FixSet([START + 60.0 * k for k in range(1, 9)], np.zeros((8, 3)), sigma_r=1e-3)
        with self.assertRaisesRegex(lo.Error, "a receiver's fixes are the Earth's"):
            od.estimate(self.uni, START, END, [fixes, self.tracking], x0=self.x_true)
        with self.assertRaisesRegex(lo.Error, "no body named 'Mond'"):
            od.simulate_tracking(self.flight, STATIONS, self.epochs, sigma={"range": 1e-3}, hidden_by="Mond")


if __name__ == "__main__":
    unittest.main()
