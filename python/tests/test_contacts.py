# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""A flight's contacts with ground stations (spec 0037 section 4.1, test 6b): `lunorbit.events.contacts` on test 3's low
lunar orbit over a day from three of the Deep Space Network's antennas, against SpiceyPy's gfoclt and azlcpo
(oracle/independent/data/station_view_reference.txt, gen_station_view_reference.py)."""

import math
import pathlib
import sys
import unittest

import numpy as np

from lunorbit import events
from lunorbit import problem as pb
from lunorbit.universe import Universe
from lunorbit.trajectory import Trajectory

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))

from test_flight_events import DE440S, GM, PCK, SOURCE, START, day, seconds  # noqa: E402

REFERENCE = SOURCE / "oracle" / "independent" / "data" / "station_view_reference.txt"
TEN = math.radians(10.0)


def universe(mask="10 deg"):
    return Universe.read(f"""schema_version: 1
kind: universe
name: view
constants:
  - {PCK}
ephemerides:
  - {DE440S}
bodies:
  - name: Moon
    gm: {GM[0]!r} km^3/s^2
    shape:
      equatorial_radius: 1737.4 km
  - name: Earth
    gm: {GM[1]!r} km^3/s^2
    shape:
      equatorial_radius: 6378.1366 km
      flattening: {(6378.1366 - 6356.7519) / 6378.1366!r}
  - name: Sun
    gm: {GM[2]!r} km^3/s^2
spacecraft:
  - name: probe
axes:
  - name: earth_fixed
    type: body_fixed
    body: Earth
    model: iau
dynamics:
  - name: selene
    center: Moon
    forces:
      - type: point_mass
        body: Moon
      - type: third_body
        body: Earth
      - type: third_body
        body: Sun
stations:
  - name: goldstone
    body: Earth
    axes: earth_fixed
    latitude: {35 + 20 / 60 + 23.61416 / 3600!r} deg
    longitude: {243 + 7 / 60 + 30.74007 / 3600 - 360!r} deg
    height: 951.499 m
    mask: {mask}
  - name: canberra
    body: Earth
    axes: earth_fixed
    latitude: {-(35 + 23 / 60 + 54.52383 / 3600)!r} deg
    longitude: {148 + 58 / 60 + 55.07191 / 3600!r} deg
    height: 692.020 m
    mask: {mask}
  - name: madrid
    body: Earth
    axes: earth_fixed
    latitude: {40 + 25 / 60 + 32.23805 / 3600!r} deg
    longitude: {355 + 44 / 60 + 45.25141 / 3600 - 360!r} deg
    height: 837.051 m
    mask: {mask}
""").resolved()


def reference():
    """Each station's windows above 10 deg with the windows the Moon hides it taken out, each edge with its cause."""
    above, hidden = {}, {}
    for line in REFERENCE.read_text().splitlines():
        f = line.split()
        if f[0] == "edge":
            (above if f[2] == "above" else hidden).setdefault(f[1], []).append((float(f[3]), float(f[4])))
    out = {}
    for name, windows in above.items():
        for a, b in windows:
            at, cause = a, "mask"
            for lo, hi in hidden[name]:
                if hi <= at or lo >= b:
                    continue
                if lo > at:
                    out.setdefault(name, []).append((at, lo, cause, "Moon"))
                at, cause = hi, "Moon"
            if at < b:
                out.setdefault(name, []).append((at, b, cause, "mask"))
    return out


class Visibility(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.u = universe()
        cls.t = day(cls.u)
        cls.flight = cls.t.fly(cls.u, rtol=1e-13, atol=1e-13)

    def test_contacts(self):
        found = events.contacts(self.flight)
        expected = reference()
        self.assertEqual({c.station for c in found}, set(expected))
        starts = [seconds(c.start) for c in found]
        self.assertEqual(starts, sorted(starts))
        worst = 0.0
        for name, windows in expected.items():
            mine = [c for c in found if c.station == name]
            self.assertEqual(len(mine), len(windows), name)
            for c, (a, b, began, ended) in zip(mine, windows):
                worst = max(worst, abs(seconds(c.start) - a), abs(seconds(c.end) - b))
                self.assertEqual((c.starts_at, c.ends_at), (began, ended))
                self.assertAlmostEqual(c.duration, b - a, delta=5e-3)
                self.assertGreaterEqual(c.highest, TEN - 1e-9)
                self.assertGreaterEqual(c.highest_at - c.start, 0.0)
                self.assertGreaterEqual(c.end - c.highest_at, 0.0)
        print(f"  {len(found)} contacts from three stations against gfoclt and azlcpo: {worst:.1e} s")
        self.assertLess(worst, 3e-3)
        madrid = [c for c in found if c.station == "madrid"]
        self.assertTrue(madrid[0].cut_start)
        self.assertTrue(madrid[-1].cut_end)
        self.assertEqual(sum(c.cut_start for c in found), 1)

    def test_the_highest_elevation(self):
        # Canberra's passes: against its elevation read every second.
        found = events.contacts(self.flight, ["canberra"])
        for c in found:
            times = [*(c.start + k for k in range(math.ceil(c.duration))), c.end]
            read = self.flight.value({"e": "canberra.elevation"}, times)["e"]
            self.assertLess(abs(float(np.max(read)) - c.highest), 1e-7)

    def test_one_elevation_for_every_station_and_no_body_in_the_way(self):
        # 10 deg given in place of masks of 25 deg: the same contacts; without the Moon in the way one a pass.
        u = universe("25 deg")
        given = events.contacts(self.t.fly(u, rtol=1e-13, atol=1e-13), elevation=TEN)
        masks = events.contacts(self.flight)
        self.assertEqual(len(given), len(masks))
        for a, b in zip(given, masks):
            self.assertLess(abs(a.start - b.start), 2e-3)
            self.assertLess(abs(a.end - b.end), 2e-3)
        through = events.contacts(self.flight, hidden_by=())
        self.assertEqual(sorted(c.station for c in through), ["canberra", "goldstone", "madrid", "madrid"])
        self.assertTrue(all((c.starts_at, c.ends_at) == ("mask", "mask") for c in through))

    def test_merged(self):
        found = events.contacts(self.flight)
        joined = events.intervals(found)
        self.assertTrue(all(b[0] - a[1] > 0.0 for a, b in zip(joined, list(joined)[1:])))
        start = self.flight.arcs[0].start.epoch
        times = [start + 60.0 * k for k in range(1441)]
        heads = {f"{s}-{k}": f"{s}.{f}" for s in ("goldstone", "canberra", "madrid")
                 for k, f in (("mask", "above_mask"), ("moon", "clearance(Moon)"))}
        v = self.flight.value(heads, times)
        seen = np.any([(v[f"{s}-mask"] >= 0.0) & (v[f"{s}-moon"] >= 0.0)
                       for s in ("goldstone", "canberra", "madrid")], axis=0)
        self.assertTrue(np.array_equal(seen, joined.contains(times)))
        self.assertEqual(len(events.intervals([])), 0)
        # The same times from the conditions themselves: each station's mask and the Moon out of the way.
        conditions = events.Intervals()
        for s in ("goldstone", "canberra", "madrid"):
            conditions |= self.flight.intervals(f"{s}.above_mask >= 0 rad") & self.flight.intervals(
                f"{s}.clearance(Moon) >= 0 km"
            )
        self.assertEqual(len(conditions), len(joined))
        for a, b in zip(conditions, joined):
            self.assertLess(max(abs(a[0] - b[0]), abs(a[1] - b[1])), 2e-3)

    def test_an_arc_until_the_moon_is_out_of_the_way(self):
        # The clearance as an arc's event and as a constraint at its end: the first time it comes out from behind the
        # Moon for Canberra, as the crossings have it.
        crossings = self.flight.crossings({"out": "canberra.clearance(Moon) = 0 km"})
        t = day(self.u)
        t.timeline[1].end = "canberra.clearance(Moon) = 0 km rising"
        flown = t.fly(self.u, rtol=1e-13, atol=1e-13, dense=False)
        first = next(c for c in crossings if c.rising)
        self.assertLess(abs(flown.arcs[0].end.epoch - first.epoch), 2e-3)
        problem = pb.Problem.read("""schema_version: 1
kind: problem
name: seen
constraints:
  out: canberra.clearance(Moon) >= 0 km @ day.end
""", self.u, t)
        solution = pb.solve(self.u, t, problem)
        self.assertLess(abs(solution.row("constraints.out").value), 1e-6)

    def test_two_halves_that_meet_to_within_milliseconds(self):
        # The day as two halves from its two ends, the second one's 5 ms late as a file's rounded values leave them: one
        # run, the same contacts and eclipses, none cut where they meet (in Madrid's and the Moon's: 11:00 is in both).
        for late in (5e-3, -5e-3):
            end = self.flight.arcs[0].end
            x = [float(v) for v in end.x]
            t0 = self.flight.arcs[0].start.epoch
            t = Trajectory.read(f"""schema_version: 2
kind: trajectory
name: halves
spacecraft: probe
timeline:
  - name: start
    type: control
    epoch: {t0}
    mass: 500 kg
    orbit:
      type: cartesian
      center: Moon
      frame: icrf
      x: {START[1][0]!r} km
      y: {START[1][1]!r} km
      z: {START[1][2]!r} km
      vx: {START[1][3]!r} km/s
      vy: {START[1][4]!r} km/s
      vz: {START[1][5]!r} km/s
  - name: first
    dynamics: selene
    end: 12 h
  - name: meet
    type: match
  - name: second
    dynamics: selene
    end: 12 h
  - name: stop
    type: control
    epoch: {end.epoch + late}
    mass: 500 kg
    orbit:
      type: cartesian
      center: Moon
      frame: icrf
      x: {x[0]!r} km
      y: {x[1]!r} km
      z: {x[2]!r} km
      vx: {x[3]!r} km/s
      vy: {x[4]!r} km/s
      vz: {x[5]!r} km/s
""", self.u)
            flight = t.fly(self.u, rtol=1e-13, atol=1e-13)
            whole = events.contacts(self.flight)
            halves = events.contacts(flight)
            self.assertEqual([(c.station, c.starts_at, c.ends_at, c.cut_start, c.cut_end) for c in whole],
                             [(c.station, c.starts_at, c.ends_at, c.cut_start, c.cut_end) for c in halves])
            self.assertLess(max(abs(a.start - b.start) for a, b in zip(whole, halves)), 0.02)
            shadows = [events.eclipses(f) for f in (self.flight, flight)]
            self.assertEqual(*[[(e.body, e.cut_start, e.cut_end) for e in found] for found in shadows])
            middle = flight.arcs[0].end.epoch + late / 2.0
            self.assertTrue(flight.value({"r": "Moon.radius"}, [middle])["r"][0] > 1800.0)
        with self.assertRaisesRegex(Exception, "is outside the flight"):
            self.flight.value({"r": "Moon.radius"}, [end.epoch + 0.01])

    def test_errors(self):
        with self.assertRaisesRegex(ValueError, "no station perth in the universe: it has goldstone, canberra, madrid"):
            events.contacts(self.flight, ["perth"])


if __name__ == "__main__":
    unittest.main()
