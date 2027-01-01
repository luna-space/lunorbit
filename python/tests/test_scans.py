# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""lunorbit.problem's scans (spec 0040 section 5, tests 7 to 9): windows on points made up; and a guess tool of this
file scanned over its departures on one thread and on eight, a point's worse answer repaired from its neighbours', the
window followed around the best departure. The tool is a transfer between two circles about the Earth by two impulses
that arrives at a given epoch, guessed by Lambert's conic: its least is Hohmann's where the time is his, and elsewhere
the least of Lambert's conics over the place of the arrival."""

import csv
import dataclasses
import math
import pathlib
import tempfile
import unittest

import numpy as np

import lunorbit
from lunorbit import Epoch, orbits
from lunorbit import problem as pb
from lunorbit.universe import Universe

GM = 398600.4415
R1, R2 = 7000.0, 8000.0
ARRIVAL = Epoch("2026-01-02T12:00:00 TDB")
HALF = math.pi * math.sqrt((0.5 * (R1 + R2)) ** 3 / GM)  # Hohmann's time: half his ellipse's period
HOHMANN = math.sqrt(GM / R1) * (math.sqrt(2.0 * R2 / (R1 + R2)) - 1.0) + math.sqrt(GM / R2) * (
    1.0 - math.sqrt(2.0 * R1 / (R1 + R2))
)
UNIVERSE = f"""schema_version: 1
kind: universe
name: earth
bodies:
  - name: Earth
    gm: {GM} km^3/s^2
    radius: 6378.1363 km
spacecraft:
  - name: sat
dynamics:
  - name: kepler
    center: Earth
    forces:
      - type: point_mass
        body: Earth
"""


@dataclasses.dataclass(frozen=True)
class Transfer:
    """An answer as its draft reads it."""

    departure: Epoch
    delta_v: float  # [km/s]
    kicks: tuple[float, float]
    time_of_flight: float  # [s]


@dataclasses.dataclass(frozen=True)
class TransferGuess(pb.ScenarioDraft):
    def read(self, solution: pb.Solution) -> Transfer:
        lines = {"k1": "delta_v @ kick1.end", "k2": "delta_v @ kick2.end", "t": "epoch @ kick2.end since start"}
        v = solution.trajectory.fly(solution.universe, dense=False).value(lines)
        start = next(e for e in solution.trajectory.timeline if e.name == "start")
        return Transfer(start.epoch.value, v["k1"] + v["k2"], (v["k1"], v["k2"]), v["t"])


def circle(radius, place):
    """A circle's position and velocity in ICRF's x-y plane, `place` [rad] from x."""
    c, s = math.cos(place), math.sin(place)
    return radius * np.array([c, s, 0.0]), math.sqrt(GM / radius) * np.array([-s, c, 0.0])


def kicks(tof, place, revolutions=0):
    """The two impulses of Lambert's conic from the lower circle's x axis to the upper circle's `place` in `tof`, and
    the velocity it arrives with."""
    (r1, c1), (r2, c2) = circle(R1, 0.0), circle(R2, place)
    v1, v2 = orbits.lambert(r1, r2, tof, GM, revolutions=revolutions)
    return v1 - c1, c2 - v2, v2


def least(tof):
    """The least of the two impulses' sum [km/s] over the place of the arrival: every degree, then a golden section."""

    def cost(place):
        first, second, _ = kicks(tof, place)
        return float(np.linalg.norm(first) + np.linalg.norm(second))

    places = np.radians(np.arange(1.0, 360.0))
    k = int(np.argmin([cost(p) for p in places]))
    a, b = places[max(k - 1, 0)], places[min(k + 1, len(places) - 1)]
    golden = 0.5 * (math.sqrt(5.0) - 1.0)
    for _ in range(80):
        c, d = b - golden * (b - a), a + golden * (b - a)
        a, b = (a, d) if cost(c) < cost(d) else (c, b)
    return cost(0.5 * (a + b))


def transfer_guess(universe, departure, *, revolutions=0, at_most=None, free_departure=False):
    """The guess tool: from the lower circle at `departure` to the upper one at ARRIVAL by Lambert's conic to the place
    170 deg on with `revolutions` whole revolutions, each impulse free in its size (up to `at_most` [km/s]) and its
    direction in the plane, the least of their sum asked. No transfer where the departure is not before the arrival or
    no such conic is: a ValueError."""
    tof = ARRIVAL - departure
    if not tof > 0.0:
        raise ValueError("transfer_guess: the departure is not before the arrival")
    place = math.radians(170.0)
    try:
        first, second, arriving = kicks(tof, place, revolutions)
    except lunorbit.Error:
        raise ValueError(f"transfer_guess: no conic of {revolutions} revolutions in {tof:.0f} s") from None

    def kick(name, impulse, velocity):
        # The direction in TNW: the angle from the velocity towards T x W, in the plane.
        along = velocity / np.linalg.norm(velocity)
        angle = math.atan2(impulse @ np.cross(along, [0.0, 0.0, 1.0]), impulse @ along)
        size = float(np.linalg.norm(impulse))  # a guess stays within its limits
        bound = "" if at_most is None else f"{at_most!r} km/s"
        return f"""  - name: {name}
    type: impulse
    delta_v: ~ {size if at_most is None else min(size, at_most)!r} km/s in (0 km/s, {bound}) | 1 m/s
    law:
      type: spherical
      frame: tnw
      in_plane: ~ {angle!r} rad | 0.01 rad
      out_of_plane: 0 rad
"""

    trajectory = f"""schema_version: 2
kind: trajectory
name: transfer
spacecraft: sat
timeline:
  - name: start
    type: control
    epoch: {"~ " if free_departure else ""}{departure}{" | 1 min" if free_departure else ""}
    mass: 1000 kg
    orbit:
      type: keplerian
      center: Earth
      frame: icrf
      semi_major_axis: {R1} km
      eccentricity: 0
      inclination: 0 rad
      node: 0 rad
      argument_of_perigee: 0 rad
      true_anomaly: 0 rad
{kick("kick1", first, circle(R1, 0.0)[1])}  - name: transfer
    dynamics: kepler
    end: {ARRIVAL}
{kick("kick2", second, arriving)}"""
    problem = f"""schema_version: 1
kind: problem
name: transfer
objective: minimise delta_v
constraints:
  radius: Earth.radius = {R2} km @ kick2.end | 1 cm
  speed: Earth.speed = {math.sqrt(GM / R2)!r} km/s @ kick2.end | 0.01 mm/s
  level: Earth.radial_velocity = 0 km/s @ kick2.end | 0.01 mm/s
"""
    return TransferGuess(universe, trajectory, problem)


def point(value, objective, status="solved"):
    return pb.ScanPoint(value, status, "converged", objective if status == "solved" else None)


class Windows(unittest.TestCase):
    """Test 9: windows on points made up."""

    def test_parabola(self):
        # f = x^2 at whole steps, the limit 2.5: between f( 1 ) = 1 and f( 2 ) = 4, linear there, at x = 1.5.
        scan = pb.Scan(tuple(point(float(x), float(x * x)) for x in range(-4, 5)))
        self.assertEqual(scan.best().value, 0.0)
        (w,) = scan.windows(limit=2.5)
        self.assertEqual((w.opens, w.closes, w.opened_by, w.closed_by), (-1.5, 1.5, "limit", "limit"))
        self.assertEqual(w.length, 3.0)
        self.assertEqual(scan.windows(within=2.5), [w])
        (whole,) = scan.windows(limit=100.0)
        self.assertEqual((whole.opens, whole.closes, whole.opened_by, whole.closed_by), (-4.0, 4.0, "scan", "scan"))
        with self.assertRaisesRegex(ValueError, "one of within and limit"):
            scan.windows()

    def test_gaps_and_epochs(self):
        # Two windows, one between refused points and one cut by a failed one, over epochs; the most of a mass.
        t0 = Epoch("2028-03-01T00:00:00 TDB")
        status = ["refused", "solved", "solved", "refused", "solved", "solved", "solved", "failed"]
        mass = [None, 280.0, 281.0, None, 270.0, 282.0, 281.5, None]
        points = tuple(point(t0 + 600.0 * k, m, s) for k, (s, m) in enumerate(zip(status, mass)))
        scan = pb.Scan(points, maximise=True)
        self.assertEqual(scan.best().objective, 282.0)
        first, second = scan.windows(within=3.0)
        self.assertEqual((first.opens - t0, first.closes - t0), (600.0, 1200.0))
        self.assertEqual((first.opened_by, first.closed_by), ("refused", "refused"))
        self.assertEqual((second.opened_by, second.closed_by), ("limit", "failed"))
        self.assertAlmostEqual(second.opens - t0, 2400.0 + 600.0 * 9.0 / 12.0, places=6)
        self.assertEqual(second.closes - t0, 3600.0)
        self.assertEqual(second.best.objective, 282.0)
        self.assertEqual(pb.Scan((points[0],)).windows(within=1.0), [])
        with self.assertRaisesRegex(ValueError, "no solved point"):
            pb.Scan((points[0],)).best()


class Transfers(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.universe = Universe.read(UNIVERSE).resolved()

    def guess(self, departure, **settings):
        return transfer_guess(self.universe, departure, **settings)

    def test_departures(self):
        # Test 8: departures every five minutes on eight threads, each impulse 500 m/s at the most: refused where the
        # tool has no transfer, failed where the two impulses' least sum is beyond what the limits allow, solved
        # between, and the same answers on one thread.
        times = [ARRIVAL - HALF + 300.0 * k for k in range(-8, 13)]
        columns = {"apogee [km]": "Earth.apogee_radius @ transfer.start", "flight": "epoch @ kick2.end since start"}
        columns["first"] = lambda t: t.kicks[0]
        heard = []
        scan = pb.scan(lambda t: self.guess(t, at_most=0.5), times, threads=8, columns=columns, progress=heard.append)
        self.assertEqual(len(heard), len(times))
        free = pb.scan(self.guess, times, threads=8)

        def expected(t, unlimited):
            if not ARRIVAL - t > 0.0:
                return "refused"
            return "solved" if unlimited.objective <= 1.0 else "failed"

        self.assertEqual([p.status for p in scan.points], [expected(t, p) for t, p in zip(times, free.points)])
        self.assertEqual([p.status for p in scan.points].count("failed"), 8)
        # The answers: Hohmann's where the time is his, the least of Lambert's conics elsewhere.
        self.assertEqual(scan.best().value, times[8])
        self.assertAlmostEqual(scan.best().objective, HOHMANN, delta=1e-9)
        for k in (0, 5, 9, 12, 17):
            self.assertAlmostEqual(free.points[k].objective, least(ARRIVAL - times[k]), delta=1e-9)
        (near,) = scan.windows(within=0.1)
        self.assertEqual((near.opened_by, near.closed_by), ("limit", "limit"))
        self.assertTrue(times[5] < near.opens < times[6] and times[10] < near.closes < times[11])
        (whole,) = scan.windows(limit=1.0)
        self.assertEqual((whole.opens, whole.closes), (times[3], times[13]))
        self.assertEqual((whole.opened_by, whole.closed_by), ("failed", "failed"))
        for p in scan.solved:
            transfer = p.read()
            self.assertEqual(p.columns["first"], transfer.kicks[0])
            self.assertAlmostEqual(p.columns["flight"], ARRIVAL - p.value, delta=1e-5)
            self.assertAlmostEqual(p.objective, transfer.delta_v, delta=1e-12)
            self.assertTrue(max(transfer.kicks) <= 0.5 * (1.0 + 1e-12))
            self.assertGreater(p.columns["apogee [km]"], R2 - 1e-6)
        refused = next(p for p in scan.points if p.status == "refused")
        self.assertIn("not before the arrival", refused.reason)
        with self.assertRaisesRegex(ValueError, "is refused"):
            refused.read()
        failed = next(p for p in scan.points if p.status == "failed")
        self.assertFalse(failed.solution.converged and failed.solution.met)
        few = [p.value for p in scan.solved][:4]
        alone = pb.scan(lambda t: self.guess(t, at_most=0.5), few, columns=columns)
        for a, b in zip(alone.points, scan.solved):
            self.assertEqual((a.objective, dict(a.columns)), (b.objective, dict(b.columns)))
        # The files: the table, and each solved point's scenario, which flies as it was answered.
        with tempfile.TemporaryDirectory() as folder:
            universe = pathlib.Path(folder) / "universe.yaml"
            universe.write_text(UNIVERSE, encoding="utf-8")
            path = scan.write(folder, universe)
            with path.open(encoding="utf-8") as file:
                rows = list(csv.DictReader(file))
            self.assertEqual([r["status"] for r in rows], [p.status for p in scan.points])
            k = next(k for k, p in enumerate(scan.points) if p.solved)
            self.assertEqual(float(rows[k]["objective"]), scan.points[k].objective)
            scenario = pb.Scenario.load(pathlib.Path(folder) / f"point_{k:03d}" / "scenario.yaml")
            values = scenario.trajectory.fly(scenario.universe, dense=False).value(
                {"radius": "Earth.radius @ kick2.end", "level": "Earth.radial_velocity @ kick2.end"}
            )
            self.assertAlmostEqual(values["radius"], R2, delta=1e-5)
            self.assertAlmostEqual(values["level"], 0.0, delta=1e-8)

    def test_carry(self):
        # Test 9: about three times Hohmann's time his conic flown once around more is the least, and the conic without
        # a revolution another optimum, far worse. A point started on that one takes its neighbours' answer.
        times = [ARRIVAL - 3.0 * HALF + 300.0 * k for k in range(-2, 2)]
        good = pb.scan(lambda t: self.guess(t, revolutions=1), times, threads=4)
        self.assertTrue(all(p.solved for p in good.points))
        self.assertAlmostEqual(good.points[2].objective, HOHMANN, delta=1e-9)

        def worse(departure):
            return self.guess(departure, revolutions=0 if departure == times[1] else 1)

        own = pb.scan(worse, times, threads=4)
        gap = own.points[1].objective - good.points[1].objective
        self.assertGreater(gap, 1.0)
        repaired = pb.scan(worse, times, threads=4, carry=True)
        for a, b in zip(repaired.points, good.points):
            self.assertLess(a.objective - b.objective, 1e-6)
        self.assertIn(repaired.points[1].start, (times[0], times[2]))
        # With a margin, only an answer better by more than it is carried: the points a little worse stay as they were.
        kept = pb.scan(worse, times, threads=4, carry=True, carry_margin=2.0 * gap)
        self.assertEqual([p.objective for p in kept.points], [p.objective for p in own.points])
        self.assertEqual([p.start for p in kept.points], [None] * 4)
        mended = pb.scan(worse, times, threads=4, carry=True, carry_margin=0.5 * gap)
        self.assertLess(mended.points[1].objective - good.points[1].objective, 1e-6)
        self.assertEqual([p.start is None for p in mended.points], [True, False, True, True])
        # A departure the tool has no conic of one revolution for is refused, and no neighbour's answer carried to it.
        short = pb.scan(lambda t: self.guess(t, revolutions=1), [*times, times[-1] + 300.0], threads=4, carry=True)
        self.assertEqual(short.points[-1].status, "refused")
        self.assertIn("no conic of 1 revolutions", short.points[-1].reason)

    def test_follow(self):
        # Test 7: the departure free: the solver's is Hohmann's, the least of the points followed around it, and the
        # window closes on the limit on both sides.
        guess = self.guess(ARRIVAL - HALF - 200.0, free_departure=True)
        answer = guess.solve()
        best = guess.read(answer)
        self.assertAlmostEqual(best.delta_v, HOHMANN, delta=1e-9)
        self.assertAlmostEqual(best.time_of_flight, HALF, delta=1e-3)
        limit = best.delta_v + 0.002
        scan = pb.follow(
            answer, "timeline.start.epoch", 30.0, at_most=limit, draft=guess,
            columns={"flight": lambda t: t.time_of_flight},
        )  # fmt: skip
        self.assertTrue(all(p.solved for p in scan.points), [p.reason for p in scan.points])
        self.assertAlmostEqual(scan.best().objective, best.delta_v, delta=1e-7)
        self.assertEqual(scan.best().value, best.departure)
        (window,) = scan.windows(limit=limit)
        self.assertEqual((window.opened_by, window.closed_by), ("limit", "limit"))
        # Either side the sum grows by 20 m/s over five minutes, as the square: 2 m/s at 95 s.
        self.assertTrue(180.0 < window.length < 195.0, window.length)
        self.assertEqual(len(scan.points), 9)
        for p in scan.points:
            self.assertAlmostEqual(p.columns["flight"], ARRIVAL - p.value, delta=1e-5)
            self.assertAlmostEqual(p.objective, least(ARRIVAL - p.value), delta=1e-9)

    def test_errors(self):
        times = [ARRIVAL - HALF, ARRIVAL - HALF]
        with self.assertRaisesRegex(ValueError, "rising order"):
            pb.scan(self.guess, times)
        guess = self.guess(times[0])
        for line, message in (
            ("Earth.radius", "'Earth.radius': .*FUNCTION @ POINT"),
            ("Earth.radius @ mars", "'Earth.radius @ mars': .*mars"),
            ("radius @ kick2.end", "'radius @ kick2.end': .*BODY.FUNCTION"),
        ):
            with self.assertRaisesRegex(lunorbit.Error, message):
                guess.trajectory.fly(self.universe, dense=False).value({"a": line})
        first, _, _ = kicks(HALF, math.radians(170.0))
        values = guess.trajectory.fly(self.universe, dense=False).value(
            {
                "coast": "epoch @ transfer.end since start",
                "burn": "delta_v @ kick1.end",
                "e": "Earth.eccentricity @ kick1.start",
            }
        )
        self.assertAlmostEqual(values["coast"], HALF, delta=1e-6)
        self.assertAlmostEqual(values["burn"], float(np.linalg.norm(first)), delta=1e-12)
        self.assertLess(values["e"], 1e-12)
        solution = dataclasses.replace(guess).solve()
        with self.assertRaisesRegex(ValueError, "no value at 'timeline.mars.epoch'"):
            pb.follow(solution, "timeline.mars.epoch", 60.0)
        with self.assertRaisesRegex(ValueError, "no free value at 'timeline.mars.epoch'"):
            guess.trajectory.with_values(self.universe, {"timeline.mars.epoch": 1.0})


if __name__ == "__main__":
    unittest.main()
