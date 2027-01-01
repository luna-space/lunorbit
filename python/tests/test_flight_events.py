# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""A flight's crossings, values and eclipses (spec 0037 section 3) and its interval sets (spec 0042 section 4.3, tests 8
to 11): a flight's `crossings`, `value`, `intervals` and `span`, `lunorbit.events.Intervals` and
`lunorbit.events.eclipses` on test 3's low lunar orbit over the day of the total lunar eclipse of 2026-03-03, against
SpiceyPy's gfoclt (oracle/independent/data/eclipse_reference.txt, gen_eclipse_reference.py); test 4, Lee's 15-year
NRHO's eclipses flown from Lee's states (oracle/independent/data/lee_eclipse_reference.txt,
gen_lee_eclipse_reference.py)."""

import os
import pathlib
import tempfile
import unittest

import numpy as np

import lunorbit
from lunorbit import Epoch
from lunorbit import events
from lunorbit.orbits import CartesianOrbit
from lunorbit.universe import Universe
from lunorbit.trajectory import Adjustable, AdjustableEpoch, Arc, Control, EndCondition, Trajectory

SOURCE = pathlib.Path(os.environ.get("LUNORBIT_SOURCE_DIR", pathlib.Path(__file__).resolve().parents[2]))
DE440S = pathlib.Path(os.environ.get("LUNORBIT_DE440S", SOURCE / "oracle" / "cache" / "de440s.bsp"))
PCK = SOURCE / "oracle" / "cache" / "pck00011.tpc"
REFERENCE = SOURCE / "oracle" / "independent" / "data" / "eclipse_reference.txt"
LEE = SOURCE / "oracle" / "independent" / "data" / "lee_eclipse_reference.txt"
GM_DE440 = SOURCE / "oracle" / "cache" / "gm_de440.tpc"
GL1800F = SOURCE / "oracle" / "cache" / "gl1800f_200_sha.tab"
MOON_FK = SOURCE / "oracle" / "cache" / "moon_de440_250416.tf"
MOON_PA = SOURCE / "oracle" / "cache" / "moon_pa_de440_200625.bpc"
ORIGIN = Epoch("2000-01-01T00:00:00 TDB")


def reference():
    gm, start, windows = None, None, {}
    for line in REFERENCE.read_text().splitlines():
        f = line.split()
        if f[0].startswith("#"):
            continue
        if f[0] == "gm":
            gm = [float(v) for v in f[1:]]
        elif f[0] == "start":
            start = (float(f[1]), [float(v) for v in f[2:]])
        else:
            windows.setdefault((f[0], f[1]), []).append((float(f[2]), float(f[3])))
    return gm, start, windows


GM, START, WINDOWS = reference()


def universe(de440s=DE440S):
    return Universe.read(f"""schema_version: 1
kind: universe
name: eclipse
constants:
  - {PCK}
ephemerides:
  - {de440s}
bodies:
  - name: Moon
    gm: {GM[0]!r} km^3/s^2
    shape:
      equatorial_radius: 1737.4 km
  - name: Earth
    gm: {GM[1]!r} km^3/s^2
  - name: Sun
    gm: {GM[2]!r} km^3/s^2
spacecraft:
  - name: probe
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
""").resolved()


def day(u, hours=24.0):
    t0, x = START
    return Trajectory.read(f"""schema_version: 2
kind: trajectory
name: eclipse
spacecraft: probe
timeline:
  - name: start
    type: control
    epoch: {t0 / 86400.0!r} TDB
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
  - name: day
    dynamics: selene
    end: {hours!r} h
""", u)


def seconds(e):
    return e - ORIGIN


class Lighting(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.u = universe()
        cls.t = day(cls.u)
        cls.flight = cls.t.fly(cls.u, rtol=1e-13, atol=1e-13)

    def test_crossings(self):
        self.assertTrue(self.flight.dense)
        found = self.flight.crossings({"moon": "Moon.penumbra = 0 rad", "earth": "Earth.umbra = 0 rad"})
        moon = [c for c in found if c.function == "moon"]
        self.assertEqual(len(moon), 24)
        self.assertEqual([c.direction for c in moon[:2]], ["falling", "rising"])
        for c, (entry, exit_) in zip(moon[::2], WINDOWS[("Moon", "penumbra")]):
            self.assertLess(abs(seconds(c.epoch) - entry), 1e-3)
        earth = [c for c in found if c.function == "earth"]
        self.assertEqual(len(earth), 2)
        self.assertLess(abs(seconds(earth[1].epoch) - WINDOWS[("Earth", "umbra")][0][1]), 1e-3)
        self.assertIn("Crossing(moon, arc 0, 2026-03-03T", repr(moon[0]))

    def test_values(self):
        entry = WINDOWS[("Earth", "umbra")][0][0]
        v = self.flight.value({"lit": "Moon.light", "earth": "Earth.umbra"}, [ORIGIN + START[0], ORIGIN + entry])
        self.assertEqual(list(v), ["lit", "earth"])
        self.assertEqual(v["lit"][0], 1.0)
        self.assertLess(abs(v["earth"][1]), 1e-8)

    def test_files_read_once(self):
        """A kept flight holds what the universe's files were read into: its functions need no file again."""
        with tempfile.TemporaryDirectory() as d:
            linked = pathlib.Path(d) / "planets.bsp"
            linked.symlink_to(DE440S)
            u = universe(linked)
            t = day(u, 2.0)
            flight = t.fly(u)
            linked.unlink()
            first = [flight.arcs[0].start.epoch]
            self.assertEqual(flight.value({"lit": "Moon.light"}, first)["lit"][0], 1.0)
            self.assertEqual(len(flight.crossings({"moon": "Moon.penumbra = 0 rad"})), 2)
            # Nor does another flight in the same universe, which keeps what it read (spec 0042 section 4.2), nor one
            # in a copy of it, which shares what it keeps (section 4.5); the universe read again starts with nothing.
            for same in (u, u.copy()):
                again = t.fly(same, dense=False)
                np.testing.assert_array_equal(np.asarray(again.arcs[0].end.x), np.asarray(flight.arcs[0].end.x))
            with self.assertRaises(lunorbit.Error):
                t.fly(universe(linked), dense=False)

    def test_eclipses(self):
        found = events.eclipses(self.flight)
        moon = [e for e in found if e.body == "Moon"]
        earth = [e for e in found if e.body == "Earth"]
        self.assertEqual((len(moon), len(earth)), (12, 1))
        worst = 0.0
        for body, mine in (("Moon", moon), ("Earth", earth)):
            for e, (entry, exit_), (u_entry, u_exit) in zip(mine, WINDOWS[(body, "penumbra")],
                                                            WINDOWS[(body, "umbra")]):
                worst = max(worst, abs(seconds(e.entry) - entry), abs(seconds(e.exit) - exit_),
                            abs(seconds(e.umbra_entry) - u_entry), abs(seconds(e.umbra_exit) - u_exit))
                self.assertTrue(e.total)
                self.assertEqual(e.depth, 1.0)
                self.assertFalse(e.cut_start or e.cut_end)
        self.assertLess(worst, 1e-3)
        print(f"\n  13 eclipses against gfoclt's windows: within {worst:.2e} s; the Moon's {moon[0].duration:.1f} s "
              f"({moon[0].umbra_duration:.1f} s total), the Earth's {earth[0].duration / 3600:.3f} h "
              f"({earth[0].umbra_duration / 3600:.3f} h total)")
        self.assertIs(max(found, key=lambda e: e.duration), earth[0])
        # The eclipses as an interval set: the times in some shadow, the rest of the flight in full sunlight.
        # The Earth's four hours overlap the Moon's shadows on the way: fewer intervals than eclipses.
        dark = events.intervals(found)
        by_moon, by_earth = events.intervals(moon), events.intervals(earth)
        self.assertEqual((len(by_moon), len(by_earth)), (12, 1))
        self.assertEqual(dark, by_moon | by_earth)
        self.assertEqual(len(dark), 13 - len(by_moon & by_earth))
        self.assertLess(len(dark), 13)
        self.assertEqual(dark[0], (found[0].entry, found[0].exit))
        self.assertAlmostEqual(by_moon.total(), sum(e.duration for e in moon), delta=1e-6)
        self.assertAlmostEqual(dark.total(), by_moon.total() + by_earth.total() - (by_moon & by_earth).total(),
                               delta=1e-6)
        self.assertAlmostEqual((self.flight.span - dark).total(), 86400.0 - dark.total(), delta=1e-6)

    def test_partial_and_cut(self):
        # Cut inside the Earth's penumbra before its umbra: a partial eclipse cut at the end, its depth at the end.
        entry, _ = WINDOWS[("Earth", "penumbra")][0]
        u_entry, _ = WINDOWS[("Earth", "umbra")][0]
        hours = (0.5 * (entry + u_entry) - START[0]) / 3600.0
        t = day(self.u, hours)
        flight = t.fly(self.u, rtol=1e-13, atol=1e-13)
        earth = events.eclipses(flight, occulters=["Earth"])
        self.assertEqual(len(earth), 1)
        e = earth[0]
        self.assertTrue(e.cut_end and not e.cut_start)
        self.assertIsNone(e.umbra_entry)
        self.assertFalse(e.total or e.annular)
        self.assertLess(abs(seconds(e.entry) - entry), 1e-3)
        end = flight.value({"light": "Earth.light"}, [e.exit])["light"][0]
        self.assertGreater(e.depth, 0.0)
        self.assertLess(e.depth, 1.0)
        self.assertLess(abs(e.depth - (1.0 - end)), 1e-3)

    def test_errors(self):
        bare = self.t.fly(self.u, dense=False)
        self.assertFalse(bare.dense)
        with self.assertRaisesRegex(ValueError, "dense=True"):
            bare.crossings({"moon": "Moon.penumbra = 0 rad"})
        with self.assertRaisesRegex(lunorbit.Error, "'Moon.light': a crossing is of a value: FUNCTION = VALUE"):
            self.flight.crossings({"lit": "Moon.light"})
        with self.assertRaisesRegex(Exception, "is outside the flight"):
            self.flight.value({"lit": "Moon.light"}, [ORIGIN])
        self.assertTrue(np.isfinite(self.flight.value({"e": "epoch"}, [ORIGIN + START[0]])["e"][0]))

    def test_intervals(self):
        # Spec 0042 (5): the times a shadow's angle is not positive are gfoclt's windows.
        worst = 0.0
        for body, part in (("Moon", "penumbra"), ("Moon", "umbra"), ("Earth", "penumbra"), ("Earth", "umbra")):
            found = self.flight.intervals(f"{body}.{part} <= 0 rad")
            windows = WINDOWS[(body, part)]
            self.assertEqual(len(found), len(windows))
            for (a, b), (entry, exit_) in zip(found, windows):
                worst = max(worst, abs(seconds(a) - entry), abs(seconds(b) - exit_))
        self.assertLess(worst, 1e-3)
        # The span, and the rest of it: the flight starts and ends in sunlight.
        span = self.flight.span
        self.assertEqual(len(span), 1)
        self.assertEqual(span[0], (self.flight.start.epoch, self.flight.end.epoch))
        shadow = self.flight.intervals("Moon.penumbra <= 0 rad")
        lit = self.flight.intervals("Moon.penumbra >= 0 rad")
        self.assertEqual((lit[0][0], lit[-1][1]), span[0])
        rest = span - shadow
        self.assertEqual(len(rest), len(lit))
        for a, b in zip(rest, lit):
            self.assertLess(max(abs(a[0] - b[0]), abs(a[1] - b[1])), 2e-3)
        # (6): a range is its two bounds' times in common, here twice a shadow.
        band = self.flight.intervals("Moon.light in (0.25, 0.75)")
        both = self.flight.intervals("Moon.light >= 0.25") & self.flight.intervals("Moon.light <= 0.75")
        self.assertEqual(len(band), 24)
        self.assertEqual(len(both), 24)
        for a, b in zip(band, both):
            self.assertLess(max(abs(a[0] - b[0]), abs(a[1] - b[1])), 2e-3)
        # Test 11: a grid into the set is its epochs one by one, and what the function says there.
        grid = lunorbit.time.grid(self.flight.start.epoch, self.flight.end.epoch, step=60.0)
        inside = shadow.contains(grid)
        self.assertEqual(inside.dtype, bool)
        np.testing.assert_array_equal(inside, [t in shadow for t in grid])
        np.testing.assert_array_equal(inside, self.flight.value("Moon.penumbra", grid) <= 0.0)

    def test_interval_errors(self):
        with self.assertRaisesRegex(lunorbit.Error, "'Moon.light': a condition is a function within a range"):
            self.flight.intervals("Moon.light")
        with self.assertRaisesRegex(lunorbit.Error, "'Moon.light = 0.5': .*which are its crossings"):
            self.flight.intervals("Moon.light = 0.5")
        bare = self.t.fly(self.u, dense=False)
        with self.assertRaisesRegex(ValueError, "dense=True"):
            bare.intervals("Moon.light >= 0.5")
        self.assertEqual(bare.span, self.flight.span)


class IntervalSets(unittest.TestCase):
    """Spec 0042 section 4.3, test 8: the interval sets' algebra."""

    T0 = Epoch("2026-03-03T00:00:00 TDB")

    def make(self, pairs):
        return events.Intervals([(self.T0 + a, self.T0 + b) for a, b in pairs])

    def pairs(self, s):
        return [(a - self.T0, b - self.T0) for a, b in s]

    def test_construction(self):
        # In any order; those that overlap or touch joined; one that ends where it starts left out.
        s = self.make([(50.0, 60.0), (0.0, 10.0), (5.0, 20.0), (20.0, 30.0), (40.0, 40.0)])
        self.assertEqual(len(s), 2)
        self.assertEqual(self.pairs(s), [(0.0, 30.0), (50.0, 60.0)])
        self.assertEqual(s[-1], (self.T0 + 50.0, self.T0 + 60.0))
        self.assertEqual(s[1], s[-1])
        with self.assertRaises(IndexError):
            s[2]
        with self.assertRaisesRegex(ValueError, "ends before it starts"):
            self.make([(10.0, 0.0)])
        with self.assertRaisesRegex(TypeError, "pair"):
            events.Intervals([self.T0])
        with self.assertRaisesRegex(TypeError, "Epoch or its text"):
            events.Intervals([(0.0, 1.0)])
        texts = events.Intervals([("2026-03-03T00:00:00 TDB", "2026-03-03T00:00:30 TDB")])
        self.assertEqual(texts, self.make([(0.0, 30.0)]))
        self.assertNotEqual(texts, s)
        self.assertEqual(events.Intervals(s), s)
        self.assertEqual(len(events.Intervals()), 0)
        self.assertEqual(repr(texts), "Intervals([('2026-03-03T00:00:00 TDB', '2026-03-03T00:00:30 TDB')])")
        self.assertEqual(repr(events.Intervals()), "Intervals([])")
        self.assertIn("... 6 in all", repr(self.make([(10.0 * k, 10.0 * k + 5.0) for k in range(6)])))

    def test_the_algebra_against_sampled_sets(self):
        rng = np.random.default_rng(42)
        # The ends are whole seconds and the samples never are: an end's own membership is the next test's.
        offsets = np.arange(0.0, 1000.0, 0.5) + 0.25
        samples = lunorbit.time.Epochs(self.T0, offsets)

        def some():
            ends = rng.integers(0, 1000, size=(int(rng.integers(0, 12)), 2))
            return [(float(min(a, b)), float(max(a, b))) for a, b in ends]

        def sampled(pairs):
            inside = np.zeros(offsets.shape, dtype=bool)
            for a, b in pairs:
                inside |= (offsets >= a) & (offsets <= b)
            return inside

        for _ in range(200):
            pa, pb = some(), some()
            a, b = self.make(pa), self.make(pb)
            sa, sb = sampled(pa), sampled(pb)
            np.testing.assert_array_equal(a.contains(samples), sa)
            np.testing.assert_array_equal((a | b).contains(samples), sa | sb)
            np.testing.assert_array_equal((a & b).contains(samples), sa & sb)
            np.testing.assert_array_equal((a - b).contains(samples), sa & ~sb)
            for s in (a, a | b, a & b, a - b):
                # In time order, none touching another, each longer than nothing.
                pairs = self.pairs(s)
                self.assertTrue(all(x < y for x, y in pairs))
                self.assertTrue(all(p[1] < q[0] for p, q in zip(pairs, pairs[1:])))
            self.assertAlmostEqual((a | b).total(), a.total() + b.total() - (a & b).total(), delta=1e-9)
            self.assertAlmostEqual((a - b).total(), a.total() - (a & b).total(), delta=1e-9)
            self.assertEqual((a | b) - b, a - b)
            self.assertEqual(a & b, b & a)

    def test_ends_belong_and_single_epochs_are_dropped(self):
        a, b = self.make([(0.0, 10.0)]), self.make([(10.0, 20.0)])
        self.assertEqual(len(a & b), 0)
        self.assertEqual(a | b, self.make([(0.0, 20.0)]))
        self.assertEqual(len(a - a), 0)
        self.assertEqual(self.pairs(self.make([(0.0, 20.0)]) - self.make([(5.0, 6.0)])), [(0.0, 5.0), (6.0, 20.0)])
        self.assertIn(self.T0, a)
        self.assertIn(self.T0 + 10.0, a)
        self.assertNotIn(self.T0 + 10.5, a)
        self.assertIn("2026-03-03T00:00:05 TDB", a)
        self.assertNotIn(self.T0 - 1.0, a)

    def test_durations(self):
        s = self.make([(0.0, 10.0), (20.0, 50.0), (100.0, 105.0)])
        np.testing.assert_array_equal(s.durations(), [10.0, 30.0, 5.0])
        self.assertEqual(s.total(), 45.0)
        self.assertEqual(s.lasting(10.0), self.make([(0.0, 10.0), (20.0, 50.0)]))
        self.assertEqual(len(s.lasting(60.0)), 0)
        self.assertEqual(events.Intervals().total(), 0.0)

    def test_scales(self):
        # The ends are the epochs given, each in its scale; they are compared as instants.
        day = events.Intervals([("2026-03-03T00:00:00 UTC", "2026-03-04T00:00:00 UTC")])
        self.assertEqual(day.total(), 86400.0)
        self.assertEqual(day[0][0].scale, "UTC")
        self.assertIn(Epoch("2026-03-03T12:00:00 TDB"), day)
        self.assertNotIn(Epoch("2026-03-03T00:00:00 TDB"), day)  # 69.184 s before the day's start in UTC
        late = day & events.Intervals([("2026-03-03T12:00:00 TDB", "2026-03-05T00:00:00 TDB")])
        self.assertEqual((late[0][0].scale, late[0][1].scale), ("TDB", "UTC"))


def lee_eclipses() -> list[dict]:
    """The oracle's eclipses of Lee's NRHO in the order of their entries: the body, the contacts (the penumbra's entry
    and exit, the umbra's or NaN) [TDB s from 2000], the depth, Lee's state's epoch and state about the Moon in ICRF."""
    out = []
    for line in LEE.read_text().splitlines():
        f = line.split()
        if f[0] == "eclipse":
            out.append({"body": f[1], "contacts": [float(v) for v in f[2:6]], "depth": float(f[6])})
        elif f[0] == "state":
            out[-1]["start"] = float(f[1])
            out[-1]["x"] = [float(v) for v in f[2:8]]
    return sorted(out, key=lambda e: e["contacts"][0])


def lee_universe() -> Universe:
    """Lee's forces as spec 0035 test 6 has them: the Moon's GL1800F 8 x 8 in its principal axes, the Earth and the Sun
    from DE440s with DE440's gm; pck00011's radii for the shadows."""
    return Universe.read(f"""schema_version: 1
kind: universe
name: lee
constants:
  - {GM_DE440}
  - {PCK}
  - {MOON_FK}
ephemerides:
  - {DE440S}
orientations:
  - {MOON_PA}
bodies:
  - name: Earth
  - name: Moon
  - name: Sun
spacecraft:
  - name: probe
dynamics:
  - name: lee
    center: Moon
    forces:
      - type: point_mass
        body: Moon
      - type: spherical_harmonics
        body: Moon
        field: {GL1800F}
        degree: 8
        order: 8
        model: pa
      - type: third_body
        body: Earth
      - type: third_body
        body: Sun
""").resolved()


@unittest.skipUnless(all(p.exists() for p in (DE440S, GM_DE440, GL1800F, MOON_FK, MOON_PA)),
                     "oracle/cache lacks DE440s, DE440's gm, GL1800F or the Moon's frames")
class LeeNrho(unittest.TestCase):
    def test_davis_figures(self):
        # Test 4, the oracle's half: gfoclt over Lee's 15 years against Davis et al. (AAS GN&C 2020, NTRS
        # 20200000733): "two partial eclipses from the Earth's shadow, occurring during its fourteenth and fifteenth
        # years" (2033-07-12, 22.2 % of the Sun covered, and 2034-07-01, 12.9 %; the paper: "The 2033 eclipse reaches
        # 16%, while the shadow in 2024 has a maximum coverage of 22%"), both over 90 minutes in the penumbra (128 and
        # 119); the Moon's at most 76 minutes in penumbra and 73 in umbra (76.1 and 73.2).
        found = lee_eclipses()
        earth = [e for e in found if e["body"] == "Earth"]
        moon = [e for e in found if e["body"] == "Moon"]
        self.assertEqual((len(moon), len(earth)), (154, 2))
        self.assertEqual(sum(not np.isnan(e["contacts"][2]) for e in moon), 151)
        self.assertTrue(all(np.isnan(e["contacts"][2]) for e in earth))
        self.assertEqual([str(ORIGIN + e["contacts"][0])[:10] for e in earth], ["2033-07-12", "2034-07-01"])
        self.assertEqual([round(100.0 * e["depth"], 1) for e in earth], [22.2, 12.9])
        self.assertTrue(all(e["contacts"][1] - e["contacts"][0] > 90 * 60.0 for e in earth))
        self.assertEqual(round(max(e["contacts"][1] - e["contacts"][0] for e in moon) / 60.0), 76)
        self.assertEqual(round(max(e["contacts"][3] - e["contacts"][2] for e in moon if e["depth"] == 1.0) / 60.0),
                         73)

    def test_flown(self):
        # Test 4, the engine's half: each eclipse flown from Lee's state two hours before its entry (the file's first
        # epoch for the first) to two hours after its exit, as one trajectory of control points, in his forces with
        # GL1800F 8 x 8 for his field; `eclipses` on the flight against the oracle's contacts and depths. Measured
        # (2026-12-13): every contact within 0.048 s (1.3 s without the Moon's field), the depths within 9.7e-5; with
        # the default step of 300 s the 55-second graze of 2034 (depth 4.3e-4) falls between two samples.
        reference = lee_eclipses()
        u = lee_universe()
        timeline = []
        for k, e in enumerate(reference):
            orbit = CartesianOrbit(center="Moon", frame="icrf",
                                      **{n: Adjustable(v) for n, v in zip(("x", "y", "z", "vx", "vy", "vz"), e["x"])})
            timeline += [Control(f"s{k}", AdjustableEpoch(ORIGIN + e["start"]), 1000.0, orbit),
                         Arc(f"e{k}", "lee", EndCondition(
                             duration=Adjustable(e["contacts"][1] + 7200.0 - e["start"])))]
        t = Trajectory(name="lee", spacecraft="probe", timeline=timeline)
        flight = t.fly(u, rtol=1e-12, atol=1e-12)
        self.assertEqual(len(events.eclipses(flight)), 155)
        found = events.eclipses(flight, step=30.0)
        self.assertEqual(len(found), 156)
        contacts, depths = 0.0, 0.0
        for e, r in zip(found, reference):
            self.assertEqual(e.body, r["body"])
            self.assertFalse(e.cut_start or e.cut_end)
            mine = [e.entry, e.exit]
            if np.isnan(r["contacts"][2]):
                self.assertIsNone(e.umbra_entry)
            else:
                mine += [e.umbra_entry, e.umbra_exit]
            contacts = max(contacts, max(abs(seconds(m) - c) for m, c in zip(mine, r["contacts"])))
            depths = max(depths, abs(e.depth - r["depth"]))
        self.assertLess(contacts, 0.1)
        self.assertLess(depths, 2e-4)
        print(f"\n  Lee's 156 eclipses flown: the contacts within {contacts:.3f} s of gfoclt's, the depths within "
              f"{depths:.1e}; the longest {max(e.duration for e in found if e.body == 'Moon') / 60.0:.1f} min by the Moon, the "
              f"Earth's {', '.join(f'{100.0 * e.depth:.1f} %' for e in found if e.body == 'Earth')}")


if __name__ == "__main__":
    unittest.main()
