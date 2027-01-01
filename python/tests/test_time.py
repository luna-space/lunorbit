# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Python's epoch and its grids (spec 0042 section 4.1, tests 1 to 8): one Epoch held exactly in the scale it was
written in, its scales, arithmetic, fields and day numbers against PyERFA
(oracle/independent/gen_epoch_reference.py), and the engine's functions taking any scale and text."""

import copy
import datetime
import os
import pathlib
import pickle
import unittest

import numpy as np

import lunorbit as lo

SOURCE = pathlib.Path(os.environ.get("LUNORBIT_SOURCE_DIR", pathlib.Path(__file__).resolve().parents[2]))
REFERENCE = SOURCE / "oracle" / "independent" / "data" / "epoch_reference.txt"
KERNEL = os.environ.get("LUNORBIT_DE432S")
SCALES = ("UTC", "TAI", "TT", "TDB", "GPS")


def reference(kind):
    """The reference's lines of a kind: (the epoch's text, the number)."""
    rows = []
    for line in REFERENCE.read_text(encoding="utf-8").splitlines():
        if line.startswith(kind + " "):
            _, date, scale, value = line.split()
            rows.append((f"{date} {scale}", float(value)))
    return rows


def relabelled(t, scale):
    """The epoch whose text is t's with another scale's name: for differences between two scales' readings."""
    return lo.Epoch(str(t).rsplit(" ", 1)[0] + " " + scale)


class Text(unittest.TestCase):
    """Test 1."""

    def test_each_scale_reads_and_writes_its_text(self):
        for scale in SCALES:
            for text in (f"2026-03-01T12:00:00 {scale}", f"2026-03-01T12:00:00.123456789012345678 {scale}",
                         f"1999-12-31T23:59:59.5 {scale}"):
                t = lo.Epoch(text)
                self.assertEqual(str(t), text)
                self.assertEqual(repr(t), f"Epoch('{text}')")
                self.assertEqual(t.scale, scale)
                self.assertEqual(lo.Epoch(str(t)), t)

    def test_the_day_of_year_form_and_the_day_count(self):
        self.assertEqual(lo.Epoch("2026-060T12:00:00 TT"), lo.Epoch("2026-03-01T12:00:00 TT"))
        self.assertEqual(str(lo.Epoch("9556.5 TDB")), "2026-03-01T12:00:00 TDB")
        self.assertEqual(str(lo.Epoch("-0.25 GPS")), "1999-12-31T18:00:00 GPS")
        self.assertEqual(lo.Epoch("9556.5 TAI").days, 9556.5)

    def test_inside_a_leap_second(self):
        t = lo.Epoch("2016-12-31T23:59:60.5 UTC")
        self.assertEqual(str(t), "2016-12-31T23:59:60.5 UTC")
        self.assertEqual(t.second, 60.5)
        self.assertEqual(str(t + 0.5), "2017-01-01T00:00:00 UTC")
        self.assertEqual(str(t.tai()), "2017-01-01T00:00:36.5 TAI")

    def test_an_epoch_from_an_epoch(self):
        t = lo.Epoch("2026-03-01T12:00:00 UTC")
        self.assertEqual(lo.Epoch(t), t)
        self.assertEqual(lo.Epoch(t).scale, "UTC")

    def test_text_rounded(self):
        t = lo.Epoch("2026-03-01T12:00:00.123456789 UTC")
        self.assertEqual(t.text(), "2026-03-01T12:00:00.123 UTC")
        self.assertEqual(t.text(0), "2026-03-01T12:00:00 UTC")
        self.assertEqual(t.text(digits=6), "2026-03-01T12:00:00.123457 UTC")
        self.assertEqual(lo.Epoch("2026-12-31T23:59:59.9996 TDB").text(3), "2027-01-01T00:00:00.000 TDB")

    def test_iso_8601_s_other_spellings(self):
        """Spec 0042 section 4.9 (3): a UTC date that ends in Z or +00:00, a space in the T's place."""
        t = lo.Epoch("2026-03-01T12:34:56.25 UTC")
        for text in ("2026-03-01T12:34:56.25Z", "2026-03-01 12:34:56.25Z", "2026-03-01 12:34:56.25 UTC",
                     "2026-03-01T12:34:56.25+00:00", "2026-060T12:34:56.25Z", "2026-060 12:34:56.25 UTC"):
            self.assertEqual(lo.Epoch(text), t, text)
            self.assertEqual(lo.Epoch(text).scale, "UTC")
            self.assertEqual(t - lo.Epoch(text), 0.0)
        self.assertEqual(lo.Epoch("2026-03-01 12:00:00 TDB"), lo.Epoch("2026-03-01T12:00:00 TDB"))
        self.assertEqual(lo.Epoch(t.datetime().isoformat()), t)

    def test_refusals_say_why(self):
        for text, part in (("2026-03-01T12:00:00", "one of UTC, TAI, TT, TDB, GPS"),
                           ("2026-03-01T12:00:00 UT1", "one of UTC, TAI, TT, TDB, GPS"),
                           ("2026-03-01 12:00:00", "one of UTC, TAI, TT, TDB, GPS"),
                           ("2026-03-01  12:00:00 UTC", "2026-03-01  12:00:00 UTC"),
                           ("2026-03-01Z", "one of UTC, TAI, TT, TDB, GPS"),
                           ("2026-03-01T12:00:00+01:00", "one of UTC, TAI, TT, TDB, GPS"),
                           ("2026-03-01T12:00:00 TDBZ", "2026-03-01T12:00:00 TDB"),
                           ("2026-02-30T00:00:00 TDB", "2026-02-30T00:00:00 TDB"),
                           ("2026-03-01T23:59:60 UTC", "2026-03-01T23:59:60 UTC"),
                           ("2026-03-01T23:59:60 TAI", "2026-03-01T23:59:60 TAI"),
                           ("9556.5 UTC", "day count in UTC"),
                           ("1970-01-01T00:00:00 UTC", "1970-01-01T00:00:00 UTC"),
                           ("", "is not an epoch")):
            with self.assertRaises(ValueError) as raised:
                lo.Epoch(text)
            self.assertIn(part, str(raised.exception), text)
        with self.assertRaises(TypeError):
            lo.Epoch(9556.5)
        with self.assertRaises(ValueError) as raised:
            lo.Epoch("2026-03-01T12:00:00 TDB").to("UT1")
        self.assertIn("UTC, TAI, TT, TDB, GPS", str(raised.exception))


class Scales(unittest.TestCase):
    """Test 2."""

    def test_the_fixed_offsets_are_exact(self):
        t = lo.Epoch("2026-03-01T12:00:00 UTC")
        self.assertEqual(str(t.tai()), "2026-03-01T12:00:37 TAI")
        self.assertEqual(str(t.tt()), "2026-03-01T12:01:09.184 TT")
        self.assertEqual(str(t.gps()), "2026-03-01T12:00:18 GPS")
        self.assertEqual(str(t.utc()), str(t))
        self.assertEqual(str(lo.Epoch("2000-01-01T00:00:00 UTC").tai()), "2000-01-01T00:00:32 TAI")
        self.assertEqual(str(lo.Epoch("2026-03-01T12:00:00.000000000000000001 GPS").tt()),
                         "2026-03-01T12:00:51.184000000000000001 TT")
        for a in SCALES:
            start = t.to(a)
            self.assertEqual(start.scale, a)
            for b in ("UTC", "TAI", "TT", "GPS"):
                if a != "TDB":
                    self.assertEqual(str(start.to(b).to(a)), str(start), f"{a} to {b} and back")

    def test_tdb_against_erfa(self):
        rows = reference("Q")
        self.assertGreater(len(rows), 100)
        worst = 0.0
        for text, q in rows:
            t = lo.Epoch(text)
            mine = t.tdb() - relabelled(t.tt(), "TDB")
            worst = max(worst, abs(mine - q))
        self.assertLess(worst, 20e-6)

    def test_tdb_and_back(self):
        for text, _ in reference("Q")[::7]:
            for scale in ("UTC", "TAI", "TT", "GPS"):
                t = lo.Epoch(text).to(scale) + 0.123456789
                self.assertEqual(str(t.tdb().to(scale)), str(t))
                self.assertEqual(t.tdb().scale, "TDB")
                self.assertEqual(str(t.tdb().tdb()), str(t.tdb()))
            tdb = relabelled(lo.Epoch(text), "TDB") + 0.987654321
            self.assertEqual(str(tdb.tt().tdb()), str(tdb))

    def test_the_series_is_the_engines(self):
        # The fixes' GPS time into the dynamics' TDB (spec 0015 (1)): the shifted millisecond of January.
        gps = lo.Epoch("2026-01-01T00:00:00 GPS")
        self.assertAlmostEqual(gps.tdb() - lo.Epoch("2026-01-01T00:00:51.184 TDB"), -8.1e-5, delta=2e-5)

    def test_utc_begins_in_1972(self):
        early = lo.Epoch("1971-12-31T00:00:00 TAI")
        with self.assertRaises(ValueError):
            early.utc()
        with self.assertRaises(ValueError):
            lo.Epoch("1972-01-01T00:00:00 UTC") - 86400.0
        self.assertEqual(str(lo.Epoch("1972-01-01T00:00:00 UTC").tai()), "1972-01-01T00:00:10 TAI")


class Arithmetic(unittest.TestCase):
    """Test 3."""

    def test_seconds_added_and_subtracted_exactly(self):
        for scale in SCALES:
            t = lo.Epoch(f"2026-01-01T00:00:00 {scale}")
            self.assertEqual(str(t + 30.0), f"2026-01-01T00:00:30 {scale}")
            self.assertEqual(str(30.0 + t), f"2026-01-01T00:00:30 {scale}")
            self.assertEqual(str(t - 30.0), f"2025-12-31T23:59:30 {scale}")
            self.assertEqual(str(t + 1), f"2026-01-01T00:00:01 {scale}")
            self.assertEqual(str(t + np.float64(0.5)), f"2026-01-01T00:00:00.5 {scale}")
            self.assertEqual(t + 86400.0 - 86400.0, t)
            self.assertEqual((t + 0.1) - t, 0.1)
            self.assertEqual(t - (t + 0.1), -0.1)
            self.assertEqual((t + lo.DAY).scale, scale)

    def test_across_a_leap_second(self):
        t = lo.Epoch("2016-12-31T23:59:59 UTC")
        self.assertEqual(str(t + 1.0), "2016-12-31T23:59:60 UTC")
        self.assertEqual(str(t + 2.0), "2017-01-01T00:00:00 UTC")
        self.assertEqual(lo.Epoch("2017-01-01T00:00:00 UTC") - t, 2.0)

    def test_differences_of_two_scales(self):
        utc = lo.Epoch("2026-03-01T12:00:00 UTC")
        self.assertEqual(utc.tai() - utc, 0.0)
        self.assertEqual(lo.Epoch("2026-03-01T12:00:37 TAI") - utc, 0.0)
        self.assertEqual(lo.Epoch("2026-03-01T12:00:00 TAI") - utc, -37.0)
        self.assertEqual(utc - lo.Epoch("2026-03-01T12:00:00 GPS"), 18.0)  # GPS time is 18 s ahead of UTC
        self.assertEqual(utc.tdb() - utc, 0.0)
        self.assertEqual(utc - utc.tdb(), 0.0)

    def test_what_is_not_seconds_is_refused(self):
        t = lo.Epoch("2026-01-01T00:00:00 TDB")
        for bad in (float("nan"), float("inf"), 1e13):
            with self.assertRaises(ValueError):
                t + bad
        with self.assertRaises(TypeError):
            t + "60"
        with self.assertRaises(TypeError):
            t + t
        with self.assertRaises(ValueError):
            t + 9000 * 365.25 * lo.DAY

    def test_an_array_of_seconds(self):
        t = lo.Epoch("2026-01-01T00:00:00 TDB")
        later = t + np.arange(3) * 60.0
        self.assertEqual([str(x) for x in later],
                         ["2026-01-01T00:00:00 TDB", "2026-01-01T00:01:00 TDB", "2026-01-01T00:02:00 TDB"])

    def test_constants(self):
        self.assertEqual((lo.MINUTE, lo.HOUR, lo.DAY), (60.0, 3600.0, 86400.0))
        self.assertEqual((lo.time.MINUTE, lo.time.HOUR, lo.time.DAY), (60.0, 3600.0, 86400.0))
        self.assertIs(lo.time.Epoch, lo.Epoch)


class Comparing(unittest.TestCase):
    """Test 4."""

    def test_order(self):
        t = lo.Epoch("2026-01-01T00:00:00 TDB")
        self.assertTrue(t < t + 1e-9 and t <= t and t + 1e-9 > t and t >= t and t != t + 1e-9)
        self.assertFalse(t == t + 1e-18)
        self.assertEqual(min(t + 3.0, t, t + 1.0), t)
        self.assertEqual(sorted([t + 2.0, t, t + 1.0]), [t, t + 1.0, t + 2.0])

    def test_two_scales_compare_as_instants(self):
        utc = lo.Epoch("2026-03-01T12:00:00 UTC")
        for scale in SCALES:
            other = utc.to(scale)
            self.assertTrue(other == utc and utc == other, scale)
            self.assertFalse(other != utc, scale)
            self.assertEqual(hash(other), hash(utc), scale)
            self.assertTrue(other <= utc and other >= utc and not other < utc and not other > utc, scale)
            self.assertTrue(other + 1e-6 > utc and utc < other + 1e-6, scale)
            self.assertTrue(other - 1e-6 < utc and utc > other - 1e-6, scale)

    def test_equal_epochs_hash_alike(self):
        a, b = lo.Epoch("2026-01-01T00:00:00 TDB"), lo.Epoch("2026-01-01T00:00:00 TDB")
        self.assertIsNot(a, b)
        self.assertEqual(hash(a), hash(b))
        self.assertEqual(len({a, b, a + 0.0, a + 1.0}), 2)
        self.assertEqual({a: "start"}[b], "start")
        self.assertEqual(len({lo.Epoch("2026-03-01T12:00:00 UTC"), lo.Epoch("2026-03-01T12:00:37 TAI")}), 1)

    def test_other_things_are_not_equal(self):
        t = lo.Epoch("2026-01-01T00:00:00 TDB")
        self.assertFalse(t == "2026-01-01T00:00:00 TDB")
        self.assertFalse(t == None)  # noqa: E711
        self.assertTrue(t != 0.0)
        with self.assertRaises(TypeError):
            t < 0.0

    def test_pickle_and_copy(self):
        for text in ("2026-03-01T12:00:00.123456789012345678 UTC", "2016-12-31T23:59:60.5 UTC",
                     "2026-01-01T00:00:00 GPS", "1900-01-01T00:00:00 TDB"):
            t = lo.Epoch(text)
            for other in (pickle.loads(pickle.dumps(t)), copy.copy(t), copy.deepcopy(t), copy.deepcopy([t])[0]):
                self.assertEqual(str(other), text)
                self.assertEqual(other, t)


class Fields(unittest.TestCase):
    """Test 5."""

    def test_calendar_fields(self):
        t = lo.Epoch("2026-03-01T12:34:56.25 UTC")
        self.assertEqual((t.year, t.month, t.day, t.hour, t.minute, t.second), (2026, 3, 1, 12, 34, 56.25))
        self.assertEqual(t.day_of_year, 60)
        tt = t.tt()
        self.assertEqual((tt.hour, tt.minute, tt.second), (12, 36, 5.434))
        self.assertEqual(lo.Epoch("2024-12-31T00:00:00 TDB").day_of_year, 366)

    def test_j2000(self):
        j2000 = lo.Epoch("2000-01-01T12:00:00 TT")
        self.assertEqual((j2000.jd, j2000.mjd, j2000.days, j2000.seconds), (2451545.0, 51544.5, 0.5, 43200.0))
        self.assertEqual(lo.Epoch.from_jd(2451545.0, "TT"), j2000)
        self.assertEqual(lo.Epoch.from_mjd(51544.5, "TT"), j2000)
        self.assertEqual(lo.Epoch.from_seconds(43200.0, "TT"), j2000)
        self.assertEqual(lo.Epoch("2000-01-01T00:00:00 UTC").seconds, 0.0)
        self.assertEqual(lo.Epoch("2026-03-01T00:00:00 UTC").seconds, 9556 * 86400.0 + 5.0)

    def test_day_numbers_and_back(self):
        for scale in ("TAI", "TT", "TDB", "GPS"):
            t = lo.Epoch(f"2026-12-30T17:45:30.25 {scale}")
            self.assertAlmostEqual(t.mjd, 61404.0 + (17 * 3600 + 45 * 60 + 30.25) / 86400.0, delta=1e-11)
            self.assertEqual(t.jd, t.mjd + 2400000.5)
            self.assertLess(abs(lo.Epoch.from_mjd(t.mjd, scale) - t), 1e-6)
            self.assertLess(abs(lo.Epoch.from_jd(t.jd, scale) - t), 5e-5)
            self.assertEqual(lo.Epoch.from_seconds(t.seconds, scale), t)
            self.assertEqual(lo.Epoch.from_mjd(61404.0, scale), lo.Epoch(f"2026-12-30T00:00:00 {scale}"))
            self.assertEqual(lo.Epoch.from_jd(2461404.5, scale), lo.Epoch(f"2026-12-30T00:00:00 {scale}"))

    def test_utc_day_numbers_against_erfa(self):
        rows = reference("D")
        self.assertGreater(len(rows), 10)
        for text, mjd in rows:
            t = lo.Epoch(text)
            self.assertAlmostEqual(t.mjd, mjd, delta=2e-11, msg=text)
            self.assertLess(abs(lo.Epoch.from_mjd(mjd, "UTC") - t), 2e-6, text)
            self.assertEqual(lo.Epoch.from_seconds(t.seconds, "UTC"), t)
        # A day with a leap second is 86 401 s long: noon is not its half.
        self.assertEqual(lo.Epoch("2016-12-31T12:00:00 UTC").days, 6209.0 + 43200.0 / 86401.0)

    def test_refused_day_numbers(self):
        for make, x in ((lo.Epoch.from_mjd, float("nan")), (lo.Epoch.from_jd, 1e9), (lo.Epoch.from_seconds, float("inf")),
                        (lo.Epoch.from_mjd, 41316.5)):
            with self.assertRaises(ValueError):
                make(x, "UTC")
        with self.assertRaises(ValueError):
            lo.Epoch.from_mjd(61404.0, "utc")


class Datetimes(unittest.TestCase):
    """Test 6."""

    def test_aware(self):
        utc = datetime.timezone.utc
        d = datetime.datetime(2026, 3, 1, 12, 34, 56, 250000, tzinfo=utc)
        t = lo.Epoch.from_datetime(d)
        self.assertEqual(str(t), "2026-03-01T12:34:56.25 UTC")
        self.assertEqual(t.datetime(), d)
        self.assertIs(t.datetime().tzinfo, utc)
        cet = datetime.timezone(datetime.timedelta(hours=1))
        self.assertEqual(lo.Epoch.from_datetime(d.astimezone(cet)), t)
        with self.assertRaises(ValueError):
            lo.Epoch.from_datetime(d, "TDB")

    def test_as_an_epoch(self):
        """Spec 0042 section 4.9 (3): Epoch( d ) of an aware one; a naive one names no instant."""
        d = datetime.datetime(2026, 3, 1, 12, 34, 56, 250000, tzinfo=datetime.timezone(datetime.timedelta(hours=1)))
        self.assertEqual(str(lo.Epoch(d)), "2026-03-01T11:34:56.25 UTC")
        with self.assertRaisesRegex(ValueError, "from_datetime"):
            lo.Epoch(d.replace(tzinfo=None))
        with self.assertRaises(TypeError):
            lo.Epoch(d.date())

    def test_naive(self):
        d = datetime.datetime(2026, 3, 1, 12, 34, 56)
        self.assertEqual(str(lo.Epoch.from_datetime(d)), "2026-03-01T12:34:56 UTC")
        self.assertEqual(str(lo.Epoch.from_datetime(d, "TDB")), "2026-03-01T12:34:56 TDB")
        self.assertEqual(str(lo.Epoch.from_datetime(d, scale="GPS")), "2026-03-01T12:34:56 GPS")

    def test_of_any_scale_and_rounded(self):
        utc = datetime.timezone.utc
        self.assertEqual(lo.Epoch("2026-03-01T12:00:37 TAI").datetime(), datetime.datetime(2026, 3, 1, 12, tzinfo=utc))
        self.assertEqual(lo.Epoch("2026-03-01T12:00:00.1234567 UTC").datetime().microsecond, 123457)
        self.assertEqual(lo.Epoch("2026-12-31T23:59:59.9999996 UTC").datetime(), datetime.datetime(2027, 1, 1, tzinfo=utc))

    def test_what_a_datetime_cannot_hold(self):
        with self.assertRaises(ValueError) as raised:
            lo.Epoch("2016-12-31T23:59:60.5 UTC").datetime()
        self.assertIn("leap second", str(raised.exception))
        with self.assertRaises(TypeError):
            lo.Epoch.from_datetime(datetime.date(2026, 3, 1))
        with self.assertRaises(TypeError):
            lo.Epoch.from_datetime("2026-03-01T12:00:00")


def earth_orbit():
    return lo.model.ModelDescription(
        ephemerides=["de432s.bsp"],
        bodies=[
            lo.model.Body(name="Earth", naif_id=399, gm=398600.4415, radius=6378.1363, j2=1.0826359e-3),
            lo.model.Body(name="Moon", naif_id=301, gm=4902.800066),
            lo.model.Body(name="Sun", naif_id=10, gm=132712440041.93938),
        ],
        dynamics=lo.model.Dynamics(
            name="earth_orbit",
            center="Earth",
            span=lo.universe.Span(start="2026-01-01T00:00:00 TDB", end=lo.Epoch("2026-01-03T00:00:00 TDB")),
            forces=[lo.universe.PointMass(body="Earth"), lo.universe.ZonalJ2(body="Earth"), lo.universe.ThirdBody(body="Moon"),
                    lo.universe.ThirdBody(body="Sun")],
        ),
    )


@unittest.skipUnless(KERNEL, "needs LUNORBIT_DE432S")
class Engine(unittest.TestCase):
    """Test 7."""

    X0 = np.array([6778.137, 0.0, 0.0, 0.0, 4.766, 6.009])

    def setUp(self):
        self.model = earth_orbit().build(directory=os.path.dirname(KERNEL))

    def test_any_scale_and_text_where_an_epoch_is_taken(self):
        start, end = lo.Epoch("2026-01-01T12:00:00 UTC"), lo.Epoch("2026-01-01T18:00:00 UTC")
        reference_run = lo.model.propagate(self.model, start.tdb(), self.X0, end.tdb())
        self.assertEqual(reference_run.start.scale, "TDB")
        self.assertEqual(reference_run.start, start)
        for t0, t1 in ((start, end), (str(start), str(end)), (start.gps(), end.tt()), (start.tai(), str(end.tdb()))):
            run = lo.model.propagate(self.model, t0, self.X0, t1)
            np.testing.assert_array_equal(run.x, reference_run.x)
            self.assertEqual(str(run.end), str(reference_run.end))
            middle = start + 3 * lo.HOUR
            np.testing.assert_array_equal(run.state(middle), reference_run.state(middle.tdb()))
            np.testing.assert_array_equal(run.state(str(middle)), reference_run.state(middle.tdb()))

    def test_a_text_that_is_not_an_epoch(self):
        t1 = lo.Epoch("2026-01-01T18:00:00 TDB")
        for bad in ("2026-01-01  12:00:00 TDB", "2026-01-01T12:00:00", "noon"):
            with self.assertRaisesRegex(ValueError, f"'{bad}'"):
                lo.model.propagate(self.model, bad, self.X0, t1)
        for bad in (9556.5, None):
            with self.assertRaises(TypeError):
                lo.model.propagate(self.model, bad, self.X0, t1)

    def test_a_description_takes_them_too(self):
        span = lo.universe.Span(start="2026-01-01T00:00:00 UTC", end=lo.Epoch("2026-01-03T00:00:00 TT"))
        self.assertEqual(span.start.scale, "TDB")
        self.assertEqual(span.start, lo.Epoch("2026-01-01T00:00:00 UTC"))
        self.assertEqual(str(span.end), str(lo.Epoch("2026-01-03T00:00:00 TT").tdb()))
        span.end = "2026-01-04T00:00:00 TDB"
        self.assertEqual(str(span.end), "2026-01-04T00:00:00 TDB")
        with self.assertRaisesRegex(ValueError, "Span: end: 'the fourth' is not an epoch"):
            span.end = "the fourth"

    def test_fixes_keep_gps_time(self):
        start = lo.Epoch("2026-01-01T12:00:00 UTC")
        epochs = [start + 60.0 * k for k in range(5)]
        fixes = lo.od.FixSet(epochs, np.zeros((5, 3)), sigma_r=1e-3)
        self.assertEqual([t.scale for t in fixes.epochs], ["GPS"] * 5)
        self.assertEqual([str(t) for t in fixes.epochs], [str(t.gps()) for t in epochs])
        np.testing.assert_array_equal(fixes.seconds(start), 60.0 * np.arange(5))
        grid = lo.time.grid(start.gps(), start.gps() + 240.0, step=60.0)
        self.assertEqual(lo.od.FixSet(grid, np.zeros((5, 3)), sigma_r=1e-3).epochs, fixes.epochs)
        self.assertEqual(len(fixes.within(start + 30.0, str(start + 150.0)).epochs), 2)
        # The fixes' GPS time into the dynamics' TDB is the engine's own conversion (spec 0015 (1)).
        self.assertEqual(str(fixes.epochs[0].tdb()), str(start.tdb()))

    def test_many_epochs_as_a_grid(self):
        start = lo.Epoch("2026-01-01T12:00:00 UTC")
        grid = lo.time.grid(start, start + 6 * lo.HOUR, step=2 * lo.HOUR)
        arc = lo.model.propagate_segments(self.model, start, self.X0, start + 8 * lo.HOUR, boundaries=grid[1:])
        self.assertEqual([str(t) for t in arc.epochs][1:4], [str(t.tdb()) for t in grid[1:]])


class Grid(unittest.TestCase):
    """Test 8."""

    def setUp(self):
        self.t0 = lo.Epoch("2026-03-01T00:00:00 UTC")

    def test_by_step(self):
        grid = lo.time.grid(self.t0, self.t0 + lo.DAY, step=10 * lo.MINUTE)
        self.assertEqual(len(grid), 145)
        np.testing.assert_array_equal(grid.seconds, 600.0 * np.arange(145))
        self.assertEqual(grid.start, self.t0)
        self.assertEqual(grid.scale, "UTC")
        self.assertEqual(str(grid[0]), "2026-03-01T00:00:00 UTC")
        self.assertEqual(str(grid[-1]), "2026-03-02T00:00:00 UTC")
        self.assertEqual(str(grid[7]), "2026-03-01T01:10:00 UTC")
        self.assertEqual([str(t) for t in grid][7], "2026-03-01T01:10:00 UTC")
        self.assertIsInstance(grid[0], lo.Epoch)

    def test_the_end_off_the_steps(self):
        grid = lo.time.grid(self.t0, self.t0 + 250.0, step=100.0)
        np.testing.assert_array_equal(grid.seconds, [0.0, 100.0, 200.0, 250.0])
        np.testing.assert_array_equal(lo.time.grid(self.t0, self.t0 + 250.0, step=100.0, last=False).seconds,
                                      [0.0, 100.0, 200.0])
        # A step that does not divide the span in floats still lands on the end once.
        tenth = lo.time.grid(self.t0, self.t0 + 1.0, step=0.1)
        self.assertEqual(len(tenth), 11)
        self.assertEqual(tenth[-1], self.t0 + 1.0)
        self.assertEqual(len(lo.time.grid(self.t0, self.t0, step=60.0)), 1)

    def test_by_count_and_backward(self):
        grid = lo.time.grid(self.t0, "2026-03-01T00:00:10 UTC", count=5)
        np.testing.assert_array_equal(grid.seconds, [0.0, 2.5, 5.0, 7.5, 10.0])
        back = lo.time.grid(self.t0, self.t0 - 250.0, step=-100.0)
        np.testing.assert_array_equal(back.seconds, [0.0, -100.0, -200.0, -250.0])
        self.assertEqual(str(back[-1]), "2026-02-28T23:55:50 UTC")
        other = lo.time.grid(self.t0, self.t0.tdb() + 60.0, count=2)
        self.assertEqual(other.scale, "UTC")
        self.assertEqual(other[-1], self.t0 + 60.0)

    def test_refusals(self):
        t1 = self.t0 + 100.0
        for arguments in ({}, {"step": 10.0, "count": 3}, {"step": 0.0}, {"step": -10.0}, {"step": float("nan")},
                          {"count": 1}, {"count": 0}):
            with self.assertRaises(ValueError, msg=arguments):
                lo.time.grid(self.t0, t1, **arguments)
        with self.assertRaises(ValueError):
            lo.time.Epochs(self.t0, [[0.0, 1.0]])
        with self.assertRaises(ValueError):
            lo.time.Epochs(self.t0, [0.0, float("nan")])

    def test_a_sequence_of_epochs(self):
        grid = lo.time.grid(self.t0, self.t0 + 40.0, step=10.0)
        self.assertEqual(len(grid[1:4]), 3)
        self.assertEqual(grid[1:4][0], self.t0 + 10.0)
        self.assertEqual(grid[1:4].start, self.t0)
        self.assertEqual(list(grid[::2]), [self.t0, self.t0 + 20.0, self.t0 + 40.0])
        self.assertIn(self.t0 + 30.0, grid)
        self.assertEqual(grid.index(self.t0 + 30.0), 3)
        self.assertEqual(list(reversed(grid))[0], self.t0 + 40.0)
        with self.assertRaises(IndexError):
            grid[5]
        with self.assertRaises((ValueError, TypeError)):
            grid.seconds[0] = 1.0
        shifted = grid + 5.0
        self.assertEqual(shifted[0], self.t0 + 5.0)
        np.testing.assert_array_equal(shifted - self.t0, [5.0, 15.0, 25.0, 35.0, 45.0])
        np.testing.assert_array_equal((grid - 5.0) - self.t0.tai(), [-5.0, 5.0, 15.0, 25.0, 35.0])
        self.assertEqual(grid, lo.time.Epochs(str(self.t0), [0.0, 10.0, 20.0, 30.0, 40.0]))
        self.assertNotEqual(grid, shifted)
        self.assertEqual(repr(grid), "Epochs(5 from 2026-03-01T00:00:00 UTC to 2026-03-01T00:00:40 UTC)")


if __name__ == "__main__":
    unittest.main()
