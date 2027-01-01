# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""lunorbit.universe (spec 0042 section 4.2, tests 1 to 8): the universe as an object that reads, writes and evaluates
itself. The numbers against SPICE are the engine's tests (test_moon_axes.cpp, test_sun_geometry.cpp) and
test_three_body.py's body states; here the object's form, its rules and what it keeps."""

import json
import math
import os
import pathlib
import tempfile
import unittest

import numpy as np

import lunorbit
import lunorbit as lo
from lunorbit import Epoch
from lunorbit import problem as pb
from lunorbit.universe import Body, Universe, station_position

SOURCE = pathlib.Path(os.environ.get("LUNORBIT_SOURCE_DIR", pathlib.Path(__file__).resolve().parents[2]))
MOON = SOURCE / "examples" / "scenario" / "moon" / "universe.yaml"
SCENARIO = SOURCE / "examples" / "scenario" / "scenario.yaml"
DE440S = pathlib.Path(os.environ.get("LUNORBIT_DE440S", SOURCE / "oracle" / "cache" / "de440s.bsp"))
GM_DE440 = SOURCE / "oracle" / "cache" / "gm_de440.tpc"
T0 = Epoch("2026-03-01T00:00:00 TDB")
DAY = 86400.0


class Documents(unittest.TestCase):
    """Test 1."""

    def test_load_is_read_and_resolved(self):
        loaded = Universe.load(MOON)
        as_written = Universe.read(MOON.read_text(), file="universe.yaml")
        self.assertNotEqual(as_written, loaded)
        self.assertIsNone(as_written.bodies["Moon"].gm)
        self.assertEqual(as_written.resolved(MOON.parent), loaded)
        # Resolved: the NAIF ids and the kernels' gm; the paths absolute.
        self.assertEqual(loaded.bodies["Moon"].naif_id, 301)
        self.assertAlmostEqual(loaded.bodies["Moon"].gm, 4902.8001, delta=1e-3)
        self.assertTrue(all(pathlib.Path(p).is_absolute() for p in loaded.ephemerides))
        # Without a directory the paths stay as written (and so are read from where the program runs).
        self.assertEqual([str(p) for p in as_written.ephemerides], ["../../../oracle/cache/de440s.bsp"])

    def test_write_reads_back(self):
        loaded = Universe.load(MOON)
        text = loaded.write()
        self.assertIn("kind: universe", text)
        self.assertEqual(Universe.read(text), loaded)
        with tempfile.TemporaryDirectory() as folder:
            path = pathlib.Path(folder) / "saved.yaml"
            loaded.save(path)
            self.assertEqual(path.read_text(), text)
            again = Universe.load(path)
            # The same universe but for the bodies' `sources`: the file gives the constants the kernels gave before.
            self.assertIsNotNone(loaded.bodies["Moon"].sources)
            self.assertIsNone(again.bodies["Moon"].sources)
            for body in again.bodies:
                body.sources = loaded.bodies[body.name].sources
            self.assertEqual(again, loaded)
            np.testing.assert_array_equal(
                Universe.load(path).state("Moon", T0, center="Earth"), loaded.state("Moon", T0, center="Earth")
            )
            with self.assertRaisesRegex(lunorbit.Error, "cannot write"):
                loaded.save(pathlib.Path(folder) / "none" / "saved.yaml")

    def test_errors_are_collected_and_located(self):
        with self.assertRaises(lunorbit.Error) as raised:
            Universe.read("schema_version: 1\nkind: universe\nnmae: x\nbodies:\n  - name: Earth\n    gmm: 1\n", file="u.yaml")
        text = str(raised.exception)
        self.assertIn("u.yaml:3", text)
        self.assertIn("u.yaml:6", text)

    def test_schema(self):
        schema = json.loads(Universe.schema())
        self.assertEqual(schema, json.loads((SOURCE / "schema" / "universe.schema.json").read_text()))

    def test_at_the_top_level_too(self):
        self.assertIs(lo.Universe, Universe)
        self.assertIs(lo.universe.Universe, Universe)
        self.assertEqual(Universe.__module__, "lunorbit._lunorbit.universe")


class Names(unittest.TestCase):
    """Test 2."""

    def setUp(self):
        self.universe = Universe.load(MOON)

    def test_entries_by_name(self):
        u = self.universe
        self.assertEqual(u.bodies["Moon"].name, "Moon")
        self.assertEqual(u.bodies["Moon"], u.bodies[1])
        self.assertEqual(u.bodies.names(), ["Earth", "Moon", "Sun", "EMB"])
        self.assertEqual(u.axes.names(), ["earth_moon", "moon_me", "earth_fixed"])
        self.assertEqual(u.stations["canberra"].body, "Earth")
        self.assertEqual(u.dynamics["ephemeris"].center, "Moon")
        self.assertEqual(u.spacecraft["probe"].thrusters.names(), [])
        self.assertIn("Moon", u.bodies)
        self.assertNotIn("Mars", u.bodies)
        self.assertNotIn(3, u.bodies)
        self.assertIn(u.bodies[0], list(u.bodies))

    def test_an_entry_is_the_universe_s_own(self):
        # Not a copy: a change through the name is the universe's.
        u = self.universe
        u.stations["south"].height = 2.0
        self.assertEqual(u.stations[0].height, 2.0)

    def test_an_unknown_name(self):
        u = self.universe
        with self.assertRaisesRegex(KeyError, "no body named 'Mon' \\(defined: Earth, Moon, Sun, EMB\\); did you mean 'Moon'\\?"):
            u.bodies["Mon"]
        with self.assertRaisesRegex(KeyError, "no station named 'kiruna' \\(defined: south, canberra\\)"):
            u.stations["kiruna"]
        with self.assertRaisesRegex(KeyError, "no thruster named 'hall' \\(none defined\\)"):
            u.spacecraft["probe"].thrusters["hall"]
        with self.assertRaises(IndexError):
            u.bodies[7]


class States(unittest.TestCase):
    """Tests 3 to 5."""

    @classmethod
    def setUpClass(cls):
        cls.universe = Universe.load(MOON)
        cls.epochs = [T0 + DAY * k for k in range(6)]

    def test_bodies_in_icrf(self):
        u = self.universe
        rows = u.state("Moon", self.epochs, center="Earth")
        self.assertEqual(rows.shape, (6, 6))
        self.assertTrue(rows.flags.c_contiguous)
        for k, e in enumerate(self.epochs):
            one = u.state("Moon", e, center="Earth")
            self.assertEqual(one.shape, (6,))
            np.testing.assert_array_equal(one, rows[k])
        np.testing.assert_array_equal(u.state("Moon", self.epochs, center="Earth", axes="icrf"), rows)
        # The Moon: 356 000 to 407 000 km from the Earth, at about 1 km/s.
        distance, speed = np.linalg.norm(rows[:, :3], axis=1), np.linalg.norm(rows[:, 3:], axis=1)
        self.assertTrue(np.all((distance > 3.56e5) & (distance < 4.07e5)), distance)
        self.assertTrue(np.all((speed > 0.95) & (speed < 1.1)), speed)
        # About the other: the negative, to rounding (each a chain of differences of its own).
        back = u.state("Earth", self.epochs, center="Moon")
        np.testing.assert_allclose(back, -rows, rtol=0, atol=4e-16 * distance.max())
        np.testing.assert_array_equal(u.state("Moon", T0, center="Moon"), np.zeros(6))

    def test_an_epoch_of_any_scale_or_its_text_and_a_grid(self):
        u = self.universe
        tdb = u.state("Sun", T0, center="Earth")
        np.testing.assert_array_equal(u.state("Sun", "2026-03-01T00:00:00 TDB", center="Earth"), tdb)
        np.testing.assert_array_equal(u.state("Sun", T0.utc(), center="Earth"), tdb)
        grid = lo.time.grid(T0, T0 + 2 * DAY, step=6 * lo.HOUR)
        rows = u.state("Sun", grid, center="Earth")
        self.assertEqual(rows.shape, (9, 6))
        np.testing.assert_array_equal(rows[0], tdb)
        self.assertEqual(u.state("Sun", [], center="Earth").shape, (0, 6))

    def test_axes_that_turn(self):
        # Test 4: the velocity is the one relative to the axes, the positions' rate along them.
        # The step between the differences' truncation and the noise of the Moon's rotation angle (2 200 rad since
        # 2000, so 2e-13 rad of rounding, 1e-7 km at the Earth's distance).
        u, h = self.universe, 30.0
        for axes in ("earth_moon", "moon_me"):
            with self.subTest(axes=axes):
                rows = u.state("Earth", self.epochs, center="Moon", axes=axes)
                icrf = u.state("Earth", self.epochs, center="Moon")
                np.testing.assert_allclose(
                    np.linalg.norm(rows[:, :3], axis=1), np.linalg.norm(icrf[:, :3], axis=1), rtol=1e-15
                )
                for k, e in enumerate(self.epochs):
                    turned = u.transform("icrf", axes, e) @ icrf[k]
                    np.testing.assert_allclose(rows[k], turned, rtol=0, atol=1e-15 * np.linalg.norm(icrf[k]))
                    ahead, behind = (u.state("Earth", e + s * h, center="Moon", axes=axes)[:3] for s in (1.0, -1.0))
                    np.testing.assert_allclose(rows[k, 3:], (ahead - behind) / (2.0 * h), rtol=0, atol=1e-8)
        # Along the axes that turn with the two, the Earth stays on -x of the Moon and moves along it alone.
        turning = u.state("Earth", self.epochs, center="Moon", axes="earth_moon")
        self.assertTrue(np.all(turning[:, 0] < -3.5e5))
        np.testing.assert_allclose(turning[:, 1:3], 0.0, atol=1e-9)
        np.testing.assert_allclose(turning[:, 4:], 0.0, atol=1e-12)

    def test_a_station(self):
        # Test 5: at rest at its place in its own axes; elsewhere (1) and (2).
        u = self.universe
        for name in ("south", "canberra"):
            with self.subTest(station=name):
                station = u.stations[name]
                shape = u.bodies[station.body].shape
                place = station_position(
                    station.latitude, station.longitude, station.height,
                    equatorial_radius=shape.equatorial_radius, flattening=shape.flattening,
                )
                at_rest = np.concatenate([place, np.zeros(3)])
                own = u.state(name, self.epochs, center=station.body, axes=station.axes)
                np.testing.assert_array_equal(own, np.tile(at_rest, (6, 1)))
                np.testing.assert_array_equal(u.state(name, T0, center=name), np.zeros(6))
                # (1): about another body in ICRF, its body's state plus its place taken out of its axes.
                other = "Sun"
                expected = u.state(station.body, self.epochs, center=other) + np.einsum(
                    "nij,j->ni", u.transform(station.axes, "icrf", self.epochs), at_rest
                )
                got = u.state(name, self.epochs, center=other)
                np.testing.assert_allclose(got, expected, rtol=0, atol=4e-16 * np.linalg.norm(expected[:, :3], axis=1).max())
                # (2): a body about the station along the station's axes.
                seen = u.state(other, self.epochs, center=name, axes=station.axes)
                along = u.state(other, self.epochs, center=station.body, axes=station.axes) - at_rest
                np.testing.assert_allclose(seen, along, rtol=0, atol=4e-16 * np.linalg.norm(along[:, :3], axis=1).max())
        # From the Moon's south pole the Earth stays low: within 8 deg of the horizon (the Moon's 6.7 deg of latitude
        # libration, the site's 0.55 deg from the pole and the parallax), by the place's own vertical.
        earth = u.state("Earth", self.epochs, center="south", axes="moon_me")[:, :3]
        up = u.state("south", T0, center="Moon", axes="moon_me")[:3]
        elevation = np.degrees(np.arcsin(earth @ up / (np.linalg.norm(earth, axis=1) * np.linalg.norm(up))))
        self.assertTrue(np.all(np.abs(elevation) < 8.0), elevation)
        # Two stations, one about the other.
        between = u.state("canberra", T0, center="south")
        np.testing.assert_allclose(
            between, u.state("canberra", T0, center="Moon") - u.state("south", T0, center="Moon"), rtol=0, atol=1e-9
        )

    def test_errors(self):
        u = self.universe
        stations = "stations: south, canberra"
        with self.assertRaisesRegex(lunorbit.Error, f"point: no body or station named 'sout' .*{stations}.*did you mean 'south'"):
            u.state("sout", T0, center="Moon")
        with self.assertRaisesRegex(lunorbit.Error, "center: no body or station named 'Mars'"):
            u.state("Moon", T0, center="Mars")
        with self.assertRaisesRegex(lunorbit.Error, "axes: no axes named 'moon_pa' \\(defined: earth_moon, moon_me, earth_fixed\\)"):
            u.state("Moon", T0, center="Earth", axes="moon_pa")
        with self.assertRaisesRegex(lunorbit.Error, "dynamics"):
            u.state("Moon", T0, center="Earth", axes="moon_me", dynamics="none")
        with self.assertRaises(TypeError):
            u.state("Moon", T0)  # the centre is always said
        with self.assertRaises(TypeError):
            u.state("Moon", T0, "Earth")  # and by its name
        with self.assertRaisesRegex(ValueError, "'yesterday' is not an epoch"):
            u.state("Moon", "yesterday", center="Earth")
        # Outside the ephemerides.
        with self.assertRaises(lunorbit.Error):
            u.state("Moon", Epoch("1700-01-01T00:00:00 TDB"), center="Earth")


class Transforms(unittest.TestCase):
    """Test 6."""

    @classmethod
    def setUpClass(cls):
        cls.universe = Universe.load(MOON)
        cls.epochs = [T0 + DAY * k for k in range(5)]

    def test_form(self):
        u = self.universe
        for source, target in (("icrf", "moon_me"), ("moon_me", "earth_moon"), ("earth_fixed", "moon_me")):
            with self.subTest(source=source, target=target):
                all_at = u.transform(source, target, self.epochs)
                rotations = u.rotation(source, target, self.epochs)
                self.assertEqual(all_at.shape, (5, 6, 6))
                self.assertEqual(rotations.shape, (5, 3, 3))
                self.assertTrue(all_at.flags.c_contiguous and rotations.flags.c_contiguous)
                for k, e in enumerate(self.epochs):
                    t, r = u.transform(source, target, e), u.rotation(source, target, e)
                    self.assertEqual((t.shape, r.shape), ((6, 6), (3, 3)))
                    np.testing.assert_array_equal(t, all_at[k])
                    np.testing.assert_array_equal(r, rotations[k])
                    np.testing.assert_array_equal(t[:3, :3], r)
                    np.testing.assert_array_equal(t[3:, 3:], r)
                    np.testing.assert_array_equal(t[:3, 3:], np.zeros((3, 3)))
                    np.testing.assert_allclose(r @ r.T, np.eye(3), rtol=0, atol=4e-15)
                    self.assertAlmostEqual(np.linalg.det(r), 1.0, delta=4e-15)
                    # There and back.
                    back = u.transform(target, source, e)
                    np.testing.assert_allclose(t @ back, np.eye(6), rtol=0, atol=4e-15)
                    np.testing.assert_allclose(u.rotation(target, source, e), r.T, rtol=0, atol=4e-16)

    def test_the_rate_is_the_rotation_s(self):
        u = self.universe
        for source, target, h, tolerance in (
            ("icrf", "moon_me", 100.0, 1e-13),
            ("moon_me", "earth_moon", 100.0, 2e-13),
            ("icrf", "earth_fixed", 3.0, 1e-11),  # the Earth's angle is 6e4 rad: 7e-12 of rounding in R
        ):
            with self.subTest(source=source, target=target):
                for e in self.epochs:
                    t = u.transform(source, target, e)
                    ahead, behind = (u.rotation(source, target, e + s * h) for s in (1.0, -1.0))
                    np.testing.assert_allclose(t[3:, :3], (ahead - behind) / (2.0 * h), rtol=0, atol=tolerance)

    def test_through_a_third(self):
        # From A to C is from A to B, then to C.
        u = self.universe
        direct = u.transform("moon_me", "earth_fixed", self.epochs)
        by_icrf = u.transform("icrf", "earth_fixed", self.epochs) @ u.transform("moon_me", "icrf", self.epochs)
        np.testing.assert_allclose(direct, by_icrf, rtol=0, atol=4e-16)
        by_turning = u.transform("earth_moon", "earth_fixed", self.epochs) @ u.transform("moon_me", "earth_moon", self.epochs)
        np.testing.assert_allclose(direct, by_turning, rtol=0, atol=1e-14)

    def test_icrf_and_the_same_axes(self):
        u = self.universe
        np.testing.assert_array_equal(u.transform("icrf", "icrf", T0), np.eye(6))
        np.testing.assert_array_equal(u.transform("moon_me", "moon_me", T0), np.eye(6))
        np.testing.assert_array_equal(u.rotation("moon_me", "moon_me", self.epochs), np.tile(np.eye(3), (5, 1, 1)))
        self.assertEqual(u.rotation("icrf", "moon_me", []).shape, (0, 3, 3))

    def test_errors(self):
        u = self.universe
        with self.assertRaisesRegex(lunorbit.Error, "source: no axes named 'mars'"):
            u.transform("mars", "moon_me", T0)
        with self.assertRaisesRegex(lunorbit.Error, "target: no axes named 'mars'"):
            u.rotation("moon_me", "mars", T0)
        with self.assertRaises(TypeError):
            u.transform("moon_me", T0)
        with self.assertRaisesRegex(lunorbit.Error, "dynamics"):
            u.transform("icrf", "moon_me", T0, dynamics="mars")
        # The Earth's orientation is read for a dynamics' span: without one the error says what is missing.
        spanless = pb.Scenario.load(SCENARIO).universe
        self.assertEqual(spanless.transform("icrf", "date", "2026-01-02T00:00:00 TDB").shape, (6, 6))
        spanless.dynamics[0].span = None
        with self.assertRaisesRegex(lunorbit.Error, "dynamics.span: needed with an earth_orientation"):
            spanless.transform("icrf", "date", "2026-01-02T00:00:00 TDB")


@unittest.skipUnless(hasattr(lunorbit, "transfer"), "a build without the transfer design")
class MoonEquator(unittest.TestCase):
    """lunorbit.transfer.moon_equator_axes (spec 0041 (7)), on the universe's transforms."""

    def test_axes(self):
        # The Moon's equator at an epoch as a transfer's axes: rows orthonormal and right-handed, z the pole of the
        # model's axes, x ICRF's x turned onto that equator (in the plane of ICRF's x and z, ahead of the pole's side);
        # the universe as it was. PA's pole is ME's within the frames' 0.03 deg, and not ME's.
        from lunorbit import transfer

        universe = Universe.load(MOON)
        count = len(universe.axes)
        pa = transfer.moon_equator_axes(universe, T0)
        me = transfer.moon_equator_axes(universe, T0, model="me", dynamics="ephemeris")
        self.assertEqual(len(universe.axes), count)
        np.testing.assert_allclose(pa @ pa.T, np.eye(3), rtol=0, atol=1e-15)
        self.assertAlmostEqual(np.linalg.det(pa), 1.0, places=14)
        np.testing.assert_array_equal(me[2], universe.transform("icrf", "moon_me", T0)[2, :3])
        between = math.degrees(math.acos(min(1.0, float(pa[2] @ me[2]))))
        self.assertTrue(1e-4 < between < 0.05, between)
        self.assertAlmostEqual(float(pa[0] @ np.cross([1.0, 0.0, 0.0], pa[2])), 0.0, places=15)
        self.assertGreater(pa[0, 0], 0.0)
        # The Moon's equator is within 1.6 deg of the ecliptic: its pole 23.4 +- 1.6 deg from ICRF's z.
        tilt = math.degrees(math.acos(pa[2, 2]))
        self.assertTrue(21.5 < tilt < 25.5, tilt)
        with self.assertRaisesRegex(ValueError, "has no Moon"):
            transfer.moon_equator_axes(Universe(name="none", bodies=[Body(name="Earth")]), T0)


class Kept(unittest.TestCase):
    """Test 7: what a universe keeps."""

    def test_the_files_are_read_once(self):
        with tempfile.TemporaryDirectory() as folder:
            ephemeris = pathlib.Path(folder) / "de440s.bsp"
            os.symlink(DE440S, ephemeris)
            u = Universe.read(
                f"""schema_version: 1
kind: universe
name: kept
constants:
  - {GM_DE440}
ephemerides:
  - {ephemeris}
bodies:
  - Earth
  - Moon
dynamics:
  - name: earth
    center: Earth
    forces:
      - type: point_mass
        body: Earth
"""
            ).resolved()
            first = u.state("Moon", T0, center="Earth")
            ephemeris.unlink()
            # The second call reads no file: the same bits from what the first kept.
            np.testing.assert_array_equal(u.state("Moon", T0, center="Earth"), first)
            np.testing.assert_allclose(u.state("Earth", [T0, T0 + DAY], center="Moon")[0], -first, rtol=0, atol=1e-10)
            # A copy shares what the universe keeps (spec 0042 section 4.5) and reads no file either; a changed copy is
            # another universe, which reads its files, and so is the universe once it is changed.
            copy = u.copy()
            self.assertEqual(copy, u)
            np.testing.assert_array_equal(copy.state("Moon", T0, center="Earth"), first)
            copy.bodies.append(Body(name="Sun", naif_id=10, gm=1.3271244e11))
            with self.assertRaises(lunorbit.Error):
                copy.state("Moon", T0, center="Earth")
            np.testing.assert_array_equal(u.state("Moon", T0, center="Earth"), first)
            u.bodies.append(Body(name="Sun", naif_id=10, gm=1.3271244e11))
            with self.assertRaises(lunorbit.Error):
                u.state("Moon", T0, center="Earth")

    def test_a_flight_s_bits(self):
        # The universe's own models, a copy's (which shares them) and those of the same universe loaded again: the
        # same flight.
        s = pb.Scenario.load(SCENARIO)
        u = s.universe
        ends = []
        for flight in (
            s.trajectory.fly(u, dense=False),
            s.trajectory.fly(u, dense=False),
            s.trajectory.fly(u.copy(), dense=False),
            s.trajectory.fly(pb.Scenario.load(SCENARIO).universe, dense=False),
        ):
            ends.append(np.concatenate([np.asarray(arc.end.x) for arc in flight.arcs]))
        for other in ends[1:]:
            np.testing.assert_array_equal(other, ends[0])
        # A changed copy is another universe with models of its own, and the first's are as they were.
        heavier = u.copy()
        next(b for b in heavier.bodies if b.name == "Earth").gm *= 1.001
        moved = np.asarray(s.trajectory.fly(heavier, dense=False).arcs[0].end.x) - ends[0][:6]
        self.assertGreater(np.linalg.norm(moved[:3]), 1.0)
        again = s.trajectory.fly(u, dense=False)
        np.testing.assert_array_equal(np.concatenate([np.asarray(arc.end.x) for arc in again.arcs]), ends[0])
        # The functions at points likewise.
        values = [
            s.trajectory.fly(given, dense=False).value({"a": "Earth.semi_major_axis @ kick.end"})
            for given in (u, pb.Scenario.load(SCENARIO).universe)
        ]
        self.assertEqual(values[0], values[1])


class Attributes(unittest.TestCase):
    """Test 8."""

    def test_no_attribute_that_is_no_field(self):
        u = Universe(name="mine")
        u.name = "yours"
        self.assertEqual(u.name, "yours")
        with self.assertRaisesRegex(AttributeError, "Universe has no field 'nmae'; did you mean 'name'\\?"):
            u.nmae = "x"
        with self.assertRaisesRegex(AttributeError, "Universe has no field 'models'"):
            u.models = None
        with self.assertRaises(AttributeError):
            u.body = []
        with self.assertRaisesRegex(AttributeError, "Universe has no field 'state'"):
            u.state = None  # a method is not shadowed
        with self.assertRaises(TypeError):
            Universe(nmae="x")
        self.assertEqual(Universe(name="yours"), u)

    def test_an_unresolved_universe_says_so(self):
        # Built by hand and not resolved: the error names what is missing, not a crash.
        u = Universe(name="mine", bodies=[Body(name="Earth"), Body(name="Moon")])
        with self.assertRaises(lunorbit.Error):
            u.state("Moon", T0, center="Earth")


if __name__ == "__main__":
    unittest.main()
