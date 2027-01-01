# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""TLEs and OMMs from Python (spec 0023 test 8): run_tle on the guide's OD run's ephemeris, the document, the command
line lunorbit-tle and its exit status by stage; a TLE's fields and SGP4's states from its lines."""

import contextlib
import io
import os
import pathlib
import tempfile
import unittest

import numpy as np

import lunorbit
import lunorbit.tle_cli

SOURCE = pathlib.Path(os.environ.get("LUNORBIT_SOURCE_DIR", pathlib.Path(__file__).resolve().parents[2]))
EXAMPLES = SOURCE / "examples"
DATA = SOURCE / "oracle" / "independent" / "data"

DESCRIPTION = """schema_version: 1
name: example
orbit:
  ephemeris: {oem}
earth_orientation:
  precession_nutation:
    - {tables}/tab5.2a.txt
    - {tables}/tab5.2b.txt
    - {tables}/tab5.2d.txt
  eop: {eop}
fit:
  bstar: {bstar}
object:
  name: EXAMPLE
  international_designator: 2026-001A
products:
  directory: tle
"""


# A universe with the run's Earth orientation over the run's days: what products.fit_tle takes in the run file's place.
UNIVERSE = """schema_version: 1
kind: universe
name: tle
constants:
  - {tables}/gm_de440.tpc
ephemerides:
  - {tables}/de440s.bsp
earth_orientation:
  precession_nutation:
    - {tables}/tab5.2a.txt
    - {tables}/tab5.2b.txt
    - {tables}/tab5.2d.txt
  eop: {eop}
bodies:
  - name: Earth
    shape:
      equatorial_radius: 6378.137 km
      flattening: 0.0033528106647474805
axes:
  - name: itrf
    type: body_fixed
    body: Earth
dynamics:
  - name: earth
    center: Earth
    span:
      start: 2025-12-31T00:00:00 TDB
      end: 2026-01-03T00:00:00 TDB
    forces:
      - type: point_mass
        body: Earth
"""


class TleTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.directory = pathlib.Path(tempfile.mkdtemp())
        od = lunorbit.od.run(EXAMPLES / "leo_od.yaml", directory=cls.directory / "od")
        common = dict(
            oem=od.document["products"]["oem"],
            tables=SOURCE / "oracle" / "cache",
            eop=SOURCE / "oracle" / "independent" / "data" / "finals2000A_2026.txt",
        )
        cls.description = cls.directory / "tle.yaml"
        cls.description.write_text(DESCRIPTION.format(bstar="estimated", **common))
        cls.bad = cls.directory / "bad.yaml"
        cls.bad.write_text(DESCRIPTION.format(bstar="sometimes", **common))
        cls.oem = pathlib.Path(common["oem"])
        cls.universe = cls.directory / "universe.yaml"
        cls.universe.write_text(UNIVERSE.format(tables=common["tables"], eop=common["eop"]))

    def test_run_tle(self):
        d = lunorbit.products.run_tle(self.description)
        self.assertEqual(d["tle"][0], "EXAMPLE")
        self.assertEqual(d["orbit"]["source"], "ephemeris")
        self.assertLess(d["fit"]["rounded"]["rms"], 1.0)
        tle = lunorbit.products.Tle.read("\n".join(d["tle"]))
        self.assertEqual(tle.name, "EXAMPLE")
        self.assertAlmostEqual(tle.inclination, d["elements"]["inclination"], delta=0.5e-4)
        self.assertEqual(tle.international_designator, "26001A")
        self.assertEqual(list(tle.lines), d["tle"][1:])
        again = lunorbit.products.read_tle_result(self.directory / "tle" / "tle.json")
        self.assertEqual(again["tle"], d["tle"])
        self.assertIn("lunorbit TLE and OMM fit", lunorbit.products.tle_schema())
        self.assertIn("lunorbit TLE and OMM fit result", lunorbit.products.tle_result_schema())

    def test_fit_tle_of_the_runs_ephemeris(self):
        # Spec 0042 section 4.5 part 4, test 6: the fit from Python, of the same ephemeris with a universe of the
        # same Earth orientation, gives the lines the run writes; the designator in either form.
        d = lunorbit.products.run_tle(self.description)
        universe = lunorbit.Universe.load(self.universe)
        message = lunorbit.products.Oem.load(self.oem)
        for designator in ("2026-001A", "26001A"):
            fit = lunorbit.products.fit_tle(
                message, universe=universe, name="EXAMPLE", international_designator=designator
            )
            self.assertEqual(fit.tle.write().splitlines(), d["tle"])
        self.assertEqual(fit.samples, d["fit"]["samples"])
        self.assertAlmostEqual(fit.rms, d["fit"]["rounded"]["rms"], delta=1e-9)
        self.assertAlmostEqual(fit.fitted_rms, d["fit"]["fitted"]["rms"], delta=1e-9)
        self.assertEqual(fit.tle.international_designator, "26001A")
        with self.assertRaisesRegex(lunorbit.Error, "YYYY-NNNP"):
            lunorbit.products.fit_tle(message, universe=universe, international_designator="2026/001A")
        # A station's passes take the same pair; this universe has no station.
        with self.assertRaisesRegex(lunorbit.Error, "station"):
            lunorbit.products.passes(message, "kiruna", universe=universe)

    def test_sgp4_from_lines(self):
        line1 = "1 00005U 58002B   00179.78495062  .00000023  00000-0  28098-4 0  4753"
        line2 = "2 00005  34.2682 348.7242 1859667 331.7664  19.3264 10.82419157413667"
        tle = lunorbit.products.Tle.read(line1 + "\n" + line2)
        state = tle.state([tle.epoch, tle.epoch + 360.0 * lunorbit.MINUTE])
        # The paper's published output (tcppver.out) for object 5.
        self.assertAlmostEqual(state[0, 0], 7022.46529266, delta=1e-7)
        self.assertAlmostEqual(state[1, 0], -7154.03120202, delta=1e-7)
        np.testing.assert_array_equal(tle.state(tle.epoch), state[0])
        with self.assertRaises(lunorbit.Error):
            lunorbit.products.Tle.read(line1[:-1] + "0\n" + line2)

    def test_command_line(self):
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = lunorbit.tle_cli.main([str(self.description), "--directory", tempfile.mkdtemp()])
        self.assertEqual(code, 0)
        self.assertIn("EXAMPLE", out.getvalue())
        err = io.StringIO()
        with contextlib.redirect_stderr(err):
            code = lunorbit.tle_cli.main([str(self.bad), "--directory", str(self.directory / "bad")])
        self.assertEqual(code, 2)
        self.assertIn("sometimes", err.getvalue())
        self.assertTrue((self.directory / "bad" / "error.json").exists())


if __name__ == "__main__":
    unittest.main()
