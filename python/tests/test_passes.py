# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Ground station passes from Python (spec 0022 test 8): run_passes on the guide's OD run's OEM and on its prediction
continued, the passes document, the command line lunorbit-passes and its exit status by stage."""

import contextlib
import io
import os
import pathlib
import tempfile
import unittest

import lunorbit
import lunorbit.passes_cli

SOURCE = pathlib.Path(os.environ.get("LUNORBIT_SOURCE_DIR", pathlib.Path(__file__).resolve().parents[2]))
EXAMPLES = SOURCE / "examples"

PASSES = """schema_version: 1
name: stations
orbit:
{orbit}
light_time: receive
earth_orientation:
  precession_nutation:
    - {tables}/tab5.2a.txt
    - {tables}/tab5.2b.txt
    - {tables}/tab5.2d.txt
  eop: {eop}
stations:
  - name: MALARGUE
    latitude: -35.776 deg
    longitude: -69.398 deg
    height: 1550 m
    mask: 5 deg
    downlink_frequency: 2.2 GHz
  - name: HARTEBEESTHOEK
    latitude: -25.89 deg
    longitude: 27.69 deg
    height: 1.4 km
    horizon:
      - azimuth: 0 deg
        elevation: 5 deg
      - azimuth: 180 deg
        elevation: 8 deg
pointing:
  step: 30 s
products:
  directory: passes
"""


class PassesTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.directory = pathlib.Path(tempfile.mkdtemp())
        od = lunorbit.od.run(EXAMPLES / "leo_od.yaml", directory=cls.directory / "od")
        common = dict(
            tables=SOURCE / "oracle" / "cache",
            eop=SOURCE / "oracle" / "independent" / "data" / "finals2000A_2026.txt",
        )
        cls.from_oem = cls.directory / "from_oem.yaml"
        cls.from_oem.write_text(PASSES.format(orbit=f"  ephemeris: {od.document['products']['oem']}", **common))
        cls.continued = cls.directory / "continued.yaml"
        orbit = (
            f"  previous: {od.document['products']['result']}\n"
            f"  model: {EXAMPLES / 'leo_empirical.yaml'}\n"
            "  duration: 11 h"
        )
        cls.continued.write_text(PASSES.format(orbit=orbit, **common))

    def test_run_passes(self):
        d = lunorbit.products.run_passes(self.from_oem)
        self.assertEqual(d["light_time"], "receive")
        self.assertEqual([s["name"] for s in d["stations"]], ["MALARGUE", "HARTEBEESTHOEK"])
        passes = d["stations"][0]["passes"]
        self.assertGreater(len(passes), 0)
        for p in passes:
            self.assertGreater(p["max_elevation"], 0.087)
            self.assertTrue(p["tca"].endswith(" UTC"))
        table = pathlib.Path(d["products"]["pointing"]).read_text().splitlines()
        self.assertTrue(table[0].startswith("station,epoch,azimuth_deg"))
        again = lunorbit.products.read_passes_result(self.directory / "passes" / "passes.json")
        self.assertEqual(again["stations"], d["stations"])
        self.assertIn("lunorbit ground station passes", lunorbit.products.passes_schema())
        self.assertIn("lunorbit ground station passes result", lunorbit.products.passes_result_schema())

    def test_continued_prediction(self):
        d = lunorbit.products.run_passes(self.continued, directory=self.directory / "continued")
        self.assertEqual(d["orbit"]["source"], "prediction")
        self.assertGreater(d["orbit"]["position_sigma_end"], 0.0)
        self.assertTrue(pathlib.Path(d["products"]["oem"]).exists())

    def test_command_line(self):
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = lunorbit.passes_cli.main([str(self.from_oem), "--directory", tempfile.mkdtemp()])
        self.assertEqual(code, 0)
        self.assertIn("MALARGUE", out.getvalue())
        bad = self.directory / "bad.yaml"
        bad.write_text(self.from_oem.read_text().replace("light_time: receive", "light_time: sideways"))
        err = io.StringIO()
        with contextlib.redirect_stderr(err):
            code = lunorbit.passes_cli.main([str(bad), "--directory", str(self.directory / "bad")])
        self.assertEqual(code, 2)
        self.assertIn("sideways", err.getvalue())
        self.assertTrue((self.directory / "bad" / "error.json").exists())
        with self.assertRaises(lunorbit.Error):
            lunorbit.products.run_passes(bad, directory=self.directory / "bad")


if __name__ == "__main__":
    unittest.main()
