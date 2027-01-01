# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Orbit events from Python (spec 0024 test 5): run_events on the guide's OD run's OEM and on its prediction continued,
the events document, the ground track, the command line lunorbit-events and its exit status by stage."""

import contextlib
import io
import os
import pathlib
import tempfile
import unittest

import lunorbit
import lunorbit.events_cli

SOURCE = pathlib.Path(os.environ.get("LUNORBIT_SOURCE_DIR", pathlib.Path(__file__).resolve().parents[2]))
EXAMPLES = SOURCE / "examples"
SPK = pathlib.Path(os.environ.get("LUNORBIT_DE432S", SOURCE / "oracle" / "cache" / "de432s.bsp"))

EVENTS = """schema_version: 1
name: events
orbit:
{orbit}
ephemerides:
  - {spk}
earth_orientation:
  precession_nutation:
    - {tables}/tab5.2a.txt
    - {tables}/tab5.2b.txt
    - {tables}/tab5.2d.txt
  eop: {eop}
step: {step}
ground_track:
  step: 5 min
products:
  directory: events
"""


@unittest.skipUnless(SPK.exists(), "oracle/cache has no de432s.bsp")
class EventsTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.directory = pathlib.Path(tempfile.mkdtemp())
        od = lunorbit.od.run(EXAMPLES / "leo_od.yaml", directory=cls.directory / "od")
        cls.common = dict(
            spk=SPK,
            tables=SOURCE / "oracle" / "cache",
            eop=SOURCE / "oracle" / "independent" / "data" / "finals2000A_2026.txt",
        )
        cls.from_oem = cls.directory / "from_oem.yaml"
        cls.from_oem.write_text(
            EVENTS.format(orbit=f"  ephemeris: {od.document['products']['oem']}", step="10 s", **cls.common)
        )
        cls.continued = cls.directory / "continued.yaml"
        orbit = (
            f"  previous: {od.document['products']['result']}\n"
            f"  model: {EXAMPLES / 'leo_empirical.yaml'}\n"
            "  duration: 11 h"
        )
        cls.continued.write_text(EVENTS.format(orbit=orbit, step="10 s", **cls.common))

    def test_run_events(self):
        d = lunorbit.products.run_events(self.from_oem)
        self.assertEqual(d["orbit"]["source"], "ephemeris")
        self.assertGreater(len(d["eclipses"]), 2)
        self.assertGreater(len(d["nodes"]), 6)
        for node in d["nodes"]:
            self.assertTrue(node["epoch"].endswith(" UTC"))
            self.assertLess(abs(node["beta"]), 1.6)
        for orbit in d["orbits"]:
            self.assertAlmostEqual(orbit["sunlit_share"], 1.0 - orbit["eclipse"] / orbit["period"])
        table = pathlib.Path(d["products"]["ground_track"]).read_text().splitlines()
        self.assertEqual(table[0], "epoch,latitude_deg,longitude_deg,height_km,sun_fraction")
        self.assertEqual(len(table) - 1, d["ground_points"])
        again = lunorbit.products.read_events_result(self.directory / "events" / "events.json")
        self.assertEqual(again["nodes"], d["nodes"])
        self.assertIn("lunorbit orbit events", lunorbit.products.events_schema())
        self.assertIn("lunorbit orbit events result", lunorbit.products.events_result_schema())

    def test_continued_prediction(self):
        d = lunorbit.products.run_events(self.continued, directory=self.directory / "continued")
        self.assertEqual(d["orbit"]["source"], "prediction")
        self.assertGreater(d["orbit"]["position_sigma_end"], 0.0)
        self.assertTrue(pathlib.Path(d["products"]["oem"]).exists())
        self.assertGreater(len(d["orbits"]), 4)

    def test_command_line(self):
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = lunorbit.events_cli.main([str(self.from_oem), "--directory", tempfile.mkdtemp()])
        self.assertEqual(code, 0)
        self.assertIn("eclipses", out.getvalue())
        bad = self.directory / "bad.yaml"
        bad.write_text(self.from_oem.read_text().replace("step: 10 s", "step: 0 s"))
        err = io.StringIO()
        with contextlib.redirect_stderr(err):
            code = lunorbit.events_cli.main([str(bad), "--directory", str(self.directory / "bad")])
        self.assertEqual(code, 2)
        self.assertIn("step", err.getvalue())
        self.assertTrue((self.directory / "bad" / "error.json").exists())
        with self.assertRaises(lunorbit.Error):
            lunorbit.products.run_events(bad, directory=self.directory / "bad")


if __name__ == "__main__":
    unittest.main()
