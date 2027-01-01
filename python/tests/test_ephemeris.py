# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""An ephemeris converted and its OPM from Python (spec 0025 test 6): run_ephemeris on the guide's OD run's OEM, the
document, the files written, the command line lunorbit-ephemeris and its exit status by stage."""

import contextlib
import io
import os
import pathlib
import tempfile
import unittest

import lunorbit
import lunorbit.ephemeris_cli

SOURCE = pathlib.Path(os.environ.get("LUNORBIT_SOURCE_DIR", pathlib.Path(__file__).resolve().parents[2]))
EXAMPLES = SOURCE / "examples"
TABLES = SOURCE / "oracle" / "cache"

EPHEMERIS = """schema_version: 1
name: converted
orbit:
  ephemeris: {oem}
earth_orientation:
  precession_nutation:
    - {tables}/tab5.2a.txt
    - {tables}/tab5.2b.txt
    - {tables}/tab5.2d.txt
  eop: {eop}
originator: LUNA SPACE
oem:
  frame: ITRF
  step: {step}
  covariance: false
opm:
  epoch: 2026-01-01T12:30:18 GPS
  gm: 398600.4415 km^3/s^2
  spacecraft:
    mass: 100 kg
    drag_area: 1 m^2
    drag_coefficient: 2.2
  manoeuvres:
    - epoch: 2026-01-01T13:00:18 GPS
      along_track: 1 cm/s
      delta_mass: -0.004 kg
products:
  directory: ephemeris
"""


@unittest.skipUnless((TABLES / "tab5.2a.txt").exists(), "oracle/cache has no IERS tables")
class EphemerisTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.directory = pathlib.Path(tempfile.mkdtemp())
        od = lunorbit.od.run(EXAMPLES / "leo_od.yaml", directory=cls.directory / "od")
        cls.common = dict(
            oem=od.document["products"]["oem"],
            tables=TABLES,
            eop=SOURCE / "oracle" / "independent" / "data" / "finals2000A_2026.txt",
        )
        cls.file = cls.directory / "ephemeris.yaml"
        cls.file.write_text(EPHEMERIS.format(step="5 min", **cls.common))

    def test_run_ephemeris(self):
        d = lunorbit.products.run_ephemeris(self.file)
        self.assertEqual(d["orbit"]["source"], "ephemeris")
        self.assertEqual(d["oem"]["frame"], "ITRF2000")
        self.assertEqual(d["oem"]["step"], 300.0)
        self.assertEqual(d["oem"]["covariances"], 0)
        self.assertEqual(d["oem"]["states"], 72)  # six hours from 12:00:00 UTC, the last tag 17:59:00
        self.assertEqual(
            d["opm"],
            {
                "epoch": "2026-01-01T12:30:00.000 UTC",
                "frame": "GCRF",
                "elements": True,
                "covariance": True,
                "manoeuvres": 1,
            },
        )
        written = lunorbit.products.Oem.load(d["products"]["oem"])
        self.assertEqual(written.segments[0].metadata.ref_frame, "ITRF2000")
        self.assertEqual(written.header.originator, "LUNA SPACE")
        opm = pathlib.Path(d["products"]["opm"]).read_text()
        self.assertTrue(opm.startswith("CCSDS_OPM_VERS = 3.0\n"))
        for keyword in ("EPOCH = 2026-01-01T12:30:00.000000", "SEMI_MAJOR_AXIS", "DRAG_COEFF", "COV_REF_FRAME = RTN"):
            self.assertIn(keyword, opm)
        # Spec 0025 test 8: the manoeuvre's parameters, impulsive, in RTN, with its mass change.
        for line in (
            "MAN_EPOCH_IGNITION = 2026-01-01T13:00:00.000000\n",
            "MAN_DELTA_MASS = -4.000000000000000e-03 [kg]\n",
            "MAN_REF_FRAME = RTN\n",
            "MAN_DV_2 =  1.000000000000000e-05 [km/s]\n",
        ):
            self.assertIn(line, opm)
        again = lunorbit.products.read_ephemeris_result(self.directory / "ephemeris" / "ephemeris.json")
        self.assertEqual(again["oem"], d["oem"])
        self.assertIn("lunorbit ephemeris conversion", lunorbit.products.ephemeris_schema())
        self.assertIn("lunorbit ephemeris conversion result", lunorbit.products.ephemeris_result_schema())

    def test_command_line(self):
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = lunorbit.ephemeris_cli.main([str(self.file), "--directory", tempfile.mkdtemp()])
        self.assertEqual(code, 0)
        self.assertIn("an ephemeris in ITRF2000 of 72 states", out.getvalue())
        self.assertIn("an OPM at 2026-01-01T12:30:00 in GCRF with elements and covariance", out.getvalue())
        bad = self.directory / "bad.yaml"
        bad.write_text(EPHEMERIS.format(step="0.5 s", **self.common))
        err = io.StringIO()
        with contextlib.redirect_stderr(err):
            code = lunorbit.ephemeris_cli.main([str(bad), "--directory", str(self.directory / "bad")])
        self.assertEqual(code, 2)
        self.assertIn("step", err.getvalue())
        self.assertTrue((self.directory / "bad" / "error.json").exists())
        outside = self.directory / "outside.yaml"
        outside.write_text(self.file.read_text().replace("2026-01-01T12:30:18 GPS", "2026-01-03T00:00:00 GPS"))
        with contextlib.redirect_stderr(io.StringIO()):
            code = lunorbit.ephemeris_cli.main([str(outside), "--directory", str(self.directory / "outside")])
        self.assertEqual(code, 3)
        with self.assertRaises(lunorbit.Error):
            lunorbit.products.run_ephemeris(bad, directory=self.directory / "bad")


if __name__ == "__main__":
    unittest.main()
