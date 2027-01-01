# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""OD products from Python (spec 0017): OEM messages read, changed and written (test 7); lunorbit's reading of an OEM
against an independent reader's (test 4); the prediction with its covariance and the OEM product (test 12)."""

import json
import os
import pathlib
import tempfile
import unittest

import numpy as np

import lunorbit

SOURCE = pathlib.Path(os.environ.get("LUNORBIT_SOURCE_DIR", pathlib.Path(__file__).resolve().parents[2]))
EXAMPLES = SOURCE / "examples"
LEO_DRAG = EXAMPLES / "leo_drag.yaml"

MESSAGE = """CCSDS_OEM_VERS = 3.0
CREATION_DATE = 2026-11-13T12:00:00
ORIGINATOR = TEST

META_START
OBJECT_NAME = TEST SAT
OBJECT_ID = 2026-001A
CENTER_NAME = EARTH
REF_FRAME = GCRF
TIME_SYSTEM = UTC
START_TIME = 2026-10-01T00:00:00
STOP_TIME = 2026-10-01T00:02:00
INTERPOLATION = LAGRANGE
INTERPOLATION_DEGREE = 2
META_STOP

2026-10-01T00:00:00 7000.0 0.0 0.0 0.0 7.5 0.0
2026-10-01T00:01:00 6998.0 450.0 0.0 -0.06 7.49 0.0
2026-10-01T00:02:00 6992.0 899.0 0.0 -0.12 7.46 0.0

COVARIANCE_START
EPOCH = 2026-10-01T00:00:00
COV_REF_FRAME = RTN
1e-6
0 4e-6
0 0 1e-6
0 0 0 1e-12
0 0 0 0 1e-12
0 0 0 0 0 1e-12
COVARIANCE_STOP
"""


class Oem(unittest.TestCase):
    def test_read_and_fields(self):
        oem = lunorbit.products.Oem.read(MESSAGE)
        self.assertEqual(oem.header.version, "3.0")
        self.assertEqual(oem.header.originator, "TEST")
        self.assertEqual(oem.header.creation_date, "2026-11-13T12:00:00.000000000")
        self.assertEqual(len(oem.segments), 1)
        s = oem.segments[0]
        self.assertEqual(s.metadata.object_name, "TEST SAT")
        self.assertEqual(s.metadata.interpolation_degree, 2)
        self.assertIsNone(s.metadata.useable_start_time)
        self.assertEqual(s.epochs[1], "2026-10-01T00:01:00.000000000")
        self.assertEqual(s.states.shape, (3, 6))
        self.assertEqual(s.states[2, 1], 899.0)
        self.assertIsNone(s.accelerations)
        self.assertEqual(s.covariance_frames, ["RTN"])
        self.assertEqual(s.covariances[0][1, 1], 4e-6)
        # Time tags as TDB epochs: UTC + 37 s + 32.184 s, plus TDB - TT (about a millisecond).
        t = s.epoch(0)
        self.assertLess(abs((t - lunorbit.Epoch("2026-10-01T00:01:09.184 TDB"))), 2e-3)
        # Interpolation of the degree 2 through the three states, at a state and between two.
        np.testing.assert_array_equal(s.interpolate("2026-10-01T00:01:00"), s.states[1])
        self.assertAlmostEqual(s.interpolate("2026-10-01T00:00:30")[1], 225.125, places=9)
        np.testing.assert_allclose(s.state(t), s.states[0], rtol=0, atol=1e-9)
        with self.assertRaises(lunorbit.Error):
            s.interpolate("2026-10-01T00:03:00")

    def test_change_and_write(self):
        oem = lunorbit.products.Oem.read(MESSAGE)
        oem.header.version = "2.0"
        oem.header.comments = ["from Python"]
        oem.segments[0].metadata.object_name = "RENAMED"
        oem.segments[0].metadata.useable_stop_time = "2026-10-01T00:01:30"
        text = oem.write(epoch_digits=3)
        self.assertIn("CCSDS_OEM_VERS       = 2.0\nCOMMENT from Python\n", text)
        self.assertIn("OBJECT_NAME          = RENAMED\n", text)
        self.assertIn("USEABLE_STOP_TIME    = 2026-10-01T00:01:30.000\n", text)
        self.assertIn("2026-10-01T00:02:00.000  6.992000000000000e+03  8.990000000000000e+02", text)
        with tempfile.TemporaryDirectory() as d:
            path = pathlib.Path(d) / "x.oem"
            oem.save(path)
            back = lunorbit.products.Oem.load(path)
        self.assertEqual(back.segments[0].metadata.object_name, "RENAMED")
        np.testing.assert_array_equal(back.segments[0].states, oem.segments[0].states)
        # What the standard forbids: MESSAGE_ID in version 2.0.
        oem.header.message_id = "M-1"
        with self.assertRaises(lunorbit.Error):
            oem.write()

    def test_states_set(self):
        """A segment's ephemeris data from arrays: written and read back to the bit, what does not fit refused."""
        oem = lunorbit.products.Oem.read(MESSAGE)
        segment = oem.segments[0]
        tags = ["2026-10-01T00:00:00", "2026-10-01T00:00:30.25", "2026-10-01T00:02:00"]
        states = np.arange(18.0).reshape(3, 6) / 7.0
        segment.set_states(tags, states)
        np.testing.assert_array_equal(segment.states, states)
        self.assertIsNone(segment.accelerations)
        back = lunorbit.products.Oem.read(oem.write()).segments[0]
        np.testing.assert_allclose(back.states, states, rtol=1e-15)
        self.assertEqual([t[:22] for t in back.epochs], [t[:22] for t in segment.epochs])
        # A message from nothing: a new segment with the metadata of this one.
        made, new = lunorbit.products.Oem(), lunorbit.products.OemSegment()
        made.header, new.metadata = oem.header, segment.metadata
        new.set_states(tags, states)
        made.segments = [new]
        np.testing.assert_allclose(lunorbit.products.Oem.read(made.write()).segments[0].states, states, rtol=1e-15)
        with self.assertRaisesRegex(ValueError, "2 time tags for 3 states"):
            segment.set_states(tags[:2], states)
        with self.assertRaises(lunorbit.Error):
            segment.set_states(["no date", *tags[1:]], states)

    def test_independent_reader(self):
        """Spec 0017 test 4: the sample product written by lunorbit (oracle/independent/gen_oem_sample.py), as the `oem`
        package read it (check_oem.py, to the microsecond in the epochs) and as lunorbit reads it."""
        data = SOURCE / "oracle" / "independent" / "data"
        text = (data / "oem_sample.oem").read_text()
        ours = lunorbit.products.Oem.read(text)
        theirs = json.loads((data / "oem_reference.json").read_text())
        self.assertEqual(ours.header.version, theirs["version"])
        self.assertEqual(ours.header.creation_date[:26], theirs["header"]["CREATION_DATE"])
        self.assertEqual(ours.header.originator, theirs["header"]["ORIGINATOR"])
        self.assertEqual(len(ours.segments), len(theirs["segments"]))
        for s, ref in zip(ours.segments, theirs["segments"]):
            m = ref["metadata"]
            self.assertEqual(s.metadata.object_name, m["OBJECT_NAME"])
            self.assertEqual(s.metadata.object_id, m["OBJECT_ID"])
            self.assertEqual(s.metadata.center_name, m["CENTER_NAME"])
            self.assertEqual(s.metadata.ref_frame, m["REF_FRAME"])
            self.assertEqual(s.metadata.time_system, m["TIME_SYSTEM"])
            self.assertEqual(s.metadata.start_time[:26], m["START_TIME"])
            self.assertEqual(s.metadata.stop_time[:26], m["STOP_TIME"])
            self.assertEqual(s.metadata.interpolation, m["INTERPOLATION"])
            self.assertEqual(s.metadata.interpolation_degree, m["INTERPOLATION_DEGREE"])
            self.assertEqual([e[:26] for e in s.epochs], [x["epoch"] for x in ref["states"]])
            np.testing.assert_array_equal(s.states, np.array([x["x"] for x in ref["states"]]))
            self.assertEqual([e[:26] for e in s.covariance_epochs], [c["epoch"] for c in ref["covariances"]])
            self.assertEqual(s.covariance_frames, [c["frame"] for c in ref["covariances"]])
            for matrix, c in zip(s.covariances, ref["covariances"]):
                np.testing.assert_array_equal(matrix, np.array(c["matrix"]))
        self.assertGreaterEqual(len(ours.segments[0].epochs), 9)
        # The committed file is what lunorbit writes for what it reads.
        self.assertEqual(ours.write(), text)

    def test_errors(self):
        with self.assertRaisesRegex(lunorbit.Error, "line 1"):
            lunorbit.products.Oem.read("ORIGINATOR = X\n")
        with self.assertRaises(lunorbit.Error):
            lunorbit.products.Oem.load("/nonexistent/x.oem")


class Product(unittest.TestCase):
    """Three hours of fixes of the guide's drag model, Cd estimated; the prediction three hours on."""

    @classmethod
    def setUpClass(cls):
        d = lunorbit.model.ModelDescription.read(LEO_DRAG.read_text(), file=str(LEO_DRAG))
        cls.model = d.build(directory=EXAMPLES)
        cls.t0 = lunorbit.Epoch("2026-01-01T00:00:00 TDB")
        cls.t1 = cls.t0 + 3 * 3600.0
        x0 = np.array([6778.137, 0.0, 0.0, 0.0, 4.766, 6.009])
        start = lunorbit.Epoch("2026-01-01T00:00:00 GPS")
        epochs = [start + 30.0 * k for k in range(358)]
        fixes = lunorbit.od.simulate_fixes(cls.model, cls.t0, x0, epochs, sigma_r=1e-3, velocities=False, seed=3)
        cls.od = lunorbit.od.estimate(cls.model, cls.t0, cls.t1, fixes, x0=x0, estimated=["Cd"])

    def test_predict(self):
        t_e = self.t1 + 3 * 3600.0
        formal = self.od.predict(t_e)
        p = self.od.predict(t_e, consider={"Cd": 0.3}, covariance_scale=2.0)
        self.assertEqual(p.columns[-1], "consider:Cd")
        self.assertEqual(p.parameters["Cd"], self.od.parameters["Cd"][0])
        self.assertEqual(p.start, self.t1)
        np.testing.assert_array_equal(p.state(self.t0 + 600.0), self.od.state(self.t0 + 600.0))
        # In the fit, k^2 times the formal covariance; at the end, the consider parameter adds.
        np.testing.assert_allclose(p.covariance(self.t1), 4.0 * formal.covariance(self.t1), rtol=1e-12)
        self.assertGreater(p.covariance(t_e)[0, 0], 4.0 * formal.covariance(t_e)[0, 0])
        with self.assertRaises(lunorbit.Error):
            self.od.predict(t_e, values={"Cx": 1.0})
        # Spec 0017 revision 2: the same consider sigma as a share of the predicted Cd.
        share = 0.3 / p.parameters["Cd"]
        r = self.od.predict(t_e, consider_relative={"Cd": share}, covariance_scale=2.0)
        np.testing.assert_allclose(r.covariance(t_e), p.covariance(t_e), rtol=1e-12)
        with self.assertRaises(lunorbit.Error):
            self.od.predict(t_e, consider={"Cd": 0.3}, consider_relative={"Cd": share})

    def test_oem_product(self):
        p = self.od.predict(self.t1 + 3 * 3600.0, consider={"Cd": 0.3})
        oem = p.oem(self.t1, p.end, object_name="TEST SAT", originator="LUNORBIT",
                    creation_date="2026-11-13T12:00:00", comments=["from the test"])
        s = oem.segments[0]
        self.assertEqual(s.metadata.ref_frame, "GCRF")
        self.assertEqual(s.metadata.comments, ["from the test"])
        self.assertEqual(s.covariance_frames[0], "RTN")
        self.assertEqual(len(s.epochs), 180)
        self.assertEqual(oem.header.creation_date, "2026-11-13T12:00:00.000000000")
        back = lunorbit.products.Oem.read(oem.write())
        t = s.epoch(100) + 30.0
        np.testing.assert_allclose(back.segments[0].state(t), p.state(t), rtol=0, atol=1e-6)
        itrf = p.oem(self.t1, p.end, object_name="TEST SAT", originator="LUNORBIT", frame="ITRF",
                     covariance_frame="REF_FRAME", time_system="GPS", step=lunorbit.MINUTE / 2, covariance_every=0)
        self.assertEqual(itrf.segments[0].metadata.ref_frame, "ITRF2000")
        self.assertEqual(itrf.segments[0].metadata.time_system, "GPS")
        self.assertEqual(len(itrf.segments[0].covariances), 0)
        self.assertEqual(len(itrf.segments[0].epochs), 360)
        with self.assertRaises(lunorbit.Error):
            p.oem(self.t1, p.end, object_name="X", originator="LUNORBIT", frame="EME2000")
        with self.assertRaisesRegex(lunorbit.Error, "a whole number of seconds apart"):
            p.oem(self.t1, p.end, object_name="X", originator="LUNORBIT", step=0.5)


if __name__ == "__main__":
    unittest.main()
