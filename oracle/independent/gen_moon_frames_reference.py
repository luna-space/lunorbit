#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""SPICE reference rotations for the Moon's frames (spec 0034, tests 1 and 2, and section 2.2's TK frames).

Writes data/moon_frames_reference.txt: the state transformations J2000 -> MOON_PA_DE440 (the binary PCK's principal
axes, class id 31008), MOON_ME_DE440_ME421 (the frame kernel's mean Earth / polar axis frame, 31009), the aliases
MOON_PA (31000) and MOON_ME (31001), and the test frames of data/test_frames.tf (1400001 to 1400005: a MATRIX frame,
ANGLES frames in several units and axes, one on the mean Earth frame, one with its keys by name, one on ECLIPJ2000,
which this script writes), each the rotation R and its rate dR/dt by CSPICE's sxform (SpiceyPy) with NAIF's
moon_pa_de440_200625.bpc and moon_de440_250416.tf. The epochs are dyadic ET values (whole seconds plus 10 binary
fraction bits, exact in every library): 100 uniform over 1950 to 2150, J2000, two record edges, and the files' segment
boundary with a day either side. Read by the C++ tests.

    cd oracle/independent && ../../.venv-oracle/bin/python -I gen_moon_frames_reference.py
"""

import hashlib
import os

import numpy as np
import spiceypy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, "..", "cache")
BPC = os.path.join(CACHE, "moon_pa_de440_200625.bpc")
TF = os.path.join(CACHE, "moon_de440_250416.tf")
OUT = os.path.join(HERE, "data", "moon_frames_reference.txt")
TEST_FRAMES = os.path.join(HERE, "data", "test_frames.tf")

FRAMES = [
    (31008, "MOON_PA_DE440"),
    (31009, "MOON_ME_DE440_ME421"),
    (31000, "MOON_PA"),
    (31001, "MOON_ME"),
    (1400001, "TEST_MATRIX"),
    (1400002, "TEST_ANGLES"),
    (1400003, "TEST_ON_ME"),
    (1400004, "TEST_BY_NAME"),
    (1400005, "TEST_ECLIPTIC"),
]

TEXT = """KPL/FK

Test frames for lunorbit's frame kernel reader (spec 0034 section 2.2): a MATRIX frame relative to J2000, ANGLES frames in
several units and axes, one chained to the Moon's mean Earth frame, one whose TKFRAME_ keys are by name.

\\begindata
FRAME_TEST_MATRIX = 1400001
FRAME_1400001_NAME = 'TEST_MATRIX'
FRAME_1400001_CLASS = 4
FRAME_1400001_CLASS_ID = 1400001
FRAME_1400001_CENTER = 399
TKFRAME_1400001_SPEC = 'MATRIX'
TKFRAME_1400001_RELATIVE = 'J2000'
TKFRAME_1400001_MATRIX = ( 0.48 0.60 0.64 -0.8 0.0 0.6 -0.36 0.8 -0.48 )

FRAME_TEST_ANGLES = 1400002
FRAME_1400002_NAME = 'TEST_ANGLES'
FRAME_1400002_CLASS = 4
FRAME_1400002_CLASS_ID = 1400002
FRAME_1400002_CENTER = 399
TKFRAME_1400002_SPEC = 'ANGLES'
TKFRAME_1400002_RELATIVE = 'TEST_MATRIX'
TKFRAME_1400002_ANGLES = ( 10.0 -20.0 30.0 )
TKFRAME_1400002_AXES = ( 1, 3, 2 )
TKFRAME_1400002_UNITS = 'DEGREES'

FRAME_TEST_ON_ME = 1400003
FRAME_1400003_NAME = 'TEST_ON_ME'
FRAME_1400003_CLASS = 4
FRAME_1400003_CLASS_ID = 1400003
FRAME_1400003_CENTER = 301
TKFRAME_1400003_SPEC = 'ANGLES'
TKFRAME_1400003_RELATIVE = 'MOON_ME_DE440_ME421'
TKFRAME_1400003_ANGLES = ( 0.1 0.2 -0.3 )
TKFRAME_1400003_AXES = ( 2, 1, 3 )
TKFRAME_1400003_UNITS = 'RADIANS'

FRAME_TEST_BY_NAME = 1400004
FRAME_1400004_NAME = 'TEST_BY_NAME'
FRAME_1400004_CLASS = 4
FRAME_1400004_CLASS_ID = 1400004
FRAME_1400004_CENTER = 301
TKFRAME_TEST_BY_NAME_SPEC = 'ANGLES'
TKFRAME_TEST_BY_NAME_RELATIVE = 'MOON_PA'
TKFRAME_TEST_BY_NAME_ANGLES = ( 5.0 -7.0 11.0 )
TKFRAME_TEST_BY_NAME_AXES = ( 3, 1, 3 )
TKFRAME_TEST_BY_NAME_UNITS = 'ARCMINUTES'

FRAME_TEST_ECLIPTIC = 1400005
FRAME_1400005_NAME = 'TEST_ECLIPTIC'
FRAME_1400005_CLASS = 4
FRAME_1400005_CLASS_ID = 1400005
FRAME_1400005_CENTER = 399
TKFRAME_1400005_SPEC = 'ANGLES'
TKFRAME_1400005_RELATIVE = 'ECLIPJ2000'
TKFRAME_1400005_ANGLES = ( 1.0 2.0 3.0 )
TKFRAME_1400005_AXES = ( 3, 2, 3 )
TKFRAME_1400005_UNITS = 'HOURANGLE'
\\begintext
"""


# The PCK's segments: records of 691200 s (8 days) from -14200747200 s; the second segment from 13447252800 s.
RECORD_START = -14200747200.0
RECORD_LENGTH = 691200.0
SEGMENT_BOUNDARY = 13447252800.0


def dyadic(x):
    return float(round(float(x) * 1024.0)) / 1024.0


def sha256(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def main():
    with open(TEST_FRAMES, "w") as f:
        f.write(TEXT)
    sp.furnsh(TF)
    sp.furnsh(BPC)
    sp.furnsh(TEST_FRAMES)
    first = -1577880000.0  # 1950-01-01T00:00:00 TDB (no leap seconds kernel: no str2et)
    last = 4733553600.0  # 2150-01-01T00:00:00 TDB
    assert sp.etcal(first).startswith("1950 JAN 01 00:00:00") and sp.etcal(last).startswith("2150 JAN 01 00:00:00")
    rng = np.random.default_rng(20261213)
    edge = RECORD_START + RECORD_LENGTH * np.floor((0.0 - RECORD_START) / RECORD_LENGTH)
    epochs = [0.0, edge, edge + RECORD_LENGTH]
    epochs += [SEGMENT_BOUNDARY - 86400.0, SEGMENT_BOUNDARY, SEGMENT_BOUNDARY + 86400.0]
    epochs += [dyadic(x) for x in rng.uniform(first, last, 100)]
    with open(OUT, "w") as f:
        f.write(f"# moon_pa_de440_200625.bpc (SHA-256 {sha256(BPC)})\n")
        f.write(f"# moon_de440_250416.tf (SHA-256 {sha256(TF)})\n")
        f.write(f"# via {sp.tkvrsn('TOOLKIT')}, SpiceyPy {sp.__version__}\n")
        f.write("# frame et  R (row-major, 9 values)  dR/dt (row-major, 9 values): J2000 -> the frame\n")
        for et in epochs:
            for frame, name in FRAMES:
                m = np.array(sp.sxform("J2000", name, et))
                r, rdot = m[:3, :3], m[3:, :3]
                values = " ".join(f"{v:.17e}" for v in list(r.ravel()) + list(rdot.ravel()))
                f.write(f"{frame} {et:.17e} {values}\n")
    print(f"wrote {OUT}: {len(epochs)} epochs x {len(FRAMES)} frames")


if __name__ == "__main__":
    main()
