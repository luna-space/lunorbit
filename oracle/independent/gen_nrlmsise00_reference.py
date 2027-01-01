#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""NRL's NRLMSISE-00 Fortran as the oracle of lunorbit's translation (spec 0016, test 8).

Writes data/nrlmsise00_reference.txt: GTD7D's effective total mass density D(6) for drag, with every switch on and
SW(9) = -1 (the Ap array), at points across altitude (72.5 to 1000 km, the model's branch heights among them),
latitude, longitude, local time, day of year, F10.7, its 81-day mean and quiet to storm Ap arrays; NRL's own 15 test
inputs first. The Fortran is NRL's (oracle/cache/nrlmsise00/NRLMSISE-00.FOR, see tools/gen_nrlmsise00.py): its
model routines are compiled with gfortran -fdefault-real-8 (its REAL arithmetic in double; -fdec-char-conversions
for its identification DATA) and driven here; its test
program is not used.

    cd oracle/independent && ../../.venv-oracle/bin/python gen_nrlmsise00_reference.py
"""

import hashlib
import os
import pathlib
import subprocess
import tempfile

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
SOURCE = HERE.parent / "cache" / "nrlmsise00" / "NRLMSISE-00.FOR"
SHA256 = "cce0420e90781c256bc6705c4cc8056b054812d6308adccb7081bf09af0d44cb"
OUT = HERE / "data" / "nrlmsise00_reference.txt"
OUT_DAILY = HERE / "data" / "nrlmsise00_daily_reference.txt"  # SW(9) = 1: the daily Ap (spec 0016 test 14)

DRIVER = """      PROGRAM DRIVER
      DIMENSION D(9),T(2),AP(7),SW(25)
      DATA SW/8*1.,SW9,16*1./
      CALL TSELEC(SW)
   10 READ(5,*,END=99) IDAY,SEC,ALT,XLAT,XLON,STL,F107A,F107,
     &  (AP(I),I=1,7)
      CALL GTD7D(IDAY,SEC,ALT,XLAT,XLON,STL,F107A,F107,AP,48,D,T)
      WRITE(6,'(ES26.17)') D(6)
      GOTO 10
   99 STOP
      END
"""


def inputs():
    """(day, sec, alt, lat, lon, stl, f107a, f107, ap[7]) rows."""
    rows = []
    # NRL's test inputs (its test program's DATA), with the Ap array of 7 x 100 for the 16th case.
    day = [172, 81] + [172] * 13
    ut = [29000., 29000., 75000.] + [29000.] * 12
    alt = [400., 400., 1000., 100.] + [400.] * 6 + [0., 10., 30., 50., 70.]
    lat = [60.] * 4 + [0.] + [60.] * 10
    lon = [-70.] * 5 + [0.] + [-70.] * 9
    lst = [16.] * 6 + [4.] + [16.] * 8
    f107a = [150.] * 7 + [70.] + [150.] * 7
    f107 = [150.] * 8 + [180.] + [150.] * 6
    ap = [4.] * 9 + [40.] + [4.] * 5
    for i in range(15):
        if alt[i] < 72.5:
            continue  # GTD7's lower atmosphere is not translated (spec 0016)
        rows.append((day[i], ut[i], alt[i], lat[i], lon[i], lst[i], f107a[i], f107[i], [ap[i]] + [4.] * 6))
    rows.append((172, 29000., 400., 60., -70., 16., 150., 150., [100.] * 7))
    rows.append((172, 29000., 100., 60., -70., 16., 150., 150., [100.] * 7))
    # Random points, the branch heights among them.
    rng = np.random.default_rng(20261112)
    special = [72.5, 80., 90., 100., 105., 110., 120., 123.435, 130., 150., 160., 200., 240., 250., 299.9, 300.,
               300.1, 320., 400., 450., 500., 600., 800., 1000.]
    for k in range(300):
        h = special[k % len(special)] if k < 3 * len(special) else float(rng.uniform(72.5, 1000.))
        d = int(rng.integers(1, 367))
        sec = float(rng.uniform(0., 86400.))
        la = float(rng.uniform(-90., 90.))
        lo = float(rng.uniform(-180., 180.))
        stl = (sec / 3600. + lo / 15.) % 24. if k % 4 else float(rng.uniform(0., 24.))
        fa = float(rng.uniform(65., 250.))
        f = float(np.clip(fa + rng.normal(0., 25.), 60., 350.))
        level = [4., 15., 50., 150., 300.][k % 5]
        aps = [float(np.clip(rng.normal(level, level / 2.), 0., 400.)) for _ in range(7)]
        rows.append((d, sec, h, la, lo, stl, fa, f, aps))
    return rows


def main():
    data = SOURCE.read_bytes()
    if hashlib.sha256(data).hexdigest() != SHA256:
        raise SystemExit(f"{SOURCE}: not NRL's file (SHA-256 {SHA256})")
    lines = data.decode("ascii").splitlines()
    end = next(i for i, l in enumerate(lines) if l.startswith("C      TEST DRIVER FOR GTD7"))
    rows = inputs()
    with tempfile.TemporaryDirectory() as tmp:
        t = pathlib.Path(tmp)
        (t / "model.f").write_text("\n".join(lines[:end]) + "\n")
        text = "\n".join(f"{r[0]} " + " ".join(repr(float(v)) for v in r[1:8]) + " " + " ".join(repr(a) for a in r[8])
                         for r in rows) + "\n"
        version = subprocess.run(["gfortran", "--version"], capture_output=True, text=True).stdout.splitlines()[0]
        # SW(9) = -1: the Ap array (test 8); SW(9) = 1: the daily Ap, AP(1) (test 14).
        for sw9, out_path, test in (("-1.", OUT, "8"), ("1.", OUT_DAILY, "14")):
            (t / "driver.f").write_text(DRIVER.replace("SW9", sw9))
            subprocess.run(["gfortran", "-O0", "-std=legacy", "-fdec-char-conversions", "-fdefault-real-8",
                            "-fdefault-double-8", "-o",
                            str(t / "msis"), str(t / "model.f"), str(t / "driver.f")], check=True)
            out = subprocess.run([str(t / "msis")], input=text, capture_output=True, text=True, check=True).stdout
            densities = [float(x) * 1000.0 for x in out.split()]  # g/cm^3 -> kg/m^3
            assert len(densities) == len(rows)
            lines = [f"# NRL's NRLMSISE-00.FOR (SHA-256 {SHA256[:16]}...), GTD7D D(6), SW(9) = {sw9} {version}, "
                     f"-fdefault-real-8; spec 0016 test {test}.\n",
                     "# day sec alt lat lon stl f107a f107 ap1..ap7 density[kg/m^3]\n"]
            for r, rho in zip(rows, densities):
                lines.append(f"{r[0]} {r[1]!r} {r[2]!r} {r[3]!r} {r[4]!r} {r[5]!r} {r[6]!r} {r[7]!r} "
                             + " ".join(repr(a) for a in r[8]) + f" {rho!r}\n")
            out_path.write_text("".join(lines))
            print(f"wrote {out_path} ({len(rows)} points)")


if __name__ == "__main__":
    main()
