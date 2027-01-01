#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""PyERFA reference data for the Python epoch (spec 0042 section 4.1, tests 2 and 5).

Writes data/epoch_reference.txt, read by python/tests/test_time.py. Lines, by first field:

    Q  utc_text  tdb_minus_tt      TDB - TT [s] at the geocentre at a UTC epoch: eraDtf2d, eraUtctai, eraTaitt, then
                                   eraDtdb with no place on the Earth (u = v = 0); (2)'s series is held to it
    D  utc_text  mjd_utc           the UTC epoch's day number as eraDtf2d gives it (the day's number and the seconds
                                   of the day over that day's length), as a modified Julian date; (3) in UTC

    cd oracle/independent && ../../.venv-oracle/bin/python gen_epoch_reference.py
"""

import os
import warnings

import erfa

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "data", "epoch_reference.txt")


def text(y, m, d, h, mi, s):
    whole = int(s)
    fraction = f"{s - whole:.3f}"[1:] if s != whole else ""
    return f"{y:04d}-{m:02d}-{d:02d}T{h:02d}:{mi:02d}:{whole:02d}{fraction}"


def tdb_minus_tt(y, m, d, h, mi, s):
    u1, u2 = erfa.dtf2d("UTC", y, m, d, h, mi, s)
    a1, a2 = erfa.utctai(u1, u2)
    t1, t2 = erfa.taitt(a1, a2)
    return float(erfa.dtdb(t1, t2, 0.0, 0.0, 0.0, 0.0))


def mjd_utc(y, m, d, h, mi, s):
    u1, u2 = erfa.dtf2d("UTC", y, m, d, h, mi, s)
    return float((u1 - 2400000.5) + u2)


def main():
    # ERFA calls the years after its own release dubious for UTC: no leap second has been announced through them.
    warnings.simplefilter("ignore", erfa.ErfaWarning)
    lines = ["# oracle/independent/gen_epoch_reference.py (PyERFA " + erfa.__version__ + ")"]
    # Every 173 days from 1980 to 2040 at a time of day that moves through the day: the annual term at every phase.
    day = 44239  # MJD of 1980-01-01
    k = 0
    while day < 66154:  # MJD of 2040-01-01
        y, m, d, _ = erfa.jd2cal(2400000.5, float(day))
        h, mi = (7 * k) % 24, (13 * k) % 60
        lines.append(f"Q {text(int(y), int(m), int(d), h, mi, 0)} UTC {tdb_minus_tt(int(y), int(m), int(d), h, mi, 0.0)!r}")
        day += 173
        k += 1
    # Day numbers: days that end with a leap second (2015-06-30, 2016-12-31), the days after, ordinary days.
    for fields in [(2015, 6, 30, 18, 0, 0.0), (2016, 12, 31, 0, 0, 0.0), (2016, 12, 31, 12, 0, 0.0),
                   (2016, 12, 31, 23, 59, 59.0), (2016, 12, 31, 23, 59, 60.5), (2017, 1, 1, 0, 0, 0.0),
                   (2017, 1, 1, 12, 0, 0.0), (2000, 1, 1, 0, 0, 0.0), (1999, 12, 31, 6, 0, 0.0),
                   (2026, 3, 1, 12, 0, 0.0), (2026, 12, 30, 17, 45, 30.25), (1972, 1, 1, 0, 0, 0.0),
                   (2039, 7, 15, 3, 21, 9.5)]:
        lines.append(f"D {text(*fields)} UTC {mjd_utc(*fields)!r}")
    with open(OUT, "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(lines) + "\n")
    print(f"{OUT}: {len(lines) - 1} lines")


if __name__ == "__main__":
    main()
