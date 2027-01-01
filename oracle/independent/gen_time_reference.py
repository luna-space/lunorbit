#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""PyERFA reference data for epochs and time scales (spec 0006, acceptance tests 3, 4 and 5).

Writes data/time_reference.txt, read by the C++ tests on every target (including the on-board build
under QEMU). Lines, by first field:

    C  year month day mjd                  calendar date and its MJD (eraCal2jd)
    A  first_mjd last_mjd dat              ΔAT = TAI - UTC (eraDat) constant over the UTC days
                                           first_mjd .. last_mjd (runs over every day 1972 .. 2026)
    U  year month day hour minute second  tai_seconds tai_attoseconds
                                           UTC date-time (second as exact decimal text) and the TAI
                                           epoch from eraDtf2d + eraUtctai, as seconds since
                                           2000-01-01T00:00:00 TAI, rounded to attoseconds

    cd oracle/independent && ../../.venv-oracle/bin/python gen_time_reference.py
"""

import os
import random
import sys
import warnings
from fractions import Fraction

import erfa

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "data", "time_reference.txt")
MJD_2000 = 51544  # MJD of 2000-01-01


def is_leap(y):
    return (y % 4 == 0 and y % 100 != 0) or y % 400 == 0


def days_in_month(y, m):
    return 29 if m == 2 and is_leap(y) else [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31][m - 1]


def mjd(y, m, d):
    djm0, djm = erfa.cal2jd(y, m, d)
    assert djm0 == 2400000.5 and djm == int(djm)
    return int(djm)


def date_of_mjd(n):
    y, m, d, _ = erfa.jd2cal(2400000.5, float(n))
    return int(y), int(m), int(d)


def calendar_lines(rng):
    dates = [(1900, 2, 28), (1900, 3, 1), (2000, 2, 29), (2000, 3, 1), (2100, 2, 28), (2100, 3, 1),
             (2000, 1, 1), (1999, 12, 31), (-4799, 1, 1), (9999, 12, 31), (1, 1, 1), (0, 12, 31), (-1, 3, 1)]
    for m in range(1, 13):
        dates.append((2024, m, days_in_month(2024, m)))
    for _ in range(10000):
        y = rng.randint(-4799, 9999)
        m = rng.randint(1, 12)
        dates.append((y, m, rng.randint(1, days_in_month(y, m))))
    return [f"C {y} {m} {d} {mjd(y, m, d)}" for y, m, d in dates]


def dat(n):
    y, m, d = date_of_mjd(n)
    return float(erfa.dat(y, m, d, 0.0))


def dat_lines():
    first, last = mjd(1972, 1, 1), mjd(2026, 12, 31)
    lines = []
    run_start, run_value = first, dat(first)
    for n in range(first + 1, last + 1):
        v = dat(n)
        if v != run_value:
            lines.append(f"A {run_start} {n - 1} {int(run_value)}")
            run_start, run_value = n, v
    lines.append(f"A {run_start} {last} {int(run_value)}")
    assert all(float(line.split()[3]) == int(line.split()[3]) for line in lines)
    return lines


def tai_of_utc(y, m, d, h, mi, sec_text):
    u1, u2 = erfa.dtf2d("UTC", y, m, d, h, mi, float(sec_text))
    a1, a2 = erfa.utctai(u1, u2)
    seconds = ((Fraction(a1) - Fraction(4903089, 2)) + Fraction(a2)) * 86400  # 2451544.5 = JD of 2000-01-01
    atto = round(seconds * 10**18)
    return atto // 10**18, atto % 10**18


def utc_lines(rng):
    instants = []
    for n in range(mjd(1972, 1, 2), mjd(2026, 12, 31)):
        if dat(n) != dat(n - 1):  # leap second at the end of day n - 1
            y, m, d = date_of_mjd(n - 1)
            ny, nm, nd = date_of_mjd(n)
            instants += [(y, m, d, 23, 59, "59.5"), (y, m, d, 23, 59, "60"), (y, m, d, 23, 59, "60.5"),
                         (y, m, d, 23, 59, "60.999999999"), (ny, nm, nd, 0, 0, "0")]
    for _ in range(300):
        y = rng.randint(1972, 2026)
        m = rng.randint(1, 12)
        d = rng.randint(1, days_in_month(y, m))
        sec = f"{rng.randint(0, 59)}.{rng.randint(0, 999999999):09d}"
        instants.append((y, m, d, rng.randint(0, 23), rng.randint(0, 59), sec))
    lines = []
    for y, m, d, h, mi, sec in instants:
        s, a = tai_of_utc(y, m, d, h, mi, sec)
        lines.append(f"U {y} {m} {d} {h} {mi} {sec} {s} {a}")
    return lines


def main():
    warnings.simplefilter("ignore", erfa.ErfaWarning)  # "dubious year" beyond ERFA's table horizon
    rng = random.Random(20261106)
    lines = calendar_lines(rng) + dat_lines() + utc_lines(rng)
    with open(OUT, "w") as f:
        f.write(f"# PyERFA {erfa.__version__} (ERFA {erfa.version.erfa_version}), Python {sys.version.split()[0]}\n")
        f.write("# C year month day mjd | A first_mjd last_mjd dat | U y m d h min sec tai_s tai_as\n")
        f.write("\n".join(lines) + "\n")
    print("wrote", OUT, len(lines), "lines", os.path.getsize(OUT), "bytes")


if __name__ == "__main__":
    main()
