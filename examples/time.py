# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The program behind docs/guide/time.md (the interface's acceptance script A1, ADR-0036): epochs from text in each
scale, their arithmetic and differences, the scales, the calendar and day numbers, a grid. Run by ctest when the
Python bindings are built:

    PYTHONPATH=build/gate/python python examples/time.py
"""

import datetime

import numpy as np

import lunorbit as lo

# [epochs]
# An epoch is an instant, held exactly in the time scale it is written in.
launch = lo.Epoch("2026-03-01T12:00:00 UTC")
same = lo.Epoch("2026-060T12:00:00 UTC")        # the day of the year
days = lo.Epoch("9556.5 TDB")                   # days from 2000-01-01T00:00:00 TDB
print(launch, "|", same, "|", days)
# [epochs]
assert launch == same and str(days) == "2026-03-01T12:00:00 TDB"

# [scales]
# The same instant in the other scales: exact but for TDB (the engine's series, about 10 microseconds).
print(launch.tai())                             # 2026-03-01T12:00:37 TAI
print(launch.tt())                              # 2026-03-01T12:01:09.184 TT
print(launch.gps())                             # 2026-03-01T12:00:18 GPS
print(launch.tdb().text(6))                     # 2026-03-01T12:01:09.185368 TDB
print(launch.to("TDB").scale, launch.tdb() == launch, launch.tdb().utc())   # TDB True 2026-03-01T12:00:00 UTC
# [scales]
assert str(launch.tt()) == "2026-03-01T12:01:09.184 TT" and launch.tdb().text(6) == "2026-03-01T12:01:09.185368 TDB"
assert launch.tdb() == launch and str(launch.tdb().utc()) == str(launch)

# [arithmetic]
# Seconds are floats; an epoch plus seconds is an epoch in the same scale, two epochs differ by seconds.
arrival = launch + 4.5 * lo.DAY
print(arrival)                                  # 2026-03-06T00:00:00 UTC
print(arrival - launch, (arrival - launch) / lo.HOUR)
print(lo.Epoch("2026-03-06T00:00:37 TAI") - launch)   # two scales: 388800.0 s all the same
print(lo.Epoch("2016-12-31T23:59:59 UTC") + 2.0)      # across a leap second: 2017-01-01T00:00:00 UTC
print(launch < arrival, max(launch, arrival) == arrival, len({launch, same}))
# [arithmetic]
assert arrival - launch == 388800.0 and lo.Epoch("2026-03-06T00:00:37 TAI") - launch == 388800.0

# [fields]
# The calendar's fields and the day numbers, in the epoch's scale; Python's datetime both ways.
print(launch.year, launch.month, launch.day, launch.hour, launch.minute, launch.second, launch.day_of_year)
print(launch.mjd, launch.jd, lo.Epoch("2000-01-01T12:00:00 TT").jd)
print(lo.Epoch.from_mjd(61100.5, "UTC"), lo.Epoch.from_jd(2451545.0, "TT"))
moment = launch.datetime()                      # 2026-03-01 12:00:00+00:00
print(moment, lo.Epoch.from_datetime(moment + datetime.timedelta(hours=1)))
# [fields]
assert launch.mjd == 61100.5 and lo.Epoch.from_mjd(61100.5, "UTC") == launch
assert lo.Epoch.from_datetime(moment) == launch

# [grid]
# A grid: a start and each epoch's seconds after it, a sequence of epochs for whatever takes many.
grid = lo.time.grid(launch, arrival, step=6 * lo.HOUR)
print(len(grid), grid[0], grid[-1])
print(grid.seconds[:4])                         # [    0. 21600. 43200. 64800.]
print([t.text(0) for t in grid[1:3]])
print(lo.time.grid(launch, arrival, count=4).seconds / lo.DAY)   # [0.  1.5 3.  4.5]
# [grid]
assert len(grid) == 19 and grid[-1] == arrival and np.array_equal(grid.seconds, 21600.0 * np.arange(19))
