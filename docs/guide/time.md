# Time

Epochs in Python: one class, `lunorbit.Epoch`, an instant held exactly (to the attosecond) in the time scale it was
written in. The scales are `UTC`, `TAI`, `TT`, `TDB` and `GPS`; seconds are plain floats. The complete program is
[`examples/time.py`](../../examples/time.py):

```
PYTHONPATH=build/gate/python python examples/time.py
```

The design is spec 0042, section 4.1.

## 1. Epochs from text

The text is the documents': a calendar date, or days from 2000-01-01T00:00:00 of the scale, then the scale. The
scale is always written.

<!-- example: examples/time.py#epochs -->
```python
# An epoch is an instant, held exactly in the time scale it is written in.
launch = lo.Epoch("2026-03-01T12:00:00 UTC")
same = lo.Epoch("2026-060T12:00:00 UTC")        # the day of the year
days = lo.Epoch("9556.5 TDB")                   # days from 2000-01-01T00:00:00 TDB
print(launch, "|", same, "|", days)
```

ISO 8601's other spellings are read too: `2026-03-01T12:00:00Z` (or `+00:00`) is UTC's, and a space may stand in the
`T`'s place.

`str( t )` gives the text back exactly, with as many decimals as it needs; `t.text( digits )` rounds it for
reading. A text that is not an epoch is a `ValueError` that says why, here and wherever an epoch is taken.

## 2. The scales

`t.to( "TDB" )`, or the short forms, give the same instant in another scale. Between UTC, TAI, TT and GPS time the
conversion is exact (leap seconds included). TDB is the dynamics' scale; to it lunorbit uses the series it uses
inside (about 10 microseconds), and back that series' inverse, so an epoch taken to TDB and back is itself.

<!-- example: examples/time.py#scales -->
```python
# The same instant in the other scales: exact but for TDB (the engine's series, about 10 microseconds).
print(launch.tai())                             # 2026-03-01T12:00:37 TAI
print(launch.tt())                              # 2026-03-01T12:01:09.184 TT
print(launch.gps())                             # 2026-03-01T12:00:18 GPS
print(launch.tdb().text(6))                     # 2026-03-01T12:01:09.185368 TDB
print(launch.to("TDB").scale, launch.tdb() == launch, launch.tdb().utc())   # TDB True 2026-03-01T12:00:00 UTC
```

You seldom need to convert: wherever lunorbit takes an epoch, it takes one of any scale, or its text, and brings it
to the scale it works in (`lo.propagate( uni, orbit, "2026-03-01T12:00:00 UTC", launch + lo.DAY )`). What it gives
back is in the scale it holds, TDB for the dynamics and GPS time for navigation fixes.

## 3. Arithmetic

<!-- example: examples/time.py#arithmetic -->
```python
# Seconds are floats; an epoch plus seconds is an epoch in the same scale, two epochs differ by seconds.
arrival = launch + 4.5 * lo.DAY
print(arrival)                                  # 2026-03-06T00:00:00 UTC
print(arrival - launch, (arrival - launch) / lo.HOUR)
print(lo.Epoch("2026-03-06T00:00:37 TAI") - launch)   # two scales: 388800.0 s all the same
print(lo.Epoch("2016-12-31T23:59:59 UTC") + 2.0)      # across a leap second: 2017-01-01T00:00:00 UTC
print(launch < arrival, max(launch, arrival) == arrival, len({launch, same}))
```

A sum stays in its epoch's scale and is exact: thirty seconds after a round GPS second is a round GPS second. An
epoch in UTC counts real seconds, so a day that ends with a leap second is 86 401 of them long. Epochs of different
scales compare and subtract as the instants they are; equal epochs hash alike, so they work in sets and as
dictionary keys.

## 4. Calendar fields, day numbers, datetime

<!-- example: examples/time.py#fields -->
```python
# The calendar's fields and the day numbers, in the epoch's scale; Python's datetime both ways.
print(launch.year, launch.month, launch.day, launch.hour, launch.minute, launch.second, launch.day_of_year)
print(launch.mjd, launch.jd, lo.Epoch("2000-01-01T12:00:00 TT").jd)
print(lo.Epoch.from_mjd(61100.5, "UTC"), lo.Epoch.from_jd(2451545.0, "TT"))
moment = launch.datetime()                      # 2026-03-01 12:00:00+00:00
print(moment, lo.Epoch.from_datetime(moment + datetime.timedelta(hours=1)))
```

The fields and the day numbers are in the epoch's own scale: convert first for another (`t.tt().jd`). A Julian date
as a float resolves about 40 microseconds, a modified one about a microsecond; the text is exact. `datetime()` gives
Python's `datetime` in UTC with its time zone, to the microsecond; `Epoch( moment )` takes one with a time zone as the
instant it is, and `Epoch.from_datetime` also one without, its fields read in the scale you name (UTC by default).

## 5. Grids

`lunorbit.time.grid` gives the epochs of a span by a step or as a count. The result, an `Epochs`, is a start and
each epoch's seconds after it (`grid.seconds`, a NumPy array: the natural x axis of a plot), and behaves as a
sequence of `Epoch`.

<!-- example: examples/time.py#grid -->
```python
# A grid: a start and each epoch's seconds after it, a sequence of epochs for whatever takes many.
grid = lo.time.grid(launch, arrival, step=6 * lo.HOUR)
print(len(grid), grid[0], grid[-1])
print(grid.seconds[:4])                         # [    0. 21600. 43200. 64800.]
print([t.text(0) for t in grid[1:3]])
print(lo.time.grid(launch, arrival, count=4).seconds / lo.DAY)   # [0.  1.5 3.  4.5]
```

With a step, the end is the last epoch even where the steps do not land on it (`last=False` leaves it out).
`lunorbit.MINUTE`, `HOUR` and `DAY` are 60, 3600 and 86400 seconds.
