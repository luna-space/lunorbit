# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The program behind docs/guide/products.md (the interface's acceptance script A11, ADR-0036): two days in low Earth
orbit as an orbit ephemeris message, written and read back; a station's passes and what it sees along one; a two-line
element set fitted to the orbit and SGP4's orbit from it against the flight; and the same products of a message read
from a file. Run by ctest when the Python bindings are built:

    PYTHONPATH=build/gate/python python examples/products.py
"""

import math
import pathlib
import tempfile

import numpy as np

import lunorbit as lo
from lunorbit import events, products
from lunorbit.orbits import KeplerianOrbit

folder = pathlib.Path(__file__).resolve().parent / "scenario" / "orbit"

uni = lo.Universe.load(folder / "universe.yaml")
orbit = KeplerianOrbit(
    center="Earth", frame="equator", semi_major_axis=6878.0, eccentricity=0.001, inclination=math.radians(97.4),
    node=math.radians(30.0), argument_of_perigee=0.0, true_anomaly=0.0,
)  # fmt: skip
t0 = lo.Epoch("2026-03-01T00:00:00 UTC")
flight = lo.propagate(uni, orbit, t0, 2 * lo.DAY, mass=150.0)
work = tempfile.TemporaryDirectory()
file = pathlib.Path(work.name) / "sat.oem"

# [oem]
# The flight as an orbit ephemeris message (a CCSDS OEM): a state a minute about the Earth in GCRF, at the whole
# minutes of UTC. The message is written to a file, or as text.
message = products.oem(
    flight, object_name="SAT", originator="LUNA SPACE", object_id="2026-001A", creation_date="2026-03-01T00:00:00"
)
message.save(file)
print(message.start.utc(), message.stop.utc(), len(message.segments), len(message.segments[0].states))
print("\n".join(message.write().splitlines()[:17]))
# [oem]
assert len(message.segments) == 1 and len(message.segments[0].states) == 2881
assert message.start == t0 and message.stop == t0 + 2 * lo.DAY

# [read]
# A message read back, from a file or from text. Its states are the flight's at the tags; between them it
# interpolates (here by Lagrange's polynomial of degree 8), which a state a minute carries to a hundredth of a
# millimetre. A state every five minutes does not: that message is decimetres off between its tags.
read = products.Oem.load(file)
t = t0 + 6 * lo.HOUR + 30.0
print(read.state(t))
print(f"{np.linalg.norm(read.state(t)[:3] - flight.state(t, center='Earth')[:3]) * 1e6:.4f} mm from the flight")
sparse = products.oem(flight, step=300, object_name="SAT", originator="LUNA SPACE")
print(f"{np.linalg.norm(sparse.state(t)[:3] - flight.state(t, center='Earth')[:3]) * 1e3:.2f} m at a step of 300 s")

# In ITRF the states are in the universe's body-fixed axes of the Earth, the velocity relative to them.
fixed = products.oem(flight, t0, t0 + lo.HOUR, frame="ITRF", object_name="SAT", originator="LUNA SPACE")
ground, inertial = fixed.state(t0 + 600.0), flight.state(t0 + 600.0, center="Earth")
print(fixed.segments[0].metadata.ref_frame, f"{np.linalg.norm(ground[3:]):.4f} km/s over the ground,",
      f"{np.linalg.norm(inertial[3:]):.4f} km/s inertial")  # fmt: skip
# [read]
assert np.linalg.norm(read.state(t)[:3] - flight.state(t, center="Earth")[:3]) < 1e-6
assert np.allclose(read.state(t0 + 3600.0), flight.state(t0 + 3600.0, center="Earth"), rtol=0.0, atol=1e-11)
assert np.allclose(ground, flight.state(t0 + 600.0, center="Earth", axes="itrf"), rtol=0.0, atol=1e-11)
assert np.linalg.norm(sparse.state(t)[:3] - flight.state(t, center="Earth")[:3]) > 1e-4

# [passes]
# A station's passes over the first day: the station is the universe's, by its name. A pass has its rise above the
# station's mask (`aos`), its set (`los`), and where it stood highest and came closest between them.
passes = products.passes(flight, "kiruna", end=t0 + lo.DAY)
print(len(passes), "passes")
for p in passes[:4]:
    up, az = math.degrees(p.highest.elevation), math.degrees(p.highest.azimuth)
    print(f"{p.aos.epoch.utc().text(1)} for {p.duration / 60.0:.1f} min: {up:4.1f} deg up at azimuth {az:5.1f} deg, "
          f"{p.closest.range:6.1f} km at the closest")  # fmt: skip
# [passes]
# The flight's own events find the same passes on its steps (lunorbit.events, the flights' page).
seen = [c for c in events.contacts(flight, ["kiruna"]) if c.start < t0 + lo.DAY]
assert len(passes) == len(seen) and 8 <= len(passes) <= 12
assert all(abs(p.aos.epoch - c.start) < 0.05 and abs(p.highest.elevation - c.highest) < 5e-5 for p, c in zip(passes, seen))

# [pointing]
# What the station sees along a pass, at its own epochs: the angles an antenna points by, the range and its rate.
first = passes[0]
epochs = lo.time.grid(first.aos.epoch, first.los.epoch, count=5)
table = products.pointing(flight, "kiruna", epochs)
for e, (azimuth, elevation, distance, rate, _) in zip(epochs, table):
    print(f"{e.utc().text(1)} {math.degrees(azimuth):6.1f} {math.degrees(elevation):5.1f} deg {distance:7.1f} km "
          f"{rate:+.3f} km/s")  # fmt: skip
# With the light time, the station receives at an epoch what the spacecraft sent a light time before.
received = products.pointing(flight, "kiruna", epochs, light_time="receive")
shift = math.degrees(received[2, 0] - table[2, 0]) * 3600.0
print(f"light time {received[2, 4] * 1e3:.2f} ms: {shift:+.1f} arcsec in azimuth")
# [pointing]
assert abs(table[0, 1] - math.radians(5.0)) < 1e-6 and abs(table[4, 1] - math.radians(5.0)) < 1e-6
assert table[0, 3] < 0.0 < table[4, 3] and 0.0 < received[2, 4] < 0.02

# [tle]
# A two-line element set fitted to the two days: SGP4's mean elements, with B*, that keep its orbit closest to the
# flight's. The fit says how close; the TLE writes its lines.
fit = products.fit_tle(flight, name="SAT", catalog=99001, international_designator="26001A")
print(fit.tle.write(), end="")
print(f"{fit.samples} samples, converged {fit.converged}: rms {fit.rms:.3f} km, at most {fit.largest:.3f} km")
# [tle]
assert fit.converged and fit.samples == 2881 and fit.rms < 2.0 and fit.tle.epoch == t0

# [sgp4]
# A TLE read from its lines, and SGP4's orbit from it: in TEME, its own frame, or through a universe's Earth
# orientation in GCRF or ITRF. Against the flight it is off by what the fit said.
tle = products.Tle.read(fit.tle.write())
print(tle.name, tle.catalog, tle.epoch, tle.inclination, tle.mean_motion)
hours = lo.time.grid(t0, t0 + 2 * lo.DAY, step=6 * lo.HOUR)
sgp4 = tle.state(hours, frame="GCRF", universe=uni)
print(np.linalg.norm(sgp4[:, :3] - flight.state(hours, center="Earth")[:, :3], axis=1).round(3))
# [sgp4]
assert tle == fit.tle and np.linalg.norm(sgp4[:, :3] - flight.state(hours, center="Earth")[:, :3], axis=1).max() <= fit.largest + 1e-9

# [message]
# The products of an orbit that is no flight of ours: a message, with the universe whose station and Earth
# orientation they use. For several products of one long flight, make its message once and give that.
perth = products.passes(read, "perth", universe=uni, start=t0 + lo.DAY, light_time="receive")
print(len(perth), "passes;", perth[0].aos.epoch.utc().text(1), f"{perth[0].aos.light_time * 1e3:.2f} ms")
again = products.fit_tle(read, universe=uni, start=t0, end=t0 + lo.DAY, estimate_bstar=False)
print(f"a day with B* held at zero: rms {again.rms:.3f} km")
# [message]
assert 3 <= len(perth) <= 8 and again.samples == 1441 and again.tle.bstar == 0.0
work.cleanup()
